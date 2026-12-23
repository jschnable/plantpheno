"""Command-line interface for plantpheno (lookup, annotate, search, interval, orthologs, status, mcp)."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sqlite3
import sys
import zlib
from pathlib import Path
from typing import Any, TextIO

from plantpheno.db import ANNOTATION_COLUMNS, PlantPhenoDB, bed_to_inclusive, normalize_species


def _parse_interval(text: str) -> tuple[str, int, int]:
    m = re.fullmatch(r"([^:]+):([0-9]+(?:,[0-9]{3})*)-([0-9]+(?:,[0-9]{3})*)", text.strip())
    if not m:
        raise SystemExit(f"Expected 1-based inclusive interval like Chr1:100000-200000, got: {text!r}")
    return m.group(1), int(m.group(2).replace(",", "")), int(m.group(3).replace(",", ""))


def _open_text_maybe_gz(path: Path) -> TextIO:
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", newline="")
    return path.open("r", encoding="utf-8", newline="")


def _is_bed_path(path: Path) -> bool:
    name = path.name.lower()
    return name.endswith((".bed", ".bed.gz"))


def _print_gene(g: dict[str, Any]) -> None:
    loc = g.get("location")
    loc_str = f" | {loc['seqid']}:{loc['start']:,}-{loc['end']:,} ({loc['strand'] or '.'})" if loc else ""
    print(f"{g['gene_id']} ({g['preferred_name']}) [{g['species']}]{loc_str}")
    print(
        f"  Evidence: {g['evidence_tier']} (primary papers: {g['n_primary_papers']}, total: {g['n_total_papers']})"
    )
    if g.get("model_notes"):
        for mn in g["model_notes"]:
            print(f"  ModelNote [{mn['note_type']}]: {mn['summary_text']}")
    print(f"  Phrase:   {g['function_phrase']}")
    print(f"  Sentence: {g['function_sentence']}")
    if g.get("annotation_abstract"):
        print(f"  Abstract: {g['annotation_abstract']}")
    if g.get("expression"):
        ex = g["expression"]
        tissues = ", ".join(f"{t['tissue']} ({t['tpm']} TPM)" for t in (ex.get("top_tissues") or [])[:4])
        if tissues:
            print(f"  Top expr: {tissues}")
        if ex.get("diurnal_peak"):
            print(f"  Diurnal:  peaks {ex['diurnal_peak']}")
        if ex.get("enriched_cell_types"):
            print(f"  CellType: {'; '.join(ex['enriched_cell_types'][:2])}")
    if g.get("orthologs"):
        print("  Orthologs:")
        for o in g["orthologs"][:6]:
            print(
                f"    - [{o['ortholog_tier']}] {o['species']} {o['gene_id']} ({o['preferred_name']}): {o['function_phrase']}"
            )
    if g.get("key_papers"):
        print("  Key papers:")
        for p in g["key_papers"]:
            ref = f"doi:{p['doi']}" if p.get("doi") else (f"PMID:{p['pmid']}" if p.get("pmid") else "")
            cat = f" [{p['category']}]" if p["category"] else ""
            print(f"    {p['rank']}. {p['authors']} ({p['publication_year']}) {p['title']}.{cat} {ref}")
            if p["reason"]:
                print(f"       Why: {p['reason']}")


def _cmd_annotate(db: PlantPhenoDB, args: argparse.Namespace) -> int:
    in_path = Path(args.input)
    if not in_path.is_file():
        raise SystemExit(f"Input file not found: {in_path}")
    out_path = Path(args.out) if args.out else None
    if (
        out_path is not None
        and out_path.exists()
        and (out_path.samefile(in_path) or out_path.samefile(db.db_path))
    ):
        raise SystemExit("Refusing to overwrite input file or database in place, pass a different --out path.")

    # BED file mode: multi-interval 0-based half-open GWAS/QTL annotation
    if _is_bed_path(in_path):
        if args.id_col or args.orthologs is not None or args.papers is not None:
            raise SystemExit("--id-col, --orthologs and --papers require a gene table or list")
        try:
            sp = normalize_species(args.species, strict=True)
        except ValueError as exc:
            raise SystemExit(str(exc)) from exc
        if not sp:
            raise SystemExit("BED annotation requires --species (e.g. --species maize)")
        rows_out: list[dict[str, Any]] = []
        with _open_text_maybe_gz(in_path) as fh:
            for lineno, line in enumerate(fh, 1):
                s = line.strip()
                if not s or s.startswith("#") or s.split(maxsplit=1)[0] in ("track", "browser"):
                    continue
                parts = s.split("\t") if "\t" in s else s.split()
                if len(parts) < 3:
                    raise SystemExit(f"Malformed BED line {lineno} in {in_path}: expected >=3 columns")
                try:
                    bed_start, bed_end = int(parts[1]), int(parts[2])
                    inc_start, inc_end = bed_to_inclusive(bed_start, bed_end)
                except ValueError as exc:
                    raise SystemExit(f"Invalid BED coordinates on line {lineno} of {in_path}: {exc}") from exc
                chrom = parts[0]
                peak_name = parts[3] if len(parts) > 3 else f"{chrom}:{bed_start}-{bed_end}"
                hits = db.interval(
                    sp,
                    chrom,
                    inc_start,
                    inc_end,
                    trait=args.trait,
                    hide_templates=args.hide_templates,
                    limit=None,
                )
                for h in hits:
                    rows_out.append({"peak": peak_name, **h})
        fieldnames = (
            list(rows_out[0].keys())
            if rows_out
            else [
                "peak",
                "seqid",
                "start",
                "end",
                "strand",
                "species",
                "gene_id",
                "preferred_name",
                "evidence_tier",
                "n_primary_papers",
                "function_phrase",
                "function_sentence",
            ]
        )
        if not rows_out and args.trait.strip():
            fieldnames.append("trait_match")
    else:
        if args.trait or args.hide_templates:
            raise SystemExit("--trait and --hide-templates require a BED file")
        orthologs = "arabidopsis,rice" if args.orthologs is None else args.orthologs
        ortho_sp = tuple(s.strip() for s in orthologs.split(",") if s.strip())
        papers = 1 if args.papers is None else args.papers
        # TSV / CSV / 1-ID-per-line table mode (supports .gz and quoted multiline CSV)
        with _open_text_maybe_gz(in_path) as fh:
            first_nonempty = ""
            for ln in fh:
                if ln.strip():
                    first_nonempty = ln
                    break
        if not first_nonempty:
            raise SystemExit(f"Input file is empty: {in_path}")
        delim = "\t" if "\t" in first_nonempty else ("," if "," in first_nonempty else None)
        if delim is None and args.id_col:
            delim = "\t"
        if delim is None:
            with _open_text_maybe_gz(in_path) as fh:
                ids = [ln.strip() for ln in fh if ln.strip()]
            rows_out = db.annotate_ids(ids, species=args.species, ortholog_species=ortho_sp, n_papers=papers)
            fieldnames = list(rows_out[0].keys()) if rows_out else []
        else:
            with _open_text_maybe_gz(in_path) as fh:
                for line in fh:
                    if line.strip():
                        break
                header = next(csv.reader([line], delimiter=delim))
                if len(set(header)) != len(header):
                    raise SystemExit("Duplicate input column names")
                reader_obj = csv.DictReader(fh, fieldnames=header, delimiter=delim, strict=True)
                header_cols = list(reader_obj.fieldnames or [])
                if not header_cols:
                    raise SystemExit(f"Input table has no header row: {in_path}")
                id_col = args.id_col or header_cols[0]
                if id_col not in header_cols:
                    raise SystemExit(
                        f"Column --id-col {id_col!r} not found in {in_path}. Available columns: {', '.join(header_cols)}"
                    )
                reader = list(reader_obj)
            if any(None in row or None in row.values() for row in reader):
                raise SystemExit("Input row width differs from header")
            ids = [r[id_col].strip() for r in reader]
            ann = db.annotate_ids(ids, species=args.species, ortholog_species=ortho_sp, n_papers=papers)
            rows_out = []
            for orig, a in zip(reader, ann):
                merged = dict(orig)
                for k, v in a.items():
                    if k != "query":
                        merged[f"pp_{k}"] = v
                rows_out.append(merged)
            fieldnames = header_cols + [f"pp_{k}" for k in ANNOTATION_COLUMNS if k != "query"]
            if len(set(fieldnames)) != len(fieldnames):
                raise SystemExit("Input already contains PlantPheno output columns")

    if out_path:
        with out_path.open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
            w.writeheader()
            w.writerows(rows_out)
        print(f"Wrote {len(rows_out):,} annotated rows to {out_path}", file=sys.stderr)
    else:
        w = csv.DictWriter(sys.stdout, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows_out)
    return 0


def main(argv: list[str] | None = None) -> int:
    common = argparse.ArgumentParser(add_help=False, argument_default=argparse.SUPPRESS)
    common.add_argument("--db", type=Path, help="Path to local plant_gene_functions.sqlite")
    common.add_argument("--release", help="Pin a specific release version (e.g. v4.0)")
    common.add_argument("--refresh-db", action="store_true", help="Re-download cached DB")
    ap = argparse.ArgumentParser(prog="plantpheno", description=__doc__, parents=[common])
    sub = ap.add_subparsers(dest="cmd", required=True)

    p_lu = sub.add_parser("lookup", parents=[common], help="Look up one or more gene IDs or symbols")
    p_lu.add_argument("terms", nargs="+")
    p_lu.add_argument("--species", default=None)
    p_lu.add_argument("--json", action="store_true")

    p_an = sub.add_parser(
        "annotate",
        parents=[common],
        help="Annotate a TSV/CSV gene table, plain gene list, or BED file (.bed/.bed.gz)",
    )
    p_an.add_argument("input", help="Input .tsv, .csv, .txt, .bed (optionally .gz)")
    p_an.add_argument("--out", "-o", default="", help="Output TSV path (stdout if omitted)")
    p_an.add_argument(
        "--id-col", default="", help="Column name containing gene IDs/symbols (default: first column)"
    )
    p_an.add_argument("--species", default=None)
    p_an.add_argument("--orthologs", help="Gene lists/tables only, default arabidopsis,rice (empty to skip)")
    p_an.add_argument("--papers", type=int, help="Top papers per gene in lists/tables (default 1)")
    p_an.add_argument("--trait", default="", help="Optional trait keyword highlight (BED mode)")
    p_an.add_argument(
        "--hide-templates", action="store_true", help="Hide no-evidence, TE and noncoding templates (BED mode)"
    )

    p_se = sub.add_parser("search", parents=[common], help="Full-text search across gene functions and phenotypes")
    p_se.add_argument("query")
    p_se.add_argument("--species", default=None)
    p_se.add_argument("--tier", default=None, help="Filter evidence tier (e.g. direct_literature)")
    p_se.add_argument("--limit", type=int, default=20)
    p_se.add_argument(
        "--raw-fts", action="store_true", help="Pass raw FTS5 query syntax (e.g. 'xylan AND brittle')"
    )
    p_se.add_argument("--json", action="store_true")

    p_iv = sub.add_parser(
        "interval",
        parents=[common],
        help="Find genes in a 1-based inclusive genomic interval (e.g. Chr1:100000-500000)",
    )
    p_iv.add_argument("region")
    p_iv.add_argument("--species", required=True)
    p_iv.add_argument("--trait", default="")
    p_iv.add_argument("--hide-templates", action="store_true")
    p_iv.add_argument(
        "--limit", type=int, default=None, help="Optional maximum number of genes to return (default: all)"
    )
    p_iv.add_argument("--json", action="store_true")

    p_or = sub.add_parser(
        "orthologs",
        parents=[common],
        help="List cross-species orthologs and their functions for a uniquely resolved gene",
    )
    p_or.add_argument("term")
    p_or.add_argument("--species", default=None)
    p_or.add_argument("--json", action="store_true")

    p_st = sub.add_parser(
        "status", parents=[common], help="Show active PlantPheno database path, release version, and counts"
    )
    p_st.add_argument("--json", action="store_true")

    sub.add_parser("mcp", parents=[common], help="Run STDIO MCP server for AI coding assistants")

    args = ap.parse_args(argv, namespace=argparse.Namespace(db=None, release=None, refresh_db=False))
    if args.db and (args.release or args.refresh_db):
        ap.error("--db cannot be combined with --release or --refresh-db")
    try:
        return _dispatch(args)
    except (
        ValueError,
        OSError,
        RuntimeError,
        sqlite3.Error,
        csv.Error,
        EOFError,
        OverflowError,
        zlib.error,
    ) as exc:
        ap.error(str(exc))


def _dispatch(args: argparse.Namespace) -> int:
    if args.cmd == "mcp":
        from plantpheno.mcp_server import run_mcp_server

        run_mcp_server(db_path=args.db, release=args.release, refresh=args.refresh_db)
        return 0

    with PlantPhenoDB(args.db, release=args.release, refresh=args.refresh_db) as db:
        if args.cmd == "status":
            info = {"db_path": str(db.db_path), "metadata": db.metadata()}
            if args.json:
                print(json.dumps(info, indent=2, ensure_ascii=False))
            else:
                meta = info["metadata"]
                print(f"DB path:  {info['db_path']}")
                print(f"Release:  {meta.get('release_version', '')} (generated {meta.get('generated_at', '')})")
                print(f"License:  {meta.get('license', '')}")
                print(f"Counts:   {json.dumps(meta.get('counts', {}))}")
            return 0

        if args.cmd == "lookup":
            results = []
            for term in args.terms:
                res = db.resolve(term, species=args.species)
                genes = [db.get_gene(m["species"], m["gene_id"]) for m in res["matches"][:10]]
                results.append({"resolution": res, "genes": [g for g in genes if g]})
            if args.json:
                print(json.dumps(results, indent=2, ensure_ascii=False))
            else:
                for item in results:
                    res = item["resolution"]
                    if res["status"] == "not_found":
                        print(f"{res['query']}: not found")
                    elif res["status"] in ("ambiguous", "multi_species"):
                        print(
                            f"{res['query']}: {res['status']} across {len(res['matches'])} genes (specify --species or canonical gene ID):"
                        )
                        for g in item["genes"]:
                            print(
                                f"  - {g['species']} {g['gene_id']} ({g['preferred_name']}): {g['function_phrase']}"
                            )
                    else:
                        for g in item["genes"]:
                            _print_gene(g)
            return 0

        if args.cmd == "annotate":
            return _cmd_annotate(db, args)

        if args.cmd == "search":
            hits = db.search(
                args.query, species=args.species, tier=args.tier, limit=args.limit, raw_fts=args.raw_fts
            )
            if args.json:
                print(json.dumps(hits, indent=2, ensure_ascii=False))
            else:
                for h in hits:
                    print(
                        f"{h['species']}\t{h['gene_id']}\t{h['preferred_name']}\t[{h['evidence_tier']}]\t{h['function_phrase']}"
                    )
            return 0

        if args.cmd == "interval":
            chrom, start, end = _parse_interval(args.region)
            res = db.interval_with_meta(
                args.species,
                chrom,
                start,
                end,
                trait=args.trait,
                hide_templates=args.hide_templates,
                limit=args.limit,
            )
            if args.json:
                print(json.dumps(res, indent=2, ensure_ascii=False))
            else:
                if res["truncated"]:
                    print(
                        f"Showing {res['returned']:,} of {res['total_matched']:,} matching genes (increase --limit or omit it for all).",
                        file=sys.stderr,
                    )
                for h in res["matches"]:
                    flag = " *TRAIT*" if h.get("trait_match") else ""
                    print(
                        f"{h['seqid']}:{h['start']}-{h['end']}\t{h['gene_id']}\t{h['preferred_name']}\t[{h['evidence_tier']}]{flag}\t{h['function_phrase']}"
                    )
            return 0

        if args.cmd == "orthologs":
            res = db.resolve(args.term, species=args.species)
            if res["status"] == "not_found":
                if args.json:
                    print(
                        json.dumps(
                            {"status": "not_found", "candidates": [], "orthologs": []},
                            indent=2,
                            ensure_ascii=False,
                        )
                    )
                    return 2
                print(f"Not found: {args.term}", file=sys.stderr)
                return 2
            if res["status"] != "unique":
                cands = ", ".join(f"{m['species']}:{m['gene_id']}" for m in res["matches"][:10])
                if args.json:
                    print(
                        json.dumps(
                            {"status": res["status"], "candidates": res["matches"], "orthologs": []},
                            indent=2,
                            ensure_ascii=False,
                        )
                    )
                else:
                    print(
                        f"{args.term} is {res['status']} across {len(res['matches'])} genes ({cands}). Specify --species or a canonical gene ID.",
                        file=sys.stderr,
                    )
                return 2
            m = res["matches"][0]
            g = db.get_gene(m["species"], m["gene_id"])
            assert g is not None
            if args.json:
                print(
                    json.dumps(
                        {
                            "status": "unique",
                            "gene": {
                                "species": g["species"],
                                "gene_id": g["gene_id"],
                                "preferred_name": g["preferred_name"],
                            },
                            "orthologs": g["orthologs"],
                        },
                        indent=2,
                        ensure_ascii=False,
                    )
                )
            else:
                print(f"Orthologs of {g['species']} {g['gene_id']} ({g['preferred_name']}):")
                for o in g["orthologs"]:
                    print(
                        f"  [{o['ortholog_tier']}] {o['species']}\t{o['gene_id']}\t{o['preferred_name']}\t[{o['evidence_tier']}]\t{o['function_phrase']}"
                    )
            return 0
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
