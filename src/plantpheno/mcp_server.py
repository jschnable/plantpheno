"""STDIO MCP server exposing plant gene functions, phenotypes, key papers, and orthologs."""

import atexit
from pathlib import Path
from typing import Annotated, Any

from plantpheno.db import PlantPhenoDB

MAX_BATCH_IDS = 500


def run_mcp_server(*, db_path: Path | None = None, release: str | None = None, refresh: bool = False) -> None:
    try:
        try:
            from mcp.server.mcpserver import MCPServer as FastMCP
        except ImportError:
            from mcp.server.fastmcp import FastMCP
    except ImportError as exc:
        raise SystemExit(
            "MCP server requires optional dependency `mcp`: install with `pip install 'plantpheno[mcp]'`"
        ) from exc

    from pydantic import Field

    db_holder: dict[str, PlantPhenoDB | None] = {"db": None}

    def _get_db() -> PlantPhenoDB:
        if db_holder["db"] is None:
            db_holder["db"] = PlantPhenoDB(db_path, release=release, refresh=refresh)
        return db_holder["db"]

    def _cleanup() -> None:
        if db_holder["db"] is not None:
            try:
                db_holder["db"].close()
            finally:
                db_holder["db"] = None

    atexit.register(_cleanup)
    mcp = FastMCP("plantpheno")

    @mcp.tool()
    def get_release_info() -> dict[str, Any]:
        """Return loaded PlantPheno release version, provenance metadata, license info, and table counts."""
        db = _get_db()
        return {"db_path": str(db.db_path), "metadata": db.metadata()}

    @mcp.tool()
    def lookup_gene(term: str, species: str = "") -> dict[str, Any]:
        """Resolve a plant gene ID, legacy model ID, or symbol and return its function summary, mutant phenotypes, key papers, expression highlights, model notes, and cross-species orthologs."""
        db = _get_db()
        res = db.resolve(term, species=species or None)
        genes = [db.get_gene(m["species"], m["gene_id"]) for m in res["matches"][:6]]
        return {
            "resolution": res,
            "total_matches": len(res["matches"]),
            "truncated": len(res["matches"]) > 6,
            "genes": [g for g in genes if g],
        }

    @mcp.tool()
    def annotate_gene_list(
        gene_ids: Annotated[list[str], Field(max_length=MAX_BATCH_IDS)],
        species: str = "",
        ortholog_species: list[str] | None = None,
        n_papers: Annotated[int, Field(ge=0)] = 1,
    ) -> dict[str, Any]:
        """Batch-annotate up to 500 plant gene IDs or symbols with function summaries, evidence tiers, top papers, and ortholog function phrases."""
        if len(gene_ids) > MAX_BATCH_IDS:
            return {
                "error": f"Too many gene_ids ({len(gene_ids)} > {MAX_BATCH_IDS}). Split into batches of <= {MAX_BATCH_IDS}.",
                "max_batch_size": MAX_BATCH_IDS,
                "rows": [],
            }
        db = _get_db()
        ortho_tuple = ("arabidopsis", "rice") if ortholog_species is None else tuple(ortholog_species)
        rows = db.annotate_ids(
            gene_ids,
            species=species or None,
            ortholog_species=ortho_tuple,
            n_papers=max(0, int(n_papers)),
        )
        return {"input_count": len(gene_ids), "returned_count": len(rows), "rows": rows}

    @mcp.tool()
    def search_functions(
        query: str,
        species: str = "",
        evidence_tier: str = "",
        limit: Annotated[int, Field(ge=1, le=100)] = 20,
        raw_fts: bool = False,
    ) -> list[dict[str, Any]]:
        """Full-text FTS5 search across plant gene preferred names, phrases, sentences, and structured abstracts."""
        db = _get_db()
        safe_limit = max(1, min(int(limit), 100))
        return db.search(
            query,
            species=species or None,
            tier=evidence_tier or None,
            limit=safe_limit,
            raw_fts=raw_fts,
        )

    @mcp.tool()
    def interval_candidates(
        species: str,
        chromosome: str,
        start: Annotated[int, Field(ge=1)],
        end: Annotated[int, Field(ge=1)],
        trait_keyword: str = "",
        hide_templates: bool = True,
        limit: Annotated[int, Field(ge=1, le=2000)] = 500,
    ) -> dict[str, Any]:
        """List genes in a 1-based inclusive genomic interval (GWAS/QTL peak), reporting total matches and truncation."""
        db = _get_db()
        safe_limit = max(1, min(int(limit), 2000))
        return db.interval_with_meta(
            species,
            chromosome,
            start,
            end,
            trait=trait_keyword or None,
            hide_templates=hide_templates,
            limit=safe_limit,
        )

    @mcp.tool()
    def get_orthologs(term: str, species: str = "") -> dict[str, Any]:
        """Return cross-species syntenic, phylogenetic (OrthoFinder), RBH, and comparative orthologs for a uniquely resolved gene."""
        db = _get_db()
        res = db.resolve(term, species=species or None)
        if res["status"] != "unique":
            return {
                "status": res["status"],
                "message": "Specify species or a canonical gene ID to disambiguate."
                if res["matches"]
                else "Gene not found.",
                "candidates": res["matches"],
                "orthologs": [],
            }
        m = res["matches"][0]
        g = db.get_gene(m["species"], m["gene_id"])
        return {
            "status": "unique",
            "gene": {
                "species": m["species"],
                "gene_id": m["gene_id"],
                "preferred_name": g["preferred_name"] if g else "",
            },
            "orthologs": g["orthologs"] if g else [],
        }

    try:
        mcp.run()
    finally:
        atexit.unregister(_cleanup)
        _cleanup()
