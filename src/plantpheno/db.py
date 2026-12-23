"""Core SQLite reader, alias resolver, batch annotator, and cache manager for plantpheno."""

from __future__ import annotations

import contextlib
import gzip
import hashlib
import json
import os
import re
import sqlite3
import tempfile
import urllib.parse
import urllib.request
from collections.abc import Iterator
from pathlib import Path
from typing import Any

DEFAULT_DATA_ROOT = "https://data.schnablelab.org"
DEFAULT_CACHE_DIR = Path(os.environ.get("PLANTPHENO_CACHE_DIR", Path.home() / ".cache" / "plantpheno"))
USER_AGENT = "plantpheno/0.1"

SPECIES_ALIASES: dict[str, str] = {
    "maize": "zea_mays",
    "corn": "zea_mays",
    "zm": "zea_mays",
    "zea_mays": "zea_mays",
    "sorghum": "sorghum_bicolor",
    "sb": "sorghum_bicolor",
    "sorghum_bicolor": "sorghum_bicolor",
    "rice": "oryza_sativa",
    "os": "oryza_sativa",
    "oryza_sativa": "oryza_sativa",
    "setaria": "setaria_italica",
    "foxtail": "setaria_italica",
    "si": "setaria_italica",
    "setaria_italica": "setaria_italica",
    "arabidopsis": "arabidopsis_thaliana",
    "at": "arabidopsis_thaliana",
    "ath": "arabidopsis_thaliana",
    "arabidopsis_thaliana": "arabidopsis_thaliana",
    "chlamy": "chlamydomonas_reinhardtii",
    "chlamydomonas": "chlamydomonas_reinhardtii",
    "cre": "chlamydomonas_reinhardtii",
    "chlamydomonas_reinhardtii": "chlamydomonas_reinhardtii",
}

_SPECIES_ID_PATTERNS: tuple[tuple[re.Pattern[str], str], ...] = (
    (re.compile(r"^(?:Zm00001[a-z]{1,2}\d+|GRMZM\d+G\d+|AC\d+\.\d+_FG\d+)", re.IGNORECASE), "zea_mays"),
    (re.compile(r"^(?:Os\d{2}g\d{7}|LOC_Os\d{2}g\d{5})", re.IGNORECASE), "oryza_sativa"),
    (re.compile(r"^(?:Sobic\.(?:\d+G|K)\d+|Sb\d+g\d+)", re.IGNORECASE), "sorghum_bicolor"),
    (re.compile(r"^(?:Seita\.(?:\d+G|J)\d+|Si\d+m|SETIT_|Sevir\.)", re.IGNORECASE), "setaria_italica"),
    (re.compile(r"^AT[1-5CM]G\d{5}", re.IGNORECASE), "arabidopsis_thaliana"),
    (re.compile(r"^Cre\d{2}\.g\d+", re.IGNORECASE), "chlamydomonas_reinhardtii"),
)

_MODEL_ISOFORM_PATTERNS: tuple[re.Pattern[str], ...] = (
    re.compile(
        r"^(Sobic\.(?:\d+G|K)\d+|Seita\.(?:\d+G|J)\d+|Sevir\.\d+G\d+|Cre\d{2}\.g\d+)\.\d+(?:\.p)?$", re.IGNORECASE
    ),
    re.compile(r"^(AT[1-5CM]G\d{5}|LOC_Os\d{2}g\d{5})\.\d+$", re.IGNORECASE),
    re.compile(r"^(Zm00001[a-z]{1,2}\d+|GRMZM\d+G\d+|AC\d+\.\d+_FG\d+)(?:_[TP]\d+|\.\d+)$", re.IGNORECASE),
    re.compile(r"^(Os\d{2}g\d{7})-\d+$", re.IGNORECASE),
)

ANNOTATION_COLUMNS = (
    "query",
    "resolution_status",
    "release_version",
    "species",
    "gene_id",
    "preferred_name",
    "evidence_tier",
    "n_primary_papers",
    "function_phrase",
    "function_sentence",
    "top_papers",
    "orthologs",
    "candidates_if_ambiguous",
)
TEMPLATE_TIERS = frozenset({"no_evidence", "transposable_element", "non_protein_coding"})
REQUIRED_PUBLIC_TABLES = frozenset(
    {
        "metadata",
        "genes",
        "gene_aliases",
        "ambiguous_aliases",
        "gene_locations",
        "gene_orthologs",
        "gene_key_papers",
        "gene_papers",
        "gene_expression_highlights",
        "gene_model_notes",
        "gene_function_fts",
    }
)
_RELEASE_RE = re.compile(r"^v\d+(?:\.\d+)*(?:-[a-z0-9._-]+)?$", re.IGNORECASE)
# Split on underscores and non-word punctuation while retaining Unicode letters/digits
# so SQLite FTS5 (detail=none) never sees an underscore inside a quoted phrase token.
_FTS_TOKEN_RE = re.compile(r"[^\W_]+", re.UNICODE)


def normalize_species(value: str | None, *, strict: bool = False) -> str | None:
    if not value:
        return None
    key = re.sub(r"[\s\-]+", "_", value.strip().lower())
    if key in SPECIES_ALIASES:
        return SPECIES_ALIASES[key]
    if strict:
        valid = ", ".join(sorted(set(SPECIES_ALIASES.values())))
        raise ValueError(f"Unknown species {value!r}. Supported species: {valid}")
    return key


def infer_species(term: str) -> str | None:
    s = (term or "").strip()
    for pat, sp in _SPECIES_ID_PATTERNS:
        if pat.match(s):
            return sp
    return None


def compact_key(value: str) -> str:
    return re.sub(r"[^a-z0-9]", "", value.lower())


def normalize_seqid(value: str) -> str:
    seqid = (value or "").strip().lower()
    seqid = re.sub(r"^(chromosome|chrom|chr)", "", seqid)
    seqid = re.sub(r"^scaffold_([1-9])$", r"\1", seqid)
    seqid = seqid.lstrip("_0") or "0"
    return seqid


def bed_to_inclusive(bed_start: int, bed_end: int) -> tuple[int, int]:
    """Convert 0-based half-open BED [start, end) to 1-based inclusive [start + 1, end]."""
    s0, s1 = int(bed_start), int(bed_end)
    if s0 < 0 or s1 <= s0:
        raise ValueError(f"Invalid 0-based half-open BED interval: [{s0}, {s1})")
    return s0 + 1, s1


def _strip_isoform_candidates(norm: str) -> list[str]:
    """Only strip transcript/protein suffixes when the term matches a known gene-model grammar."""
    out = [norm]
    for pat in _MODEL_ISOFORM_PATTERNS:
        m = pat.match(norm)
        if m:
            base = m.group(1).lower()
            if base not in out:
                out.append(base)
    return out


def _sanitize_fts_query(query: str) -> str:
    """Convert arbitrary user text (including hyphens/punctuation) into safe FTS5 terms."""
    tokens = _FTS_TOKEN_RE.findall(query or "")
    if not tokens:
        return ""
    return " ".join(f'"{t}"' for t in tokens)


@contextlib.contextmanager
def _file_lock(lock_path: Path) -> Iterator[None]:
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a+", encoding="utf-8") as fh:
        try:
            import fcntl
        except ImportError:
            yield
        else:
            fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
            try:
                yield
            finally:
                fcntl.flock(fh.fileno(), fcntl.LOCK_UN)


def _fetch_bytes(url: str, *, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def _fetch_json(url: str, *, timeout: int = 30) -> tuple[dict[str, Any], bytes]:
    raw = _fetch_bytes(url, timeout=timeout)
    payload = json.loads(raw.decode("utf-8"))
    if not isinstance(payload, dict):
        raise ValueError(f"Expected a JSON object at {url}")
    return payload, raw


def _resolve_release_download(
    *,
    release: str | None = None,
    url: str | None = None,
    data_root: str | None = None,
    verify_checksum: bool = True,
) -> tuple[str, str, str | None, int | None, str | None]:
    """Return (cache_key, download_url, expected_sha256, expected_bytes, expected_release_version)."""
    explicit_rel = (release or "").strip()
    explicit_url = (url or "").strip()
    if not explicit_rel and not explicit_url:
        explicit_url = os.environ.get("PLANTPHENO_DB_URL", "").strip()
        if not explicit_url:
            explicit_rel = os.environ.get("PLANTPHENO_RELEASE", "").strip()

    if explicit_url:
        key = f"url_{hashlib.sha256(explicit_url.encode('utf-8')).hexdigest()[:16]}"
        expected_sha: str | None = None
        expected_bytes: int | None = None
        expected_ver: str | None = None
        if urllib.parse.urlsplit(explicit_url).path.endswith("/plant_gene_functions.sqlite.gz"):
            manifest_url = urllib.parse.urljoin(explicit_url, "manifest.json")
            try:
                manifest, _ = _fetch_json(manifest_url)
                expected_ver = str(manifest.get("release_version") or "") or None
                for f in manifest.get("files") or []:
                    if f.get("path") == "plant_gene_functions.sqlite.gz":
                        expected_sha = str(f.get("sha256") or "") or None
                        expected_bytes = int(f["bytes"]) if f.get("bytes") is not None else None
                        break
            except Exception as exc:
                if verify_checksum:
                    raise RuntimeError(
                        f"Cannot verify checksum for {explicit_url}: failed to load sibling {manifest_url} ({exc}). "
                        "Pass verify_checksum=False explicitly for unverified custom URLs."
                    ) from exc
        if verify_checksum and not expected_sha:
            raise RuntimeError(
                f"No SHA-256 checksum available for custom URL {explicit_url}. "
                "Pass verify_checksum=False explicitly to opt into unverified downloads."
            )
        return key, explicit_url, expected_sha, expected_bytes, expected_ver

    root = (data_root or os.environ.get("PLANTPHENO_DATA_ROOT") or DEFAULT_DATA_ROOT).rstrip("/")
    root_tag = "" if root == DEFAULT_DATA_ROOT else f"_{hashlib.sha256(root.encode('utf-8')).hexdigest()[:8]}"
    rel_ver = explicit_rel
    expected_manifest_sha: str | None = None
    if rel_ver:
        if not _RELEASE_RE.fullmatch(rel_ver):
            raise ValueError(f"Invalid release version: {rel_ver!r}")
        base_url = f"{root}/{rel_ver}"
    else:
        ptr, _ = _fetch_json(f"{root}/latest.json")
        rel_ver = str(ptr.get("release_version") or "").strip()
        if not rel_ver or not _RELEASE_RE.fullmatch(rel_ver):
            raise RuntimeError(f"Invalid release_version in {root}/latest.json: {ptr!r}")
        expected_base = f"{root}/{rel_ver}"
        raw_base = str(ptr.get("base_url") or expected_base).rstrip("/")
        if raw_base != expected_base:
            raise RuntimeError(
                f"latest.json base_url mismatch: expected {expected_base!r} for release {rel_ver!r}, got {raw_base!r}"
            )
        base_url = expected_base
        expected_manifest_sha = str(ptr.get("manifest_sha256") or "").strip() or None

    manifest, manifest_raw = _fetch_json(f"{base_url}/manifest.json")
    if verify_checksum and not explicit_rel:
        if not expected_manifest_sha:
            raise RuntimeError(f"latest.json at {root}/latest.json is missing manifest_sha256")
        actual_m_sha = hashlib.sha256(manifest_raw).hexdigest()
        if actual_m_sha != expected_manifest_sha:
            raise RuntimeError(
                f"manifest.json SHA-256 mismatch against latest.json: expected {expected_manifest_sha}, got {actual_m_sha}"
            )
    manifest_ver = str(manifest.get("release_version") or "").strip()
    if manifest_ver != rel_ver:
        raise RuntimeError(f"manifest.json release_version ({manifest_ver!r}) != expected release ({rel_ver!r})")
    expected_sha = None
    expected_bytes = None
    for f in manifest.get("files") or []:
        if f.get("path") == "plant_gene_functions.sqlite.gz":
            expected_sha = str(f.get("sha256") or "").strip() or None
            expected_bytes = int(f["bytes"]) if f.get("bytes") is not None else None
            break
    if verify_checksum and (not expected_sha or not expected_bytes):
        raise RuntimeError(
            f"manifest.json at {base_url}/manifest.json is missing SHA-256/size for plant_gene_functions.sqlite.gz"
        )
    return (
        f"{rel_ver}{root_tag}",
        f"{base_url}/plant_gene_functions.sqlite.gz",
        expected_sha,
        expected_bytes,
        rel_ver,
    )


REQUIRED_TABLE_COLUMNS: dict[str, set[str]] = {
    "metadata": {"key", "value"},
    "genes": {
        "species",
        "gene_id",
        "preferred_name",
        "evidence_tier",
        "n_primary_papers",
        "n_total_papers",
        "n_supplement_facts",
        "function_phrase",
        "function_sentence",
        "annotation_abstract",
        "model",
        "prompt_version",
        "packet_round",
    },
    "gene_aliases": {"species", "alias", "alias_norm", "alias_norm_compact", "alias_type", "gene_id"},
    "ambiguous_aliases": {"species", "alias", "alias_norm", "alias_norm_compact", "alias_type", "gene_id"},
    "gene_locations": {"species", "gene_id", "seqid", "seqid_norm", "start", "end", "strand"},
    "gene_orthologs": {
        "source_species",
        "source_gene_id",
        "target_species",
        "target_gene_id",
        "ortholog_tier",
        "relationship_type",
        "source",
    },
    "gene_key_papers": {
        "species",
        "gene_id",
        "rank",
        "paper_id",
        "pmid",
        "pmc_id",
        "doi",
        "authors",
        "title",
        "publication_year",
        "journal",
        "method",
        "category",
        "reason",
        "names_in_paper",
    },
    "gene_papers": {
        "species",
        "gene_id",
        "paper_id",
        "pmid",
        "pmc_id",
        "doi",
        "authors",
        "publication_year",
        "journal",
        "title",
        "names_in_paper",
    },
    "gene_expression_highlights": {
        "species",
        "gene_id",
        "max_tpm",
        "top_tissues_json",
        "diurnal_peak",
        "enriched_cell_types_json",
    },
    "gene_model_notes": {
        "note_id",
        "species",
        "gene_id",
        "note_type",
        "reference_accession",
        "partner_gene_id",
        "lesion_types",
        "summary_text",
        "source",
    },
    "gene_function_fts": {
        "species",
        "gene_id",
        "preferred_name",
        "function_phrase",
        "function_sentence",
        "annotation_abstract",
    },
}


def _validate_sqlite_file(path: Path, *, expected_version: str | None = None) -> None:
    if not path.is_file() or path.stat().st_size < 100:
        raise RuntimeError(f"Downloaded database is empty or missing: {path}")
    with path.open("rb") as fh:
        header = fh.read(16)
    if header != b"SQLite format 3\x00":
        raise RuntimeError(f"Downloaded file is not a valid SQLite 3 database: {path}")
    conn = sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True)
    try:
        chk = conn.execute("PRAGMA quick_check").fetchone()
        if not chk or chk[0] != "ok":
            raise RuntimeError(f"SQLite quick_check failed: {chk}")
        tables = {str(r[0]) for r in conn.execute("SELECT name FROM sqlite_master WHERE type='table'")}
        missing = sorted(REQUIRED_PUBLIC_TABLES - tables)
        if missing:
            raise RuntimeError(f"Downloaded database missing required tables: {missing}")
        for tbl, req_cols in REQUIRED_TABLE_COLUMNS.items():
            cols = {str(r[1]) for r in conn.execute(f"PRAGMA table_info({tbl})")}
            miss_cols = sorted(req_cols - cols)
            if miss_cols:
                raise RuntimeError(f"Database table {tbl} missing required columns: {miss_cols}")
        # Verify FTS5 virtual table is readable and queryable in this SQLite build
        conn.execute("SELECT rowid FROM gene_function_fts WHERE gene_function_fts MATCH 'gene' LIMIT 1").fetchall()
        n_genes = conn.execute("SELECT COUNT(*) FROM genes").fetchone()[0]
        if int(n_genes) <= 0:
            raise RuntimeError("Downloaded PlantPheno database contains 0 genes.")
        if expected_version:
            row = conn.execute("SELECT value FROM metadata WHERE key = 'release_version'").fetchone()
            actual_ver = str(row[0]) if row else ""
            if actual_ver != expected_version:
                raise RuntimeError(
                    f"Downloaded SQLite metadata release_version ({actual_ver!r}) != expected ({expected_version!r})"
                )
    finally:
        conn.close()


def _verified_receipt_path(sqlite_path: Path) -> Path:
    return sqlite_path.parent / ".verified.json"


def _cache_stamp(path: Path) -> dict[str, int]:
    st = path.stat()
    return {"size": st.st_size, "mtime_ns": st.st_mtime_ns, "ctime_ns": st.st_ctime_ns, "inode": st.st_ino}


def _write_verified_receipt(sqlite_path: Path, expected_version: str | None, digest: str | None) -> None:
    rec = {**_cache_stamp(sqlite_path), "release_version": expected_version or "", "archive_sha256": digest}
    _verified_receipt_path(sqlite_path).write_text(json.dumps(rec) + "\n", encoding="utf-8")


def _cached_sqlite_is_valid(
    sqlite_path: Path,
    expected_version: str | None = None,
    *,
    verify_checksum: bool = True,
    expected_sha: str | None = None,
) -> bool:
    # A structurally valid SQLite file alone cannot prove archive provenance.
    try:
        rec = json.loads(_verified_receipt_path(sqlite_path).read_text(encoding="utf-8"))
        if not isinstance(rec, dict) or not sqlite_path.is_file():
            return False
        if expected_version and rec.get("release_version") != expected_version:
            return False
        if verify_checksum:
            digest = rec.get("archive_sha256")
            if not isinstance(digest, str) or not re.fullmatch("[0-9a-f]{64}", digest):
                return False
            if expected_sha and digest != expected_sha:
                return False
        return all(rec.get(k) == v for k, v in _cache_stamp(sqlite_path).items())
    except (OSError, ValueError):
        return False


def ensure_local_db(
    db_path: Path | None = None,
    *,
    release: str | None = None,
    url: str | None = None,
    refresh: bool = False,
    verify_checksum: bool = True,
) -> Path:
    """Return path to local unified SQLite DB, downloading, verifying, and caching if needed."""
    if db_path is not None:
        if not db_path.is_file():
            raise FileNotFoundError(f"Database not found: {db_path}")
        return db_path

    # Explicit --release or url takes precedence over PLANTPHENO_DB env var
    if not release and not url:
        env_db = os.environ.get("PLANTPHENO_DB", "").strip()
        if env_db:
            p = Path(env_db).expanduser()
            if not p.is_file():
                raise FileNotFoundError(f"PLANTPHENO_DB points to nonexistent file: {p}")
            return p

    cache_dir = Path(os.environ.get("PLANTPHENO_CACHE_DIR", DEFAULT_CACHE_DIR)).expanduser()
    cache_dir.mkdir(parents=True, exist_ok=True)

    # Fast offline reuse when an explicit release is already cached
    root = (os.environ.get("PLANTPHENO_DATA_ROOT") or DEFAULT_DATA_ROOT).rstrip("/")
    root_tag = "" if root == DEFAULT_DATA_ROOT else f"_{hashlib.sha256(root.encode('utf-8')).hexdigest()[:8]}"
    if not release and not url:
        url = os.environ.get("PLANTPHENO_DB_URL", "").strip()
    pinned_rel = (release or ("" if url else os.environ.get("PLANTPHENO_RELEASE", ""))).strip()
    if pinned_rel and not url and not refresh:
        if not _RELEASE_RE.fullmatch(pinned_rel):
            raise ValueError(f"Invalid release version: {pinned_rel!r}")
        pinned_cached = cache_dir / f"{pinned_rel}{root_tag}" / "plant_gene_functions.sqlite"
        if _cached_sqlite_is_valid(pinned_cached, expected_version=pinned_rel, verify_checksum=verify_checksum):
            return pinned_cached

    cache_key, target_url, expected_sha, expected_bytes, expected_ver = _resolve_release_download(
        release=release,
        url=url,
        verify_checksum=verify_checksum,
    )
    target_dir = cache_dir / cache_key
    target_dir.mkdir(parents=True, exist_ok=True)
    cached = target_dir / "plant_gene_functions.sqlite"
    if not refresh and _cached_sqlite_is_valid(
        cached, expected_ver, verify_checksum=verify_checksum, expected_sha=expected_sha
    ):
        return cached

    lock_path = target_dir / ".download.lock"
    with _file_lock(lock_path):
        if not refresh and _cached_sqlite_is_valid(
            cached, expected_ver, verify_checksum=verify_checksum, expected_sha=expected_sha
        ):
            return cached
        raw_tmp_fd, raw_tmp_str = tempfile.mkstemp(prefix=".dl_", suffix=".tmp", dir=str(target_dir))
        os.close(raw_tmp_fd)
        raw_tmp = Path(raw_tmp_str)
        sq_tmp_fd, sq_tmp_str = tempfile.mkstemp(prefix=".sq_", suffix=".sqlite.tmp", dir=str(target_dir))
        os.close(sq_tmp_fd)
        sq_tmp = Path(sq_tmp_str)
        try:
            req = urllib.request.Request(target_url, headers={"User-Agent": USER_AGENT})
            hasher = hashlib.sha256()
            n_bytes = 0
            with urllib.request.urlopen(req, timeout=300) as resp, raw_tmp.open("wb") as rfh:
                while True:
                    chunk = resp.read(1 << 20)
                    if not chunk:
                        break
                    n_bytes += len(chunk)
                    hasher.update(chunk)
                    rfh.write(chunk)
            if verify_checksum:
                if expected_bytes is not None and n_bytes != expected_bytes:
                    raise RuntimeError(
                        f"Byte size mismatch downloading {target_url}: expected {expected_bytes}, got {n_bytes}"
                    )
                if not expected_sha:
                    raise RuntimeError(f"Missing expected SHA-256 for {target_url}")
                actual_sha = hasher.hexdigest()
                if actual_sha != expected_sha:
                    raise RuntimeError(
                        f"SHA-256 mismatch downloading {target_url}: expected {expected_sha}, got {actual_sha}"
                    )
            is_gz = urllib.parse.urlsplit(target_url).path.endswith(".gz")
            if is_gz:
                with gzip.open(raw_tmp, "rb") as gfh, sq_tmp.open("wb") as sfh:
                    while True:
                        chunk = gfh.read(1 << 20)
                        if not chunk:
                            break
                        sfh.write(chunk)
            else:
                raw_tmp.replace(sq_tmp)
            _validate_sqlite_file(sq_tmp, expected_version=expected_ver)
            sq_tmp.replace(cached)
            _write_verified_receipt(cached, expected_ver, expected_sha if verify_checksum else None)
        finally:
            for p in (raw_tmp, sq_tmp):
                if p.exists():
                    try:
                        p.unlink()
                    except OSError:
                        pass
    return cached


class PlantPhenoDB:
    """Read-only interface to the unified multi-species plant gene database."""

    def __init__(
        self,
        db_path: Path | None = None,
        *,
        release: str | None = None,
        url: str | None = None,
        refresh: bool = False,
    ):
        self.db_path = ensure_local_db(db_path, release=release, url=url, refresh=refresh)
        self.conn = sqlite3.connect(self.db_path.resolve().as_uri() + "?mode=ro", uri=True)
        self.conn.row_factory = sqlite3.Row

    def close(self) -> None:
        self.conn.close()

    def __enter__(self) -> PlantPhenoDB:
        return self

    def __exit__(self, *_exc: object) -> None:
        self.close()

    def metadata(self) -> dict[str, Any]:
        out: dict[str, Any] = {}
        for row in self.conn.execute("SELECT key, value FROM metadata"):
            val = row["value"]
            try:
                out[row["key"]] = json.loads(val)
            except (TypeError, ValueError):
                out[row["key"]] = val
        return out

    def _query_alias_tables(
        self,
        *,
        species: str | None,
        column: str,
        value: str,
    ) -> list[dict[str, Any]]:
        """Query both gene_aliases and ambiguous_aliases on one indexed column and deduplicate by (species, gene_id)."""
        by_gene: dict[tuple[str, str], dict[str, Any]] = {}
        for tbl in ("gene_aliases", "ambiguous_aliases"):
            if species:
                rows = self.conn.execute(
                    f"""
                    SELECT species, gene_id, alias, alias_type
                    FROM {tbl}
                    WHERE species = ? AND {column} = ?
                    ORDER BY species, gene_id
                    """,
                    (species, value),
                ).fetchall()
            else:
                rows = self.conn.execute(
                    f"""
                    SELECT species, gene_id, alias, alias_type
                    FROM {tbl}
                    WHERE {column} = ?
                    ORDER BY species, gene_id
                    """,
                    (value,),
                ).fetchall()
            for r in rows:
                key = (str(r["species"]), str(r["gene_id"]))
                if key not in by_gene:
                    by_gene[key] = dict(r)
        return [by_gene[k] for k in sorted(by_gene)]

    def resolve(self, term: str, *, species: str | None = None) -> dict[str, Any]:
        """Resolve a gene ID, legacy model ID, or gene symbol (deduplicated by gene; explicit ambiguity)."""
        raw = (term or "").strip()
        sp = normalize_species(species, strict=True)
        if not raw:
            return {"query": raw, "status": "not_found", "match_mode": "none", "matches": []}

        cands = _strip_isoform_candidates(raw.lower())
        # Pass 1: exact normalized spelling (preserves punctuation distinctions like APX-3 vs apx3)
        for cand in cands:
            matches = self._query_alias_tables(species=sp, column="alias_norm", value=cand)
            if matches:
                return self._finalize_resolution(raw, matches, match_mode="exact")

        # Pass 2: compact alphanumeric fallback (only if exact match found nothing)
        for cand in cands:
            ck = compact_key(cand)
            if not ck:
                continue
            matches = self._query_alias_tables(species=sp, column="alias_norm_compact", value=ck)
            if matches:
                return self._finalize_resolution(raw, matches, match_mode="compact")

        return {"query": raw, "status": "not_found", "match_mode": "none", "matches": []}

    @staticmethod
    def _finalize_resolution(raw: str, matches: list[dict[str, Any]], *, match_mode: str) -> dict[str, Any]:
        if len(matches) == 1:
            status = "unique"
        else:
            distinct_species = {m["species"] for m in matches}
            status = "ambiguous" if len(distinct_species) == 1 else "multi_species"
        return {"query": raw, "status": status, "match_mode": match_mode, "matches": matches}

    def get_gene(self, species: str, gene_id: str) -> dict[str, Any] | None:
        sp = normalize_species(species, strict=True) or species
        row = self.conn.execute(
            "SELECT * FROM genes WHERE species = ? AND gene_id = ?",
            (sp, gene_id),
        ).fetchone()
        if not row:
            return None
        loc = self.conn.execute(
            "SELECT seqid, start, end, strand FROM gene_locations WHERE species = ? AND gene_id = ?",
            (sp, gene_id),
        ).fetchone()
        papers = [
            dict(r)
            for r in self.conn.execute(
                "SELECT rank, paper_id, pmid, pmc_id, doi, authors, title, publication_year, journal, method, category, reason, names_in_paper "
                "FROM gene_key_papers WHERE species = ? AND gene_id = ? ORDER BY rank",
                (sp, gene_id),
            )
        ]
        orthologs = [
            dict(r)
            for r in self.conn.execute(
                """
                SELECT o.target_species AS species, o.target_gene_id AS gene_id, o.ortholog_tier,
                       o.relationship_type, o.source,
                       g.preferred_name, g.evidence_tier, g.n_primary_papers, g.function_phrase
                FROM gene_orthologs o
                JOIN genes g ON g.species = o.target_species AND g.gene_id = o.target_gene_id
                WHERE o.source_species = ? AND o.source_gene_id = ?
                ORDER BY CASE
                           WHEN o.ortholog_tier = 'syntenic' THEN 1
                           WHEN o.ortholog_tier = 'phylogenetic' AND o.relationship_type = 'orthofinder_1to1' THEN 2
                           WHEN o.ortholog_tier = 'rbh' THEN 3
                           WHEN o.ortholog_tier = 'phylogenetic' THEN 4
                           WHEN o.ortholog_tier = 'comparative' THEN 5
                           ELSE 6
                         END,
                         g.n_primary_papers DESC, o.target_species, o.target_gene_id
                """,
                (sp, gene_id),
            )
        ]
        expr_row = self.conn.execute(
            "SELECT max_tpm, top_tissues_json, diurnal_peak, enriched_cell_types_json "
            "FROM gene_expression_highlights WHERE species = ? AND gene_id = ?",
            (sp, gene_id),
        ).fetchone()
        expression = None
        if expr_row:
            expression = {
                "max_tpm": expr_row["max_tpm"],
                "top_tissues": json.loads(expr_row["top_tissues_json"] or "[]"),
                "diurnal_peak": expr_row["diurnal_peak"],
                "enriched_cell_types": json.loads(expr_row["enriched_cell_types_json"] or "[]"),
            }
        model_notes = [
            dict(r)
            for r in self.conn.execute(
                "SELECT note_id, note_type, reference_accession, partner_gene_id, lesion_types, summary_text, source "
                "FROM gene_model_notes WHERE species = ? AND gene_id = ? ORDER BY note_type, partner_gene_id",
                (sp, gene_id),
            )
        ]
        return {
            **dict(row),
            "location": dict(loc) if loc else None,
            "key_papers": papers,
            "orthologs": orthologs,
            "expression": expression,
            "model_notes": model_notes,
        }

    def search(
        self,
        query: str,
        *,
        species: str | None = None,
        tier: str | None = None,
        limit: int = 20,
        raw_fts: bool = False,
    ) -> list[dict[str, Any]]:
        fts_query = (query or "").strip() if raw_fts else _sanitize_fts_query(query)
        if not fts_query:
            return []
        safe_limit = int(limit)
        if safe_limit < 1:
            raise ValueError("limit must be positive")
        sp = normalize_species(species, strict=True)
        clauses = ["gene_function_fts MATCH ?"]
        params: list[Any] = [fts_query]
        if sp:
            clauses.append("g.species = ?")
            params.append(sp)
        if tier:
            clauses.append("g.evidence_tier = ?")
            params.append(tier)
        params.append(safe_limit)
        rows = self.conn.execute(
            f"""
            SELECT g.species, g.gene_id, g.preferred_name, g.evidence_tier,
                   g.n_primary_papers, g.function_phrase, g.function_sentence,
                   bm25(gene_function_fts) AS rank
            FROM gene_function_fts
            JOIN genes g ON g.rowid = gene_function_fts.rowid
            WHERE {" AND ".join(clauses)}
            ORDER BY rank, g.species, g.gene_id
            LIMIT ?
            """,
            params,
        ).fetchall()
        return [dict(r) for r in rows]

    def interval_with_meta(
        self,
        species: str,
        chrom: str,
        start: int,
        end: int,
        *,
        trait: str | None = None,
        hide_templates: bool = False,
        limit: int | None = None,
    ) -> dict[str, Any]:
        """Query genes overlapping a 1-based inclusive interval, returning total count and truncation status."""
        sp = normalize_species(species, strict=True) or species
        s0, s1 = int(start), int(end)
        if not sp or not chrom.strip() or s0 < 1 or s1 < s0:
            raise ValueError("Expected species, chromosome and 1-based inclusive coordinates (1 <= start <= end)")
        seq_norm = normalize_seqid(chrom)
        clauses = ["l.species = ?", "l.seqid_norm = ?", "l.start <= ?", "l.end >= ?"]
        params: list[Any] = [sp, seq_norm, s1, s0]
        if hide_templates:
            ph = ",".join("?" * len(TEMPLATE_TIERS))
            clauses.append(f"g.evidence_tier NOT IN ({ph})")
            params.extend(sorted(TEMPLATE_TIERS))
        where_sql = " AND ".join(clauses)

        total_matched = int(
            self.conn.execute(
                f"""
                SELECT COUNT(*)
                FROM gene_locations l
                JOIN genes g ON g.species = l.species AND g.gene_id = l.gene_id
                WHERE {where_sql}
                """,
                params,
            ).fetchone()[0]
        )

        limit_sql = ""
        query_params = list(params)
        if limit is not None:
            safe_limit = int(limit)
            if safe_limit < 1:
                raise ValueError("limit must be positive")
            limit_sql = "LIMIT ?"
            query_params.append(safe_limit)

        rows = self.conn.execute(
            f"""
            SELECT l.seqid, l.start, l.end, l.strand,
                   g.species, g.gene_id, g.preferred_name, g.evidence_tier,
                   g.n_primary_papers, g.function_phrase, g.function_sentence, g.annotation_abstract
            FROM gene_locations l
            JOIN genes g ON g.species = l.species AND g.gene_id = l.gene_id
            WHERE {where_sql}
            ORDER BY l.start, l.end, g.gene_id
            {limit_sql}
            """,
            query_params,
        ).fetchall()
        out: list[dict[str, Any]] = []
        trait_l = (trait or "").strip().lower()
        for r in rows:
            item = dict(r)
            if trait_l:
                blob = f"{item['preferred_name']} {item['function_phrase']} {item['function_sentence']} {item['annotation_abstract']}".lower()
                item["trait_match"] = trait_l in blob
            item.pop("annotation_abstract", None)
            out.append(item)
        return {
            "species": sp,
            "chromosome": chrom,
            "start": s0,
            "end": s1,
            "total_matched": total_matched,
            "returned": len(out),
            "truncated": total_matched > len(out),
            "matches": out,
        }

    def interval(
        self,
        species: str,
        chrom: str,
        start: int,
        end: int,
        *,
        trait: str | None = None,
        hide_templates: bool = False,
        limit: int | None = None,
    ) -> list[dict[str, Any]]:
        """Query genes overlapping a 1-based inclusive genomic interval (all genes by default)."""
        return self.interval_with_meta(
            species,
            chrom,
            start,
            end,
            trait=trait,
            hide_templates=hide_templates,
            limit=limit,
        )["matches"]

    @staticmethod
    def _format_paper_ref(p: dict[str, Any]) -> str:
        if p.get("doi"):
            ref = f"doi:{p['doi']}"
        elif p.get("pmid"):
            ref = f"PMID:{p['pmid']}"
        elif p.get("pmc_id"):
            ref = str(p["pmc_id"])
        else:
            ref = ""
        ref_str = f" [{ref}]" if ref else ""
        who = p.get("authors") or p.get("journal") or ""
        yr = f" ({p['publication_year']})" if p.get("publication_year") else ""
        return f"{who}{yr} {p.get('title', '')}{ref_str}".strip()

    def annotate_ids(
        self,
        terms: list[str],
        *,
        species: str | None = None,
        ortholog_species: tuple[str, ...] = (),
        n_papers: int = 1,
    ) -> list[dict[str, Any]]:
        if n_papers < 0:
            raise ValueError("n_papers must be nonnegative")
        norm_sp = normalize_species(species, strict=True)
        norm_ortho_sp = tuple(normalize_species(s, strict=True) or s for s in ortholog_species)
        rel_ver = str(self.metadata().get("release_version") or "")
        cache: dict[str, dict[str, Any]] = {}
        out: list[dict[str, Any]] = []
        for term in terms:
            if term in cache:
                out.append(dict(cache[term]))
                continue
            res = self.resolve(term, species=norm_sp)
            if res["status"] != "unique":
                cand_str = "; ".join(f"{m['species']}:{m['gene_id']}" for m in res["matches"])
                distinct_sp = {m["species"] for m in res["matches"]}
                sp_val = next(iter(distinct_sp)) if len(distinct_sp) == 1 else (norm_sp or "")
                rec = {
                    "query": term,
                    "resolution_status": res["status"],
                    "release_version": rel_ver,
                    "species": sp_val,
                    "gene_id": "",
                    "preferred_name": "",
                    "evidence_tier": "",
                    "n_primary_papers": "",
                    "function_phrase": "",
                    "function_sentence": "",
                    "top_papers": "",
                    "orthologs": "",
                    "candidates_if_ambiguous": cand_str,
                }
                cache[term] = rec
                out.append(dict(rec))
                continue

            m = res["matches"][0]
            sp_g, gid = m["species"], m["gene_id"]
            g = self.conn.execute(
                "SELECT species, gene_id, preferred_name, evidence_tier, n_primary_papers, function_phrase, function_sentence "
                "FROM genes WHERE species = ? AND gene_id = ?",
                (sp_g, gid),
            ).fetchone()
            assert g is not None
            papers_fmt = ""
            if n_papers > 0:
                p_rows = self.conn.execute(
                    "SELECT authors, journal, publication_year, title, doi, pmid, pmc_id "
                    "FROM gene_key_papers WHERE species = ? AND gene_id = ? ORDER BY rank LIMIT ?",
                    (sp_g, gid, int(n_papers)),
                ).fetchall()
                papers_fmt = "; ".join(self._format_paper_ref(dict(p)) for p in p_rows)

            orths_fmt = ""
            if norm_ortho_sp:
                ph = ",".join("?" * len(norm_ortho_sp))
                o_rows = self.conn.execute(
                    f"""
                    SELECT o.target_species AS species, o.target_gene_id AS gene_id, o.ortholog_tier,
                           g2.preferred_name, g2.function_phrase
                    FROM gene_orthologs o
                    JOIN genes g2 ON g2.species = o.target_species AND g2.gene_id = o.target_gene_id
                    WHERE o.source_species = ? AND o.source_gene_id = ? AND o.target_species IN ({ph})
                    ORDER BY CASE
                               WHEN o.ortholog_tier = 'syntenic' THEN 1
                               WHEN o.ortholog_tier = 'phylogenetic' AND o.relationship_type = 'orthofinder_1to1' THEN 2
                               WHEN o.ortholog_tier = 'rbh' THEN 3
                               WHEN o.ortholog_tier = 'phylogenetic' THEN 4
                               WHEN o.ortholog_tier = 'comparative' THEN 5
                               ELSE 6
                             END,
                             g2.n_primary_papers DESC, o.target_species, o.target_gene_id
                    """,
                    (sp_g, gid, *norm_ortho_sp),
                ).fetchall()
                orths_fmt = "; ".join(
                    f"{o['species']}:{o['gene_id']} ({o['preferred_name']}): {o['function_phrase']}"
                    for o in o_rows
                )

            rec = {
                "query": term,
                "resolution_status": "unique",
                "release_version": rel_ver,
                "species": g["species"],
                "gene_id": g["gene_id"],
                "preferred_name": g["preferred_name"],
                "evidence_tier": g["evidence_tier"],
                "n_primary_papers": g["n_primary_papers"],
                "function_phrase": g["function_phrase"],
                "function_sentence": g["function_sentence"],
                "top_papers": papers_fmt,
                "orthologs": orths_fmt,
                "candidates_if_ambiguous": "",
            }
            cache[term] = rec
            out.append(dict(rec))
        return out
