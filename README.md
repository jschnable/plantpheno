# plantpheno

Literature-first plant gene function, mutant phenotype, and cross-species ortholog lookup CLI, Python library, and MCP server covering Maize, Rice, Sorghum, Setaria, Arabidopsis, and Chlamydomonas.

## Quickstart

```bash
pip install plantpheno              # core CLI & Python library (zero external deps)
pip install "plantpheno[mcp]"       # includes STDIO MCP server for AI assistants
```

```bash
# Single gene lookup (auto-detects species from gene ID)
plantpheno lookup Zm00001eb054440
plantpheno lookup tb1 --species maize

# Annotate an RNA-seq DEG table or 0-based GWAS BED file in one command
plantpheno annotate degs.tsv --id-col gene_id --species maize --orthologs arabidopsis,rice -o degs_annotated.tsv
plantpheno annotate gwas_peaks.bed --species maize --trait flowering --hide-templates -o peak_candidates.tsv

# Search phenotypes/traits across all 6 species
plantpheno search "stomatal conductance" --tier direct_literature

# Walk cross-species orthologs
plantpheno orthologs Zm00001eb054440

# Check active cached release version and counts
plantpheno status

# Connect as an MCP server (Claude Desktop / Cursor / Gemini / Antigravity)
uvx --from "plantpheno[mcp]" plantpheno mcp
```

By default, `plantpheno` checks `https://data.schnablelab.org/latest.json`, downloads the pinned release's `plant_gene_functions.sqlite.gz`, verifies its SHA-256 against `manifest.json`, and caches the decompressed SQLite database under `~/.cache/plantpheno/<version>/`. Pass `--release v4.0`, `--db /path/to/plant_gene_functions.sqlite`, or set `PLANTPHENO_DB` / `PLANTPHENO_RELEASE` to pin a specific version or local file.

## Selecting a database

Python 3.10+ and SQLite with FTS5 are required. Global options work before or after the subcommand. For example, run `plantpheno --release v4.0 status --json` to populate a pinned cache, or `plantpheno --db ./plant_gene_functions.sqlite lookup tb1 --species maize --json` for offline use.

The [v4.0 manifest](https://data.schnablelab.org/v4.0/manifest.json) covers 208,421 genes. Allow about 2.2 GB free for the first download (418 MB compressed plus the database), and more for a refresh. Set `PLANTPHENO_CACHE_DIR` to change the cache location. The default path checks the manifest digest from `latest.json` on each invocation. A version pin trusts that version's HTTPS manifest and reuses an unchanged verified cache offline. Both paths check archive size and SHA-256 before installation. Cache hits check a local receipt and file attributes, without rehashing the database. Use `--refresh-db` to download and verify again. Local files are trusted and opened read-only.

Explicit options override environment settings. With no options, precedence is `PLANTPHENO_DB`, `PLANTPHENO_DB_URL` (archive with sibling manifest), `PLANTPHENO_RELEASE`, then latest. Set `PLANTPHENO_DATA_ROOT` for a compatible mirror.

## Query behavior

- Lookup checks both alias tables across species unless scoped. Exact normalized spelling wins, followed by known model suffix removal and then nonempty alphanumeric fallback. Ambiguous results retain candidate IDs. Lookup shows details for up to ten candidates. Orthologs requires a unique match and exits with code 2 otherwise.
- Search requires all words, ignoring punctuation. Use `--raw-fts` for FTS5 operators such as `'xylan OR brittle'`. The v4.0 index uses `detail=none`, which excludes multiword phrase and NEAR queries.
- `plantpheno interval 1:272330564-272332648 --species maize --limit 10 --json` uses **1-based inclusive** coordinates. BED input uses **0-based half-open** coordinates. Each overlapping gene produces a row with 1-based gene coordinates. No overlap produces no rows. `--trait` flags substring matches without filtering. `--hide-templates` removes no-evidence, transposable-element and noncoding tiers.
- Annotate accepts headered CSV/TSV, one ID per line, or BED by filename, including gzip input. For a single-column table specify `--id-col` to consume its header. Output is plain TSV. Lists and tables default to one key paper and Arabidopsis/rice orthologs. Use `--papers 0 --orthologs ""` to skip both. Unresolved rows retain their status and candidates.
- Lookup, search, orthologs, interval and status accept `--json`. Use `plantpheno COMMAND --help` for options.

## Python and MCP

```python
from plantpheno import PlantPhenoDB

with PlantPhenoDB(release="v4.0") as db:
    print(db.resolve("tb1", species="maize"))
    print(db.get_gene("maize", "Zm00001eb054440"))
    print(db.search("stomatal conductance", limit=5))
```

The stdio server exposes `get_release_info`, `lookup_gene` (six detailed records), `annotate_gene_list` (up to 500 IDs), `search_functions` (up to 100 hits), `interval_candidates` (1-based inclusive, templates hidden by default, up to 2,000 hits), and `get_orthologs`. Set a local database or pre-cache a pinned version to avoid first-call download delays.

## Development and licensing

From this directory, install with `python -m pip install -e ".[test,mcp]"` and run `python -m pytest`. Tests use a small synthetic database with the v4.0 SQLite schema. The Python package is MIT licensed. The separately downloaded [v4.0 data](https://data.schnablelab.org/v4.0/LICENSE.md) is released under CC0-1.0.
