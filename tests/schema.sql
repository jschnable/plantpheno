CREATE TABLE metadata (key TEXT PRIMARY KEY, value TEXT);
CREATE TABLE genes (
            species TEXT NOT NULL,
            gene_id TEXT NOT NULL,
            preferred_name TEXT NOT NULL DEFAULT '',
            evidence_tier TEXT NOT NULL DEFAULT '',
            n_primary_papers INTEGER NOT NULL DEFAULT 0,
            n_total_papers INTEGER NOT NULL DEFAULT 0,
            n_supplement_facts INTEGER NOT NULL DEFAULT 0,
            function_phrase TEXT NOT NULL DEFAULT '',
            function_sentence TEXT NOT NULL DEFAULT '',
            annotation_abstract TEXT NOT NULL DEFAULT '',
            model TEXT NOT NULL DEFAULT '',
            prompt_version TEXT NOT NULL DEFAULT '',
            packet_round INTEGER NOT NULL DEFAULT 1,
            PRIMARY KEY (species, gene_id)
        );
CREATE TABLE gene_aliases (
            species TEXT NOT NULL,
            alias TEXT NOT NULL,
            alias_norm TEXT NOT NULL,
            alias_norm_compact TEXT NOT NULL,
            alias_type TEXT NOT NULL DEFAULT '',
            gene_id TEXT NOT NULL,
            PRIMARY KEY (species, alias_norm)
        );
CREATE TABLE ambiguous_aliases (
            species TEXT NOT NULL,
            alias TEXT NOT NULL,
            alias_norm TEXT NOT NULL,
            alias_norm_compact TEXT NOT NULL,
            alias_type TEXT NOT NULL DEFAULT '',
            gene_id TEXT NOT NULL,
            PRIMARY KEY (species, alias_norm, gene_id)
        );
CREATE TABLE gene_locations (
            species TEXT NOT NULL,
            gene_id TEXT NOT NULL,
            seqid TEXT NOT NULL,
            seqid_norm TEXT NOT NULL,
            start INTEGER NOT NULL,
            end INTEGER NOT NULL,
            strand TEXT NOT NULL DEFAULT '',
            PRIMARY KEY (species, gene_id)
        );
CREATE TABLE gene_orthologs (
            source_species TEXT NOT NULL,
            source_gene_id TEXT NOT NULL,
            target_species TEXT NOT NULL,
            target_gene_id TEXT NOT NULL,
            ortholog_tier TEXT NOT NULL,
            relationship_type TEXT NOT NULL DEFAULT '',
            source TEXT NOT NULL DEFAULT '',
            PRIMARY KEY (source_species, source_gene_id, target_species, target_gene_id)
        );
CREATE TABLE gene_key_papers (
            species TEXT NOT NULL,
            gene_id TEXT NOT NULL,
            rank INTEGER NOT NULL,
            paper_id TEXT NOT NULL,
            pmid TEXT NOT NULL DEFAULT '',
            pmc_id TEXT NOT NULL DEFAULT '',
            doi TEXT NOT NULL DEFAULT '',
            authors TEXT NOT NULL DEFAULT '',
            title TEXT NOT NULL DEFAULT '',
            publication_year TEXT NOT NULL DEFAULT '',
            journal TEXT NOT NULL DEFAULT '',
            method TEXT NOT NULL DEFAULT '',
            category TEXT NOT NULL DEFAULT '',
            reason TEXT NOT NULL DEFAULT '',
            names_in_paper TEXT NOT NULL DEFAULT '',
            PRIMARY KEY (species, gene_id, rank)
        );
CREATE TABLE gene_papers (
            species TEXT NOT NULL,
            gene_id TEXT NOT NULL,
            paper_id TEXT NOT NULL,
            pmid TEXT NOT NULL DEFAULT '',
            pmc_id TEXT NOT NULL DEFAULT '',
            doi TEXT NOT NULL DEFAULT '',
            authors TEXT NOT NULL DEFAULT '',
            publication_year TEXT NOT NULL DEFAULT '',
            journal TEXT NOT NULL DEFAULT '',
            title TEXT NOT NULL DEFAULT '',
            names_in_paper TEXT NOT NULL DEFAULT '',
            PRIMARY KEY (species, gene_id, paper_id)
        );
CREATE TABLE gene_expression_highlights (
            species TEXT NOT NULL,
            gene_id TEXT NOT NULL,
            max_tpm REAL NOT NULL DEFAULT 0.0,
            top_tissues_json TEXT NOT NULL DEFAULT '[]',
            diurnal_peak TEXT NOT NULL DEFAULT '',
            enriched_cell_types_json TEXT NOT NULL DEFAULT '[]',
            PRIMARY KEY (species, gene_id)
        );
CREATE TABLE gene_model_notes (
            note_id TEXT PRIMARY KEY,
            species TEXT NOT NULL,
            gene_id TEXT NOT NULL,
            note_type TEXT NOT NULL,
            reference_accession TEXT NOT NULL DEFAULT '',
            partner_gene_id TEXT NOT NULL DEFAULT '',
            lesion_types TEXT NOT NULL DEFAULT '',
            summary_text TEXT NOT NULL DEFAULT '',
            source TEXT NOT NULL DEFAULT ''
        );
CREATE VIRTUAL TABLE gene_function_fts USING fts5(
            species UNINDEXED,
            gene_id UNINDEXED,
            preferred_name,
            function_phrase,
            function_sentence,
            annotation_abstract,
            content='genes',
            content_rowid='rowid',
            detail=none
        );
