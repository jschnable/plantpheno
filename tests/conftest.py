import os
import sqlite3
from pathlib import Path

import pytest


@pytest.fixture(autouse=True)
def isolate(monkeypatch, tmp_path):
    for key in list(os.environ):
        if key.startswith("PLANTPHENO_"):
            monkeypatch.delenv(key)
    monkeypatch.setenv("PLANTPHENO_CACHE_DIR", str(tmp_path / "cache"))


@pytest.fixture
def database(tmp_path, monkeypatch):
    path = tmp_path / "test #1.sqlite"
    c = sqlite3.connect(path)
    c.executescript(Path(__file__).with_name("schema.sql").read_text())
    c.executescript("""
        INSERT INTO metadata VALUES ('release_version','v4.0'),('counts','{"genes":3}');
        INSERT INTO genes(species,gene_id,preferred_name,evidence_tier,function_phrase,annotation_abstract) VALUES
        ('zea_mays','Zm00001eb054440','TB1','direct_literature','branching regulator','stomatal conductance'),
        ('zea_mays','M2','TB2','no_evidence','uncharacterized',''),
        ('oryza_sativa','R1','TB1','ortholog_inferred','branching factor','');
        INSERT INTO gene_function_fts(gene_function_fts) VALUES('rebuild');
        INSERT INTO gene_aliases SELECT species,gene_id,lower(gene_id),lower(gene_id),'gene_model_id',gene_id FROM genes;
        INSERT INTO gene_aliases VALUES
        ('zea_mays','TB1','tb1','tb1','gene_symbol','Zm00001eb054440'),
        ('oryza_sativa','TB1','tb1','tb1','gene_symbol','R1'),
        ('zea_mays','A-B','a-b','ab','synonym','M2'),
        ('zea_mays','AB','ab','ab','synonym','Zm00001eb054440'),
        ('zea_mays','X-Y','x-y','','synonym','M2'),
        ('oryza_sativa','Sb1g2x','sb1g2x','sb1g2x','synonym','R1');
        INSERT INTO ambiguous_aliases VALUES
        ('zea_mays','shared','shared','shared','synonym','M2'),
        ('zea_mays','shared','shared','shared','synonym','Zm00001eb054440');
        INSERT INTO gene_locations VALUES ('zea_mays','Zm00001eb054440','Chr01','1',10,20,'+'),
        ('zea_mays','M2','Chr01','1',21,30,'-');
        INSERT INTO gene_orthologs VALUES ('zea_mays','Zm00001eb054440','oryza_sativa','R1','syntenic','syntenic_ortholog','Dias');
        INSERT INTO gene_key_papers(species,gene_id,rank,paper_id,names_in_paper,title)
        VALUES('zea_mays','Zm00001eb054440',1,'p','tb1','Branching');
        INSERT INTO gene_expression_highlights VALUES('zea_mays','Zm00001eb054440',2,'[{"tissue":"leaf","tpm":2}]','ZT4','["root"]');
        INSERT INTO gene_model_notes(note_id,species,gene_id,note_type,summary_text)
        VALUES('n','zea_mays','M2','split_gene_model','Split');
    """)
    c.close()
    monkeypatch.setenv("PLANTPHENO_DB", str(path))
    return path
