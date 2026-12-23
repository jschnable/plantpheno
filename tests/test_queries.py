import csv
import gzip
import json

import pytest

from plantpheno import PlantPhenoDB, infer_species
from plantpheno.cli import main
from plantpheno.db import bed_to_inclusive


def test_aliases(database):
    with PlantPhenoDB() as db:
        assert infer_species("Seita.J000100") == "setaria_italica"
        assert db.resolve("Sb1g2x")["matches"][0]["species"] == "oryza_sativa"
        assert db.resolve(" tb1 ")["status"] == "multi_species"
        assert db.resolve("shared")["status"] == "ambiguous"
        assert db.resolve("sh-ared")["status"] == "ambiguous"
        assert db.resolve("a-b")["matches"][0]["gene_id"] == "M2"
        assert db.resolve("A.B")["status"] == "ambiguous"
        assert db.resolve("xy")["status"] == "not_found"
        assert db.resolve("tb1.1")["status"] == "not_found"
        assert db.resolve("Zm00001eb054440_T001")["status"] == "unique"
        rows = db.annotate_ids(["tb1", "shared", "missing", "tb1"], species="Zea mays", ortholog_species=("rice",))
        assert rows[0] == rows[3] and "R1" in rows[0]["orthologs"] and "Branching" in rows[0]["top_papers"]
        assert "M2" in rows[1]["candidates_if_ambiguous"] and not rows[1]["gene_id"]
        assert rows[2]["resolution_status"] == "not_found"


@pytest.mark.parametrize(
    "start,end,expected", [(0, 9, 0), (9, 10, 1), (19, 20, 1), (20, 21, 1), (30, 31, 0), (0, 30, 2)]
)
def test_overlap(database, start, end, expected):
    with PlantPhenoDB() as db:
        result = db.interval_with_meta(
            "maize", "chromosome01", *bed_to_inclusive(start, end), limit=1, trait="stomatal"
        )
        assert result["total_matched"] == expected
        assert result["truncated"] == (expected > 1)
        assert len(db.interval("maize", "1", 10, 30, hide_templates=True)) == 1


@pytest.mark.parametrize(
    "args",
    [
        ["status"],
        ["lookup", "tb1", "--species", "maize"],
        ["search", "stomatal_conductance", "--tier", "direct_literature"],
        ["interval", "Chr1:10-30", "--species", "maize", "--trait", "stomatal", "--limit", "1"],
        ["orthologs", "tb1", "--species", "zm"],
    ],
)
def test_cli(database, args, capsys):
    assert main([*args, "--db", str(database), "--json"]) == 0
    data = json.loads(capsys.readouterr().out)
    if args[0] == "status":
        assert data["metadata"]["counts"]["genes"] == 3
    if args[0] == "lookup":
        gene = data[0]["genes"][0]
        assert gene["key_papers"][0]["names_in_paper"] == "tb1"
        assert gene["expression"]["top_tissues"][0]["tpm"] == 2
    if args[0] == "search":
        assert data[0]["preferred_name"] == "TB1"
    if args[0] == "interval":
        assert data["truncated"] and data["matches"][0]["trait_match"]
    if args[0] == "orthologs":
        assert data["orthologs"][0]["gene_id"] == "R1"


@pytest.mark.parametrize(
    "args",
    [
        ["interval", "1:0-10", "--species", "maize"],
        ["interval", "1:30-10", "--species", "maize"],
        ["lookup", "x", "--species", "unknown"],
        ["search", "x", "--limit", "0"],
        ["search", '"invalid', "--raw-fts"],
        ["status", "--release", "v4.0"],
    ],
)
def test_errors(database, args):
    with pytest.raises(SystemExit) as exc:
        main(["--db", str(database), *args])
    assert exc.value.code == 2


def test_fts_and_ambiguity(database, capsys):
    with PlantPhenoDB() as db:
        assert db.search("!!!") == []
        assert len(db.search("branching AND regulator", raw_fts=True)) == 1
        assert db.search("stomatal-conductance", species="rice") == []
        assert db.get_gene("maize", "M2")["model_notes"][0]["note_id"] == "n"
    assert main(["orthologs", "tb1", "--json"]) == 2
    assert len(json.loads(capsys.readouterr().out)["candidates"]) == 2


@pytest.mark.parametrize("content,expected", [("1 9 10", "TB1"), ("1 20 21", "TB2"), ("1 0 9", None)])
def test_bed(database, tmp_path, content, expected, capsys):
    path = tmp_path / "peaks.bed.gz"
    path.write_bytes(gzip.compress(("#comment\ntrack name=test\n" + content).encode()))
    assert main(["annotate", str(path), "--species", "zm", "--trait", "stomatal"]) == 0
    reader = csv.DictReader(capsys.readouterr().out.splitlines(), delimiter="\t")
    assert "trait_match" in reader.fieldnames
    assert [r["preferred_name"] for r in reader] == ([expected] if expected else [])


@pytest.mark.parametrize("content", ["1 -1 10", "1 1 1", "1 5 3", "1 9"])
def test_bad_bed(database, tmp_path, content):
    path = tmp_path / "bad.bed"
    path.write_text(content)
    with pytest.raises(SystemExit):
        main(["annotate", str(path), "--species", "zm"])


@pytest.mark.parametrize("content", ["id\ntb1\n", 'id,text\ntb1,"a\nb"\n', "id\tx\ntb1\t2\n"])
def test_table(database, tmp_path, content):
    path = tmp_path / "genes.csv"
    path.write_text(content)
    out = tmp_path / "out.tsv"
    args = ["annotate", str(path), "--id-col", "id", "--species", "maize", "-o"]
    assert main(args + [str(out)]) == 0
    with out.open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    assert len(rows) == 1 and rows[0]["pp_preferred_name"] == "TB1"
    for target in [path, database]:
        with pytest.raises(SystemExit):
            main(args + [str(target)])


def test_plain_list(database, tmp_path, capsys):
    path = tmp_path / "ids.txt"
    path.write_text("tb1\nshared\ntb1\n")
    assert main(["annotate", str(path), "--species", "zm", "--papers", "0", "--orthologs", ""]) == 0
    rows = list(csv.DictReader(capsys.readouterr().out.splitlines(), delimiter="\t"))
    assert [r["resolution_status"] for r in rows] == ["unique", "ambiguous", "unique"]
    assert not rows[0]["top_papers"] and not rows[0]["orthologs"]


@pytest.mark.parametrize("content", ["id,id\nx,y", "id,value\nx,y,z", "id,pp_gene_id\nx,y"])
def test_reject_lossy_table(database, tmp_path, content):
    path = tmp_path / "invalid.csv"
    path.write_text(content)
    with pytest.raises(SystemExit):
        main(["annotate", str(path)])
