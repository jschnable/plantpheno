import gzip
import hashlib
import json

import pytest

from plantpheno import db


@pytest.fixture
def mirror(database, tmp_path, monkeypatch):
    monkeypatch.delenv("PLANTPHENO_DB")
    root = tmp_path / "mirror"
    monkeypatch.setenv("PLANTPHENO_DATA_ROOT", root.as_uri())
    folder = root / "v4.0"
    folder.mkdir(parents=True)
    archive = folder / "plant_gene_functions.sqlite.gz"
    archive.write_bytes(gzip.compress(database.read_bytes()))
    publish(archive)
    return archive


def publish(archive, version="v4.0"):
    manifest = archive.parent / "manifest.json"
    manifest.write_text(
        json.dumps(
            {
                "release_version": version,
                "files": [
                    {
                        "path": archive.name,
                        "sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
                        "bytes": archive.stat().st_size,
                    }
                ],
            }
        )
    )
    (archive.parents[1] / "latest.json").write_text(
        json.dumps(
            {"release_version": "v4.0", "manifest_sha256": hashlib.sha256(manifest.read_bytes()).hexdigest()}
        )
    )


def test_pinned_offline(mirror):
    mirror.parents[1].joinpath("latest.json").unlink()
    cached = db.ensure_local_db(release="v4.0")
    mirror.with_name("manifest.json").unlink()
    assert db.ensure_local_db(release="v4.0") == cached
    with pytest.raises(OSError):
        db.ensure_local_db(release="v4.0", refresh=True)


def test_chain(mirror):
    cached = db.ensure_local_db()
    manifest = mirror.with_name("manifest.json")
    manifest.write_bytes(manifest.read_bytes() + b" ")
    with pytest.raises(RuntimeError, match="manifest.json SHA"):
        db.ensure_local_db()
    publish(mirror)
    mirror.write_bytes(b"X" + mirror.read_bytes()[1:])
    with pytest.raises(RuntimeError, match="SHA-256 mismatch"):
        db.ensure_local_db(refresh=True)
    mirror.write_bytes(b"short")
    with pytest.raises(RuntimeError, match="size mismatch"):
        db.ensure_local_db(refresh=True)
    assert db.ensure_local_db(release="v4.0") == cached
    assert not list(cached.parent.glob("*.tmp"))


def test_changed_digest_and_receipt(mirror):
    cached = db.ensure_local_db()
    for invalid in ["bad json", "{}", "null"]:
        db._verified_receipt_path(cached).write_text(invalid)
        assert not db._cached_sqlite_is_valid(cached)
        db.ensure_local_db()
    mirror.write_bytes(gzip.compress(b"not a database"))
    publish(mirror)
    with pytest.raises(RuntimeError, match="empty or missing"):
        db.ensure_local_db()


def test_unverified_not_reused(mirror):
    mirror.write_bytes(mirror.read_bytes() + b"\0")
    path = db.ensure_local_db(release="v4.0", verify_checksum=False)
    assert not db._cached_sqlite_is_valid(path)
    with pytest.raises(RuntimeError, match="size mismatch"):
        db.ensure_local_db(release="v4.0")


def test_custom(mirror, monkeypatch):
    monkeypatch.setenv("PLANTPHENO_RELEASE", "v4.0")
    pinned = db.ensure_local_db()
    monkeypatch.setenv("PLANTPHENO_DB_URL", mirror.as_uri())
    assert db.ensure_local_db() != pinned
    with pytest.raises(RuntimeError, match="No SHA"):
        db.ensure_local_db(url=mirror.with_name("unknown").as_uri())
    with pytest.raises(ValueError):
        db.ensure_local_db(release="../escape")


def test_schema(mirror, database):
    import sqlite3

    c = sqlite3.connect(database)
    c.execute("ALTER TABLE gene_key_papers DROP COLUMN names_in_paper")
    c.close()
    mirror.write_bytes(gzip.compress(database.read_bytes()))
    publish(mirror)
    with pytest.raises(RuntimeError, match="names_in_paper"):
        db.ensure_local_db()
