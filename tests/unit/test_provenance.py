"""What was run is recorded, and identifies the inputs (decision 0036)."""

from __future__ import annotations

import hashlib
import json

import vcq
from vcq import provenance


def test_files_are_identified_by_size_and_hash(tmp_path, monkeypatch):
    path = tmp_path / "cohort.ped"
    path.write_bytes(b"f1 s1 0 0 1 0\n")
    row = provenance.describe_file("pedigree", str(path))
    assert row["bytes"] == 14 and row["absolute"] == str(path) and row["modified"]
    assert row["sha256"] == hashlib.sha256(path.read_bytes()).hexdigest()
    monkeypatch.setattr(provenance, "MAX_HASHED", 5)
    assert provenance.describe_file("pedigree", str(path))["sha256"] is None  # too large to hash


def test_a_bundle_folder_is_identified_by_its_index(tmp_path):
    (tmp_path / "sites").mkdir()
    (tmp_path / "sites" / "1.sites").write_bytes(b"12345")
    (tmp_path / "bundle.json").write_bytes(b"{}")
    row = provenance.describe_file("expectations bundle", str(tmp_path))
    assert row["bytes"] == 7 and row["sha256"] == hashlib.sha256(b"{}").hexdigest()


def test_a_url_is_kept_as_given():
    row = provenance.describe_file("callset", "https://example.org/x.vcf.gz")
    assert row["path"].startswith("https://") and row["absolute"] is None and row["bytes"] is None


def test_record_separates_files_from_settings_and_marks_changes():
    record = provenance.record(vcq.run, {"vcf": "x.bcf", "threads": 8, "seed": 0, "difficult": ["a.bed", "b.bed"]})
    assert [(f["role"], f["path"]) for f in record["inputs"]] == [
        ("callset", "x.bcf"), ("extra difficult regions", "a.bed"), ("extra difficult regions", "b.bed")]
    assert {s["name"]: s["changed"] for s in record["settings"]} == {"threads": True, "seed": False}
    assert record["version"] == vcq.__version__ and record["command"] is None
    json.dumps(record)


def test_code_version_without_git(monkeypatch):
    def missing(*args, **kwargs):
        raise FileNotFoundError("git")

    monkeypatch.setattr(provenance.subprocess, "run", missing)
    assert provenance.code_version() == {"version": vcq.__version__, "commit": None, "modified": False}
