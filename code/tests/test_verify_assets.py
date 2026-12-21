"""Exercise the release asset check from its command-line entry point."""

import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


@pytest.mark.parametrize(
    ("content", "expected_status"),
    [(b"data", "ok"), (None, "missing"), (b"shorter?", "size_mismatch"), (b"DATA", "sha256_mismatch")],
)
def test_asset_integrity(tmp_path, content, expected_status):
    script = tmp_path / "verify" / "verify_assets.py"
    script.parent.mkdir()
    shutil.copyfile(Path(__file__).resolve().parents[2] / "verify" / script.name, script)
    name = "data.tar.gz"
    manifest = {
        "version": "test",
        "release_assets": [{"name": name, "bytes": 4, "sha256": hashlib.sha256(b"data").hexdigest()}],
    }
    (tmp_path / "MANIFEST.json").write_text(json.dumps(manifest))
    if content is not None:
        (tmp_path / name).write_bytes(content)
    report_path = tmp_path / "report.json"
    run = subprocess.run(
        [sys.executable, "-I", script, tmp_path, "--report", report_path],
        capture_output=True,
        text=True,
    )
    assert run.returncode == int(expected_status != "ok"), run.stdout + run.stderr
    report = json.loads(report_path.read_text())
    assert report["failures"] == int(expected_status != "ok")
    assert [(row["name"], row["status"]) for row in report["assets"]] == [(name, expected_status)]
