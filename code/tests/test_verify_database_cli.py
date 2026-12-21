"""Exit status when the database release asset is missing."""

import json
from pathlib import Path
import shutil
import subprocess
import sys

import pytest


@pytest.mark.parametrize(
    ("args", "asset_name", "status", "report_key"),
    [
        ([], "database-v2.tar.gz", 0, "skipped"),
        (["named.tar.gz"], "named.tar.gz", 1, "missing_asset"),
        (["--label", "32.4.1"], "database-v2.tar.gz", 1, "missing_asset"),
    ],
)
def test_missing_asset(tmp_path, args, asset_name, status, report_key):
    original = Path(__file__).resolve().parents[2] / "verify/verify_database.py"
    script = tmp_path / "verify" / original.name
    script.parent.mkdir()
    shutil.copyfile(original, script)
    report_path = tmp_path / "report.json"
    run = subprocess.run(
        [sys.executable, "-I", script, *args, report_path],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )
    assert run.returncode == status, run.stdout + run.stderr
    report = json.loads(report_path.read_text())
    assert report["checks"] == []
    assert report["failures"] == status
    assert Path(report[report_key]).name == asset_name
