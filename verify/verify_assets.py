"""Verify every release data asset listed in MANIFEST.json."""

import argparse
import hashlib
import json
from pathlib import Path
import re


MANIFEST = Path(__file__).resolve().parents[1] / "MANIFEST.json"


def check_assets(directory, assets):
    names = [asset["name"] for asset in assets]
    if not names or len(names) != len(set(names)):
        raise ValueError("the manifest must list distinct release asset names")
    if any(not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]*", name) for name in names):
        raise ValueError("release asset names must be plain filenames")

    results = []
    for asset in assets:
        name = asset["name"]
        expected_size, expected_digest = asset["bytes"], asset["sha256"]
        if type(expected_size) is not int or expected_size < 0 or not re.fullmatch(r"[0-9a-f]{64}", expected_digest):
            raise ValueError(f"invalid size or SHA-256 in the manifest for {name}")
        digest = hashlib.sha256()
        size = 0
        result = {"name": name}
        try:
            with (directory / name).open("rb") as stream:
                for block in iter(lambda: stream.read(1 << 20), b""):
                    size += len(block)
                    digest.update(block)
        except FileNotFoundError:
            result["status"] = "missing"
        except OSError:
            result["status"] = "unreadable"
        else:
            result.update(bytes=size, sha256=digest.hexdigest())
            if size != expected_size:
                result.update(status="size_mismatch", expected_bytes=expected_size)
            elif result["sha256"] != expected_digest:
                result.update(status="sha256_mismatch", expected_sha256=expected_digest)
            else:
                result["status"] = "ok"
        results.append(result)
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory containing the release data assets")
    parser.add_argument("--report", type=Path, help="write the complete result as JSON")
    args = parser.parse_args()

    manifest = json.loads(MANIFEST.read_text())
    results = check_assets(args.directory, manifest["release_assets"])
    failures = sum(row["status"] != "ok" for row in results)
    for row in results:
        print(f"{row['name']}: {row['status']}")
    print(f"{len(results) - failures} of {len(results)} release data assets verified")
    if args.report:
        report = {"version": manifest["version"], "assets": results, "failures": failures}
        args.report.write_text(json.dumps(report, indent=1) + "\n")
    return int(failures != 0)


if __name__ == "__main__":
    raise SystemExit(main())
