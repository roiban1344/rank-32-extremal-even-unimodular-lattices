"""Verify all components and gluings of type 3-(6,20)-6 from public inputs."""

import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "verify/prime3_6_20"


def run(script, *args):
    subprocess.run([sys.executable, "-BI", str(SCRIPTS / script), str(ROOT), *map(str, args)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path, help="released database-v2.tar.gz")
    parser.add_argument("enumerator", type=Path, help="compiled prime3_12_8/enumerate_short.cpp")
    parser.add_argument("output", type=Path, help="empty directory for computation artifacts")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("use an empty output directory for an end-to-end run")
    moving = output / "moving.json"
    candidates = output / "fixed-candidates.json"
    extremal = output / "fixed-extremal.json"
    nonextremal = output / "fixed-nonextremal.json"
    run("check_moving.py", args.database, args.enumerator, moving)
    run("recover_fixed_components.py", args.database, args.enumerator, candidates, "--workers", args.workers)
    run("check_extremal_fixed.py", candidates, moving, args.enumerator, extremal, "--workers", args.workers)
    run("find_nonextremal_fixed.py", candidates, args.enumerator, nonextremal, "--prefilter", "--per-source", 100000)
    run("complete_fixed.py", moving, extremal, nonextremal, args.enumerator, output / "census.json")


if __name__ == "__main__":
    main()
