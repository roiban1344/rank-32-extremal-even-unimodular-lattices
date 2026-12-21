"""Verify all components and gluings of type 3-(8,16)-8 from public inputs."""

import argparse
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "verify/prime3_8_16"


def run(script, *args):
    subprocess.run([sys.executable, "-BI", str(SCRIPTS / script), str(ROOT), *map(str, args)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path, help="released database-v2.tar.gz")
    parser.add_argument("enumerator", type=Path, help="compiled prime3_12_8/enumerate_short.cpp")
    parser.add_argument("orbit_counter", type=Path, help="compiled prime3_line_set_orbits.cpp")
    parser.add_argument("output", type=Path, help="empty directory for computation artifacts")
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("use an empty output directory for an end-to-end run")
    tensor = output / "tensor.json"
    fixed = output / "fixed.json"
    run("check_tensor.py", args.enumerator, args.orbit_counter, tensor)
    run("recover_fixed.py", args.database, args.enumerator, fixed)
    run("census_fixed.py", fixed, tensor, args.enumerator, args.orbit_counter, output / "census.json")


if __name__ == "__main__":
    main()
