"""Verify all components and gluings of type 3-(12,8)-8 from public inputs."""

import argparse
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "verify/prime3_12_8"


def run(script, *args):
    subprocess.run([sys.executable, "-BI", str(script), *map(str, args)], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path, help="released database-v2.tar.gz")
    parser.add_argument("enumerator", type=Path, help="compiled prime3_12_8/enumerate_short.cpp")
    parser.add_argument("orbit_counter", type=Path, help="compiled prime3_line_set_orbits.cpp")
    parser.add_argument("output", type=Path, help="empty directory for computation artifacts")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        parser.error("use an empty output directory for an end-to-end run")

    recovered = output / "recovered.json"
    groups = output / "groups.json"
    neighbors = output / "neighbors.json"
    combined = output / "components.json"
    census = output / "census.json"
    run(ROOT / "verify/verify_prime3_e8_orbit.py", args.orbit_counter, output / "fixed.json")
    run(SCRIPTS / "recover_components.py", ROOT, args.database, recovered)
    run(SCRIPTS / "component_groups.py", ROOT, recovered, groups,
        "--enumerator", args.enumerator, "--workers", args.workers)
    run(SCRIPTS / "component_neighbors.py", ROOT, groups, neighbors, "--known", recovered,
        "--enumerator", args.enumerator, "--parent-limit", 1)
    rows = json.loads(groups.read_text()) + json.loads(neighbors.read_text())
    combined.write_text(json.dumps(rows) + "\n")
    run(SCRIPTS / "gluing_census.py", ROOT, combined, census, "--enumerator", args.enumerator,
        "--orbit-counter", args.orbit_counter, "--workers", args.workers)
    run(SCRIPTS / "compare_census.py", ROOT, combined, census, "--require-complete")


if __name__ == "__main__":
    main()
