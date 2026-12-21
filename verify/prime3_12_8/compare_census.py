"""Compare computed orbit histograms and masses with the published claims."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_repo", type=Path)
    parser.add_argument("groups", type=Path)
    parser.add_argument("census", type=Path)
    parser.add_argument("--require-complete", action="store_true")
    args = parser.parse_args()
    groups = json.loads(args.groups.read_text())
    census = json.loads(args.census.read_text())
    recorded = json.loads((args.public_repo / "certificates/odd-prime-masses.json").read_text())
    entry = next(row for row in recorded["types"] if row["type"] == "3-(12,8)-8")
    expected = {}
    for row in entry["pairs"]:
        counts = Counter(zip(row["stabilizers"], row["extremal"], strict=True))
        expected[row["Z"]] = (int(row["aut_Z"]), tuple(sorted((c, e, n) for (c, e), n in counts.items())))
    matched = []
    mismatches = []
    for row in census:
        key = (row["unitary_order"], tuple(map(tuple, row["census"])))
        match = next((z for z, certificate in expected.items() if key == certificate), None)
        if match is None:
            mismatches.append((row["source"], key))
        else:
            matched.append(match)
            del expected[match]

    # Evaluate the analytic mass instead of using the list's unitary orders.
    sys.path.insert(0, str(args.public_repo.resolve() / "code"))
    from rank32.rootless_eisenstein_mass import mu_empty

    mass = sum((Fraction(1, row["unitary_order"]) for row in groups), Fraction(0))
    target = mu_empty(12, 8)
    all_gluings = sum(len(row["double_cosets"]) for row in census)
    extremal_gluings = sum(n for row in census for _, extremal, n in row["census"] if extremal)
    ext_mass = sum((Fraction(n, c) for row in census for c, e, n in row["census"] if e), Fraction(0))
    expected_orders = [int(row["U"]) for row in recorded["genera_Z"][entry["genus_Z"]]["classes"]]
    missing_orders = Counter(expected_orders) - Counter(row["unitary_order"] for row in groups)
    extra_orders = Counter(row["unitary_order"] for row in groups) - Counter(expected_orders)
    print(json.dumps({"components": len(groups), "component_mass": str(mass), "analytic_mass": str(target),
                      "unaccounted_component_mass": str(target - mass), "component_orders_missing": missing_orders,
                      "component_orders_extra": extra_orders, "census_components": len(census), "all_gluings": all_gluings,
                      "extremal_gluings": extremal_gluings, "extremal_mass": str(ext_mass),
                      "matched_c8_rows": sorted(matched), "unmatched_c8_rows": sorted(expected),
                      "mismatches": mismatches}, indent=2))
    if mass > target or mismatches or extra_orders:
        raise ValueError("Computed values exceed or disagree with the certificate")
    if args.require_complete:
        signatures = lambda rows: Counter((json.dumps(row["source"]), row["unitary_order"]) for row in rows)
        if (mass != target or missing_orders or expected or signatures(groups) != signatures(census)
                or ext_mass != Fraction(entry["extremal_mass"])):
            raise ValueError("The computation does not close the full type")


if __name__ == "__main__":
    main()
