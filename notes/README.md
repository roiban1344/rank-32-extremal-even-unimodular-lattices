# notes/

English | [日本語](README.ja.md)

Research notes on the lattices of S that are not yet part of the papers of this version. Each note states its claims, how they were obtained (computer-assisted proof, identification, or agreement of invariants) and the check that reproduces them from the files of this repository and its release assets. They are intended for a later version of the papers.

| Note | Content | Check |
|---|---|---|
| [order7/THEOREM.md](order7/THEOREM.md) | The extremal lattices with an automorphism of order 7: F is one 7-modular lattice F<sub>7</sub>, Z is one of three Hermitian Z[ζ<sub>7</sub>]-lattices, and the 18 pairs (L, h) with their centralizers; an independent proof of the order-7 part of Theorem B | `python3 order7/verify_order7.py --db <database-v2> --largest data/largest-groups.jsonl --out results.json` (Python 3.12, numpy, cypari2; about a minute); the output is `order7/results.json`, `all_checks: true` |
| [literature/IDENTIFICATIONS.md](literature/IDENTIFICATIONS.md) | Identifications beyond [P1, Table A1]: Quebbemann (order 31), Chen, Harada (Z<sub>4</sub>-codes), Coulangeon and Nebe (icosian lattices), Ozeki's Problem 3 | `python3 literature/scripts/check_chen.py <database-v2>` (standard library); the other scripts need `code/` (bliss) or GAP |
