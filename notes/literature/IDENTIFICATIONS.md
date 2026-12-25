# Further identifications with the literature

English | [日本語](IDENTIFICATIONS.ja.md)

Status: research note, not part of the papers of this version. It adds identifications to [P1, App. A, Table A1]; it does not change the 27 lattices listed there. Norm = squared length; column convention (g maps x to g x).

## Summary

| Source | Object in the source | Lattice of S | Evidence |
|---|---|---|---|
| Quebbemann [Que81, Beispiel (3.10) 3)] | the even unimodular lattices of rank 32 with an automorphism of order 31 that are extremal (exactly two) | 32.48126558103142400.1 (BW<sub>32</sub>), 32.975175680.1 (QR code lattice) | the database has exactly two lattices with 31 \| \|Aut L\| |
| Chen [Che13, §§12–13] | four extremal lattices proposed as possibly new | Chen<sub>1</sub>, Chen<sub>2</sub> = 32.48126558103142400.1; Chen<sub>3</sub> = 32.74317824.1 (Λ<sub>32</sub>); Chen<sub>4</sub> = 32.1548288.1 ([Hen13] no. 74) | integral isometries, `data/T_chen*.json`, checked by `scripts/check_chen.py` |
| Harada [Har11, Prop. 3.7] | the lattice of the extremal Type II Z<sub>4</sub>-code with residue code RM(1,5) | 32.48126558103142400.1 | `scripts/z4rm.py` builds the Gram matrix `data/z4rm.json`; an isometry with bliss (`scripts/iso.py`) |
| Harada [Har11, §3.3] | the lattices of the 80 codes D<sub>32,i</sub> | 65 have Aut L = {±1}; 7 of the other 15 identified; table `data/harada2011-D32.tsv` | `scripts/hg_z4.py`, `scripts/isopairs.py` |
| Coulangeon [Cou95]; Nebe [Neb13, §3.4] | the two extremal icosian lattices Λ<sub>1</sub>, Λ<sub>2</sub> of rank 32 | Λ<sub>1</sub> = 32.1244160000.1 (Λ′<sub>32</sub>); Λ<sub>2</sub> ∈ {32.48126558103142400.1, 32.91321742131200.1} | divisibility of \|Aut L\| (below) |
| Ozeki [Oze86, Problem 3] | asks for all classes of even unimodular lattices of rank 32 without roots and their automorphism groups | — | answered by Theorems A and B of [P1] for the number of classes and for the lattices with Aut L ≠ {±1} |

## Details

**Order 31.** Quebbemann classifies even unimodular lattices of rank p + 1 with an automorphism of prime order p; for p = 31 exactly two of them have minimum 4. The database has exactly two lattices with 31 \| \|Aut L\|, of type 31-(1,2)-1, with mass 4/31 [P1, Table 4]. This is an independent agreement with the part p = 31 of Theorem B.

**Chen.** The bases were read from the TeX source of arXiv:1306.1432v8 (`scripts/chen_gram.py`; scales 2/9, 2/9, 1/9, 1/9). |Aut| computed with bliss is 48126558103142400 (twice), 74317824 and 1548288; each order occurs once in S, and the isometries T with T<sup>T</sup> G<sub>Chen</sub> T = G<sub>D</sub> are stored.

**Z<sub>4</sub>-codes.** Construction A<sub>4</sub>: L = ½{x ∈ Z<sup>32</sup> : x mod 4 ∈ D}. For all 80 codes D<sub>32,i</sub> the lattice is even, unimodular and of minimum 4. The file of generator matrices `z4-32.txt` is on the author's web page and is not redistributed here. For the eight unidentified lattices (|Aut L| = 4 or 8), the distribution of (order, trace) over the group leaves 93 to 16775 candidates in the database; they are in S by Theorem B.

**Icosian lattices.** Coulangeon classifies unimodular lattices over the icosian ring (the maximal order of the definite quaternion algebra over Q(√5)) up to dimension 32; in dimension 32 exactly two irreducible ones have minimum 4, and they are Λ<sub>1</sub>, Λ<sub>2</sub> of [Neb13, §3.4]. Aut<sub>Z[ϑ]</sub>(Λ<sub>1</sub>) = (⊗<sup>4</sup>SL<sub>2</sub>(5)):S<sub>4</sub> has order 622080000 = 2<sup>12</sup>3<sup>5</sup>5<sup>4</sup>, and among the orders of S only 1244160000 is divisible by it; so Λ<sub>1</sub> = 32.1244160000.1. Aut<sub>Z[ϑ]</sub>(Λ<sub>2</sub>) = SL<sub>2</sub>(5) ⊗ 2<sup>1+6</sup><sub>−</sub>.O<sub>6</sub><sup>−</sup>(2) has order 2<sup>16</sup>3<sup>5</sup>5<sup>2</sup>, which divides |Aut L| only for 32.91321742131200.1 and 32.48126558103142400.1; which one is Λ<sub>2</sub> is not decided (a subgroup search in GAP did not finish). A test for icosian structures (`scripts/ico.g`: a subgroup SL(2,5) containing −1 whose elements of orders 3, 5, 6, 10, 4 have traces −16, −8, 16, 8, 0) found none among 34 lattices of S with small groups (`data/icosian-results.txt`).

## References

- [Che13] H. Chen, arXiv:1306.1432, version 8, §§12–13.
- [Cou95] R. Coulangeon, Réseaux unimodulaires quaternioniens en dimension ≤ 32, Acta Arith. 70 (1995) 9–24.
- [Har11] M. Harada, arXiv:1104.3925, §3.3 and Prop. 3.7.
- [Hen13], [P1]: as in [P1].
- [Neb13] G. Nebe, Golden lattices, arXiv:1203.2755, §3.4.
- [Oze86] M. Ozeki, Math. Z. 191 (1986) 283–291, Problem 3.
- [Que81] H.-G. Quebbemann, J. reine angew. Math. 326 (1981) 158–170, Beispiel (3.10) 3).
