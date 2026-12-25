# Extremal lattices of rank 32 with an automorphism of order 7 (draft of a theorem)

2026-12-25. Draft for a revision of the first paper ([P1], `paper/extremal-lattices-rank-32.typ` of the public repository) or for a later paper. Computer-assisted proof; the check is `verify_order7.py` in this directory, with output `results.json`. The Japanese version `THEOREM.ja.md` is the reference text.

## Notation

Norm = squared length; column convention (g maps x to g x, g^T G g = G). L is an extremal even unimodular lattice of rank 32, h ∈ Aut L of order 7, F = L^h, Z = F^⊥ ∩ L, a Hermitian Z[ζ_7]-lattice of rank 4 via h|_Z. U(Z) is the centralizer of h|_Z in Aut Z (G_Z of [P1, §4.1.1]); φ is the gluing, Stab(φ) ⊂ Aut F × U(Z), and Stab(φ) ≅ C_{Aut L}(h) by [P1, Prop. 4.1(iii)].

## Theorem

Let L be an extremal even unimodular lattice of rank 32 and h ∈ Aut L of order 7.

1. h has type 7-(4,8)-4.
2. F is isometric to one lattice F_7: 7-modular (F_7 ≅ √7 F_7^#), minimum 4, 48 vectors of norm 4, |Aut F_7| = 2304.
3. (Z, h|_Z) is Hermitian-isometric to exactly one of Z_0, Z_1, Z_2, with |U(Z_i)| = 4116, 1344, 8064; as Z-lattices they are pairwise non-isometric, with 3990, 3864, 4032 vectors of norm 4.
4. The isometry classes of pairs (L, h) correspond to the rows of the table below, and |C_{Aut L}(h)| = |Stab(φ)| in each row.

| label of L | name in the literature | Z | size of the class of h | \|C(h)\| |
|---|---|---|---|---|
| 32.2016.1 (two classes) | — | Z_0 | 24 | 84 |
| 32.16911433728.1 | S1 of [KN93] | Z_1 | 12582912 | 1344 |
| 32.322560.1 | Nebe's [4.L3(4).2^2] | Z_1 | 5760 | 56 |
| 32.4032.1 | — | Z_1 | 48 | 84 |
| 32.896.1 (three classes) | — | Z_1 | 2 | 448 |
| 32.672.1 | — | Z_1 | 6 | 112 |
| 32.224.1 (three classes) | — | Z_1 | 2 | 112 |
| 32.48126558103142400.1 | BW32 | Z_2 | 5968075161600 | 8064 |
| 32.91321742131200.1 | code lattice KV32F | Z_2 | 101921587200 | 896 |
| 32.74317824.1 | Λ32 (Bachoc–Nebe) | Z_2 | 110592 | 672 |
| 32.1548288.1 | no. 74 of [Hen13] | Z_2 | 3072 | 504 |
| 32.16128.1 | no. 77 of [Hen13] | Z_2 | 48 | 336 |
| 32.44040192.1 | C1 of [KN93] | Z_2 | 196608 | 224 |

**Corollaries.** (a) Every extremal lattice of rank 32 with an automorphism of order 7 is in the table and is a gluing of F_7 ⊥ Z_i. (b) Every even unimodular lattice of rank 32 with an element of type 7-(4,8)-4 whose components have minimum at least 4 is extremal. (c) Z_0 occurs only for 32.2016.1, for both of its classes. (d) 7 exactly divides |Aut L| for every L in the table, so |N(⟨h⟩) : C(h)| = 6 / (number of classes of elements of order 7): 3 for 32.2016.1, 2 for 32.896.1 and 32.224.1, 6 otherwise.

## Proof

(1) [P1, Prop. 3.3, Table 4]; the other quadruples with p = 7 are excluded in Appendix B.1 (Table B1). (2) The genus of F has eight classes, the sum of 1/|Aut| is the mass 20425/4644864, and exactly one class has minimum at least 4 ([P1, Table B4], certificate `odd-prime-masses.json`, `genera_F`); F ⊂ L forces min F ≥ 4. (3) The genus (4, 4) has three rootless classes, with 1/4116 + 1/1344 + 1/8064 = 439/395136 equal to its rootless mass ([P1, Table B4, App. D]); Z ⊂ L is rootless, and the three orders |U| differ. (4) By (4.1) with |O(q_F)| = |GO_4^+(7)| = 225792, the sum of 1/|Stab(φ)| over all double cosets for (F_7, Z_i) is 1/42, 7/96, 7/576. (5) For the lattices of the table (database [D]) we enumerated Aut L when |Aut L| ≤ 20000 and found the classes of elements of order 7; for the seven larger groups one element of order 7 was produced from the generators. In each row F ≅ F_7 and (Z, h|_Z) ≅ Z_i (PARI `qfisom` on the pair of forms [G_Z, G_Z h_Z]), and |Stab(φ)| was counted from F, Z and the glue of L alone, by enumerating Aut F and U(Z); it equals |C(h)| in every row. The rows are pairwise non-isomorphic as pairs (distinct |Aut L| by Theorem B, distinct conjugacy classes within one lattice), and for each i their sum of 1/|Stab| is exactly 1/42, 7/96, 7/576. As every term of (4.1) is positive, no other double coset exists. ∎

## Remarks

- The proof uses the Gram matrices and generators of [D], |Aut L| (Theorem B) and the component classifications (1)–(3); it does not use the double-coset enumeration of [P1] (C8, C9) or the isometry tests of §6, so it is an independent second proof of the order-7 part of [P1]. It also does not use the record of the second paper that the seven large groups have a single class of elements of order 7; any further class would push the left side above the right side.
- Every Galois twist ζ ↦ ζ^a of Z_i is isometric to Z_i. |Aut Z_0| = 6·4116 and |Aut Z_1| = 6·1344, so ⟨h|_Z⟩ is normal in Aut Z there; |Aut Z_2| = 48·8064, so ⟨h|_Z⟩ has eight conjugates in Aut Z_2.
- Not yet checked: the name of F_7 in the literature (for instance in the Nebe–Sloane catalogue).
