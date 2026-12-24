# OEIS `A256413` Submission Package (`a(7) = 3128`)

Target sequence: https://oeis.org/A256413 (*Number of n-dimensional Bravais lattices*)
Current `DATA`: `1, 1, 5, 14, 64, 189, 841` ($n = 0, 1, 2, 3, 4, 5, 6$)
Proposed update: add `a(7) = 3128`.

---

## 1. Ready-to-Paste OEIS Edit Fields

### `DATA`
```text
1, 1, 5, 14, 64, 189, 841, 3128
```

### `COMMENTS` (append to existing comments)
```text
a(7) = 3128, distributed across 136 crystal families: 7 irreducible Bravais lattices in 1 irreducible crystal family (3 Q-classes of maximal finite irreducible subgroups: W(B_7) with 3 Z-classes, W(A_7) x C_2 with 2 Z-classes, W(E_7) with 2 Z-classes, united by common irreducible subgroups such as AGL(1,8) of order 56; cf. Neubueser, Plesken & Wondratschek 1981), 1 triclinic lattice (1,1,1,1,1,1,1), 343 reducible lattices without a 1-dimensional orthogonal block (43 families), and 2777 reducible lattices with a 1-dimensional orthogonal block (91 families). Under lattice duality (B -> B^T), the 3128 Bravais lattices partition into 902 self-dual lattices and 1113 dual pairs (902 + 2*1113 = 3128). In the 7D hyper-orthorhombic family 1;1;1;1;1;1;1 (123 lattices total), the 80 lattices with full holohedry C_2^7 (order 128) match A034343(7) = 80. - _Junqi Wang_, Dec 21 2026
```

### `LINKS` (append to existing links)
```text
Junqi Wang, <a href="https://github.com/JestonDeAnda/lattice-structure/releases/tag/v3.0.0">Complete 7-dimensional Bravais lattice dataset, enumeration code, and verification logs (v3.0.0)</a>, 2026.
Junqi Wang, <a href="https://github.com/JestonDeAnda/lattice-structure/blob/v3.0.0/data/stage4_final/bravais_7d_by_family.csv">Per-family counts for all 136 7-dimensional crystal families (CSV)</a>, 2026.
```

### `EXTENSIONS` (append new line)
```text
a(7) from _Junqi Wang_, Dec 21 2026
```

### `REVISION COMMENT` (Edit Summary for OEIS Editors)
```text
Updated COMMENTS (corrected crystal-family count from 138 to 136: the 3 irreducible IMF Q-classes W(B_7), W(A_7) x C_2, W(E_7) form 1 irreducible crystal family linked by common irreducible subgroups such as AGL(1,8) of order 56, per Neubueser-Plesken-Wondratschek 1981 §6; thank you to Andrei Zabolotskii for catching this in GitHub Issue #1 — all 3128 Bravais lattices are unaffected), added EXTENSIONS line as requested by Jason Yuen, and updated repository links to v3.0.0.
```

---

## 2. Anticipated OEIS Editor Questions & Prepared Answers

### Q1. How do you guarantee completeness of the 136 crystal families in dimension 7?
- Every homogeneous crystal family of dimension $d \le 6$ with multiplicity $m$ satisfying $m \cdot d \le 7$ already occurs in CARAT's dim 1–6 tables: for $d \in \{4, 5, 6\}$, $2d \ge 8 > 7$ forces $m = 1$; for $d \in \{2, 3\}$, $m \in \{2, 3\}$ already occur in dim 4 and dim 6.
- For $d = 7$ (odd prime), Schur's Lemma + the Double Centralizer Theorem force $\dim_{\mathbb{Q}} \operatorname{End}_{\mathbb{Q}[G]}(\mathbb{Q}^7) \mid 7$. The case $\dim = 7$ would force $G$ to be a finite cyclic subgroup of a degree-7 number field, impossible since Euler's totient $\varphi(k)$ is never odd $> 1$. Thus every irreducible 7D Bravais group is absolutely irreducible ($\dim \mathcal{F}(G) = 1$) and coincides with an irreducible maximal finite subgroup of $\mathrm{GL}(7, \mathbb{Z})$ — the 3 $\mathbb{Q}$-classes / 7 $\mathbb{Z}$-classes classified by Plesken & Pohst (1977) (GAP `IMFList[7]`). Under the Neubüser–Plesken–Wondratschek (1981) crystal-family definition, these 3 IMF $\mathbb{Q}$-classes unite into **1** irreducible crystal family `7` via common irreducible subgroups (starting with $\mathrm{AGL}(1,8)$ of order 56), while the 1 triclinic and 134 reducible families remain strictly distinct and individually connected, yielding exact **136** 7D crystal families.
- Details: `docs/stage1_7d_irred.md` and `docs/stage2_7d_families.md`.

### Q2. How do you guarantee no symmetry-breaking centerings (non-maximal $\mathbb{Q}$-classes inside a family) were missed?
- For all 91 `;1` families and all 26 `no-1` families containing a `1^k` block ($k \ge 2$), we use CARAT's complete `qcatalog/dim{7-k}/**/min.*` minimal $\mathbb{Q}$-classes together with Type A (order $|M_V|$) and Type B (order $2|M_V|$ over `Idem` central block-sign cosets) lifts, followed by `QtoZ` and `Bravais_grp`. Tested on dim 2–6, this exact engine reproduces CARAT's `;1` counts `2/2, 10/10, 33/33, 158/158, 587/587` with 0 missing and 0 extra.
- For the remaining 17 `no-1` families (no `1^k` block), we enumerate all Goursat subdirect products over all $-I$-containing `qcatalog` $\mathbb{Q}$-classes (`min.*`, `group.*`, `max.*`) on both blocks, followed by `QtoZ` and `Bravais_grp`. Tested on dim 4–6, this reproduces `14/14, 23/23, 215/215` with 0 missing and 0 extra.
- Global duality closure ($B \mapsto B^T$) across all 3,128 lattices passes with 0 missing duals (`902` self-dual + `1,113` dual pairs).

### Q3. CARAT's README warns that integer overflow is not trapped above dimension 6 — how did you guard against silent overflow?
- Every one of the 3,128 groups is independently verified by `scripts/verify_arbitrary_precision.py` using 100% pure Python / SymPy arbitrary-precision integer arithmetic (0 CARAT calls): exact $\det(g) = \pm 1$, exact $g^T F_j g = F_j$ for all generators and basis forms, exact basis independence and $\dim \mathcal{F}(G)$, exact Sylvester positive-definiteness witness, and exact arbitrary-precision BFS group order for all groups of order $\le 2,000$.
- Every `Z_equiv` equivalence test strips `%` comments, parses the returned integer conjugator $X$, and verifies $|\det(X)| = 1$ in SymPy.

---

## 3. Optional Expert Verification Email Draft (Bernd Souvignier / Gabriele Nebe)

**Subject**: Complete enumeration of 7-dimensional Bravais lattices (A256413(7) = 3,128) — request for sanity check

> Dear Prof. Souvignier / Prof. Nebe,
>
> Building on CARAT and GAP's `IMFList[7]` (Plesken & Pohst, 1977), I have completed an enumeration of all 7-dimensional Bravais lattices (GL(7, Z)-conjugacy classes of Bravais groups, OEIS A256413(7)), obtaining **3,128** Bravais lattices distributed across **136** crystal families (902 self-dual and 1,113 dual pairs).
>
> The pipeline was first validated against CARAT in dimensions 1–6 (reproducing 1, 5, 14, 64, 189, 841 with zero discrepancies), and all 3,128 7D groups pass exact arbitrary-precision verification (unimodularity, form-space invariance, positive-definiteness), global pairwise `Z_equiv` deduplication, 100% duality involution closure, and exact agreement with `A034343(7) = 80` for the full-symmetry hyper-orthorhombic lattices in `1;1;1;1;1;1;1` (123 total: 80 of order 128, 33 of order 64, 8 of order 32, 2 of order 16).
>
> Before submitting `a(7) = 3128` to OEIS, I would be very grateful if you or your group have any existing partial 7D counts (e.g., for families such as `1;1;1;1;1;1;1`, `4-1;3`, or `6-2;1`) to cross-check against our table. The full dataset, per-family CSV, and scripts are publicly archived at:
> https://github.com/JestonDeAnda/lattice-structure/releases/tag/v1.0.0
>
> Best regards,  
> Junqi Wang
