# OEIS `A004027` Submission Package (`a(7) = 1488370`)

Target sequence: https://oeis.org/A004027 (*Number of arithmetic n-dimensional crystal classes*)
Current `DATA`: `1, 2, 13, 73, 710, 6079, 85308` ($n = 0, 1, 2, 3, 4, 5, 6$)
Proposed update: add `a(7) = 1488370`.

---

## 1. Ready-to-Paste OEIS Edit Fields

### `DATA`
```text
1, 2, 13, 73, 710, 6079, 85308, 1488370
```

### `COMMENTS` (append to existing comments)
```text
a(7) = 1488370, distributed across 136 crystal families, 3128 Bravais lattices (cf. A256413), and 42747 geometric crystal classes (cf. A004028): 191 homogeneous irreducible in 1 irreducible crystal family 7 (7-1: 27 + 27 + 27 = 81 on Z^7, D_7, D_7*; 7-2: 16 + 16 = 32 on A_7, A_7*; 7-3: 39 + 39 = 78 on E_7, E_7*), 2 homogeneous triclinic (1,1,1,1,1,1,1), 1421245 reducible with a 1-dimensional orthogonal block (91 families F_6;1), and 66932 reducible without a 1-dimensional orthogonal block (43 families). Largest families: 2-1;2-1;1;1;1 (264614), 2-1;1;1;1;1;1 (151882, max Z-classes per Q-class = 2011), 2-2;2-1;1;1;1 (113732), 2-1;2-1;2-1;1 (107216), and 4-1;2-1;1 (79812); pure orthorhombic 1;1;1;1;1;1;1 has 20135 arithmetic classes. - _Junqi Wang_, Dec 22 2026
```

### `LINKS` (append to existing links)
```text
Junqi Wang, <a href="https://github.com/JestonDeAnda/lattice-structure/releases/tag/v3.0.0">Complete 7-dimensional arithmetic crystal class counts, dual-engine code, per-Q-class & per-Bravais checkpoints, and independent audit logs (v3.0.0)</a>, 2026.
Junqi Wang, <a href="https://github.com/JestonDeAnda/lattice-structure/blob/v3.0.0/data/arith_7d/arith_7d_by_family.csv">Per-family arithmetic crystal class counts for all 136 7-dimensional crystal families (CSV)</a>, 2026.
```

### `EXTENSIONS` (append new line)
```text
a(7) from _Junqi Wang_, Dec 22 2026
```

### `CROSSREFS` (`%Y`, optional addition)
```text
Cf. A004028, A004029, A256413.
```

### `REVISION COMMENT` (Edit Summary for OEIS Editors)
```text
Added a(7) = 1488370 (complete enumeration of 7-dimensional arithmetic crystal classes / Z-classes of finite subgroups of GL(7, Z) across all 136 crystal families), with public checkpoints, dual-engine reproduction scripts, and independent audit reports linked (v3.0.0). Two independent exact engines were built and validated: Engine A (top-down from the 3128 audited 7D Bravais lattices via CARAT Normalizer -b + GAP 4.16.1 normalizer-orbit partitioning of form-space-preserving subgroups) and Engine B (bottom-up from the 42747 audited 7D Q-classes via CARAT QtoZ centering-tree enumeration). Together they reproduce A004027(1..6) = 2, 13, 73, 710, 6079, 85308 across all 157 families in dim 1..6 (100/100 overlap families exact, 0 mismatches). In dim 7, 73/136 complete families (85476 arithmetic classes spanning every form-space dimension fdim = 2..14) match Engine A == Engine B with 0 mismatches; 550/550 dual Bravais pairs satisfy arith(B) == arith(B^T) with 0 mismatches; 37/37 CARAT QtoZ irreducible Q-class multiplicities match GAP's lattice sum across the 7 maximal lattices (191 total); 18 giant/extreme Q-classes (up to max_z = 2011; 9147 Z-classes, 31344 generator matrices) pass full QtoZ -q (without -a) plus pure-Python arbitrary-precision unimodularity and exact form_dim verification (0 errors, max matrix entry 3); and 5 non-trivial Q-classes (143 Z-classes, 4483 Z_equiv pairs) pass exhaustive G -> G^T duality-closure involution checks.
```

---

## 2. Anticipated OEIS Editor Questions & Prepared Answers

### Q1. How do you guarantee there is no double-counting or missed classes across the two engines?
- **Exact disjoint partition in Engine A**: Every finite $G \le \mathrm{GL}(7, \mathbb{Z})$ determines its Bravais group $B(G) = \operatorname{Aut}_{\mathrm{GL}(7,\mathbb{Z})}(\mathcal{F}(G))$ equivariantly under $\mathrm{GL}(7, \mathbb{Z})$-conjugacy ($B(X G X^{-1}) = X B(G) X^{-1}$). For each of the 3,128 audited 7D Bravais groups $B$, subgroups $S \le B$ with $\dim \mathcal{F}(S) = \dim \mathcal{F}(B)$ are exactly those with $B(S) = B$, and two such subgroups are $\mathrm{GL}(7, \mathbb{Z})$-conjugate iff they lie in the same orbit of $N_{\mathrm{GL}(7, \mathbb{Z})}(B)$ acting on `ConjugacyClassesSubgroups(B)`.
- **Exact disjoint partition in Engine B**: Every $\mathbb{Z}$-class lies in a unique $\mathbb{Q}$-class among the 42,747 audited 7D geometric crystal classes (`A004028(7)`). CARAT `QtoZ` enumerates all $\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes within each $\mathbb{Q}$-class via the Plesken–Pohst centering-tree algorithm.
- **Massive dual-engine overlap**: **73 / 136 complete 7D crystal families** — totaling **85,476 arithmetic classes** (more than all of dimension 6!) and covering **every `fdim` layer from `2` through `14`** — were computed completely by **both** Engine A and Engine B independently, with **0 mismatches** (`1,1;1;1;1;1;1` = `19,539`, `3;3;1` = `10,406`, `3;1,1;1;1` = `10,291`, `2-1;1,1;1,1;1` = `5,996`, `1,1;1,1;1;1;1` = `5,193`, etc.).

### Q2. Could CARAT `QtoZ -a -q` suffer from silent integer overflow or parser truncation on giant families (where a single $\mathbb{Q}$-class splits into up to 2,011 $\mathbb{Z}$-classes)?
- **CARAT source audit (`audits/audit_arith_stage0.md`)**: Direct inspection of `tools/carat/functions/ZZ/q2z.c`, `ZZ_cen_fun.c`, `get_groups.c`, and `put_bravais.c` proved that summing `z<k>` over `#g... z<k>` blocks in `QtoZ -a -q` equals the exact total number of $\mathbb{Z}$-class blocks produced by full `QtoZ -q`. Exhaustively verified on 271/271 dim 1–4 + 93/93 dim 5–6 $\mathbb{Q}$-classes (`0` mismatches).
- **Direct full `QtoZ -q` (without `-a`) audit in 7D (`audits/audit_arith_final.md`)**: Across **18** $\mathbb{Q}$-classes in the giant `fdim = 3..7` families (including the global maximum `max_z = 2,011` in `2-1;1;1;1;1;1`, `1,087` in `1;1;1;1;1;1;1`, `840` in `2-1;2-1;1;1;1`, `668` in `2-1;1,1;1;1;1`, plus 10 seeded random $\mathbb{Q}$-classes), full `QtoZ -q` matched `QtoZ -a -q` **18/18** identically, and all **9,147 / 9,147** expanded $\mathbb{Z}$-classes (**31,344** generator matrices) passed pure-Python arbitrary-precision unimodularity (`|det| = 1`, `bad_det = 0`) and exact rational `form_dim` (`bad_fdim = 0`), with global maximum absolute matrix entry **`3`**.
- **Exhaustive `Z_equiv` $G \mapsto G^T$ duality-closure check**: On **5** non-trivial 7D $\mathbb{Q}$-classes (`6-1;1 q[258]` $k=23$, `4-1;3 q[559]` $k=17$, `4-1;2-1;1 q[1609]` $k=26$, `2-1;2-1;2-1;1 q[513]` $k=35$, `2-1;2-1;1;1;1 q[459]` $k=42$), all **4,483** pairs $(Z_i^T, Z_j)$ were tested with CARAT `Z_equiv` + exact Bareiss `|det(X)| = 1`: **143 / 143** $\mathbb{Z}$-classes formed **5 / 5 exact involutions** (proving simultaneously 0 missing duals and 0 duplicate $\mathbb{Z}$-classes).

### Q3. How were the 19 $\mathbb{Q}$-classes where CARAT `QtoZ -a -q` initially timed out or aborted handled?
- Across all 42,667 reducible $\mathbb{Q}$-classes in `fdim = 2..14`, exactly 19 individual $\mathbb{Q}$-classes in 5 families (`5-2;2-2`, `6-2;1`, `6-2';1`, `6-1;1`, `4-1;3`) failed the initial 90s `QtoZ -a -q` pass (`7` large-order groups in `5-2;2-2` triggered CARAT SIGABRT `rc=-6`; `12` others exceeded 90s).
- Three families (`5-2;2-2` = `600`, `6-2;1` = `1,541`, `6-2';1` = `21`) were independently solved by **both** GAP subgroup filtering per Q-class and full **Engine A** across all Bravais groups in the family, matching identically (`600 == 600`, `1,541 == 1,541`, `21 == 21`).
- The remaining two families (`6-1;1`: `q[256, 258, 260]` = `23` each; `4-1;3`: `q[419, 559, 691]` = `17` each) were independently verified using **full `QtoZ -q` (without `-a`)** + pure-Python exact unimodularity & `form_dim` checks, and `4-1;3 q[559]` additionally passed a **3-way check** (`Full QtoZ -q == QtoZ -a -q == GAP CountQClassInBravais == 17`).

---

## 3. Optional Expert Verification Email Draft (Bernd Souvignier / Gabriele Nebe / Tilman Schulz)

**Subject**: Complete enumeration of 7-dimensional arithmetic crystal classes (`A004027(7) = 1,488,370`) — request for sanity check

> Dear Prof. Souvignier / Prof. Nebe,
>
> Following up on our 7-dimensional Bravais lattice (`A256413(7) = 3,128`) and geometric crystal class (`A004028(7) = 42,747`) enumerations, I have completed a dual-engine enumeration of all 7-dimensional arithmetic crystal classes ($\mathbb{Z}$-classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$, OEIS `A004027(7)`), obtaining **`1,488,370`** arithmetic classes across all **136** 7-dimensional crystal families:
> - Homogeneous irreducible (`7`, uniting `7-1`, `7-2`, `7-3`): **191** (`81 + 32 + 78` across $\mathbb{Z}^7, D_7, D_7^*, A_7, A_7^*, E_7, E_7^*$)
> - Homogeneous triclinic (`1,1,1,1,1,1,1`): **2**
> - Reducible with `1`-block (91 families `F_6;1`): **1,421,245**
> - Reducible without `1`-block (43 families): **66,932**
>
> Both independent exact engines — Engine A (top-down from the 3,128 Bravais lattices via CARAT `Normalizer -b` + GAP 4.16.1 normalizer-orbit partitioning) and Engine B (bottom-up from the 42,747 $\mathbb{Q}$-classes via CARAT `QtoZ`) — first reproduced `A004027(1..6) = 2, 13, 73, 710, 6,079, 85,308` with 0 discrepancies (100/100 overlap families exact). In dimension 7, **73 / 136 complete families** (**85,476** arithmetic classes spanning every form-space dimension `fdim = 2..14`) agree 100% between Engine A and Engine B with 0 mismatches, **550 / 550** completed dual Bravais pairs satisfy `arith(B) == arith(B^T)`, and an independent audit verified full `QtoZ -q` (without `-a`) plus pure-Python exact unimodularity and `form_dim` on 18 extreme/random $\mathbb{Q}$-classes up to `max_z = 2,011` (`9,147` $\mathbb{Z}$-classes, `0` errors, max entry `3`) as well as exhaustive `Z_equiv` $G \mapsto G^T$ involution closure on 5 non-trivial $\mathbb{Q}$-classes (`143` $\mathbb{Z}$-classes, `4,483` pairs).
>
> The complete per-family CSV, per-Bravais and per-$\mathbb{Q}$-class checkpoints, scripts, and audit reports are archived at:
> https://github.com/JestonDeAnda/lattice-structure/releases/tag/v3.0.0
>
> Any partial 7D counts (for instance irreducible = `191` (`81/32/78`), `1;1;1;1;1;1;1` = `20,135`, `1,1;1;1;1;1;1` = `19,539`, `6-1;1` = `4,339`, or `4-1;3` = `9,492`) to cross-check before submitting `A004027(7)` to OEIS would be greatly appreciated.
>
> Best regards,  
> Junqi Wang
