# OEIS `A004028` Submission Package (`a(7) = 42747`)

Target sequence: https://oeis.org/A004028 (*Number of geometric n-dimensional crystal classes*)
Current `DATA`: `1, 2, 10, 32, 227, 955, 7103` ($n = 0, 1, 2, 3, 4, 5, 6$)
Proposed update: add `a(7) = 42747`.

---

## 1. Ready-to-Paste OEIS Edit Fields

### `DATA`
```text
1, 2, 10, 32, 227, 955, 7103, 42747
```

### `COMMENTS` (append to existing comments)
```text
a(7) = 42747, distributed across 136 crystal families (cf. A256413): 48 homogeneous Q-classes (2 triclinic in 1,1,1,1,1,1,1 and 46 irreducible Q-classes in the single irreducible crystal family 7 uniting the 3 maximal irreducible finite subgroups of GL(7, Z): W(B_7) of order 645120, W(E_7) of order 2903040, and W(A_7) x C_2 of order 80640, the last being Q-conjugate to an index-36 maximal subgroup of W(E_7)), 36785 reducible Q-classes with a 1-dimensional orthogonal block (91 families F_6;1 lifted from the 7103 6-dimensional Q-classes), and 5914 reducible Q-classes without a 1-dimensional orthogonal block (43 families: 26 with a 1^k block and 17 Goursat subdirect product families). Group orders span 136 distinct values from 1 to 2903040 (small-order counts: order 1 -> 1, order 2 -> 7, order 3 -> 3, order 5 -> 1, order 7 -> 1). - _Junqi Wang_, Dec 22 2026
```

### `LINKS` (append to existing links)
```text
Junqi Wang, <a href="https://github.com/JestonDeAnda/lattice-structure/releases/tag/v3.0.0">Complete 7-dimensional geometric crystal class dataset, enumeration code, and independent audit logs (v3.0.0)</a>, 2026.
Junqi Wang, <a href="https://github.com/JestonDeAnda/lattice-structure/blob/v3.0.0/data/qclasses_7d/qclasses_7d_by_family.csv">Per-family counts for all 136 7-dimensional crystal families (CSV)</a>, 2026.
```

### `EXTENSIONS` (append new line)
```text
a(7) from _Junqi Wang_, Dec 22 2026
```

### `CROSSREFS` (`%Y`, optional addition)
```text
Cf. A004027, A004029, A256413.
```

### `REVISION COMMENT` (Edit Summary for OEIS Editors)
```text
Added a(7) = 42747 (complete enumeration of 7-dimensional geometric crystal classes / Q-classes of finite subgroups of GL(7, Z) across all 136 crystal families), with public dataset, reproduction scripts, and independent audit reports linked (v3.0.0). The exact same GAP 4.16.1 + CARAT qcatalog enumeration engine reproduces a(1..6) = 2, 10, 32, 227, 955, 7103 across all 124 reducible families in dim 2..6 with 0 mismatches and 0 errors. All 42747 groups pass standalone zero-dependency pure-Python exact arbitrary-precision verification (unimodular det = +-1 and exact rational form-space dimension dim F(G)), pure-Python GL(r, 2) combinatorial verification on all p(7) = 15 pure-1^k partition families (15/15 exact match, including 1;1;1;1;1;1;1 = 30), and full compatibility with the 3128 7D Bravais lattices (A256413(7)).
```

---

## 2. Anticipated OEIS Editor Questions & Prepared Answers

### Q1. How do you guarantee completeness of the 46 irreducible 7D $\mathbb{Q}$-classes?
- Every finite subgroup $G \le \mathrm{GL}(7, \mathbb{Q})$ fixes a $\mathbb{Z}$-lattice, hence is $\mathrm{GL}(7, \mathbb{Q})$-conjugate to a subgroup of $\mathrm{GL}(7, \mathbb{Z})$. If $G$ is $\mathbb{Q}$-irreducible, it is contained in an irreducible maximal finite (IMF) subgroup of $\mathrm{GL}(7, \mathbb{Z})$, classified completely by Plesken & Pohst (1977) (`GAP CrystCat`: `ImfNumberQClasses(7) = 3`: $W(B_7)$ order 645,120; $W(E_7)$ order 2,903,040; $W(A_7) \times C_2$ order 80,640).
- Since $7$ is an odd prime and Euler's totient $\varphi(m)$ is never $7$, Schur's Lemma implies $\dim_{\mathbb{Q}} \operatorname{End}_{\mathbb{Q}G}(\mathbb{Q}^7) = 1$ for every $\mathbb{Q}$-irreducible finite subgroup $G \le \mathrm{GL}(7, \mathbb{Q})$. Hence every $\mathbb{Q}$-irreducible 7D group is **absolutely irreducible** ($\langle \chi, \chi \rangle_G = 1$, $\dim \mathcal{F}(G) = 1$, and $7 \mid |G|$ by Ito/Burnside).
- Enumerating all conjugacy classes of subgroups of all 3 IMF groups with $\dim \mathcal{F}(H) = 1$ and deduplicating up to exact $\mathrm{GL}(7, \mathbb{Q})$-conjugacy yields **46** classes (27 from $W(B_7)$, +19 new from $W(E_7)$, +0 new from $W(A_7) \times C_2$, which is explicitly verified to be $\mathbb{Q}$-conjugate to an index-36 maximal subgroup of $W(E_7)$). All 46 have pairwise distinct $\mathrm{GL}(7, \mathbb{Q})$ power-trace signatures.

### Q2. How do you guarantee exactness of the reducible enumeration (36,785 + 5,914 = 42,699)?
- By Maschke's theorem, every reducible finite subgroup $H \le \mathrm{GL}(7, \mathbb{Q})$ decomposes uniquely into $\mathbb{Q}$-isotypic blocks, matching one of the 134 reducible 7D crystal families (`91` with a `1`-block + `43` without a `1`-block; completeness proved in `docs/stage2_7d_families.md`).
- **1-bit lifts (`LiftOneBlock`, 117 families = 91 `;1` + 26 `1^k` no-`1`)**: Splitting off a $1^k$ block gives $H \le C_2 \times G$ projecting onto both $C_2 = \{\pm I_k\}$ and $G \le \mathrm{GL}(7-k, \mathbb{Q})$ with $\dim \mathcal{F}(H) = \dim \mathcal{F}(G) + k(k+1)/2$. Every such subdirect product is either $G \times C_2$ or $\{(\chi(g)I_k, g)\}$ for a homomorphism $\chi: G \to \{\pm 1\}$ (including trivial $\chi \equiv +1$) satisfying $\langle \chi_G, \chi \rangle_G = 0$.
- **Goursat fiber products (`GoursatSubdirectBatch`, 17 families)**: By Goursat's Lemma, every subdirect product $H \le G_1 \times G_2$ arises from $(N_1 \triangleleft G_1,\ N_2 \triangleleft G_2,\ \alpha \circ \phi: G_1/N_1 \xrightarrow{\sim} G_2/N_2)$. Conjugating $\alpha$ by an inner automorphism $\mathrm{inn}_{\bar{h}} \in \mathrm{Inn}(G_2/N_2)$ conjugates $H$ by $(1, h) \in G_1 \times G_2 \le \mathrm{GL}(7, \mathbb{Q})$, so restricting $\alpha$ to `RightTransversal(Aut(Q_2), Inn(Q_2))` is exact. By Frobenius–Schur, $\dim \mathcal{F}(H) = \dim \mathcal{F}(G_1) + \dim \mathcal{F}(G_2) \iff \langle \chi_1, \chi_2 \rangle_H = 0$, tested exactly via quotient fiber trace sums.
- **Exact $\mathrm{GL}(n, \mathbb{Q})$-conjugacy**: By Brauer–Nesbitt / Frobenius–Schur over characteristic $0$, $G_1, G_2 \le \mathrm{GL}(n, \mathbb{Q})$ are $\mathrm{GL}(n, \mathbb{Q})$-conjugate iff there exists an isomorphism $\psi: G_1 \to G_2$ preserving $\operatorname{tr}(g)$ for all $g \in G_1$.
- **1D–6D exact regression**: Running the identical codebase on CARAT's `qcatalog` in dimensions 2–6 reproduces all 124 reducible crystal families with **0 mismatches and 0 errors** (`2/2, 25/25, 145/145, 930/930, 6846/6846` $\implies$ `A004028(1..6) = 2, 10, 32, 227, 955, 7,103`).

### Q3. What independent checks exist beyond the GAP enumeration engine?
1. **Zero-dependency pure-Python exact arbitrary-precision verification** (`scripts/verify_qclasses_7d_exact.py`, runs in 3.4s): verifies all `42,747 / 42,747` groups using exact Bareiss integer determinants ($\det(g) = \pm 1$) and exact `fractions.Fraction` RREF on $g^T F g = F$ ($\dim \mathcal{F}(G)$ matches both group record and crystal family, 0 errors).
2. **Pure-Python combinatorial verification of all $p(7) = 15$ pure-`1^k` partition families** (`scripts/qclasses_7d_verify.py`): enumerates weighted binary linear codes in $\mathbb{F}_2^r$ up to $\mathrm{GL}(r, 2)$ completely independently of GAP and CARAT — **15/15 exact match** (including `1;1;1;1;1;1;1` = `30`, also matched order-by-order `{8:2, 16:9, 32:12, 64:6, 128:1}` via GAP $S_7$-orbits of subspaces of $\mathbb{F}_2^7$ with no weight-2 vector).
3. **Cross-validation of the `ReuseP` acceleration** (`scripts/qclasses_7d_finish_last2.py`): verified to produce exact identical counts against global deduplication on `4-2;2-1;1` (`2,728`), `4-2;2-2;1` (`3,542`), and `4-1;2-2;1` (`3,743`).
4. **Full 7D Bravais compatibility**: every one of the 136 families satisfies `qclasses_7d >= distinct_bravais_qclasses` against the audited `3,128` 7D Bravais lattices (`A256413(7)`).

---

## 3. Optional Expert Verification Email Draft (Bernd Souvignier / Gabriele Nebe / Tilman Schulz)

**Subject**: Complete enumeration of 7-dimensional geometric crystal classes (`A004028(7) = 42,747`) — request for sanity check

> Dear Prof. Souvignier / Prof. Nebe,
>
> Following up on our enumeration of 7-dimensional Bravais lattices (`A256413(7) = 3,128`), I have completed an enumeration of all 7-dimensional geometric crystal classes ($\mathbb{Q}$-classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$, OEIS `A004028(7)`), obtaining **`42,747`** $\mathbb{Q}$-classes across all **136** 7-dimensional crystal families:
> - Homogeneous (2 families: triclinic + irreducible `7`): **48** (`2` triclinic + `46` irreducible)
> - Reducible with `1`-block (91 families `F_6;1`): **36,785**
> - Reducible without `1`-block (43 families): **5,914**
>
> The GAP 4.16.1 + CARAT `qcatalog` pipeline first reproduced all 124 reducible crystal families in dimensions 2–6 with zero discrepancies (`2, 10, 32, 227, 955, 7,103`). In dimension 7, all 42,747 groups pass standalone pure-Python exact arbitrary-precision verification (`det = +-1` and exact rational `dim F(G)`), pure-Python $\mathrm{GL}(r, 2)$ verification on all $p(7)=15$ pure-$1^k$ partition families (15/15 exact match, e.g., `1;1;1;1;1;1;1` = `30`), from-scratch GAP bijection spot-checks (`4-3;3` = `98`, `5-2;2-1` = `62`, `3;1,1;1,1` = `31`, `3;1;1;1;1` = `150`), and full consistency with the 3,128 7D Bravais lattices.
>
> The complete dataset (all 42,747 generator sets), per-family CSV, scripts, and audit reports are archived at:
> https://github.com/JestonDeAnda/lattice-structure/releases/tag/v2.0.0
>
> Any partial 7D counts (for instance on `7-1/7-2/7-3` irreducible = 46, `4-1;3` = 894, or `1;1;1;1;1;1;1` = 30) to cross-check before finalizing the OEIS `A004028` submission would be greatly appreciated.
>
> Best regards,  
> Junqi Wang
