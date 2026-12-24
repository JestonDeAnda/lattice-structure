# 7-Dimensional Geometric Crystal Classes (`OEIS A004028(7)`) — Final Report

**Result:** There are exactly **`42,747`** geometric crystal classes ($\mathbb{Q}$-classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$) in dimension 7, distributed across all **136** 7-dimensional crystal families.

| Dimension $n$ | Crystal Families | Bravais Lattices (`A256413`) | Geometric Crystal Classes (`A004028`) | Ratio $A004028(n)/A004028(n-1)$ |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 2 | — |
| 2 | 4 | 5 | 10 | 5.00× |
| 3 | 6 | 14 | 32 | 3.20× |
| 4 | 23 | 64 | 227 | 7.09× |
| 5 | 32 | 189 | 955 | 4.21× |
| 6 | 91 | 841 | 7,103 | 7.44× |
| **7** | **136** | **3,128** | **42,747** | **6.02×** |

*(Note: CARAT `qcatalog` and OEIS `A004028` agree on `2, 10, 32, 227, 955, 7103` for $n=1..6$; the Plesken–Schulz 2000 paper's original `7104` was later corrected by CARAT/OEIS to `7103`.)*

---

## 1. Exact Breakdown Across All 136 7D Crystal Families

| Track | Category | Crystal Families | 7D $\mathbb{Q}$-Classes | Share | Data Artifact |
|---|---|---:|---:|---:|---|
| **Q1** | Homogeneous — Triclinic (`1,1,1,1,1,1,1`) | 1 | **2** | 0.005% | `data/qclasses_7d/hom_7d.json` |
| **Q1** | Homogeneous — Irreducible (`7`: 3 IMF $\mathbb{Q}$-classes) | 1 | **46** | 0.108% | `data/qclasses_7d/hom_7d.json` |
| **Q2** | Reducible with `1`-block (`F_6;1`) | 91 | **36,785** | 86.053% | `data/qclasses_7d/with1_7d.json` + `with1_families/*.json` |
| **Q3** | Reducible without `1`-block (26 `1^k`-lifts + 17 Goursat) | 43 | **5,914** | 13.835% | `data/qclasses_7d/no1_7d.json` + `no1_families/*.json` |
| **Total** | **All 7D Crystal Families** | **136** | **42,747** | **100.0%** | `data/qclasses_7d/qclasses_7d_summary.json` |

### Key Structural Highlights
- **Distinct group orders:** `136` distinct orders, ranging from `1` (`C_1`, triclinic) to `2,903,040` (`W(E_7)`).
- **Exact small-order sanity checks:**
  - Order `1`: `1` (trivial group)
  - Order `2`: `7` (involutions with $1, 2, 3, 4, 5, 6, 7$ eigenvalues equal to $-1$)
  - Order `3`: `3` ($1, 2, 3$ primitive 2D $\zeta_3$-blocks)
  - Order `5`: `1` (unique 4D $\zeta_5$-block + $I_3$)
  - Order `7`: `1` (unique 6D $\zeta_7$-block + $I_1$)
  - Maximal irreducible orders: `2,903,040` ($W(E_7)$, count `1`), `645,120` ($W(B_7)$, count `1`), `80,640` ($W(A_7)\times C_2$, count `1`; $\mathbb{Q}$-conjugate to an index-36 maximal subgroup of $W(E_7)$).
- **Top 10 Largest 7D Crystal Families (by $\mathbb{Q}$-class count):**
  1. `4-1;2-2;1`: **3,743** (from 576 in 6D `4-1;2-2`)
  2. `4-2;2-2;1`: **3,542** (from 481 in 6D `4-2;2-2`)
  3. `2-2;2-2;2-1;1`: **3,107** (from 358 in 6D `2-2;2-2;2-1`)
  4. `4-1;2-1;1`: **2,959** (from 399 in 6D `4-1;2-1`)
  5. `4-2;2-1;1`: **2,728** (from 343 in 6D `4-2;2-1`)
  6. `2-2;2-1;2-1;1`: **2,552** (from 277 in 6D `2-2;2-1;2-1`)
  7. `2-2;2-2;2-2;1`: **1,842** (from 264 in 6D `2-2;2-2;2-2`)
  8. `2-2;2-1;1;1;1`: **1,525** (from 433 in 6D `2-2;2-1;1;1`)
  9. `2-2;2-2;1;1;1`: **1,130** (from 358 in 6D `2-2;2-2;1;1`)
  10. `4-1;1;1;1`: **1,005** (from 365 in 6D `4-1;1;1`)

---

## 2. Methodology

1. **Exact $\mathrm{GL}(n, \mathbb{Q})$-Conjugacy Criterion (Brauer–Nesbitt / Frobenius–Schur):**
   Two finite matrix groups $G_1, G_2 \le \mathrm{GL}(n, \mathbb{Q})$ are $\mathrm{GL}(n, \mathbb{Q})$-conjugate iff there exists a group isomorphism $\psi: G_1 \to G_2$ such that $\operatorname{tr}(\psi(g)) = \operatorname{tr}(g)$ for all $g \in G_1$.
   - Elementary abelian 2-groups ($C_2^r$) are handled in closed form via exact Walsh–Hadamard character extraction and $\mathrm{GL}(r, 2)$ multiplicity-preserving basis backtracking (`ElemAb2AreQEquiv`).
   - General groups are deduplicated via permutation-group conjugacy-class invariants (`FormDim`, `Size`, `DerivedSubgroup`, `Center`, `Exponent`, power-trace/determinant multiset) followed by exact pruned trace-preserving isomorphism search (`BacktrackIso`) with inner-automorphism symmetry breaking.
2. **Track Q1 (Homogeneous, 2 families):**
   - Triclinic `1,1,1,1,1,1,1`: `{+I_7}` and `{+-I_7}` (`2` classes).
   - Irreducible `[7]`: Because $7$ is prime and $\varphi(m) \ne 7$ for all $m$, every $\mathbb{Q}$-irreducible finite subgroup of $\mathrm{GL}(7, \mathbb{Q})$ is absolutely irreducible ($\dim \mathcal{F}(H) = 1$, $7 \mid |H|$). Enumerated all conjugacy classes of subgroups of the 3 IMF maximal groups in GAP `CrystCat` (`ImfMatrixGroup(7, 1..3)`: $W(B_7)$, $W(E_7)$, $W(A_7) \times C_2$) with $\dim \mathcal{F}(H) = 1$ and deduplicated up to exact $\mathrm{GL}(7, \mathbb{Q})$-conjugacy (`46` classes).
3. **Track Q2 & Q3 (All 134 Reducible Families):**
   - **`1^k`-block 1-bit lifts (`LiftOneBlock`)**: Applied to all 91 `F_6;1` families ($k=1$, from all 7,103 6D $\mathbb{Q}$-classes in CARAT `qcatalog/dim6`) and 26 `reducible_no_1` families containing a `1^k` block ($k \in \{2, 3, 4, 5\}$). Generates $G \times C_2$ and all character twists $\{(\chi(g)I_k, g)\}$ with $\chi \in \operatorname{Hom}(G, \{\pm 1\})$ satisfying $\langle \chi_G, \chi \rangle_G = 0$.
   - **Goursat subdirect products (`GoursatSubdirectBatch`)**: Applied to the 17 non-`1^k` `reducible_no_1` families using exact Goursat fiber products $H(N_1, N_2, a \circ \phi)$ over `RightTransversal(Aut(Q_2), Inn(Q_2))`, filtered before matrix construction via the exact Frobenius–Schur quotient fiber-trace orthogonality identity $\sum_j |C_{1,j}| S_1[j] S_2[\mathrm{class}(a(\phi(r_{1,j})))] = 0 \iff \dim \mathcal{F}(H) = \dim \mathcal{F}(G_1) + \dim \mathcal{F}(G_2)$.
   - **Block-disjoint `ReuseP` acceleration (`qclasses_7d_finish_last2.py`)**: For `2-1;2-1;2-1;1` and `4-1;2-1;1` (where $F_6$ has no `1`-block), lifts from distinct 6D $\mathbb{Q}$-classes are provably non-conjugate and every character lift reuses $P = \mathrm{Image}(\mathrm{IsomorphismPermGroup}(G))$. Cross-validated to 100% exact equality on `4-2;2-1;1` (`2,728`), `4-2;2-2;1` (`3,542`), and `4-1;2-2;1` (`3,743`).

---

## 3. Verification & Independent Audits

Every stage passed independent subagent auditing with **0 discrepancies**:

1. **Stage 0 Regression (`audits/audit_qclasses_stage0.md` — `PASS`):**
   - Exact reproduction of **all 124 reducible families in dimensions 2–6** against CARAT `qcatalog`:
     - `dim 2`: `2 / 2`, `dim 3`: `25 / 25`, `dim 4`: `145 / 145`, `dim 5`: `930 / 930`, `dim 6`: `6,846 / 6,846` (`0` mismatches, `0` errors).
   - Combined with homogeneous families, reproduces `OEIS A004028(1..6) = 2, 10, 32, 227, 955, 7,103` verbatim.
   - Independent 1-to-1 bijection checks on dim-6 families `3;3` (60/60), `4-1;1,1` (141/141), `5-1;1` (43/43).
2. **Track Q1 & Q3 Independent Audit (`audits/audit_qclasses_q1_q3.md` — `PASS`):**
   - Verified 48/48 homogeneous and 5,914/5,914 no-`1` groups for $7\times 7$ unimodularity, exact rational `form_dim`, absolute irreducibility ($\langle \chi, \chi \rangle = 1$ for all 46 irreducible groups), and pairwise non-conjugacy.
   - From-scratch GAP 1-to-1 bijection checks (without `qclasses_lib.g`) on `4-3;3` (98/98), `5-2;2-1` (62/62), `3;1,1;1,1` (31/31).
   - All 89/89 Bravais $\mathbb{Q}$-classes across those 43 families explicitly contained.
3. **Global Verification (`scripts/qclasses_7d_verify.py`) & Final Independent Audit (`audits/audit_qclasses_final.md` — `PASS`):**
   - All **42,747 / 42,747** groups verified to have valid $7 \times 7$ unimodular integer generators ($\det \in \{\pm 1\}$) and exact `form_dim` (`0` errors).
   - **Pure-Python independent combinatorial check** of all $p(7) = 15$ pure-`1^k` partition families (elementary abelian 2-groups up to $\mathrm{GL}(r, 2)$): **15 / 15 exact match** (including `1;1;1;1;1;1;1` = `30`, also independently matched order-by-order via GAP $S_7$-orbits of subspaces of $\mathbb{F}_2^7$ without weight-2 vectors).
   - For $D_8^3$ (`idx=112` in `2-1;2-1;2-1;1`), all **11 / 11** representatives verified to have pairwise distinct full 7D $\mathrm{GL}(7, \mathbb{Q})$-invariant power-trace signatures (unconditional lower bound $\ge 11$ matching upper bound $\le 11$).
   - Independent from-scratch GAP 1-to-1 bijection check on `3;1;1;1;1` (`150 / 150`).
   - All 136 / 136 families satisfy `qclasses_7d >= distinct_bravais_qclasses` against the audited 3,128 7D Bravais lattices (`bravais_7d_complete.json`).

---

## 4. Key Files

- **Scripts:**
  - `scripts/qclasses_lib.g` — core GAP 4.16.1 Q-class lift/Goursat/conjugacy library
  - `scripts/qclasses_stage0.py` — 1D–6D exact regression against CARAT `qcatalog`
  - `scripts/qclasses_7d_hom.py` — Track Q1 (2 homogeneous families -> `48`)
  - `scripts/qclasses_7d_with1.py` & `scripts/qclasses_7d_finish_last2.py` — Track Q2 (91 `;1` families -> `36,785`)
  - `scripts/qclasses_7d_no1.py` — Track Q3 (43 no-`1` families -> `5,914`)
  - `scripts/qclasses_7d_verify.py` — global verification & aggregation
- **Data:**
  - `data/qclasses_7d/qclasses_7d_summary.json` — summary, breakdown, pure-1 checks, order histogram
  - `data/qclasses_7d/qclasses_7d_by_family.csv` — all 7D families sorted by $\mathbb{Q}$-class count
  - `data/qclasses_7d/hom_7d.json`, `with1_7d.json`, `no1_7d.json`, `with1_families/*.json`, `no1_families/*.json` — complete generator dataset for all `42,747` 7D geometric crystal classes
- **Audits:**
  - `audits/audit_qclasses_stage0.md` (`PASS`)
  - `audits/audit_qclasses_q1_q3.md` (`PASS`)
  - `audits/audit_qclasses_final.md` (`PASS`)
