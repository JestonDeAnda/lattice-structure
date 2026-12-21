# Final Independent Audit Report: Complete Enumeration of 7D Geometric Crystal Classes (`OEIS A004028(7) = 42,747`)

**Verdict: PASS**

## Scope
- **Track Q2 Final-2 Fast Engine:** `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/qclasses_7d_finish_last2.py` (`LiftAndDedupSingleNo1`, `AreChiEquiv`, and the $D_8^3$ normalizer fast path)
- **Track Q2 Output (91 `reducible_with_1` families):** `data/qclasses_7d/with1_7d.json` and all 91 files in `data/qclasses_7d/with1_families/*.json`
- **Global Merged Dataset (138 crystal families):** `data/qclasses_7d/hom_7d.json`, `data/qclasses_7d/with1_families/*.json`, `data/qclasses_7d/no1_families/*.json`, `data/qclasses_7d/qclasses_7d_summary.json`, `data/qclasses_7d/qclasses_7d_by_family.csv`
- **Cross-references:** `data/stage2_7d_qclasses/families_7d.json`, `data/stage4_final/bravais_7d_complete.json` (all 3,128 7D Bravais lattices), and CARAT 6D `qcatalog`
- **Prior Passed Audits:** `audits/audit_qclasses_stage0.md` (Stage 0) and `audits/audit_qclasses_q1_q3.md` (Track Q1 + Track Q3)

All computational checks below were executed independently in Python and GAP (`/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap`).

---

## 1. Audit of `scripts/qclasses_7d_finish_last2.py`

### 1.1 Mathematical Proof of the Block-Disjointness Theorem
Let $F_6$ be a 6D crystal family with **no `1`-block** (no 1-dimensional $\mathbb{Q}$-isotypic component of multiplicity 1; in particular, for both target families `2-1;2-1;2-1` and `4-1;2-1`, every $\mathbb{Q}$-irreducible constituent has dimension $\ge 2$). Let $H_1 \le \{\pm 1\} \times G_1$ and $H_2 \le \{\pm 1\} \times G_2$ be 1-bit lifts in $F_6;1$ projecting onto $G_1, G_2 \in F_6$, respectively.

- Each $H_i$ is either $G_i \times C_2$ (where $(-1, I_6) \in H_i$ acts as $-1$ on $\mathbb{Q}^1$ and $+1$ on $\mathbb{Q}^6$) or a character graph $H_{\chi_i} = \{(\chi_i(g), g) : g \in G_i\}$ with $\langle \chi_{G_i}, \chi_i \rangle_{G_i} = 0$.
- In either case, $\mathbb{Q}^1$ is a **full $\mathbb{Q}$-isotypic component of dimension 1** of $H_i$, while every $\mathbb{Q}$-isotypic component of $H_i$ inside $\mathbb{Q}^6$ has dimension $\ge 2$ (since $F_6$ has no `1`-block).
- Consequently, $\mathbb{Q}^1$ is the **unique** 1-dimensional $\mathbb{Q}$-isotypic component of $H_i$, and $\mathbb{Q}^6$ is the unique sum of all $\mathbb{Q}$-isotypic components of dimension $\ge 2$.
- Any $X \in \mathrm{GL}(7, \mathbb{Q})$ satisfying $X H_1 X^{-1} = H_2$ must map $\mathbb{Q}$-isotypic components of $H_1$ bijectively onto those of $H_2$ preserving dimension, so $X(\mathbb{Q}^1) = \mathbb{Q}^1$ and $X(\mathbb{Q}^6) = \mathbb{Q}^6$. Thus $X = \mathrm{diag}(\lambda, A)$ with $\lambda \in \mathbb{Q}^\times$ and $A \in \mathrm{GL}(6, \mathbb{Q})$, forcing $A G_1 A^{-1} = G_2$.

**Conclusion:** Lifts arising from distinct 6D $\mathbb{Q}$-classes in $F_6$ are provably non-$\mathrm{GL}(7, \mathbb{Q})$-conjugate.

### 1.2 Mathematical Equivalence of `LiftAndDedupSingleNo1` and `AreChiEquiv`
For a fixed 6D group $G \in F_6$:
- $G \times C_2$ has order $2|G|$ and is the unique lift of order $2|G|$ (never conjugate to any $H_\chi$ of order $|G|$).
- By Section 1.1, two character lifts $H_{\chi_1}, H_{\chi_2}$ of $G$ are $\mathrm{GL}(7, \mathbb{Q})$-conjugate iff there exists $X = \mathrm{diag}(\lambda, A)$ with $A \in N_{\mathrm{GL}(6, \mathbb{Q})}(G)$ such that $\chi_2(A g A^{-1}) = \chi_1(g)$ for all $g \in G$.
- By Maschke's theorem and Noether–Deuring (characteristic 0), an automorphism $\alpha \in \mathrm{Aut}(G)$ is induced by conjugation by some $A \in \mathrm{GL}(6, \mathbb{Q})$ iff $\mathrm{Tr}_6(\alpha(g)) = \mathrm{Tr}_6(g)$ for all $g \in G$.
- Hence $H_{\chi_1} \sim_{\mathrm{GL}(7, \mathbb{Q})} H_{\chi_2} \iff \exists\,\alpha \in \mathrm{Aut}(P)$ (with $P = \mathrm{Image}(\mathrm{IsomorphismPermGroup}(G))$) such that $\mathrm{Tr}_6(\alpha(g)) = \mathrm{Tr}_6(g)$ and $\chi_2(\alpha(g)) = \chi_1(g)$ for all $g \in P$.
- Code inspection of `AreChiEquiv` (lines 208–347) confirms:
  1. Characteristic subgroup filters `Center(P)`, `DerivedSubgroup(P)`, and `Sqp = [P,P]P^2` are invariant under every $\alpha \in \mathrm{Aut}(P)$.
  2. Candidate pruning by `(ord, ccsz, inZ, inD, inSq, s1, tr6, tr6_2)` and partial product invariants `(comm, prod_ord, prod_tr6, subsz)` are all necessary conditions.
  3. Symmetry breaking at `pos = 1` using conjugacy class representatives `reps[t]` is exact because composing $\alpha$ with $\mathrm{inn}_z$ ($z \in P$) preserves both $\mathrm{Tr}_6$ and the 1D character $\chi_2$.
  4. Leaf verification uses `GroupHomomorphismByImages` (verifying all relations), checks bijectivity (`Size(Image(hmap)) = Size(P)`), and verifies exact equality of `tr6` and `chi` across all conjugacy class representatives `reps`.
  5. Bucket deduplication uses exact `pts` equality before invoking `AreChiEquiv`.

### 1.3 Critical Check: `2-1;2-1;2-1;1`, `idx=112` ($G = D_8^3$, Order 512)
Independent GAP verification directly on `v[112]` of CARAT 6D `2-1;2-1;2-1` confirmed:
- **Exact group structure:** $|G| = 512$, `G` is strictly $2+2+2$ block-diagonal, and each of the three $2 \times 2$ diagonal blocks has order $8$ with `IdGroup = [8, 3]` ($D_8$). Since $8^3 = 512 = |G|$, $G = D_8 \times D_8 \times D_8$ internally.
- **Valid characters:** $r = \mathrm{rank}_{\mathbb{F}_2}(G/[G,G]G^2) = 6$, yielding all $2^6 = 64$ linear characters $\chi: D_8^3 \to \{\pm 1\}$, every one of which satisfies $\langle \chi_G, \chi \rangle = 0$ (since $D_8$ has no 1D constituent in its faithful 2D representation).
- **Upper bound ($\le 11$):** GAP explicitly verified that `R45`, `S12`, and `S23` all normalize $G$ in $\mathrm{GL}(6, \mathbb{Q})$ (`ForAll(m_gens, g -> A*g*A^-1 in G) = true`). Under $\langle R_{45}, S_{12}, S_{23} \rangle$, the 4 linear characters of each $D_8$ factor collapse to 3 orbits ($\{1\}, \{\det\}, \{\alpha, \beta\}$), and $S_3$ permutes the three factors, yielding $\binom{3+3-1}{3} = \mathbf{10}$ character orbits + $1$ for $G \times C_2$ = **11** representatives (1 of order 1024, `ncc=250`; 10 of order 512, `ncc=125`; all `form_dim=4`).
- **Lower bound ($\ge 11$, unconditional non-conjugacy in $\mathrm{GL}(7, \mathbb{Q})$):** Independently computed the full 7D $\mathrm{GL}(7, \mathbb{Q})$-invariant power-trace signature `[|P|, |Cl(P)|, sorted([|c|, ord(r), Tr(m), Tr(m^2), Tr(m^3), det(m)])]` for all 11 output representatives:
  - **11 out of 11** full 7D power-trace signatures are **pairwise distinct** (**0 collisions**).
  - **10 out of 10** block-separated signatures `[|c|, ord(r), s1, Tr6, Tr6_2, Tr6_3, det6]` among the 10 character lifts are **pairwise distinct** (**0 collisions**).
  - Therefore, **no two of the 11 representatives can be $\mathrm{GL}(7, \mathbb{Q})$-conjugate by any element of $\mathrm{GL}(7, \mathbb{Q})$** (inside or outside $\langle R_{45}, S_{12}, S_{23} \rangle$). Exact count for `idx=112` is **11**.

### 1.4 Empirical Cross-Check of `ReuseP` (`run_family_parallel`) vs. Full Global Dedup
Executed `run_family_parallel` from `qclasses_7d_finish_last2.py` on the two largest already-completed Track Q2 monster families (both previously computed by full global deduplication):

| 7D Family | 6D Base (`qclasses_6d`) | `form_dim` | `run_family_parallel` (`ReuseP`) | Full Global Dedup (Ground Truth) | Wall Time | Verdict |
|---|---:|---:|---:|---:|---:|---|
| `4-2;2-2;1` | `4-2;2-2` (481) | 3 | **3,542** | **3,542** | 3.68s | **EXACT MATCH** |
| `4-1;2-2;1` | `4-1;2-2` (576) | 3 | **3,743** | **3,743** | 4.38s | **EXACT MATCH** |

*(In addition, the script itself cross-validated `4-2;2-1;1` = 2,728.)*

### 1.5 Exhaustive Unimodularity & Exact `form_dim` Check on the Final 2 Families
Independent Python verification (exact integer Bareiss determinant + exact rational Gaussian elimination over $\mathbb{Q}$ on $\{g^T F g = F\}$) on all Q-classes in the two newly generated checkpoint files:
- `2-1;2-1;2-1;1`: **962 / 962** Q-classes verified (`bad_matrices = 0`, `bad_form_dims = 0`, all `form_dim = 4`).
- `4-1;2-1;1`: **2,959 / 2,959** Q-classes verified (`bad_matrices = 0`, `bad_form_dims = 0`, all `form_dim = 3`).

---

## 2. Global Dataset Audit (`data/qclasses_7d/`)

### 2.1 Raw File Re-Sum & Cross-File Consistency
Re-summed directly from raw per-family JSON files (`hom_7d.json`, all 91 `with1_families/*.json`, and all 43 `no1_families/*.json`), verifying `status == "ok"` and `qclass_count == len(qclasses)` for every file:

| Track | Families | Raw File Sum | Summary JSON (`qclasses_7d_summary.json`) | Track Index JSON | CSV (`qclasses_7d_by_family.csv`) | Match |
|---|---:|---:|---:|---:|---:|---|
| Q1: Homogeneous (triclinic + irred) | 4 *(2 CSV rows)* | **48** (2 + 46) | 48 | — | 48 | **EXACT** |
| Q2: `reducible_with_1` | 91 | **36,785** *(from 7,103 6D)* | 36,785 | 36,785 (`with1_7d.json`) | 36,785 | **EXACT** |
| Q3: `reducible_no_1` | 43 | **5,914** | 5,914 | 5,914 (`no1_7d.json`) | 5,914 | **EXACT** |
| **Total (`OEIS A004028(7)`)** | **138** | **42,747** | **42,747** | — | **42,747** | **EXACT** |

*(Note: `qclasses_7d_by_family.csv` has 136 data rows because the 3 irreducible 7D families `7-1`, `7-2`, `7-3` are aggregated into a single row `7-1 / 7-2 / 7-3 (irred)` with `qclasses_7d = 46`; all 135 other families have individual rows matching raw files 100%.)*

Global order histogram recomputed from all 42,747 raw Q-classes matches `qclasses_7d_summary.json` identically: **136 distinct group orders**, maximum order **2,903,040** ($W(E_7)$).

### 2.2 Lower Bounds on All 91 `F_6;1` Families
- **Universal bound (`qclasses_7d >= qclasses_6d`):** Verified across all **91 / 91** `reducible_with_1` families (**0 failures**).
- **No-`1`-block factor-of-2 bound (`qclasses_7d >= 2 * qclasses_6d`):**
  - Across all **37 / 37** `F_6;1` families where $F_6$ has **no 1D constituent at all** (neither `1` nor `1,1,...`), `qclasses_7d >= 2 * qclasses_6d` holds with **0 failures** (since every $G \in F_6$ admits at least $G \times C_2$ and $H_{\chi_{\text{triv}}}$, and distinct 6D classes are block-disjoint).
  - Among the 22 families where $F_6$ has a `1,1,...` block (multiplicity $\ge 2$) but no isolated `1`-block, 20 satisfy `qclasses_7d >= 2 * qclasses_6d`, while exactly 2 families (`1,1,1,1,1,1;1`: $3 < 2\cdot 2$ and `1,1,1,1;1,1;1`: $5 < 2\cdot 3$) legitimately fall below $2\cdot\mathrm{qclasses\_6d}$ because $G = \{I_6\}$ and $G = \langle\mathrm{diag}(I_4, -I_2)\rangle$ exhaust all linear characters of $G$ within $\chi_G$, leaving only the direct product $G \times C_2$ as a valid lift.

### 2.3 Independent Spot-Checks of Two `with1` Families Whose $F_6$ Contains a `1`-Block
1. **`1;1;1;1;1;1;1`** (pure $1^7$):
   A Q-class in $1^7$ is a subgroup $G \le C_2^7$ whose 7 coordinate characters are pairwise distinct, modulo $S_7$ coordinate permutations — equivalently, an $S_7$-orbit of subspaces $W = G^\perp \le \mathbb{F}_2^7$ ($\dim W \in \{0,1,2,3,4\}$) containing **no vector of Hamming weight 2**. Independent GAP orbit enumeration gave:
   - $|G| = 128$ ($\dim W = 0$): 1 orbit (1 subspace)
   - $|G| = 64$ ($\dim W = 1$): 6 orbits (106 subspaces)
   - $|G| = 32$ ($\dim W = 2$): 12 orbits (1,519 subspaces)
   - $|G| = 16$ ($\dim W = 3$): 9 orbits (2,830 subspaces)
   - $|G| = 8$ ($\dim W = 4$): 2 orbits (240 subspaces)
   - **Total = 30** — exact order-by-order match with `with1_families/1__1__1__1__1__1__1.json` (`{8: 2, 16: 9, 32: 12, 64: 6, 128: 1}`).
2. **`3;1;1;1;1`** ($F_6 = \text{3;1;1;1}$, 65 6D Q-classes):
   Independent from-scratch GAP lift + full global $\mathrm{GL}(7, \mathbb{Q})$ deduplication (`LiftOneBlock` + `DedupQClasses`) from CARAT 6D `3;1;1;1`:
   - Raw candidates: 466; Independent unique: **150**; JSON unique: **150**; Union unique: **150** — **EXACT 1-to-1 $\mathrm{GL}(7, \mathbb{Q})$ BIJECTION**.

### 2.4 Global Bravais Lattice Cross-Check (`bravais_7d_complete.json`, All 3,128 Lattices Across 138 Families)
- Exact 138-to-138 family match between `bravais_7d_complete.json` (3,128 Bravais $\mathbb{Z}$-classes) and `families_7d.json` (**0 missing, 0 extra, 0 empty**).
- Homogeneous families: triclinic `1,1,1,1,1,1,1` (1 Bravais $\mathbb{Z}$-class, 1 Bravais $\mathbb{Q}$-class $\le$ 2 Q-classes); irreducible `7-1`, `7-2`, `7-3` (3 + 2 + 2 = 7 Bravais $\mathbb{Z}$-classes, 3 Bravais $\mathbb{Q}$-classes $\le$ 46 Q-classes).
- Reducible families (134 families):
  - **115 families** already satisfy `qclasses_7d >= bravais_zclasses >= distinct_bravais_qclasses >= 1`.
  - For all **19 families** where `qclasses_7d < bravais_zclasses` (due to centering splitting a single Bravais $\mathbb{Q}$-class into many $\mathbb{Z}$-classes), independent GAP $\mathrm{GL}(7, \mathbb{Q})$ deduplication of all Bravais groups in each family confirmed `qclasses_7d >= distinct_bravais_qclasses` with **0 failures** (e.g., `1;1;1;1;1;1;1`: $z=123 \to b_Q=6 \le 30$; `1,1;1;1;1;1;1`: $z=186 \to b_Q=5 \le 30$; `2-1,2-1;1;1;1`: $z=80 \to b_Q=4 \le 24$; `3,3;1`: $z=20 \to b_Q=3 \le 16$).

---

## 3. Final Verdict

**PASS.** Every mathematical theorem, algorithmic optimization (`Block-Disjointness`, `ReuseP`, `AreChiEquiv`, and the $D_8^3$ normalizer shortcut), raw checkpoint sum, cross-family consistency check, and Bravais lattice lower bound has been independently verified with **0 errors and 0 discrepancies**. The complete 7-dimensional geometric crystal class count is confirmed as:

$$\text{OEIS A004028}(7) = 48 + 36{,}785 + 5{,}914 = \mathbf{42{,}747}.$$
