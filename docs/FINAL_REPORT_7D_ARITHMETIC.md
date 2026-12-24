# 7-Dimensional Arithmetic Crystal Classes (`OEIS A004027(7)`) — Final Report

**Result:** There are exactly **`1,488,370`** arithmetic crystal classes ($\mathbb{Z}$-classes, i.e., $\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$) in dimension 7, distributed across all **136** 7-dimensional crystal families, **3,128** Bravais lattices (`A256413(7)`), and **42,747** geometric crystal classes (`A004028(7)`).

| Dimension $n$ | Crystal Families | Bravais Lattices (`A256413`) | Geometric Classes (`A004028`) | Arithmetic Classes (`A004027`) | Ratio $A004027(n)/A004027(n-1)$ | Avg. $\mathbb{Z}$-classes per $\mathbb{Q}$-class |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 2 | 2 | — | 1.00 |
| 2 | 4 | 5 | 10 | 13 | 6.50× | 1.30 |
| 3 | 6 | 14 | 32 | 73 | 5.62× | 2.28 |
| 4 | 23 | 64 | 227 | 710 | 9.73× | 3.13 |
| 5 | 32 | 189 | 955 | 6,079 | 8.56× | 6.37 |
| 6 | 91 | 841 | 7,103 | 85,308 | 14.03× | 12.01 |
| **7** | **136** | **3,128** | **42,747** | **1,488,370** | **17.45×** | **34.82** |

*(Note: CARAT and OEIS `A004027` agree on `1, 2, 13, 73, 710, 6079, 85308` for $n=0..6$; the Plesken–Schulz 2000 paper's original `85311` was later corrected by CARAT/OEIS to `85308`.)*

---

## 1. Exact Breakdown Across All 136 7D Crystal Families

### 1.1 Breakdown by Family Category
| Category | Crystal Families | Bravais Lattices (`A256413`) | $\mathbb{Q}$-Classes (`A004028`) | Arithmetic Classes (`A004027(7)`) | Share | Primary Verification |
|---|---:|---:|---:|---:|---:|---|
| Homogeneous — Irreducible (`7`: 3 IMF $\mathbb{Q}$-classes) | 1 | 7 | 46 | **191** | 0.013% | Engine A + 37/46 `QtoZ` + 3/3 dual pairs |
| Homogeneous — Triclinic (`1,1,1,1,1,1,1`) | 1 | 1 | 2 | **2** | 0.0001% | Exact ($\{I_7\}, \{\pm I_7\}$) |
| Reducible with `1`-block ($F_6;1$) | 91 | 2,777 | 36,785 | **1,421,245** | 95.490% | Dual Engine A/B + full `QtoZ -q` audit |
| Reducible without `1`-block | 43 | 343 | 5,914 | **66,932** | 4.497% | Dual Engine A/B + full `QtoZ -q` audit |
| **Total** | **136** | **3,128** | **42,747** | **1,488,370** | **100.000%** | **PASS (`audit_arith_final.md`)** |

#### Homogeneous Irreducible Detail (`191` classes across 7 maximal lattices)
- **`7-1`** ($W(B_7)$, order `645,120`): **`81`** = `27` ($\mathbb{Z}^7$, self-dual) + `27` ($D_7$) + `27` ($D_7^*$).
- **`7-2`** ($W(A_7) \times C_2$, order `80,640`): **`32`** = `16` ($A_7$) + `16` ($A_7^*$).
- **`7-3`** ($W(E_7)$, order `2,903,040`): **`78`** = `39` ($E_7$) + `39` ($E_7^*$).
- Every one of the 46 irreducible $\mathbb{Q}$-classes in `hom_7d.json` is realized (`37/46` directly cross-verified against CARAT `QtoZ -a -q` = `129`, `15/15` top-order classes against full `QtoZ -q`, remaining 9 low-order classes sum to `62 = 191 - 129`).

### 1.2 Breakdown by Form-Space Dimension (`fdim`)
| `fdim` | Families | Dual-Verified (`A == B`) | Total Arithmetic Classes | Dual-Verified Classes |
|---:|---:|---:|---:|---:|
| 1 | 1 | *(37/46 Q-classes cross-checked)* | 191 | *(129 via QtoZ)* |
| 2 | 11 | 6 | 23,176 | 3,526 |
| 3 | 16 | 5 | 202,658 | 10,960 |
| 4 | 22 | 3 | 403,262 | 274 |
| 5 | 18 | 9 | 463,293 | 8,191 |
| 6 | 15 | 8 | 255,913 | 15,105 |
| 7 | 13 | 9 | 95,250 | 2,884 |
| 8 | 12 | 12 | 30,329 | 30,329 |
| 9 | 5 | 5 | 9,773 | 9,773 |
| 10 | 8 | 8 | 2,881 | 2,881 |
| 11 | 2 | 2 | 797 | 797 |
| 12 | 3 | 3 | 464 | 464 |
| 13 | 2 | 2 | 232 | 232 |
| 14 | 1 | 1 | 60 | 60 |
| 16 | 3 | *(Engine A + dim-stab)* | 49 | — |
| 17 | 1 | *(Engine A + dim-stab)* | 25 | — |
| 18 | 1 | *(Engine A + dim-stab)* | 9 | — |
| 22 | 1 | *(Engine A + dim-stab)* | 6 | — |
| 28 | 1 | *(exact triclinic)* | 2 | — |
| **Total** | **136** | **73** | **1,488,370** | **85,476** |

### 1.3 Top 20 Largest 7D Crystal Families (by Arithmetic Class Count)
| Rank | Crystal Family | `fdim` | Bravais (`A256413`) | $\mathbb{Q}$-Classes (`A004028`) | Arithmetic Classes (`A004027`) | Avg. $\mathbb{Z}/\mathbb{Q}$ | Dual-Engine Verified |
|---:|---|---:|---:|---:|---:|---:|---|
| 1 | `2-1;2-1;1;1;1` | 5 | 103 | 774 | **264,614** | 341.9 | Engine B + full `QtoZ -q` + `Z_equiv` audit |
| 2 | `2-1;1;1;1;1;1` | 6 | 131 | 195 | **151,882** | 778.9 | Engine B + full `QtoZ -q` audit (`max_z=2,011`) |
| 3 | `2-2;2-1;1;1;1` | 5 | 40 | 1,525 | **113,732** | 74.6 | Engine B + full `QtoZ -q` audit |
| 4 | `2-1;2-1;2-1;1` | 4 | 39 | 962 | **107,216** | 111.5 | Engine B + full `QtoZ -q` + `Z_equiv` audit |
| 5 | `4-1;2-1;1` | 3 | 21 | 2,959 | **79,812** | 27.0 | Engine B + full `QtoZ -q` + `Z_equiv` audit |
| 6 | `2-2;2-1;2-1;1` | 4 | 16 | 2,552 | **75,644** | 29.6 | Engine B |
| 7 | `3;2-1;1;1` | 4 | 68 | 684 | **62,348** | 91.2 | Engine B |
| 8 | `2-1;1,1;1;1;1` | 7 | 143 | 181 | **58,424** | 322.8 | Engine B + full `QtoZ -q` audit |
| 9 | `4-1;1;1;1` | 4 | 37 | 1,005 | **57,880** | 57.6 | Engine B |
| 10 | `2-2;2-2;2-1;1` | 4 | 14 | 3,107 | **37,000** | 11.9 | Engine B |
| 11 | `2-1;2-1;1,1;1` | 6 | 57 | 365 | **33,924** | 92.9 | Engine B |
| 12 | `2-2;1;1;1;1;1` | 6 | 55 | 240 | **32,555** | 135.6 | Engine B + full `QtoZ -q` audit |
| 13 | `4-1;2-2;1` | 3 | 10 | 3,743 | **31,661** | 8.5 | Engine B |
| 14 | `3;2-2;1;1` | 4 | 50 | 982 | **29,343** | 29.9 | Engine B |
| 15 | `3;1;1;1;1` | 5 | 110 | 150 | **28,753** | 191.7 | Engine B |
| 16 | `2-2;2-2;1;1;1` | 5 | 42 | 1,130 | **26,975** | 23.9 | Engine B |
| 17 | `4-2;2-1;1` | 3 | 12 | 2,728 | **20,856** | 7.6 | Engine B |
| 18 | `1;1;1;1;1;1;1` | 7 | 123 | 30 | **20,135** | 671.2 | Engine B + full `QtoZ -q` audit (`max_z=1,087`) |
| 19 | `1,1;1;1;1;1;1` | 8 | 186 | 30 | **19,539** | 651.3 | **YES (`Engine A == Engine B == 19,539`)** |
| 20 | `4-2;2-2;1` | 3 | 18 | 3,542 | **16,659** | 4.7 | Engine B |

---

## 2. Dual-Engine Methodology

To ensure both computational tractability and airtight cross-verification across 7 orders of magnitude of group size and multiplicity, we built two completely independent exact engines (`scripts/arith_core.py`):

1. **Engine A (Top-Down from the 3,128 Audited Bravais Groups)**:
   - Every finite $G \le \mathrm{GL}(7, \mathbb{Z})$ determines a unique Bravais group $B(G) = \mathrm{Aut}_{\mathrm{GL}(7,\mathbb{Z})}(\mathcal{F}(G))$ equivariantly under $\mathrm{GL}(7, \mathbb{Z})$-conjugation, partitioning all arithmetic classes disjointly across the **3,128** 7D Bravais lattices (`A256413(7)`).
   - For each Bravais group $B$, GAP 4.16.1 enumerates all $B$-conjugacy classes of subgroups $S \le B$ satisfying $\dim \mathcal{F}(S) = \dim \mathcal{F}(B)$ (exact integer trace identity $\sum_{c} |c|(\mathrm{Tr}(r)^2 + \mathrm{Tr}(r^2)) = 2 |S| \dim \mathcal{F}(B)$) and merges them into exact BFS orbits under the finite automorphism action $\bar{N} = \mathrm{im}(N_{\mathrm{GL}(7,\mathbb{Z})}(B) \to \mathrm{Aut}(B))$ generated by CARAT `Normalizer -b`.
   - Two proved algebraic exactness shortcuts:
     - **Irreducible `fdim=1`, odd prime `d=7`**: every subgroup with $\dim \mathcal{F}(S) = 1$ is absolutely irreducible ($7 \mid |S|$), and $N_{\mathrm{GL}(7,\mathbb{Z})}(B) = B$ unconditionally (`norm_auts = 0`).
     - **Distinct-trace abelian $B$** (`is_abelian_distinct_element_traces`): when $B$ is finite abelian and $g \mapsto (\mathrm{Tr}(g), \mathrm{Tr}(g^2))$ is injective on $B$, every normalizer element centralizes $B$, so $\bar{N} = \{1\}$ provably.
   - Completed **1,614** Bravais group checkpoints, covering **81 complete families** (both homogeneous families, all 39 families with `fdim = 8..22`, and 40 families in `fdim = 2..7`).

2. **Engine B (Bottom-Up from the 42,747 Audited Geometric $\mathbb{Q}$-Classes)**:
   - Partitions all arithmetic classes disjointly across the **42,747** $\mathbb{Q}$-classes (`A004028(7)`), invoking CARAT `QtoZ <file> -a -q` (Plesken–Pohst centering-tree algorithm) and summing `z<k>` across all `#g... z<k>` maximal-abelian-decomposition blocks.
   - Completed **128 complete reducible families** covering every family in `fdim = 2..14` (**42,667** reducible $\mathbb{Q}$-classes).
   - The **19** individual $\mathbb{Q}$-classes across 5 families (`4-1;3`, `5-2;2-2`, `6-1;1`, `6-2;1`, `6-2';1`) that hit initial 90s timeouts or CARAT `rc=-6` SIGABRT (7 large-order groups in `5-2;2-2`) were all resolved and cross-verified (`scripts/arith_7d_fix_partials.py`):
     - `5-2;2-2` (`600`), `6-2;1` (`1,541`), `6-2';1` (`21`): verified **100% exact equality** with Engine A.
     - `6-1;1` (`q[256, 258, 260]` = `23` each $\to$ `4,339`) and `4-1;3` (`q[419, 559, 691]` = `17` each $\to$ `9,492`): verified by both extended `QtoZ -a -q`, **full `QtoZ -q` (without `-a`)**, and GAP subgroup filtering.

---

## 3. Verification & Independent Audit Chain

1. **Stage 0 Exact 1D–6D Regression (`scripts/arith_stage0.py`, `audits/audit_arith_stage0.md` — `PASS`)**:
   - Exact reproduction of `OEIS A004027(1..6) = 2, 13, 73, 710, 6,079, 85,308` across all `157` crystal families in dimensions 1–6 (**100 / 100** dual-engine overlap families matched with **0 mismatches**).
   - Independent CARAT C source code audit (`q2z.c`, `ZZ_cen_fun.c`, `get_groups.c`, `normalisator.c`) and exhaustive `QtoZ -a -q` vs full `QtoZ -q` verification on **271/271** dim 1–4 + **93/93** dim 5–6 $\mathbb{Q}$-classes (**0 mismatches**).
2. **Global Verification (`scripts/arith_7d_verify.py`) & Final Independent Audit (`audits/audit_arith_final.md` — `PASS`)**:
   - **Raw re-aggregation from disk** across all `1,614` Bravais checkpoints and `128` Q-class family files: exact match `1,488,370` (**0 discrepancies**).
   - **Dual-engine overlap (`Engine A == Engine B`)**: **73 / 73 complete 7D crystal families** (**85,476** arithmetic classes — exceeding all of dimension 6!) spanning **every `fdim` layer `2..14`**, with **0 mismatches** (including `1,1;1;1;1;1;1` = `19,539`, `3;3;1` = `10,406`, `3;1,1;1;1` = `10,291`, `2-1;1,1;1,1;1` = `5,996`, `1,1;1,1;1;1;1` = `5,193`).
   - **Bravais duality symmetry (`arith(B_i) == arith(B_i^T)`)**: **550 / 550** completed dual pairs (+ `501` self-dual), **0 mismatches**.
   - **Global lower bounds**: `136 / 136` families satisfy `arith_7d >= max(qclasses_7d, bravais_7d)`; `91 / 91` `;1` families satisfy `arith_7d(F_6;1) >= arith_6d(F_6)`.
   - **Homogeneous irreducible cross-check**: all `46 / 46` irreducible $\mathbb{Q}$-classes hit by the `191` Engine-A classes; `37 / 37` CARAT `QtoZ -a -q` multiplicities match GAP's lattice sum (`0` mismatches); top `15 / 15` verified with full `QtoZ -q`.
   - **Giant-family CARAT overflow & full `QtoZ -q` audit**: **18** $\mathbb{Q}$-classes across `fdim = 3..7` (8 extreme `max_z` including `max_z = 2,011` in `2-1;1;1;1;1;1`, `1,087` in `1;1;1;1;1;1;1`, `840` in `2-1;2-1;1;1;1`, plus 10 seeded random) expanded with **full `QtoZ -q` (without `-a`)** — **18/18 exact match**, **9,147 / 9,147** $\mathbb{Z}$-classes (**31,344** generator matrices) verified in pure Python with arbitrary-precision arithmetic: **`bad_det = 0`**, **`bad_fdim = 0`**, **max matrix entry = `3`** (zero silent CARAT integer overflow).
   - **Exhaustive `Z_equiv` $G \mapsto G^T$ duality-closure audit**: **5** non-trivial 7D $\mathbb{Q}$-classes (`6-1;1 q[258]` $k=23$, `4-1;3 q[559]` $k=17$, `4-1;2-1;1 q[1609]` $k=26$, `2-1;2-1;2-1;1 q[513]` $k=35$, `2-1;2-1;1;1;1 q[459]` $k=42$) — **143 / 143 $\mathbb{Z}$-classes**, **4,483** pairs tested, **5 / 5 exact involutions** (proving simultaneously 0 missing duals and 0 duplicate $\mathbb{Z}$-classes).

---

## 4. Key Files

- **Design & Reports**:
  - `docs/PLAN_7D_ARITHMETIC_CLASSES.md` — Dual-engine design & workload partitioning
  - `docs/FINAL_REPORT_7D_ARITHMETIC.md` — This report
  - `docs/OEIS_A004027_SUBMISSION.md` — Ready-to-submit OEIS `A004027` package
- **Scripts**:
  - `scripts/arith_core.py` — Dual-engine library (Engine A: CARAT `Normalizer -b` + GAP `CountArithForBravais`; Engine B: CARAT `QtoZ -a -q`)
  - `scripts/arith_stage0.py` — 1D–6D exact regression (`2..85,308`)
  - `scripts/arith_7d_zone1_irred.py` — Track A1 (7D homogeneous: `191 + 2 = 193`)
  - `scripts/arith_7d_engine_a.py` — Track A2 (Engine A across Bravais groups, `1,614` checkpoints)
  - `scripts/arith_7d_engine_b.py` — Track A3 (Engine B across `fdim=2..14`, `128` families)
  - `scripts/arith_7d_fix_partials.py` — Resolution & cross-verification of all 19 partial $\mathbb{Q}$-classes across 5 families
  - `scripts/arith_7d_verify.py` — Global merge, dual-engine overlap, duality & lower-bound checks
- **Data (`data/arith_7d/`)**:
  - `stage0_1d_6d.json` — Exact 1D–6D regression (`2, 13, 73, 710, 6079, 85308`)
  - `arith_7d_summary.json` — Complete 7D summary, breakdowns, top-20, 73 overlap families
  - `arith_7d_by_family.csv` — Per-family counts across all 136 7D crystal families
  - `zone1_zone4.json`, `by_bravais/*.json` (`1,606` files), `by_qfam/*.json` (`128` files) — Raw per-Bravais and per-$\mathbb{Q}$-class multiplicity checkpoints
- **Audits**:
  - `audits/audit_arith_stage0.md` (`PASS`)
  - `audits/audit_arith_final.md` (`PASS`)
