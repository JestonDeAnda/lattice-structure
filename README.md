# 7-Dimensional Crystallographic Classification (`OEIS A256413(7)`, `A004028(7)` & `A004027(7)`)

Complete, independently audited enumerations in dimension 7:
1. **7-Dimensional Bravais Lattices (`OEIS A256413(7)`)**: **`3,128`** Bravais lattices ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of Bravais groups) across **`136`** crystal families.
2. **7-Dimensional Geometric Crystal Classes (`OEIS A004028(7)`)**: **`42,747`** geometric crystal classes ($\mathrm{GL}(7, \mathbb{Q})$-conjugacy classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$) across all **`136`** crystal families.
3. **7-Dimensional Arithmetic Crystal Classes (`OEIS A004027(7)`)**: **`1,488,370`** arithmetic crystal classes ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$) across all **`136`** crystal families.

| Dimension $n$ | Crystal Families | Bravais Lattices (`A256413`) | Geometric Crystal Classes (`A004028`) | Arithmetic Crystal Classes (`A004027`) |
|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 2 | 2 |
| 2 | 4 | 5 | 10 | 13 |
| 3 | 6 | 14 | 32 | 73 |
| 4 | 23 | 64 | 227 | 710 |
| 5 | 32 | 189 | 955 | 6,079 |
| 6 | 91 | 841 | 7,103 | 85,308 |
| **7** | **136** | **3,128** | **42,747** | **1,488,370** |

*(Crystal-family note: Under the standard Neubüser–Plesken–Wondratschek (1981) / CARAT definition of crystal families as connected components of the bipartite incidence graph between geometric crystal classes and Bravais flocks, all three 7D irreducible maximal finite $\mathbb{Q}$-classes — $W(B_7)$, $W(A_7) \times C_2$, and $W(E_7)$ — merge into **1** single irreducible crystal family `7` via common irreducible subgroups such as $\mathrm{AGL}(1,8)$ of order 56, yielding **`136`** 7D crystal families total; see [docs/stage2_7d_families.md](docs/stage2_7d_families.md). We thank Andrei Zabolotskii for catching the earlier `138` vs `136` distinction in Issue #1.)*

---

## 1. 7D Bravais Lattices (`A256413(7) = 3,128`)

- **Total 7D Bravais lattices**: **`3,128`** across **`136`** crystal families
- **Global duality involution ($B \mapsto B^T$)**: **`902`** self-dual + **`1,113`** dual pairs ($902 + 2 \times 1,113 = 3,128$, 100% closed)
- **Arbitrary-precision verification**: 3,128/3,128 PASS in pure Python/SymPy (`scripts/verify_arbitrary_precision.py`)

| Category | Crystal Families | Bravais Lattices | Self-Dual | Dual Pairs | Audit |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Irreducible (`7`, uniting 3 IMF $\mathbb{Q}$-classes) | 1 | **7** | 1 | 3 | [audit_stage1.md](audits/audit_stage1.md) (`PASS`) |
| Triclinic (`1,1,1,1,1,1,1`) | 1 | **1** | 1 | 0 | [audit_stage4.md](audits/audit_stage4.md) (`PASS`) |
| Reducible without `1`-block | 43 | **343** | 127 | 108 | [audit_stage3b.md](audits/audit_stage3b.md) (`PASS`) |
| Reducible with `1`-block (`F_6;1`) | 91 | **2,777** | 773 | 1,002 | [audit_stage3a.md](audits/audit_stage3a.md) (`PASS`) |
| **Total (7D)** | **136** | **3,128** | **902** | **1,113** | [audit_stage4.md](audits/audit_stage4.md) (`PASS`) |

---

## 2. 7D Geometric Crystal Classes (`A004028(7) = 42,747`)

- **Total 7D geometric crystal classes ($\mathbb{Q}$-classes)**: **`42,747`** across **`136`** crystal families
- **1D–6D exact regression**: Reproduces `2, 10, 32, 227, 955, 7,103` across all 124 reducible families in dim 2–6 with 0 mismatches and 0 errors (`scripts/qclasses_stage0.py`)
- **Independent checks**: All `42,747/42,747` groups unimodular with exact `form_dim`; all `p(7) = 15` pure-`1^k` partition families independently verified in pure Python via $\mathrm{GL}(r, 2)$ linear code enumeration (`15/15` exact match)

| Track | Category | Crystal Families | 7D $\mathbb{Q}$-Classes | Audit |
| :--- | :--- | :---: | :---: | :--- |
| **Q1** | Homogeneous — Triclinic (`1,1,1,1,1,1,1`) | 1 | **2** | [audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md) (`PASS`) |
| **Q1** | Homogeneous — Irreducible (`7`: 3 IMF $\mathbb{Q}$-classes) | 1 | **46** | [audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md) (`PASS`) |
| **Q2** | Reducible with `1`-block (`F_6;1`) | 91 | **36,785** | [audit_qclasses_final.md](audits/audit_qclasses_final.md) (`PASS`) |
| **Q3** | Reducible without `1`-block (`1^k` lifts + Goursat) | 43 | **5,914** | [audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md) (`PASS`) |
| **Total** | **All 7D Crystal Families** | **136** | **42,747** | [audit_qclasses_final.md](audits/audit_qclasses_final.md) (`PASS`) |

---

## 3. 7D Arithmetic Crystal Classes (`A004027(7) = 1,488,370`)

- **Total 7D arithmetic crystal classes ($\mathbb{Z}$-classes)**: **`1,488,370`** across **`136`** crystal families
- **1D–6D exact regression**: Reproduces `2, 13, 73, 710, 6,079, 85,308` across all 157 crystal families in dim 1–6 (`100/100` dual-engine overlap families exact, `0` mismatches, `scripts/arith_stage0.py`)
- **Dual-engine cross-verification in 7D**: **73 / 136 complete families** (**85,476** arithmetic classes spanning every `fdim = 2..14`) agree 100% between Engine A (top-down from Bravais groups via CARAT `Normalizer -b` + GAP) and Engine B (bottom-up from $\mathbb{Q}$-classes via CARAT `QtoZ`) with `0` mismatches; **550 / 550** completed dual Bravais pairs satisfy `arith(B) == arith(B^T)`
- **Independent overflow & duality audit**: **18** extreme/random giant-family $\mathbb{Q}$-classes (up to `max_z = 2,011`, totaling `9,147` $\mathbb{Z}$-classes / `31,344` generator matrices) verified under full `QtoZ -q` (without `-a`) in pure Python (`bad_det = 0`, `bad_fdim = 0`, max entry `3`); **5** non-trivial $\mathbb{Q}$-classes (`143` $\mathbb{Z}$-classes, `4,483` `Z_equiv` pairs) verified to form exact $G \mapsto G^T$ involutions

| Category | Crystal Families | Bravais (`A256413`) | $\mathbb{Q}$-Classes (`A004028`) | Arithmetic Classes (`A004027`) | Audit |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Homogeneous — Irreducible (`7`: 3 IMF $\mathbb{Q}$-classes) | 1 | 7 | 46 | **191** | [audit_arith_final.md](audits/audit_arith_final.md) (`PASS`) |
| Homogeneous — Triclinic (`1,1,1,1,1,1,1`) | 1 | 1 | 2 | **2** | [audit_arith_final.md](audits/audit_arith_final.md) (`PASS`) |
| Reducible with `1`-block (`F_6;1`) | 91 | 2,777 | 36,785 | **1,421,245** | [audit_arith_final.md](audits/audit_arith_final.md) (`PASS`) |
| Reducible without `1`-block | 43 | 343 | 5,914 | **66,932** | [audit_arith_final.md](audits/audit_arith_final.md) (`PASS`) |
| **Total (7D)** | **136** | **3,128** | **42,747** | **1,488,370** | [audit_arith_final.md](audits/audit_arith_final.md) (`PASS`) |

---

## Repository Layout

- `PROGRESS.md` — Master stage tracker and audit trail for all three 7D enumerations.
- `docs/`:
  - `FINAL_REPORT_7D_BRAVAIS.md` & `OEIS_A256413_SUBMISSION.md` — 7D Bravais lattices (`3,128`).
  - `FINAL_REPORT_7D_QCLASSES.md` & `OEIS_A004028_SUBMISSION.md` — 7D geometric crystal classes (`42,747`).
  - `FINAL_REPORT_7D_ARITHMETIC.md` & `OEIS_A004027_SUBMISSION.md` — 7D arithmetic crystal classes (`1,488,370`).
  - `stage1_7d_irred.md`, `stage2_7d_families.md`, `PLAN_7D_ARITHMETIC_CLASSES.md` — Irreducible, 136-family proof, and dual-engine design docs.
- `data/stage4_final/` — Complete verified 7D Bravais lattice dataset (`bravais_7d_complete.json`, `bravais_7d_summary.json`, `bravais_7d_by_family.csv`).
- `data/qclasses_7d/` — Complete verified 7D geometric crystal classes dataset (`qclasses_7d_summary.json`, `qclasses_7d_by_family.csv`, `hom_7d.json`, `with1_families/*.json`, `no1_families/*.json`).
- `data/arith_7d/` — Complete verified 7D arithmetic crystal classes dataset (`arith_7d_summary.json`, `arith_7d_by_family.csv`, `stage0_1d_6d.json`, `zone1_zone4.json`, `by_bravais/*.json`, `by_qfam/*.json`).
- `scripts/` — Full enumeration, 1D–6D regression, and independent verification scripts (CARAT + GAP 4.16.1 + Python/SymPy).
- `audits/` — Complete independent audit reports (`audit_stage0.md`–`audit_stage4.md`, `audit_qclasses_stage0.md`, `audit_qclasses_q1_q3.md`, `audit_qclasses_final.md`, `audit_arith_stage0.md`, `audit_arith_final.md`).

---

## Reproducing Locally

### Prerequisites
1. Clone and compile [CARAT](https://github.com/lbfm-rwth/carat) into `tools/carat/` and extract `tools/carat/tables/qcatalog.tar.gz` into `data/qcatalog_extracted/`.
2. Install [GAP 4.16.1](https://www.gap-system.org/) with the `CrystCat` package (e.g., via conda-forge: `conda create -n gap-env -c conda-forge gap`).
3. Install Python dependencies: `numpy`, `sympy`.

### 7D Bravais Lattices (`3,128`)
- Stage 0 (1D–6D regression): `scripts/stage0_qcatalog_1plus_v3.py`, `scripts/stage0_goursat_general.py`
- Stage 1–4: `scripts/stage1_7d_irred.py`, `scripts/stage2_7d_families.py`, `scripts/stage3_with1.py`, `scripts/stage3a_fix_and_duality.py`, `scripts/stage3_no1.py`, `scripts/stage4_merge_and_verify.py`, `scripts/verify_arbitrary_precision.py`

### 7D Geometric Crystal Classes (`42,747`)
- Stage 0 (1D–6D exact regression, `2..7103`): `scripts/qclasses_stage0.py`
- Track Q1 (Homogeneous, `48`): `scripts/qclasses_7d_hom.py`
- Track Q2 (91 `;1` families, `36,785`): `scripts/qclasses_7d_with1.py` & `scripts/qclasses_7d_finish_last2.py`
- Track Q3 (43 `no_1` families, `5,914`): `scripts/qclasses_7d_no1.py`
- Global verification & pure-Python `p(7)=15` cross-check: `scripts/qclasses_7d_verify.py`
- Standalone zero-dependency pure-Python exact arbitrary-precision verifier (`42,747/42,747 PASS` in 3.4s): `scripts/verify_qclasses_7d_exact.py`

### 7D Arithmetic Crystal Classes (`1,488,370`)
- Stage 0 (1D–6D dual-engine exact regression, `2..85308`): `scripts/arith_stage0.py`
- Track A1 (7D homogeneous, `191 + 2 = 193`): `scripts/arith_7d_zone1_irred.py`
- Track A2 (Engine A across Bravais groups, `1,614` checkpoints): `scripts/arith_7d_engine_a.py`
- Track A3 (Engine B across `fdim=2..14` + partial resolution): `scripts/arith_7d_engine_b.py` & `scripts/arith_7d_fix_partials.py`
- Global merge, 73-family overlap, & duality verification: `scripts/arith_7d_verify.py`
