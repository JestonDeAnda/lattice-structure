# 7-Dimensional Crystallographic Classification (`OEIS A256413(7)` & `A004028(7)`)

Complete, independently audited enumerations in dimension 7:
1. **7-Dimensional Bravais Lattices (`OEIS A256413(7)`)**: **`3,128`** Bravais lattices ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of Bravais groups) across **`138`** crystal families.
2. **7-Dimensional Geometric Crystal Classes (`OEIS A004028(7)`)**: **`42,747`** geometric crystal classes ($\mathrm{GL}(7, \mathbb{Q})$-conjugacy classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$) across all **`138`** crystal families.

| Dimension $n$ | Crystal Families | Bravais Lattices (`A256413`) | Geometric Crystal Classes (`A004028`) |
|---:|---:|---:|---:|
| 1 | 1 | 1 | 2 |
| 2 | 4 | 5 | 10 |
| 3 | 6 | 14 | 32 |
| 4 | 23 | 64 | 227 |
| 5 | 32 | 189 | 955 |
| 6 | 91 | 841 | 7,103 |
| **7** | **138** | **3,128** | **42,747** |

---

## 1. 7D Bravais Lattices (`A256413(7) = 3,128`)

- **Total 7D Bravais lattices**: **`3,128`** across **`138`** crystal families
- **Global duality involution ($B \mapsto B^T$)**: **`902`** self-dual + **`1,113`** dual pairs ($902 + 2 \times 1,113 = 3,128$, 100% closed)
- **Arbitrary-precision verification**: 3,128/3,128 PASS in pure Python/SymPy (`scripts/verify_arbitrary_precision.py`)

| Category | Crystal Families | Bravais Lattices | Self-Dual | Dual Pairs | Audit |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Irreducible (`[7]`) | 3 | **7** | 1 | 3 | [audit_stage1.md](audits/audit_stage1.md) (`PASS`) |
| Triclinic (`1,1,1,1,1,1,1`) | 1 | **1** | 1 | 0 | [audit_stage4.md](audits/audit_stage4.md) (`PASS`) |
| Reducible without `1`-block | 43 | **343** | 127 | 108 | [audit_stage3b.md](audits/audit_stage3b.md) (`PASS`) |
| Reducible with `1`-block (`F_6;1`) | 91 | **2,777** | 773 | 1,002 | [audit_stage3a.md](audits/audit_stage3a.md) (`PASS`) |
| **Total (7D)** | **138** | **3,128** | **902** | **1,113** | [audit_stage4.md](audits/audit_stage4.md) (`PASS`) |

---

## 2. 7D Geometric Crystal Classes (`A004028(7) = 42,747`)

- **Total 7D geometric crystal classes ($\mathbb{Q}$-classes)**: **`42,747`** across **`138`** crystal families
- **1D–6D exact regression**: Reproduces `2, 10, 32, 227, 955, 7,103` across all 124 reducible families in dim 2–6 with 0 mismatches and 0 errors (`scripts/qclasses_stage0.py`)
- **Independent checks**: All `42,747/42,747` groups unimodular with exact `form_dim`; all `p(7) = 15` pure-`1^k` partition families independently verified in pure Python via $\mathrm{GL}(r, 2)$ linear code enumeration (`15/15` exact match)

| Track | Category | Crystal Families | 7D $\mathbb{Q}$-Classes | Audit |
| :--- | :--- | :---: | :---: | :--- |
| **Q1** | Homogeneous — Triclinic (`1,1,1,1,1,1,1`) | 1 | **2** | [audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md) (`PASS`) |
| **Q1** | Homogeneous — Irreducible (`7-1`, `7-2`, `7-3`) | 3 | **46** | [audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md) (`PASS`) |
| **Q2** | Reducible with `1`-block (`F_6;1`) | 91 | **36,785** | [audit_qclasses_final.md](audits/audit_qclasses_final.md) (`PASS`) |
| **Q3** | Reducible without `1`-block (`1^k` lifts + Goursat) | 43 | **5,914** | [audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md) (`PASS`) |
| **Total** | **All 7D Crystal Families** | **138** | **42,747** | [audit_qclasses_final.md](audits/audit_qclasses_final.md) (`PASS`) |

---

## Repository Layout

- `PROGRESS.md` — Master stage tracker and audit trail for both enumerations.
- `docs/`:
  - `FINAL_REPORT_7D_BRAVAIS.md` & `OEIS_A256413_SUBMISSION.md` — 7D Bravais lattices (`3,128`).
  - `FINAL_REPORT_7D_QCLASSES.md` & `OEIS_A004028_SUBMISSION.md` — 7D geometric crystal classes (`42,747`).
  - `stage1_7d_irred.md`, `stage2_7d_families.md` — Irreducible & 138 crystal-family proofs.
- `data/stage4_final/` — Complete verified 7D Bravais lattice dataset (`bravais_7d_complete.json`, `bravais_7d_summary.json`, `bravais_7d_by_family.csv`).
- `data/qclasses_7d/` — Complete verified 7D geometric crystal classes dataset (`qclasses_7d_summary.json`, `qclasses_7d_by_family.csv`, `hom_7d.json`, `with1_families/*.json`, `no1_families/*.json`).
- `scripts/` — Full enumeration, 1D–6D regression, and independent verification scripts (CARAT + GAP 4.16.1 + Python/SymPy).
- `audits/` — Complete independent audit reports (`audit_stage0.md`–`audit_stage4.md`, `audit_qclasses_stage0.md`, `audit_qclasses_q1_q3.md`, `audit_qclasses_final.md`).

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
