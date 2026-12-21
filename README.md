# 7-Dimensional Bravais Lattice Enumeration (`OEIS A256413(7)`)

Complete, independently audited enumeration of all **7-dimensional Bravais lattices** ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of Bravais groups in $\mathrm{GL}(7, \mathbb{Z})$).

## Key Result

- **Total 7D Bravais lattices (`A256413(7)`)**: **`3,128`**
- **Total 7D crystal families**: **`138`**
- **Global duality involution ($B \mapsto B^T$)**: **`902`** self-dual + **`1,113`** dual pairs ($902 + 2 \times 1,113 = 3,128$, 100% closed)

| Category | Crystal Families | Bravais Lattices | Self-Dual | Dual Pairs | Audit |
| :--- | :---: | :---: | :---: | :---: | :--- |
| Irreducible (`[7]`) | 3 | **7** | 1 | 3 | [audit_stage1.md](audits/audit_stage1.md) (`PASS`) |
| Triclinic (`1,1,1,1,1,1,1`) | 1 | **1** | 1 | 0 | [audit_stage4.md](audits/audit_stage4.md) (`PASS`) |
| Reducible without `1`-block | 43 | **343** | 127 | 108 | [audit_stage3b.md](audits/audit_stage3b.md) (`PASS`) |
| Reducible with `1`-block (`F_6;1`) | 91 | **2,777** | 773 | 1,002 | [audit_stage3a.md](audits/audit_stage3a.md) (`PASS`) |
| **Total (7D)** | **138** | **3,128** | **902** | **1,113** | [audit_stage4.md](audits/audit_stage4.md) (`PASS`) |

## Repository Layout

- `PROGRESS.md` — Master stage tracker and audit trail.
- `docs/FINAL_REPORT_7D_BRAVAIS.md` — Full methodology, proofs, verification summary, and distributions.
- `docs/stage1_7d_irred.md` — Proof of completeness and verification of the 7 irreducible 7D Bravais groups.
- `docs/stage2_7d_families.md` — Proof of atom completeness and enumeration of all 138 7D crystal families.
- `data/stage4_final/` — Master verified outputs:
  - `bravais_7d_complete.json` — All 3,128 Bravais groups (CARAT `bravais_TYP` generators, invariant forms, orders, and `dual_id`).
  - `bravais_7d_summary.json` — Summary counts, distributions, and global verification results.
  - `bravais_7d_by_family.csv` — Per-family counts, duality breakdown, and order ranges across all 138 families.
- `data/stage0_1d_6d/` .. `data/stage3_7d_zclasses/` — Per-stage regression and intermediate checkpoints.
- `scripts/` — Full enumeration, regression (`1, 5, 14, 64, 189, 841`), and verification scripts.
- `audits/` — Six independent stage audit reports (`audit_stage0.md` through `audit_stage4.md`).

## Reproducing Locally

1. Clone and compile [CARAT](https://github.com/lbfm-rwth/carat) into `tools/carat/` (requires GMP, autoconf, automake) and extract `tools/carat/tables/qcatalog.tar.gz` into `data/qcatalog_extracted/`.
2. Install Python dependencies: `numpy`, `sympy`.
3. Run the scripts in order:
   - Stage 0 (1D–6D exact regression): `scripts/stage0_qcatalog_1plus_v3.py`, `scripts/stage0_goursat_general.py`
   - Stage 1 (7D irreducible): `scripts/stage1_7d_irred.py`
   - Stage 2 (7D crystal families): `scripts/stage2_7d_families.py`
   - Stage 3 (7D reducible): `scripts/stage3_with1.py`, `scripts/stage3a_fix_and_duality.py`, `scripts/stage3_no1.py`
   - Stage 4 (global merge & 5-way verification): `scripts/stage4_merge_and_verify.py`
