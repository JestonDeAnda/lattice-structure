# 7-Dimensional Bravais Lattice Enumeration — Progress & Audit Log

**Project Root**: `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/`
**Target**: Complete, independently verified enumeration of all 7-dimensional Bravais lattices ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of Bravais groups in $\mathrm{GL}(7, \mathbb{Z})$, OEIS `A256413(7)`).
**Pre-Run Estimate**: Expected $2,600 \sim 3,300$; conservative upper bound $\le 5,000$.
**FINAL VERIFIED RESULT**: **`3,128` 7-dimensional Bravais lattices** across **`138` crystal families** (`902` self-dual + `1,113` dual pairs = `3,128`, 100% duality-closed, 0 errors).

## Stage Tracker

| Stage | Description | Status | Output Summary | Independent Audit |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 0** | Environment setup (CARAT + GAP `imf1to9.grp` + `qcatalog`) & 1D–6D exact regression (`1, 5, 14, 64, 189, 841`) | `DONE` | `;1`: `2/2, 10/10, 33/33, 158/158, 587/587`; `no-1`: `14/14, 23/23, 215/215` (0 missing, 0 extra) | `PASS_WITH_CAVEATS` ([audit_stage0.md](audits/audit_stage0.md)) — all fixes applied in `bravais_core.py` |
| **Stage 1** | 7D Irreducible Bravais groups (partition `[7]`) | `DONE` | **3 $\mathbb{Q}$-classes, 7 $\mathbb{Z}$-classes** ($\mathbb{Z}^7, D_7, D_7^*, A_7, A_7^*, E_7, E_7^*$), exact duality & `QtoZ` verified | `PASS` ([audit_stage1.md](audits/audit_stage1.md)) |
| **Stage 2** | 7D Reducible $\mathbb{Q}$-Bravais crystal families (all 15 partitions of 7) | `DONE` | **138 crystal families** (`3 irred + 1 triclinic + 91 with_1 + 43 no_1`), **564** Stage 3 tasks | `PASS_WITH_CAVEATS` ([audit_stage2.md](audits/audit_stage2.md)) — all 4 `no-1` Goursat caveats resolved in Stage 3B |
| **Stage 3A** | 7D `;1` crystal families (91 families, 498 `qcatalog/dim6/**/min.*` tasks) | `DONE` | **2,777 unique Bravais lattices** (`773` self-dual + `1,002` dual pairs, `0` errors) | `PASS` ([audit_stage3a.md](audits/audit_stage3a.md)) |
| **Stage 3B** | 7D `reducible_no_1` crystal families (43 families: 26 `1^k` + 17 non-`1^k`) | `DONE` | **343 unique Bravais lattices** (`127` self-dual + `108` dual pairs, `0` errors) | `PASS` ([audit_stage3b.md](audits/audit_stage3b.md)) |
| **Stage 4** | Global merge, 5-way cross-verification (`3,128` groups), & final archival | `DONE` | **3,128 unique 7D Bravais lattices**, 5/5 global checks PASS (`0` duplicates, `3,128/3,128` duality closed, `91/91` 6D lower bounds PASS) | `PASS` ([audit_stage4.md](audits/audit_stage4.md)) |

## Final Deliverables
- Final Report: [docs/FINAL_REPORT_7D_BRAVAIS.md](docs/FINAL_REPORT_7D_BRAVAIS.md)
- Complete Verified Dataset (all 3,128 groups + CARAT `bravais_TYP` + `dual_id`): [data/stage4_final/bravais_7d_complete.json](data/stage4_final/bravais_7d_complete.json)
- Summary JSON & Per-Family CSV: [data/stage4_final/bravais_7d_summary.json](data/stage4_final/bravais_7d_summary.json), [data/stage4_final/bravais_7d_by_family.csv](data/stage4_final/bravais_7d_by_family.csv)
- Complete Independent Audit Chain: `audits/audit_stage0.md`, `audits/audit_stage1.md`, `audits/audit_stage2.md`, `audits/audit_stage3a.md`, `audits/audit_stage3b.md`, `audits/audit_stage4.md`
