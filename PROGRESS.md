# 7-Dimensional Bravais Lattice Enumeration — Progress & Audit Log

**Project Root**: `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/`
**Target**: Complete, independently verified enumeration of all 7-dimensional Bravais lattices ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of Bravais groups in $\mathrm{GL}(7, \mathbb{Z})$, OEIS `A256413(7)`).
**Pre-Run Estimate**: Expected $2,600 \sim 3,300$; conservative upper bound $\le 5,000$.
**FINAL VERIFIED RESULT**: **`3,128` 7-dimensional Bravais lattices** across **`136` crystal families** (`902` self-dual + `1,113` dual pairs = `3,128`, 100% duality-closed, 0 errors; *updated Dec 24, 2026: corrected crystal-family count from `138` to `136` per Neubüser–Plesken–Wondratschek 1981 §6 after Issue #1 by Andrei Zabolotskii — the 3 irreducible IMF $\mathbb{Q}$-classes `7-1 / 7-2 / 7-3` unite into 1 irreducible crystal family `7`; all Bravais/geometric/arithmetic counts are unaffected*).

## Stage Tracker

| Stage | Description | Status | Output Summary | Independent Audit |
| :--- | :--- | :--- | :--- | :--- |
| **Stage 0** | Environment setup (CARAT + GAP `imf1to9.grp` + `qcatalog`) & 1D–6D exact regression (`1, 5, 14, 64, 189, 841`) | `DONE` | `;1`: `2/2, 10/10, 33/33, 158/158, 587/587`; `no-1`: `14/14, 23/23, 215/215` (0 missing, 0 extra) | `PASS_WITH_CAVEATS` ([audit_stage0.md](audits/audit_stage0.md)) — all fixes applied in `bravais_core.py` |
| **Stage 1** | 7D Irreducible Bravais groups (partition `[7]`) | `DONE` | **3 $\mathbb{Q}$-classes, 7 $\mathbb{Z}$-classes** ($\mathbb{Z}^7, D_7, D_7^*, A_7, A_7^*, E_7, E_7^*$), exact duality & `QtoZ` verified | `PASS` ([audit_stage1.md](audits/audit_stage1.md)) |
| **Stage 2** | 7D Crystal families (all 15 partitions of 7) | `DONE` | **136 crystal families** (`1 irred [3 IMF Q-classes] + 1 triclinic + 91 with_1 + 43 no_1`), **564** Stage 3 tasks | `PASS_WITH_CAVEATS` ([audit_stage2.md](audits/audit_stage2.md)) — all 4 `no-1` Goursat caveats resolved in Stage 3B; `138 -> 136` family merge applied Dec 24, 2026 |
| **Stage 3A** | 7D `;1` crystal families (91 families, 498 `qcatalog/dim6/**/min.*` tasks) | `DONE` | **2,777 unique Bravais lattices** (`773` self-dual + `1,002` dual pairs, `0` errors) | `PASS` ([audit_stage3a.md](audits/audit_stage3a.md)) |
| **Stage 3B** | 7D `reducible_no_1` crystal families (43 families: 26 `1^k` + 17 non-`1^k`) | `DONE` | **343 unique Bravais lattices** (`127` self-dual + `108` dual pairs, `0` errors) | `PASS` ([audit_stage3b.md](audits/audit_stage3b.md)) |
| **Stage 4** | Global merge, 5-way cross-verification (`3,128` groups), & final archival | `DONE` | **3,128 unique 7D Bravais lattices**, 5/5 global checks PASS (`0` duplicates, `3,128/3,128` duality closed, `91/91` 6D lower bounds PASS) | `PASS` ([audit_stage4.md](audits/audit_stage4.md)) |

## Final Deliverables
- Final Report: [docs/FINAL_REPORT_7D_BRAVAIS.md](docs/FINAL_REPORT_7D_BRAVAIS.md)
- Complete Verified Dataset (all 3,128 groups + CARAT `bravais_TYP` + `dual_id`): [data/stage4_final/bravais_7d_complete.json](data/stage4_final/bravais_7d_complete.json)
- Summary JSON & Per-Family CSV: [data/stage4_final/bravais_7d_summary.json](data/stage4_final/bravais_7d_summary.json), [data/stage4_final/bravais_7d_by_family.csv](data/stage4_final/bravais_7d_by_family.csv)
- Complete Independent Audit Chain: `audits/audit_stage0.md`, `audits/audit_stage1.md`, `audits/audit_stage2.md`, `audits/audit_stage3a.md`, `audits/audit_stage3b.md`, `audits/audit_stage4.md`

---

# 7-Dimensional Geometric Crystal Classes (`OEIS A004028(7)`) — Progress & Audit Log

**Target**: Complete, independently verified enumeration of all 7-dimensional geometric crystal classes ($\mathbb{Q}$-classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$, OEIS `A004028(7)`).
**FINAL VERIFIED RESULT**: **`42,747` 7-dimensional geometric crystal classes** across all **`136` crystal families** (`48` homogeneous + `36,785` reducible with `1`-block + `5,914` reducible without `1`-block = `42,747`, 0 errors).

## Stage Tracker (7D Geometric Crystal Classes)

| Stage / Track | Description | Status | Output Summary | Independent Audit |
| :--- | :--- | :--- | :--- | :--- |
| **Q-Stage 0** | GAP 4.16.1 + `CrystCat` engine (`scripts/qclasses_lib.g`) & 1D–6D exact regression (`2, 10, 32, 227, 955, 7,103`) | `DONE` | All 124 reducible families in dim 2–6 exact match (`2/2, 25/25, 145/145, 930/930, 6846/6846`, 0 errors) | `PASS` ([audit_qclasses_stage0.md](audits/audit_qclasses_stage0.md)) |
| **Track Q1** | 7D Homogeneous families (2 families: triclinic `1^7` + irreducible `7` [uniting `7-1 / 7-2 / 7-3`]) | `DONE` | **48 $\mathbb{Q}$-classes** (`2` triclinic + `46` irreducible, orders `1` to `2,903,040`) | `PASS` ([audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md)) |
| **Track Q2** | 7D Reducible `;1` families (91 families `F_6;1` lifted from all 7,103 6D $\mathbb{Q}$-classes) | `DONE` | **36,785 $\mathbb{Q}$-classes** across 91 families (`0` errors) | `PASS` ([audit_qclasses_final.md](audits/audit_qclasses_final.md)) |
| **Track Q3** | 7D Reducible `no_1` families (43 families: 26 `1^k`-lifts + 17 Goursat fiber products) | `DONE` | **5,914 $\mathbb{Q}$-classes** across 43 families (`0` errors) | `PASS` ([audit_qclasses_q1_q3.md](audits/audit_qclasses_q1_q3.md)) |
| **Q-Final** | Global verification (`42,747` unimodular/$7\times 7$/`form_dim`, `15/15` pure-`1` Python check, Bravais bounds) | `DONE` | **`42,747` unique 7D geometric crystal classes**, 100% checks PASS | `PASS` ([audit_qclasses_final.md](audits/audit_qclasses_final.md)) |

## Final Deliverables (7D Geometric Crystal Classes)
- Final Report: [docs/FINAL_REPORT_7D_QCLASSES.md](docs/FINAL_REPORT_7D_QCLASSES.md)
- Summary JSON & Per-Family CSV: [data/qclasses_7d/qclasses_7d_summary.json](data/qclasses_7d/qclasses_7d_summary.json), [data/qclasses_7d/qclasses_7d_by_family.csv](data/qclasses_7d/qclasses_7d_by_family.csv)
- Complete Generator Dataset: `data/qclasses_7d/hom_7d.json`, `data/qclasses_7d/with1_families/*.json`, `data/qclasses_7d/no1_families/*.json`
- Complete Independent Audit Chain: `audits/audit_qclasses_stage0.md`, `audits/audit_qclasses_q1_q3.md`, `audits/audit_qclasses_final.md`

---

# 7-Dimensional Arithmetic Crystal Classes (`OEIS A004027(7)`) — Progress & Audit Log

**Target**: Complete, independently verified enumeration of all 7-dimensional arithmetic crystal classes ($\mathbb{Z}$-classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$, OEIS `A004027(7)`).
**FINAL VERIFIED RESULT**: **`1,488,370` 7-dimensional arithmetic crystal classes** across all **`136` crystal families** (`191` irreducible + `2` triclinic + `1,421,245` reducible with `1`-block + `66,932` reducible without `1`-block = `1,488,370`, `0` errors).

## Stage Tracker (7D Arithmetic Crystal Classes)

| Stage / Track | Description | Status | Output Summary | Independent Audit |
| :--- | :--- | :--- | :--- | :--- |
| **A-Stage 0** | Dual-engine library (`scripts/arith_core.py`: Engine A `Normalizer -b` + GAP; Engine B `QtoZ -a -q`) & 1D–6D exact regression (`2, 13, 73, 710, 6079, 85308`) | `DONE` | Exact match across all 157 families in dim 1–6 (`100/100` overlap families, `0` mismatches) | `PASS` ([audit_arith_stage0.md](audits/audit_arith_stage0.md)) |
| **Track A1** | 7D Homogeneous families (2 families: 7 irreducible Bravais lattices in family `7` + triclinic `1^7`) | `DONE` | **193 arithmetic classes** (`7`: `81+32+78=191`, `1^7`: `2`; `3/3` dual pairs equal; `37/37` `QtoZ` matches) | `PASS` ([audit_arith_final.md](audits/audit_arith_final.md)) |
| **Track A2** | Engine A across 7D Bravais groups (`fdim = 8..22` complete + `fdim = 2..7` overlap) | `DONE` | **1,614 Bravais checkpoints**, **83 complete families** (`0` errors; `550/550` dual pairs equal) | `PASS` ([audit_arith_final.md](audits/audit_arith_final.md)) |
| **Track A3** | Engine B across 7D reducible $\mathbb{Q}$-classes (`fdim = 2..14`) + partial resolution (`scripts/arith_7d_fix_partials.py`) | `DONE` | **128 complete families** (**42,667** $\mathbb{Q}$-classes); all 19 partial $\mathbb{Q}$-classes in 5 families resolved & cross-verified | `PASS` ([audit_arith_final.md](audits/audit_arith_final.md)) |
| **A-Final** | Global merge, 73-family dual-engine overlap (`85,476` classes), full `QtoZ -q` overflow audit (`9,147` Z-classes), & `Z_equiv` $G \mapsto G^T$ involution audit | `DONE` | **`1,488,370` unique 7D arithmetic crystal classes**, 100% checks PASS (`0` discrepancies) | `PASS` ([audit_arith_final.md](audits/audit_arith_final.md)) |

## Final Deliverables (7D Arithmetic Crystal Classes)
- Final Report & OEIS Package: [docs/FINAL_REPORT_7D_ARITHMETIC.md](docs/FINAL_REPORT_7D_ARITHMETIC.md), [docs/OEIS_A004027_SUBMISSION.md](docs/OEIS_A004027_SUBMISSION.md)
- Summary JSON & Per-Family CSV: [data/arith_7d/arith_7d_summary.json](data/arith_7d/arith_7d_summary.json), [data/arith_7d/arith_7d_by_family.csv](data/arith_7d/arith_7d_by_family.csv)
- Raw Checkpoints: `data/arith_7d/stage0_1d_6d.json`, `data/arith_7d/zone1_zone4.json`, `data/arith_7d/by_bravais/*.json` (`1,606` files), `data/arith_7d/by_qfam/*.json` (`128` files)
- Complete Independent Audit Chain: `audits/audit_arith_stage0.md`, `audits/audit_arith_final.md`
