# Complete Enumeration of 7-Dimensional Bravais Lattices (`OEIS A256413(7)`)

**Final Verified Count**: **`3,128`** distinct 7-dimensional Bravais lattices ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of Bravais groups in $\mathrm{GL}(7, \mathbb{Z})$), organized into **`136`** crystal families.

---

## 1. Executive Summary & Sequence Comparison

| Dimension $n$ | Crystal Families | Bravais Lattices (`A256413`) | Growth Factor | Status |
| :---: | :---: | :---: | :---: | :--- |
| 1 | 1 | 1 | — | Classical / CARAT |
| 2 | 4 | 5 | $\times 5.00$ | Classical / CARAT |
| 3 | 6 | 14 | $\times 2.80$ | Bravais (1848) / CARAT |
| 4 | 23 | 64 | $\times 4.57$ | Brown–Bülow–Neubüser–Wondratschek–Zassenhaus (1978) |
| 5 | 32 | 189 | $\times 2.95$ | Opgenorth–Plesken–Schulz (1998) |
| 6 | 91 | 841 | $\times 4.45$ | Opgenorth–Plesken–Schulz (1998) |
| **7** | **136** | **3,128** | **$\times 3.72$** | **This work (independently audited at every stage)** |

*(Pre-run theoretical estimate before computation: expected $2,600 \sim 3,300$, conservative upper bound $\le 5,000$.)*

---

## 2. Exact Breakdown by Category

| Category | Crystal Families | Bravais Lattices | Self-Dual | Dual Pairs | Source / Method |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Irreducible (`7`: 3 IMF $\mathbb{Q}$-classes)** | 1 | **7** | 1 | 3 | Plesken–Pohst (1977) / GAP `IMFList[7]` + Neubüser–Plesken–Wondratschek (1981) §6 |
| **Triclinic (`1^7`)** | 1 | **1** | 1 | 0 | $B = \{\pm I_7\}$, $\dim \mathcal{F} = 28$ |
| **Reducible without `1`-block** | 43 | **343** | 127 | 108 | 26 `1^k`-block families via Type A+B `Idem` lift (201) + 17 non-`1^k` families via complete holohedry Goursat subdirect products (142) |
| **Reducible with `1`-block (`F_6;1`)** | 91 | **2,777** | 773 | 1,002 | Exact Type A + Type B `Idem` minimal $\mathbb{Q}$-class lift over all 498 `qcatalog/dim6/**/min.*` files |
| **Total (7D)** | **136** | **3,128** | **902** | **1,113** | **$902 + 2 \times 1,113 = 3,128$ (100% duality-closed)** |

---

## 3. Methodology & Mathematical Guarantees

1. **Atom Completeness for $n = 7$** ([docs/stage2_7d_families.md](stage2_7d_families.md)):
   - Every atom of dimension $d \le 6$ with multiplicity $m \cdot d \le 7$ already occurs in dimensions $\le 6$ (since $2d \ge 8 > 7$ for $d \in \{4, 5, 6\}$, and $m \in \{2, 3\}$ for $d \in \{2, 3\}$ already appear in CARAT's 4D/6D tables).
   - For $d = 7$ (odd prime), Schur's Lemma + Double Centralizer Theorem force $\dim_{\mathbb{Q}} \operatorname{End}_{\mathbb{Q}[G]}(\mathbb{Q}^7) = 1$ (since $\varphi(k)$ is never odd $> 1$), so every irreducible 7D Bravais group is absolutely irreducible ($\dim \mathcal{F} = 1$) and coincides with an irreducible maximal finite subgroup of $\mathrm{GL}(7, \mathbb{Z})$ — yielding exact 3 $\mathbb{Q}$-classes (`7-1`: $W(B_7)$, `7-2`: $W(A_7)\times C_2$, `7-3`: $W(E_7)$) and 7 $\mathbb{Z}$-classes ($\mathbb{Z}^7, D_7, D_7^*, A_7, A_7^*, E_7, E_7^*$). Under the standard crystal-family definition (Neubüser–Plesken–Wondratschek 1981 §6), all three IMF $\mathbb{Q}$-classes and 7 Bravais lattices unite into **1** single irreducible crystal family `7` via common irreducible subgroups (starting with $\mathrm{AGL}(1,8)$ of order 56).
   - Combinatorial multiset enumeration over the 22 crystal-family atoms yields **exact 136 crystal families** (reproducing `1, 4, 6, 23, 32, 91` for $d = 1 \dots 6$).

2. **Exact 1D–6D Regression Validation (Stage 0)**:
   - Both the Type A + Type B `Idem` minimal $\mathbb{Q}$-class lift engine (`stage0_qcatalog_1plus_v3.py`) and the Goursat subdirect-product engine (`stage0_goursat_general.py`) were validated against CARAT's official 1D–6D catalogs before running 7D:
     - `;1` families: `2/2, 10/10, 33/33, 158/158, 587/587` (0 missing, 0 extra, 0 errors).
     - `no-1` reducible families: `14/14, 23/23, 215/215` (0 missing, 0 extra, 0 errors).
     - Combined with homogeneous families (`1, 3, 4, 17, 8, 39`): **exact `1, 5, 14, 64, 189, 841`**.

3. **Hardened Core & Independent Stage Audits**:
   - Stage 0 audit caught a subtle temp-filename `"not"` bug in raw `Z_equiv` stdout parsing; fixed in `scripts/bravais_core.py` (`z_equiv_exact` strips `%` comments, parses the returned integer conjugator $X$, and verifies $|\det(X)| = 1$ in SymPy).
   - Stage 2 audit identified 4 subtle right-hand holohedry caveats in 7D `no-1` Goursat splits; resolved completely in Stage 3B by routing all 26 `1^k`-containing families through exact Type A+B lift and enumerating full holohedry Goursat subdirect products on all 17 remaining families.

---

## 4. Global Verification Results (Stage 4)

All 5 global verification checks across all **3,128** Bravais lattices passed with **0 failures**:
1. **Family Coverage**: All **136 / 136** crystal families present and non-empty.
2. **Exact Unimodularity & Form-Space Dimension**: Every generator of every one of the 3,128 groups has exact integer $\det(g) = \pm 1$, exact order match, and exact dual-prime/SymPy $\dim \mathcal{F}(G)$ matching the manifest `form_dim`.
3. **Global Pairwise Inequivalence**: 0 duplicates across all 1,548 `(order, fdim, Form_elt, small_group_sig)` buckets across all 4 categories.
4. **Global Duality Involution ($B \mapsto B^T$)**: Exact bijection on all 3,128 groups (`902` self-dual + `1,113` dual pairs = `3,128`, `0` missing duals, `0` involution breaks, `0` family breaks).
5. **6D Lower-Bound Sanity Check**: For all 91 `;1` families, $\text{count}_{7\mathrm{D}}(F_6;1) \ge \text{count}_{6\mathrm{D}}(F_6)$ holds with `0` failures.

---

## 5. Distribution Highlights

### Top 15 Largest 7D Crystal Families
| Rank | Crystal Family | Form Dim | Bravais Lattices |
| :---: | :--- | :---: | :---: |
| 1 | `1,1;1;1;1;1;1` | 8 | 186 |
| 2 | `1,1;1,1;1;1;1` | 9 | 160 |
| 3 | `2-1;1,1;1;1;1` | 7 | 143 |
| 4 | `2-1;1;1;1;1;1` | 6 | 131 |
| 5 | `1;1;1;1;1;1;1` | 7 | 123 |
| 6 | `3;1;1;1;1` | 5 | 110 |
| 7 | `2-1;2-1;1;1;1` | 5 | 103 |
| 8 | `3;1,1;1;1` | 6 | 98 |
| 9 | `2-1,2-1;1;1;1` | 6 | 80 |
| 10 | `3;2-1;1;1` | 4 | 68 |
| 11 | `1,1,1;1;1;1;1` | 10 | 64 |
| 12 | `2-1;1,1;1,1;1` | 8 | 64 |
| 13 | `2-2;1,1;1;1;1` | 7 | 64 |
| 14 | `1,1;1,1;1,1;1` | 10 | 62 |
| 15 | `1,1,1;1,1;1;1` | 11 | 60 |

### Form-Space Dimension Distribution ($\dim \mathcal{F}(B)$)
`1: 7`, `2: 81`, `3: 230`, `4: 388`, `5: 503`, `6: 541`, `7: 475`, `8: 351`, `9: 229`, `10: 159`, `11: 66`, `12: 34`, `13: 32`, `14: 12`, `16: 8`, `17: 6`, `18: 3`, `22: 2`, `28: 1`. (Sum = `3,128`.)

---

## 6. Reproducible Artifacts & Audit Trail
- Master progress log: `PROGRESS.md`
- Complete dataset (all 3,128 groups with CARAT `bravais_TYP` generators, forms, orders, and `dual_id`): `data/stage4_final/bravais_7d_complete.json`
- Summary JSON & per-family CSV: `data/stage4_final/bravais_7d_summary.json`, `data/stage4_final/bravais_7d_by_family.csv`
- Independent audit reports: `audits/audit_stage0.md`, `audits/audit_stage1.md`, `audits/audit_stage2.md`, `audits/audit_stage3a.md`, `audits/audit_stage3b.md`, `audits/audit_stage4.md`
