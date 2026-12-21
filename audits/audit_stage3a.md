# Independent Audit Report — Stage 3A (7D Reducible `;1` Bravais Lattices)

**Target Files Audited:**
- [`scripts/stage3_with1.py`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage3_with1.py)
- [`scripts/stage3a_fix_and_duality.py`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage3a_fix_and_duality.py)
- [`scripts/bravais_core.py`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/bravais_core.py)
- [`data/stage3_7d_zclasses/with1_7d.json`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/stage3_7d_zclasses/with1_7d.json)
- [`data/stage3_7d_zclasses/with1_families/`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/stage3_7d_zclasses/with1_families) (91 per-family checkpoint files)
- [`data/stage2_7d_qclasses/families_7d.json`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/stage2_7d_qclasses/families_7d.json) (reference manifest)

**Verdict:** **`PASS`**

All **2,777** 7-dimensional Bravais lattices across all **91** `reducible_with_1` (`;1`) crystal families are **independently verified** to be:
- **100% exact integral unimodular Bravais groups** (`15,330/15,330` generators with exact integer $\det = \pm 1$; `2,777/2,777` exact `compute_fdim_exact == fdim == manifest_form_dim`; `180/180` random + extreme-order/extreme-fdim groups pass `Bravais_grp(G) == G`),
- **100% pairwise $\mathrm{GL}(7, \mathbb{Z})$-inequivalent** (`0` duplicates and `0` errors across all `3,827` intra-bucket pairs in all `1,355` recomputed-verified invariant buckets),
- **100% strictly above the 6D lower bound** (`count_7d(F_6;1) > count_6d(F_6)` for all `91/91` families against CARAT's official 841 6D Bravais groups),
- **100% verified on the two resolved error families** (`1,1,1,1,1,1;1` exact 2 Reiner classes; `1,1,1,1,1;1;1` exact 6 Nazarova classes, with all 13 raw `QtoZ` outputs explicitly conjugated to the 6 kept classes via unimodular intertwiners), and
- **100% verified on all 4 duality edge cases** (`1626`, `2704`, `2744`, `2773`) via explicit unimodular $\mathrm{GL}(7, \mathbb{Z})$ conjugators.

---

## 1. Manifest, Count, and Checkpoint Consistency

**Result:** **PASS**

- **Manifest correspondence:** `families_7d.json["stage3_manifest"]["reducible_with_1_tasks"]` defines exactly **91** `;1` crystal families (`498` `qcatalog/dim6/**/min.*` tasks). All **91** families are present in `with1_7d.json["per_family_counts"]` and as individual checkpoint files in `with1_families/*.json` (`0` missing, `0` extra).
- **Count reconciliation:**
  - `families_count` = **91**
  - `len(groups)` = **2,777**
  - `unique_bravais_count` = **2,777**
  - `sum_per_family_count` = `sum(per_family_counts.values())` = **2,777**
  - `Counter(g["source_family"] for g in groups)` matches `per_family_counts` on all 91 families (`0` mismatches).
  - All 91 `with1_families/*.json` checkpoint files match `per_family_counts` and their internal `len(groups) == count` (`0` mismatches).
  - `errors_count` = **0**, `errors` = `[]`.
  - *(Note: [`logs/stage3_with1.log`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/logs/stage3_with1.log) records the initial run prior to `stage3a_fix_and_duality.py`, which also summed to `2,777` with `errors=5` because `1,1,1,1,1,1;1` had `0` instead of `2` (`+2`) and `1,1,1,1,1;1;1` had `8` instead of `6` (`-2`), a net change of `0`. Both `with1_7d.json` and `with1_families/` reflect the finalized zero-error state.)*

---

## 2. Independent Verification of All 2,777 Groups in `with1_7d.json`

**Result:** **PASS**

An independent verification suite was executed from scratch across all **2,777** groups (16 workers):

| Check | Scope | Result |
| :--- | :--- | :--- |
| Exact integer unimodularity (`sympy.Matrix.det() ∈ {+1, -1}`) | All **15,330** generators of all **2,777** groups | **2,777/2,777 PASS** (`0` failures) |
| Parsed `dim == 7`, `order`, `len(forms) == fdim` | All **2,777** groups | **2,777/2,777 PASS** (`0` mismatches) |
| Exact form-space dimension (`compute_fdim_exact(gens, 7) == fdim == manifest_form_dim`) | All **2,777** groups | **2,777/2,777 PASS** (`0` mismatches) |
| Bucket signature integrity (`make_bucket_sig` recomputed from `raw`) | All **2,777** groups | **2,777/2,777 PASS** (`0` mismatches) |
| Bravais closure idempotence (`Bravais_grp(G) == G`, exact `order` & `fdim`) | **180** groups (`100` random seed `20261221` + all `45` `ord ≤ 8` + top `20` highest-order + all `33` `fdim ≤ 2` + all `8` `fdim ≥ 15`) | **180/180 PASS** (`0` failures) |
| Pairwise $\mathrm{GL}(7, \mathbb{Z})$-inequivalence (`z_equiv_smart`) | All **3,827** intra-bucket pairs across **1,355** buckets (`786` multi-element buckets, max bucket size `21`) | **3,827/3,827 INEQUIVALENT** (`0` duplicates, `0` errors) |

---

## 3. 6D Lower Bound Verification Across All 91 `;1` Families

**Result:** **PASS**

For every 6D crystal family $F_6$ and every 6D Bravais group $B_6$ in $F_6$, the direct sum $B_6 \oplus \{\pm 1\}$ is a valid primitive 7D Bravais group in $F_6;1$, giving the exact lower bound $\mathrm{count}_{7\mathrm{D}}(F_6;1) \ge \mathrm{count}_{6\mathrm{D}}(F_6)$.

- Queried CARAT's official 6D Bravais catalog (`tools/carat/bin/Datei` on all 91 families in `tools/carat/tables/dim6/`), independently confirming **91** 6D crystal families and **841** total 6D Bravais groups (matching OEIS A256413).
- Matched every 7D `;1` family $F_6;1$ to its canonical 6D family $F_6$ (accounting for block-order canonicalization such as `2-2',2-2';2-1` $\leftrightarrow$ `2-1;2-2',2-2'`):
  - **Violations (`count_7d < count_6d`):** **0 / 91**
  - **Exact equalities (`count_7d == count_6d`):** **0 / 91** (every single family satisfies strict inequality $\mathrm{count}_{7\mathrm{D}} > \mathrm{count}_{6\mathrm{D}}$!)
  - **Minimum ratio:** `1.60×` (`6-2;1`: `8` vs `5`)
  - **Maximum ratio:** `6.00×` (`2-2;2-1;1,1;1`: `24` vs `4`)
  - **Overall ratio:** `2,777 / 841 = 3.30×`

---

## 4. Deep Verification of the Two Resolved Families

**Result:** **PASS**

### 4.1 `1,1,1,1,1,1;1` (Reiner $C_2 \times C_2$, `order = 4`, `fdim = 22`)
- **Theoretical exact count:** For $G = \langle -I_7, g \rangle \cong C_2 \times C_2$ with eigenspace dimensions $(r_+, r_-) = (6, 1)$, Reiner's theorem on $\mathbb{Z}[C_2]$-modules classifies integral representations uniquely by the $\mathbb{F}_2$-rank invariant $s = \mathrm{rank}_{\mathbb{F}_2}((g - I_7) \bmod 2)$ satisfying $0 \le s \le \min(r_+, r_-) = 1$. Thus there are **exactly 2** $\mathrm{GL}(7, \mathbb{Z})$-classes: $s = 0$ (primitive $\mathbb{Z}^6 \oplus \mathbb{Z}$) and $s = 1$ (centered, index 2).
- **Verification:** `with1_7d.json` and `with1_families/1-1-1-1-1-1_1.json` contain exactly **2** groups, both with `order = 4`, `fdim = 22`, exact `Bravais_grp(G) == G`, and distinct `reiner_c2_sig` values `((1, 6), 0)` and `((1, 6), 1)`.

### 4.2 `1,1,1,1,1;1;1` (Nazarova $C_2^3$, `order = 8`, `fdim = 17`)
- **Pairwise inequivalence (independent of `Z_equiv`):** For each of the **6** recorded groups ($G \cong C_2^3$, `order = 8`, `fdim = 17`), we computed the saturated sublattices $L_5, L_{1a}, L_{1b}$ (from the two trace-5 involutions $g_1, g_2$), the exact sublattice index $[\mathbb{Z}^7 : L_5 \oplus L_{1a} \oplus L_{1b}]$, the number of distinct nonzero projections in $L_5 / 2L_5 \cong \mathbb{F}_2^5$, and the symmetric glue-vector pattern multiset $\{( \mathbb{1}_{v_5 \ne 0}, v_{1a} + v_{1b} )\}$:

| Class | Index | Distinct nonzero $v_5 \in \mathbb{F}_2^5$ | Nonzero glue patterns $(\mathbb{1}_{v_5 \ne 0},\, v_{1a} + v_{1b})$ | Raw `QtoZ` hits (`min.171` + `min.172`) |
| :--- | :---: | :---: | :--- | :---: |
| `idx1_prim` | `1` | `0` | `[]` | `2` |
| `idx2_ab` | `2` | `0` | `[(0, 2)]` | `2` |
| `idx2_5a` | `2` | `1` | `[(1, 1)]` | `3` |
| `idx2_5ab` | `2` | `1` | `[(1, 2)]` | `2` |
| `idx4_same_v5` | `4` | `1` | `[(0, 2), (1, 1), (1, 1)]` | `2` |
| `idx4_diff_v5` | `4` | `3` | `[(1, 1), (1, 1), (1, 2)]` | `2` |

All **6** groups have **pairwise distinct** $\mathrm{GL}(7, \mathbb{Z})$-invariants (proving pairwise inequivalence unconditionally) and match Nazarova's stabilized count of 6 classes for $1^{d-2};1;1$ ($d \ge 4$).
- **Independent reproduction of the 2 removed duplicates:** We re-ran the full Type A + Type B `QtoZ` + `Bravais_grp` pipeline on both manifest `min.*` tasks (`min.171` and `min.172`), producing **13** raw `fdim = 17` Bravais groups. Using an independent canonical unimodular basis construction covering all 6 classes (`index = 1, 2, 4`), we constructed an explicit $X \in \mathrm{GL}(7, \mathbb{Z})$ (`|det(X)| = 1`) for every one of the **13** raw groups and verified **exact 8-element matrix-set equality** $X G_{\text{raw}} X^{-1} = G_{\text{kept}}$. In particular, both index-4 classes (`idx4_same_v5` and `idx4_diff_v5`) occurred twice across `min.171` and `min.172`, confirming that the 2 duplicates removed by `stage3a_fix_and_duality.py` (`8 → 6`) were genuinely $\mathrm{GL}(7, \mathbb{Z})$-conjugate.

---

## 5. Explicit Verification of the 4 Duality Edge Cases (`1626`, `2704`, `2744`, `2773`)

**Result:** **PASS**

During `stage3a_fix_and_duality.py`'s global duality check (`Tr_bravais` + `Z_equiv`), 4 indices encountered CARAT `Z_equiv` argument-order `SIGABRT` (`rc = -6`) or high-`fdim` timeouts. Each was independently resolved and proven via explicit unimodular $\mathrm{GL}(7, \mathbb{Z})$ conjugators $X$ (`|det(X)| = 1`) with full form-space or full-group verification:

| Index | Family | Order | `fdim` | Bucket Candidates | Root Cause in `stage3a_fix_and_duality.py` | Independent Verification Result |
| :---: | :--- | :---: | :---: | :---: | :--- | :--- |
| **1626** | `2-2;1,1,1,1;1` | `24` | `12` | `[1626]` | `Z_equiv(1626, 1626^T)` timed out | **Self-dual:** `Z_equiv(1626^T, 1626)` succeeded in `<10s` with explicit $X$, $\det(X) = -1$, verified $X G^T X^{-1} = G$ on full form space. |
| **2704** | `5-1;1;1` | `7,680` | `3` | `[2704, 2705]` | `Z_equiv(2705, 2704^T)` aborted (`rc = -6`) | **Dual pair `(2704, 2705)`:** Both `Z_equiv(2704^T, 2705)` and `Z_equiv(2705^T, 2704)` succeeded immediately with $\det(X) = 1$, verified on full form space; `Z_equiv(2704, 2705) = False`. |
| **2744** | `6-2;1` | `207,360` | `2` | `[2743, 2744]` | `Z_equiv(2743, 2744^T)` aborted (`rc = -6`) | **Dual pair `(2743, 2744)`:** Both `Z_equiv(2744^T, 2743)` and `Z_equiv(2743^T, 2744)` succeeded immediately with $\det(X) = 1$, verified on full form space; `Z_equiv(2743, 2744) = False`. |
| **2773** | `1,1,1,1,1;1;1` | `8` | `17` | `[2772, 2773]` | `Z_equiv(2772, 2773^T)` timed out (`fdim = 17`) | **Dual pair `(2772, 2773)`:** Constructed explicit $X \in \mathrm{GL}(7, \mathbb{Z})$ ($\det(X) = -1$) proving exact 8-element set equality $X G_{2773}^T X^{-1} = G_{2772}$ and $X^{-T} G_{2773} X^T = G_{2772}^T$; `Z_equiv(2773, 2773^T) = False`. |

---

## 6. Code & Algorithmic Soundness Review

**Result:** **PASS**

- **`scripts/stage3_with1.py`:** Implements the Stage 0-verified exact Type A + Type B minimal $\mathbb{Q}$-class lift over all 498 `qcatalog/dim6/**/min.*` files, using `bravais_core`'s hardened `get_integral_gens_and_block_signs` (`Idem` + exact `math.lcm` + HNF), `all_chars_any_group`, `QtoZ`, `carat_bravais_closure`, `make_bucket_sig`, and `z_equiv_smart` (which strips `%` comments and verifies $|\det(X)| = 1$). Both per-family and global cross-family deduplication passes are performed.
- **`scripts/stage3a_fix_and_duality.py`:** Soundly resolves the 5 errors from the initial run (`1,1,1,1,1,1;1` Reiner construction verified via `Bravais_grp`, and `1,1,1,1,1;1;1` explicit unimodular intertwiners $X_{35}, X_{67}$), updates both `with1_families/` and `with1_7d.json` consistently with `errors_count = 0`, and runs the global duality involution check across all 2,777 groups.

---

## 7. Final Verdict

**`PASS`** — Stage 3A (`reducible_with_1`, all **91** `;1` crystal families, **2,777** 7D Bravais lattices) is mathematically complete, algebraically exact, deduplicated with zero duplicates and zero errors, strictly satisfies the 6D lower bound on all 91 families, and is cleared for Stage 4 integration.
