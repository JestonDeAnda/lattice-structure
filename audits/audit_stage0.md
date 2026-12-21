# Independent Stage 0 Audit Report

- **Project**: 7-Dimensional Bravais Lattice Enumeration (`/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/`)
- **Scope**: Stage 0 environment, 1D–6D exact regression (`1, 5, 14, 64, 189, 841`), and 7D readiness of:
  - [stage0_qcatalog_1plus_v3.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage0_qcatalog_1plus_v3.py)
  - [stage0_goursat_general.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage0_goursat_general.py)
  - [test_1_plus_d.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_1_plus_d.py)
  - [test_dim6_1_plus_5.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_dim6_1_plus_5.py) (`compute_fdim_exact`)
- **Verdict**: **`PASS_WITH_CAVEATS`**

---

## 1. Executive Summary

Stage 0's 1D–6D regression (`1, 5, 14, 64, 189, 841`) is **mathematically sound and free of circularity or hardcoded generation counts**. Independent verification confirmed all CARAT `Datei` counts, re-ran both the `;1` lift engine and the `no-1-block` Goursat engine, and validated the Reiner order-4 invariant.

However, independent stress-testing uncovered **one critical live bug** in `z_equiv()` that caused a reproducible **non-deterministic phantom duplicate** (`159` instead of `158` in dim 5), plus **one critical 7D completeness gap** in `stage0_goursat_general.py` for right-hand blocks of dimension $d_2 \in \{4, 5\}$. Both **must be fixed before 7D Stage 3**.

---

## 2. Independent Verification Results

### 2.1 CARAT `Datei` Ground-Truth Partitioning (dim 1–6)
Independently queried via `load_all_carat_bravais(d)`:

| Dim | Homogeneous (no `;`) | Reducible `;1` | Reducible `no-1` | Total (OEIS `A256413`) | Order-4 Groups (`reiner_ok` / `C4` / collisions) |
| :-: | :-: | :-: | :-: | :-: | :-: |
| 1 | 1 | 0 | 0 | **1** | 0 (0 / 0 / 0) |
| 2 | 3 | 2 | 0 | **5** | 2 (2 / 0 / 0) |
| 3 | 4 | 10 | 0 | **14** | 2 (2 / 0 / 0) |
| 4 | 17 | 33 | 14 | **64** | 6 (5 / 1 / 0) |
| 5 | 8 | 158 | 23 | **189** | 5 (5 / 0 / 0) |
| 6 | 39 | 587 | 215 | **841** | 10 (9 / 1 / 0) |

- Sum check for dim 6: `39 + 587 + 215 = 841`.
- [qcatalog_1plus_v3_verification.json](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/stage0_1d_6d/qcatalog_1plus_v3_verification.json) matches `2/2, 10/10, 33/33, 158/158, 587/587` with `0` missing, `0` extra, and `0` errors.

### 2.2 Independent Re-Execution
- `stage0_goursat_general.py` re-run on dim 4 & 5:
  - **dim 4**: `found=14, matched_CARAT=14/14, missing=0, errors=0` (1.4s).
  - **dim 5**: `found=23, matched_CARAT=23/23, missing=0, errors=0` (15.3s).
- `stage0_qcatalog_1plus_v3.py` re-run on dim 2–5:
  - dim 2: `2`, dim 3: `10`, dim 4: `33`.
  - **dim 5**: Initial run returned **`159`** (an intra-bucket duplicate in `(128, 3, '1')`); subsequent stress test reproduced **`159`** again on trial 1 of 5, leading directly to the root-cause discovery in Section 4.1 below.

---

## 3. Circularity & Hardcoding Audit

- **`stage0_qcatalog_1plus_v3.py`**: **CLEAN**. Generation reads strictly `qcatalog/dim{d-1}/**/min.*`. `expected_with_1` is used only for reporting, and `load_all_carat_bravais(d)` is invoked only after deduplication finishes, strictly for post-hoc verification.
- **`stage0_goursat_general.py`**: **CLEAN on $\mathbb{Z}$-classes, minor shortcut on family list**. Lines 480–484 read the list of reducible `no-1` family symbol names from `CARAT/tables/dim{d}` to set up `(u_sym, v_sym)` pairs, then load only `qcatalog/dim{d1}` and `qcatalog/dim{d2}`. No dim $d$ groups are read until post-hoc verification at line 524. (In 7D there is no `tables/dim7`, so Stage 2 must enumerate family symbols combinatorially from partitions of 7.)

---

## 4. Findings & Bugs

### 4.1 [CRITICAL — LIVE BUG] `z_equiv()` False Negatives on Random Temp Filenames
- **Location**: [test_1_plus_d.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_1_plus_d.py#L298-L310)
- **Root Cause**:
  CARAT's `Z_equiv` ([z_equiv.c](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/tools/carat/src/z_equiv.c#L225-L227)) echoes both input file paths in a comment on stdout when the groups **are** conjugate:
  ```c
  sprintf(comment,"conjugates the group of %s to the group of %s", FILENAMES[0], FILENAMES[1]);
  ```
  Meanwhile, `z_equiv()` checks:
  ```python
  return (r.returncode == 0) and (len(out) > 0) and ("not" not in out.lower())
  ```
  `tempfile.NamedTemporaryFile` generates random 8-character filenames (`tmpXXXXXXXX.g1`). Whenever either random filename contains the case-insensitive substring `"not"` (probability $\approx 2.4 \times 10^{-4}$ per call), `"not" not in out.lower()` returns **`False`** even though `Z_equiv` found a conjugating matrix!
- **Observed Impact**: Reproduced twice during dim 5 re-runs (`159` instead of `158`, intra-bucket duplicate in `(128, 3, '1')`). In 7D, across tens of thousands of `Z_equiv` calls, this bug is **guaranteed** to silently inject dozens of phantom duplicate Bravais groups.
- **Required Fix**:
  1. Check `"the groups are not conjugated" not in out.lower()` (or strip `%` comments before checking, AND verify that a unimodular $d \times d$ matrix with $|\det T| = 1$ was returned).
  2. Raise/log on `r.returncode != 0` or `TimeoutExpired` instead of silently returning `False`.

### 4.2 [CRITICAL FOR 7D] Incomplete Right-Hand Overgroup Generation in `stage0_goursat_general.py`
- **Location**: [stage0_goursat_general.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage0_goursat_general.py#L327-L423)
- **Issue**:
  - `g1_variants` hardcodes holohedry overgroups only for $d_1 \in \{2, 3\}$ (and line 341 hardcodes `[[1,0],[0,-1]]` for `2-1`, assuming standard basis instead of using `carat_bravais_closure`).
  - `g2_variants` adds only block-sign cosets $\langle M_V, S \rangle$ plus the special case $d_2 = 3$ (`A4 -> S4, W(B3)`). It does **not** include non-minimal $\mathbb{Q}$-classes / intermediate holohedry subgroups for $d_2 \in \{4, 5\}$ (e.g., `2-2;3`, `2-1;2-2`, or 4D/5D homogeneous families `4-k`, `5-k`).
  - In 7D, reducible `no-1` families include `2-1;2-2;3`, `2-1;5-k`, `2-2;5-k`, `3;4-k`, etc. A minimal subgroup $H \le B_U \times B_V$ can project onto a non-minimal subgroup $G_2 \supsetneq M_V$ (e.g., $D_6$ on the `2-2` block inside `2-2;3`) to form a Goursat quotient matching $G_1$.
- **Required Fix for 7D**: Enumerate `G_2` over all relevant $\mathbb{Q}$-classes in `qcatalog/dim{d2}/dir.{v_sym}/group.*` (or subgroup lattices of the factor holohedries), not just `min.*` + block signs.

### 4.3 [MODERATE] Silent Error Swallowing in CARAT Wrappers
- `form_elt_sig()` ([test_1_plus_d.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_1_plus_d.py#L290-L291)) returns `""` on `returncode != 0`, which silently splits equivalent groups into separate buckets.
- `stage0_goursat_general.py` ([line 444](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage0_goursat_general.py#L444-L445)) silently drops `carat_bravais_closure() is None` without recording an error.

### 4.4 [LOW — SOUNDNESS CHECKS] `reiner_c2_sig` & `compute_fdim_exact`
- **`reiner_c2_sig()`** ([test_1_plus_d.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_1_plus_d.py#L347-L372)):
  - **Mathematically 100% sound and complete** for all $C_2 \times C_2 = \langle -I, g \rangle \le \mathrm{GL}(n, \mathbb{Z})$ in every dimension $n$: by Reiner's theorem, $\mathbb{Z}^n \cong \mathbb{Z}_+^a \oplus \mathbb{Z}_-^b \oplus \mathbb{Z}[C_2]^c$ with $r_+ = a+c$, $r_- = b+c$, and $s = \mathrm{rank}_{\mathbb{F}_2}((g-I)\bmod 2) = c$, and replacing $g \mapsto -g$ swaps $r_+ \leftrightarrow r_-$ while preserving $s$.
  - For $C_4$ ($g^2 = -I$), it cleanly returns `None` and falls back to `Z_equiv`. In dim 7, no order-4 Bravais group can be $C_4$ since $\det(g)^2 = \det(-I_7) = -1$ is impossible over $\mathbb{R}$, so `reiner_c2_sig` covers **100% of order-4 Bravais groups in 7D**.
  - Minor cleanup: `gf2_rank()` ([lines 327–333](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_1_plus_d.py#L327-L333)) contains a harmless dead loop before the actual GF(2) elimination.
- **`compute_fdim_exact()`** ([test_dim6_1_plus_5.py](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/test_dim6_1_plus_5.py#L27-L82)):
  - Linear system $g^T F g - F = 0$ on symmetric matrices is constructed accurately.
  - Using single-prime mod $p = 1000003$ rank is a one-sided Monte Carlo check ($\mathrm{rank}_{\mathbb{F}_p} \le \mathrm{rank}_{\mathbb{Q}}$). For proof-grade 7D runs ($n_{\text{vars}} = 28$), switch to dual large primes (e.g. $10^9+7, 10^9+9$) or exact rational/Bareiss rank.

---

## 5. 7D Scaling & Pitfall Checklist

1. **`qcatalog/dim6` statistics** (verified directly): 498 `min.*` files, `max_ord = 576`, `max_gens = 4`, `max_s = 6` idempotents, `0` `Idem` failures, and `0` non-integral idempotents across all 653 `min.*` files in dim 4–6. Thus the `;1` lift (`1 + 6`) will scale smoothly once `z_equiv()` is fixed.
2. **`max_q = 48` in Goursat**: Sufficient for 7D `no-1` families **provided** $U$ is always chosen as a smallest homogeneous block ($d_1 \in \{2, 3\}$, where max holohedry order is $|W(B_3)| = 48$).
3. **`build_finite_group()` $O(|G|^2)$ bottleneck**: Building full Python multiplication tables will stall on large 5D holohedries (e.g., $|W(B_5)| = 3840$). Filter/bound $|G_2|$ or compute normal subgroups of index $\le 48$ via GAP/CARAT or Schreier-Sims rather than $O(n^2)$ Cayley tables.
4. **CARAT 32-bit `int` overflow & `Z_equiv` timeouts on high-`fdim` groups**:
   - Order-4 high-`fdim` groups (`1^6;1` with `fdim=22`, `1^5;1,1` with `fdim=18`, `1^4;1,1,1` with `fdim=16`) are completely bypassed by `reiner_c2_sig`.
   - Order-8 (`1^5;1;1`, `fdim=17`) and order-16 (`1^4;1;1;1`, `fdim=14`) groups will still hit `Z_equiv`; add finer $\mathrm{GL}(7, \mathbb{Z})$ invariants (e.g., multiset of Reiner triples over all involutions in $G$) to shrink buckets, increase `Z_equiv` timeout, and fail-loudly on any non-zero CARAT exit code or overflow warning.
5. **`np.lcm` in `get_integral_gens_and_block_signs`**: Replace `int(np.lcm(...))` with Python's arbitrary-precision `math.lcm` to prevent 64-bit overflow if rational `Idem` denominators ever appear.
