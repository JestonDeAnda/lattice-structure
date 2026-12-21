# Independent Audit Report — Stage 2 (7D Crystal Families & Stage 3 Task Manifest)

**Target Files Audited:**
- [`scripts/stage2_7d_families.py`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/stage2_7d_families.py)
- [`data/stage2_7d_qclasses/families_7d.json`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/stage2_7d_qclasses/families_7d.json)
- [`docs/stage2_7d_families.md`](file:///Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/docs/stage2_7d_families.md)

**Verdict:** **`PASS_WITH_CAVEATS`**

Stage 2 itself is **mathematically rigorous and data-complete**: the atom completeness proof is sound, all 15 partitions of 7 and all **138** 7D crystal families (`3 + 1 + 91 + 43`) are independently verified with zero duplicates and zero omissions, and all 498 `;1` `min.*` paths and 66 `no-1-block` `(U, V)` `min.*` pairs exist on disk with exact dimension and family correspondence. The caveats below are **mandatory Stage 3 Goursat-expansion requirements** on specific `reducible_no_1` `(U, V)` splits that would otherwise miss minimal $\mathbb{Q}$-classes / Bravais groups if fed unmodified into the Stage 0 `stage0_goursat_general.py` logic.

---

## 1. Audit of the Atom Completeness Proof (Dimensions 1–7)

**Result:** **PASS**

### Part A: No new primed atoms of dimension $d \le 6$
- Any atom $a'$ of dimension $d \le 6$ occurring in a 7D crystal family with multiplicity $m$ satisfies $m \cdot d \le 7$.
- Any atom with $m_{\min}(a') = 1$ already occurs in dimension $d \le 6$ and is therefore already present in CARAT's complete dim 1–6 catalog (21 atoms).
- Thus any *new* atom of dimension $d \le 6$ would require $m_{\min}(a') \ge 2$, forcing $2d \le m \cdot d \le 7 \implies d \le 3$.
- **Case $d \in \{4, 5, 6\}$:** $2d \ge 8 > 7$, so multiplicity $m \ge 2$ is impossible in dimension 7. No hidden $m \ge 2$ primed atoms (quaternion or CM-type) of dimension 4, 5, or 6 can appear.
- **Case $d \in \{1, 2, 3\}$:** $2d \le 6 < 7$, so every atom appearing at $m = 2$ already occurs in dimension $2d \le 6$ and is already classified in CARAT.
- **Supplementary auditor check ($m_{\min} \ge 3$ exclusion):** Could a primed atom of dimension $d \in \{1, 2\}$ first split off at $m = 3$ ($3d \le 6$)? No: by Albert's classification of division algebras with positive involution over a totally real field $K$ ($[K:\mathbb{Q}] = k$), the invariant form space dimensions at $m = 2$ are $3k$ (Type I), $4k$ (Type IV), and $6k$ (Type III), which are already pairwise distinct ($3k < 4k < 6k$). Moreover, $\dim_{\mathbb{Q}} E \mid d$ directly restricts $d=1$ to $E=\mathbb{Q}$, $d=2$ to $E \in \{\mathbb{Q}, \mathbb{Q}(i), \mathbb{Q}(\zeta_3)\}$, and $d=3$ to $E=\mathbb{Q}$ (since $\varphi(k) \neq 3$). Hence no atom can ever have $m_{\min} \ge 3$.

### Part B: No primed 7D atom exists; completeness of `{7-1, 7-2, 7-3}`
- For any finite $\mathbb{Q}$-irreducible $H \le \mathrm{GL}(7, \mathbb{Q})$, $E = \mathrm{End}_{\mathbb{Q}[H]}(\mathbb{Q}^7)$ is a finite-dimensional division algebra over $\mathbb{Q}$ with $\dim_{\mathbb{Q}} E \mid 7$.
- Since $7$ is prime, $\dim_{\mathbb{Q}} E \in \{1, 7\}$.
- If $\dim_{\mathbb{Q}} E = 7$, then $[E : Z(E)] = s^2 \mid 7 \implies s = 1$, so $E = F$ is a number field of degree 7. Then $\mathbb{Q}^7$ is a 1-dimensional $F$-vector space, so $H \le \mathrm{Aut}_F(\mathbb{Q}^7) = F^\times$ is a finite subgroup of a field's multiplicative group, hence cyclic ($H \cong C_k$). By $\mathbb{Q}$-irreducibility, $\mathbb{Q}[H] = \mathbb{Q}(\zeta_k) = F$, forcing $\varphi(k) = 7$.
- Since $\varphi(1) = \varphi(2) = 1$ and $\varphi(k)$ is even for all $k \ge 3$, $\varphi(k) = 7$ has no integer solution.
- Therefore $E = \mathbb{Q}$ for every finite $\mathbb{Q}$-irreducible $H \le \mathrm{GL}(7, \mathbb{Q})$: every such group is absolutely irreducible with $\dim_{\mathbb{Q}} \mathcal{F}(H) = 1$, no primed 7D atom exists, and the irreducible 7D crystal families correspond 1-to-1 with the 3 $\mathbb{Q}$-classes of maximal finite irreducible subgroups of $\mathrm{GL}(7, \mathbb{Z})$ (`7-1` $= W(B_7)$, `7-2` $= W(A_7) \times C_2$, `7-3` $= W(E_7)$).
- The remark on homogeneous 7D families ($m \cdot d = 7 \implies (m, d) \in \{(1, 7), (7, 1)\}$, yielding only the 3 irreducible families plus triclinic `1,1,1,1,1,1,1`) is exact.

---

## 2. Independent Verification of Partitions of 7, Family Enumeration, and `qcatalog` Paths

**Result:** **PASS**

### A. Integer Partitions of 7 & Multiset Enumeration
Independent enumeration of all integer partitions of 7 confirms $p(7) = \mathbf{15}$ partitions. Using CARAT's homogeneous families for dims 1–6 (counts: `1, 3, 2, 11, 3, 13`) together with dim 7's 4 homogeneous families (`7-1`, `7-2`, `7-3`, `1,1,1,1,1,1,1`), the exact count of valid multisets of homogeneous blocks summing to 7 is:

| Partition of 7 | Family Count | Partition of 7 | Family Count |
| :--- | :-: | :--- | :-: |
| `(7,)` | 4 | `(3, 2, 2)` | 12 |
| `(6, 1)` | 13 | `(3, 2, 1, 1)` | 6 |
| `(5, 2)` | 9 | `(3, 1, 1, 1, 1)` | 2 |
| `(5, 1, 1)` | 3 | `(2, 2, 2, 1)` | 10 |
| `(4, 3)` | 22 | `(2, 2, 1, 1, 1)` | 6 |
| `(4, 2, 1)` | 33 | `(2, 1, 1, 1, 1, 1)` | 3 |
| `(4, 1, 1, 1)` | 11 | `(1, 1, 1, 1, 1, 1, 1)` | 1 |
| `(3, 3, 1)` | 3 | **Total (15 partitions)** | **138** |

### B. Exact Integrity Checks on `families_7d.json` & `stage2_7d_families.py`
- **Reproducibility:** Running `stage2_7d_families.build_7d_manifest()` reproduces on-disk `families_7d.json` with exact structural equality (`m == on_disk`).
- **Category breakdown:** `homogeneous_irred = 3`, `homogeneous_triclinic = 1`, `reducible_with_1 = 91`, `reducible_no_1 = 43` (sum = **138**).
- **Zero duplicates / zero omissions:** 0 duplicate canonical symbols, 0 duplicate block-multisets, exact set equality against the independent multiset enumeration.
- **CARAT dim 1–6 regression:** Exact canonical symbol match (`1, 4, 6, 23, 32, 91`) and **0 `form_dim` mismatches across all 1,114 CARAT Bravais groups** in dimensions 1–6.
- **`reducible_with_1` paths (498 tasks):** All 498 `min_file_abs` / `min_file_rel` paths exist on disk, resolve identically, parse cleanly as $6 \times 6$ integer matrix groups, belong to `qcatalog/dim6/dir.<dim6_family>`, and bijectively cover all 498 `qcatalog/dim6/**/min.*` files.
- **`reducible_no_1` pairs (66 pairs across 43 families):** All 66 `(u_min_abs, v_min_abs)` pairs exist on disk, resolve identically to `u_min_rel` / `v_min_rel`, parse cleanly with exact matrix dimensions `d1` $\in \{2, 3\}$ and `d2` $= 7 - d_1 \in \{5, 4\}$, and belong to their claimed `qcatalog/dim{d}/dir.{family}` directories (`21` `(2, 5)` splits + `22` `(3, 4)` splits).

---

## 3. Critical Stage 3 Audit: Goursat Holohedry Expansion Risks in the 43 `reducible_no_1` Splits

**Result:** **CAVEATS FLAGGED FOR STAGE 3**

In 6D, `stage0_goursat_general.py` needed an explicit right-hand holohedry expansion (`if d2 == 3 and len(e2_b) == 12:`) for `V = 3` (adding $S_4, T_d, W(B_3)$ beyond `min(3) = A_4` + `-I_3`) to avoid missing minimal $\mathbb{Q}$-classes in `3;3` (where `qcatalog/dim6/dir.3;3` has `min.*` orders `[24, 24, 48]`, all strictly larger than `|A_4| = 12`).

In general, a minimal $\mathbb{Q}$-class $H \le \mathcal{H}_U \times \mathcal{H}_V$ in $F_U ; F_V$ can have $\pi_V(H)$ strictly larger than $\langle M_V, \text{block\_signs}\rangle$ via two algebraic mechanisms:
1. **Isotypic collapse (shared atom between $U$ and $V$):** Restricting $H$ to $M_V$ causes an irreducible constituent of $U$ and an irreducible constituent of $V$ to become isomorphic (increasing `form_dim`), as in `3;3` in 6D.
2. **Projection collapse (new outer quotient on $V$):** $H$ glues an essential quotient $Q$ of $G_1 = \pi_U(H)$ to a quotient $Q$ of an intermediate subgroup $M_V < G_2 \le \mathcal{H}_V$ that $M_V$ (plus block signs) does not surject onto.

Auditing all **43** `reducible_no_1` `(U, V)` splits in `families_7d.json` (which use 5 distinct `U` blocks and 20 distinct `V` blocks — 9 of which are **dim-5 `V` blocks that never appeared as `V` in 6D**) reveals **four concrete risk classes** for Stage 3:

### Risk Class 1 (HIGH): Shared 2D Atom Split Across `(U, V)` — 4 Families
In 6D, `2-1;2-1;1,1` and `2-2;2-2;1,1` were split as `U = (2) 1,1`, `V = (4) 2-1;2-1` / `2-2;2-2`, so CARAT's dim-4 `min.*` files *already* contained the $D_4$-coupled minimal groups (orders `[8, 16, 16]` for `2-1;2-1`; `[6, 9]` for `2-2;2-2`). In 7D, because `1,1,1` and `3` have dimension 3, the smallest-block `(2, 5)` split **separates the two identical 2D blocks across `U` and `V`**:

| 7D Family | Current `(2, 5)` Split | Current `V` `min.*` Orders | Missing in `V` (+ `block_signs`) | Recommended Stage 3 Fix |
| :--- | :--- | :--- | :--- | :--- |
| `2-1;2-1;1,1,1` | `U=(2) 2-1`, `V=(5) 2-1;1,1,1` | `[4, 4]` ($C_4$ only) | $D_4$ reflection on `2-1` in `V` | **Re-split as `(3, 4)`**: `U=(3) 1,1,1`, `V=(4) 2-1;2-1` (3 `min.*`, orders `8, 16, 16`), *or* expand `2-1` in `V` to $D_4$ |
| `2-2;2-2;1,1,1` | `U=(2) 2-2`, `V=(5) 2-2;1,1,1` | `[3]` ($C_3$ only) | $D_3, D_6$ reflection on `2-2` in `V` | **Re-split as `(3, 4)`**: `U=(3) 1,1,1`, `V=(4) 2-2;2-2` (2 `min.*`, orders `6, 9`), *or* expand `2-2` in `V` to $D_3, D_6$ |
| `3;2-1;2-1` | `U=(2) 2-1`, `V=(5) 3;2-1` | `[48, 48, 48, 48]` | $D_4$ on `2-1` and/or $S_4/W(B_3)$ on `3` in `V` | **Re-split as `(3, 4)`**: `U=(3) 3` (full $A_4, S_4, T_d, W(B_3)$ expansion), `V=(4) 2-1;2-1`, *or* per-block holohedry expansion on `V` |
| `3;2-2;2-2` | `U=(2) 2-2`, `V=(5) 3;2-2` | `[12]` ($A_4 \le A_4 \times C_3$ only!) | $D_3, D_6$ on `2-2` **AND** $S_4, W(B_3)$ on `3` in `V` | **Re-split as `(3, 4)`** (`U=(3) 3`, `V=(4) 2-2;2-2`) **and/or** expand per-block holohedry on `V` (`3` $\to S_4, W(B_3)$; `2-2` $\to D_3, D_6$) |

### Risk Class 2 (HIGH): Reducible Dim-5 `V` Containing Atom `3` — 4 Additional Families
In `stage0_goursat_general.py`, the `3`-block holohedry expansion was hardcoded to `if d2 == 3 and len(e2_b) == 12:`. In 7D, atom `3` appears **inside a dim-5 reducible `V`** in 6 families (`3;2-2;2-2`, `3;2-1;2-1` above, plus):
- `3;2-2;2-1` (`U=(2) 2-1`, `V=(5) 3;2-2`, `min.*` order `12`, quotients `{1, 3, 12}` — **no $C_2$ or $S_4$ on `3`, no $D_3/D_6$ on `2-2`**)
- `3;2-2;1,1` (`U=(2) 1,1`, `V=(5) 3;2-2`, `min.*` order `12`)
- `3;2-1;1,1` (`U=(2) 1,1`, `V=(5) 3;2-1`, `min.*` order `48`)
- `3;1,1;1,1` (`U=(2) 1,1`, `V=(5) 3;1,1`, `min.*` order `12` = $A_4 \times \{I_2\}$ — missing $S_4 / W(B_3)$ on `3`, unlike `3;1,1` in dim 5 where `d2 == 3` triggered!)

**Stage 3 Fix:** Generalize right-hand expansion so any `3` (or `2-1`, `2-2`) constituent inside a reducible `V` is expanded (or re-split `3;2-2;2-1` as `U=(3) 3, V=(4) 2-2;2-1`, etc., so `3` sits on the `U` side where $A_4, A_4 \times C_2, S_4, T_d, W(B_3)$ are already enumerated!).

### Risk Class 3 (MEDIUM-HIGH): New Dim-5 Irreducible `V` (`5-1`, `5-2`) — 6 Families
Neither `5-1` nor `5-2` ever appeared as `V` in 6D. Inspecting their CARAT `min.*` files reveals a stark quotient gap:
- **`5-1` (`min.168`, order 80 = $C_2^4 \rtimes C_5$, `has_-I = False`):** Quotient orders ($\le 24$) are **only `[1, 5]`**! Even with `-I_5` (order 160), its quotients are only `{1, 2, 5, 10}`. Yet its holohedry $W(B_5) = C_2^5 \rtimes S_5$ (order 3,840) contains:
  - $C_2^4 \rtimes F_{20}$ (order 320, irreducible in 5D) with a **$C_4$ quotient** — producing a genuine minimal $\mathbb{Q}$-class $H \cong C_2^4 \rtimes F_{20}$ in **`5-1;2-1`** (gluing $C_4$ on `2-1` to $F_{20} \twoheadrightarrow C_4$) whose restriction to `min.168` collapses `2-1` to `{I_2}`!
  - Permutation-sign $C_2$ quotients ($W(B_5) / (C_2^4 \rtimes A_5) \cong C_2 \times C_2$) absent from $\langle \text{min.168}, -I_5 \rangle$.
- **`5-2` (`min.169`, order 60 = $A_5$, `has_-I = False`):** Simple group — quotient orders are **only `[1]`**! With `-I_5` it only gains $-I_5$, missing the $S_6 / A_6 \cong C_2$ (and $S_5 / A_5 \cong C_2$) outer sign quotient inside $W(A_5) \times C_2 = S_6 \times C_2$ (order 1,440).

**Stage 3 Fix:** For `5-1;2-1`, `5-1;2-2`, `5-1;1,1` and `5-2;2-1`, `5-2;2-2`, `5-2;1,1`, verify/include the intermediate overgroups of `min.168` / `min.169` inside $W(B_5)$ / $W(A_5) \times C_2$ (at minimum $C_2^4 \rtimes F_{20}$, $C_2^4 \rtimes D_5$, $W(D_5)$, $W(B_5)$ for `5-1`, and $S_5, A_6, S_6, S_6 \times C_2$ for `5-2`) — or run Goursat directly against the finite lattice of subgroups of $W(B_5)$ / $S_6 \times C_2$ with matching quotients ($C_2, C_4, D_4, C_3, D_3, C_6, D_6$).

### Risk Class 4 (MEDIUM): `U = 3` Paired with High-Symmetry Dim-4 `V` — 10 Families
In 6D, dim-4 `V` blocks were only ever paired with dim-2 `U` (`1,1`, `2-1`, `2-2`). In 7D, all 10 non-triclinic dim-4 homogeneous `V` blocks are paired with **`U = 3`** (holohedry $W(B_3) = S_4 \times C_2$, quotients up to $S_4, S_3, A_4, C_2$):
- **`4-1;3`:** `min(4-1)` has orders `[8, 16, 24, 32]` (quotients include $A_4$ via `min.46` = $\mathrm{SL}_2(3)$, but **not $S_4$**), whereas holohedries $W(B_4)$ (order 384) and $W(F_4)$ (order 1,152) have quotients $S_4$ and $S_3$ and $C_2^2$.
- **`4-3;3`:** `min(4-3)` has `min.56` $= A_5$ (order 60, simple, quotient `[1]`) and `min.55` $= F_{20}$ (order 20, quotients `[1, 2, 4, 20]`), whereas holohedry $S_5 \times C_2$ (order 240) has $S_5 / A_5 \cong C_2$.
- **`4-2;3`, `4-1';3`, `4-2';3`, `4-3';3`:** `4-1'`, `4-2'`, `4-3'` have cyclic `min.*` ($C_8, C_{12}, C_5$) lacking dihedral reflections ($D_8, D_{12}, D_{10}$, with $D_{12} \twoheadrightarrow S_3$ matching $S_4 \twoheadrightarrow S_3$ in `U = 3`!).
- **`3;2-1,2-1`, `3;2-2,2-2`, `3;2-1',2-1'`, `3;2-2',2-2'`:** Low risk (`min.*` + `-I_4` already equals the full holohedry for all four).

### Low-Risk Families (Remaining 19 Families)
- `1,1,1,1,1;1,1`, `1,1,1,1;1,1,1`, `1,1,1;1,1;1,1`, `3;1,1,1,1`, `2-2;1,1,1,1,1`, `2-1;1,1,1,1,1`, `2-2;2-1;1,1,1`, `2-2;1,1,1;1,1`, `2-1;1,1,1;1,1`, and the 10 `4-*;1,1,1` / `2-*,2-*;1,1,1` families: here `U` is `1,1` or `1,1,1` (holohedry $C_2$) or `V` is `1^k` (holohedry $C_2$), so `block_signs` already covers the $C_2$ holohedry on the trivial side (noting only that for `4-3;1,1,1`, `4-1';1,1,1`, `4-2';1,1,1`, `4-3';1,1,1`, `2-2;2-1;1,1,1`, `2-2;1,1,1;1,1`, `2-1;1,1,1;1,1`, any outer $C_2$ reflection in `V` can still be checked cheaply against $C_2$).

---

## 4. Summary Verdict

- **Stage 2 Completeness & Correctness:** **PASS** (100% verified: proof, 15 partitions, 138 families, 1,114 CARAT dim 1–6 regression, 498 `;1` paths, 66 `no-1-block` pairs).
- **Stage 3 Readiness:** **PASS_WITH_CAVEATS** — Stage 3 MUST address Risk Classes 1–4 above (especially re-splitting or per-block expanding the 4 shared-2D-block families + 4 `V_CONTAINS_3` families, and checking outer quotients on `5-1`, `5-2`, and `4-*;3`) rather than applying `stage0_goursat_general.py` verbatim.
