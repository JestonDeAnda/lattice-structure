# Independent Audit Report: 7D Q-Classes — Track Q1 (Homogeneous) & Track Q3 (Reducible no-1)

**Verdict: PASS**

## Scope
- **Track Q1 (Homogeneous 7D $\mathbb{Q}$-classes):**
  `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/qclasses_7d/hom_7d.json`
- **Track Q3 (Reducible no-1 7D $\mathbb{Q}$-classes):**
  `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/qclasses_7d/no1_7d.json` and all 43 files in `data/qclasses_7d/no1_families/*.json`
- **Cross-references:**
  `data/stage2_7d_qclasses/families_7d.json`, `data/stage4_final/bravais_7d_complete.json`, and CARAT `data/qcatalog_extracted/qcatalog/`

All checks were executed independently in Python (exact integer Bareiss determinant and exact rational Gaussian elimination over $\mathbb{Q}$) and GAP (`/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap`) without importing or calling `scripts/qclasses_lib.g`.

---

## 1. Track Q1 Audit: Homogeneous 7D $\mathbb{Q}$-Classes (`hom_7d.json`)

### 1.1 Counts, Unimodularity, and Exact Form Dimension
- **Counts:** `triclinic = 2`, `irreducible = 46`, `total = 48` (matches metadata and expected target).
- **Unimodularity:** Every generator matrix of all 48 groups is a $7 \times 7$ exact integer matrix with $\det(g) \in \{+1, -1\}$ (**0 errors**).
- **Exact `form_dim`:** Verified independently by (a) exact rational Gaussian elimination on $\{g^T F g = F : g \in \mathrm{gens}\}$ in $\mathrm{Sym}^2(\mathbb{Q}^7)$ and (b) GAP character formula $\frac{1}{2|G|}\sum_{c \in \mathrm{Cl}(G)} |c|(\mathrm{Tr}(r_c)^2 + \mathrm{Tr}(r_c^2))$:
  - Both triclinic groups (`triclinic_01`, order 1; `triclinic_02`, order 2): `form_dim = 28` (**2/2 OK**).
  - All 46 irreducible groups: `form_dim = 1` (**46/46 OK**).

### 1.2 Irreducibility over $\mathbb{Q}$, Exact Orders, and Pairwise Non-Conjugacy in $\mathrm{GL}(7, \mathbb{Q})$
- **Irreducibility over $\mathbb{Q}$:**
  *(Note: GAP's `MTX.IsIrreducible` is restricted to finite fields.)* For every one of the 46 irreducible groups, GAP verified exact character inner product
  $$\langle \chi, \chi \rangle_G = \frac{1}{|G|} \sum_{c \in \mathrm{Cl}(G)} |c|\,\mathrm{Tr}(r_c)^2 = 1.$$
  Thus all 46 groups are **absolutely irreducible** (irreducible over $\mathbb{C}$), and in particular irreducible over $\mathbb{Q}$. *(In fact, for odd prime dimension $n=7$, any $\mathbb{Q}$-irreducible real/rational representation is necessarily absolutely irreducible, since complex conjugation fixes at least one constituent of any odd-size Galois orbit of linear characters.)*
- **Orders & Conjugacy Classes:** All 46 irreducible groups match their recorded JSON `order` and `num_cc` (**46/46 OK**).
- **Pairwise Non-Conjugacy in $\mathrm{GL}(7, \mathbb{Q})$:** Across all $\binom{46}{2} = 1{,}035$ pairs, 32 pairs share the same group order, and **0 pairs** share the same $\mathrm{GL}(7, \mathbb{Q})$-invariant power-trace signature `[|G|, |Cl(G)|, sorted([|c|, ord(r), tr(r), tr(r^2), tr(r^3), det(r)])]`. Hence all 46 irreducible groups are **provably pairwise non-conjugate in $\mathrm{GL}(7, \mathbb{Q})$**.

### 1.3 Why $W(A_7) \times C_2$ (`ImfMatrixGroup(7, 3)`) Contributes 0 New $\mathbb{Q}$-Classes
GAP's IMF library confirms `ImfNumberQClasses(7) = 3`:
- `ImfMatrixGroup(7, 1)` $\cong W(B_7)$, order $645{,}120$;
- `ImfMatrixGroup(7, 2)` $\cong W(E_7)$, order $2{,}903{,}040$;
- `ImfMatrixGroup(7, 3)` $\cong W(A_7) \times C_2$, order $80{,}640$.

Independent GAP verification via `IsomorphismGroups` + `AutomorphismGroup` (outer-automorphism trace check) confirmed:
1. `ImfMatrixGroup(7, 3)` is **$\mathrm{GL}(7, \mathbb{Q})$-conjugate to `irred_44`** (order $80{,}640$) in `hom_7d.json`.
2. `W(E_7) = ImfMatrixGroup(7, 2)` has a **maximal subgroup of index 36** (order $2{,}903{,}040 / 36 = 80{,}640$, corresponding to the maximal root subsystem $A_7 \subset E_7$ together with $-I_7 \in W(E_7)$) which is **$\mathrm{GL}(7, \mathbb{Q})$-conjugate to `ImfMatrixGroup(7, 3)`**.

Consequently, every finite subgroup of $W(A_7) \times C_2$ is $\mathrm{GL}(7, \mathbb{Q})$-conjugate to a subgroup of $W(E_7)$, so `ImfMatrixGroup(7, 3)` contributes **0 new $\mathbb{Q}$-classes** beyond $W(B_7)$ and $W(E_7)$ (despite being an integral IMF maximal finite subgroup of $\mathrm{GL}(7, \mathbb{Z})$ on the $A_7$ lattice).

---

## 2. Track Q3 Audit: 43 `reducible_no_1` Families (`no1_7d.json` & `no1_families/*.json`)

### 2.1 Completeness, Sum, Unimodularity, and Exact Form Dimension
- **Family coverage:** Exact 43-to-43 match between `category == "reducible_no_1"` in `families_7d.json`, `no1_7d.json`, and the 43 JSON files in `no1_families/`.
- **Total count:** $\sum_{F} \mathrm{qclasses\_7d}(F) = \mathbf{5{,}914}$, with every file's `status == "ok"`, `qclass_count`, `len(qclasses)`, and `form_dim` matching `no1_7d.json` and `families_7d.json` (**0 discrepancies**).
- **Exhaustive generator & `form_dim` check (all 5,914 Q-classes):** Every generator of every Q-class across all 43 files is a $7 \times 7$ exact integer matrix with $\det(g) \in \{+1, -1\}$, and exact rational Gaussian elimination on $\{g^T F g = F\}$ matches both the Q-class's `form_dim` and the family's `form_dim` (**5,914/5,914 OK, 0 errors**).

### 2.2 Independent From-Scratch GAP Verification of 3 Track Q3 Families (Exact 1-to-1 Bijection)
Directly from CARAT `qcatalog` lower-dimensional building blocks, all Goursat subdirect products / $C_2$-lifts were enumerated from scratch in GAP and deduplicated with an independent $\mathrm{GL}(7, \mathbb{Q})$ conjugacy checker, then unioned with the corresponding JSON files:

| 7D Family | Split / Engine | Building Blocks (CARAT) | Target `form_dim` | Indep. Count | JSON Count | JSON Unique | Union Count | Verdict |
|---|---|---|---:|---:|---:|---:|---:|---|
| `4-3;3` | Goursat (4+3) | `4-3` (7) $\times$ `3` (5) | 2 | 98 | 98 | 98 | 98 | **EXACT BIJECTION** |
| `5-2;2-1` | Goursat (5+2) | `5-2` (10) $\times$ `2-1` (2) | 2 | 62 | 62 | 62 | 62 | **EXACT BIJECTION** |
| `3;1,1;1,1` | $C_2$-lift (5+2) | `3;1,1` (16) $\times$ $\{\pm I_2\}$ | 7 | 31 | 31 | 31 | 31 | **EXACT BIJECTION** |

### 2.3 Analytic Verification of the 3 Pure-$1^k$ Track Q3 Families
A subgroup $G \le \prod_{i=1}^b \{\pm I_{d_i}\} \cong C_2^b$ belongs to a pure-$1^k$ family with block dimensions $(d_1, \dots, d_b)$ iff its invariant symmetric form space has no cross-block forms, which holds iff the coordinate characters $\chi_1, \dots, \chi_b : G \to \{\pm 1\}$ are **pairwise distinct**. Equivalence in $\mathrm{GL}(7, \mathbb{Q})$ is induced by permuting blocks of equal dimension.

1. **`1,1,1,1,1;1,1`** ($d = (5, 2)$, `form_dim` $= \binom{6}{2}+\binom{3}{2} = 18$, $G \le C_2^2$, $\chi_1 \neq \chi_2$):
   - Excludes trivial $\{1\}$ and diagonal $\langle (-I_5, -I_2)\rangle$ (both have $\chi_1 = \chi_2$, `form_dim = 28`).
   - Remaining subgroups: $C_2^2$ (order 4; non-id traces $\{-7,-3,3\}$), $\langle(-I_5, I_2)\rangle$ (order 2; trace $\{-3\}$), $\langle(I_5, -I_2)\rangle$ (order 2; trace $\{3\}$). Since $5 \neq 2$, all 3 have distinct trace multisets $\implies$ **exact count = 3** (matches JSON verbatim).
2. **`1,1,1,1;1,1,1`** ($d = (4, 3)$, `form_dim` $= \binom{5}{2}+\binom{4}{2} = 16$, $G \le C_2^2$, $\chi_1 \neq \chi_2$):
   - Remaining subgroups: $C_2^2$ (order 4; non-id traces $\{-7,-1,1\}$), $\langle(-I_4, I_3)\rangle$ (order 2; trace $\{-1\}$), $\langle(I_4, -I_3)\rangle$ (order 2; trace $\{1\}$). Since $4 \neq 3$, all 3 are distinct $\implies$ **exact count = 3** (matches JSON verbatim).
3. **`1,1,1;1,1;1,1`** ($d = (3, 2, 2)$, `form_dim` $= \binom{4}{2}+\binom{3}{2}+\binom{3}{2} = 12$, $G \le C_2^3$, $\chi_1, \chi_2, \chi_3$ pairwise distinct):
   - Requires $|G| \ge 4$, so $G = C_2^3$ (order 8) or $G \cong C_2^2$ (kernel of one nonzero linear relation $a_1\chi_1 + a_2\chi_2 + a_3\chi_3 = 0$ in $\mathbb{F}_2^3$).
   - Order 8: $C_2^3$ (**1 class**, non-id traces $\{-7,-3,-3,-1,1,3,3\}$).
   - Order 4 (7 nonzero relations in $\mathbb{F}_2^3$):
     - 3 weight-2 relations ($\chi_i = \chi_j$): excluded (violate distinctness).
     - $\chi_1 = 0$: **1 class**, non-id traces $\{-1, 3, 3\}$.
     - $\chi_2 = 0$ and $\chi_3 = 0$: $\mathrm{GL}(7, \mathbb{Q})$-conjugate by swapping the two 2D blocks $\implies$ **1 class**, non-id traces $\{-3, 1, 3\}$.
     - $\chi_1 + \chi_2 + \chi_3 = 0$: **1 class**, non-id traces $\{-3, -3, -1\}$.
   - Total: $1 + 3 = \mathbf{4}$ $\mathbb{Q}$-classes, all with distinct trace multisets (matches JSON verbatim).

### 2.4 Bravais Group Cross-Check (`bravais_7d_complete.json`)
Across all 43 `reducible_no_1` families, `bravais_7d_complete.json` contains **343 Bravais lattices** ($\mathbb{Z}$-classes). Independent GAP deduplication and containment testing established:
- The 343 Bravais lattices collapse to **89 distinct Bravais $\mathbb{Q}$-classes** across the 43 families.
- Every family satisfies `qclasses_7d >= bravais_qclasses_in_family >= 1` (**0 bound failures**).
  *(In the 3 families where `qclasses_7d < Z-classes` — `1,1,1,1;1,1,1` [3 vs 4 Z-classes], `1,1,1;1,1;1,1` [4 vs 20 Z-classes], and `2-1,2-1;1,1,1` [4 vs 9 Z-classes] — each family has only **1** Bravais $\mathbb{Q}$-class splitting into multiple centered $\mathbb{Z}$-classes.)*
- **89/89 Bravais $\mathbb{Q}$-classes** are explicitly contained (verified up to $\mathrm{GL}(7, \mathbb{Q})$-conjugacy) in `data/qclasses_7d/no1_families/*.json` (**0 missing**).
