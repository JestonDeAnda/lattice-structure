# Independent Audit Report: Stage 0 Arithmetic Crystal Class Engines (`arith_core.py`, `arith_stage0.py`, `stage0_1d_6d.json`)

**Verdict: PASS** *(mathematically airtight and empirically verified; three non-blocking hardening/performance notes documented in Section 4)*

## Scope
- `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/arith_core.py`
- `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/arith_stage0.py`
- `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/data/arith_7d/stage0_1d_6d.json`
- Supporting CARAT C sources (`qtoz.c`, `q2z.c`, `get_groups.c`, `ZZ_cen_fun.c`, `normalisator.c`, `put_bravais.c`, `put_mat.c`) and `scripts/bravais_core.py`

---

## 1. Mathematical Soundness Audit — Engine A (`CountArithForBravais` & `arith_core.py`)

### 1.1 Exact Disjoint Partition by Bravais Group & Normalizer Orbit Reduction
Let $G \le \mathrm{GL}(n, \mathbb{Z})$ be finite (column-vector convention), $\mathcal{F}(G) = \{F \in \mathrm{Sym}_n(\mathbb{R}) : g^T F g = F \ \forall g \in G\}$, and $B(G) = \operatorname{Aut}_{\mathrm{GL}(n,\mathbb{Z})}(\mathcal{F}(G)) = \{h \in \mathrm{GL}(n,\mathbb{Z}) : h^T F h = F \ \forall F \in \mathcal{F}(G)\}$.

1. **Disjoint partition by Bravais type:** Averaging $I_n$ over $G$ produces a positive definite form $F_0 \in \mathcal{F}(G)$, so $B(G) \le \operatorname{Aut}_{\mathrm{GL}(n,\mathbb{Z})}(F_0)$ is finite, $G \le B(G)$, and $\mathcal{F}(B(G)) = \mathcal{F}(G)$ (whence $B(B(G)) = B(G)$). For any $X \in \mathrm{GL}(n, \mathbb{Z})$, $\mathcal{F}(X G X^{-1}) = X^{-T}\mathcal{F}(G)X^{-1}$, giving equivariance $B(X G X^{-1}) = X B(G) X^{-1}$. Hence the $\mathrm{GL}(n,\mathbb{Z})$-conjugacy class of $G$ uniquely determines the Bravais type $[B(G)]_{\mathrm{GL}(n,\mathbb{Z})}$, partitioning all arithmetic crystal classes disjointly across Bravais types.
2. **Form-space dimension criterion:** Fix a Bravais group representative $B = B(B)$ and any subgroup $G \le B$. Then $\mathcal{F}(B) \subseteq \mathcal{F}(G)$ as finite-dimensional real vector spaces, so $\dim \mathcal{F}(G) \ge \dim \mathcal{F}(B)$ with equality iff $\mathcal{F}(G) = \mathcal{F}(B)$ iff $B(G) = \operatorname{Aut}_{\mathrm{GL}(n,\mathbb{Z})}(\mathcal{F}(B)) = B$.
   - In `CountArithForBravais` (lines 82–89), because every finite real representation is self-dual ($\mathrm{Tr}(g^{-T}) = \mathrm{Tr}(g)$), the character of $\mathrm{Sym}^2(V^*)$ is $\frac{1}{2}(\mathrm{Tr}(g)^2 + \mathrm{Tr}(g^2))$, constant on $S$-conjugacy classes. Thus `s_sum = 2 * Size(S) * fdim_B` checks $\dim \mathcal{F}(S) = \dim \mathcal{F}(B)$ exactly using GAP arbitrary-precision integers.
3. **Normalizer orbit equivalence on `ConjugacyClassesSubgroups(B)`:** Suppose $G_1, G_2 \le B$ satisfy $B(G_1) = B(G_2) = B$. If $X G_1 X^{-1} = G_2$ for $X \in \mathrm{GL}(n,\mathbb{Z})$, equivariance forces $X B X^{-1} = X B(G_1) X^{-1} = B(G_2) = B$, so $X \in N = N_{\mathrm{GL}(n,\mathbb{Z})}(B)$. Because $B \trianglelefteq N$, $N$ acts on $B$-conjugacy classes of subgroups of $B$ preserving $\{[S]_B : B(S) = B\}$ via the finite image $\bar{N} = \operatorname{im}(N \to \operatorname{Aut}(B))$, and $[G_1]_B, [G_2]_B$ lie in the same $\bar{N}$-orbit iff $\exists A \in N, b \in B$ with $A G_1 A^{-1} = b G_2 b^{-1} \iff (b^{-1}A) G_1 (b^{-1}A)^{-1} = G_2 \iff G_1 \sim_{\mathrm{GL}(n,\mathbb{Z})} G_2$.
   - Verified in CARAT `normalisator.c` (lines 55–104) that `Normalizer -b` outputs generators `N_gens` which together with $B$ generate $N_{\mathrm{GL}(n,\mathbb{Z})}(B)$. Since $B \trianglelefteq N$ acts trivially on $B$-conjugacy classes, any $A \in \langle B, N_{\text{gens}} \rangle$ factors as $b \cdot w$ ($b \in B$, $w \in \langle N_{\text{gens}} \rangle$), so `norm_auts` (containing the automorphisms induced by `N_gens` and their inverses `aut_inv`) generates the exact orbit relation.
   - `CountArithForBravais` (lines 50–62) explicitly verifies unimodularity (`DeterminantMat(A) in [1, -1]`), normalization of $B$ (`A * p_mats[j] * A^-1 in B` for all generators of finite $B$, guaranteeing a bijection), and homomorphism construction (`GroupHomomorphismByImages <> fail`).
4. **Triclinic shortcut (lines 39–41, 236–237):** $\dim \mathcal{F}(B) = d(d+1)/2 \iff \mathcal{F}(B) = \mathrm{Sym}_d(\mathbb{R})$. Testing $F = E_{ii}$ and $E_{ij} + E_{ji}$ forces $B \le \{\pm I_d\}$, so $|B| = 2$ uniquely identifies $B = \{\pm I_d\}$ with exactly 2 arithmetic classes ($\{I_d\}$ and $\{\pm I_d\}$).

### 1.2 `is_abelian_distinct_element_traces` (lines 158–196) — Airtight
- **Proof of zero false positives:** For a finite subgroup $B = \langle \text{gens} \rangle \le \mathrm{GL}(d, \mathbb{Z})$, right-multiplication by any $g \in \text{gens}$ is injective on any finite subset of $\mathrm{GL}(d,\mathbb{Z})$; hence if BFS closure from $I_d$ terminates with $|\text{seen}| \le \text{max\_order}$, `seen` is closed under inverses and equals $B$ exactly (using arbitrary-precision Python ints). If the map $M \mapsto (\mathrm{Tr}(M), \mathrm{Tr}(M^2))$ is injective on $B$, then for any $A \in N_{\mathrm{GL}(d,\mathbb{Z})}(B)$ and $g \in B$, $g' = A g A^{-1} \in B$ satisfies $(\mathrm{Tr}(g'), \mathrm{Tr}((g')^2)) = (\mathrm{Tr}(g), \mathrm{Tr}(g^2))$, forcing $g' = g$. Therefore $N_{\mathrm{GL}(d,\mathbb{Z})}(B) = C_{\mathrm{GL}(d,\mathbb{Z})}(B)$ and $\bar{N} = \{1\}$ provably.
- **Empirical check:** Across all 9 Bravais groups in dim 1–5 triggering this shortcut, CARAT `Normalizer -b` + GAP verified that every normalizer generator centralizes $B$ (`TRIV=true`).

### 1.3 `irred_prime_filter` and `fdim == 1 => N_{GL(d,Z)}(B) = B` (lines 79–81, 239–243) — Exact
1. **Proof that $p \mid |S|$ for odd prime $d = p$ (in particular $p = 7$) whenever $\dim \mathcal{F}(S) = 1$:**
   - First, $\dim \mathcal{F}(S) = 1 \implies S$ is $\mathbb{Q}$-irreducible: any nontrivial $\mathbb{Q}$-splitting $\mathbb{Q}^p = V_1 \oplus V_2$ admits independent $S$-invariant positive definite forms $F_1 \oplus 0$ and $0 \oplus F_2$, forcing $\dim \mathcal{F}(S) \ge 2$.
   - Second, over $\mathbb{C}$, a $\mathbb{Q}$-irreducible representation decomposes into Galois-conjugate irreducible summands with uniform Schur index $m = m_{\mathbb{Q}}(\chi)$:
     $$p = \dim_{\mathbb{Q}} V = m \cdot [\mathbb{Q}(\chi) : \mathbb{Q}] \cdot \dim_{\mathbb{C}} W.$$
     Since $p$ is prime, exactly one factor equals $p$ and the others equal $1$:
     - $m = p, \dim_{\mathbb{C}} W = 1$ is impossible because every 1D character is realized over $\mathbb{Q}(\chi)$ ($m = 1$).
     - $[\mathbb{Q}(\chi) : \mathbb{Q}] = p, \dim_{\mathbb{C}} W = 1$ is impossible because the image of a 1D character $\chi: S \to \mathbb{C}^\times$ is cyclic of some order $e$, so $\mathbb{Q}(\chi) = \mathbb{Q}(\zeta_e)$ has degree $\varphi(e) \in \{1\} \cup 2\mathbb{Z}_{>0}$, never an odd prime $p$.
     - Hence $\dim_{\mathbb{C}} W = p$ ($m = 1$, $[\mathbb{Q}(\chi):\mathbb{Q}] = 1$): $V$ is absolutely irreducible of degree $p$. By Frobenius/Schur's theorem, $\dim_{\mathbb{C}} W \mid |S|$, so **$p \mid |S|$** (indeed $p \mid [S : Z(S)]$).
2. **Proof that $N_{\mathrm{GL}(d,\mathbb{Z})}(B) = B$ for every Bravais group $B$ with $\dim \mathcal{F}(B) = 1$ (valid in all dimensions $d \ge 1$):**
   - Let $\mathcal{F}(B) = \mathbb{R} F_0$ with $F_0 \succ 0$. For any $A \in N_{\mathrm{GL}(d,\mathbb{Z})}(B)$ and $g \in B$, writing $A g = g' A$ ($g' \in B$) gives $g^T (A^T F_0 A) g = A^T ((g')^T F_0 g') A = A^T F_0 A$, so $A^T F_0 A = \lambda F_0$ for some $\lambda \in \mathbb{R}$. Since $F_0 \succ 0$ and $A$ is invertible, $A^T F_0 A \succ 0 \implies \lambda > 0$. Taking determinants yields $\lambda^d \det(F_0) = \det(A)^2 \det(F_0) = \det(F_0) \implies \lambda^d = 1 \implies \lambda = 1$. Thus $A^T F_0 A = F_0$, so $A \in \operatorname{Aut}_{\mathrm{GL}(d,\mathbb{Z})}(\mathcal{F}(B)) = B$.
3. **Empirical verification:**
   - Odd-prime dims 3 (`3`: 3 Bravais groups) & 5 (`5-1`: 3 groups, `5-2`: 4 groups): `irred_prime_filter=0` and `irred_prime_filter=dim` returned 100% identical `(arith, mccs)` counts on all 10 groups (`5,5,5` in 3D; `13,13,13,10,10,10,10` in 5D), and `Normalizer -b` confirmed $N_{\mathrm{GL}(d,\mathbb{Z})}(B) \le B$ on all 10.
   - All 7 dim-7 irreducible maximal Bravais groups ($\mathbb{Z}^7, D_7, D_7^*, A_7^*, A_7, E_7, E_7^*$ from `data/stage1_7d_irred/irred_7d.json`): CARAT `Normalizer -b` + GAP verified every returned normalizer generator lies inside $B$ (`IN_B=true` on 7/7).

### 1.4 Bucket Key & BFS Orbit Logic (lines 93–149) — Exact
- For any $A \in N_{\mathrm{GL}(d,\mathbb{Z})}(B)$ inducing $\mathrm{aut} \in \operatorname{Aut}(P)$ and $S' = \mathrm{aut}(S)$:
  - $\mathrm{aut}: S \xrightarrow{\sim} S'$ preserves $|S|$, $|[S,S]|$, $|Z(S)|$, and induces a bijection on conjugacy classes preserving $|c|$ and $\operatorname{ord}(r)$.
  - Any representative $r'$ of $\mathrm{aut}(c)$ has matrix $m' = C m C^{-1}$ for $C = \mathrm{iso}^{-1}(s')A \in \mathrm{GL}(d,\mathbb{Z})$, preserving $\mathrm{Tr}(m)$, $\mathrm{Tr}(m^2)$, and $\det(m)$.
  - Hence the sorted multiset `pts`, hash `h1`, and string `key` are strictly invariant under $\mathrm{aut}$, so no true orbit edge can cross buckets or fail the `good[lst[j]][3] = good[lst[u]][3]` filter.
- Verified in GAP 4.16.1 that negative `h1` values (introducing `-` into `key`) are valid dynamic record component names `buckets.(key)`.
- Because `norm_auts` is closed under inversion (`aut` and `aut_inv`), the BFS graph on disjoint `ConjugacyClassesSubgroups(P)` classes (tested via exact membership `S_img in good[lst[j]][1]`) is strictly undirected, so connected components equal exact $\bar{N}$-orbits.
- Verified `parse_normalizer_output` and `parse_carat_matrix` against CARAT `put_bravais.c` / `put_mat.c`: header ordering (`g`, `f`, `z`, `n`, `c`), `%` comment stripping, and all matrix encodings (`d0`, `d1`, `x0`, `r`, `r x c`) match exactly.

---

## 2. Mathematical & Parsing Soundness Audit — Engine B (`run_engine_b_qtoz` with `QtoZ -a -q`)

### 2.1 CARAT Source Verification
Direct inspection of CARAT's implementation confirms exact equivalence between `QtoZ -a -q` header summation and full `QtoZ -q`:
- `tools/carat/functions/ZZ/get_groups.c` (lines 34–37): full `QtoZ -q` (`ADFLAG = 0`) sets `number[0] = sum_{i=0}^{ad_no-1} ADGROUPS[i]->zentr_no`, expanding each centering into one Z-class block via `put_bravais`.
- `tools/carat/functions/ZZ/q2z.c` (lines 620–624, 1092–1095) and `ZZ_cen_fun.c` (lines 545–551): `QtoZ -a -q` (`ADFLAG = 1`) returns `ADGROUPS[0..ad_no-1]` directly with `ADGROUPS[i]->zentr_no = tree->node_count >= 1` (the root node is always present, representing the trivial identity centering; the scalar shortcut explicitly sets `zentr_no = 1`).
- `tools/carat/functions/Getput/put_bravais.c` (lines 138–152): every block begins with `#g%d ` and emits `z%d ` whenever `zentr_no != 0`.
- `arith_core.py` (lines 306–313): regex `^#g\d+[^\n%]*` strips comments (preventing false matches on `% ... zclass`) and sums `z(\d+)` over all blocks.
- The triclinic shortcut (`order <= 2 and fdim == dim*(dim+1)//2 -> 1`, lines 292–295) is exact (scalar subgroups $\{I_d\}, \{\pm I_d\}$ each form a single Z-class) and also safely bypasses a latent out-of-bounds read in CARAT `q2z.c:605` (`array.SZ[1][1]`) for `dim == 1`.

### 2.2 Exhaustive & Sampled `QtoZ -a -q` vs Full `QtoZ -q` Verification
| Dataset | Q-classes Checked | Multi-AD (`ad_no > 1`) | `z1` Blocks | Missing-`z` Blocks | Max `z` | Mismatches |
|---|---:|---:|---:|---:|---:|---:|
| **dim 1–4 (exhaustive)** | **271 / 271** (`2, 10, 32, 227`) | 120 | 283 | 0 | 20 | **0** |
| **dim 5–6 (12-family sample)** | **93 / 93** | 72 | 264 | 0 | 60 | **0** |

The dim 1–4 totals from both `QtoZ -a -q` and `QtoZ -q` match `2, 13, 73, 710` identically. The dim 5–6 sample covered `5-1`, `5-2`, `4-1;1`, `3;2-2`, `2-2;2-1;1`, `1;1;1;1;1`, `6-1`, `6-2`, `3;3`, `3,3`, `2-2;2-2;2-2`, and `4-1;2-2`.

Additionally verified that `arith_stage0.py`'s QCAT filename filter `("min.", "max.", "group.", "grp.")` matches all `2, 10, 32, 227, 955, 7103` Q-classes across `dim1..dim6` (exact OEIS A004028 counts) with 0 missed or spurious files.

---

## 3. Empirical Independent Verification

### 3.1 Verification of `data/arith_7d/stage0_1d_6d.json`
| Dim | Families | Bravais (A004029) | Engine A OK | Engine B OK | Overlap Fams | Overlap Mismatches | Sum of `by_family` | Expected (A004027) | Match |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 1 | 1 | 1 | 1 | 1 | 1 | 0 | **2** | 2 | EXACT |
| 2 | 4 | 5 | 4 | 4 | 4 | 0 | **13** | 13 | EXACT |
| 3 | 6 | 14 | 6 | 6 | 6 | 0 | **73** | 73 | EXACT |
| 4 | 23 | 64 | 23 | 23 | 23 | 0 | **710** | 710 | EXACT |
| 5 | 32 | 189 | 32 | 24 | 24 | 0 | **6,079** | 6,079 | EXACT |
| 6 | 91 | 841 | 85 | 48 | 42 | 0 | **85,308** | 85,308 | EXACT |
| **Total** | **157** | **1,114** | **151** | **106** | **100** | **0** | — | — | **100% PASS** |

### 3.2 Independent Re-Run: Engine A & Engine B on dim 1–4
Re-executed both engines from scratch across all 34 families (84 Bravais groups, 271 Q-classes) in dim 1–4:
- **dim 1:** Engine A = Engine B = `stage0_1d_6d.json` = **2** (1.0s)
- **dim 2:** Engine A = Engine B = `stage0_1d_6d.json` = **13** (2.7s)
- **dim 3:** Engine A = Engine B = `stage0_1d_6d.json` = **73** (6.0s)
- **dim 4:** Engine A = Engine B = `stage0_1d_6d.json` = **710** (22.7s)
- **0 family-level mismatches** between Engine A, Engine B, and `stage0_1d_6d.json`.

### 3.3 Independent Dim-6 Family Spot-Checks
| Dim-6 Family | Bravais Groups | Engine A | Engine B (`QtoZ -a -q`) | `stage0_1d_6d.json` | Status |
|---|---:|---:|---:|---:|---|
| `6-1` | 6 | **516** (72.5s) | **516** (68.8s) | 516 | **EXACT MATCH (A == B)** |
| `3;3` | 19 | **806** (47.2s) | **806** (4.1s) | 806 | **EXACT MATCH (A == B)** |
| `6-2` | 5 | **334** (24.4s) | **334** (101.3s) | 334 | **EXACT MATCH (A == B)** |
| `4-3;2-2` | 2 | **236** (7.9s) | **236** (2.9s) | 236 | **EXACT MATCH (A == B)** |
| `2-2;2-2;2-2` | 18 | *(timeout >180s on #0, $D_{12}^3$)* | **1379** (56.8s) | 1379 | **EXACT MATCH (Engine B)** |

*(Note: `2-2;2-2;2-2` is one of the 6 dim-6 families whose large-order direct-product Bravais group times out in Engine A and is cleanly resolved by Engine B in Stage 0.)*

---

## 4. Non-Blocking Findings & Recommendations

1. **Redundant inner automorphisms in `CountArithForBravais` (performance optimization):**
   In `arith_core.py:49-70`, CARAT `Normalizer -b` frequently outputs elements $A \in B \setminus Z(B)$ as normalizer generators (observed on all 10 dim-3/5 irreducible groups and all 7 dim-7 irreducible groups). Because $A \in B$ induces an *inner* automorphism of $B$ (which fixes every $B$-conjugacy class), adding `if A in B then continue; fi;` before building `aut` avoids useless BFS work and automatically hits the `Length(norm_auts) = 0` fast path for all `fdim = 1` Bravais groups (even in composite dimensions like dim 6). Similarly, adding `break;` after matching `S_img in good[lst[j]][1]` (line 141) avoids scanning remaining bucket entries since conjugacy classes are disjoint.
2. **Defensive precondition guard on `irred_prime_filter`:**
   In `run_engine_a_single_bravais` (line 240) and `CountArithForBravais` (line 79), `irred_prime_filter > 0` assumes `fdim == 1` and `irred_prime_filter == dim` is an **odd prime** (for even prime $d = 2$, $C_3 \le \mathrm{GL}(2,\mathbb{Z})$ has $\dim \mathcal{F}(C_3) = 1$ yet $2 \nmid 3$). All current callers (`arith_7d_zone1_irred.py` with `dim=7, fdim=1`; `arith_stage0.py` with default `0`) satisfy this precondition; adding an explicit assertion prevents accidental misuse.
3. **Minor docstring discrepancy in `is_abelian_distinct_element_traces` (line 161):**
   The docstring mentions `(trace(g), trace(g^2), det_sign)`, whereas line 192 checks `(tr1, tr2)`. Omitting `det_sign` makes the sufficient condition strictly stronger (zero soundness impact); updating the docstring keeps documentation aligned with the implementation.
