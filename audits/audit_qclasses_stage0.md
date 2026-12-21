# Independent Audit Report: Stage 0 Reducible Q-Class Enumeration (`qclasses_lib.g` & `qclasses_stage0.py`)

**Verdict: PASS** *(mathematically exact; two non-blocking software/performance notes documented below)*

## Scope
- `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/qclasses_lib.g`
- `/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts/qclasses_stage0.py`

---

## 1. Mathematical Soundness Audit (`qclasses_lib.g`)

### 1.1 `FormDimAndSig(G)` & `FormDimFast(G)`
- **Exact.** For a finite subgroup $G \le \mathrm{GL}(n, \mathbb{Q})$, the representation $V = \mathbb{Q}^n$ is real/self-dual ($\chi_{V^*}(g) = \mathrm{Tr}(g^{-1}) = \mathrm{Tr}(g)$), so the character of $\mathrm{Sym}^2(V^*)$ is $\frac{1}{2}(\mathrm{Tr}(g)^2 + \mathrm{Tr}(g^2))$. Summing over conjugacy classes $c \in \mathrm{Cl}(P)$ via the isomorphism `iso: G -> P` gives
  $$\mathrm{FormDim}(G) = \frac{1}{2|P|} \sum_{c \in \mathrm{Cl}(P)} |c|\left(\mathrm{Tr}(r_c)^2 + \mathrm{Tr}(r_c^2)\right).$$
- The sorted multiset `pts` of `[|c|, ord(r), tr(m), tr(m^2), tr(m^3), det(m)]` is a $\mathrm{GL}(n, \mathbb{Q})$-conjugacy invariant, and the bucket hash `(h1, h2)` in `DedupQClasses` is deterministic with exact equality check `lst[i][1] = sig` before invoking `AreQEquivCached`.

### 1.2 `ExtractElemAb2Chars(G)` & `ElemAb2AreQEquiv(G1, G2, n)`
- **Exact.** For $G \cong C_2^r$ ($r \ge 1$; trivial group $|P|=1$ is handled at line 149), $G$ is simultaneously diagonalizable over $\mathbb{Q}$ with eigenvalues $\pm 1$.
- `els` enumerates all $2^r$ elements $\prod_{i=1}^r g_i^{b_{i-1}}$ in binary mask order, and the Walsh-Hadamard transform computes exact character multiplicities $m(\psi_\varepsilon) = \frac{1}{2^r}\sum_{g \in G} \mathrm{Tr}(g) \psi_\varepsilon(g)$.
- Two faithful representations of $C_2^r$ in $\mathrm{GL}(n, \mathbb{Q})$ are $\mathrm{GL}(n, \mathbb{Q})$-conjugate iff there exists $A \in \mathrm{GL}(r, 2)$ mapping the character multiset `cols1` bijectively to `cols2` preserving multiplicities. Because $G_1$ is faithful, `u1` spans $\mathbb{F}_2^r$, so `cur_basis` has full rank $r$. `Backtrack` exhaustively searches all linearly independent ordered $r$-tuples in `u2` with matching multiplicities and verifies the induced linear map on all of `u1`.

### 1.3 `AreQEquivCached(rec1, rec2, n)` & `BacktrackIso`
- **Exact.** By Maschke's theorem and Noether-Deuring (characteristic 0), two finite subgroups $G_1, G_2 \le \mathrm{GL}(n, \mathbb{Q})$ are $\mathrm{GL}(n, \mathbb{Q})$-conjugate iff there exists a group isomorphism $\psi: G_1 \to G_2$ with $\mathrm{Tr}(\psi(g)) = \mathrm{Tr}(g)$ for all $g \in G_1$ (equivalently, on all conjugacy class representatives `reps1`).
- **Proof that conjugacy-class symmetry breaking on generator 1 is exact:**
  Suppose $\psi: P_1 \to P_2$ is any trace-preserving isomorphism, and let $y_1 = \psi(g_1)$ lie in conjugacy class $c_2 \in \mathrm{ccs2}$ with representative $r_2 = \mathrm{Representative}(c_2)$. Pick $z \in P_2$ such that $z y_1 z^{-1} = r_2$, and set $\psi' = \mathrm{inn}_z \circ \psi$. Then:
  1. $\psi': P_1 \to P_2$ is still a group isomorphism;
  2. $\psi'(g_1) = r_2$;
  3. For every $x \in P_1$, $\mathrm{iso}_2^{-1}(\psi'(x)) = \mathrm{iso}_2^{-1}(z)\,\mathrm{iso}_2^{-1}(\psi(x))\,\mathrm{iso}_2^{-1}(z)^{-1}$, so $\mathrm{Tr}(\mathrm{iso}_2^{-1}(\psi'(x))) = \mathrm{Tr}(\mathrm{iso}_2^{-1}(\psi(x))) = \mathrm{Tr}(\mathrm{iso}_1^{-1}(x))$.
  Hence restricting `cands[1]` to conjugacy class representatives of $P_2$ never misses a valid trace-preserving isomorphism.
- **Pruning invariants verified:** For any trace-preserving isomorphism $\psi'$, all pruning checks are necessary conditions:
  - `Order(x_i) = Order(g_i)`, `Size(ConjugacyClass(P2, x_i)) = Size(ConjugacyClass(P1, g_i))`, `Trace(M_i) = Trace(N_i)`, `Trace(M_i^2) = Trace(N_i^2)`;
  - pairwise commutation, pairwise product order `Order(x_j * x_pos)`, pairwise product trace `Trace(M_j * M_pos)`, and partial subgroup order `Size(Subgroup(P2, new_p)) = Size(Subgroup(P1, mgen1{[1..pos]}))`.
- **Leaf check verified:** `GroupHomomorphismByImages(P1, P2, mgen1, chosen_p)` verifies all group relations (unlike `NC`), `Size(Image(hmap)) = Size(P2)` with `Size(P1) = Size(P2)` guarantees bijectivity, and the trace loop over `reps1` guarantees exact trace preservation.

### 1.4 `LiftOneBlock(G, d, k)`
- **Exact.** Every finite subgroup $H \le \{\pm I_k\} \times G$ projecting onto $G$ is either the direct product $C_2 \times G$ (where $(-I_k, I_d)$ kills all cross-forms in $V_1^* \otimes V_2^*$, so $\mathrm{FormDim}(H) = \mathrm{FormDim}(G) + k(k+1)/2$ unconditionally) or a graph $\{(\chi(g)I_k, g) : g \in G\}$ for a character $\chi: G \to \{+1, -1\}$ (including trivial $\chi \equiv +1$).
- Since $V_1^* \otimes V_2^*$ has character $k \chi(g) \mathrm{Tr}(g)$ and $k \ge 1$, $\dim(V_1^* \otimes V_2^*)^H = 0 \iff \langle \chi_G, \chi \rangle_G = 0 \iff \sum_{c \in \mathrm{Cl}(P)} |c|\,\mathrm{Tr}(r_c)\,\chi(r_c) = 0$.
- `D := ClosureGroup(DerivedSubgroup(P), List(GeneratorsOfGroup(P), g -> g^2))` equals $[P,P]P^2$ because in the abelianization $P/[P,P]$, squares of generators generate the subgroup of all squares. Thus $Q_2 = P/D$ is the exact maximal elementary abelian 2-quotient of $P$, and iterating `mask in [0..2^r-1]` covers all $2^r$ characters including $\chi \equiv +1$ (`mask = 0`).

### 1.5 `PrepGoursat` & `GoursatSubdirectBatch`
- **Goursat's Lemma & `RightTransversal(auts, inn)` — Exact.**
  **Proof:** Let $\phi: Q_1 \xrightarrow{\sim} Q_2$ be fixed, and suppose $a_1, a_2 \in \mathrm{Aut}(Q_2)$ lie in the same coset of $\mathrm{Inn}(Q_2) \trianglelefteq \mathrm{Aut}(Q_2)$. Then $a_2 = \mathrm{inn}_{\bar{h}} \circ a_1$ (or $a_1 \circ \mathrm{inn}_{\bar{h}}$ in right-action order) for some $\bar{h} \in Q_2 = P_2/N_2$. Since $\mathrm{hom}_2: P_2 \to Q_2$ is surjective, choose $h \in P_2$ with $\mathrm{hom}_2(h) = \bar{h}$. Conjugating the fiber product $H(N_1, N_2, a_1 \circ \phi)$ by $(1, h^{\pm 1}) \in G_1 \times G_2 \le \mathrm{GL}(d_1+d_2, \mathbb{Q})$ sends $(g_1, g_2) \mapsto (g_1, h^{\pm 1} g_2 h^{\mp 1})$, which maps $\mathrm{hom}_2(g_2)$ by $\mathrm{inn}_{\bar{h}}$, yielding $H(N_1, N_2, a_2 \circ \phi)$ identically. Therefore `RightTransversal(auts, inn)` covers every $\mathrm{GL}(d_1+d_2, \mathbb{Q})$-conjugacy class of Goursat fiber products.
- **Generator set `H_gens` — Exact.** Combining $\{(1, y) : y \in \mathrm{SmallGeneratingSet}(N_2)\}$ with $\{(x, \mathrm{pre}_y) : x \in \mathrm{SmallGeneratingSet}(P_1)\}$ generates the full fiber product $H$, since any $(u, v) \in H$ differs from a word in the second set with first coordinate $u$ by an element of $\{1\} \times N_2$.
- **Fiber-trace orthogonality formula — Exact.** Grouping $\sum_{(g_1, g_2) \in H} \mathrm{Tr}(g_1)\mathrm{Tr}(g_2)$ by $q = \mathrm{hom}_1(g_1) \in Q_1$ gives $\sum_{q \in Q_1} S_1(q)\,S_2(\alpha(q))$, where $S(q) = \sum_{g \in \mathrm{hom}^{-1}(q)} \mathrm{Tr}(g)$ is constant on conjugacy classes of $Q$. For any conjugacy class $c_i$ of $P$ mapping onto $C_j$ of $Q$, surjectivity of $\mathrm{hom}$ ensures uniform fiber size $|c_i|/|C_j|$, so `S_vals[j] := S_vals[j] + (Size(ccs[i]) / q_szs[j]) * tr_c[i]` is exact, and $\sum_j |C_{1,j}| S_1[j] S_2[\mathrm{class}(\alpha(\mathrm{rep}(C_{1,j})))] = 0 \iff \dim(V_1^* \otimes V_2^*)^H = 0 \iff \mathrm{FormDim}(H) = \mathrm{FormDim}(G_1) + \mathrm{FormDim}(G_2)$.

---

## 2. Independent Empirical Verification

### 2.1 Full Stage 0 Regression (`dim 2..5`)
Executed `verify_dim(d)` from `qclasses_stage0.py` for $d \in \{2, 3, 4, 5\}$:

| Dimension | Families | Found | Expected (CARAT) | Mismatches | Errors | Wall Time |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1 | 2 | 2 | 0 | 0 | 1.7s |
| 3 | 4 | 25 | 25 | 0 | 0 | 2.5s |
| 4 | 12 | 145 | 145 | 0 | 0 | 7.0s |
| 5 | 29 | 930 | 930 | 0 | 0 | 26.8s |

All 46 reducible families across dimensions 2–5 match CARAT qcatalog / OEIS A004028 with 0 mismatches and 0 errors.

### 2.2 Direct GAP Spot-Checks on Dim-6 Families (Including Exact Bijection Verification)
Run directly against `/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap` using `qclasses_lib.g`, additionally checking `Length(DedupQClasses(Concatenation(uniq, gt_list), 6)) == Length(gt_list)` to confirm not only equal cardinality but an **exact 1-to-1 $\mathrm{GL}(6, \mathbb{Q})$-equivalence bijection** with CARAT ground truth:

| Dim-6 Family | Engine | Raw Cands | Uniq Found | Ground Truth | Merged (Uniq ∪ GT) | Verdict |
|---|---|---:|---:|---:|---:|---|
| `3;3` | Goursat (3D+3D) | 102 | 60 | 60 | 60 | **EXACT BIJECTION** |
| `4-1;1,1` | `LiftOneBlock` ($k=2$) | 180 | 141 | 141 | 141 | **EXACT BIJECTION** (42.5s) |
| `5-1;1` | `LiftOneBlock` ($k=1$) | 43 | 43 | 43 | 43 | **EXACT BIJECTION** (40.5s) |
| `2-1;2-1;2-1` | Goursat (2D+4D) | 790 (1.0s) | *(timeout in DedupQClasses)* | 113 | — | See Finding #2 |

---

## 3. Non-Blocking Findings & Recommendations

1. **Dead/stale GAP code embedded in `qclasses_stage0.py` (lines 35–493):**
   `GAP_LIB_CODE` (459 lines) is never written or used—`run_family_gap` reads `scripts/qclasses_lib.g` instead. Moreover, `GAP_LIB_CODE` contains outdated function names (`AreQEquivMat`, `GoursatSubdirect`) and invalid GAP syntax (mid-function `local` declarations). **Recommendation:** Delete `GAP_LIB_CODE` from `qclasses_stage0.py` to avoid confusion.
2. **Performance bottleneck in `BacktrackIso` on 2-group-heavy direct products (e.g., dim-6 `2-1;2-1;2-1`):**
   On `2-1;2-1;2-1` (subgroups of $D_8^3$), `GoursatSubdirectBatch` completes in **1.03s** (producing 790 raw candidates), but `DedupQClasses` timed out past 180s inside `AreQEquivCached` / `BacktrackIso` (comparing non-equivalent 2-groups with identical `PowerTraceSig`). In `qclasses_lib.g`:
   - Minor: `Size(ConjugacyClass(P1, mgen1[i]))` is recomputed inside the `for c2 in ccs2` loop (lines 186, 200) and can be hoisted out.
   - Major (for 7D scaling on `2-1;2-1;2-1;1`, etc.): adding a stronger cheap invariant to `sig` (e.g., `IdGroup` for $|P| \le 2000$ where not 1024, or centralizer orders / derived subgroup trace signature / character degree multiset) and ordering `mgen1` by smallest candidate set size before backtracking will dramatically prune non-equivalent 2-group pairs.
