# Independent Audit Report — Stage 1 (7D Irreducible Bravais Groups)

**Verdict:** `PASS`

**Audited Artifacts:**
- `scripts/stage1_7d_irred.py`
- `data/stage1_7d_irred/irred_7d.json`
- `docs/stage1_7d_irred.md`
- Cross-checked against primary source `data/gap_imf/imf1to9.grp` (`IMFList[7].matrices`)

---

## 1. Mathematical Completeness Proof Audit

The completeness proof in `docs/stage1_7d_irred.md` (Section 2) was audited step-by-step and confirmed to be mathematically sound:

1. **Schur's Lemma & Double Centralizer Theorem ($E = \mathbb{Q}$):**
   - For any finite $\mathbb{Q}$-irreducible subgroup $G \le \mathrm{GL}(7, \mathbb{Z})$, $E = \operatorname{End}_{\mathbb{Q}[G]}(\mathbb{Q}^7)$ is a finite-dimensional division algebra over $\mathbb{Q}$ with $\dim_{\mathbb{Q}}(E) \mid 7$.
   - Since $p = 7$ is prime, $\dim_{\mathbb{Q}}(E) \in \{1, 7\}$.
   - If $\dim_{\mathbb{Q}}(E) = 7$, then since $[E : Z(E)] = d^2$ divides the squarefree integer $7$, we have $d = 1$ and $E = K$ is a degree-$7$ number field. Viewing $\mathbb{Q}^7$ as a $1$-dimensional $K$-vector space, the centralizer of $K$ in $\operatorname{End}_{\mathbb{Q}}(\mathbb{Q}^7)$ is $K$ itself, so $G \le K^\times$.
   - Every finite subgroup of $K^\times$ is cyclic ($G \cong C_m$), implying $\mathbb{Q}(\zeta_m) \subseteq K$ and $\varphi(m) \mid 7$. Since $\varphi(m)$ is even for all $m \ge 3$ (never odd $> 1$), $\varphi(m) = 1$, forcing $m \in \{1, 2\}$ and $G \le \{\pm I_7\}$, contradicting $\mathbb{Q}$-irreducibility in dimension $7$.
   - Thus $E = \mathbb{Q} I_7$ is forced.

2. **Absolute Irreducibility and $\dim \mathcal{F}(G) = 1$:**
   - Extending scalars gives $\operatorname{End}_{\mathbb{C}[G]}(\mathbb{C}^7) \cong E \otimes_{\mathbb{Q}} \mathbb{C} = \mathbb{C}$, so $G$ is absolutely irreducible.
   - Because $G$ is finite, $F = \sum_{g \in G} g^T g \in \mathcal{F}_{\mathbb{Q}}(G)$ is symmetric positive definite (hence invertible). For any $F' \in \mathcal{F}_{\mathbb{Q}}(G)$, $g^T F g = F$ implies $g^{-1} F^{-1} = F^{-1} g^T$, so $g^{-1}(F^{-1} F') g = F^{-1} g^T F' g = F^{-1} F'$, placing $F^{-1} F' \in E = \mathbb{Q} I_7$. Hence $\dim_{\mathbb{R}} \mathcal{F}(G) = \dim_{\mathbb{Q}} \mathcal{F}_{\mathbb{Q}}(G) = 1$.

3. **Bijection with Irreducible Maximal Finite (i.m.f.) Subgroups:**
   - ($\Rightarrow$) If $G = \mathcal{B}(G)$ and $G \le H \le \mathrm{GL}(7, \mathbb{Z})$ with $H$ finite, then $H$ is $\mathbb{Q}$-irreducible, so $\dim \mathcal{F}(H) = 1$. Since $\mathcal{F}(H) \subseteq \mathcal{F}(G)$ and both have dimension $1$, $\mathcal{F}(H) = \mathcal{F}(G)$, giving $H \le \operatorname{Aut}(\mathcal{F}(H)) = \mathcal{B}(G) = G$.
   - ($\Leftarrow$) If $G$ is i.m.f., then $\mathcal{B}(G) = \operatorname{Aut}(F)$ is finite and irreducible with $G \le \mathcal{B}(G)$, so maximality forces $G = \mathcal{B}(G)$.

4. **Cross-Check Against Plesken & Pohst (1977) and GAP `imf1to9.grp`:**
   - Direct inspection of `data/gap_imf/imf1to9.grp` (lines 724–888) confirms `IMFList[7].matrices` contains **literally 7 $\mathbb{Z}$-classes** (`[07][01]` through `[07][07]`), matching Plesken & Pohst (1977), *Math. Comp.* **31** (138), 536–551:
     - `7-1`: $W(B_7)$ of order $2^7 \cdot 7! = 645{,}120$ ($3$ $\mathbb{Z}$-classes: $\mathbb{Z}^7, D_7, D_7^*$)
     - `7-2`: $W(A_7) \times C_2$ of order $2 \cdot 8! = 80{,}640$ ($2$ Bravais $\mathbb{Z}$-classes: $A_7, A_7^*$; the remaining $2$ $\mathbb{Z}$-classes of this $\mathbb{Q}$-class correspond to $E_7, E_7^*$ with enhanced Bravais closure $W(E_7)$)
     - `7-3`: $W(E_7)$ of order $2{,}903{,}040$ ($2$ $\mathbb{Z}$-classes: $E_7, E_7^*$).

---

## 2. Independent Computational Verification

An independent verification script (SymPy exact arithmetic + direct CARAT binary calls on generators-only inputs, without trusting precomputed fields in `irred_7d.json`) was executed and confirmed all claims:

- **Primary Source Fidelity:** All 7 Gram matrices, `gap_generators`, and transposed `carat_generators` in `data/stage1_7d_irred/irred_7d.json` match `data/gap_imf/imf1to9.grp` entry-for-entry. Stored `carat_bravais_typ` strings parse cleanly in CARAT `Order`.
- **Exact Group, Form, and Lattice Checks:**

| GAP ID | Lattice | $|G|$ | $|\mathcal{B}(G)|$ | $|\operatorname{Aut}(F)|$ | `fdim` | `end_dim` | $\det(F)$ | Min Norm | `#Short` | Dual Partner | Gram Duality ($X^T F_j X = \lambda F_i^{-1}$) |
| :--- | :--- | ---: | ---: | ---: | :---: | :---: | ---: | :---: | :---: | :--- | :--- |
| `[07][01]` | $\mathbb{Z}^7$ | $645{,}120$ | $645{,}120$ | $645{,}120$ | $1$ | $1$ | $1$ | $1$ | $14$ | `[07][01]` (self) | $\lambda = 1$, $\det(X) = -1$ |
| `[07][02]` | $D_7$ | $645{,}120$ | $645{,}120$ | $645{,}120$ | $1$ | $1$ | $4$ | $2$ | $84$ | `[07][03]` ($D_7^*$) | $\lambda = 4$, $\det(X) = -1$ |
| `[07][03]` | $D_7^*$ | $645{,}120$ | $645{,}120$ | $645{,}120$ | $1$ | $1$ | $4{,}096$ | $4$ | $14$ | `[07][02]` ($D_7$) | $\lambda = 4$, $\det(X) = +1$ |
| `[07][04]` | $A_7^*$ | $80{,}640$ | $80{,}640$ | $80{,}640$ | $1$ | $1$ | $262{,}144$ | $7$ | $16$ | `[07][05]` ($A_7$) | $\lambda = 8$, $\det(X) = -1$ |
| `[07][05]` | $A_7$ | $80{,}640$ | $80{,}640$ | $80{,}640$ | $1$ | $1$ | $8$ | $2$ | $56$ | `[07][04]` ($A_7^*$) | $\lambda = 8$, $\det(X) = -1$ |
| `[07][06]` | $E_7$ | $2{,}903{,}040$ | $2{,}903{,}040$ | $2{,}903{,}040$ | $1$ | $1$ | $2$ | $2$ | $126$ | `[07][07]` ($E_7^*$) | $\lambda = 2$, $\det(X) = -1$ |
| `[07][07]` | $E_7^*$ | $2{,}903{,}040$ | $2{,}903{,}040$ | $2{,}903{,}040$ | $1$ | $1$ | $64$ | $3$ | $56$ | `[07][06]` ($E_7$) | $\lambda = 2$, $\det(X) = -1$ |

- **Unimodularity & Form Preservation:** All generators of all 7 groups verified to satisfy $\det(g) \in \{\pm 1\}$ and $g^T F g = F$, with $F = F^T$ positive definite (all 7 leading principal minors $> 0$) and exact $\operatorname{SNF}(F)$ matching `irred_7d.json`.
- **Shortest-Vector Lattice Identification:** Independent CARAT `Shortest -n` counts (`14, 84, 14, 16, 56, 126, 56`) confirm every lattice label ($\mathbb{Z}^7, D_7, D_7^*, A_7^*, A_7, E_7, E_7^*$) matches its Gram matrix.
- **Bravais Closure:** For all 7 groups, `Bravais_grp(G)` returns `fdim = 1`, exact order $|B(G)| = |G|$, and `Z_equiv(G, B(G)) == True`, confirming $\mathcal{B}(G) = \operatorname{Aut}(F) = G$.
- **Pairwise $\mathrm{GL}(7, \mathbb{Z})$-Inequivalence:** CARAT `Z_equiv` verified reflexive on all 7 groups and negative across all $\binom{7}{2} = 21$ distinct pairs.
- **Exact Duality Pairing:** Independently transposing generators and matching via `Z_equiv` yields the exact involution (`1` self-dual + `3` dual pairs). Every stored conjugator $X \in \mathrm{GL}(7, \mathbb{Z})$ was additionally verified to satisfy the direct Gram duality identity $X^T F_j X = \lambda F_i^{-1}$ with exact positive integer scaling factor $\lambda$.

---

## 3. Minor Editorial Notes (Non-Blocking)

1. **`docs/stage1_7d_irred.md` (line 37):** The parenthetical derivation reads `g^{-1} F^{-1} F' g = F^{-1} (g^T)^{-1} g^T F' g = F^{-1} F'`. There is an extraneous `(g^T)^{-1}`: from $g^T F g = F$ one gets $g^{-1} F^{-1} = F^{-1} g^T$, so the middle expression should be `F^{-1} g^T F' g`. The conclusion $g^{-1} F^{-1} F' g = F^{-1} F'$ is correct.
2. **`scripts/stage1_7d_irred.py` (line 298):** The docstring example for `parse_order_output` says `'2^10 * 3^2 * 5^1 * 7^1 = 645120'` instead of `2^11` (the actual computed output in `irred_7d.json` and `docs/stage1_7d_irred.md` is the correct `2^11 * 3^2 * 5^1 * 7^1 = 645120`).

Neither editorial typo affects the validity of the proof, code execution, or verified data. Stage 1 is complete and verified.
