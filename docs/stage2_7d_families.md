# Stage 2: 7-Dimensional Crystal Families — Atom Completeness Proof & Task Manifest

## 1. Crystal Families and Atoms

Following Plesken & Schulz (2000, *Counting crystallographic groups in low dimensions*, Experiment. Math. 9(3):407–411) and CARAT, two finite subgroups $G_1, G_2 \le \mathrm{GL}(n, \mathbb{Q})$ belong to the same **crystal family** ($\mathbb{Q}$-Bravais family) if and only if their Bravais groups $\mathcal{B}(G_1)$ and $\mathcal{B}(G_2)$ are $\mathrm{GL}(n, \mathbb{Q})$-conjugate (equivalently, their spaces of invariant quadratic forms $\mathcal{F}(G_1)$ and $\mathcal{F}(G_2)$ are $\mathrm{GL}(n, \mathbb{Q})$-equivalent).

By Maschke's theorem, the natural representation $\mathbb{Q}^n$ of a finite group $G \le \mathrm{GL}(n, \mathbb{Q})$ decomposes uniquely into $\mathbb{Q}$-isotypic (homogeneous) components:
$$\mathbb{Q}^n = \bigoplus_{i=1}^{r} V_i, \qquad V_i \cong W_i^{\oplus m_i},$$
where each $W_i$ is an irreducible $\mathbb{Q}[G]$-module of dimension $d_i$ with $\sum_{i=1}^r m_i d_i = n$. Because $\mathcal{F}(G) = \bigoplus_{i=1}^r \mathcal{F}(G|_{V_i})$ splits orthogonally across non-isomorphic isotypic components, the crystal family of $G$ is a multiset of **homogeneous crystal families** (written `B_1;B_2;...;B_r` in CARAT notation), and each homogeneous crystal family $B_i$ is determined by an **atom** $a_i$ of dimension $d_i$ repeated $m_i \ge m_{\min}(a_i)$ times (written `a,a,...,a`).

For a homogeneous component $V = W^{\oplus m}$, let $E = \mathrm{End}_{\mathbb{Q}[G]}(W)$ be the endomorphism division algebra over $\mathbb{Q}$, equipped with the positive involution $\tau$ (adjoint with respect to a $G$-invariant positive definite quadratic form). The invariant form space $\mathcal{F}(G|_V)$ is isomorphic to the space of $m \times m$ $\tau$-Hermitian matrices over $E$, whose $\mathbb{Q}$-dimension is determined by Albert's classification of division algebras with positive involution:
- **Type I (Orthogonal / Totally real field $E = K$, $[K:\mathbb{Q}] = k$, $\tau = \mathrm{id}$):** $\dim_{\mathbb{Q}} \mathcal{F} = k \cdot \frac{m(m+1)}{2}$.
- **Type IV (Unitary / CM field $E = L$ with totally real subfield $K$, $[L:K]=2$, $[K:\mathbb{Q}]=k$):** $\dim_{\mathbb{Q}} \mathcal{F} = k \cdot m^2$ (for $E=L$).
- **Type III (Totally definite quaternion algebra over $K$):** $\dim_{\mathbb{Q}} \mathcal{F} = k \cdot m(2m-1)$.

In particular, when $m = 1$, a Type IV or Type III algebra over $K$ has $\dim \mathcal{F} = k$, the same as a Type I overgroup with endomorphism ring $K$ — so it can collapse at $m=1$ and only split off as a distinct ("primed") Bravais atom at multiplicity $m \ge 2$ (as happens in dimension $d=2$ for `2-1'` ($E = \mathbb{Q}(i)$, $m^2 > \frac{m(m+1)}{2}$ for $m \ge 2$) and `2-2'` ($E = \mathbb{Q}(\zeta_3)$, $m^2 > \frac{m(m+1)}{2}$ for $m \ge 2$)). Conversely, when $[K:\mathbb{Q}] \ge 2$ while the minimal absolutely irreducible overgroup has $E = \mathbb{Q}$ ($k=1$), the primed atom already has $\dim \mathcal{F} = k \ge 2 > 1$ at $m=1$ (as happens for `4-1'`, `4-2'`, `4-3'`, `6-2'`, `6-3'`, `6-4'`).

---

## 2. Proof of Atom Completeness in Dimension 7

**Theorem (Atom Completeness for $n = 7$).** *The 24 atoms listed in Section 3 (the 21 CARAT atoms of dimensions $1 \dots 6$ together with `7-1`, `7-2`, `7-3`) form the complete set of atoms occurring in 7-dimensional crystal families. No new primed atoms of dimension $d \le 6$ can appear, and no primed atom of dimension $7$ exists.*

### Proof

We treat atoms of dimension $d \le 6$ and dimension $d = 7$ separately.

#### Part A: No new primed atoms of dimension $d \le 6$
Suppose an atom $a'$ of dimension $d \le 6$ appears in a 7-dimensional crystal family with multiplicity $m \ge 1$, and does not already appear in dimensions $\le 6$. Then $m \cdot d \le 7$, and since any $m = 1$ atom of dimension $d \le 6$ already occurs in dimension $d \le 6$ (hence is already in CARAT's dim 1–6 catalog), $a'$ would have to require multiplicity $m \ge 2$. Thus:
$$2d \le m \cdot d \le 7 \implies d \le 3.$$

1. **Case $d \in \{4, 5, 6\}$:** Since $2d \ge 8 > 7$, no atom of dimension $4, 5,$ or $6$ can appear with multiplicity $m \ge 2$ in dimension $7$. Hence no hidden multiplicity-$m \ge 2$ primed atom of dimension $4, 5,$ or $6$ (such as quaternion-type or CM-type subgroups whose $m=1$ form space matches an unprimed or $m=1$ primed atom) can occur in dimension $7$.
2. **Case $d \in \{1, 2, 3\}$:** Since $2d \le 6 < 7$, every atom of dimension $d \le 3$ that first appears at multiplicity $m = 2$ ALREADY occurs in dimension $2d \le 6$, and is therefore already completely classified in CARAT's catalog for dimensions $1 \dots 6$:
   - $d = 1$: $\mathrm{End}_{\mathbb{Q}[G]}(\mathbb{Q}) = \mathbb{Q}$ always, so only `1` exists.
   - $d = 2$: Completely classified by dimension $2d = 4$: `2-1`, `2-2` ($m \ge 1$) and `2-1'`, `2-2'` ($m \ge 2$).
   - $d = 3$: By the same prime-degree argument as Part B below (with $p = 3$, since $\varphi(k) \neq 3$), every finite $\mathbb{Q}$-irreducible subgroup of $\mathrm{GL}(3, \mathbb{Q})$ has $E = \mathbb{Q}$ (absolutely irreducible), so no primed 3D atom exists at any multiplicity (confirmed in CARAT dim 6, where only `3,3` occurs).

#### Part B: No primed 7D atom exists; completeness of `{7-1, 7-2, 7-3}`
Let $H \le \mathrm{GL}(7, \mathbb{Q})$ be any finite $\mathbb{Q}$-irreducible subgroup, and let $E = \mathrm{End}_{\mathbb{Q}[H]}(\mathbb{Q}^7)$.
1. By Schur's Lemma, $E$ is a finite-dimensional division algebra over $\mathbb{Q}$ acting faithfully on $\mathbb{Q}^7$, so $\dim_{\mathbb{Q}} E \mid 7$.
2. Because $7$ is prime, either $\dim_{\mathbb{Q}} E = 1$ or $\dim_{\mathbb{Q}} E = 7$.
3. Suppose $\dim_{\mathbb{Q}} E = 7$. Since a division algebra has square dimension $[E:Z(E)] = s^2$ over its center $Z(E)$, and $7$ is square-free, we must have $s = 1$, so $E = F$ is a commutative number field of degree $[F:\mathbb{Q}] = 7$.
4. The rational group algebra $\mathbb{Q}[H]$ lies in $\mathrm{End}_F(\mathbb{Q}^7) = F$, so $H$ is a finite subgroup of the multiplicative group $F^\times$. Every finite subgroup of the multiplicative group of a field is cyclic: $H \cong C_k$ for some integer $k \ge 1$.
5. Because $H$ acts irreducibly on $\mathbb{Q}^7$, $\mathbb{Q}[H] = \mathbb{Q}(\zeta_k)$ must span a 7-dimensional simple subalgebra of $F$, forcing $\mathbb{Q}(\zeta_k) = F$ and hence
   $$\varphi(k) = [\mathbb{Q}(\zeta_k) : \mathbb{Q}] = 7.$$
6. However, Euler's totient function $\varphi(k)$ is **even** for all $k \ge 3$, and $\varphi(1) = \varphi(2) = 1$. Thus $\varphi(k) = 7$ has no integer solution — contradiction.

Therefore $\dim_{\mathbb{Q}} E = 1$, i.e., **every finite $\mathbb{Q}$-irreducible subgroup of $\mathrm{GL}(7, \mathbb{Q})$ is automatically absolutely irreducible**, with $E = \mathbb{Q}$ and $\dim_{\mathbb{Q}} \mathcal{F}(H) = 1$. Consequently:
- No primed 7D atom can exist.
- Every irreducible 7D crystal family has a unique $\mathbb{Q}$-class of maximal finite irreducible subgroups of $\mathrm{GL}(7, \mathbb{Q})$ as its Bravais group. By Plesken & Pohst (1977, *On maximal finite irreducible subgroups of $\mathrm{GL}(n, \mathbb{Z})$, II: The seven-dimensional case*, Math. Comp. 31(138):552–573) and GAP's `IMFList[7]`, there are **exactly 3** such $\mathbb{Q}$-classes:
  - `7-1`: $W(B_7)$ (order $2^7 \cdot 7! = 645{,}120$),
  - `7-2`: $W(A_7) \times C_2$ (order $2 \cdot 8! = 80{,}640$),
  - `7-3`: $W(E_7)$ (order $2{,}903{,}040$).

**Remark on Homogeneous 7D Families.** Because $7$ is prime, any homogeneous 7D crystal family $W^{\oplus m}$ satisfies $m \cdot d = 7$, forcing $(m, d) \in \{(1, 7), (7, 1)\}$. Thus there are **no** homogeneous reducible non-triclinic families in dimension 7: the 4 homogeneous 7D families are exhausted by `7-1`, `7-2`, `7-3`, and `1,1,1,1,1,1,1`. $\blacksquare$

---

## 3. Complete 24-Atom Table (Dimensions 1–7)

| Dim | Atom | Min Mult $m_{\min}$ | $\dim \mathcal{F}(a^{\oplus m})$ | Maximal Bravais Group / Endomorphism Ring |
| :-: | :--- | :-: | :--- | :--- |
| 1 | `1` | 1 | $m(m+1)/2$ | $C_2 = \{\pm 1\}$, $E = \mathbb{Q}$ |
| 2 | `2-1` | 1 | $m(m+1)/2$ | $D_4$ (square), $E = \mathbb{Q}$ |
| 2 | `2-1'` | 2 | $m^2$ | $C_4$ (complex square), $E = \mathbb{Q}(i)$ |
| 2 | `2-2` | 1 | $m(m+1)/2$ | $D_6$ (hexagonal), $E = \mathbb{Q}$ |
| 2 | `2-2'` | 2 | $m^2$ | $C_6$ (complex hexagonal), $E = \mathbb{Q}(\zeta_3)$ |
| 3 | `3` | 1 | $m(m+1)/2$ | $W(B_3)$, $E = \mathbb{Q}$ |
| 4 | `4-1`, `4-2`, `4-3` | 1 | $1$ ($m=1$) | $W(F_4)$, $D_6 \wr C_2$, $W(A_4)\times C_2$, $E = \mathbb{Q}$ |
| 4 | `4-1'`, `4-2'`, `4-3'` | 1 | $2$ ($m=1$) | $D_8, D_{12}, D_{10}$, real subfields $\mathbb{Q}(\sqrt{2}), \mathbb{Q}(\sqrt{3}), \mathbb{Q}(\sqrt{5})$ |
| 5 | `5-1`, `5-2` | 1 | $1$ ($m=1$) | $W(B_5)$, $W(A_5)\times C_2$, $E = \mathbb{Q}$ |
| 6 | `6-1`, `6-2`, `6-3`, `6-4` | 1 | $1$ ($m=1$) | $W(B_6)$, $W(E_6)\times C_2$, $W(A_6)\times C_2$, $\mathrm{PGL}_2(5)\times C_2$, $E = \mathbb{Q}$ |
| 6 | `6-2'`, `6-3'` | 1 | $3$ ($m=1$) | $D_{18}, D_{14}$, real subfields $\mathbb{Q}(\cos\frac{2\pi}{9}), \mathbb{Q}(\cos\frac{2\pi}{7})$ |
| 6 | `6-4'` | 1 | $2$ ($m=1$) | $A_5 \times C_2$ (6D), real subfield $\mathbb{Q}(\sqrt{5})$ |
| 7 | `7-1`, `7-2`, `7-3` | 1 | $1$ ($m=1$) | $W(B_7)$, $W(A_7)\times C_2$, $W(E_7)$, $E = \mathbb{Q}$ |

---

## 4. Machine Verification & Stage 3 Task Manifest Summary

Generated and verified by [`scripts/stage2_7d_families.py`](../scripts/stage2_7d_families.py) into [`data/stage2_7d_qclasses/families_7d.json`](../data/stage2_7d_qclasses/families_7d.json):

### CARAT Dimension 1–6 Exact Regression
The exact same generator reproduces CARAT's `qcatalog/dim1..dim6` family counts **and** exact canonical family symbol sets with 0 missing, 0 extra, and 0 block-ordering mismatches (and 0 `form_dim` mismatches across all 1,114 CARAT Bravais groups in dimensions 1–6):

| Dimension | Generated | CARAT `qcatalog` | Exact Symbol Match | `min.*` Files |
| :-: | :-: | :-: | :-: | :-: |
| 1 | 1 | 1 | Yes | 1 |
| 2 | 4 | 4 | Yes | 4 |
| 3 | 6 | 6 | Yes | 9 |
| 4 | 23 | 23 | Yes | 43 |
| 5 | 32 | 32 | Yes | 112 |
| 6 | 91 | 91 | Yes | 498 |

### 7D Crystal Families (Total: **138**) & Disjoint Partition

| Category | Families | Stage 3 Workload / Source |
| :--- | :-: | :--- |
| `homogeneous_irred` | **3** | `7-1`, `7-2`, `7-3` — handled by Stage 1 (`IMFList[7]`) |
| `homogeneous_triclinic` | **1** | `1,1,1,1,1,1,1` — trivial ($B = \{\pm I_7\}$, 1 $\mathbb{Z}$-class, $\dim \mathcal{F} = 28$) |
| `reducible_with_1` | **91** | `F_6;1` — mapped 1-to-1 to all **498** `qcatalog/dim6/**/min.*` files |
| `reducible_no_1` | **43** | Canonical `(smallest_hom_block U, rest V)` split: 21 `(2, 5)` + 22 `(3, 4)` splits $\to$ **66** `(U, V)` `min.*` pairs |
| **Total** | **138** | **564** reducible Stage 3 tasks (`498` `;1` lifts + `66` Goursat `min.*` pairs) |
