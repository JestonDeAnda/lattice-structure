# Stage 2: 7-Dimensional Crystal Families — Completeness Proof (`136` Families) & Task Manifest

*(Correction note, Dec 24, 2026: An earlier version of this document conflated crystal families with $\mathrm{GL}(7,\mathbb{Q})$-conjugacy classes of Bravais groups, splitting the 7D irreducible sector into 3 families `7-1`, `7-2`, `7-3` for a total of `138`. We thank **Andrei Zabolotskii** — GitHub Issue #1 — for pointing out via Neubüser, Plesken & Wondratschek (1981, §6) that all three irreducible maximal finite $\mathbb{Q}$-classes belong to **one** crystal family `7`. The corrected exact number of 7-dimensional crystal families is **`136`**. All three main enumerations — **`3,128` Bravais lattices (`A256413`)**, **`42,747` geometric crystal classes (`A004028`)**, and **`1,488,370` arithmetic crystal classes (`A004027`)** — are completely unaffected.)*

---

## 1. Crystal Families: Exact Definition

Following Neubüser, Plesken & Wondratschek (1981, *An emendatory discursion on defining crystal systems*, MATCH 10:77–96), Plesken & Schulz (2000, *Counting crystallographic groups in low dimensions*, Experiment. Math. 9(3):407–411), and CARAT:

- Two finite subgroups $G_1, G_2 \le \mathrm{GL}(n, \mathbb{Z})$ belong to the same **geometric crystal class** ($\mathbb{Q}$-class) if $G_1 \sim_{\mathrm{GL}(n,\mathbb{Q})} G_2$.
- They belong to the same **Bravais flock** if their Bravais groups $\mathcal{B}(G_1)$ and $\mathcal{B}(G_2)$ are $\mathrm{GL}(n, \mathbb{Z})$-conjugate.
- A **crystal family** is an equivalence class of arithmetic crystal classes under the **coarsest equivalence relation generated jointly by $\mathbb{Q}$-classes and Bravais flocks** — equivalently, a **connected component of the bipartite incidence graph** between geometric crystal classes ($\mathbb{Q}$-classes) and Bravais flocks ($\mathbb{Z}$-classes of Bravais groups), where $[G]_{\mathbb{Q}}$ is adjacent to $[B]_{\mathbb{Z}}$ iff some $\mathbb{Z}$-class in $[G]_{\mathbb{Q}}$ has Bravais group $\mathbb{Z}$-conjugate to $B$.

Note carefully that a single crystal family can contain **multiple non-$\mathbb{Q}$-conjugate maximal finite Bravais groups**! Indeed, this already occurs in dimensions 4 and 6:
- In **dimension 4**, CARAT's `4-1` merges 2 IMF $\mathbb{Q}$-classes ($W(F_4)$ of order 1152 and $W(B_4)$ of order 384), and `4-2` merges 2 IMF $\mathbb{Q}$-classes (orders 288 and 144), yielding **3** irreducible crystal families (`4-1`, `4-2`, `4-3`) from 5 IMF $\mathbb{Q}$-classes.
- In **dimension 6**, CARAT's `6-1` merges 3 IMF $\mathbb{Q}$-classes (orders 46080, 23040, 4608), `6-2` merges 3 IMF $\mathbb{Q}$-classes (orders 103680, 10368, 288), and `6-3` merges 2 IMF $\mathbb{Q}$-classes (orders 10080 and 672, linked by $C_7 \rtimes C_3$ of order 21), yielding **4** irreducible crystal families (`6-1`, `6-2`, `6-3`, `6-4`) from 9 IMF $\mathbb{Q}$-classes.
- In **dimension 7**, as shown by Neubüser–Plesken–Wondratschek (1981, §6) and explicitly verified below, **all 3** IMF $\mathbb{Q}$-classes ($W(B_7)$, $W(A_7) \times C_2$, $W(E_7)$) merge into **1** single irreducible crystal family `7`.

---

## 2. Theorem: There Are Exactly `136` 7-Dimensional Crystal Families

**Theorem (Exact 7D Crystal Family Classification).** *Dimension 7 has **exact 136 crystal families**, partitioning disjointly into:*
1. ***1 homogeneous irreducible family (`7`)***, *uniting all 3 IMF $\mathbb{Q}$-classes (`7-1`: $W(B_7)$, `7-2`: $W(A_7) \times C_2$, `7-3`: $W(E_7)$), all 7 irreducible Bravais lattices, all 46 irreducible geometric crystal classes, and all 191 irreducible arithmetic crystal classes;*
2. ***1 homogeneous triclinic family (`1,1,1,1,1,1,1`)***, *containing the unique Bravais group $\{\pm I_7\}$ ($\dim \mathcal{F} = 28$);*
3. ***134 reducible crystal families*** *(`91` with a `1`-block $F_6;1$ and `43` without a `1`-block), in exact bijection with multisets of CARAT homogeneous crystal families of dimensions $d \le 6$ summing to $7$ with at least two blocks.*

### Proof

#### Part A: Homogeneous 7D Crystal Families (`2` families: `7` and `1,1,1,1,1,1,1`)

Let $G \le \mathrm{GL}(7, \mathbb{Z})$ be finite and $\mathbb{Q}$-homogeneous ($\mathbb{Q}^7 \cong W^{\oplus m}$ for an irreducible $\mathbb{Q}[G]$-module $W$ of dimension $d$ with $m \cdot d = 7$). Because $7$ is prime, $(m, d) \in \{(7, 1), (1, 7)\}$.

1. **Case $(m, d) = (7, 1)$ (Triclinic):** $G$ acts by rational scalars on $\mathbb{Q}^7$, forcing $G \le \{\pm I_7\}$. Both $\{I_7\}$ and $\{\pm I_7\}$ share the unique Bravais group $\{\pm I_7\}$, forming the single crystal family `1,1,1,1,1,1,1`.
2. **Case $(m, d) = (1, 7)$ (Irreducible):** Let $E = \mathrm{End}_{\mathbb{Q}[G]}(\mathbb{Q}^7)$ be the endomorphism division algebra. By Schur's Lemma, $\dim_{\mathbb{Q}} E \mid 7$. If $\dim_{\mathbb{Q}} E = 7$, then since $7$ is square-free, $E$ is a commutative number field of degree $7$, so $G \le E^\times$ is cyclic ($G \cong C_k$) with $\mathbb{Q}(\zeta_k) = E$, forcing $\varphi(k) = 7$ — impossible since Euler's totient $\varphi(k)$ is even for all $k \ge 3$ and $1$ for $k \le 2$. Hence $E = \mathbb{Q}$, so **every finite $\mathbb{Q}$-irreducible subgroup of $\mathrm{GL}(7, \mathbb{Q})$ is absolutely irreducible with $\dim \mathcal{F}(G) = 1$**, and its Bravais group is an irreducible maximal finite (IMF) subgroup of $\mathrm{GL}(7, \mathbb{Z})$.

   By Plesken & Pohst (1977, *Math. Comp.* 31(138):536–551; GAP `IMFList[7]`), there are exactly 3 $\mathbb{Q}$-classes / 7 $\mathbb{Z}$-classes of IMF subgroups of $\mathrm{GL}(7, \mathbb{Z})$:
   - `7-1`: $W(B_7)$ (order $645{,}120$; lattices $\mathbb{Z}^7, D_7, D_7^*$),
   - `7-2`: $W(A_7) \times C_2$ (order $80{,}640$; lattices $A_7, A_7^*$),
   - `7-3`: $W(E_7)$ (order $2{,}903{,}040$; lattices $E_7, E_7^*$).

   **Connectivity into 1 single crystal family `7`:** Computing the exact $46 \times 7$ bipartite incidence matrix between all 46 irreducible 7D $\mathbb{Q}$-classes (`data/qclasses_7d/hom_7d.json`) and all 7 irreducible Bravais lattices (`data/arith_7d/irred_46x7_incidence.json`, summing to all 191 irreducible arithmetic classes) exhibits **8 distinct irreducible $\mathbb{Q}$-classes that simultaneously realize $\mathbb{Z}$-classes in all 7 irreducible Bravais lattices** (plus 8 more linking `7-1` with `7-3` and 8 linking `7-2` with `7-3`):

   | `hom_7d` ID | Order | Group Structure | Total $\mathbb{Z}$-classes | $\mathbb{Z}^7, D_7, D_7^*$ (`7-1`) | $A_7, A_7^*$ (`7-2`) | $E_7, E_7^*$ (`7-3`) |
   |---|---:|---|---:|---|---|---|
   | `irred_01` | 56 | $(C_2)^3 \rtimes C_7 = \mathrm{AGL}(1,8)$ *(NPW 1981 §6)* | **9** | `[1, 1, 1]` | `[1, 1]` | `[2, 2]` |
   | `irred_02` | 112 | $C_2 \times \mathrm{AGL}(1,8)$ | **9** | `[1, 1, 1]` | `[1, 1]` | `[2, 2]` |
   | `irred_03` | 168 | $(C_2)^3 \rtimes (C_7 \rtimes C_3) = \mathrm{A\Gamma L}(1,8)$ | **9** | `[1, 1, 1]` | `[1, 1]` | `[2, 2]` |
   | `irred_04` | 168 | $\mathrm{PSL}(3,2)$ | **7** | `[1, 1, 1]` | `[1, 1]` | `[1, 1]` |
   | `irred_05` | 336 | $C_2 \times \mathrm{A\Gamma L}(1,8)$ | **9** | `[1, 1, 1]` | `[1, 1]` | `[2, 2]` |
   | `irred_06` | 336 | $C_2 \times \mathrm{PSL}(3,2)$ | **7** | `[1, 1, 1]` | `[1, 1]` | `[1, 1]` |
   | `irred_12` | 1,344 | $\mathrm{AGL}(3,2) = (C_2)^3 \rtimes \mathrm{GL}(3,2)$ | **7** | `[1, 1, 1]` | `[1, 1]` | `[1, 1]` |
   | `irred_18` | 2,688 | $C_2 \times \mathrm{AGL}(3,2)$ | **7** | `[1, 1, 1]` | `[1, 1]` | `[1, 1]` |

   Thus all 7 irreducible Bravais flocks and all 46 irreducible $\mathbb{Q}$-classes form **one single connected crystal family `7`** (consistent with Neubüser–Plesken–Wondratschek 1981, §6).

#### Part B: No New Homogeneous Crystal Families of Dimension $\le 6$

Suppose a reducible finite group $G \le \mathrm{GL}(7, \mathbb{Z})$ decomposes by Maschke's theorem into $r \ge 2$ distinct $\mathbb{Q}$-isotypic components $\mathbb{Q}^7 = \bigoplus_{i=1}^r V_i$ with $V_i \cong W_i^{\oplus m_i}$ and $n_i = \dim V_i = m_i d_i \le 6$. Because $n_i \le 6$, every homogeneous component $G|_{V_i}$ acts on a full-rank lattice $L_i = \mathbb{Z}^7 \cap V_i$ of dimension $n_i \le 6$, hence belongs to one of CARAT's completely classified homogeneous crystal families of dimensions $1 \dots 6$:
- For $d \in \{4, 5, 6\}$, $2d \ge 8 > 7$ forces $m = 1$, so no hidden multiplicity-$m \ge 2$ primed atom can appear in dimension 7.
- For $d \in \{1, 2, 3\}$, $2d \le 6$, so all multiplicity-$m \ge 2$ primed atoms (`2-1'`, `2-2'`) already occur in CARAT's dim 4–6 catalog (and for $d = 3$, since $\varphi(k) \ne 3$, every 3D irreducible group has $E = \mathbb{Q}$).

#### Part C: Exact Bijection for the `134` Reducible Crystal Families (No Merging & No Splitting)

For any reducible finite subgroup $G \le \mathrm{GL}(7, \mathbb{Z})$ with $\mathbb{Q}$-isotypic decomposition $\mathbb{Q}^7 = \bigoplus_{i=1}^r V_i$ ($r \ge 2$, each $n_i = \dim V_i \le 6$), associate the multiset $\Phi(G) = \{ C(G|_{V_1}), \dots, C(G|_{V_r}) \}$ of CARAT homogeneous crystal families of dimensions $n_i \le 6$.

1. **No merging between distinct multisets (well-definedness on crystal families):**
   - If $G_1 \sim_{\mathbb{Q}} G_2$, then conjugation maps the $\mathbb{Q}$-isotypic components of $G_1$ bijectively onto those of $G_2$ with $G_1|_{V_i} \sim_{\mathbb{Q}} G_2|_{V'_i}$ in $\mathrm{GL}(n_i, \mathbb{Q})$, preserving each $n_i$-dimensional crystal family $C(G_k|_{V_i})$. Thus $\Phi(G_1) = \Phi(G_2)$.
   - Because $\mathcal{F}(G) = \bigoplus_{i=1}^r \mathcal{F}(G|_{V_i})$ is an orthogonal direct sum of form spaces supported on the pairwise-orthogonal subspaces $V_i$, every $h \in \mathcal{B}(G) = \operatorname{Aut}_{\mathrm{GL}(7,\mathbb{Z})}(\mathcal{F}(G))$ fixes each degenerate form $(0, \dots, F_i, \dots, 0)$ and hence stabilizes every subspace $V_i$ and every sublattice $L_i = \mathbb{Z}^7 \cap V_i$. On $L_i$, $\mathcal{B}(G)|_{V_i}$ contains $G|_{V_i}$ and has the exact same form space $\mathcal{F}(G|_{V_i})$, so $\mathcal{B}(G)|_{V_i}$ and $G|_{V_i}$ share the same Bravais group $\operatorname{Aut}_{L_i}(\mathcal{F}(G|_{V_i}))$ and hence belong to the same $n_i$-dimensional crystal family. Therefore $\Phi(\mathcal{B}(G)) = \Phi(G)$, so $\Phi$ is invariant across both $\mathbb{Q}$-classes and Bravais flocks.
   - Independently verified in GAP that in dimensions 4, 5, 6 the IMF $\mathbb{Q}$-classes partition into the exact disjoint CARAT irreducible families (`4-1`, `4-2`, `4-3`; `5-1`, `5-2`; `6-1`, `6-2`, `6-3`, `6-4`), and primed atoms of identical `form_dim` have pairwise non-isomorphic endomorphism fields ($\mathbb{Q}(\sqrt{2}), \mathbb{Q}(\sqrt{3}), \mathbb{Q}(\sqrt{5})$; $\mathbb{Q}(\cos\frac{2\pi}{9}), \mathbb{Q}(\cos\frac{2\pi}{7})$). Hence no two of the 134 reducible multisets (nor `7` nor `1^7`) can merge.

2. **No splitting within a multiset (each of the 134 strata is 1 connected component):**
   - For any arithmetic class $G$ with $\Phi(G) = \{B_1, \dots, B_r\}$, the finite-index $G$-invariant sublattice $L_{\mathrm{split}} = \bigoplus_{i=1}^r (\mathbb{Z}^7 \cap V_i) \subseteq \mathbb{Z}^7$ yields an arithmetic class $G_{\mathrm{split}}$ in the **same $\mathbb{Q}$-class** as $G$ whose Bravais group splits as the orthogonal direct product
     $$\mathcal{B}_{L_{\mathrm{split}}}(G) = \mathcal{B}_{L_1}(G|_{V_1}) \times \dots \times \mathcal{B}_{L_r}(G|_{V_r}).$$
   - Because each $B_i$ is a single connected crystal family in dimension $n_i \le 6$, any two Bravais groups in $B_i$ are linked by a finite alternating chain of $\mathbb{Q}$-conjugacies and Bravais-flock steps in dimension $n_i$; taking the orthogonal direct product with the fixed Bravais groups on the remaining blocks $j \ne i$ lifts this chain into dimension 7, connecting every $\mathcal{B}_{L_1} \times \dots \times \mathcal{B}_{L_r}$ to every other $\mathcal{B}'_{L_1} \times \dots \times \mathcal{B}'_{L_r}$ within $\Phi^{-1}(\{B_1, \dots, B_r\})$.

Combining Parts A, B, and C yields **$1 + 1 + 91 + 43 = 136$ exact 7-dimensional crystal families**. $\blacksquare$

---

## 3. Complete 22-Atom Crystal-Family Table (Dimensions 1–7)

| Dim | Atom | Min Mult $m_{\min}$ | $\dim \mathcal{F}(a^{\oplus m})$ | Maximal Bravais Group(s) / Endomorphism Ring |
| :-: | :--- | :-: | :--- | :--- |
| 1 | `1` | 1 | $m(m+1)/2$ | $C_2 = \{\pm 1\}$, $E = \mathbb{Q}$ |
| 2 | `2-1` | 1 | $m(m+1)/2$ | $D_4$ (square), $E = \mathbb{Q}$ |
| 2 | `2-1'` | 2 | $m^2$ | $C_4$ (complex square, $m\ge 2$), $E = \mathbb{Q}(i)$ |
| 2 | `2-2` | 1 | $m(m+1)/2$ | $D_6$ (hexagonal), $E = \mathbb{Q}$ |
| 2 | `2-2'` | 2 | $m^2$ | $C_6$ (complex hexagonal, $m\ge 2$), $E = \mathbb{Q}(\zeta_3)$ |
| 3 | `3` | 1 | $m(m+1)/2$ | $W(B_3)$, $E = \mathbb{Q}$ |
| 4 | `4-1`, `4-2`, `4-3` | 1 | $1$ ($m=1$) | $W(F_4)/W(B_4)$, $D_6 \wr C_2$, $W(A_4)\times C_2$, $E = \mathbb{Q}$ |
| 4 | `4-1'`, `4-2'`, `4-3'` | 1 | $2$ ($m=1$) | $D_8, D_{12}, D_{10}$, real subfields $\mathbb{Q}(\sqrt{2}), \mathbb{Q}(\sqrt{3}), \mathbb{Q}(\sqrt{5})$ |
| 5 | `5-1`, `5-2` | 1 | $1$ ($m=1$) | $W(B_5)$, $W(A_5)\times C_2$, $E = \mathbb{Q}$ |
| 6 | `6-1`, `6-2`, `6-3`, `6-4` | 1 | $1$ ($m=1$) | 9 IMF $\mathbb{Q}$-classes merged into 4 crystal families, $E = \mathbb{Q}$ |
| 6 | `6-2'`, `6-3'` | 1 | $3$ ($m=1$) | $D_{18}, D_{14}$, real subfields $\mathbb{Q}(\cos\frac{2\pi}{9}), \mathbb{Q}(\cos\frac{2\pi}{7})$ |
| 6 | `6-4'` | 1 | $2$ ($m=1$) | $A_5 \times C_2$ (6D), real subfield $\mathbb{Q}(\sqrt{5})$ |
| 7 | `7` | 1 | $1$ ($m=1$) | 3 IMF $\mathbb{Q}$-classes (`7-1`: $W(B_7)$, `7-2`: $W(A_7)\times C_2$, `7-3`: $W(E_7)$) united into 1 family, $E = \mathbb{Q}$ |

---

## 4. Machine Verification & Stage 3 Task Manifest Summary

Generated and verified by [`scripts/stage2_7d_families.py`](../scripts/stage2_7d_families.py) into [`data/stage2_7d_qclasses/families_7d.json`](../data/stage2_7d_qclasses/families_7d.json):

### CARAT Dimension 1–6 Exact Regression
The exact same generator reproduces CARAT's `qcatalog/dim1..dim6` crystal family counts **and** exact canonical family symbol sets with 0 missing, 0 extra, and 0 block-ordering mismatches:

| Dimension | Generated | CARAT `qcatalog` | Exact Symbol Match | `min.*` Files |
| :-: | :-: | :-: | :-: | :-: |
| 1 | 1 | 1 | Yes | 1 |
| 2 | 4 | 4 | Yes | 4 |
| 3 | 6 | 6 | Yes | 9 |
| 4 | 23 | 23 | Yes | 43 |
| 5 | 32 | 32 | Yes | 112 |
| 6 | 91 | 91 | Yes | 498 |

### 7D Crystal Families (Total: **136**) & Disjoint Partition

| Category | Families | Stage 3 Workload / Source |
| :--- | :-: | :--- |
| `homogeneous_irred` | **1** | `7` (uniting the 3 IMF $\mathbb{Q}$-classes `7-1`, `7-2`, `7-3` and 7 Bravais lattices) — handled by Stage 1 (`IMFList[7]`) |
| `homogeneous_triclinic` | **1** | `1,1,1,1,1,1,1` — trivial ($B = \{\pm I_7\}$, 1 $\mathbb{Z}$-class, $\dim \mathcal{F} = 28$) |
| `reducible_with_1` | **91** | `F_6;1` — mapped 1-to-1 to all **498** `qcatalog/dim6/**/min.*` files |
| `reducible_no_1` | **43** | Canonical `(smallest_hom_block U, rest V)` split: 21 `(2, 5)` + 22 `(3, 4)` splits $\to$ **66** `(U, V)` `min.*` pairs |
| **Total** | **136** | **564** reducible Stage 3 tasks (`498` `;1` lifts + `66` Goursat `min.*` pairs) |
