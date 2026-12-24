# Feasibility Assessment & Execution Plan: 7-Dimensional Arithmetic Crystal Classes (`OEIS A004027(7)`)

## 1. Problem Definition & Scale Estimate

**Target:** `OEIS A004027(7)` — the exact number of 7-dimensional **arithmetic crystal classes** ($\mathrm{GL}(7, \mathbb{Z})$-conjugacy classes of finite subgroups of $\mathrm{GL}(7, \mathbb{Z})$, i.e., $\mathbb{Z}$-classes).

| Dimension $n$ | Crystal Families | Bravais (`A256413`) | Geometric (`A004028`) | Arithmetic (`A004027`) | `Arith / Geom` | `Arith / Bravais` | Step Ratio |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 2 | 2 | 1.00 | 2.00 | — |
| 2 | 4 | 5 | 10 | 13 | 1.30 | 2.60 | 6.50× |
| 3 | 6 | 14 | 32 | 73 | 2.28 | 5.21 | 5.62× |
| 4 | 23 | 64 | 227 | 710 | 3.13 | 11.09 | 9.73× |
| 5 | 32 | 189 | 955 | 6,079 | 6.37 | 32.16 | 8.56× |
| 6 | 91 | 841 | 7,103 | 85,308 | 12.01 | 101.44 | 14.03× |
| **7 (est.)** | **136** | **3,128** | **42,747** | **~800,000 – 1,500,000** | **~18–35** | **~250–480** | **~9.5–17.5×** |

*(Note: Just as `A004028(6)` was corrected from `7,104` to `7,103`, OEIS `A004027(6)` is officially **`85,308`**, correcting the historical `85,311` in Plesken–Schulz 2000.)*

---

## 2. Two Exact, Mutually Dual Mathematical Approaches

Because we already possess **both** complete, independently audited 7D datasets — all **3,128** 7D Bravais groups (`A256413(7)`) and all **42,747** 7D geometric crystal classes (`A004028(7)`) — we have **two completely independent exact decompositions** of `A004027(7)`:

### Approach A (Top-Down from the 3,128 7D Bravais Groups)
Every finite subgroup $G \le \mathrm{GL}(7, \mathbb{Z})$ determines a unique Bravais group $B(G) = \operatorname{Aut}_{\mathrm{GL}(7, \mathbb{Z})}(\mathcal{F}(G))$. Two subgroups $G_1, G_2 \le B_i$ with $B(G_1) = B(G_2) = B_i$ are $\mathrm{GL}(7, \mathbb{Z})$-conjugate iff they lie in the same orbit under the integral normalizer $N_{\mathrm{GL}(7, \mathbb{Z})}(B_i)$. Furthermore, for $G \le B_i$, $B(G) = B_i \iff \dim \mathcal{F}(G) = \dim \mathcal{F}(B_i)$. Hence:
$$A004027(7) = \sum_{i=1}^{3,128} \Big| \big\{ G \le B_i : \dim \mathcal{F}(G) = \dim \mathcal{F}(B_i) \big\} \big/ N_{\mathrm{GL}(7, \mathbb{Z})}(B_i) \Big|.$$
Even when $N_{\mathrm{GL}(7, \mathbb{Z})}(B_i)$ is infinite, its induced conjugation image $\bar{N}_i \le \operatorname{Aut}(B_i)$ is **finite**, computed directly from CARAT `Normalizer -b` generators acting on `P = Image(IsomorphismPermGroup(B_i))` in GAP.

### Approach B (Bottom-Up from the 42,747 7D $\mathbb{Q}$-Classes)
Every arithmetic crystal class belongs to a unique geometric crystal class ($\mathbb{Q}$-class), so:
$$A004027(7) = \sum_{j=1}^{42,747} \big| \mathrm{QtoZ}(G_j) \big|.$$
This requires **zero cross-group deduplication** and is 100% embarrassingly parallel across all 42,747 independent $\mathbb{Q}$-classes.

---

## 3. Empirical Benchmarks on Our 18-Core Apple Silicon Workstation

Direct timing measurements on our actual 7D data reveal exact complementarity:

1. **CARAT `Normalizer -b` (Approach A):**
   - `fdim = 1..14`: **`0.00s – 0.03s` per Bravais group**!
   - `fdim = 16..22` (19 non-triclinic groups): **17/19 finish in `0.03s – 14.95s`**; the only 2 groups >15s are `1,1,1,1,1;1,1` and `1,1,1,1,1,1;1` (order `4`, $C_2^2$ with unequal block dimensions `5;2` and `6;1`), where every non-identity element has a distinct trace so $\bar{N}_i = \{1\}$ is **provably trivial** without running `Normalizer`.
   - **Bottleneck of Approach A:** Only ~15–25 low-`fdim`, 2-group-heavy Bravais groups of huge order (e.g., `4-1;3` order `55,296`, `6-1;1` order `92,160`) where GAP `ConjugacyClassesSubgroups(B_i)` takes >60s. (By contrast, `6-2;1` order `207,360` took only **16.6s** total in GAP: 9,002 subgroup classes $\to$ 312 matching `fdim = 2`, and the 7 irreducible Bravais groups including $W(E_7)$ order `2,903,040` take <90s total!)
2. **CARAT `QtoZ` (Approach B):**
   - Low `fdim` (`fdim = 2..5`, covering **38,398 / 42,747 = 89.8%** of all 7D $\mathbb{Q}$-classes!): **`0.02s – 0.07s` per $\mathbb{Q}$-class** on `4-1;3` (ord `55,296` $\to$ `z=3` in `0.03s`; ord `96` $\to$ `z=10` in `0.06s`) and `4-1;2-2;1` (`z=1` in `0.02s`, `z=10` in `0.07s`)!
   - **Bottleneck of Approach B:** High `fdim` (`fdim >= 8`, only 984 $\mathbb{Q}$-classes) where Voronoi normalizer inside `QtoZ` explodes, plus small-order irreducible groups (e.g., `ord = 56`, where the centering tree is large) and `1;1;1;1;1;1;1` (`fdim = 7`, `ord = 8` alone has `269` Z-classes in `12.7s`).

---

## 4. Recommended Hybrid Execution Plan (Zero Blind Spots, ~1–2 Hours Wall Time)

Because Approach A excels precisely where Approach B slows down (and vice versa!), partitioning the 136 crystal families cleanly by `fdim` yields an exact, fast, cross-verifiable pipeline:

| Zone | 7D Families | Bravais Groups | 7D $\mathbb{Q}$-Classes | Primary Engine | Cross-Verification | Est. Time (16 cores) |
|---|---:|---:|---:|---|---|---|
| **Zone 1: Irreducible (`fdim = 1`)** | 3 | 7 | 46 | **Approach A** (GAP subgroups of all 7 maximal Bravais lattices; $N(B_i)=B_i$ exact) | `QtoZ` on high-order irreducible $\mathbb{Q}$-classes + dual pairs ($D_7/D_7^*$, $A_7/A_7^*$, $E_7/E_7^*$) | ~2 min |
| **Zone 2: Low `fdim` (`fdim = 2..5`)** | 55 | 1,202 | 38,352 | **Approach B** (CARAT `QtoZ` per $\mathbb{Q}$-class, with **Approach A** on any individual family/group where `QtoZ` is slow) | **Approach A** on complete families in `fdim = 2..5` with max $|B_i| \le 10,000$ (exact family-level equality!) | ~20–60 min |
| **Zone 3: Med/High `fdim` (`fdim = 6..22`)** | 79 | 1,918 | 4,347 | **Approach A** (CARAT `Normalizer -b` + GAP `ConjugacyClassesSubgroups(B_i)` mod $\bar{N}_i$; all $|B_i| \le 1,152$!) | **Approach B (`QtoZ`)** on sample families in `fdim = 6..7` + all 1,113 Bravais dual pairs | ~10–30 min |
| **Zone 4: Triclinic (`fdim = 28`)** | 1 | 1 | 2 | **Analytic exact** (`{I_7}`, `{+-I_7}` $\implies$ `2`) | Trivial | 0s |

### Mandatory Rigor & Verification Gates
1. **Stage 0 Exact 1D–6D Regression:** Reproduce `OEIS A004027(1..6) = 2, 13, 73, 710, 6079, 85308` with **0 mismatches** using BOTH Approach A (on CARAT's dim 1–6 Bravais catalog) and Approach B (on CARAT's `qcatalog/dim1..6`), confirming exact family-by-family agreement before trusting 7D.
2. **Global Duality Symmetry ($G \mapsto G^T$):**
   - Under Approach A, EVERY one of the **1,113 dual pairs** $(B_i, B_i^T)$ among the 3,128 7D Bravais lattices must satisfy $|\mathcal{Z}(B_i)| = |\mathcal{Z}(B_i^T)|$ (1,113 independent exact equations!).
   - Under Approach B, the $\mathbb{Z}$-classes of every $\mathbb{Q}$-class $G_j$ must be closed under $G \mapsto G^T$.
3. **Overlap-Zone Dual-Engine Equality:** In `fdim = 2..7`, run **BOTH** Approach A and Approach B on entire crystal families and verify $\sum_{B_i \in F} |\mathcal{Z}(B_i)| = \sum_{G_j \in F} |\mathrm{QtoZ}(G_j)|$ to the single digit (immediately catching any missed `Normalizer -b` generator or CARAT overflow!).
4. **Overflow & Normalizer Soundness:** Verify every `Normalizer -b` generator $n_k$ in GAP using exact arbitrary-precision integers ($\det(n_k) = \pm 1$ and $n_k B_i n_k^{-1} = B_i$), and verify `QtoZ` outputs for unimodularity and exact `form_dim`.
5. **Storage:** Store exact per-Bravais / per-$\mathbb{Q}$-class / per-family counts in lightweight JSON/CSV (<5 MB for GitHub), with full representative generators compressed locally (`.jsonl.zst`, ~30–50 MB for ~1M groups).
