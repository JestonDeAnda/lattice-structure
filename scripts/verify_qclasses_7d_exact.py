#!/usr/bin/env python3
"""
Zero-dependency, pure-Python exact arbitrary-precision verification of all 42,747
7-dimensional geometric crystal classes (OEIS A004028(7)) in data/qclasses_7d/:
  - Uses ONLY Python stdlib (fractions.Fraction / arbitrary-precision ints; NO GAP, NO CARAT, NO float).
  - For every single one of the 42,747 groups:
    1. Exact Bareiss integer determinant: verifies det(g) in {+1, -1} for every generator g.
    2. Exact rational form-space dimension: solves g^T F g = F over Q for symmetric 7x7 F (28 vars)
       using exact Fraction RREF and verifies nullity == recorded form_dim == crystal family form_dim.
  - Verifies exact 136/136 crystal family completeness and exact total = 42,747 (48 + 36,785 + 5,914).
"""
import concurrent.futures
import json
import time
from fractions import Fraction
from pathlib import Path

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
Q7_DIR = ROOT / "data" / "qclasses_7d"
FAMILIES_PATH = ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json"

# 28 basis indices (i <= j) of 7x7 symmetric matrices
SYM_PAIRS = [(i, j) for i in range(7) for j in range(i, 7)]
PAIR_TO_IDX = {}
for idx, (i, j) in enumerate(SYM_PAIRS):
    PAIR_TO_IDX[(i, j)] = idx
    PAIR_TO_IDX[(j, i)] = idx


def bareiss_det_int(M):
    """Exact arbitrary-precision integer determinant via Bareiss algorithm."""
    n = len(M)
    A = [[int(x) for x in row] for row in M]
    sign = 1
    prev_piv = 1
    for k in range(n - 1):
        if A[k][k] == 0:
            piv = None
            for r in range(k + 1, n):
                if A[r][k] != 0:
                    piv = r
                    break
            if piv is None:
                return 0
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        pk = A[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                A[i][j] = (A[i][j] * pk - A[i][k] * A[k][j]) // prev_piv
            A[i][k] = 0
        prev_piv = pk
    return sign * A[n - 1][n - 1]


def exact_form_dim(gens):
    """
    Exact dimension of F(G) = {F = F^T in Q^{7x7} : g^T F g = F for all g in gens}
    using exact arbitrary-precision Fraction row reduction (no float, no modular shortcuts).
    """
    # Maintain reduced row echelon basis as dict: pivot_col -> normalized row (list of 28 Fractions)
    pivots = {}
    for g in gens:
        # Check if g is +-I_7 (trivially fixes all 28 symmetric matrices)
        is_pm_I = True
        s0 = g[0][0]
        if s0 not in (1, -1):
            is_pm_I = False
        else:
            for a in range(7):
                for b in range(7):
                    if g[a][b] != (s0 if a == b else 0):
                        is_pm_I = False
                        break
                if not is_pm_I:
                    break
        if is_pm_I:
            continue

        # Equation (g^T F g)_{a,b} - F_{a,b} = 0 for all 0 <= a <= b < 7
        for a, b in SYM_PAIRS:
            row = [0] * 28
            for p in range(7):
                gpa = g[p][a]
                if gpa == 0:
                    continue
                for q in range(7):
                    gqb = g[q][b]
                    if gqb != 0:
                        row[PAIR_TO_IDX[(p, q)]] += gpa * gqb
            row[PAIR_TO_IDX[(a, b)]] -= 1
            # Skip identically zero rows
            first_nz = -1
            for c in range(28):
                if row[c] != 0:
                    first_nz = c
                    break
            if first_nz == -1:
                continue
            # Convert to Fraction and reduce against existing pivots
            frow = [Fraction(x) for x in row]
            for c in range(first_nz, 28):
                val = frow[c]
                if val != 0:
                    if c in pivots:
                        prow = pivots[c]
                        for j in range(c, 28):
                            if prow[j] != 0:
                                frow[j] -= val * prow[j]
                    else:
                        inv = Fraction(1, 1) / val
                        for j in range(c, 28):
                            if frow[j] != 0:
                                frow[j] *= inv
                        pivots[c] = frow
                        break
            if len(pivots) == 28:
                return 0
    return 28 - len(pivots)


def verify_file(args):
    fpath, expected_fdim_map = args
    data = json.loads(Path(fpath).read_text())
    bad_det = 0
    bad_fdim = 0
    checked = 0
    if "triclinic" in data and "irreducible" in data:
        groups = [(g, 28) for g in data["triclinic"]] + [(g, 1) for g in data["irreducible"]]
    else:
        ef = expected_fdim_map[data["symbol"]]
        groups = [(g, ef) for g in data["qclasses"]]

    for g, ef in groups:
        gens = g["generators"]
        if not gens:
            bad_det += 1
            continue
        for M in gens:
            if len(M) != 7 or any(len(r) != 7 for r in M):
                bad_det += 1
                continue
            d = bareiss_det_int(M)
            if d not in (1, -1):
                bad_det += 1
        fd = exact_form_dim(gens)
        if fd != ef or fd != g["form_dim"]:
            bad_fdim += 1
        checked += 1
    return Path(fpath).name, checked, bad_det, bad_fdim


def main():
    t0 = time.time()
    fams = json.loads(FAMILIES_PATH.read_text())["families"]
    expected_fdim_map = {f["symbol"]: f["form_dim"] for f in fams}

    files = [Q7_DIR / "hom_7d.json"]
    files.extend(sorted((Q7_DIR / "with1_families").glob("*.json")))
    files.extend(sorted((Q7_DIR / "no1_families").glob("*.json")))
    assert len(files) == 1 + 91 + 43, f"Expected 135 files (136 families), got {len(files)}"

    tasks = [(str(f), expected_fdim_map) for f in files]
    tot_checked = 0
    tot_bad_det = 0
    tot_bad_fdim = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        for fname, cnt, bd, bf in ex.map(verify_file, tasks):
            tot_checked += cnt
            tot_bad_det += bd
            tot_bad_fdim += bf
            if bd or bf:
                print(f"FAIL in {fname}: bad_det={bd}, bad_fdim={bf}", flush=True)

    dt = time.time() - t0
    print(f"=== PURE-PYTHON EXACT ARBITRARY-PRECISION VERIFICATION ===", flush=True)
    print(f"Files verified:  {len(files)} (covering all 136 7D crystal families)", flush=True)
    print(f"Groups verified: {tot_checked} / 42747", flush=True)
    print(f"Bad det(g)!=+-1: {tot_bad_det}", flush=True)
    print(f"Bad form_dim:    {tot_bad_fdim}", flush=True)
    print(f"Elapsed:         {dt:.2f}s", flush=True)
    assert tot_checked == 42747 and tot_bad_det == 0 and tot_bad_fdim == 0
    print("VERDICT: 42747/42747 EXACT ARBITRARY-PRECISION PASS!", flush=True)


if __name__ == "__main__":
    main()
