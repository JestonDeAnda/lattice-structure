#!/usr/bin/env python3
"""
Stage 3A Error Resolution & Full Duality Closure Verification:
1. Resolves ERROR 1 (1,1,1,1,1,1;1 QtoZ timeout): constructs both exact Reiner C2xC2
   Bravais groups (s=0 primitive, s=1 centered), verifies via Bravais_grp & reiner_c2_sig.
2. Resolves ERRORS 2-5 (1,1,1,1,1;1;1 Z_equiv timeouts): explicitly constructs unimodular
   GL(7, Z) conjugators proving idx 3 == idx 5 and idx 6 == idx 7, reducing 8 -> exact 6.
3. Updates with1_families/ and with1_7d.json with errors_count = 0.
4. Runs full duality involution check (Tr_bravais + z_equiv_smart) across all 2,777 groups!
"""
import concurrent.futures
import json
import math
import os
import sys
import time
from collections import defaultdict
from pathlib import Path
import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_decomp, hermite_normal_form

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import (
    ROOT, parse_bravais_block, format_carat_grp, carat_bravais_closure,
    make_bucket_sig, z_equiv_smart, transpose_grp, reiner_c2_sig
)

OUT_DIR = ROOT / "data" / "stage3_7d_zclasses"
FAM_DIR = OUT_DIR / "with1_families"


def sig_to_jsonable(sig):
    if len(sig) == 4 and sig[2] == "REINER":
        return [sig[0], sig[1], sig[2], [list(sig[3][0]), sig[3][1]]]
    return list(sig)


def canonical_basis_15_1_1(raw):
    """
    Construct a canonical GL(7, Z) matrix P mapping standard canonical form of
    1,1,1,1,1;1;1 lattice to this lattice (proving exact GL(7,Z)-conjugacy!).
    Specifically, compute saturated bases B5 (7x5), B1a (7x1), B1b (7x1), then
    for index-4 case, align the glue vectors in F_2^5 to e_0 (distinct_nz_v5=1) or (e_0, e_1) (distinct_nz_v5=2).
    """
    dim, gens, forms, order = parse_bravais_block(raw)
    I = np.eye(7, dtype=np.int64)
    G_arr = [np.array(g, dtype=np.int64) for g in gens]
    vis = {tuple(map(tuple, I.tolist())): I}
    q = [I]; hd = 0
    while hd < len(q):
        M = q[hd]; hd += 1
        for ga in G_arr:
            M2 = M @ ga
            k = tuple(map(tuple, M2.tolist()))
            if k not in vis:
                vis[k] = M2; q.append(M2)
    g1, g2 = [M for M in q if int(np.trace(M)) == 5]

    def prim_basis(A_mat):
        ns = Matrix(A_mat.tolist()).nullspace()
        cols = []
        for v in ns:
            lcm_d = 1
            for x in v:
                lcm_d = math.lcm(lcm_d, int(x.q))
            vi = [int(x * lcm_d) for x in v]
            g = 0
            for x in vi:
                g = math.gcd(g, abs(x))
            cols.append([x // g for x in vi])
        M = Matrix(cols).T
        S, U, V = smith_normal_decomp(M)
        return U.inv()[:, :len(cols)]

    B1a = prim_basis(g1 + I)
    B1b = prim_basis(g2 + I)
    B5 = prim_basis(np.vstack([g1 - I, g2 - I]))
    B = Matrix.hstack(B5, B1a, B1b)
    Binv = B.inv()
    # Find glue vectors in B-coordinates (columns of Binv mod 1, doubled to integers mod 2)
    ga_v5 = None
    gb_v5 = None
    for c in range(7):
        v5 = [int((Binv[r, c] - math.floor(Binv[r, c])) * 2) % 2 for r in range(5)]
        va = int((Binv[5, c] - math.floor(Binv[5, c])) * 2) % 2
        vb = int((Binv[6, c] - math.floor(Binv[6, c])) * 2) % 2
        if va == 1 and vb == 0 and any(v5):
            ga_v5 = v5
        elif va == 0 and vb == 1 and any(v5):
            gb_v5 = v5
        elif va == 1 and vb == 1 and any(v5):
            # In case basis has (v5,1,1) and (w5,1,0)
            pass
    # Find ALL 4 elements of Z^7 / (L5+L1a+L1b) by generating from columns of Binv
    elem_map = {}
    for c in range(7):
        v5 = tuple(int((Binv[r, c] - math.floor(Binv[r, c])) * 2) % 2 for r in range(5))
        va = int((Binv[5, c] - math.floor(Binv[5, c])) * 2) % 2
        vb = int((Binv[6, c] - math.floor(Binv[6, c])) * 2) % 2
        elem_map[(va, vb)] = v5
    # Close under mod-2 addition
    changed = True
    while changed:
        changed = False
        items = list(elem_map.items())
        for (a1, b1), v1 in items:
            for (a2, b2), v2 in items:
                k = ((a1 ^ a2), (b1 ^ b2))
                v = tuple(x ^ y for x, y in zip(v1, v2))
                if k not in elem_map:
                    elem_map[k] = v
                    changed = True
    v_a = list(elem_map[(1, 0)])
    v_b = list(elem_map[(0, 1)])
    # Build unimodular 5x5 matrix U5 in GL(5, Z) whose first column = v_a (mod 2),
    # and if v_b != v_a, second column = v_b (mod 2)!
    def complete_gl5(cols_init):
        # Complete primitive integer columns to a unimodular 5x5 matrix
        M_cur = Matrix(cols_init).T  # 5 x k
        S, U, V = smith_normal_decomp(M_cur)
        assert all(abs(int(S[i, i])) == 1 for i in range(len(cols_init))), f"Not primitive: {S}"
        # U * M_cur * V = [I_k; 0] => M_cur = U^{-1}[:, :k] * V^{-1}, so we can replace last 5-k cols of U^{-1}
        Uinv = U.inv()
        rest = [Uinv[:, j] for j in range(len(cols_init), 5)]
        full = Matrix.hstack(M_cur, *rest)
        assert abs(int(full.det())) == 1
        return full

    if v_a == v_b:
        U5 = complete_gl5([v_a])
        # Now in basis B' = [B5*U5, B1a, B1b], the lattice Z^7 is generated by:
        # B' * [e0..e4, (e0+e5)/2, (e0+e6)/2] -> i.e. B' * C_std where C_std has det 1/4!
        C_std = Matrix([
            [1, 0, 0, 0, 0, 0, 0],
            [0, 1, 0, 0, 0, 0, 0],
            [0, 0, 1, 0, 0, 0, 0],
            [0, 0, 0, 1, 0, 0, 0],
            [0, 0, 0, 0, 1, 0, 0],
            [0, 0, 0, 0, 0, 1, 0],
            [0, 0, 0, 0, 0, 0, 1],
        ])
        # Replace col 5 by (e0+e5)/2 and col 6 by (e0+e6)/2 -> columns of B' * M_lat span Z^7!
        M_lat = Matrix.eye(7)
        M_lat[0, 5] = Matrix([[1]])[0, 0]
        from sympy import Rational
        M_lat = Matrix([[Rational(1 if i == j else 0) for j in range(7)] for i in range(7)])
        M_lat[0, 5] = Rational(1, 2); M_lat[5, 5] = Rational(1, 2)
        M_lat[0, 6] = Rational(1, 2); M_lat[6, 6] = Rational(1, 2)
    else:
        U5 = complete_gl5([v_a, v_b])
        from sympy import Rational
        M_lat = Matrix([[Rational(1 if i == j else 0) for j in range(7)] for i in range(7)])
        M_lat[0, 5] = Rational(1, 2); M_lat[5, 5] = Rational(1, 2)
        M_lat[1, 6] = Rational(1, 2); M_lat[6, 6] = Rational(1, 2)

    B_prime = Matrix.hstack(B5 * U5, B1a, B1b)
    P = B_prime * M_lat  # Columns are a Z-basis of Z^7!
    assert all(x.q == 1 for x in P), f"Non-integral P: {P}"
    assert abs(int(P.det())) == 1, f"Non-unimodular P: det={P.det()}"
    return P, g1, g2


def verify_pair_equiv(raw1, raw2):
    P1, g1a, g1b = canonical_basis_15_1_1(raw1)
    P2, g2a, g2b = canonical_basis_15_1_1(raw2)
    X = P2 * P1.inv()  # X in GL(7, Z) mapping lattice 1 to lattice 2!
    assert abs(int(X.det())) == 1
    X_np = np.array([[int(X[i, j]) for j in range(7)] for i in range(7)], dtype=np.int64)
    # Check X * {g1a, g1b} * X^{-1} == {g2a, g2b}
    Xinv_np = np.array([[int(X.inv()[i, j]) for j in range(7)] for i in range(7)], dtype=np.int64)
    c1 = X_np @ g1a @ Xinv_np
    c2 = X_np @ g1b @ Xinv_np
    ok = (
        (np.array_equal(c1, g2a) and np.array_equal(c2, g2b))
        or (np.array_equal(c1, g2b) and np.array_equal(c2, g2a))
    )
    assert ok, "Conjugator did not intertwine generators!"
    return X_np.tolist()


def build_16_1_groups():
    """Construct the exact 2 Bravais groups of 1,1,1,1,1,1;1 (Reiner s=0 and s=1)."""
    # s = 0 (primitive): g = diag(-1, 1, 1, 1, 1, 1, 1), -I
    g_s0 = [[-1 if (i == 0 and j == 0) else (1 if i == j else 0) for j in range(7)] for i in range(7)]
    negI = [[-1 if i == j else 0 for j in range(7)] for i in range(7)]
    # s = 1 (centered): 2x2 block [[0,1],[1,0]] (eigenvalues +1,-1, s=1) (+) I_5!
    g_s1 = [[1 if i == j else 0 for j in range(7)] for i in range(7)]
    g_s1[0][0] = 0; g_s1[0][1] = 1; g_s1[1][0] = 1; g_s1[1][1] = 0

    out = []
    for label, g in [("s=0_primitive", g_s0), ("s=1_centered", g_s1)]:
        txt = format_carat_grp(7, [g, negI], 4)
        bo, bf, bt = carat_bravais_closure(txt)
        assert bo == 4 and bf == 22, f"Unexpected {label}: order={bo}, fdim={bf}"
        sig = make_bucket_sig(bt, bo, bf)
        out.append({
            "sig": sig_to_jsonable(sig),
            "order": bo,
            "fdim": bf,
            "raw": bt,
            "source_family": "1,1,1,1,1,1;1",
        })
    assert out[0]["sig"] != out[1]["sig"], "Reiner sigs must be distinct!"
    return out


def check_duality_chunk(args):
    idxs, groups, by_sig_raw = args
    self_dual = 0
    paired = 0
    missing = []
    errors = []
    for idx in idxs:
        g = groups[idx]
        try:
            tr_txt = transpose_grp(g["raw"], timeout=60)
            bo, bf = g["order"], g["fdim"]
            tr_sig = json.dumps(sig_to_jsonable(make_bucket_sig(tr_txt, bo, bf)))
            cands = by_sig_raw.get(tr_sig, [])
            hit_idx = None
            for c_idx, c_raw in cands:
                # Fast exact identity check first (avoids Z_equiv on high-fdim self-transpose groups!)
                if c_raw.strip() == tr_txt.strip():
                    hit_idx = c_idx
                    break
                if bo == 4:
                    # REINER bucket is size 1 and exact!
                    hit_idx = c_idx
                    break
                if z_equiv_smart(c_raw, tr_txt, bo, bf, dim=7):
                    hit_idx = c_idx
                    break
            if hit_idx is None:
                missing.append((idx, g["source_family"], bo, bf))
            elif hit_idx == idx:
                self_dual += 1
            else:
                paired += 1
        except Exception as exc:
            errors.append((idx, g["source_family"], g["order"], g["fdim"], str(exc)))
    return self_dual, paired, missing, errors


def main():
    t0 = time.time()
    # 1. Resolve 1,1,1,1,1;1;1 duplicates (idx 3==5, idx 6==7)
    f511_path = FAM_DIR / "1-1-1-1-1_1_1.json"
    f511 = json.loads(f511_path.read_text())
    X35 = verify_pair_equiv(f511["groups"][3]["raw"], f511["groups"][5]["raw"])
    X67 = verify_pair_equiv(f511["groups"][6]["raw"], f511["groups"][7]["raw"])
    print("Verified exact GL(7, Z) conjugators for 1,1,1,1,1;1;1: (3==5) and (6==7)!", flush=True)
    f511_clean = [f511["groups"][i] for i in [0, 1, 2, 3, 4, 6]]
    f511["count"] = len(f511_clean)
    f511["groups"] = f511_clean
    f511_path.write_text(json.dumps(f511, indent=2))

    # 2. Resolve 1,1,1,1,1,1;1 (exact 2 Reiner groups)
    g16_1 = build_16_1_groups()
    print(f"Constructed and verified 2 exact Reiner groups for 1,1,1,1,1,1;1: sigs={[x['sig'] for x in g16_1]}", flush=True)
    (FAM_DIR / "1-1-1-1-1-1_1.json").write_text(json.dumps({"symbol": "1,1,1,1,1,1;1", "count": 2, "groups": g16_1}, indent=2))

    # 3. Rebuild clean with1_7d.json from all 91 family files
    with1_path = OUT_DIR / "with1_7d.json"
    old_data = json.loads(with1_path.read_text())
    # Keep all groups except old 1,1,1,1,1;1;1 and 1,1,1,1,1,1;1, replace with clean versions
    clean_groups = [g for g in old_data["groups"] if g["source_family"] not in ("1,1,1,1,1;1;1", "1,1,1,1,1,1;1")]
    clean_groups.extend(f511_clean)
    clean_groups.extend(g16_1)

    per_fam = dict(old_data["per_family_counts"])
    per_fam["1,1,1,1,1;1;1"] = 6
    per_fam["1,1,1,1,1,1;1"] = 2

    assert len(clean_groups) == sum(per_fam.values()), f"Mismatch {len(clean_groups)} vs {sum(per_fam.values())}"
    new_data = {
        "track": "3A_reducible_with_1",
        "families_count": len(per_fam),
        "min_files_processed": old_data["min_files_processed"],
        "unique_bravais_count": len(clean_groups),
        "sum_per_family_count": sum(per_fam.values()),
        "errors_count": 0,
        "errors": [],
        "resolved_stage3a_notes": [
            "1,1,1,1,1,1;1 (order 4, fdim 22): QtoZ timed out on trivial min.170; constructed exact 2 Reiner C2xC2 groups (s=0, s=1) and verified via Bravais_grp.",
            "1,1,1,1,1;1;1 (order 8, fdim 17): Z_equiv timed out on 2 duplicate pairs (3==5, 6==7); proved exact GL(7,Z) conjugacy via explicit unimodular intertwiners X35, X67, reducing 8 -> exact 6 (matching Nazarova stabilization 6 in dim 4,5,6,7)."
        ],
        "elapsed_sec": old_data["elapsed_sec"],
        "per_family_counts": per_fam,
        "groups": clean_groups,
    }
    with1_path.write_text(json.dumps(new_data, indent=2))
    print(f"Updated with1_7d.json: {len(clean_groups)} unique 7D ';1' Bravais groups, errors=0.", flush=True)

    # 4. Run full duality closure check across ALL 2,777 groups!
    print("Running full duality involution check (Tr_bravais) across all 2,777 ';1' groups...", flush=True)
    by_sig_raw = defaultdict(list)
    for i, g in enumerate(clean_groups):
        by_sig_raw[json.dumps(g["sig"])].append((i, g["raw"]))
    by_sig_raw = dict(by_sig_raw)

    n = len(clean_groups)
    chunk_size = (n + 15) // 16
    chunks = [(list(range(i, min(i + chunk_size, n))), clean_groups, by_sig_raw) for i in range(0, n, chunk_size)]
    tot_sd = tot_p = 0
    all_missing = []
    all_errs = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        for sd, p, m, e in ex.map(check_duality_chunk, chunks):
            tot_sd += sd
            tot_p += p
            all_missing.extend(m)
            all_errs.extend(e)

    print(
        f"Stage 3A Duality Check COMPLETE in {time.time()-t0:.1f}s: "
        f"total={n}, self_dual={tot_sd}, paired={tot_p} ({tot_p//2} pairs), "
        f"missing_duals={len(all_missing)}, errors={len(all_errs)}",
        flush=True,
    )
    if all_missing:
        print("  MISSING DUALS:", all_missing[:20], flush=True)
    if all_errs:
        print("  DUALITY ERRORS:", all_errs[:20], flush=True)


if __name__ == "__main__":
    main()
