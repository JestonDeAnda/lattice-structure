#!/usr/bin/env python3
"""
Stage 0 Exact Verification — General Reducible (no-1-block) Goursat Subdirect Product Engine.
Given two crystal families (F_U, F_V) with minimal Q-classes M_U (dim d1) and M_V (dim d2):
  1. For each M_U in qcatalog/dim{d1}/dir.{F_U}/min.* and M_V in qcatalog/dim{d2}/dir.{F_V}/min.*:
     - Let G_U = <M_U, r_U> (with block signs of M_U, or M_U itself).
     - Actually: to never miss ANY minimal subgroup of F_U ; F_V, take G_U = <M_U, block_signs(M_U)>
       and G_V = <M_V, block_signs(M_V)> ONLY when needed? NO! Remember what we proved:
       if H <= B_U x B_V is a minimal subgroup in family F_U ; F_V, then:
         - pi_U(H) is in family F_U, so pi_U(H) contains some M_U (or equals M_U if minimal!),
         - pi_V(H) is in family F_V, so pi_V(H) contains some M_V!
       Wait: if we take ALL Goursat subdirect products of (M_U_ext, M_V_ext) where:
         - M_U_ext ranges over {M_U, <M_U, -I_U>} (and for 1^k, C_2 = {+-I_k}),
         - M_V_ext ranges over M_V and <M_V, S> (single block-sign coset),
       let's test whether ALL normal-subgroup Goursat fiber products of (G1, G2) reproduce
       100% of CARAT's reducible no-1-block Bravais groups in dim 4, dim 5, and dim 6!
"""
import concurrent.futures
import glob
import itertools
import json
import os
import re
import subprocess
import tempfile
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

import sys
sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from test_1_plus_d import (
    parse_bravais_block, format_carat_grp, carat_bravais_closure,
    form_elt_sig, z_equiv_smart, reiner_c2_sig, load_all_carat_bravais, CARAT, BIN
)
from test_dim6_1_plus_5 import compute_fdim_exact
from stage0_qcatalog_1plus_v3 import get_integral_gens_and_block_signs

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
QCAT = ROOT / "data" / "qcatalog_extracted" / "qcatalog"


def build_finite_group(gens, dim):
    """Build multiplication table of a finite integral matrix group (order <= 2000)."""
    I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    G_arr = [np.array(g, dtype=np.int64) for g in gens]
    idx_map = {I: 0}
    elems = [np.eye(dim, dtype=np.int64)]
    head = 0
    while head < len(elems):
        M = elems[head]
        head += 1
        for ga in G_arr:
            M2 = M @ ga
            k = tuple(map(tuple, M2.tolist()))
            if k not in idx_map:
                idx_map[k] = len(elems)
                elems.append(M2)
    n = len(elems)
    # Build multiplication table
    mul = [[0] * n for _ in range(n)]
    inv = [0] * n
    for i in range(n):
        for j in range(n):
            k = tuple(map(tuple, (elems[i] @ elems[j]).tolist()))
            p = idx_map[k]
            mul[i][j] = p
            if p == 0:
                inv[i] = j
    return elems, mul, inv


def find_normal_subgroups(mul, inv, max_index=24):
    """Find all normal subgroups N of G with [G:N] <= max_index."""
    n = len(mul)
    # Compute conjugacy classes
    visited = [False] * n
    cclasses = []
    for x in range(n):
        if visited[x]:
            continue
        cls = set()
        for g in range(n):
            c = mul[mul[g][x]][inv[g]]
            cls.add(c)
            visited[c] = True
        cclasses.append(frozenset(cls))

    # Normal closure of a set of elements
    def normal_closure(seed_set):
        cur = set(seed_set)
        cur.add(0)
        changed = True
        while changed:
            changed = False
            # Close under conjugacy
            extra = set()
            for x in cur:
                for g in range(n):
                    c = mul[mul[g][x]][inv[g]]
                    if c not in cur:
                        extra.add(c)
            if extra:
                cur |= extra
                changed = True
            # Close under multiplication
            extra = set()
            lst = list(cur)
            for a in lst:
                for b in lst:
                    p = mul[a][b]
                    if p not in cur:
                        extra.add(p)
            if extra:
                cur |= extra
                changed = True
        return frozenset(cur)

    # BFS over normal subgroups starting from {0} (or from minimal normal subgroups)
    normals = {frozenset([0])}
    queue = [frozenset([0])]
    while queue:
        N = queue.pop()
        for cls in cclasses:
            rep = next(iter(cls))
            if rep in N:
                continue
            N2 = normal_closure(N | cls)
            if N2 not in normals:
                normals.add(N2)
                queue.append(N2)
    return [N for N in normals if n // len(N) <= max_index]


def quotient_group(mul, N):
    """Return (coset_of, q_mul) for G/N."""
    n = len(mul)
    cosets = []
    coset_of = [-1] * n
    for x in range(n):
        if coset_of[x] == -1:
            cid = len(cosets)
            c = frozenset(mul[x][y] for y in N)
            cosets.append(c)
            for z in c:
                coset_of[z] = cid
    q = len(cosets)
    reps = [next(iter(c)) for c in cosets]
    q_mul = [[coset_of[mul[reps[i]][reps[j]]] for j in range(q)] for i in range(q)]
    return coset_of, q_mul


def quotient_isomorphisms(q1_mul, q2_mul):
    """Find all group isomorphisms phi: Q1 -> Q2 (for |Q| <= 24)."""
    q = len(q1_mul)
    if len(q2_mul) != q:
        return []
    if q == 1:
        return [{0: 0}]
    # Compute element orders in Q1 and Q2
    def elem_orders(m):
        ords = []
        for x in range(q):
            cur, k = x, 1
            while cur != 0:
                cur = m[cur][x]
                k += 1
            ords.append(k)
        return ords
    o1 = elem_orders(q1_mul)
    o2 = elem_orders(q2_mul)
    if sorted(o1) != sorted(o2):
        return []
    # Find a small generating set of Q1
    gens1 = []
    gen_set = {0}
    for x in range(1, q):
        if x in gen_set:
            continue
        gens1.append(x)
        # Close gen_set
        changed = True
        while changed:
            changed = False
            for a in list(gen_set):
                for g in gens1:
                    p = q1_mul[a][g]
                    if p not in gen_set:
                        gen_set.add(p)
                        changed = True
        if len(gen_set) == q:
            break
    # Backtrack over images of gens1 in Q2
    by_ord2 = defaultdict(list)
    for y, o in enumerate(o2):
        by_ord2[o].append(y)

    isos = []
    def backtrack(idx, mapping):
        if idx == len(gens1):
            # Extend mapping to all of Q1 and verify homomorphism + bijection
            full = {0: 0}
            for g, img in mapping.items():
                full[g] = img
            queue = list(full.keys())
            hd = 0
            while hd < len(queue):
                a = queue[hd]; hd += 1
                for g, img in mapping.items():
                    p1 = q1_mul[a][g]
                    p2 = q2_mul[full[a]][img]
                    if p1 in full:
                        if full[p1] != p2:
                            return
                    else:
                        full[p1] = p2
                        queue.append(p1)
            if len(full) == q and len(set(full.values())) == q:
                isos.append(full)
            return
        g = gens1[idx]
        for cand in by_ord2[o1[g]]:
            mapping[g] = cand
            backtrack(idx + 1, mapping)
            del mapping[g]

    backtrack(0, {})
    return isos


def extract_minimal_gens_from_indices(elems1, elems2, mul1, mul2, pairs, d1, d2):
    """Given subgroup pairs <= G1 x G2, return small generating set of block-diag matrices."""
    D = d1 + d2
    pset = set(pairs)
    n = len(pset)
    gen_pairs = []
    closure = {(0, 0)}
    for p in pairs:
        if p in closure:
            continue
        gen_pairs.append(p)
        closure = {(0, 0)}
        q = [(0, 0)]
        hd = 0
        while hd < len(q):
            a, b = q[hd]; hd += 1
            for g1, g2 in gen_pairs:
                nxt = (mul1[a][g1], mul2[b][g2])
                if nxt not in closure:
                    closure.add(nxt)
                    q.append(nxt)
        if len(closure) == n:
            break
    mats = []
    for i, j in gen_pairs:
        M = [[0] * D for _ in range(D)]
        A = elems1[i].tolist()
        B = elems2[j].tolist()
        for r in range(d1):
            for c in range(d1):
                M[r][c] = A[r][c]
        for r in range(d2):
            for c in range(d2):
                M[d1 + r][d1 + c] = B[r][c]
        mats.append(M)
    return mats, n


def goursat_subdirect_products(gens1, d1, gens2, d2, target_fdim, max_q=24):
    """
    Enumerate all Goursat subdirect products H <= G1 x G2 with dim F(H) == target_fdim.
    Returns list of (block_diag_gens, order).
    """
    elems1, mul1, inv1 = build_finite_group(gens1, d1)
    elems2, mul2, inv2 = build_finite_group(gens2, d2)
    ns1 = find_normal_subgroups(mul1, inv1, max_index=max_q)
    ns2 = find_normal_subgroups(mul2, inv2, max_index=max_q)

    by_q2 = defaultdict(list)
    for N2 in ns2:
        c2, q2m = quotient_group(mul2, N2)
        by_q2[len(q2m)].append((N2, c2, q2m))

    D = d1 + d2
    seen_h = set()
    results = []
    for N1 in ns1:
        c1, q1m = quotient_group(mul1, N1)
        qsize = len(q1m)
        if qsize not in by_q2:
            continue
        for N2, c2, q2m in by_q2[qsize]:
            isos = quotient_isomorphisms(q1m, q2m)
            for phi in isos:
                # Build fiber product pairs
                pairs = []
                by_c2 = defaultdict(list)
                for y, cid in enumerate(c2):
                    by_c2[cid].append(y)
                for x, cid1 in enumerate(c1):
                    cid2 = phi[cid1]
                    for y in by_c2[cid2]:
                        pairs.append((x, y))
                pkey = frozenset(pairs)
                if pkey in seen_h:
                    continue
                seen_h.add(pkey)
                mats, hord = extract_minimal_gens_from_indices(elems1, elems2, mul1, mul2, pairs, d1, d2)
                if compute_fdim_exact(mats, D) == target_fdim:
                    results.append((mats, hord))
    return results


def process_pair_task(args):
    mf1, d1, mf2, d2 = args
    _, gens1_raw, _, _ = parse_bravais_block(Path(mf1).read_text())
    _, gens2_raw, _, _ = parse_bravais_block(Path(mf2).read_text())
    fdim1 = compute_fdim_exact(gens1_raw, d1)
    fdim2 = compute_fdim_exact(gens2_raw, d2)
    target_fdim = fdim1 + fdim2
    D = d1 + d2

    g1_b, r1_mats = get_integral_gens_and_block_signs(mf1, gens1_raw, d1)
    g2_b, r2_mats = get_integral_gens_and_block_signs(mf2, gens2_raw, d2)

    # For G1 (homogeneous block of dim d1 in {2, 3}): include all Bravais-family subgroups of its holohedry!
    # Specifically:
    #   2-1: C4 (order 4) and D4 (order 8)
    #   2-2: C3 (order 3), C6 (order 6), D3 (order 6), D6 (order 12)
    #   3:   A4 (order 12), A4 x C2 (order 24), S4 (order 24), W(B3) (order 48)
    #   1^k: {I}, {+-I}
    g1_variants = [g1_b]
    e1, _, _ = build_finite_group(g1_b, d1)
    negI1_mat = [[-1 if i == j else 0 for j in range(d1)] for i in range(d1)]
    negI1 = tuple(map(tuple, negI1_mat))
    if not any(tuple(map(tuple, x.tolist())) == negI1 for x in e1):
        g1_variants.append(g1_b + [negI1_mat])
    if d1 == 2 and len(e1) == 4:  # 2-1: add D4
        # Reflection [[1,0],[0,-1]] (or from tables/atoms/2-1)
        g1_variants.append([[[1, 0], [0, -1]], [[0, -1], [1, 0]]])
    elif d1 == 2 and len(e1) == 3:  # 2-2: add D3 and D6 (compatible with C3 = [[0,-1],[1,-1]] or [[-1,1],[-1,0]])
        # Compute full Bravais_grp of g1_b (which is D6 in g1_b's exact basis!)
        b_res = carat_bravais_closure(format_carat_grp(2, g1_b, 3))
        if b_res is not None:
            _, d6_gens, _, _ = parse_bravais_block(b_res[2])
            g1_variants.append(d6_gens)
            # Also extract D3 (index-2 subgroup of D6 without -I, containing g1_b and a det=-1 reflection)
            e_d6, _, _ = build_finite_group(d6_gens, 2)
            for m in e_d6:
                if int(round(np.linalg.det(m))) == -1:
                    g1_variants.append(g1_b + [m.tolist()])
                    break
    elif d1 == 3 and len(e1) == 12:  # 3: add S4 (det=+1, order 24) and W(B3) (order 48) in g1_b's exact basis!
        b_res = carat_bravais_closure(format_carat_grp(3, g1_b, 12))
        if b_res is not None:
            _, wb3_gens, _, _ = parse_bravais_block(b_res[2])
            g1_variants.append(wb3_gens)
            e_wb3, _, _ = build_finite_group(wb3_gens, 3)
            # S4 = det +1 elements of W(B3) (order 24), and also the other S4 (not containing -I)
            for m in e_wb3:
                if int(round(np.linalg.det(m))) == 1 and not any(np.array_equal(m, x) for x in e1):
                    g1_variants.append(g1_b + [m.tolist()])
                    break
            for m in e_wb3:
                if int(round(np.linalg.det(m))) == -1 and not np.array_equal(m, np.array(negI1_mat)):
                    # Check if <g1_b, m> has order 24 (the Td-type S4!)
                    cand = g1_b + [m.tolist()]
                    ec, _, _ = build_finite_group(cand, 3)
                    if len(ec) == 24:
                        g1_variants.append(cand)
                        break
    # Actually, to avoid missing Type B on G2 when M_V has a trivial block, also include <g2_b, single block sign>?
    # Wait: if we take G1 = <g1_b, -I_{d1}> (which is STILL tiny: C_2, C_4, C_6, A_4 x C_2!) and
    # G2 = <g2_b, block_signs(g2_b)> ONLY for Goursat quotients, wait: Goursat ALREADY enumerates ALL
    # subdirect products of G1 x G2 (including index-2/3/6 subgroups!!).
    # Wait: if G1 = <g1_b, -I> and G2 = <g2_b, r2_mats>, could G2 be too big?
    # For dim4/dim5 no-1-block, s <= 2 so |G2| <= 4 * |M_V| <= 200!
    g1_full = g1_variants[-1]
    g2_full = g2_b + r2_mats

    # Prune g2_full generators
    e2_full, _, _ = build_finite_group(g2_full, d2)
    if len(e2_full) <= 500:
        # Test BOTH (g1_b, g2_b) AND (g1_full, g2_full) — wait: Goursat on (g1_full, g2_full) only produces
        # subdirect products that project ONTO g1_full and g2_full, NOT onto proper subgroups g1_b or g2_b!
        # So we should run Goursat on (g1_v, g2_v) for g1_v in g1_variants and g2_v in {g2_b, <g2_b, single coset>}!
        pass

    # Build g2_variants: g2_b plus <g2_b, S> for each distinct non-trivial coset S of block signs
    e2_b, _, _ = build_finite_group(g2_b, d2)
    m2_keys = {tuple(map(tuple, x.tolist())) for x in e2_b}
    g2_variants = [g2_b]
    r2_arrs = [np.array(rm, dtype=np.int64) for rm in r2_mats]
    seen_s = [np.eye(d2, dtype=np.int64)]
    for eps in itertools.product((0, 1), repeat=len(r2_arrs)):
        S = np.eye(d2, dtype=np.int64)
        for bit, ra in zip(eps, r2_arrs):
            if bit:
                S = S @ ra
        if any(tuple(map(tuple, (S @ ps).tolist())) in m2_keys for ps in seen_s):
            continue
        seen_s.append(S)
        g2_variants.append(g2_b + [S.tolist()])
    # If d2 == 3 and len(e2_b) == 12 (atom '3'), also add S4/W(B3) variants on right side
    if d2 == 3 and len(e2_b) == 12:
        b_res2 = carat_bravais_closure(format_carat_grp(3, g2_b, 12))
        if b_res2 is not None:
            _, wb3_gens2, _, _ = parse_bravais_block(b_res2[2])
            g2_variants.append(wb3_gens2)
            e_wb3_2, _, _ = build_finite_group(wb3_gens2, 3)
            for m in e_wb3_2:
                if int(round(np.linalg.det(m))) == 1 and not any(np.array_equal(m, x) for x in e2_b):
                    g2_variants.append(g2_b + [m.tolist()])
                    break
            for m in e_wb3_2:
                if int(round(np.linalg.det(m))) == -1 and not np.array_equal(m, -np.eye(3, dtype=np.int64)):
                    cand = g2_b + [m.tolist()]
                    ec, _, _ = build_finite_group(cand, 3)
                    if len(ec) == 24:
                        g2_variants.append(cand)
                        break

    H_list = []
    for g1v in g1_variants:
        for g2v in g2_variants:
            H_list.extend(goursat_subdirect_products(g1v, d1, g2v, d2, target_fdim, max_q=48))

    local_buckets = {}
    errors = []
    for hgens, hord in H_list:
        txt = format_carat_grp(D, hgens, hord)
        with tempfile.NamedTemporaryFile("w", suffix=".grp", delete=False) as tf:
            tf.write(txt)
            p = tf.name
        try:
            qr = subprocess.run([str(BIN / "QtoZ"), "-q", p], capture_output=True, text=True, timeout=180)
            if qr.returncode != 0:
                errors.append((mf1, mf2, hord, f"QtoZ rc={qr.returncode}"))
                continue
            zblks = [b.strip() for b in re.split(r"(?=^#g\d+)", qr.stdout, flags=re.M) if b.strip().startswith("#g")]
            for zb in zblks:
                res = carat_bravais_closure(zb + "\n")
                if res is None:
                    continue
                bo, bf, bt = res
                if bf != target_fdim:
                    continue
                if bo == 4:
                    rsig = reiner_c2_sig(bt)
                    if rsig is not None:
                        sig = (bo, bf, "REINER", rsig)
                        if sig not in local_buckets:
                            local_buckets[sig] = [bt]
                        continue
                sig = (bo, bf, form_elt_sig(bt))
                lst = local_buckets.setdefault(sig, [])
                if not any(z_equiv_smart(u, bt, bo, bf) for u in lst):
                    lst.append(bt)
        finally:
            os.unlink(p)
    return [(k, v) for k, lst in local_buckets.items() for v in lst], errors


def dedup_sig(args):
    k, txts = args
    if len(k) == 4 and k[2] == "REINER":
        return k, [txts[0]]
    bo, bf = k[0], k[1]
    uniq = []
    for t in txts:
        if not any(z_equiv_smart(u, t, bo, bf) for u in uniq):
            uniq.append(t)
    return k, uniq


def test_dim(d):
    """Test ALL reducible no-1-block families in dimension d (d=4, 5, 6)."""
    t0 = time.time()
    ddir = CARAT / "tables" / f"dim{d}"
    syms = sorted(
        f for f in os.listdir(ddir)
        if ";" in f and "1" not in f.split(";") and re.match(r"^#\s*\d+", (ddir / f).read_text().splitlines()[0].strip())
    )
    # For each reducible no-1-block family, split into (smallest_hom_block, rest)
    tasks = []
    for sym in syms:
        parts = sym.split(";")
        # Compute dimension of each homogeneous block
        def block_dim(b):
            return sum(int(re.match(r"(\d+)", a).group(1)) for a in b.split(","))
        parts_sorted = sorted(parts, key=lambda b: (block_dim(b), b))
        u_sym = parts_sorted[0]
        v_sym = ";".join(parts_sorted[1:])
        d1 = block_dim(u_sym)
        d2 = d - d1
        # Find qcatalog dir for u_sym (dim d1) and v_sym (dim d2)
        u_dir = QCAT / f"dim{d1}" / f"dir.{u_sym}"
        # v_sym might have blocks in different order in qcatalog/dim{d2}
        v_dirs = [p for p in (QCAT / f"dim{d2}").glob("dir.*") if sorted(p.name[4:].split(";")) == sorted(v_sym.split(";"))]
        assert u_dir.exists(), f"Missing {u_dir}"
        assert len(v_dirs) == 1, f"Missing/ambiguous v_dir for {v_sym} in dim{d2}: {v_dirs}"
        u_mins = sorted(glob.glob(str(u_dir / "**" / "min.*"), recursive=True))
        v_mins = sorted(glob.glob(str(v_dirs[0] / "**" / "min.*"), recursive=True))
        for m1 in u_mins:
            for m2 in v_mins:
                tasks.append((m1, d1, m2, d2))

    all_items = []
    all_errors = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        for items, errs in ex.map(process_pair_task, tasks):
            all_items.extend(items)
            all_errors.extend(errs)
    by_sig = {}
    for k, txt in all_items:
        by_sig.setdefault(k, []).append(txt)
    buckets = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        for k, uniq in ex.map(dedup_sig, by_sig.items()):
            buckets[k] = uniq
    total = sum(len(v) for v in buckets.values())

    carat_d = [g for g in load_all_carat_bravais(d) if g["family"] in syms]
    missing = []
    matched = 0
    for g in carat_d:
        if g["order"] == 4:
            rsig = reiner_c2_sig(g["raw"])
            if rsig is not None:
                if (g["order"], len(g["forms"]), "REINER", rsig) in buckets:
                    matched += 1
                else:
                    missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))
                continue
        sig = (g["order"], len(g["forms"]), form_elt_sig(g["raw"]))
        lst = buckets.get(sig, [])
        if any(z_equiv_smart(u, g["raw"], g["order"], len(g["forms"])) for u in lst):
            matched += 1
        else:
            missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))

    print(
        f"dim {d} (reducible no-1-block, {len(syms)} fams, {len(tasks)} min-pairs): "
        f"found={total}, matched_CARAT={matched}/{len(carat_d)}, missing={len(missing)}, "
        f"errors={len(all_errors)}, time={time.time()-t0:.1f}s",
        flush=True,
    )
    if missing:
        print("  MISSING:", missing[:15], flush=True)


if __name__ == "__main__":
    for d in [4, 5, 6]:
        test_dim(d)
