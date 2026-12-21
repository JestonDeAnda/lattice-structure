#!/usr/bin/env python3
"""
Test 1 + (d-1) SNF centering WITH index-2 form-space-preserving subgroups H = ker(psi)
(and intersections of up to 2 characters) + transpose closure on dim 6 (expected: 587).
"""
import concurrent.futures
import itertools
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path
import numpy as np
from sympy import Matrix

import sys
sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from test_1_plus_d import (
    load_all_carat_bravais, all_sign_characters, compute_K_vectors,
    build_centered_group, format_carat_grp, carat_bravais_closure,
    form_elt_sig, z_equiv_smart, transpose_grp, reiner_c2_sig,
    parse_bravais_block, CARAT, BIN
)


def compute_fdim_exact(gens, dim):
    """Exact dimension of space of G-invariant symmetric forms F (g^T F g = F)."""
    # Sym_dim has dimension dim*(dim+1)//2
    idx_map = {}
    pairs = []
    for i in range(dim):
        for j in range(i, dim):
            idx_map[(i, j)] = len(pairs)
            idx_map[(j, i)] = len(pairs)
            pairs.append((i, j))
    nvars = len(pairs)
    rows = []
    for g in gens:
        for i in range(dim):
            for j in range(i, dim):
                row = [0] * nvars
                for a in range(dim):
                    ga = g[a][i]
                    if ga == 0:
                        continue
                    for b in range(dim):
                        gb = g[b][j]
                        if gb == 0:
                            continue
                        row[idx_map[(a, b)]] += ga * gb
                row[idx_map[(i, j)]] -= 1
                if any(row):
                    rows.append(row)
    if not rows:
        return nvars
    # Use numpy SVD / rank? No, exact integer rank via SymPy or mod-p rank!
    # Mod prime 1000003 rank is 100x faster and exact for small integer entries!
    p = 1000003
    mat = [[x % p for x in r] for r in rows]
    # Gaussian elimination mod p
    rank = 0
    for col in range(nvars):
        piv = None
        for r in range(rank, len(mat)):
            if mat[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        mat[rank], mat[piv] = mat[piv], mat[rank]
        inv = pow(mat[rank][col], p - 2, p)
        prow = [(x * inv) % p for x in mat[rank]]
        mat[rank] = prow
        for r in range(rank + 1, len(mat)):
            f = mat[r][col]
            if f:
                mr = mat[r]
                for c in range(col, nvars):
                    mr[c] = (mr[c] - f * prow[c]) % p
        rank += 1
    return nvars - rank


def get_subgroup_generators(gens, order, dim, keep_predicate):
    """
    Given a finite matrix group G (order <= 100000), enumerate elements via BFS
    and return a small generating set for the subgroup H = {g in G : keep_predicate(word_vec)}.
    """
    I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    G_gens = [np.array(g, dtype=np.int64) for g in gens]
    k = len(G_gens)

    def mat_key(M):
        return tuple(map(tuple, M.tolist()))

    visited = {I: (np.eye(dim, dtype=np.int64), np.zeros(k, dtype=np.int8))}
    queue = [I]
    head = 0
    while head < len(queue):
        key = queue[head]
        M, vec = visited[key]
        head += 1
        for gi, g in enumerate(G_gens):
            M2 = M @ g
            v2 = vec.copy()
            v2[gi] ^= 1
            k2 = mat_key(M2)
            if k2 not in visited:
                visited[k2] = (M2, v2)
                queue.append(k2)
    return visited


def extract_subgroups_with_same_fdim(gens, order, dim, orig_fdim):
    """
    Find all index-1, index-2, and index-4 (intersection of two index-2) subgroups H <= G
    such that -I in H and dim F(H) == orig_fdim.
    Returns list of (sub_gens, sub_order).
    """
    chis = all_sign_characters(gens, order, dim)
    # Characters psi with psi(-I) == +1 define index-2 subgroups containing -I!
    pos_chis = [chi for chi, c_negI in chis if c_negI == 1 and any(s == -1 for s in chi)]
    if not pos_chis:
        return [(gens, order)]

    # Build full group once (for dim <= 5, max order is 3840!)
    visited = get_subgroup_generators(gens, order, dim, None)
    # Map each element to its sign under each pos_chi
    # Actually vec is the mod-2 generator-exponent vector, so chi(M) = prod chi[i]^vec[i]
    pos_bits = [np.array([0 if s == 1 else 1 for s in chi], dtype=np.int8) for chi in pos_chis]

    def build_sub_gens(bit_vecs):
        # Subgroup H = {M in G : dot(vec, b) % 2 == 0 for all b in bit_vecs}
        h_elems = {}
        for key, (M, vec) in visited.items():
            if all(int(np.dot(vec, b) % 2) == 0 for b in bit_vecs):
                h_elems[key] = M
        h_order = len(h_elems)
        # Pick a minimal generating set of H greedily!
        I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
        gen_list = []
        closure = {I: np.eye(dim, dtype=np.int64)}
        for key, M in h_elems.items():
            if key in closure:
                continue
            gen_list.append(M.tolist())
            # Close under gen_list
            q = list(closure.values())
            for g in [np.array(x, dtype=np.int64) for x in gen_list]:
                pass
            # Simple BFS closure of gen_list
            g_arrs = [np.array(x, dtype=np.int64) for x in gen_list]
            closure = {I: np.eye(dim, dtype=np.int64)}
            qq = [np.eye(dim, dtype=np.int64)]
            hd = 0
            while hd < len(qq):
                cur = qq[hd]
                hd += 1
                for ga in g_arrs:
                    nxt = cur @ ga
                    nk = tuple(map(tuple, nxt.tolist()))
                    if nk not in closure:
                        closure[nk] = nxt
                        qq.append(nxt)
            if len(closure) == h_order:
                break
        return gen_list, h_order, frozenset(h_elems.keys())

    subgroups = [(gens, order)]
    seen_sets = {frozenset(visited.keys())}
    # Index-2 subgroups
    valid_idx2 = []
    for b in pos_bits:
        sg, so, hset = build_sub_gens([b])
        if hset in seen_sets:
            continue
        if compute_fdim_exact(sg, dim) == orig_fdim:
            seen_sets.add(hset)
            subgroups.append((sg, so))
            valid_idx2.append(b)
    # Index-4 subgroups (intersections of pairs of valid index-2 subgroups)
    for b1, b2 in itertools.combinations(valid_idx2, 2):
        sg, so, hset = build_sub_gens([b1, b2])
        if hset in seen_sets:
            continue
        if compute_fdim_exact(sg, dim) == orig_fdim:
            seen_sets.add(hset)
            subgroups.append((sg, so))
    return subgroups


def process_bv_extended(bv):
    dim = bv["dim"]
    gens = bv["gens"]
    order = bv["order"]
    orig_fdim = len(bv["forms"])
    target_fdim = orig_fdim + 1
    subgroups = extract_subgroups_with_same_fdim(gens, order, dim, orig_fdim)
    local_buckets = {}
    for sg, so in subgroups:
        chis = all_sign_characters(sg, so, dim)
        for chi, chi_negI in chis:
            vecs = compute_K_vectors(sg, chi, dim)
            for v_num, m in vecs:
                D, ngens, norder = build_centered_group(sg, so, chi, v_num, m, dim)
                gtxt = format_carat_grp(D, ngens, norder)
                res = carat_bravais_closure(gtxt)
                if res is None:
                    continue
                b_order, b_fdim, b_txt = res
                if b_fdim != target_fdim:
                    continue
                for t in (b_txt, transpose_grp(b_txt)):
                    if b_order == 4:
                        rsig = reiner_c2_sig(t)
                        if rsig is not None:
                            sig = (b_order, b_fdim, "REINER", rsig)
                            if sig not in local_buckets:
                                local_buckets[sig] = [t]
                            continue
                    sig = (b_order, b_fdim, form_elt_sig(t))
                    lst = local_buckets.setdefault(sig, [])
                    if not any(z_equiv_smart(u, t, b_order, b_fdim) for u in lst):
                        lst.append(t)
    return [(k, v) for k, lst in local_buckets.items() for v in lst]


def dedup_sig(args):
    k, txts = args
    if len(k) == 4 and k[2] == "REINER":
        return k, [txts[0]]
    b_order, b_fdim = k[0], k[1]
    uniq = []
    for t in txts:
        if not any(z_equiv_smart(u, t, b_order, b_fdim) for u in uniq):
            uniq.append(t)
    return k, uniq


def main():
    t0 = time.time()
    bvs = load_all_carat_bravais(5)
    all_items = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        for items in ex.map(process_bv_extended, bvs):
            all_items.extend(items)
    by_sig = {}
    for k, txt in all_items:
        by_sig.setdefault(k, []).append(txt)
    buckets = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        for k, uniq in ex.map(dedup_sig, by_sig.items()):
            buckets[k] = uniq
    total = sum(len(v) for v in buckets.values())
    print(f"dim 6 (1 + 5, extended with idx-2/4 subgroups + transpose): found {total} (expected 587) in {time.time()-t0:.1f}s", flush=True)

    # Exact verification against CARAT dim6 ';1'
    d6 = [g for g in load_all_carat_bravais(6) if "1" in g["family"].split(";")]
    missing = []
    for g in d6:
        if g["order"] == 4:
            rsig = reiner_c2_sig(g["raw"])
            if rsig is not None:
                sig = (g["order"], len(g["forms"]), "REINER", rsig)
                if sig not in buckets:
                    missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))
                continue
        sig = (g["order"], len(g["forms"]), form_elt_sig(g["raw"]))
        lst = buckets.get(sig, [])
        if not any(z_equiv_smart(u, g["raw"], g["order"], len(g["forms"])) for u in lst):
            missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))
    print(f"MISSING vs CARAT 587: {len(missing)}", flush=True)
    for m in missing:
        print("  ", m, flush=True)


if __name__ == "__main__":
    main()
