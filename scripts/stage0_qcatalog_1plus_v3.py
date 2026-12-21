#!/usr/bin/env python3
"""
Stage 0 Exact Verification (v3 — Exact Minimal Q-class Lift: Type A + Type B):
Given M_V in qcatalog/dim{d-1}/**/min.* (with central primitive idempotents e_1..e_s):
  - Type A (order |M_V|): H_chi = {(chi(h), h) : h in M_V} for all chi: M_V -> {+1, -1}
    with dim F(H_chi) == dim F(M_V) + 1.
  - Type B (order 2|M_V|): H_eps = <(1, M_V), (-1, prod r_j^{eps_j})> for all eps in {0,1}^s
    with dim F(H_eps) == dim F(M_V) + 1.
Run QtoZ + Bravais_grp + Form_elt/Reiner + Z_equiv.
Verify EXACT 0-missing match against CARAT official ';1' counts on dim 2..6: 2, 10, 33, 158, 587.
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
from pathlib import Path
import numpy as np
from sympy import Matrix, Rational
from sympy.matrices.normalforms import hermite_normal_form

import sys
sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from test_1_plus_d import (
    parse_bravais_block, format_carat_grp, carat_bravais_closure,
    form_elt_sig, z_equiv_smart, reiner_c2_sig, load_all_carat_bravais, CARAT, BIN
)
from test_dim6_1_plus_5 import compute_fdim_exact
from stage0_qcatalog_1plus import parse_idem_output

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
QCAT = ROOT / "data" / "qcatalog_extracted" / "qcatalog"


def all_chars_any_group(gens, dim):
    """Find exact order and ALL homomorphisms chi: G -> {+1, -1} (no -I assumption!)."""
    I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    G_gens = [np.array(g, dtype=np.int64) for g in gens]
    k = len(G_gens)
    visited = {I: np.zeros(k, dtype=np.int8)}
    queue = [(np.eye(dim, dtype=np.int64), np.zeros(k, dtype=np.int8))]
    relations = []
    head = 0
    while head < len(queue):
        M, vec = queue[head]
        head += 1
        for gi, g in enumerate(G_gens):
            M2 = M @ g
            v2 = vec.copy()
            v2[gi] ^= 1
            key = tuple(map(tuple, M2.tolist()))
            if key in visited:
                rel = v2 ^ visited[key]
                if np.any(rel):
                    relations.append(rel)
            else:
                visited[key] = v2
                queue.append((M2, v2))
    order = len(visited)
    rel_mat = np.unique(np.array(relations, dtype=np.int8), axis=0) if relations else np.zeros((0, k), dtype=np.int8)
    chis = []
    for bits in itertools.product((0, 1), repeat=k):
        c = np.array(bits, dtype=np.int8)
        if len(rel_mat) and np.any((rel_mat @ c) % 2):
            continue
        chis.append(tuple(1 if b == 0 else -1 for b in bits))
    return order, chis, set(visited.keys())


def get_integral_gens_and_block_signs(mf_path, gens, dim):
    """
    Return (int_gens, int_r_mats) in a common integral basis where every
    central block-sign r_j = I - 2*e_j is integral.
    """
    r = subprocess.run([str(BIN / "Idem"), str(mf_path)], capture_output=True, text=True, timeout=30)
    idems = parse_idem_output(r.stdout, dim) if r.returncode == 0 else []
    if not idems:
        return gens, [[[-1 if i == j else 0 for j in range(dim)] for i in range(dim)]]
    I_sym = Matrix.eye(dim)
    r_mats = [I_sym - 2 * e for e in idems]
    if all(all(x.q == 1 for x in rj) for rj in r_mats):
        int_rs = [[[int(rj[a, b]) for b in range(dim)] for a in range(dim)] for rj in r_mats]
        return gens, int_rs
    # Change basis to L = sum_j e_j(Z^dim) via column HNF
    all_cols = Matrix.hstack(*idems)
    denom = 1
    for x in all_cols:
        denom = int(np.lcm(denom, int(x.q)))
    M_int = Matrix([[int(all_cols[rr, cc] * denom) for cc in range(all_cols.cols)] for rr in range(dim)])
    H = hermite_normal_form(M_int)
    B = H / Rational(denom)
    Binv = B.inv()
    new_gens = []
    for g in gens:
        M = Binv * Matrix(g) * B
        new_gens.append([[int(M[a, b]) for b in range(dim)] for a in range(dim)])
    int_rs = []
    for rj in r_mats:
        M = Binv * rj * B
        int_rs.append([[int(M[a, b]) for b in range(dim)] for a in range(dim)])
    return new_gens, int_rs


def process_min_file_v3(args):
    mf_path, target_d = args
    raw = Path(mf_path).read_text()
    dim, gens, forms, _ = parse_bravais_block(raw)
    assert dim == target_d - 1
    orig_fdim = compute_fdim_exact(gens, dim)
    target_fdim = orig_fdim + 1

    gens_b, r_mats = get_integral_gens_and_block_signs(mf_path, gens, dim)
    ord_m, chis, m_elem_keys = all_chars_any_group(gens_b, dim)

    D = dim + 1
    H_list = []

    # Type A (order = ord_m): {(chi(h), h) : h in M_V}
    type_a_found = False
    for chi in chis:
        h_gens = []
        for g, s in zip(gens_b, chi):
            M = [[s if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
            for r in range(dim):
                for c in range(dim):
                    M[r + 1][c + 1] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) == target_fdim:
            H_list.append((h_gens, ord_m))
            type_a_found = True

    # Type B (order = 2 * ord_m): <(1, M_V), (-1, prod r_j^{eps_j})>
    # Note: if an element s_eps = prod r_j^{eps_j} is already in M_V, then (-1, s_eps) gives
    # C2 x M_V (same as eps = all zeros), so deduplicate by coset s_eps * M_V!
    s_count = len(r_mats)
    r_arrs = [np.array(rm, dtype=np.int64) for rm in r_mats]
    seen_cosets = []
    for eps in itertools.product((0, 1), repeat=s_count):
        S = np.eye(dim, dtype=np.int64)
        for bit, ra in zip(eps, r_arrs):
            if bit:
                S = S @ ra
        dup = False
        for prev_S in seen_cosets:
            prod = tuple(map(tuple, (S @ prev_S).tolist()))
            if prod in m_elem_keys:
                dup = True
                break
        if dup:
            continue
        seen_cosets.append(S)
        # Build <(1, M_V), (-1, S)>
        h_gens = []
        M_inv = [[-1 if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
        S_list = S.tolist()
        for r in range(dim):
            for c in range(dim):
                M_inv[r + 1][c + 1] = S_list[r][c]
        h_gens.append(M_inv)
        for g in gens_b:
            M = [[1 if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
            for r in range(dim):
                for c in range(dim):
                    M[r + 1][c + 1] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) == target_fdim:
            H_list.append((h_gens, 2 * ord_m))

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
                errors.append((mf_path, hord, f"QtoZ rc={qr.returncode}"))
                continue
            zblks = [b.strip() for b in re.split(r"(?=^#g\d+)", qr.stdout, flags=re.M) if b.strip().startswith("#g")]
            for zb in zblks:
                res = carat_bravais_closure(zb + "\n")
                if res is None:
                    errors.append((mf_path, hord, "Bravais_grp failed"))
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


def main():
    expected_with_1 = {2: 2, 3: 10, 4: 33, 5: 158, 6: 587}
    out_dir = ROOT / "data" / "stage0_1d_6d"
    out_dir.mkdir(parents=True, exist_ok=True)
    report = {}

    for d in [2, 3, 4, 5, 6]:
        t0 = time.time()
        min_files = sorted(glob.glob(str(QCAT / f"dim{d-1}" / "**" / "min.*"), recursive=True))
        all_items = []
        all_errors = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
            for items, errs in ex.map(process_min_file_v3, [(mf, d) for mf in min_files]):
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

        carat_d = [g for g in load_all_carat_bravais(d) if "1" in g["family"].split(";")]
        missing = []
        matched_ids = set()
        for g in carat_d:
            if g["order"] == 4:
                rsig = reiner_c2_sig(g["raw"])
                if rsig is not None:
                    sig = (g["order"], len(g["forms"]), "REINER", rsig)
                    if sig in buckets:
                        matched_ids.add((sig, 0))
                    else:
                        missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))
                    continue
            sig = (g["order"], len(g["forms"]), form_elt_sig(g["raw"]))
            lst = buckets.get(sig, [])
            hit = None
            for idx_u, u in enumerate(lst):
                if z_equiv_smart(u, g["raw"], g["order"], len(g["forms"])):
                    hit = idx_u
                    break
            if hit is not None:
                matched_ids.add((sig, hit))
            else:
                missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))

        extra_count = total - len(matched_ids)
        elapsed = time.time() - t0
        print(
            f"dim {d} (v3 TypeA+TypeB -> ;1): min_files={len(min_files)}, "
            f"found={total}, matched_CARAT={len(matched_ids)}/{expected_with_1[d]}, "
            f"missing={len(missing)}, extra={extra_count}, errors={len(all_errors)}, time={elapsed:.1f}s",
            flush=True,
        )
        if missing:
            print("  MISSING:", missing[:15], flush=True)
        report[str(d)] = {
            "min_files": len(min_files),
            "found": total,
            "matched_carat": len(matched_ids),
            "expected_carat": expected_with_1[d],
            "missing": missing,
            "extra_count": extra_count,
            "errors": all_errors,
            "elapsed_sec": round(elapsed, 2),
        }
    (out_dir / "qcatalog_1plus_v3_verification.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
