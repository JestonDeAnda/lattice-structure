#!/usr/bin/env python3
"""
Stage 0 Exact Verification (v2 — with Idem central block-sign completion):
Uses CARAT's qcatalog/dim{d-1}/**/min.* + Idem central block-signs r_j = I - 2*e_j
+ exact Goursat index-1/2 subdirect products with C2 + CARAT QtoZ + Bravais_grp
+ Form_elt/Reiner + Z_equiv to enumerate ALL ';1' Bravais groups in dim 2..6.
Target: EXACT 2/2, 10/10, 33/33, 158/158, 587/587 with ZERO missing!
"""
import concurrent.futures
import glob
import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path
import numpy as np
from sympy import Matrix, Rational

import sys
sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from test_1_plus_d import (
    parse_bravais_block, parse_carat_matrix, all_sign_characters, format_carat_grp,
    carat_bravais_closure, form_elt_sig, z_equiv_smart, reiner_c2_sig,
    load_all_carat_bravais, CARAT, BIN
)
from test_dim6_1_plus_5 import compute_fdim_exact

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
QCAT = ROOT / "data" / "qcatalog_extracted" / "qcatalog"


def parse_idem_output(out_text, dim):
    """
    Parse CARAT Idem stdout into list of SymPy rational matrices e_1, ..., e_s.
    CARAT matrix header can have '/ denom' e.g. '4x4 / 2' or '4d1 / 2' or '4x4'.
    """
    lines = [l.split("%")[0].strip() for l in out_text.splitlines()]
    lines = [l for l in lines if l]
    if not lines or not lines[0].startswith("#"):
        return []
    n_idems = int(lines[0][1:].strip())
    idx = 1
    idems = []
    for _ in range(n_idems):
        mh = lines[idx]
        denom = 1
        if "/" in mh:
            left, right = mh.split("/", 1)
            denom = int(right.strip())
            lines[idx] = left.strip()
        mat, idx = parse_carat_matrix(lines, idx)
        M = Matrix(mat) / Rational(denom)
        idems.append(M)
    return idems


def complete_with_block_signs(mf_path, gens, dim):
    """
    Compute central primitive idempotents e_1..e_s via CARAT Idem.
    Construct an integral Q-basis T adapted to im(e_1) (+) ... (+) im(e_s),
    conjugate gens into T (guaranteed integral? Wait: T^{-1} g T is rational,
    so we can clear denominators via a G-invariant lattice or even simpler:
    since QtoZ only needs an integral matrix group in the same Q-class,
    check if r_j = I - 2*e_j are already integral; if not, compute a common
    <gens, r_1..r_s>-invariant lattice by saturating Z^d under the finite group!).
    """
    r = subprocess.run([str(BIN / "Idem"), str(mf_path)], capture_output=True, text=True, timeout=30)
    idems = parse_idem_output(r.stdout, dim) if r.returncode == 0 else []
    I_sym = Matrix.eye(dim)
    r_mats = []
    for e in idems:
        rj = I_sym - 2 * e
        r_mats.append(rj)
    # Check if all r_mats are integral
    all_int = all(all(x.q == 1 for x in rj) for rj in r_mats)
    if all_int and r_mats:
        int_rs = [[[int(rj[a, b]) for b in range(dim)] for a in range(dim)] for rj in r_mats]
        cand_gens = gens + int_rs
    elif r_mats:
        # Conjugate over Q into an integral lattice invariant under <gens, r_1..r_s>!
        # Basis of im(e_1) (+) ... (+) im(e_s): columns of T
        cols = []
        for e in idems:
            cols.extend(e.columnspace())
        assert len(cols) == dim, f"Idempotent columnspace sum != {dim} for {mf_path}"
        T = Matrix.hstack(*cols)
        # Clear denominators in each column of T
        for c in range(dim):
            lcm_d = 1
            for rr in range(dim):
                lcm_d = int(np.lcm(lcm_d, int(T[rr, c].q)))
            for rr in range(dim):
                T[rr, c] = T[rr, c] * lcm_d
        Tinv = T.inv()
        # In T-basis, every r_j is diagonal +-1 (integral!), and T^{-1} g T is block-diagonal rational.
        # Find an integral sublattice invariant under all T^{-1} g T and r_j by taking the Z-span of
        # the finite orbit of standard basis vectors (or simply multiply by common denom of finite group)!
        # Even simpler: the group <gens> is finite, so sum_{g in G} g(Z^d) is a G-invariant lattice;
        # in original coordinates, L = sum_{eps in {+-1}^s} (prod r_j^{eps_j}) Z^d = sum_{j} e_j(Z^d)
        # is ALREADY invariant under BOTH <gens> AND all r_j!!
        # Let's compute L = Z-span of columns of [e_1, e_2, ..., e_s] using HNF!
        all_cols = Matrix.hstack(*idems)  # dim x (s*dim) rational matrix
        denom = 1
        for x in all_cols:
            denom = int(np.lcm(denom, int(x.q)))
        M_int = Matrix([[int(all_cols[rr, cc] * denom) for cc in range(all_cols.cols)] for rr in range(dim)])
        # Column HNF = row HNF of transpose
        from sympy.matrices.normalforms import hermite_normal_form
        # hermite_normal_form computes column HNF of an integer matrix!
        H = hermite_normal_form(M_int)  # dim x dim (rank dim)
        B = H / Rational(denom)
        Binv = B.inv()
        cand_gens = []
        for g in gens:
            M = Binv * Matrix(g) * B
            assert all(x.q == 1 for x in M), f"Non-integral g in {mf_path}"
            cand_gens.append([[int(M[a, b]) for b in range(dim)] for a in range(dim)])
        for rj in r_mats:
            M = Binv * rj * B
            assert all(x.q == 1 for x in M), f"Non-integral rj in {mf_path}"
            cand_gens.append([[int(M[a, b]) for b in range(dim)] for a in range(dim)])
    else:
        negI = [[-1 if i == j else 0 for j in range(dim)] for i in range(dim)]
        cand_gens = gens + [negI]

    # Close group and compute minimal generating set + exact order
    I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    G_arr = [np.array(g, dtype=np.int64) for g in cand_gens]
    vis = {I}
    q = [np.eye(dim, dtype=np.int64)]
    hd = 0
    while hd < len(q):
        M = q[hd]
        hd += 1
        for ga in G_arr:
            M2 = M @ ga
            k = tuple(map(tuple, M2.tolist()))
            if k not in vis:
                vis.add(k)
                q.append(M2)
    # Prune redundant generators so all_sign_characters has minimal k
    pruned = []
    sub_vis = {I}
    for g in cand_gens:
        k = tuple(map(tuple, g))
        if k in sub_vis:
            continue
        pruned.append(g)
        ga_list = [np.array(x, dtype=np.int64) for x in pruned]
        sub_vis = {I}
        qq = [np.eye(dim, dtype=np.int64)]
        hh = 0
        while hh < len(qq):
            M = qq[hh]
            hh += 1
            for ga in ga_list:
                M2 = M @ ga
                kk = tuple(map(tuple, M2.tolist()))
                if kk not in sub_vis:
                    sub_vis.add(kk)
                    qq.append(M2)
        if len(sub_vis) == len(vis):
            break
    return pruned, len(vis)


def process_min_file_v2(args):
    mf_path, target_d = args
    raw = Path(mf_path).read_text()
    dim, gens, forms, order = parse_bravais_block(raw)
    assert dim == target_d - 1
    orig_fdim = compute_fdim_exact(gens, dim)
    target_fdim = orig_fdim + 1

    gens2, ord2 = complete_with_block_signs(mf_path, gens, dim)
    chis = all_sign_characters(gens2, ord2, dim)

    D = dim + 1
    H_list = []
    # 1) C2 x M_tilde (order 2 * ord2)
    c2_gen = [[-1 if (r == 0 and c == 0) else (1 if r == c else 0) for c in range(D)] for r in range(D)]
    h_full = [c2_gen]
    for g in gens2:
        M = [[1 if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
        for r in range(dim):
            for c in range(dim):
                M[r + 1][c + 1] = g[r][c]
        h_full.append(M)
    H_list.append((h_full, 2 * ord2))

    # 2) All index-2 subdirect products {(chi(h), h)} with chi(-I) = -1 (order ord2)
    for chi, c_negI in chis:
        if c_negI != -1:
            continue
        h_gens = []
        for g, s in zip(gens2, chi):
            M = [[s if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
            for r in range(dim):
                for c in range(dim):
                    M[r + 1][c + 1] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) != target_fdim:
            continue
        H_list.append((h_gens, ord2))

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
            for items, errs in ex.map(process_min_file_v2, [(mf, d) for mf in min_files]):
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
            f"dim {d} (v2 Idem+qcatalog -> ;1): min_files={len(min_files)}, "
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
    (out_dir / "qcatalog_1plus_v2_verification.json").write_text(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
