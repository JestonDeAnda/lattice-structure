#!/usr/bin/env python3
"""
Fast & exact 1 + (d-1) SNF centering + transpose closure benchmark on dim 2..6
using Form_elt invariant bucketing + CARAT Z_equiv.
"""
import concurrent.futures
import itertools
import json
import math
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path
import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import smith_normal_decomp

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
CARAT = ROOT / "tools" / "carat"
BIN = CARAT / "bin"


def factor_str(n: int) -> str:
    if n <= 1:
        return "1 = 1"
    orig = n
    parts = []
    p = 2
    while p * p <= n:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        if e:
            parts.append(f"{p}^{e}")
        p += 1 if p == 2 else 2
    if n > 1:
        parts.append(f"{n}^1")
    return " * ".join(parts) + f" = {orig}"


def parse_carat_matrix(lines, idx):
    mh = lines[idx]
    idx += 1
    if "d0" in mh:
        d = int(mh.split("d")[0].strip())
        val = int(lines[idx].split()[0])
        idx += 1
        return [[val if i == j else 0 for j in range(d)] for i in range(d)], idx
    if "d1" in mh:
        d = int(mh.split("d")[0].strip())
        vals = []
        while len(vals) < d:
            vals.extend(int(x) for x in lines[idx].split())
            idx += 1
        return [[vals[i] if i == j else 0 for j in range(d)] for i in range(d)], idx
    if "x0" in mh:
        d = int(mh.split("x")[0].strip())
        nums = []
        need = d * (d + 1) // 2
        while len(nums) < need:
            nums.extend(int(x) for x in lines[idx].split())
            idx += 1
        mat = [[0] * d for _ in range(d)]
        pos = 0
        for r in range(d):
            for c in range(r + 1):
                mat[r][c] = nums[pos]
                mat[c][r] = nums[pos]
                pos += 1
        return mat, idx
    m = re.match(r"(\d+)\s*(?:x\s*(\d+))?", mh)
    r = int(m.group(1))
    c = int(m.group(2)) if m.group(2) else r
    nums = []
    while len(nums) < r * c:
        nums.extend(int(x) for x in lines[idx].split())
        idx += 1
    return [nums[i * c : (i + 1) * c] for i in range(r)], idx


def parse_bravais_block(blk_text):
    lines = [l.split("%")[0].strip() for l in blk_text.splitlines()]
    lines = [l for l in lines if l]
    hdr = lines[0]
    ng = int(re.search(r"g(\d+)", hdr).group(1))
    nf = int(re.search(r"f(\d+)", hdr).group(1)) if re.search(r"f(\d+)", hdr) else 0
    idx = 1
    gens = []
    for _ in range(ng):
        mat, idx = parse_carat_matrix(lines, idx)
        gens.append(mat)
    forms = []
    for _ in range(nf):
        mat, idx = parse_carat_matrix(lines, idx)
        forms.append(mat)
    order = None
    for l in reversed(lines):
        m = re.search(r"=\s*(\d+)", l)
        if m:
            order = int(m.group(1))
            break
    dim = len(gens[0])
    return dim, gens, forms, order


def load_all_carat_bravais(dim: int):
    ddir = CARAT / "tables" / f"dim{dim}"
    syms = sorted(
        f for f in os.listdir(ddir)
        if re.match(r"^#\s*\d+", (ddir / f).read_text().splitlines()[0].strip())
    )
    groups = []
    for sym in syms:
        p = subprocess.run([str(BIN / "Datei")], input=f"{sym}\ny\nstdout\na\n", capture_output=True, text=True, cwd=str(CARAT))
        blks = re.findall(r"(#g\d+.*?)(?=#g\d+|\Z)", p.stdout, flags=re.S)
        for i, b in enumerate(blks):
            d, gens, forms, order = parse_bravais_block(b)
            groups.append({
                "family": sym,
                "idx": i,
                "dim": d,
                "gens": gens,
                "forms": forms,
                "order": order,
                "raw": b.strip(),
            })
    return groups


def all_sign_characters(gens, order, dim):
    I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    negI = tuple(tuple(-1 if i == j else 0 for j in range(dim)) for i in range(dim))
    G_gens = [np.array(g, dtype=np.int64) for g in gens]
    k = len(G_gens)

    def mat_key(M):
        return tuple(map(tuple, M.tolist()))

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
            key = mat_key(M2)
            if key in visited:
                rel = v2 ^ visited[key]
                if np.any(rel):
                    relations.append(rel)
            else:
                visited[key] = v2
                queue.append((M2, v2))
    assert len(visited) == order, f"BFS order {len(visited)} != {order}"
    assert negI in visited, "-I not in Bravais group!"
    negI_vec = visited[negI]

    if relations:
        rel_mat = np.unique(np.array(relations, dtype=np.int8), axis=0)
    else:
        rel_mat = np.zeros((0, k), dtype=np.int8)

    valid_chis = []
    for bits in itertools.product((0, 1), repeat=k):
        c = np.array(bits, dtype=np.int8)
        if len(rel_mat) and np.any((rel_mat @ c) % 2):
            continue
        chi_negI = -1 if int(np.dot(negI_vec, c) % 2) == 1 else 1
        valid_chis.append((tuple(1 if b == 0 else -1 for b in bits), chi_negI))
    return valid_chis


def compute_K_vectors(gens, chi, dim):
    blocks = []
    for g, s in zip(gens, chi):
        M = [[g[r][c] - (s if r == c else 0) for c in range(dim)] for r in range(dim)]
        blocks.extend(M)
    A = Matrix(blocks)
    if A.rank() < dim:
        return []
    S, U, V = smith_normal_decomp(A)
    diag = [abs(int(S[i, i])) for i in range(dim)]
    factors = []
    for i, s in enumerate(diag):
        if s > 1:
            col = [int(V[r, i]) for r in range(dim)]
            factors.append((col, s))
    if not factors:
        return [([0] * dim, 1)]

    lcm_s = 1
    for _, s in factors:
        lcm_s = math.lcm(lcm_s, s)
    seen = set()
    vecs = []
    for coeffs in itertools.product(*(range(s) for _, s in factors)):
        num = [0] * dim
        for c, (col, s) in zip(coeffs, factors):
            mul = lcm_s // s
            for r in range(dim):
                num[r] = (num[r] + c * col[r] * mul) % lcm_s
        g = lcm_s
        for x in num:
            g = math.gcd(g, x)
        m = lcm_s // g
        red = tuple((x // g) % m for x in num)
        neg = tuple((-x) % m for x in red)
        canon = min(red, neg)
        if (m, canon) not in seen:
            seen.add((m, canon))
            vecs.append((list(canon), m))
    return vecs


def build_centered_group(gens, order, chi, v_num, m, dim):
    D = dim + 1
    B_num = [[0] * D for _ in range(D)]
    B_num[0][0] = 1
    for i in range(dim):
        B_num[i + 1][0] = v_num[i]
        B_num[i + 1][i + 1] = m
    B_inv = [[0] * D for _ in range(D)]
    B_inv[0][0] = m
    for i in range(dim):
        B_inv[i + 1][0] = -v_num[i]
        B_inv[i + 1][i + 1] = 1

    B_np = np.array(B_num, dtype=np.int64)
    Binv_np = np.array(B_inv, dtype=np.int64)

    new_gens = []
    if m <= 2:
        ext_gens = [(-1, np.eye(dim, dtype=np.int64))] + [(1, np.array(g, dtype=np.int64)) for g in gens]
        new_order = 2 * order
    else:
        ext_gens = [(s, np.array(g, dtype=np.int64)) for g, s in zip(gens, chi)]
        new_order = order

    for eps, g in ext_gens:
        M = np.zeros((D, D), dtype=np.int64)
        M[0, 0] = eps
        M[1:, 1:] = g
        C_num = Binv_np @ M @ B_np
        assert np.all(C_num % m == 0), f"Non-integral conjugation for m={m}!"
        new_gens.append((C_num // m).tolist())
    return D, new_gens, new_order


def format_carat_grp(dim, gens, order):
    lines = [f"#g{len(gens)}"]
    for g in gens:
        lines.append(f"{dim}x{dim}")
        for row in g:
            lines.append(" ".join(str(x) for x in row))
    lines.append(factor_str(order))
    return "\n".join(lines) + "\n"


def carat_bravais_closure(grp_text):
    with tempfile.NamedTemporaryFile("w", suffix=".grp", delete=False) as tf:
        tf.write(grp_text)
        p = tf.name
    try:
        r = subprocess.run([str(BIN / "Bravais_grp"), p], capture_output=True, text=True, timeout=60)
        if r.returncode != 0 or not r.stdout.strip():
            return None
        out = r.stdout.strip()
        hdr = out.splitlines()[0]
        fdim = int(re.search(r"f(\d+)", hdr).group(1)) if re.search(r"f(\d+)", hdr) else -1
        m = re.search(r"=\s*(\d+)", out.splitlines()[-1])
        order = int(m.group(1)) if m else -1
        return order, fdim, out
    finally:
        os.unlink(p)


def form_elt_sig(raw_txt):
    with tempfile.NamedTemporaryFile("w", suffix=".g", delete=False) as tf:
        tf.write(raw_txt + "\n")
        p = tf.name
    try:
        r = subprocess.run([str(BIN / "Form_elt"), p], capture_output=True, text=True, timeout=30)
        if r.returncode != 0:
            return ""
        nums = re.findall(r"-?\d+", "\n".join(r.stdout.splitlines()[1:]))
        return ",".join(nums)
    finally:
        os.unlink(p)


def z_equiv(txt1, txt2):
    with tempfile.NamedTemporaryFile("w", suffix=".g1", delete=False) as f1, \
         tempfile.NamedTemporaryFile("w", suffix=".g2", delete=False) as f2:
        f1.write(txt1 + "\n")
        f2.write(txt2 + "\n")
        p1, p2 = f1.name, f2.name
    try:
        r = subprocess.run([str(BIN / "Z_equiv"), p1, p2], capture_output=True, text=True, timeout=60)
        out = r.stdout.strip()
        return (r.returncode == 0) and (len(out) > 0) and ("not" not in out.lower())
    finally:
        os.unlink(p1)
        os.unlink(p2)


def transpose_grp(raw_txt):
    with tempfile.NamedTemporaryFile("w", suffix=".g", delete=False) as tf:
        tf.write(raw_txt + "\n")
        p = tf.name
    try:
        r = subprocess.run([str(BIN / "Tr_bravais"), p], capture_output=True, text=True, timeout=30)
        return r.stdout.strip()
    finally:
        os.unlink(p)


def gf2_rank(M_int):
    """Exact rank over GF(2) of an integer matrix."""
    rows = [int("".join(str(x & 1) for x in r), 2) for r in M_int]
    rank = 0
    for r in rows:
        x = r
        while x:
            lsb = x & -x
            # pivot elimination
            break
    # Simple Gaussian elimination over GF(2)
    basis = {}
    for x in rows:
        while x:
            p = x.bit_length() - 1
            if p in basis:
                x ^= basis[p]
            else:
                basis[p] = x
                break
    return len(basis)


def reiner_c2_sig(raw_txt):
    """
    Exact complete GL(n, Z)-conjugacy invariant for any order-4 Bravais group C2 x C2 = <-I, g>.
    By Reiner's theorem on Z[C2]-modules, two involutions g1, g2 are GL(n, Z)-conjugate iff
    (r_+, r_-, s) agree, where r_+- = dim ker(g -+ I) and s = rank_{F_2}((g - I) mod 2).
    For <-I, g>, g and -g are interchangeable, so (tuple(sorted((r_+, r_-))), s) is COMPLETE.
    """
    dim, gens, forms, order = parse_bravais_block(raw_txt)
    assert order == 4
    I = np.eye(dim, dtype=np.int64)
    # Find a generator g != +-I
    g = None
    for m in gens:
        A = np.array(m, dtype=np.int64)
        if not np.array_equal(A, I) and not np.array_equal(A, -I):
            g = A
            break
    if g is None:
        return None
    # Check g^2 == I (if g^2 == -I, it's C4, not C2 x C2)
    if not np.array_equal(g @ g, I):
        return None
    r_plus = dim - int(Matrix((g - I).tolist()).rank())
    r_minus = dim - int(Matrix((g + I).tolist()).rank())
    s = gf2_rank((g - I).tolist())
    return (tuple(sorted((r_plus, r_minus))), s)


def z_equiv_smart(txt1, txt2, order, fdim):
    if order == 4:
        s1 = reiner_c2_sig(txt1)
        s2 = reiner_c2_sig(txt2)
        if s1 is not None and s2 is not None:
            return s1 == s2
    return z_equiv(txt1, txt2)


def process_bv_fast(bv):
    dim = bv["dim"]
    gens = bv["gens"]
    order = bv["order"]
    target_fdim = len(bv["forms"]) + 1
    chis = all_sign_characters(gens, order, dim)
    local_buckets = {}
    for chi, chi_negI in chis:
        vecs = compute_K_vectors(gens, chi, dim)
        for v_num, m in vecs:
            D, ngens, norder = build_centered_group(gens, order, chi, v_num, m, dim)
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
    expected_with_1 = {2: 2, 3: 10, 4: 33, 5: 158, 6: 587}
    for target_d in [2, 3, 4, 5, 6]:
        t0 = time.time()
        bvs = load_all_carat_bravais(target_d - 1)
        all_items = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
            for items in ex.map(process_bv_fast, bvs):
                all_items.extend(items)
        by_sig = {}
        for k, txt in all_items:
            by_sig.setdefault(k, []).append(txt)
        buckets = {}
        with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
            for k, uniq in ex.map(dedup_sig, by_sig.items()):
                buckets[k] = uniq
        total = sum(len(v) for v in buckets.values())
        elapsed = time.time() - t0
        exp = expected_with_1[target_d]
        print(f"dim {target_d} (1 + {target_d-1}): found {total} (expected ';1' = {exp}) in {elapsed:.2f}s -> {'EXACT MATCH!' if total == exp else 'DIFF=' + str(total - exp)}", flush=True)
        if total != exp:
            dg = [g for g in load_all_carat_bravais(target_d) if "1" in g["family"].split(";")]
            missing = []
            for g in dg:
                sig = (g["order"], len(g["forms"]), form_elt_sig(g["raw"]))
                lst = buckets.get(sig, [])
                if not any(z_equiv(u, g["raw"]) for u in lst):
                    missing.append((g["family"], g["idx"], g["order"], len(g["forms"])))
            print(f"  MISSING in dim {target_d}: {len(missing)}", flush=True)
            for m in missing[:30]:
                print("   ", m, flush=True)


if __name__ == "__main__":
    main()
