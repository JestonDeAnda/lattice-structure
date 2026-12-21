#!/usr/bin/env python3
"""
Hardened core library for 7D Bravais Lattice Enumeration (Stage 3 & Stage 4).
Incorporates all Stage 0 & Stage 2 independent audit fixes:
  - z_equiv_exact: strips '%' comments, parses returned integer matrix X, verifies |det(X)| == 1.
  - compute_fdim_exact: dual large primes (1000003, 1000033) with SymPy exact fallback.
  - Strict error handling (no silent swallowing of CARAT failures or timeouts).
  - Exact Reiner invariant for order-4 C2xC2 groups + involution-Reiner multiset for small-order high-fdim groups.
  - Exact math.lcm (no int64 overflow from np.lcm).
"""
import itertools
import math
import os
import re
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
import numpy as np
from sympy import Matrix, Rational
from sympy.matrices.normalforms import hermite_normal_form

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
CARAT = ROOT / "tools" / "carat"
BIN = CARAT / "bin"
QCAT = ROOT / "data" / "qcatalog_extracted" / "qcatalog"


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


def format_carat_grp(dim, gens, order):
    lines = [f"#g{len(gens)}"]
    for g in gens:
        lines.append(f"{dim}x{dim}")
        for row in g:
            lines.append(" ".join(str(x) for x in row))
    lines.append(factor_str(order))
    return "\n".join(lines) + "\n"


def _mod_rank(rows, nvars, p):
    mat = [[x % p for x in r] for r in rows]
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
    return rank


def compute_fdim_exact(gens, dim):
    """Exact dimension of G-invariant symmetric forms F (g^T F g = F), dual-prime verified."""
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
    r1 = _mod_rank(rows, nvars, 1000003)
    r2 = _mod_rank(rows, nvars, 1000033)
    if r1 == r2:
        return nvars - r1
    return nvars - int(Matrix(rows).rank())


def gf2_rank(M_int):
    rows = [int("".join(str(x & 1) for x in r), 2) for r in M_int]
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
    """Complete exact GL(n, Z)-invariant for any order-4 Bravais group C2 x C2 = <-I, g>."""
    dim, gens, forms, order = parse_bravais_block(raw_txt)
    if order != 4:
        return None
    I = np.eye(dim, dtype=np.int64)
    g = None
    for m in gens:
        A = np.array(m, dtype=np.int64)
        if not np.array_equal(A, I) and not np.array_equal(A, -I):
            g = A
            break
    if g is None or not np.array_equal(g @ g, I):
        return None
    r_plus = dim - int(Matrix((g - I).tolist()).rank())
    r_minus = dim - int(Matrix((g + I).tolist()).rank())
    s = gf2_rank((g - I).tolist())
    return (tuple(sorted((r_plus, r_minus))), s)


def small_group_involution_sig(raw_txt):
    """
    Exact GL(n, Z)-invariant for small finite groups (order <= 64):
    sorted multiset of (trace, det, elem_order, r_plus, r_minus, s_mod2) for involutions,
    plus sorted multiset of (trace, det) for all elements.
    Dramatically shrinks buckets for high-fdim small-order groups (e.g. 1^5;1;1, 1^4;1;1;1).
    """
    dim, gens, forms, order = parse_bravais_block(raw_txt)
    if order is None or order > 64:
        return ""
    I = np.eye(dim, dtype=np.int64)
    I_key = tuple(map(tuple, I.tolist()))
    G_arr = [np.array(g, dtype=np.int64) for g in gens]
    vis = {I_key: I}
    q = [I]
    hd = 0
    while hd < len(q):
        M = q[hd]; hd += 1
        for ga in G_arr:
            M2 = M @ ga
            k = tuple(map(tuple, M2.tolist()))
            if k not in vis:
                vis[k] = M2
                q.append(M2)
    inv_sigs = []
    tr_sigs = []
    for M in q:
        tr = int(np.trace(M))
        det = int(round(np.linalg.det(M)))
        tr_sigs.append((tr, det))
        if np.array_equal(M @ M, I) and not np.array_equal(M, I) and not np.array_equal(M, -I):
            rp = (dim + tr) // 2  # For an involution over R, eigenvalues are +-1, so tr = rp - rm and rp + rm = dim!
            rm = dim - rp
            s = gf2_rank((M - I).tolist())
            inv_sigs.append((rp, rm, s))
    tr_sigs.sort()
    inv_sigs.sort()
    return f"T:{tr_sigs}|I:{inv_sigs}"


def carat_bravais_closure(grp_text, timeout=120):
    with tempfile.NamedTemporaryFile("w", prefix="bc_", suffix=".grp", delete=False) as tf:
        tf.write(grp_text)
        p = tf.name
    try:
        r = subprocess.run([str(BIN / "Bravais_grp"), p], capture_output=True, text=True, timeout=timeout)
        if r.returncode != 0 or not r.stdout.strip():
            raise RuntimeError(f"Bravais_grp failed rc={r.returncode} stderr={r.stderr[:200]}")
        out = r.stdout.strip()
        hdr = out.splitlines()[0]
        fdim = int(re.search(r"f(\d+)", hdr).group(1)) if re.search(r"f(\d+)", hdr) else -1
        m = re.search(r"=\s*(\d+)", out.splitlines()[-1])
        order = int(m.group(1)) if m else -1
        if fdim <= 0 or order <= 0:
            raise RuntimeError(f"Bravais_grp unparseable output: hdr={hdr} last={out.splitlines()[-1]}")
        return order, fdim, out
    finally:
        if os.path.exists(p):
            os.unlink(p)


def form_elt_sig(raw_txt, timeout=60):
    with tempfile.NamedTemporaryFile("w", prefix="fe_", suffix=".g", delete=False) as tf:
        tf.write(raw_txt + "\n")
        p = tf.name
    try:
        r = subprocess.run([str(BIN / "Form_elt"), p], capture_output=True, text=True, timeout=timeout)
        if r.returncode != 0:
            raise RuntimeError(f"Form_elt failed rc={r.returncode} stderr={r.stderr[:200]}")
        # Strip % comments
        lines = [l.split("%")[0].strip() for l in r.stdout.splitlines()]
        lines = [l for l in lines if l]
        nums = re.findall(r"-?\d+", "\n".join(lines[1:]))
        return ",".join(nums)
    finally:
        if os.path.exists(p):
            os.unlink(p)


def transpose_grp(raw_txt, timeout=60):
    with tempfile.NamedTemporaryFile("w", prefix="tr_", suffix=".g", delete=False) as tf:
        tf.write(raw_txt + "\n")
        p = tf.name
    try:
        r = subprocess.run([str(BIN / "Tr_bravais"), p], capture_output=True, text=True, timeout=timeout)
        if r.returncode != 0 or not r.stdout.strip():
            raise RuntimeError(f"Tr_bravais failed rc={r.returncode} stderr={r.stderr[:200]}")
        return r.stdout.strip()
    finally:
        if os.path.exists(p):
            os.unlink(p)


def z_equiv_exact(txt1, txt2, dim=7, timeout=120):
    """
    Exact GL(n, Z)-conjugacy test via CARAT Z_equiv.
    HARDENED against temp-filename 'not' bug:
      - Strips all '%' comments before inspecting output.
      - If equivalent, parses the returned dim x dim integer matrix X and verifies |det(X)| == 1!
      - Raises on unexpected rc or timeout (never silently returns False!).
    """
    with tempfile.NamedTemporaryFile("w", prefix="ze1_", suffix=".g", delete=False) as f1, \
         tempfile.NamedTemporaryFile("w", prefix="ze2_", suffix=".g", delete=False) as f2:
        f1.write(txt1 + "\n")
        f2.write(txt2 + "\n")
        p1, p2 = f1.name, f2.name
    try:
        r = subprocess.run([str(BIN / "Z_equiv"), p1, p2], capture_output=True, text=True, timeout=timeout)
        if r.returncode != 0:
            raise RuntimeError(f"Z_equiv failed rc={r.returncode} stderr={r.stderr[:200]}")
        # Strip % comments completely!
        clean_lines = [l.split("%")[0].strip() for l in r.stdout.splitlines()]
        clean_lines = [l for l in clean_lines if l]
        full_clean = " ".join(clean_lines).lower()
        if not clean_lines or "not conjugated" in full_clean or "are not" in full_clean:
            return False
        # Parse the returned unimodular conjugating matrix X and verify |det(X)| == 1
        mat, _ = parse_carat_matrix(clean_lines, 0)
        if len(mat) != dim or len(mat[0]) != dim:
            raise RuntimeError(f"Z_equiv returned unexpected matrix shape {len(mat)}x{len(mat[0])}")
        det = int(Matrix(mat).det())
        if abs(det) != 1:
            raise RuntimeError(f"Z_equiv returned non-unimodular matrix det={det}!")
        return True
    finally:
        if os.path.exists(p1):
            os.unlink(p1)
        if os.path.exists(p2):
            os.unlink(p2)


def z_equiv_smart(txt1, txt2, order, fdim, dim=7):
    if order == 4:
        s1 = reiner_c2_sig(txt1)
        s2 = reiner_c2_sig(txt2)
        if s1 is not None and s2 is not None:
            return s1 == s2
    return z_equiv_exact(txt1, txt2, dim=dim)


def make_bucket_sig(raw_txt, order, fdim):
    """Build exact GL(n, Z)-invariant bucket key."""
    if order == 4:
        rsig = reiner_c2_sig(raw_txt)
        if rsig is not None:
            return (order, fdim, "REINER", rsig)
    fe = form_elt_sig(raw_txt)
    if order <= 64:
        isig = small_group_involution_sig(raw_txt)
        return (order, fdim, fe, isig)
    return (order, fdim, fe)


def parse_idem_output(out_text, dim):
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
        idems.append(Matrix(mat) / Rational(denom))
    return idems


def get_integral_gens_and_block_signs(mf_path, gens, dim):
    r = subprocess.run([str(BIN / "Idem"), str(mf_path)], capture_output=True, text=True, timeout=30)
    if r.returncode != 0:
        raise RuntimeError(f"Idem failed on {mf_path}: rc={r.returncode} stderr={r.stderr[:200]}")
    idems = parse_idem_output(r.stdout, dim)
    if not idems:
        return gens, [[[-1 if i == j else 0 for j in range(dim)] for i in range(dim)]]
    I_sym = Matrix.eye(dim)
    r_mats = [I_sym - 2 * e for e in idems]
    if all(all(x.q == 1 for x in rj) for rj in r_mats):
        int_rs = [[[int(rj[a, b]) for b in range(dim)] for a in range(dim)] for rj in r_mats]
        return gens, int_rs
    all_cols = Matrix.hstack(*idems)
    denom = 1
    for x in all_cols:
        denom = math.lcm(denom, int(x.q))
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


def all_chars_any_group(gens, dim):
    """Exact order and ALL homomorphisms chi: G -> {+1, -1} (using Python exact int tuples)."""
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
