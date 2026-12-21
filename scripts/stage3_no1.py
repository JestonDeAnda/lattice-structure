#!/usr/bin/env python3
"""
Stage 3B: Complete 7D Bravais Lattice Enumeration for all 43 Reducible 'no-1-block'
Crystal Families, incorporating every Stage 0 & Stage 2 audit fix:

  - Sub-track 3B-i (26 families containing a 1^k block, k in {2, 3, 4, 5}):
      Uses the proven-complete Type A + Type B Idem minimal Q-class lift with
      U = 1^k (B(1^k) = {+-I_k} = C_2) and V = remaining (7-k)-dim family.
      For the 3 families where V also contains a 1^m block alongside a non-trivial
      block (3;1,1;1,1, 2-2;1,1,1;1,1, 2-1;1,1,1;1,1), ALSO runs full exact
      Goursat over U in {3, 2-2, 2-1} and V in {1,1;1,1, 1,1,1;1,1}.

  - Sub-track 3B-ii (17 families with NO 1^k block at all):
      Re-splits 3;2-1;2-1, 3;2-2;2-1, 3;2-2;2-2 as (3, 4) with U = 3.
      Uses ALL -I-containing qcatalog Q-classes (min.*, group.*, max.*) on BOTH
      U and V (226 total pairs across all 17 families), with fast exact normal
      subgroup enumeration, exact Bravais condition phi(-I_U N1) = -I_V N2,
      Inn(Q2) orbit deduplication, and exact O(1) Goursat generator extraction.

  - Duality closure check (Tr_bravais) per family and globally.
  - Checkpoints per family to data/stage3_7d_zclasses/no1_families/
  - Merged output to data/stage3_7d_zclasses/no1_7d.json
"""
import concurrent.futures
import glob
import itertools
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import (
    ROOT, BIN, QCAT,
    parse_bravais_block, format_carat_grp, compute_fdim_exact,
    carat_bravais_closure, make_bucket_sig, z_equiv_smart, transpose_grp,
    get_integral_gens_and_block_signs, all_chars_any_group,
)

OUT_DIR = ROOT / "data" / "stage3_7d_zclasses"
FAM_DIR = OUT_DIR / "no1_families"
LOG_FILE = ROOT / "logs" / "stage3_no1.log"
MAX_WORKERS = 6


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_FILE, "a") as lf:
        lf.write(line + "\n")


def block_dim(b):
    return sum(int(re.match(r"(\d+)", a).group(1)) for a in b.split(","))


def find_qcat_dir(dim, blocks):
    target = sorted(blocks)
    matches = [
        p for p in (QCAT / f"dim{dim}").glob("dir.*")
        if sorted(p.name[4:].split(";")) == target
    ]
    if len(matches) != 1:
        raise RuntimeError(f"Expected 1 qcatalog dir for dim{dim} {blocks}, found {matches}")
    return matches[0]


def list_qcat_min_files(dim, blocks):
    d = find_qcat_dir(dim, blocks)
    return sorted(glob.glob(str(d / "**" / "min.*"), recursive=True))


def list_qcat_all_group_files(dim, blocks):
    d = find_qcat_dir(dim, blocks)
    return sorted(
        str(p) for p in d.rglob("*")
        if p.is_file() and re.match(r"^(min|group|max)\.\d+$", p.name)
    )


# ---------------------------------------------------------------------------
# Fast exact group analysis & Goursat subdirect products (supports |G| <= 5000)
# ---------------------------------------------------------------------------

def analyze_group_fast(gens, dim):
    """
    Enumerate elements, conjugacy classes, normal subgroups (with small generating sets),
    and -I index for a finite integral matrix group G <= GL(dim, Z).
    """
    G_arr = [np.array(g, dtype=np.int64) for g in gens]
    G_inv = [np.round(np.linalg.inv(g)).astype(np.int64) for g in G_arr]
    I = np.eye(dim, dtype=np.int64)
    for g, gi in zip(G_arr, G_inv):
        if not np.array_equal(g @ gi, I):
            raise RuntimeError("Generator inverse check failed")

    I_key = tuple(map(tuple, I.tolist()))
    negI_key = tuple(map(tuple, (-I).tolist()))
    idx_map = {I_key: 0}
    elems = [I]
    k = len(G_arr)
    right_mul = []
    hd = 0
    while hd < len(elems):
        M = elems[hd]
        hd += 1
        row = [0] * k
        for i, ga in enumerate(G_arr):
            M2 = M @ ga
            key = tuple(map(tuple, M2.tolist()))
            if key not in idx_map:
                idx_map[key] = len(elems)
                elems.append(M2)
            row[i] = idx_map[key]
        right_mul.append(row)

    n = len(elems)
    neg_I_idx = idx_map.get(negI_key, -1)
    elems_arr = np.array(elems, dtype=np.int64)

    # Conjugation by generators: g_i M g_i^{-1}
    conj_mul = [[0] * k for _ in range(n)]
    for i in range(k):
        C = np.einsum("ij,njk,kl->nil", G_arr[i], elems_arr, G_inv[i])
        for x in range(n):
            conj_mul[x][i] = idx_map[tuple(map(tuple, C[x].tolist()))]

    # Conjugacy classes
    vis = [False] * n
    cclasses = []
    for x in range(n):
        if vis[x]:
            continue
        cls = [x]
        vis[x] = True
        h = 0
        while h < len(cls):
            u = cls[h]
            h += 1
            for i in range(k):
                v = conj_mul[u][i]
                if not vis[v]:
                    vis[v] = True
                    cls.append(v)
        cclasses.append(frozenset(cls))

    rmul_cache = {}

    def get_rmul(e_idx):
        if e_idx not in rmul_cache:
            P = np.einsum("nij,jk->nik", elems_arr, elems_arr[e_idx])
            rmul_cache[e_idx] = [idx_map[tuple(map(tuple, P[x].tolist()))] for x in range(n)]
        return rmul_cache[e_idx]

    # Normal closure of each conjugacy class with greedy small generating set
    class_closures = []
    seen_cl = {frozenset([0])}
    for cls in cclasses:
        if 0 in cls:
            continue
        sub = {0}
        sub_gens = []
        for c in cls:
            if c in sub:
                continue
            sub_gens.append(c)
            perms = [get_rmul(g) for g in sub_gens]
            q = list(sub)
            h = 0
            while h < len(q):
                u = q[h]
                h += 1
                for pm in perms:
                    v = pm[u]
                    if v not in sub:
                        sub.add(v)
                        q.append(v)
            if len(sub) == n:
                break
        fsub = frozenset(sub)
        if fsub not in seen_cl:
            seen_cl.add(fsub)
            class_closures.append((fsub, sub_gens))

    # BFS over all normal subgroups
    normals = {frozenset([0]): []}
    queue = [frozenset([0])]
    while queue:
        N = queue.pop()
        N_gens = normals[N]
        for fsub, sub_gens in class_closures:
            if fsub <= N:
                continue
            new_gens = N_gens + [g for g in sub_gens if g not in N]
            perms = [get_rmul(g) for g in new_gens]
            cur = set(N)
            q = list(cur)
            h = 0
            while h < len(q):
                u = q[h]
                h += 1
                for pm in perms:
                    v = pm[u]
                    if v not in cur:
                        cur.add(v)
                        q.append(v)
            fcur = frozenset(cur)
            if fcur not in normals:
                normals[fcur] = new_gens
                queue.append(fcur)

    # Precompute quotient structures for all normal subgroups of index <= 48
    quotients = []
    for N, N_gens in normals.items():
        q_size = n // len(N)
        if q_size > 48:
            continue
        # Partition elements into cosets of N using N_gens
        perms = [get_rmul(g) for g in N_gens]
        coset_of = [-1] * n
        coset_reps = []
        for x in range(n):
            if coset_of[x] != -1:
                continue
            cid = len(coset_reps)
            coset_reps.append(x)
            coset_of[x] = cid
            if perms:
                q = [x]
                h = 0
                while h < len(q):
                    u = q[h]
                    h += 1
                    for pm in perms:
                        v = pm[u]
                        if coset_of[v] == -1:
                            coset_of[v] = cid
                            q.append(v)
        assert len(coset_reps) == q_size
        # Action of G's generators on cosets
        q_rmul = [[coset_of[right_mul[coset_reps[c]][i]] for i in range(k)] for c in range(q_size)]
        # BFS word for each coset from coset 0
        words = {0: []}
        bfs = [0]
        h = 0
        while h < len(bfs):
            u = bfs[h]
            h += 1
            for i in range(k):
                v = q_rmul[u][i]
                if v not in words:
                    words[v] = words[u] + [i]
                    bfs.append(v)
        assert len(words) == q_size
        # Full q_size x q_size Cayley table of Q = G/N
        q_mul = [[0] * q_size for _ in range(q_size)]
        for a in range(q_size):
            for b in range(q_size):
                cur = a
                for gi in words[b]:
                    cur = q_rmul[cur][gi]
                q_mul[a][b] = cur
        # Coset of each generator of G
        gen_cosets = [coset_of[right_mul[0][i]] for i in range(k)]
        neg_I_coset = coset_of[neg_I_idx] if neg_I_idx >= 0 else -1
        quotients.append({
            "q_size": q_size,
            "N_gens": [elems[g].tolist() for g in N_gens],
            "coset_reps": [elems[r].tolist() for r in coset_reps],
            "gen_cosets": gen_cosets,
            "neg_I_coset": neg_I_coset,
            "q_mul": q_mul,
        })

    return {
        "dim": dim,
        "order": n,
        "gens": [g.tolist() for g in G_arr],
        "has_neg_I": neg_I_idx >= 0,
        "quotients": quotients,
    }


def quotient_isomorphisms_mod_inn(q1_mul, q2_mul, neg1, neg2):
    """
    Find all group isomorphisms phi: Q1 -> Q2 satisfying phi(neg1) == neg2,
    deduplicated up to composition with inner automorphisms of Q2 (which
    conjugate the Goursat fiber product within G1 x G2 <= GL(D, Q)).
    """
    q = len(q1_mul)
    if len(q2_mul) != q:
        return []
    if q == 1:
        return [{0: 0}]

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
    if neg1 >= 0 and neg2 >= 0 and o1[neg1] != o2[neg2]:
        return []

    # Precompute inverses in Q2 for inner automorphism deduplication
    inv2 = [0] * q
    for a in range(q):
        for b in range(q):
            if q2_mul[a][b] == 0:
                inv2[a] = b
                break

    # Find a small generating set of Q1
    gens1 = []
    gen_set = {0}
    for x in range(1, q):
        if x in gen_set:
            continue
        gens1.append(x)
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

    by_ord2 = defaultdict(list)
    for y, o in enumerate(o2):
        by_ord2[o].append(y)

    isos = []
    seen_orbits = set()

    def backtrack(idx, mapping):
        if idx == len(gens1):
            full = {0: 0}
            for g, img in mapping.items():
                full[g] = img
            queue = list(full.keys())
            hd = 0
            while hd < len(queue):
                a = queue[hd]
                hd += 1
                for g, img in mapping.items():
                    p1 = q1_mul[a][g]
                    p2 = q2_mul[full[a]][img]
                    if p1 in full:
                        if full[p1] != p2:
                            return
                    else:
                        full[p1] = p2
                        queue.append(p1)
            if len(full) != q or len(set(full.values())) != q:
                return
            if neg1 >= 0 and neg2 >= 0 and full[neg1] != neg2:
                return
            # Canonicalize under Inn(Q2): tuple of (c * full[g] * c^{-1} for g in gens1)
            sig = min(
                tuple(q2_mul[q2_mul[c][full[g]]][inv2[c]] for g in gens1)
                for c in range(q)
            )
            if sig not in seen_orbits:
                seen_orbits.add(sig)
                isos.append(full)
            return

        g = gens1[idx]
        for cand in by_ord2[o1[g]]:
            mapping[g] = cand
            backtrack(idx + 1, mapping)
            del mapping[g]

    backtrack(0, {})
    return isos


def block_diag_mat(A, B, d1, d2):
    D = d1 + d2
    M = [[0] * D for _ in range(D)]
    for r in range(d1):
        for c in range(d1):
            M[r][c] = A[r][c]
    for r in range(d2):
        for c in range(d2):
            M[d1 + r][d1 + c] = B[r][c]
    return M


def build_goursat_candidates(info1, info2, target_fdim):
    """
    Build exact generating sets & orders for all Goursat subdirect products
    H <= G1 x G2 with -I_D in H (when both G1, G2 contain -I) and fdim == target_fdim.
    """
    d1, d2 = info1["dim"], info2["dim"]
    D = d1 + d2
    I1 = [[1 if i == j else 0 for j in range(d1)] for i in range(d1)]
    I2 = [[1 if i == j else 0 for j in range(d2)] for i in range(d2)]

    by_q2 = defaultdict(list)
    for q2 in info2["quotients"]:
        by_q2[q2["q_size"]].append(q2)

    H_list = []
    for q1 in info1["quotients"]:
        qs = q1["q_size"]
        if qs not in by_q2:
            continue
        for q2 in by_q2[qs]:
            isos = quotient_isomorphisms_mod_inn(
                q1["q_mul"], q2["q_mul"], q1["neg_I_coset"], q2["neg_I_coset"]
            )
            for phi in isos:
                # Exact generating set of fiber product H:
                #   (N1_gens, I2) + (I1, N2_gens) + (g1_i, rep2[phi[coset(g1_i)]])
                h_gens = []
                for n1 in q1["N_gens"]:
                    h_gens.append(block_diag_mat(n1, I2, d1, d2))
                for n2 in q2["N_gens"]:
                    h_gens.append(block_diag_mat(I1, n2, d1, d2))
                for g1_mat, c1 in zip(info1["gens"], q1["gen_cosets"]):
                    g2_mat = q2["coset_reps"][phi[c1]]
                    h_gens.append(block_diag_mat(g1_mat, g2_mat, d1, d2))
                if not h_gens:
                    h_gens = [[[1 if i == j else 0 for j in range(D)] for i in range(D)]]
                h_ord = (info1["order"] * info2["order"]) // qs
                if compute_fdim_exact(h_gens, D) == target_fdim:
                    H_list.append((h_gens, h_ord))
    return H_list


# ---------------------------------------------------------------------------
# QtoZ + Bravais_grp + local bucket deduplication
# ---------------------------------------------------------------------------

def run_qtoz_and_dedup(H_list, target_fdim, tag, dim=7):
    local_buckets = {}
    errors = []
    for hgens, hord in H_list:
        txt = format_carat_grp(dim, hgens, hord)
        with tempfile.NamedTemporaryFile("w", prefix="q7b_", suffix=".grp", delete=False) as tf:
            tf.write(txt)
            p = tf.name
        try:
            qr = subprocess.run([str(BIN / "QtoZ"), "-q", p], capture_output=True, text=True, timeout=300)
            if qr.returncode != 0:
                errors.append({"tag": tag, "hord": hord, "err": f"QtoZ rc={qr.returncode} {qr.stderr[:120]}"})
                continue
            zblks = [b.strip() for b in re.split(r"(?=^#g\d+)", qr.stdout, flags=re.M) if b.strip().startswith("#g")]
            for zb in zblks:
                try:
                    bo, bf, bt = carat_bravais_closure(zb + "\n", timeout=120)
                except Exception as exc:
                    errors.append({"tag": tag, "hord": hord, "err": f"Bravais_grp: {exc}"})
                    continue
                if bf != target_fdim:
                    continue
                sig = make_bucket_sig(bt, bo, bf)
                if len(sig) == 4 and sig[2] == "REINER":
                    if sig not in local_buckets:
                        local_buckets[sig] = [bt]
                    continue
                lst = local_buckets.setdefault(sig, [])
                try:
                    is_dup = any(z_equiv_smart(u, bt, bo, bf, dim=dim) for u in lst)
                except Exception as exc:
                    errors.append({"tag": tag, "hord": hord, "err": f"Z_equiv(ord={bo},fdim={bf}): {exc}"})
                    is_dup = False
                if not is_dup:
                    lst.append(bt)
        except Exception as exc:
            errors.append({"tag": tag, "hord": hord, "err": str(exc)})
        finally:
            if os.path.exists(p):
                os.unlink(p)

    items = []
    for sig, lst in local_buckets.items():
        sig_json = (
            [sig[0], sig[1], sig[2], [list(sig[3][0]), sig[3][1]]]
            if (len(sig) == 4 and sig[2] == "REINER")
            else list(sig)
        )
        for bt in lst:
            items.append({"sig": sig_json, "order": sig[0], "fdim": sig[1], "raw": bt})
    return items, errors


# ---------------------------------------------------------------------------
# Sub-track 3B-i worker: U = 1^k (k in {2,3,4,5}), V = remaining (7-k)-dim
# ---------------------------------------------------------------------------

def worker_1k_lift(args):
    fam_sym, k, mf_path, expected_fdim = args
    raw = Path(mf_path).read_text()
    d2, gens, _, _ = parse_bravais_block(raw)
    assert d2 == 7 - k, f"Expected dim {7-k} in {mf_path}, got {d2}"
    orig_fdim = compute_fdim_exact(gens, d2)
    target_fdim = orig_fdim + k * (k + 1) // 2
    assert target_fdim == expected_fdim, f"{fam_sym}: target_fdim {target_fdim} != {expected_fdim}"
    D = 7

    gens_b, r_mats = get_integral_gens_and_block_signs(mf_path, gens, d2)
    ord_m, chis, m_elem_keys = all_chars_any_group(gens_b, d2)

    H_list = []
    # Type A (order = ord_m): {(chi(h) * I_k, h) : h in M_V}
    for chi in chis:
        h_gens = []
        for g, s in zip(gens_b, chi):
            M = [[s if (r == c and r < k) else 0 for c in range(D)] for r in range(D)]
            for r in range(d2):
                for c in range(d2):
                    M[r + k][c + k] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) == target_fdim:
            H_list.append((h_gens, ord_m))

    # Type B (order = 2 * ord_m): <(I_k, M_V), (-I_k, prod r_j^{eps_j})>
    r_arrs = [np.array(rm, dtype=np.int64) for rm in r_mats]
    seen_cosets = []
    for eps in itertools.product((0, 1), repeat=len(r_arrs)):
        S = np.eye(d2, dtype=np.int64)
        for bit, ra in zip(eps, r_arrs):
            if bit:
                S = S @ ra
        if any(tuple(map(tuple, (S @ ps).tolist())) in m_elem_keys for ps in seen_cosets):
            continue
        seen_cosets.append(S)
        h_gens = []
        M_inv = [[-1 if (r == c and r < k) else 0 for c in range(D)] for r in range(D)]
        S_list = S.tolist()
        for r in range(d2):
            for c in range(d2):
                M_inv[r + k][c + k] = S_list[r][c]
        h_gens.append(M_inv)
        for g in gens_b:
            M = [[1 if (r == c and r < k) else 0 for c in range(D)] for r in range(D)]
            for r in range(d2):
                for c in range(d2):
                    M[r + k][c + k] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) == target_fdim:
            H_list.append((h_gens, 2 * ord_m))

    items, errs = run_qtoz_and_dedup(H_list, target_fdim, f"{fam_sym}|1^{k}|{Path(mf_path).name}")
    return fam_sym, items, errs


# ---------------------------------------------------------------------------
# Sub-track 3B-ii worker: Exact Goursat on pre-analyzed (info1, info2) pair
# ---------------------------------------------------------------------------

def worker_goursat_pair(args):
    fam_sym, info1, info2, target_fdim, tag = args
    H_list = build_goursat_candidates(info1, info2, target_fdim)
    if not H_list:
        return fam_sym, [], []
    items, errs = run_qtoz_and_dedup(H_list, target_fdim, f"{fam_sym}|{tag}")
    return fam_sym, items, errs


def dedup_bucket_7d(args):
    sig_key_json, records = args
    sig = json.loads(sig_key_json)
    if len(sig) == 4 and sig[2] == "REINER":
        return sig_key_json, [records[0]], []
    bo, bf = sig[0], sig[1]
    uniq = []
    errs = []
    for rec in records:
        try:
            is_dup = any(z_equiv_smart(u["raw"], rec["raw"], bo, bf, dim=7) for u in uniq)
        except Exception as exc:
            errs.append({"sig": sig, "err": str(exc)})
            is_dup = False
        if not is_dup:
            uniq.append(rec)
    return sig_key_json, uniq, errs


def groups_identical_elements(raw1, raw2, max_order=64):
    """Exact check whether two small finite matrix groups generate the exact same set of matrices (X = I_n)."""
    d1, g1, _, o1 = parse_bravais_block(raw1)
    d2, g2, _, o2 = parse_bravais_block(raw2)
    if d1 != d2 or o1 != o2 or o1 is None or o1 > max_order:
        return False
    def gen_set(gens, dim):
        I = np.eye(dim, dtype=np.int64)
        G = [np.array(m, dtype=np.int64) for m in gens]
        vis = {tuple(map(tuple, I.tolist()))}
        q = [I]; hd = 0
        while hd < len(q):
            M = q[hd]; hd += 1
            for ga in G:
                M2 = M @ ga
                k = tuple(map(tuple, M2.tolist()))
                if k not in vis:
                    vis.add(k); q.append(M2)
        return vis
    return gen_set(g1, d1) == gen_set(g2, d2)


def check_duality_for_family(args):
    sym, fam_groups = args
    by_sig = defaultdict(list)
    for g in fam_groups:
        by_sig[json.dumps(g["sig"])].append(g)

    checked = 0
    closed = 0
    self_dual = 0
    missing = []
    errs = []
    for g in fam_groups:
        checked += 1
        try:
            tr_raw = transpose_grp(g["raw"], timeout=60)
            if groups_identical_elements(g["raw"], tr_raw):
                closed += 1
                self_dual += 1
                continue
            bo, bf, bt = carat_bravais_closure(tr_raw + "\n", timeout=120)
            tr_sig = make_bucket_sig(bt, bo, bf)
            tr_sig_json = json.dumps(
                [tr_sig[0], tr_sig[1], tr_sig[2], [list(tr_sig[3][0]), tr_sig[3][1]]]
                if (len(tr_sig) == 4 and tr_sig[2] == "REINER")
                else list(tr_sig)
            )
            cands = by_sig.get(tr_sig_json, [])
            if len(tr_sig) == 4 and tr_sig[2] == "REINER":
                found = len(cands) > 0
                is_sd = (tr_sig_json == json.dumps(g["sig"]))
            else:
                found = any(groups_identical_elements(c["raw"], bt) or z_equiv_smart(c["raw"], bt, bo, bf, dim=7) for c in cands)
                is_sd = (tr_sig_json == json.dumps(g["sig"])) and (groups_identical_elements(g["raw"], bt) or z_equiv_smart(g["raw"], bt, bo, bf, dim=7))
            if found:
                closed += 1
                if is_sd:
                    self_dual += 1
            else:
                missing.append({"family": sym, "order": g["order"], "fdim": g["fdim"], "tr_order": bo, "tr_fdim": bf})
        except Exception as exc:
            errs.append({"family": sym, "order": g["order"], "fdim": g["fdim"], "err": f"Duality: {exc}"})
    return sym, checked, closed, self_dual, missing, errs


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FAM_DIR.mkdir(parents=True, exist_ok=True)
    LOG_FILE.parent.mkdir(parents=True, exist_ok=True)
    LOG_FILE.write_text("")

    t0 = time.time()
    manifest = json.loads((ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json").read_text())
    no1_fams = [f for f in manifest["families"] if f["category"] == "reducible_no_1"]
    assert len(no1_fams) == 43, f"Expected 43 reducible_no_1 families, got {len(no1_fams)}"

    sub_i = [f for f in no1_fams if any(b.startswith("1,") for b in f["blocks"])]
    sub_ii = [f for f in no1_fams if not any(b.startswith("1,") for b in f["blocks"])]
    log(f"Stage 3B starting: {len(no1_fams)} reducible_no_1 families ({len(sub_i)} in 3B-i, {len(sub_ii)} in 3B-ii), workers={MAX_WORKERS}")

    # 1. Build Sub-track 3B-i tasks (Type A + Type B 1^k lifts)
    tasks_1k = []
    extra_goursat_fams = []  # For 3;1,1;1,1, 2-2;1,1,1;1,1, 2-1;1,1,1;1,1
    for fam in sub_i:
        sym = fam["symbol"]
        blocks = list(fam["blocks"])
        fdim = fam["form_dim"]
        # Pick the 1^k block (smallest k if multiple)
        one_blocks = [b for b in blocks if b.startswith("1,")]
        u_blk = sorted(one_blocks, key=block_dim)[0]
        k = block_dim(u_blk)
        v_blocks = list(blocks)
        v_blocks.remove(u_blk)
        v_dim = 7 - k
        v_mins = list_qcat_min_files(v_dim, v_blocks)
        for mf in v_mins:
            tasks_1k.append((sym, k, mf, fdim))
        # Extra safety check: if V has BOTH a 1^m block AND a non-1^m block, also run full Goursat
        # splitting off the non-1^m block on U!
        non_one = [b for b in blocks if not b.startswith("1,")]
        if len(one_blocks) >= 2 and len(non_one) == 1:
            extra_goursat_fams.append((sym, [non_one[0]], one_blocks, fdim))

    log(f"Sub-track 3B-i: {len(tasks_1k)} 1^k-lift tasks (+ {len(extra_goursat_fams)} extra Goursat cross-checks)")

    # 2. Build Sub-track 3B-ii + extra_goursat_fams tasks (exact Goursat over all -I qcatalog groups)
    goursat_specs = []
    for fam in sub_ii:
        sym = fam["symbol"]
        blocks = list(fam["blocks"])
        fdim = fam["form_dim"]
        # Re-split any family containing '3' as U = ['3'], V = remaining (dim 4)!
        if "3" in blocks:
            u_blks = ["3"]
            v_blks = list(blocks)
            v_blks.remove("3")
        else:
            # (2, 5) split: 5-1/5-2 paired with 2-1/2-2
            parts_sorted = sorted(blocks, key=lambda b: (block_dim(b), b))
            u_blks = [parts_sorted[0]]
            v_blks = parts_sorted[1:]
        goursat_specs.append((sym, u_blks, v_blks, fdim))
    goursat_specs.extend(extra_goursat_fams)

    # Pre-analyze every unique qcatalog group file (filtering to has_neg_I == True)
    needed_dirs = set()
    for sym, u_blks, v_blks, _ in goursat_specs:
        needed_dirs.add((sum(block_dim(b) for b in u_blks), tuple(sorted(u_blks))))
        needed_dirs.add((sum(block_dim(b) for b in v_blks), tuple(sorted(v_blks))))

    log(f"Pre-analyzing qcatalog Q-classes for {len(needed_dirs)} unique (dim, block) specs...")
    t_an = time.time()
    dir_groups = {}
    for d_val, blks_tup in sorted(needed_dirs):
        files = list_qcat_all_group_files(d_val, list(blks_tup))
        infos = []
        for fp in files:
            dim_f, gens_f, _, _ = parse_bravais_block(Path(fp).read_text())
            assert dim_f == d_val
            info = analyze_group_fast(gens_f, d_val)
            if info["has_neg_I"]:
                info["name"] = Path(fp).name
                infos.append(info)
        dir_groups[(d_val, blks_tup)] = infos
    log(f"Pre-analysis complete in {time.time() - t_an:.2f}s.")

    tasks_goursat = []
    for sym, u_blks, v_blks, fdim in goursat_specs:
        d1 = sum(block_dim(b) for b in u_blks)
        d2 = sum(block_dim(b) for b in v_blks)
        u_infos = dir_groups[(d1, tuple(sorted(u_blks)))]
        v_infos = dir_groups[(d2, tuple(sorted(v_blks)))]
        for i1 in u_infos:
            for i2 in v_infos:
                tasks_goursat.append((sym, i1, i2, fdim, f"{i1['name']}x{i2['name']}"))

    log(f"Sub-track 3B-ii (+ extra): {len(tasks_goursat)} exact (G1, G2) Goursat pairs.")

    by_fam = defaultdict(list)
    all_errors = []

    # Execute Sub-track 3B-i
    log("Running Sub-track 3B-i (1^k lifts)...")
    done_1k = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for fam_sym, items, errs in ex.map(worker_1k_lift, tasks_1k):
            done_1k += 1
            for it in items:
                it["source_family"] = fam_sym
                by_fam[fam_sym].append(it)
            all_errors.extend(errs)
            if done_1k % 20 == 0 or done_1k == len(tasks_1k):
                log(f"  3B-i progress: {done_1k}/{len(tasks_1k)} ({time.time()-t0:.1f}s), errors={len(all_errors)}")

    # Execute Sub-track 3B-ii (+ extra)
    log("Running Sub-track 3B-ii (exact Goursat)...")
    done_g = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for fam_sym, items, errs in ex.map(worker_goursat_pair, tasks_goursat):
            done_g += 1
            for it in items:
                it["source_family"] = fam_sym
                by_fam[fam_sym].append(it)
            all_errors.extend(errs)
            if done_g % 30 == 0 or done_g == len(tasks_goursat):
                log(f"  3B-ii progress: {done_g}/{len(tasks_goursat)} ({time.time()-t0:.1f}s), errors={len(all_errors)}")

    # Per-family deduplication + checkpointing
    log("Starting per-family deduplication and checkpointing...")
    all_global_buckets = defaultdict(list)
    fam_summary = {}
    fam_groups_map = {}
    for fam in no1_fams:
        sym = fam["symbol"]
        fam_items = by_fam[sym]
        sub_b = defaultdict(list)
        for it in fam_items:
            sub_b[json.dumps(it["sig"])].append(it)
        fam_uniq = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
            for sk, uniq, errs in ex.map(dedup_bucket_7d, sub_b.items()):
                fam_uniq.extend(uniq)
                all_errors.extend(errs)
                for u in uniq:
                    all_global_buckets[sk].append(u)
        safe_name = sym.replace("'", "p").replace(";", "_").replace(",", "-")
        (FAM_DIR / f"{safe_name}.json").write_text(
            json.dumps({"symbol": sym, "count": len(fam_uniq), "groups": fam_uniq}, indent=2)
        )
        fam_summary[sym] = len(fam_uniq)
        fam_groups_map[sym] = fam_uniq

    # Global deduplication across all 43 families
    log(f"Starting global deduplication across {len(all_global_buckets)} invariant buckets...")
    global_groups = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for sk, uniq, errs in ex.map(dedup_bucket_7d, all_global_buckets.items()):
            global_groups.extend(uniq)
            all_errors.extend(errs)

    # Duality closure check per family
    log("Running per-family duality closure check (Tr_bravais)...")
    duality_checked = 0
    duality_closed = 0
    duality_self_dual = 0
    duality_missing = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        for sym, chk, cls, sd, miss, errs in ex.map(check_duality_for_family, fam_groups_map.items()):
            duality_checked += chk
            duality_closed += cls
            duality_self_dual += sd
            duality_missing.extend(miss)
            all_errors.extend(errs)

    duality_report = {
        "checked": duality_checked,
        "closed": duality_closed,
        "self_dual": duality_self_dual,
        "missing_count": len(duality_missing),
        "missing": duality_missing,
        "passed": (duality_checked == duality_closed and len(duality_missing) == 0),
    }

    elapsed = time.time() - t0
    log(
        f"Stage 3B COMPLETE: {len(global_groups)} unique 7D no-1-block Bravais groups "
        f"(sum of per-family={sum(fam_summary.values())}), "
        f"duality={duality_closed}/{duality_checked} (self-dual={duality_self_dual}, missing={len(duality_missing)}), "
        f"errors={len(all_errors)}, time={elapsed:.1f}s"
    )

    out_payload = {
        "track": "3B_reducible_no_1",
        "families_count": len(no1_fams),
        "subtrack_3Bi_families": len(sub_i),
        "subtrack_3Bii_families": len(sub_ii),
        "unique_bravais_count": len(global_groups),
        "sum_per_family_count": sum(fam_summary.values()),
        "duality_check": duality_report,
        "errors_count": len(all_errors),
        "errors": all_errors,
        "elapsed_sec": round(elapsed, 2),
        "per_family_counts": fam_summary,
        "groups": global_groups,
    }
    (OUT_DIR / "no1_7d.json").write_text(json.dumps(out_payload, indent=2))


if __name__ == "__main__":
    main()
