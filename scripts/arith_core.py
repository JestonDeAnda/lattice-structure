#!/usr/bin/env python3
"""
Shared exact engines for Arithmetic Crystal Classes (Z-classes of finite subgroups of GL(n, Z),
OEIS A004027):
  - Engine A (Top-Down from Bravais groups):
      CARAT `Normalizer -b` -> exact verified finite automorphism action on P = PermGroup(B)
      -> GAP `ConjugacyClassesSubgroups(P)` filtered by exact `FormDim(S) == FormDim(B)`
      -> exact BFS orbit count under N_{GL(n, Z)}(B).
  - Engine B (Bottom-Up from Q-classes):
      CARAT `QtoZ -a -q` per Q-class -> exact sum of Z-class counts `sum(z_k)`.
"""
import os
import re
import subprocess
import tempfile
from pathlib import Path

from bravais_core import ROOT, CARAT, QCAT, parse_bravais_block, parse_carat_matrix, format_carat_grp, compute_fdim_exact

CBIN = CARAT / "bin"
GAP_BIN = "/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap"

GAP_ENGINE_A_LIB = r"""
# Exact top-down arithmetic crystal class counter for a single Bravais group B <= GL(d, Z)
# with known invariant form-space dimension fdim_B and normalizer generators N_gens <= N_{GL(d,Z)}(B).
# Returns [num_arith_classes, num_B_conj_classes_matching_fdim, num_distinct_norm_auts].
CountArithForBravais := function(B_gens, N_gens, d, fdim_B, irred_prime_filter)
  local B, iso, P, p_gens, p_mats, norm_auts, A, imgs, aut, aut_inv,
        ccs, good, c, S, s_ccs, s_sum, pts, cc, r, m, m2,
        buckets, key, i, j, idx, h1, lst,
        visited, queue, u, S_u, S_img, comps;

  if Length(B_gens) = 0 then B_gens := [IdentityMat(d)]; fi;
  B := Group(B_gens);
  iso := IsomorphismPermGroup(B);
  P := Image(iso);

  # Triclinic: B = {+-I_d}, fdim = d*(d+1)/2 -> exactly 2 arithmetic classes ({I}, {+-I})
  if Size(P) = 2 and fdim_B = d * (d + 1) / 2 then
    return [2, 2, 0];
  fi;

  # Build & verify finite automorphism action of N_GL(d, Z)(B) on P
  p_gens := SmallGeneratingSet(P);
  if Length(p_gens) = 0 then p_gens := [Identity(P)]; fi;
  p_mats := List(p_gens, g -> PreImagesRepresentative(iso, g));

  norm_auts := [];
  for A in N_gens do
    if not (DeterminantMat(A) in [1, -1]) then
      Error("Non-unimodular normalizer generator!");
    fi;
    # Skip elements already in B (they induce inner automorphisms acting trivially on ConjugacyClassesSubgroups)
    if A in B then continue; fi;
    imgs := [];
    for j in [1..Length(p_mats)] do
      m := A * p_mats[j] * A^-1;
      if not (m in B) then
        Error("Normalizer generator does not normalize B!");
      fi;
      Add(imgs, Image(iso, m));
    od;
    aut := GroupHomomorphismByImages(P, P, p_gens, imgs);
    if aut = fail then Error("Failed to construct automorphism!"); fi;
    if not IsOne(aut) and not (aut in norm_auts) then
      Add(norm_auts, aut);
      aut_inv := InverseGeneralMapping(aut);
      if not (aut_inv in norm_auts) then
        Add(norm_auts, aut_inv);
      fi;
    fi;
  od;

  # Enumerate all P-conjugacy classes of subgroups of P; filter by FormDim(S) = fdim_B
  # Compute expensive invariants (DeterminantMat, DerivedSubgroup, Center, Sort) ONLY on matches!
  ccs := ConjugacyClassesSubgroups(P);
  buckets := rec();
  good := [];
  for c in ccs do
    S := Representative(c);
    if irred_prime_filter > 0 and (Size(S) mod irred_prime_filter <> 0) then
      continue;
    fi;
    s_ccs := ConjugacyClasses(S);
    s_sum := 0;
    for cc in s_ccs do
      r := Representative(cc);
      m := PreImagesRepresentative(iso, r);
      s_sum := s_sum + Size(cc) * (Trace(m)^2 + Trace(m * m));
    od;
    if s_sum = 2 * Size(S) * fdim_B then
      if Length(norm_auts) = 0 then
        Add(good, [c, S, []]);
      else
        pts := [];
        for cc in s_ccs do
          r := Representative(cc);
          m := PreImagesRepresentative(iso, r);
          m2 := m * m;
          Add(pts, [Size(cc), Order(r), Trace(m), Trace(m2), DeterminantMat(m)]);
        od;
        Sort(pts);
        h1 := Sum(pts, x -> x[1] * (x[2] * 31 + x[3] * 131 + x[4] * 17 + x[5] * 7));
        key := Concatenation(String(Size(S)), "_", String(Length(pts)), "_", String(Size(DerivedSubgroup(S))), "_", String(Size(Center(S))), "_", String(h1));
        idx := Length(good) + 1;
        Add(good, [c, S, pts]);
        if not IsBound(buckets.(key)) then
          buckets.(key) := [idx];
        else
          Add(buckets.(key), idx);
        fi;
      fi;
    fi;
  od;

  if Length(norm_auts) = 0 then
    return [Length(good), Length(good), 0];
  fi;

  # Count exact orbits of norm_auts on `good` (bucket by bucket!)
  comps := 0;
  for key in RecNames(buckets) do
    lst := buckets.(key);
    if Length(lst) = 1 then
      comps := comps + 1;
      continue;
    fi;
    visited := List([1..Length(lst)], x -> false);
    for i in [1..Length(lst)] do
      if visited[i] then continue; fi;
      comps := comps + 1;
      visited[i] := true;
      queue := [i];
      while Length(queue) > 0 do
        u := Remove(queue, 1);
        S_u := good[lst[u]][2];
        for aut in norm_auts do
          S_img := Image(aut, S_u);
          for j in [1..Length(lst)] do
            if not visited[j] and good[lst[j]][3] = good[lst[u]][3] then
              if S_img in good[lst[j]][1] then
                visited[j] := true;
                Add(queue, j);
                break;
              fi;
            fi;
          od;
        od;
      od;
    od;
  od;
  return [comps, Length(good), Length(norm_auts)];
end;
"""


def gap_mat_list(gens):
    return "[" + ",".join("[" + ",".join("[" + ",".join(str(x) for x in row) + "]" for row in g) + "]" for g in gens) + "]"


def is_abelian_distinct_element_traces(gens, dim, max_order=32):
    """
    Exact check: if B = <gens> is abelian with |B| <= max_order and EVERY element g in B
    has a distinct (trace(g), trace(g^2)) signature, then every A in N_{GL(d,Z)}(B)
    MUST centralize B (induced automorphism action on B is provably trivial: N_bar = {1})!
    """
    # Check pairwise commutativity of generators first
    def mat_mul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(dim)) for j in range(dim)] for i in range(dim)]

    for i in range(len(gens)):
        for j in range(i + 1, len(gens)):
            if mat_mul(gens[i], gens[j]) != mat_mul(gens[j], gens[i]):
                return False

    # BFS closure up to max_order
    I = tuple(tuple(1 if i == j else 0 for j in range(dim)) for i in range(dim))
    seen = {I}
    queue = [I]
    g_tups = [tuple(tuple(r) for r in g) for g in gens]
    while queue:
        cur = queue.pop()
        for g in g_tups:
            nxt = tuple(tuple(sum(cur[i][k] * g[k][j] for k in range(dim)) for j in range(dim)) for i in range(dim))
            if nxt not in seen:
                seen.add(nxt)
                if len(seen) > max_order:
                    return False
                queue.append(nxt)

    sigs = set()
    for M in seen:
        tr1 = sum(M[i][i] for i in range(dim))
        tr2 = sum(M[i][k] * M[k][i] for i in range(dim) for k in range(dim))
        sig = (tr1, tr2)
        if sig in sigs:
            return False
        sigs.add(sig)
    return True


def parse_normalizer_output(text):
    """Parse CARAT `Normalizer -b` output -> (dim, B_gens, N_gens)."""
    lines = [l.split("%")[0].strip() for l in text.splitlines()]
    lines = [l for l in lines if l]
    hdr = lines[0]
    ng = int(re.search(r"g(\d+)", hdr).group(1))
    nf = int(re.search(r"f(\d+)", hdr).group(1)) if re.search(r"f(\d+)", hdr) else 0
    nz = int(re.search(r"z(\d+)", hdr).group(1)) if re.search(r"z(\d+)", hdr) else 0
    nn = int(re.search(r"n(\d+)", hdr).group(1)) if re.search(r"n(\d+)", hdr) else 0
    idx = 1
    b_gens = []
    for _ in range(ng):
        mat, idx = parse_carat_matrix(lines, idx)
        b_gens.append(mat)
    for _ in range(nf):
        _, idx = parse_carat_matrix(lines, idx)
    for _ in range(nz):
        _, idx = parse_carat_matrix(lines, idx)
    n_gens = []
    for _ in range(nn):
        mat, idx = parse_carat_matrix(lines, idx)
        n_gens.append(mat)
    dim = len(b_gens[0])
    return dim, b_gens, n_gens


def run_engine_a_single_bravais(blk_text, dim, fdim=None, norm_timeout=120, gap_timeout=180, irred_prime_filter=0):
    """
    Run Engine A on a single Bravais group CARAT block.
    Returns (arith_count, match_ccs, norm_auts, method_note, error).
    """
    d, b_gens, _, order = parse_bravais_block(blk_text)
    assert d == dim
    if fdim is None:
        fdim = compute_fdim_exact(b_gens, dim)

    # Triclinic shortcut
    if order == 2 and fdim == dim * (dim + 1) // 2:
        return 2, 2, 0, "triclinic_exact", None

    # Irreducible dim-7 maximal groups: fdim=1 => N_{GL(d,Z)}(B) = B exact!
    if fdim == 1 and irred_prime_filter > 0:
        assert irred_prime_filter == dim and dim % 2 == 1, "irred_prime_filter requires odd prime dim with fdim=1"
        n_gens = []
        bg2 = b_gens
        note = "irred_fdim1_N_eq_B"
    elif is_abelian_distinct_element_traces(b_gens, dim):
        n_gens = []
        bg2 = b_gens
        note = "abelian_distinct_traces_trivial_N"
    else:
        with tempfile.NamedTemporaryFile("w", suffix=".brav", delete=False) as tf:
            tf.write(blk_text)
            bp = tf.name
        try:
            rn = subprocess.run([str(CBIN / "Normalizer"), bp, "-b"], capture_output=True, text=True, timeout=norm_timeout)
            if rn.returncode != 0:
                return -1, -1, -1, "norm_err", f"Normalizer rc={rn.returncode}: {rn.stderr[:120]}"
            _, bg2, n_gens = parse_normalizer_output(rn.stdout)
            note = "normalizer_b"
        except subprocess.TimeoutExpired:
            return -1, -1, -1, "norm_timeout", f"Normalizer TIMEOUT_{norm_timeout}s"
        finally:
            if os.path.exists(bp):
                os.unlink(bp)

    code = (
        GAP_ENGINE_A_LIB
        + f"\nres := CountArithForBravais({gap_mat_list(bg2)}, {gap_mat_list(n_gens)}, {dim}, {fdim}, {irred_prime_filter});\n"
        + 'Print("ARITH_RES=", res[1], ",", res[2], ",", res[3], "\\n");\nQUIT;\n'
    )
    with tempfile.NamedTemporaryFile("w", prefix="arithA1_", suffix=".g", delete=False) as tf:
        tf.write(code)
        gp = tf.name
    try:
        rg = subprocess.run([GAP_BIN, "-q", "--quitonbreak", "-o", "6g", gp], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=gap_timeout)
        if rg.returncode != 0:
            return -1, -1, -1, note, f"GAP rc={rg.returncode}: {rg.stderr[:200]}"
        m = re.search(r"ARITH_RES=(\d+),(\d+),(\d+)", rg.stdout)
        if not m:
            return -1, -1, -1, note, f"No ARITH_RES: {rg.stdout[-200:]}"
        return int(m.group(1)), int(m.group(2)), int(m.group(3)), note, None
    except subprocess.TimeoutExpired:
        return -1, -1, -1, note, f"GAP TIMEOUT_{gap_timeout}s"
    finally:
        if os.path.exists(gp):
            os.unlink(gp)


def run_engine_b_qtoz(gens, dim, order, fdim=None, timeout=120, use_a_flag=True):
    """
    Run CARAT `QtoZ -a -q` (or `QtoZ -q`) on a single Q-class.
    Returns (z_count, error).
    """
    if (order is None or order <= 2):
        fd = fdim if fdim is not None else compute_fdim_exact(gens, dim)
        if fd == dim * (dim + 1) // 2:
            return 1, None
    txt = format_carat_grp(dim, gens, order)
    with tempfile.NamedTemporaryFile("w", suffix=".grp", delete=False) as tf:
        tf.write(txt)
        p = tf.name
    try:
        cmd = [str(CBIN / "QtoZ"), p, "-a", "-q"] if use_a_flag else [str(CBIN / "QtoZ"), p, "-q"]
        r = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if r.returncode != 0:
            return -1, f"QtoZ rc={r.returncode}: {r.stderr[:120]}"
        if use_a_flag:
            headers = re.findall(r"^#g\d+[^\n%]*", r.stdout, re.M)
            if not headers:
                return -1, f"QtoZ -a empty output: stderr={r.stderr[:120]}"
            tot = 0
            for h in headers:
                mz = re.search(r"z(\d+)", h)
                tot += int(mz.group(1)) if mz else 1
            return tot, None
        else:
            nz = len(re.findall(r"^#g\d+", r.stdout, re.M))
            if nz == 0:
                return -1, f"QtoZ empty output: stderr={r.stderr[:120]}"
            return nz, None
    except subprocess.TimeoutExpired:
        return -1, f"QtoZ TIMEOUT_{timeout}s"
    finally:
        if os.path.exists(p):
            os.unlink(p)
