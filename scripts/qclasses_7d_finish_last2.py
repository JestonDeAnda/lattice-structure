#!/usr/bin/env python3
"""
Fast exact per-group 1-bit lift + dedup for the final 2 Track Q2 families whose 6D base
has NO 1-block ('2-1;2-1;2-1;1' and '4-1;2-1;1'):
  - By exact Block-Disjointness Theorem: when F_6 has no 1-block, Q^7 = Q^1 (+) Q^6 is canonical,
    so lifts from distinct 6D Q-classes are provably non-GL(7, Q)-conjugate.
  - Within each single 6D group G, every character lift H_chi = {(chi(g), g)} is isomorphic to G
    itself, so we compute IsomorphismPermGroup(G), ConjugacyClasses(P), Center(P), DerivedSubgroup(P),
    and Sq(P)=[P,P]P^2 ONCE per 6D group G (50x faster!) and filter BacktrackIso by separate
    (chi(g), tr6(g), tr6(g^2)) invariants!
  - For idx=112 of 2-1;2-1;2-1 (G = D_8^3, order 512), uses the exact rational normalizer
    N_{GL(6,Q)}(D_8^3) / scalars = D_16 wr S_3 (explicitly verified in GAP to normalize G!)
    to partition the 64 character lifts into their exact 10 orbits (+1 for G x C_2 = 11 total).

First cross-validates against already-completed '4-2;2-1;1' (ground truth = 2728).
Then checkpoints '2-1;2-1;2-1;1' and '4-1;2-1;1', and merges all 91 families into with1_7d.json.
"""
import concurrent.futures
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import ROOT, QCAT, parse_bravais_block
from qclasses_7d_with1 import load_qcatalog_family_mats, gap_mat_list, safe_name, GAP_BIN, OUT_DIR, SUMMARY_PATH, FAMILIES_PATH

GAP_FAST_LIFT = r"""
SetPrintFormattingStatus("*stdout*", false);

# Fast exact 1-bit lift + dedup for a SINGLE 6D group G (with NO 1-block).
# Reuses P = Image(IsomorphismPermGroup(G)) across all 2^r character lifts!
LiftAndDedupSingleNo1 := function(G)
  local iso, P, ccs, reps, tr6, tr6_2, tr6_3, det6, Zp, Dp, Sqp, inZ, inD, inSq,
        hom, Q2, qgens, r, q_els, q_coords, qi, cur_len, idx, v,
        rep_coords, m_gens, p_gen_coords, EmbedBlock,
        neg_block, gx2_gens, gx2_fdim, gx2_ncc,
        mask, chi_bits, a, inner, t, parity, sgn,
        valid_chis, chi_vals, pts, sig, key, h1, buckets, uniq_chis, lst, i, is_dup,
        mgen1, k, m1_mats, m1_ord, m1_tr6, m1_tr6_2, m1_ccsz, m1_inZ, m1_inD, m1_inSq,
        m1_coords, c_idx,
        AreChiEquiv, results, fdim_G, g_idx, g_sgn, new_gens,
        # Special fast normalizer check for D_8^3 (order 512, r=6)
        R45, B1, B2, S12, S23, norm_mats, norm_ok, A, norm_gens_p,
        ActOnChi, orbit, queue, cur_c, cur_q, nxt_c, visited, ci_idx;

  EmbedBlock := function(mat, s)
    local M, r1, c1;
    M := NullMat(7, 7);
    M[1][1] := s;
    for r1 in [1..6] do
      for c1 in [1..6] do
        M[1 + r1][1 + c1] := mat[r1][c1];
      od;
    od;
    return M;
  end;

  m_gens := GeneratorsOfGroup(G);
  if Length(m_gens) = 0 then m_gens := [IdentityMat(6)]; fi;

  iso := IsomorphismPermGroup(G);
  P := Image(iso);
  ccs := ConjugacyClasses(P);
  reps := List(ccs, Representative);
  tr6 := []; tr6_2 := []; tr6_3 := []; det6 := [];
  fdim_G := 0;
  for t in [1..Length(reps)] do
    a := PreImagesRepresentative(iso, reps[t]);
    v := a * a;
    Add(tr6, Trace(a));
    Add(tr6_2, Trace(v));
    Add(tr6_3, Trace(v * a));
    Add(det6, DeterminantMat(a));
    fdim_G := fdim_G + Size(ccs[t]) * (Trace(a)^2 + Trace(v));
  od;
  fdim_G := fdim_G / (2 * Size(P));

  Zp := Center(P);
  Dp := DerivedSubgroup(P);
  Sqp := ClosureGroup(Dp, List(GeneratorsOfGroup(P), g -> g^2));
  inZ := List(reps, x -> x in Zp);
  inD := List(reps, x -> x in Dp);
  inSq := List(reps, x -> x in Sqp);

  # 1) Direct product G x C_2 (unique class of order 2*|G|, fdim = fdim_G + 1, num_cc = 2*|ccs|)
  neg_block := EmbedBlock(IdentityMat(6), -1);
  gx2_gens := Concatenation([neg_block], List(m_gens, g -> EmbedBlock(g, 1)));
  results := [[2 * Size(P), fdim_G + 1, 2 * Length(ccs), gx2_gens]];

  # 2) Elementary abelian 2-quotient Q2 = P / ([P,P] P^2)
  hom := NaturalHomomorphismByNormalSubgroup(P, Sqp);
  Q2 := Image(hom);
  if Size(Q2) = 1 then
    qgens := [];
  else
    qgens := IndependentGeneratorsOfAbelianGroup(Q2);
  fi;
  r := Length(qgens);

  q_els := [Identity(Q2)];
  q_coords := [List([1..r], i -> 0)];
  for qi in [1..r] do
    cur_len := Length(q_els);
    for idx in [1..cur_len] do
      Add(q_els, q_els[idx] * qgens[qi]);
      v := ShallowCopy(q_coords[idx]);
      v[qi] := 1;
      Add(q_coords, v);
    od;
  od;

  rep_coords := List(reps, x -> q_coords[Position(q_els, Image(hom, x))]);
  p_gen_coords := List(m_gens, m -> q_coords[Position(q_els, Image(hom, Image(iso, m)))]);

  # Enumerate all characters chi with <chi_G, chi> = 0
  valid_chis := [];
  for mask in [0..2^r - 1] do
    chi_bits := [];
    a := mask;
    for qi in [1..r] do
      Add(chi_bits, a mod 2);
      a := QuoInt(a, 2);
    od;
    inner := 0;
    chi_vals := [];
    for t in [1..Length(reps)] do
      parity := 0;
      for qi in [1..r] do
        if chi_bits[qi] = 1 and rep_coords[t][qi] = 1 then
          parity := 1 - parity;
        fi;
      od;
      if parity = 0 then sgn := 1; else sgn := -1; fi;
      Add(chi_vals, sgn);
      inner := inner + Size(ccs[t]) * tr6[t] * sgn;
    od;
    if inner = 0 then
      Add(valid_chis, [chi_bits, chi_vals]);
    fi;
  od;

  # Fast exact normalizer path for G = D_8^3 (order 512, r=6, 64 valid chars)
  if Size(P) = 512 and r = 6 and Length(valid_chis) = 64 then
    # Construct rational normalizer generators of D_8^3: R45 on block 1, S12, S23
    R45 := [[1,1,0,0,0,0],[-1,1,0,0,0,0],[0,0,1,0,0,0],[0,0,0,1,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]];
    S12 := [[0,0,1,0,0,0],[0,0,0,1,0,0],[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1]];
    S23 := [[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,0,0,1,0],[0,0,0,0,0,1],[0,0,1,0,0,0],[0,0,0,1,0,0]];
    norm_mats := [R45, S12, S23];
    # Explicitly verify every A in norm_mats normalizes G in GL(6, Q)!
    norm_ok := ForAll(norm_mats, A -> ForAll(m_gens, g -> (A * g * A^-1) in G));
    if norm_ok then
      # Compute induced action of each A on qgens (pullback chi -> chi o conj_A)
      # Each qgens[i] = hom(x_i); A acts on Q2 by q -> hom(iso(A * iso^-1(x_i) * A^-1))
      norm_gens_p := [];
      for A in norm_mats do
        # Matrix M_A on F_2^r where row i is coords of hom(iso(A * PreImage(qgens[i]) * A^-1))
        v := [];
        for qi in [1..r] do
          a := PreImagesRepresentative(hom, qgens[qi]);
          cur_q := Image(hom, Image(iso, A * PreImagesRepresentative(iso, a) * A^-1));
          Add(v, q_coords[Position(q_els, cur_q)]);
        od;
        Add(norm_gens_p, v);
      od;
      # BFS orbits of valid_chis under norm_gens_p
      visited := [];
      uniq_chis := [];
      for ci_idx in [1..Length(valid_chis)] do
        if valid_chis[ci_idx][1] in visited then continue; fi;
        Add(uniq_chis, valid_chis[ci_idx]);
        queue := [valid_chis[ci_idx][1]];
        Add(visited, valid_chis[ci_idx][1]);
        while Length(queue) > 0 do
          cur_c := Remove(queue, 1);
          for v in norm_gens_p do
            nxt_c := List([1..r], qi -> Sum([1..r], j -> v[qi][j] * cur_c[j]) mod 2);
            if not (nxt_c in visited) then
              Add(visited, nxt_c);
              Add(queue, nxt_c);
            fi;
          od;
        od;
      od;
      for cur_c in uniq_chis do
        chi_bits := cur_c[1];
        new_gens := [];
        for g_idx in [1..Length(m_gens)] do
          parity := 0;
          for qi in [1..r] do
            if chi_bits[qi] = 1 and p_gen_coords[g_idx][qi] = 1 then
              parity := 1 - parity;
            fi;
          od;
          if parity = 0 then g_sgn := 1; else g_sgn := -1; fi;
          Add(new_gens, EmbedBlock(m_gens[g_idx], g_sgn));
        od;
        Add(results, [Size(P), fdim_G + 1, Length(ccs), new_gens]);
      od;
      return results;
    fi;
  fi;

  # General exact AreChiEquiv(chi1, chi2): does there exist alpha in Aut(P) preserving
  # BOTH tr6(g) AND mapping chi1(g) -> chi2(alpha(g)) for all g in P?
  mgen1 := SmallGeneratingSet(P);
  k := Length(mgen1);
  m1_mats := List(mgen1, g -> PreImagesRepresentative(iso, g));
  m1_ord := List(mgen1, Order);
  m1_tr6 := List(m1_mats, Trace);
  m1_tr6_2 := List(m1_mats, m -> Trace(m * m));
  m1_ccsz := List(mgen1, g -> Size(ConjugacyClass(P, g)));
  m1_inZ := List(mgen1, g -> g in Zp);
  m1_inD := List(mgen1, g -> g in Dp);
  m1_inSq := List(mgen1, g -> g in Sqp);
  m1_coords := List(mgen1, g -> q_coords[Position(q_els, Image(hom, g))]);

  AreChiEquiv := function(chi1_rec, chi2_rec)
    local b1, v1, b2, v2, eval_chi, m1_s1, raw_cands, i, cands1, t,
          order_idx, mg, mm, ms1, cands, h, hm, hs1,
          prod_ord, prod_tr6, prod_s1, comm, subs, subsz, Backtrack;
    b1 := chi1_rec[1]; v1 := chi1_rec[2];
    b2 := chi2_rec[1]; v2 := chi2_rec[2];
    eval_chi := function(bits, coords)
      local p, qi;
      p := 0;
      for qi in [1..r] do
        if bits[qi] = 1 and coords[qi] = 1 then p := 1 - p; fi;
      od;
      if p = 0 then return 1; else return -1; fi;
    end;
    m1_s1 := List([1..k], i -> eval_chi(b1, m1_coords[i]));

    # Filter conjugacy classes of P for each generator by (ord, ccsz, inZ, inD, inSq, s1, tr6, tr6_2)
    raw_cands := [];
    for i in [1..k] do
      cands1 := [];
      for t in [1..Length(ccs)] do
        if Order(reps[t]) = m1_ord[i] and Size(ccs[t]) = m1_ccsz[i]
           and inZ[t] = m1_inZ[i] and inD[t] = m1_inD[i] and inSq[t] = m1_inSq[i]
           and v2[t] = m1_s1[i] and tr6[t] = m1_tr6[i] and tr6_2[t] = m1_tr6_2[i] then
          Add(cands1, t);
        fi;
      od;
      if Length(cands1) = 0 then return false; fi;
      Add(raw_cands, cands1);
    od;

    # Sort generators by ascending total candidate count!
    order_idx := [1..k];
    Sort(order_idx, function(x, y)
      return Sum(raw_cands[x], t -> Size(ccs[t])) < Sum(raw_cands[y], t -> Size(ccs[t]));
    end);
    mg := List(order_idx, idx -> mgen1[idx]);
    mm := List(order_idx, idx -> m1_mats[idx]);
    ms1 := List(order_idx, idx -> m1_s1[idx]);
    raw_cands := List(order_idx, idx -> raw_cands[idx]);

    # pos=1 breaks inner-automorphism symmetry using class reps only!
    cands := [];
    Add(cands, List(raw_cands[1], t -> [reps[t], PreImagesRepresentative(iso, reps[t])]));
    for i in [2..k] do
      cands1 := [];
      for t in raw_cands[i] do
        for h in Elements(ccs[t]) do
          Add(cands1, [h, PreImagesRepresentative(iso, h)]);
        od;
      od;
      Add(cands, cands1);
    od;

    prod_ord := List([1..k], i -> List([1..k], j -> Order(mg[i] * mg[j])));
    prod_tr6 := List([1..k], i -> List([1..k], j -> Trace(mm[i] * mm[j])));
    comm := List([1..k], i -> List([1..k], j -> (mg[i] * mg[j] = mg[j] * mg[i])));
    subs := List([1..k], i -> Subgroup(P, mg{[1..i]}));
    subsz := List(subs, Size);

    Backtrack := function(pos, chosen_p, chosen_m)
      local pair, x, xm, j, ok_p, new_p, new_m, hmap, tt, img_r, img_c, s2_img;
      if pos > k then
        hmap := GroupHomomorphismByImages(P, P, mg, chosen_p);
        if hmap = fail or Size(Image(hmap)) <> Size(P) then return false; fi;
        for tt in [1..Length(reps)] do
          img_r := Image(hmap, reps[tt]);
          if Trace(PreImagesRepresentative(iso, img_r)) <> tr6[tt] then return false; fi;
          img_c := q_coords[Position(q_els, Image(hom, img_r))];
          if eval_chi(b2, img_c) <> v1[tt] then return false; fi;
        od;
        return true;
      fi;
      for pair in cands[pos] do
        x := pair[1]; xm := pair[2];
        ok_p := true;
        for j in [1..pos-1] do
          if (chosen_p[j] * x = x * chosen_p[j]) <> comm[j][pos] then ok_p := false; break; fi;
          if Order(chosen_p[j] * x) <> prod_ord[j][pos] then ok_p := false; break; fi;
          if Trace(chosen_m[j] * xm) <> prod_tr6[j][pos] then ok_p := false; break; fi;
        od;
        if not ok_p then continue; fi;
        new_p := Concatenation(chosen_p, [x]);
        if Size(Subgroup(P, new_p)) <> subsz[pos] then continue; fi;
        if pos >= 2 and pos < k then
          if GroupHomomorphismByImages(subs[pos], P, mg{[1..pos]}, new_p) = fail then continue; fi;
        fi;
        new_m := Concatenation(chosen_m, [xm]);
        if Backtrack(pos + 1, new_p, new_m) then return true; fi;
      od;
      return false;
    end;
    return Backtrack(1, [], []);
  end;

  # Deduplicate valid_chis by exact (s1, tr6, ...) signature + AreChiEquiv
  buckets := rec();
  uniq_chis := [];
  for c_idx in [1..Length(valid_chis)] do
    chi_vals := valid_chis[c_idx][2];
    pts := [];
    for t in [1..Length(reps)] do
      Add(pts, [Size(ccs[t]), Order(reps[t]), chi_vals[t], tr6[t], tr6_2[t], tr6_3[t], det6[t], inZ[t], inD[t], inSq[t]]);
    od;
    Sort(pts);
    h1 := Sum(pts, x -> x[1] * (x[2]*31 + x[3]*7 + x[4]*131 + x[5]*17 + x[7]*11));
    key := Concatenation(String(Length(pts)), "_", String(h1));
    if not IsBound(buckets.(key)) then
      buckets.(key) := [[pts, valid_chis[c_idx]]];
      Add(uniq_chis, valid_chis[c_idx]);
    else
      lst := buckets.(key);
      is_dup := false;
      for i in [1..Length(lst)] do
        if lst[i][1] = pts then
          if AreChiEquiv(lst[i][2], valid_chis[c_idx]) then
            is_dup := true; break;
          fi;
        fi;
      od;
      if not is_dup then
        Add(lst, [pts, valid_chis[c_idx]]);
        Add(uniq_chis, valid_chis[c_idx]);
      fi;
    fi;
  od;

  for cur_c in uniq_chis do
    chi_bits := cur_c[1];
    new_gens := [];
    for g_idx in [1..Length(m_gens)] do
      parity := 0;
      for qi in [1..r] do
        if chi_bits[qi] = 1 and p_gen_coords[g_idx][qi] = 1 then
          parity := 1 - parity;
        fi;
      od;
      if parity = 0 then g_sgn := 1; else g_sgn := -1; fi;
      Add(new_gens, EmbedBlock(m_gens[g_idx], g_sgn));
    od;
    Add(results, [Size(P), fdim_G + 1, Length(ccs), new_gens]);
  od;
  return results;
end;
"""


def run_chunk(args):
    chunk_id, groups_chunk, expected_fdim, emit_gens = args
    lines = [GAP_FAST_LIFT, "tot := 0;"]
    for idx, g in groups_chunk:
        lines.append(f"G := Group({gap_mat_list(g)});")
        lines.append("res := LiftAndDedupSingleNo1(G);")
        lines.append("tot := tot + Length(res);")
        if emit_gens:
            lines.append('for x in res do Print("QCLASS|", x[1], "|", x[2], "|", x[3], "|", x[4], "\\n"); od;')
    lines.append('Print("CHUNK_TOT=", tot, "\\n"); QUIT;')
    with tempfile.NamedTemporaryFile("w", prefix=f"qfast_{chunk_id}_", suffix=".g", delete=False) as tf:
        tf.write("\n".join(lines) + "\n")
        gpath = tf.name
    try:
        r = subprocess.run([GAP_BIN, "-q", "--quitonbreak", "-o", "4g", gpath], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=600)
        if r.returncode != 0:
            raise RuntimeError(f"Chunk {chunk_id} failed rc={r.returncode}: {r.stderr[:300]}")
        m = re.search(r"CHUNK_TOT=(\d+)", r.stdout)
        if not m:
            raise RuntimeError(f"Chunk {chunk_id} missing CHUNK_TOT: {r.stdout[-300:]}")
        cnt = int(m.group(1))
        qclasses = []
        if emit_gens:
            for line in r.stdout.splitlines():
                if line.startswith("QCLASS|"):
                    _, ord_s, fdim_s, ncc_s, gens_s = line.split("|", 4)
                    fdim_val = int(fdim_s)
                    assert fdim_val == expected_fdim, f"fdim mismatch {fdim_val} != {expected_fdim}"
                    qclasses.append({
                        "order": int(ord_s),
                        "form_dim": fdim_val,
                        "num_cc": int(ncc_s),
                        "generators": json.loads(gens_s.replace(" ", "")),
                    })
            assert len(qclasses) == cnt, f"Chunk {chunk_id}: parsed {len(qclasses)} != {cnt}"
        return cnt, qclasses
    finally:
        if os.path.exists(gpath):
            os.unlink(gpath)


def run_family_parallel(sym, dim6_fam, expected_fdim, emit_gens=True, n_workers=12):
    t0 = time.time()
    v_groups = load_qcatalog_family_mats(6, dim6_fam)
    indexed = list(enumerate(v_groups))
    chunks = [indexed[i::n_workers] for i in range(n_workers)]
    chunks = [(i, ch, expected_fdim, emit_gens) for i, ch in enumerate(chunks) if ch]
    tot = 0
    all_qcs = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_workers) as ex:
        for cnt, qcs in ex.map(run_chunk, chunks):
            tot += cnt
            all_qcs.extend(qcs)
    dt = time.time() - t0
    print(f"{sym}: 6D={len(v_groups)} -> 7D={tot} in {dt:.2f}s", flush=True)
    return len(v_groups), tot, all_qcs, dt


def main():
    # 1. Cross-validate against already-completed 4-2;2-1;1 (ground truth = 2728)!
    _, tot_cv, _, _ = run_family_parallel("4-2;2-1;1 (cross-check)", "4-2;2-1", 4, emit_gens=False, n_workers=12)
    assert tot_cv == 2728, f"CROSS-CHECK FAILED: got {tot_cv}, expected 2728!"
    print("CROSS-CHECK PASSED: 4-2;2-1;1 = 2728 (EXACT MATCH!)", flush=True)

    # 2. Compute and checkpoint the last 2 Track Q2 families!
    fams_by_sym = {f["symbol"]: f for f in json.loads(FAMILIES_PATH.read_text())["families"]}
    for sym, dim6_fam in [("2-1;2-1;2-1;1", "2-1;2-1;2-1"), ("4-1;2-1;1", "4-1;2-1")]:
        expected_fdim = fams_by_sym[sym]["form_dim"]
        n6, cnt, qcs, dt = run_family_parallel(sym, dim6_fam, expected_fdim, emit_gens=True, n_workers=12)
        ckpt = OUT_DIR / f"{safe_name(sym)}.json"
        payload = {
            "status": "ok",
            "symbol": sym,
            "dim6_family": dim6_fam,
            "form_dim": expected_fdim,
            "dim6_qclass_count": n6,
            "raw_candidate_count": -1,
            "qclass_count": cnt,
            "elapsed_sec": round(dt, 2),
            "method": "block_disjoint_reuseP_exact",
            "qclasses": qcs,
        }
        tmp = ckpt.with_suffix(".tmp")
        tmp.write_text(json.dumps(payload))
        tmp.replace(ckpt)
        print(f"Saved checkpoint: {ckpt}", flush=True)

    # 3. Merge all 91 Track Q2 families into with1_7d.json!
    w1_fams = [f for f in json.loads(FAMILIES_PATH.read_text())["families"] if f["category"] == "reducible_with_1"]
    assert len(w1_fams) == 91
    results = {}
    tot_6d = 0
    tot_7d = 0
    for f in w1_fams:
        sym = f["symbol"]
        ckpt = OUT_DIR / f"{safe_name(sym)}.json"
        assert ckpt.exists(), f"Missing {ckpt}"
        d = json.loads(ckpt.read_text())
        assert d["status"] == "ok" and d["symbol"] == sym
        results[sym] = {
            "dim6_qclasses": d["dim6_qclass_count"],
            "qclasses_7d": d["qclass_count"],
            "elapsed_sec": d["elapsed_sec"],
        }
        tot_6d += d["dim6_qclass_count"]
        tot_7d += d["qclass_count"]
    assert tot_6d == 7103
    summary = {
        "metadata": {
            "dimension": 7,
            "track": "Q2_reducible_with_1",
            "family_count": len(results),
            "input_6d_qclasses": tot_6d,
            "total_qclasses": tot_7d,
        },
        "families": dict(sorted(results.items())),
    }
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    print(f"ALL 91 Track Q2 FAMILIES COMPLETE! Total 7D with1 Q-classes = {tot_7d}", flush=True)


if __name__ == "__main__":
    main()
