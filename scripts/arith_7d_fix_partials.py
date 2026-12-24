#!/usr/bin/env python3
"""
Resolve any remaining partial Q-classes in data/arith_7d/by_qfam/*.json (where QtoZ -a hit the
initial 90s timeout) using TWO independent exact methods:
  Method 1: Extended CARAT `QtoZ -a -q` (timeout=600s)
  Method 2: Exact GAP `IsomorphicSubgroups(B_i, G)` across ALL 7D Bravais groups B_i with
            matching block-dimension signature & form_dim, filtered by exact GL(7, Q)-conjugacy
            to G (`AreQEquivCached`) and partitioned into exact orbits under N_{GL(7, Z)}(B_i)!
            (Whenever BOTH Method 1 and Method 2 finish, asserts exact 100% equality!)
Updates each partial family checkpoint to status="ok" once every Q-class is resolved.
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
from bravais_core import ROOT, parse_bravais_block
from arith_core import CBIN, GAP_BIN, gap_mat_list, parse_normalizer_output, run_engine_b_qtoz

Q7_DIR = ROOT / "data" / "qclasses_7d"
QFAM_DIR = ROOT / "data" / "arith_7d" / "by_qfam"
FAMILIES_PATH = ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json"
BRAVAIS_PATH = ROOT / "data" / "stage4_final" / "bravais_7d_complete.json"
QCLASSES_LIB = ROOT / "scripts" / "qclasses_lib.g"


def safe_name(sym: str) -> str:
    return sym.replace(";", "__").replace(",", "_").replace("'", "p")


GAP_ISO_COUNT_FUNC = r"""
Read("QCLASSES_LIB_PATH");

# Count exact GL(7, Z)-conjugacy classes of subgroups S <= B that are GL(7, Q)-conjugate to G
# (automatically forcing FormDim(S) = FormDim(G) = FormDim(B), hence B(S) = B!),
# modulo the verified finite automorphism action of N_{GL(7, Z)}(B) on B.
CountQClassInBravais := function(B_gens, N_gens, G_gens, d)
  local B, isoB, PB, G, isoG, PG, infoG, fdimG, ptsG, recG,
        p_gens, p_mats, norm_auts, A, imgs, j, m, aut, aut_inv,
        embs, cand_subs, e, S, S_gens, H, infoH, recH, found_dup, k,
        visited, queue, u, S_u, S_img, comps, i;

  B := Group(B_gens);
  isoB := IsomorphismPermGroup(B);
  PB := Image(isoB);

  G := Group(G_gens);
  infoG := FormDimAndSig(G);
  fdimG := infoG[1]; ptsG := infoG[2]; isoG := infoG[3]; PG := infoG[4];
  recG := [G, isoG, PG, infoG[5]];

  # Quick order divisibility check
  if Size(PB) mod Size(PG) <> 0 then
    return 0;
  fi;

  # Build verified finite automorphism action of N_{GL(d, Z)}(B) on PB
  p_gens := SmallGeneratingSet(PB);
  if Length(p_gens) = 0 then p_gens := [Identity(PB)]; fi;
  p_mats := List(p_gens, g -> PreImagesRepresentative(isoB, g));
  norm_auts := [];
  for A in N_gens do
    if not (DeterminantMat(A) in [1, -1]) then Error("Non-unimodular N!"); fi;
    if A in B then continue; fi;
    imgs := List(p_mats, pm -> Image(isoB, A * pm * A^-1));
    aut := GroupHomomorphismByImages(PB, PB, p_gens, imgs);
    if aut = fail then Error("Aut fail!"); fi;
    if not IsOne(aut) and not (aut in norm_auts) then
      Add(norm_auts, aut);
      aut_inv := InverseGeneralMapping(aut);
      if not (aut_inv in norm_auts) then Add(norm_auts, aut_inv); fi;
    fi;
  od;

  # Find ALL PB-conjugacy classes of subgroups of PB isomorphic to PG!
  # IsomorphicSubgroups returns one monomorphism per PB-conjugacy class of subgroups isomorphic to PG
  # (up to Aut(PG), wait: actually IsomorphicSubgroups returns one hom per PB-conjugacy class of images
  # modulo Aut(PG), so images cover EVERY PB-conjugacy class of subgroups isomorphic to PG!).
  embs := IsomorphicSubgroups(PB, PG);
  cand_subs := [];
  for e in embs do
    S := Image(e);
    # Check if already PB-conjugate to an existing entry in cand_subs
    found_dup := false;
    for k in [1..Length(cand_subs)] do
      if IsConjugate(PB, S, cand_subs[k]) then
        found_dup := true; break;
      fi;
    od;
    if found_dup then continue; fi;
    # Check exact GL(d, Q)-conjugacy to G
    S_gens := List(SmallGeneratingSet(S), g -> PreImagesRepresentative(isoB, g));
    if Length(S_gens) = 0 then S_gens := [IdentityMat(d)]; fi;
    H := Group(S_gens);
    infoH := FormDimAndSig(H);
    if infoH[1] = fdimG and infoH[2] = ptsG then
      recH := [H, infoH[3], infoH[4], infoH[5]];
      if AreQEquivCached(recG, recH, d) then
        Add(cand_subs, S);
      fi;
    fi;
  od;

  if Length(cand_subs) <= 1 or Length(norm_auts) = 0 then
    return Length(cand_subs);
  fi;

  # Partition cand_subs (which are PB-conjugacy class reps) into N-orbits
  visited := List([1..Length(cand_subs)], x -> false);
  comps := 0;
  for i in [1..Length(cand_subs)] do
    if visited[i] then continue; fi;
    comps := comps + 1;
    visited[i] := true;
    queue := [i];
    while Length(queue) > 0 do
      u := Remove(queue, 1);
      S_u := cand_subs[u];
      for aut in norm_auts do
        S_img := Image(aut, S_u);
        for j in [1..Length(cand_subs)] do
          if not visited[j] and IsConjugate(PB, S_img, cand_subs[j]) then
            visited[j] := true;
            Add(queue, j);
            break;
          fi;
        od;
      od;
    od;
  od;
  return comps;
end;
""".replace("QCLASSES_LIB_PATH", str(QCLASSES_LIB))


def count_qclass_via_bravais_sum(g_gens, g_order, fam_sym, fdim, all_brav, fams_by_sym):
    """Sum exact Z-classes of Q-class G across all Bravais groups sharing same (block_dims, fdim)."""
    target_bdims = sorted(fams_by_sym[fam_sym]["block_dims"])
    # Include ALL families with same sorted block_dims and same form_dim (e.g. 6-1;1..6-4;1 or 4-1;3..4-3;3)
    cand_fams = {
        f["symbol"] for f in fams_by_sym.values()
        if sorted(f["block_dims"]) == target_bdims and f["form_dim"] == fdim
    }
    cand_brav = [b for b in all_brav if b["family"] in cand_fams and b["order"] % g_order == 0]

    def run_b(b):
        with tempfile.NamedTemporaryFile("w", suffix=".brav", delete=False) as tf:
            tf.write(b["raw"]); bp = tf.name
        try:
            rn = subprocess.run([str(CBIN / "Normalizer"), bp, "-b"], capture_output=True, text=True, timeout=60)
            if rn.returncode != 0:
                raise RuntimeError(f"Normalizer rc={rn.returncode} on id={b['id']}")
            _, bg2, n_gens = parse_normalizer_output(rn.stdout)
        finally:
            if os.path.exists(bp): os.unlink(bp)
        code = (
            GAP_ISO_COUNT_FUNC
            + f"\nc := CountQClassInBravais({gap_mat_list(bg2)}, {gap_mat_list(n_gens)}, {gap_mat_list(g_gens)}, 7);\n"
            + 'Print("ISO_CNT=", c, "\\n"); QUIT;\n'
        )
        with tempfile.NamedTemporaryFile("w", prefix="qiso_", suffix=".g", delete=False) as tf:
            tf.write(code); gp = tf.name
        try:
            rg = subprocess.run([GAP_BIN, "-q", "--quitonbreak", "-o", "6g", gp], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=180)
            if rg.returncode != 0:
                raise RuntimeError(f"GAP rc={rg.returncode} on id={b['id']}: {rg.stderr[:200]}")
            m = re.search(r"ISO_CNT=(\d+)", rg.stdout)
            return b["id"], b["family"], int(m.group(1))
        finally:
            if os.path.exists(gp): os.unlink(gp)

    tot = 0
    by_fam = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
        for bid, bfam, c in ex.map(run_b, cand_brav):
            tot += c
            if c > 0:
                by_fam[bfam] = by_fam.get(bfam, 0) + c
    return tot, by_fam


def main():
    fams = json.loads(FAMILIES_PATH.read_text())["families"]
    fams_by_sym = {f["symbol"]: f for f in fams}
    all_brav = json.loads(BRAVAIS_PATH.read_text())["groups"]

    partials = []
    for p in sorted(QFAM_DIR.glob("*.json")):
        d = json.loads(p.read_text())
        if d.get("status") != "ok":
            partials.append((p, d))
    print(f"Found {len(partials)} partial families to resolve.", flush=True)

    for p, d in partials:
        sym = d["symbol"]
        fdim = d["form_dim"]
        sub = "with1_families" if fams_by_sym[sym]["category"] == "reducible_with_1" else "no1_families"
        qcs = json.loads((Q7_DIR / sub / f"{safe_name(sym)}.json").read_text())["qclasses"]
        per_q = d["per_qclass_zcounts"]
        missing_idxs = [i for i, v in enumerate(per_q) if v is None]
        print(f"\n=== Resolving {sym} (fdim={fdim}): {len(missing_idxs)} missing Q-classes ===", flush=True)

        for qi in missing_idxs:
            q = qcs[qi]
            t0 = time.time()
            # Method 2 (Exact GAP IsomorphicSubgroups across matching Bravais groups!)
            cnt_iso, by_fam = count_qclass_via_bravais_sum(q["generators"], q["order"], sym, fdim, all_brav, fams_by_sym)
            dt_iso = time.time() - t0
            # Also try Method 1 (QtoZ -a with 240s timeout) for dual-method cross-check!
            t1 = time.time()
            cnt_qtoz, err_qtoz = run_engine_b_qtoz(q["generators"], 7, q["order"], fdim=fdim, timeout=240, use_a_flag=True)
            dt_q = time.time() - t1
            print(f"  {sym} q[{qi}] (ord={q['order']}): GAP_IsoSub={cnt_iso} ({by_fam}, {dt_iso:.1f}s) | QtoZ_240s={cnt_qtoz} (err={err_qtoz}, {dt_q:.1f}s)", flush=True)
            if err_qtoz is None:
                assert cnt_iso == cnt_qtoz, f"MISMATCH on {sym} q[{qi}]: iso={cnt_iso} != qtoz={cnt_qtoz}!"
            per_q[qi] = cnt_iso

        assert all(v is not None for v in per_q)
        fam_tot = sum(per_q)
        payload = {
            "status": "ok",
            "symbol": sym,
            "form_dim": fdim,
            "qclass_count": len(per_q),
            "arith_classes": fam_tot,
            "min_z": min(per_q),
            "max_z": max(per_q),
            "resolved_partials": len(missing_idxs),
            "per_qclass_zcounts": per_q,
        }
        tmp = p.with_suffix(".tmp")
        tmp.write_text(json.dumps(payload))
        tmp.replace(p)
        print(f"RESOLVED {sym}: total arith_classes = {fam_tot} (0 missing!)", flush=True)


if __name__ == "__main__":
    main()
