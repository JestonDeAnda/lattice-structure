#!/usr/bin/env python3
"""
Track Q1: Enumerate all Homogeneous 7D Geometric Crystal Classes (Q-classes):
  - Triclinic family 1,1,1,1,1,1,1 (2 Q-classes: C_1 and C_2 = {+-I_7})
  - Irreducible families [7] = {7-1, 7-2, 7-3} via all Q-irreducible subgroups of
    the 3 maximal finite irreducible matrix groups in GL(7, Z) (GAP CrystCat ImfMatrixGroup(7, 1..3)).

Outputs:
  data/qclasses_7d/hom_7d.json
"""
import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
GAP_BIN = "/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap"
GAP_LIB_PATH = ROOT / "scripts" / "qclasses_lib.g"
OUT_PATH = ROOT / "data" / "qclasses_7d" / "hom_7d.json"

GAP_SCRIPT = r"""
Read("GAP_LIB_PLACEHOLDER");
SetPrintFormattingStatus("*stdout*", false);
LoadPackage("crystcat");

# Collect all Q-irreducible subgroups from all 3 IMF Q-classes in dim 7,
# keeping the ALREADY-COMPUTED permutation group S and iso (never re-calling IsomorphismPermGroup on 2.9M matrix groups!)
uniq_recs := [];
per_imf_counts := [];
total_cands := 0;

for idx in [1..ImfNumberQClasses(7)] do
  M := ImfMatrixGroup(7, idx);
  iso := IsomorphismPermGroup(M);
  P := Image(iso);
  ccs := ConjugacyClassesSubgroups(P);
  cnt_irred := 0;
  for c in ccs do
    S := Representative(c);
    # Since 7 is prime and phi(m) != 7, every Q-irreducible finite subgroup of GL(7, Q)
    # is absolutely irreducible; by Ito/Burnside, deg=7 must divide |S|.
    if Size(S) mod 7 <> 0 then continue; fi;
    s_ccs := ConjugacyClasses(S);
    s_sum := 0;
    pts := [];
    for cc in s_ccs do
      r := Representative(cc);
      m := PreImagesRepresentative(iso, r);
      m2 := m * m;
      m3 := m2 * m;
      tr1 := Trace(m);
      tr2 := Trace(m2);
      tr3 := Trace(m3);
      det := DeterminantMat(m);
      s_sum := s_sum + Size(cc) * (tr1^2 + tr2);
      Add(pts, [Size(cc), Order(r), tr1, tr2, tr3, det]);
    od;
    if s_sum = 2 * Size(S) then
      cnt_irred := cnt_irred + 1;
      total_cands := total_cands + 1;
      Sort(pts);
      sig := [Size(S), 1, pts];
      # Check against existing uniq_recs
      is_dup := false;
      gens_p := SmallGeneratingSet(S);
      gens_m := List(gens_p, g -> PreImagesRepresentative(iso, g));
      H := Group(gens_m);
      # Build direct bijection iso_S: H -> S via restriction of iso!
      recH := [H, iso, S, s_ccs];
      for u in uniq_recs do
        if u[1] = sig then
          if AreQEquivCached(u[2], recH, 7) then
            is_dup := true;
            break;
          fi;
        fi;
      od;
      if not is_dup then
        Add(uniq_recs, [sig, recH, gens_m, idx]);
      fi;
    fi;
  od;
  Add(per_imf_counts, [idx, Size(M), Length(ccs), cnt_irred]);
od;

Print("PER_IMF=", per_imf_counts, "\n");
Print("IRRED_CANDS=", total_cands, "\n");
Print("IRRED_UNIQ=", Length(uniq_recs), "\n");

for i in [1..Length(uniq_recs)] do
  u := uniq_recs[i];
  S := u[2][3];
  gens := u[3];
  if Size(S) <= 1000 then
    sdesc := StructureDescription(S);
  else
    sdesc := Concatenation("order_", String(Size(S)));
  fi;
  Print("QCLASS|", i, "|", Size(S), "|1|", Length(u[2][4]), "|", sdesc, "|", gens, "\n");
od;
QUIT;
""".replace("GAP_LIB_PLACEHOLDER", str(GAP_LIB_PATH))


def main():
    t0 = time.time()
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", prefix="qhom7d_", suffix=".g", delete=False) as tf:
        tf.write(GAP_SCRIPT)
        gpath = tf.name
    try:
        r = subprocess.run(
            [GAP_BIN, "-q", "--quitonbreak", "-o", "8g", gpath],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=600,
        )
        if r.returncode != 0:
            raise RuntimeError(f"GAP failed rc={r.returncode}\nstderr={r.stderr}\nstdout={r.stdout[-500:]}")
    finally:
        if os.path.exists(gpath):
            os.unlink(gpath)

    stdout = r.stdout
    m_uniq = re.search(r"IRRED_UNIQ=(\d+)", stdout)
    assert m_uniq, f"Missing IRRED_UNIQ in stdout:\n{stdout[-500:]}"
    irred_uniq = int(m_uniq.group(1))

    irred_classes = []
    for line in stdout.splitlines():
        if line.startswith("QCLASS|"):
            _, idx, order_s, fdim_s, ncc_s, sdesc, gens_s = line.split("|", 6)
            gens = json.loads(gens_s.replace(" ", ""))
            irred_classes.append({
                "id": f"irred_{int(idx):02d}",
                "family_group": "irred_7d",
                "order": int(order_s),
                "form_dim": int(fdim_s),
                "num_cc": int(ncc_s),
                "structure": sdesc,
                "generators": gens,
            })

    assert len(irred_classes) == irred_uniq

    I7 = [[1 if i == j else 0 for j in range(7)] for i in range(7)]
    negI7 = [[-1 if i == j else 0 for j in range(7)] for i in range(7)]
    triclinic_classes = [
        {
            "id": "triclinic_01",
            "family_group": "1,1,1,1,1,1,1",
            "order": 1,
            "form_dim": 28,
            "num_cc": 1,
            "structure": "1",
            "generators": [I7],
        },
        {
            "id": "triclinic_02",
            "family_group": "1,1,1,1,1,1,1",
            "order": 2,
            "form_dim": 28,
            "num_cc": 2,
            "structure": "C2",
            "generators": [negI7],
        },
    ]

    out = {
        "metadata": {
            "dimension": 7,
            "track": "Q1_homogeneous",
            "triclinic_count": len(triclinic_classes),
            "irreducible_count": len(irred_classes),
            "total_homogeneous_qclasses": len(triclinic_classes) + len(irred_classes),
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "triclinic": triclinic_classes,
        "irreducible": irred_classes,
    }
    OUT_PATH.write_text(json.dumps(out, indent=2))
    print(
        f"Track Q1 DONE in {time.time()-t0:.1f}s: triclinic={len(triclinic_classes)}, "
        f"irreducible={len(irred_classes)}, total={len(triclinic_classes)+len(irred_classes)}",
        flush=True,
    )


if __name__ == "__main__":
    main()
