#!/usr/bin/env python3
"""
Track A1: Enumerate all 7D Arithmetic Crystal Classes in:
  - Zone 1: Homogeneous Irreducible (1 crystal family `7`, uniting the 3 IMF Q-classes
            7-1 [W(B_7)], 7-2 [W(A_7) x C_2], 7-3 [W(E_7)] across 7 Bravais lattices)
            via Engine A (irred_prime_filter=7, exact N_{GL(7,Z)}(B_i) = B_i since dim F(B_i) = 1
            and every B_i is maximal finite in GL(7, Z) with fixed unique form!)
  - Zone 4: Homogeneous Triclinic (1 family: 1,1,1,1,1,1,1; 1 Bravais lattice) -> exact 2 ({I_7}, {+-I_7})

Verifies exact equality across all 3 irreducible dual Bravais pairs:
  D_7 <-> D_7*, A_7 <-> A_7*, E_7 <-> E_7*.
Outputs: data/arith_7d/zone1_zone4.json
"""
import concurrent.futures
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import ROOT
from arith_core import run_engine_a_single_bravais


def run_one(b):
    t0 = time.time()
    cnt, mccs, nauts, note, err = run_engine_a_single_bravais(
        b["raw"], dim=7, fdim=b["fdim"], norm_timeout=120, gap_timeout=600,
        irred_prime_filter=(7 if b["fdim"] == 1 else 0),
    )
    dt = time.time() - t0
    return b["id"], b["family"], b.get("imf_qclass", ""), b["order"], b["fdim"], b["dual_id"], cnt, mccs, nauts, note, dt, err


def main():
    t0 = time.time()
    out_path = ROOT / "data" / "arith_7d" / "zone1_zone4.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)

    b7 = json.loads((ROOT / "data" / "stage4_final" / "bravais_7d_complete.json").read_text())["groups"]
    hom_brav = [b for b in b7 if b["fdim"] in (1, 28)]
    assert len(hom_brav) == 8, f"Expected 7 irred + 1 triclinic = 8, got {len(hom_brav)}"

    results = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=8) as ex:
        for rec in ex.map(run_one, hom_brav):
            bid, fam, imf_qc, order, fdim, dual_id, cnt, mccs, nauts, note, dt, err = rec
            if err:
                raise RuntimeError(f"Failed on id={bid} ({fam}): {err}")
            print(f"  id={bid:4d} fam={fam:16s} imf={imf_qc:4s} ord={order:7d} fdim={fdim:2d} -> arith={cnt:4d} ({note}, {dt:.1f}s)", flush=True)
            entry = {
                "bravais_id": bid,
                "family": fam,
                "order": order,
                "fdim": fdim,
                "dual_id": dual_id,
                "arith_classes": cnt,
                "match_ccs": mccs,
                "norm_auts": nauts,
                "method": note,
                "elapsed_sec": round(dt, 2),
            }
            if imf_qc:
                entry["imf_qclass"] = imf_qc
            results.append(entry)

    # Verify exact duality equality across all 3 dual pairs (D_7/D_7*, A_7/A_7*, E_7/E_7*)
    by_id = {r["bravais_id"]: r for r in results}
    for r in results:
        d_rec = by_id[r["dual_id"]]
        assert r["arith_classes"] == d_rec["arith_classes"], (
            f"DUALITY MISMATCH: id={r['bravais_id']} ({r['arith_classes']}) != dual id={d_rec['bravais_id']} ({d_rec['arith_classes']})"
        )

    by_fam = defaultdict(int)
    by_imf = defaultdict(int)
    for r in results:
        by_fam[r["family"]] += r["arith_classes"]
        if "imf_qclass" in r:
            by_imf[r["imf_qclass"]] += r["arith_classes"]

    irred_tot = sum(r["arith_classes"] for r in results if r["fdim"] == 1)
    tric_tot = sum(r["arith_classes"] for r in results if r["fdim"] == 28)
    out = {
        "metadata": {
            "dimension": 7,
            "track": "A1_zone1_zone4",
            "irred_bravais_count": 7,
            "irred_arith_classes": irred_tot,
            "triclinic_arith_classes": tric_tot,
            "total_hom_arith_classes": irred_tot + tric_tot,
            "duality_check": "PASS",
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "by_family": dict(sorted(by_fam.items())),
        "by_imf_qclass": dict(sorted(by_imf.items())),
        "by_bravais": results,
    }
    out_path.write_text(json.dumps(out, indent=2))
    print(f"Track A1 DONE in {time.time()-t0:.1f}s: irred={irred_tot}, triclinic={tric_tot}, total={irred_tot+tric_tot} (duality PASS!)", flush=True)


if __name__ == "__main__":
    main()
