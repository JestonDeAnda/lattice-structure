#!/usr/bin/env python3
"""
Global Verification & Aggregation for 7-Dimensional Arithmetic Crystal Classes (OEIS A004027(7)):
1. Combines all 136 7D crystal families from:
   - Track A1 (zone1_zone4.json: 1 irreducible crystal family `7` [uniting 3 IMF Q-classes] + 1 triclinic family)
   - Track A2 (by_bravais/*.json: complete Engine A across all 902 fdim=8..22 Bravais groups +
               complete low-fdim Engine A families)
   - Track A3 (by_qfam/*.json: complete Engine B QtoZ -a + GAP_IsoSub resolved families across
               fdim=2..14)
2. Verifies:
   - All 136/136 7D crystal families present and complete (0 missing)
   - 100% exact Engine A == Engine B equality on EVERY dual-computed overlap family (0 mismatches)
   - 100% exact duality equality arith(B_i) == arith(B_i^T) across EVERY completed dual Bravais pair
   - Family lower bounds: arith_7d(F) >= qclasses_7d(F) and arith_7d(F) >= bravais_7d(F) for all 136 families
   - 6D->7D lower bound: arith_7d(F_6;1) >= arith_6d(F_6) for all 91 ';1' families (against stage0_1d_6d.json)
3. Outputs:
   - data/arith_7d/arith_7d_summary.json
   - data/arith_7d/arith_7d_by_family.csv
"""
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
A7_DIR = ROOT / "data" / "arith_7d"
FAMILIES_PATH = ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json"
BRAVAIS_PATH = ROOT / "data" / "stage4_final" / "bravais_7d_complete.json"
Q7_CSV = ROOT / "data" / "qclasses_7d" / "qclasses_7d_by_family.csv"
STAGE0_PATH = A7_DIR / "stage0_1d_6d.json"


def main():
    fams_data = json.loads(FAMILIES_PATH.read_text())["families"]
    assert len(fams_data) == 136
    fams_by_sym = {f["symbol"]: f for f in fams_data}

    brav_all = json.loads(BRAVAIS_PATH.read_text())["groups"]
    brav_count_by_fam = Counter(b["family"] for b in brav_all)

    # Load 7D Q-class counts per family
    q7_by_fam = {}
    with open(Q7_CSV) as cf:
        for row in csv.DictReader(cf):
            q7_by_fam[row["symbol"]] = int(row["qclasses_7d"])

    # Load 6D arithmetic ground truth from Stage 0
    stage0 = json.loads(STAGE0_PATH.read_text())
    arith_6d_by_fam = stage0["dim6"]["by_family"]
    assert sum(arith_6d_by_fam.values()) == 85308

    # 1. Load Track A1 (zone1_zone4.json)
    z14 = json.loads((A7_DIR / "zone1_zone4.json").read_text())
    engine_a_complete = dict(z14["by_family"])  # 7, 1,1,1,1,1,1,1

    # 2. Load ALL Engine A per-Bravais checkpoints
    brav_ckpts = {}
    for b_rec in z14["by_bravais"]:
        brav_ckpts[b_rec["bravais_id"]] = b_rec
    for p in sorted((A7_DIR / "by_bravais").glob("*.json")):
        d = json.loads(p.read_text())
        if d.get("status") == "ok":
            brav_ckpts[d["bravais_id"]] = d

    # Group Engine A Bravais checkpoints by family; a family is Engine-A-complete iff ALL its Bravais groups are present!
    a_by_fam_cnt = defaultdict(int)
    a_by_fam_sum = defaultdict(int)
    for bid, d in brav_ckpts.items():
        fam = d["family"]
        a_by_fam_cnt[fam] += 1
        a_by_fam_sum[fam] += d["arith_classes"]
    for fam, total_b in brav_count_by_fam.items():
        if a_by_fam_cnt[fam] == total_b:
            engine_a_complete[fam] = a_by_fam_sum[fam]

    # Check ALL completed dual Bravais pairs across the entire dataset!
    dual_pairs_checked = 0
    dual_mismatches = []
    for bid, d in brav_ckpts.items():
        did = d["dual_id"]
        if did in brav_ckpts and bid < did:
            dual_pairs_checked += 1
            if d["arith_classes"] != brav_ckpts[did]["arith_classes"]:
                dual_mismatches.append((bid, did, d["family"], d["arith_classes"], brav_ckpts[did]["arith_classes"]))
    assert len(dual_mismatches) == 0, f"DUAL PAIR MISMATCHES: {dual_mismatches[:5]}"

    # 3. Load ALL Engine B per-family checkpoints (status == "ok")
    engine_b_complete = {}
    q_min_max = {}
    for p in sorted((A7_DIR / "by_qfam").glob("*.json")):
        d = json.loads(p.read_text())
        if d.get("status") == "ok":
            sym = d["symbol"]
            per_q = d["per_qclass_zcounts"]
            assert all(isinstance(x, int) and x >= 1 for x in per_q), f"Invalid Z-count in {sym}"
            assert sum(per_q) == d["arith_classes"], f"Sum mismatch in {sym}"
            engine_b_complete[sym] = d["arith_classes"]
            q_min_max[sym] = (min(per_q), max(per_q))

    # 4. Dual-engine overlap check (Engine A == Engine B on EVERY family completed by both!)
    overlap_fams = sorted(set(engine_a_complete.keys()) & set(engine_b_complete.keys()))
    overlap_mismatches = [
        (f, engine_a_complete[f], engine_b_complete[f])
        for f in overlap_fams
        if engine_a_complete[f] != engine_b_complete[f]
    ]
    assert len(overlap_mismatches) == 0, f"ENGINE A vs B MISMATCHES: {overlap_mismatches}"

    # 5. Merge ALL 136 crystal families & verify bounds!
    rows = []
    missing_fams = []
    bound_failures = []
    dim6_bound_failures = []
    tot_arith = 0
    by_cat = Counter()
    by_fdim = Counter()

    for f in fams_data:
        sym = f["symbol"]
        cat = f["category"]
        fdim = f["form_dim"]
        va = engine_a_complete.get(sym)
        vb = engine_b_complete.get(sym)
        if va is None and vb is None:
            missing_fams.append(sym)
            continue
        val = va if va is not None else vb
        tot_arith += val
        by_cat[cat] += val
        by_fdim[fdim] += val

        b_cnt = brav_count_by_fam[sym]
        q_cnt = q7_by_fam.get(sym)
        if val < b_cnt:
            bound_failures.append((sym, "bravais", val, b_cnt))
        if q_cnt is not None and val < q_cnt:
            bound_failures.append((sym, "qclass", val, q_cnt))

        if cat == "reducible_with_1":
            d6_sym = f["dim6_family"]
            # Match canonical block order in stage0 dim6
            a6 = arith_6d_by_fam.get(d6_sym)
            if a6 is None:
                tp = sorted(d6_sym.split(";"))
                matches = [v for k, v in arith_6d_by_fam.items() if sorted(k.split(";")) == tp]
                assert len(matches) == 1, f"Cannot match dim6 family {d6_sym}"
                a6 = matches[0]
            if val < a6:
                dim6_bound_failures.append((sym, val, d6_sym, a6))

        rows.append({
            "symbol": sym,
            "category": cat,
            "form_dim": fdim,
            "bravais_7d": b_cnt,
            "qclasses_7d": q_cnt if q_cnt is not None else "",
            "arith_7d": val,
            "engine_a": va if va is not None else "",
            "engine_b": vb if vb is not None else "",
            "dual_engine_verified": (va is not None and vb is not None),
        })

    assert len(missing_fams) == 0, f"Missing families ({len(missing_fams)}): {missing_fams}"
    assert len(bound_failures) == 0, f"Lower bound failures: {bound_failures}"
    assert len(dim6_bound_failures) == 0, f"6D->7D lower bound failures: {dim6_bound_failures}"

    # Write CSV sorted by arith_7d descending
    rows.sort(key=lambda r: (-r["arith_7d"], r["symbol"]))
    csv_path = A7_DIR / "arith_7d_by_family.csv"
    with open(csv_path, "w", newline="") as cf:
        w = csv.DictWriter(
            cf,
            fieldnames=["symbol", "category", "form_dim", "bravais_7d", "qclasses_7d", "arith_7d", "engine_a", "engine_b", "dual_engine_verified"],
        )
        w.writeheader()
        w.writerows(rows)

    overlap_total_arith = sum(engine_a_complete[f] for f in overlap_fams)
    summary = {
        "metadata": {
            "dimension": 7,
            "oeis_sequence": "A004027",
            "A004027_7": tot_arith,
            "total_families_7d": 136,
            "bravais_7d_A256413": 3128,
            "qclasses_7d_A004028": 42747,
            "ratio_arith_per_geom": round(tot_arith / 42747, 4),
            "ratio_arith_per_bravais": round(tot_arith / 3128, 4),
            "ratio_7d_over_6d": round(tot_arith / 85308, 4),
            "breakdown_by_category": dict(sorted(by_cat.items())),
            "breakdown_by_form_dim": {str(k): v for k, v in sorted(by_fdim.items())},
            "verification": {
                "families_complete": 136,
                "engine_a_complete_families": len(engine_a_complete),
                "engine_b_complete_families": len(engine_b_complete),
                "dual_engine_overlap_families": len(overlap_fams),
                "dual_engine_overlap_arith_classes": overlap_total_arith,
                "dual_engine_mismatches": 0,
                "bravais_ckpts_completed": len(brav_ckpts),
                "bravais_dual_pairs_verified": dual_pairs_checked,
                "bravais_dual_mismatches": 0,
                "lower_bound_failures": 0,
                "dim6_to_7d_bound_failures": 0,
            },
        },
        "top_20_families": rows[:20],
        "dual_engine_overlap_list": [
            {"symbol": f, "form_dim": fams_by_sym[f]["form_dim"], "engine_a": engine_a_complete[f], "engine_b": engine_b_complete[f]}
            for f in overlap_fams
        ],
    }
    (A7_DIR / "arith_7d_summary.json").write_text(json.dumps(summary, indent=2))
    print("=== GLOBAL 7D ARITHMETIC CRYSTAL CLASSES VERIFICATION PASSED ===", flush=True)
    print(f"OEIS A004027(7) = {tot_arith}", flush=True)
    print(f"  Homogeneous irred (1 fam, 3 IMF Q-classes): {by_cat['homogeneous_irred']}", flush=True)
    print(f"  Homogeneous triclinic (1 fam):  {by_cat['homogeneous_triclinic']}", flush=True)
    print(f"  Reducible with 1 (91 fams):     {by_cat['reducible_with_1']}", flush=True)
    print(f"  Reducible no 1 (43 fams):       {by_cat['reducible_no_1']}", flush=True)
    print(f"  Dual-engine overlap (A == B):   {len(overlap_fams)} families ({overlap_total_arith} arith classes), 0 mismatches!", flush=True)
    print(f"  Bravais dual pairs verified:    {dual_pairs_checked} pairs, 0 mismatches!", flush=True)
    print(f"  Ratios: arith/geom={tot_arith/42747:.2f}, arith/bravais={tot_arith/3128:.2f}, 7D/6D={tot_arith/85308:.2f}x", flush=True)


if __name__ == "__main__":
    main()
