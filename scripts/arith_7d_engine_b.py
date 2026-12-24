#!/usr/bin/env python3
"""
Track A3: Bottom-Up Engine B (CARAT `QtoZ -a -q`) across 7D Q-classes in low-fdim families
(Zone 2: all 55 crystal families with fdim in 2..5, covering 38,352 Q-classes!).
  - Parallelizes across individual Q-classes within each family (or across families) using a worker pool.
  - Checkpoints per family to data/arith_7d/by_qfam/<safe_sym>.json (storing per-Q-class Z-counts!).
  - Supports clean resume and logs any individual Q-class timeout cleanly without halting the batch.
"""
import argparse
import concurrent.futures
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import ROOT
from arith_core import run_engine_b_qtoz

Q7_DIR = ROOT / "data" / "qclasses_7d"
FAMILIES_PATH = ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json"
OUT_DIR = ROOT / "data" / "arith_7d" / "by_qfam"


def safe_name(sym: str) -> str:
    return sym.replace(";", "__").replace(",", "_").replace("'", "p")


def qtoz_worker(args):
    q_idx, gens, order, fdim, timeout = args
    cnt, err = run_engine_b_qtoz(gens, 7, order, fdim=fdim, timeout=timeout, use_a_flag=True)
    return q_idx, order, cnt, err


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-fdim", type=int, default=2)
    ap.add_argument("--max-fdim", type=int, default=5)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--q-timeout", type=int, default=90)
    args = ap.parse_args()

    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fams = json.loads(FAMILIES_PATH.read_text())["families"]
    target_fams = [
        f for f in fams
        if f["category"] in ("reducible_with_1", "reducible_no_1")
        and args.min_fdim <= f["form_dim"] <= args.max_fdim
    ]
    # Load Q-class counts and sort smallest-to-largest or largest-first
    fam_entries = []
    for f in target_fams:
        sym = f["symbol"]
        sub = "with1_families" if f["category"] == "reducible_with_1" else "no1_families"
        qpath = Q7_DIR / sub / f"{safe_name(sym)}.json"
        d = json.loads(qpath.read_text())
        fam_entries.append((f, qpath, len(d["qclasses"])))
    fam_entries.sort(key=lambda x: x[2])

    print(
        f"Track A3 starting: {len(fam_entries)} families (fdim {args.min_fdim}..{args.max_fdim}), "
        f"total Q-classes={sum(x[2] for x in fam_entries)}, workers={args.workers}",
        flush=True,
    )

    tot_arith = 0
    ok_fams = 0
    bad_fams = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        for fi, (f, qpath, nq) in enumerate(fam_entries, 1):
            sym = f["symbol"]
            fdim = f["form_dim"]
            ckpt = OUT_DIR / f"{safe_name(sym)}.json"
            if ckpt.exists():
                cd = json.loads(ckpt.read_text())
                if cd.get("status") == "ok" and cd.get("symbol") == sym:
                    ok_fams += 1
                    tot_arith += cd["arith_classes"]
                    continue

            tf0 = time.time()
            qcs = json.loads(qpath.read_text())["qclasses"]
            tasks = [(i, q["generators"], q["order"], fdim, args.q_timeout) for i, q in enumerate(qcs)]
            per_q = [None] * len(qcs)
            errs = []
            for q_idx, order, cnt, err in ex.map(qtoz_worker, tasks, chunksize=1):
                if err:
                    errs.append({"q_idx": q_idx, "order": order, "error": err})
                else:
                    per_q[q_idx] = cnt

            dt = time.time() - tf0
            if errs:
                bad_fams.append((sym, len(errs), nq))
                payload = {
                    "status": "partial",
                    "symbol": sym,
                    "form_dim": fdim,
                    "qclass_count": nq,
                    "ok_count": nq - len(errs),
                    "error_count": len(errs),
                    "errors": errs[:50],
                    "partial_sum": sum(x for x in per_q if x is not None),
                    "per_qclass_zcounts": per_q,
                    "elapsed_sec": round(dt, 2),
                }
                ckpt.write_text(json.dumps(payload))
                print(f"[{fi}/{len(fam_entries)}] PARTIAL {sym:20s} (fdim={fdim}, Q={nq:4d}): ok={nq-len(errs)}/{nq}, errs={len(errs)}, dt={dt:.1f}s", flush=True)
            else:
                fam_tot = sum(per_q)
                ok_fams += 1
                tot_arith += fam_tot
                payload = {
                    "status": "ok",
                    "symbol": sym,
                    "form_dim": fdim,
                    "qclass_count": nq,
                    "arith_classes": fam_tot,
                    "min_z": min(per_q),
                    "max_z": max(per_q),
                    "per_qclass_zcounts": per_q,
                    "elapsed_sec": round(dt, 2),
                }
                tmp = ckpt.with_suffix(".tmp")
                tmp.write_text(json.dumps(payload))
                tmp.replace(ckpt)
                print(f"[{fi}/{len(fam_entries)}] OK      {sym:20s} (fdim={fdim}, Q={nq:4d}) -> arith={fam_tot:6d} (max_z={max(per_q):3d}, {dt:.1f}s)", flush=True)

    print(f"Track A3 FINISHED in {time.time()-t0:.1f}s: ok_fams={ok_fams}/{len(fam_entries)}, bad_fams={len(bad_fams)}, sum_ok={tot_arith}", flush=True)
    if bad_fams:
        print("  Partial/error families:", bad_fams, flush=True)


if __name__ == "__main__":
    main()
