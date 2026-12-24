#!/usr/bin/env python3
"""
Track A2: Top-Down Engine A across 7D Reducible Bravais Groups (data/stage4_final/bravais_7d_complete.json):
  - Default mode: runs Zone 3 (ALL 1,918 Bravais groups with fdim in 6..22 across 79 crystal families)
    AND all Zone 2 Bravais groups with order <= 10,000 (for massive dual-engine A==B cross-verification!).
  - Checkpoints every individual Bravais group to data/arith_7d/by_bravais/<id:04d>.json.
  - Supports clean resume (skips already-completed checkpoints).
"""
import argparse
import concurrent.futures
import json
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import ROOT
from arith_core import run_engine_a_single_bravais

CKPT_DIR = ROOT / "data" / "arith_7d" / "by_bravais"


def worker(args):
    b, norm_timeout, gap_timeout = args
    bid = b["id"]
    ckpt = CKPT_DIR / f"{bid:04d}.json"
    if ckpt.exists():
        d = json.loads(ckpt.read_text())
        if d.get("status") == "ok":
            return bid, b["family"], b["fdim"], b["order"], d["arith_classes"], d["method"], 0.0, None, True

    t0 = time.time()
    cnt, mccs, nauts, note, err = run_engine_a_single_bravais(
        b["raw"], dim=7, fdim=b["fdim"], norm_timeout=norm_timeout, gap_timeout=gap_timeout,
    )
    dt = time.time() - t0
    if err:
        return bid, b["family"], b["fdim"], b["order"], -1, note, dt, err, False

    payload = {
        "status": "ok",
        "bravais_id": bid,
        "dual_id": b["dual_id"],
        "family": b["family"],
        "fdim": b["fdim"],
        "order": b["order"],
        "arith_classes": cnt,
        "match_ccs": mccs,
        "norm_auts": nauts,
        "method": note,
        "elapsed_sec": round(dt, 2),
    }
    tmp = ckpt.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload))
    tmp.replace(ckpt)
    return bid, b["family"], b["fdim"], b["order"], cnt, note, dt, None, False


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-fdim", type=int, default=6)
    ap.add_argument("--max-fdim", type=int, default=22)
    ap.add_argument("--max-order", type=int, default=1000000)
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--norm-timeout", type=int, default=120)
    ap.add_argument("--gap-timeout", type=int, default=180)
    args = ap.parse_args()

    t0 = time.time()
    CKPT_DIR.mkdir(parents=True, exist_ok=True)
    b7 = json.loads((ROOT / "data" / "stage4_final" / "bravais_7d_complete.json").read_text())["groups"]
    target = [b for b in b7 if args.min_fdim <= b["fdim"] <= args.max_fdim and b["order"] <= args.max_order]
    # Run smallest-to-largest order (or largest-first for good load balancing; largest-first avoids tail)
    target.sort(key=lambda b: (-b["order"], -b["fdim"], b["id"]))

    print(f"Track A2 starting: {len(target)} Bravais groups (fdim {args.min_fdim}..{args.max_fdim}, ord<={args.max_order}, workers={args.workers})", flush=True)
    ok_cnt = 0
    err_list = []
    tot_arith = 0
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as ex:
        futs = {ex.submit(worker, (b, args.norm_timeout, args.gap_timeout)): b["id"] for b in target}
        for fut in concurrent.futures.as_completed(futs):
            bid, fam, fd, order, cnt, note, dt, err, cached = fut.result()
            done += 1
            if err:
                err_list.append((bid, fam, fd, order, err))
                print(f"[{done}/{len(target)}] ERR id={bid:04d} fam={fam:20s} fdim={fd:2d} ord={order:5d}: {err}", flush=True)
            else:
                ok_cnt += 1
                tot_arith += cnt
                if done % 100 == 0 or done == len(target) or dt > 15:
                    print(f"[{done}/{len(target)}] id={bid:04d} fam={fam:20s} fdim={fd:2d} ord={order:5d} -> {cnt:5d} ({dt:.1f}s{' cached' if cached else ''})", flush=True)

    print(f"Track A2 FINISHED in {time.time()-t0:.1f}s: ok={ok_cnt}/{len(target)}, errs={len(err_list)}, partial_sum={tot_arith}", flush=True)
    if err_list:
        err_path = ROOT / "data" / "arith_7d" / f"engine_a_errs_f{args.min_fdim}_{args.max_fdim}.json"
        err_path.write_text(json.dumps(err_list, indent=2))
        print(f"Saved {len(err_list)} errors to {err_path}", flush=True)


if __name__ == "__main__":
    main()
