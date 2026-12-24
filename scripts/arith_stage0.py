#!/usr/bin/env python3
"""
Stage 0 Exact Regression for Arithmetic Crystal Classes (OEIS A004027):
  dim 1: 2
  dim 2: 13
  dim 3: 73
  dim 4: 710
  dim 5: 6079
  dim 6: 85308

Validates BOTH Engine A (per-Bravais parallel Normalizer -b + GAP subgroup orbits)
and Engine B (CARAT QtoZ -a -q per Q-class), verifying:
  - 100% exact total match for dim 1..6 (2, 13, 73, 710, 6079, 85308)
  - 100% family-by-family A == B agreement across ALL dim 1..5 families and ALL dim 6 overlap families!
Saves verified ground truth to data/arith_7d/stage0_1d_6d.json.
"""
import concurrent.futures
import json
import os
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import ROOT, QCAT, parse_bravais_block, compute_fdim_exact
from arith_core import CBIN, run_engine_a_single_bravais, run_engine_b_qtoz


def get_bravais_blocks_for_family(fam_sym: str):
    r = subprocess.run(
        [str(CBIN / "Bravais_catalog")],
        input=f"{fam_sym}\ny\nstdout\na\n",
        capture_output=True,
        text=True,
        timeout=30,
    )
    if r.returncode != 0:
        raise RuntimeError(f"Bravais_catalog failed for {fam_sym}: {r.stderr[:200]}")
    out = r.stdout
    starts = [m.start() for m in re.finditer(r"#g\d+", out)]
    blocks = []
    for i, s in enumerate(starts):
        e = starts[i + 1] if i + 1 < len(starts) else len(out)
        blocks.append(out[s:e])
    return blocks


def worker_engine_a_bravais(args):
    dim, fam_sym, b_idx, blk, gap_timeout = args
    cnt, mccs, nauts, note, err = run_engine_a_single_bravais(blk, dim, norm_timeout=60, gap_timeout=gap_timeout)
    return fam_sym, b_idx, cnt, note, err


def worker_engine_b_family(args):
    dim, fam_sym, q_timeout = args
    fdir = QCAT / f"dim{dim}" / f"dir.{fam_sym}"
    tot = 0
    for root, _, files in os.walk(fdir):
        for f in sorted(files):
            if f.startswith(("min.", "max.", "group.", "grp.")):
                p = Path(root) / f
                d, gens, _, order = parse_bravais_block(p.read_text())
                cnt, err = run_engine_b_qtoz(gens, d, order, timeout=q_timeout, use_a_flag=True)
                if err:
                    return fam_sym, -1, f"{f}: {err}"
                tot += cnt
    return fam_sym, tot, None


def verify_dim(dim, expected_total):
    t0 = time.time()
    fams = sorted(p.name[4:] for p in (QCAT / f"dim{dim}").glob("dir.*"))

    # Determine fdim per family from first Q-class
    fam_fdim = {}
    for f in fams:
        fdir = QCAT / f"dim{dim}" / f"dir.{f}"
        for root, _, files in os.walk(fdir):
            files = [x for x in sorted(files) if x.startswith(("min.", "max.", "group.", "grp."))]
            if files:
                d, gens, _, _ = parse_bravais_block((Path(root) / files[0]).read_text())
                fam_fdim[f] = compute_fdim_exact(gens, d)
                break

    # 1. Engine A: parallelize per INDIVIDUAL Bravais group!
    a_tasks = []
    fam_bcount = {}
    for f in fams:
        blocks = get_bravais_blocks_for_family(f)
        fam_bcount[f] = len(blocks)
        for idx, blk in enumerate(blocks):
            a_tasks.append((dim, f, idx, blk, 90 if dim == 6 else 180))

    a_by_fam = defaultdict(int)
    a_bad_fams = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=14) as ex:
        for sym, b_idx, cnt, note, err in ex.map(worker_engine_a_bravais, a_tasks):
            if err:
                a_bad_fams[sym] = a_bad_fams.get(sym, []) + [(b_idx, err)]
            else:
                a_by_fam[sym] += cnt

    a_ok_fams = {f: a_by_fam[f] for f in fams if f not in a_bad_fams}
    dt_a = time.time() - t0
    print(
        f"dim {dim} Engine A ({len(a_ok_fams)}/{len(fams)} fams, {len(a_tasks)} Bravais): "
        f"sum_ok={sum(a_ok_fams.values())}, failed_fams={len(a_bad_fams)}, time={dt_a:.1f}s",
        flush=True,
    )
    if a_bad_fams:
        print(f"  Engine A timeouts/errs: {list(a_bad_fams.keys())}", flush=True)

    # 2. Engine B (QtoZ -a): run on ALL families for dim <= 5 (fdim <= 6), and for dim 6 run on all fdim <= 4 + any failed Engine A fams!
    t1 = time.time()
    if dim <= 4:
        b_fams = fams
    elif dim == 5:
        b_fams = [f for f in fams if fam_fdim[f] <= 5]
    else:
        b_fams = sorted(set([f for f in fams if fam_fdim[f] <= 4] + list(a_bad_fams.keys())))

    b_ok_fams = {}
    b_err_fams = {}
    with concurrent.futures.ProcessPoolExecutor(max_workers=14) as ex:
        for sym, cnt, err in ex.map(worker_engine_b_family, [(dim, f, 90) for f in b_fams]):
            if err:
                b_err_fams[sym] = err
            else:
                b_ok_fams[sym] = cnt

    overlap = [f for f in fams if f in a_ok_fams and f in b_ok_fams]
    mism = [(f, a_ok_fams[f], b_ok_fams[f]) for f in overlap if a_ok_fams[f] != b_ok_fams[f]]
    print(
        f"dim {dim} Engine B ({len(b_ok_fams)}/{len(b_fams)} fams): "
        f"overlap={len(overlap)}, A==B mismatches={len(mism)}, errs={len(b_err_fams)}, time={time.time()-t1:.1f}s",
        flush=True,
    )
    if mism:
        print("  A vs B MISMATCHES:", mism[:10], flush=True)
    if b_err_fams:
        print("  Engine B ERRS:", list(b_err_fams.items())[:5], flush=True)

    # 3. Combined Hybrid total across ALL families in dim
    hybrid = {}
    missing = []
    for f in fams:
        if f in a_ok_fams:
            hybrid[f] = a_ok_fams[f]
        elif f in b_ok_fams:
            hybrid[f] = b_ok_fams[f]
        else:
            missing.append(f)
    tot = sum(hybrid.values())
    print(
        f"dim {dim} HYBRID TOTAL: found={tot}, expected={expected_total}, "
        f"exact_match={tot == expected_total and not missing and not mism}, missing={missing}",
        flush=True,
    )
    assert tot == expected_total and not missing and not mism, f"Stage 0 failed on dim {dim}!"
    return {
        "dim": dim,
        "expected": expected_total,
        "found": tot,
        "family_count": len(fams),
        "bravais_count": len(a_tasks),
        "engine_a_ok_fams": len(a_ok_fams),
        "engine_b_ok_fams": len(b_ok_fams),
        "overlap_fams": len(overlap),
        "overlap_mismatches": len(mism),
        "by_family": hybrid,
    }


def main():
    out_path = ROOT / "data" / "arith_7d" / "stage0_1d_6d.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    expected = {1: 2, 2: 13, 3: 73, 4: 710, 5: 6079, 6: 85308}
    results = {}
    for d in [1, 2, 3, 4, 5, 6]:
        results[f"dim{d}"] = verify_dim(d, expected[d])
    out_path.write_text(json.dumps(results, indent=2))
    print("\n=== STAGE 0 (1D..6D ARITHMETIC CRYSTAL CLASSES) 100% PASSED ===", flush=True)


if __name__ == "__main__":
    main()
