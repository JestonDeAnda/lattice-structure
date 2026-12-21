#!/usr/bin/env python3
"""
Stage 0 Exact Regression for Geometric Crystal Classes (OEIS A004028):
Uses GAP 4.16.1 to enumerate ALL reducible Q-classes in dim 2..6 from lower-dim
CARAT qcatalog Q-classes via:
  - Engine A (1^k-block 1-bit lift) for all ';1' families and '1^k'-containing no-1 families
  - Engine B (exact Goursat subdirect products) for all non-1^k reducible families
Deduplicates within each family by exact GL(n, Q)-conjugacy (trace-preserving group isomorphism).
Verifies exact match against CARAT qcatalog / OEIS A004028:
  dim2: with1=2
  dim3: with1=25
  dim4: with1=65, no1_red=80
  dim5: with1=802, no1_red=128
  dim6: with1=2931, no1_red=3915
"""
import concurrent.futures
import json
import os
import re
import subprocess
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import sys
sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import ROOT, QCAT, parse_bravais_block

GAP_BIN = "/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap"

# Shared GAP helper library (Read() by every worker!)
GAP_LIB_PATH = ROOT / "scripts" / "qclasses_lib.g"


def load_qcatalog_family_mats(dim: int, fam_sym: str):
    """Load all Q-class generator lists in qcatalog/dim{dim}/dir.{fam_sym}."""
    # Match directory ignoring block order
    target_parts = sorted(fam_sym.split(";"))
    matches = [p for p in (QCAT / f"dim{dim}").glob("dir.*") if sorted(p.name[4:].split(";")) == target_parts]
    assert len(matches) == 1, f"Expected 1 dir for dim{dim} {fam_sym}, got {matches}"
    fdir = matches[0]
    groups = []
    for root, _, files in os.walk(fdir):
        for f in sorted(files):
            if f.startswith(("min.", "max.", "group.", "grp.")):
                d, gens, _, _ = parse_bravais_block((Path(root) / f).read_text())
                assert d == dim
                groups.append(gens)
    return groups


def gap_mat_list(gens):
    return "[" + ",".join("[" + ",".join("[" + ",".join(str(x) for x in row) + "]" for row in g) + "]" for g in gens) + "]"


def run_family_gap(args):
    mode, target_d, fam_sym, payload = args
    # Build a small GAP script for this single crystal family!
    lines = [f'Read("{GAP_LIB_PATH}");', "cands := [];"]
    if mode == "1bit":
        d_v, k_block, v_groups = payload
        for gens in v_groups:
            lines.append(f"G := Group({gap_mat_list(gens)});")
            lines.append(f"Append(cands, LiftOneBlock(G, {d_v}, {k_block}));")
    elif mode == "goursat":
        d1, d2, u_groups, v_groups = payload
        lines.append("u_list := [")
        lines.append(",\n".join(f"  Group({gap_mat_list(g)})" for g in u_groups))
        lines.append("];")
        lines.append("v_list := [")
        lines.append(",\n".join(f"  Group({gap_mat_list(g)})" for g in v_groups))
        lines.append("];")
        lines.append(f"cands := GoursatSubdirectBatch(u_list, {d1}, v_list, {d2});")
    lines.append(f"uniq := DedupQClasses(cands, {target_d});")
    lines.append('Print("RESULT_COUNT=", Length(uniq), "\\n");')
    lines.append("QUIT;")

    with tempfile.NamedTemporaryFile("w", prefix="qfam_", suffix=".g", delete=False) as tf:
        tf.write("\n".join(lines) + "\n")
        gpath = tf.name
    try:
        r = subprocess.run([GAP_BIN, "-q", "--quitonbreak", "-o", "4g", gpath], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=300)
        if r.returncode != 0:
            return fam_sym, -1, f"rc={r.returncode} stderr={r.stderr[:200]} stdout={r.stdout[-200:]}"
        m = re.search(r"RESULT_COUNT=(\d+)", r.stdout)
        if not m:
            return fam_sym, -1, f"no RESULT_COUNT: stdout={r.stdout[-200:]} stderr={r.stderr[:200]}"
        return fam_sym, int(m.group(1)), None
    except subprocess.TimeoutExpired:
        return fam_sym, -1, "TIMEOUT_300s"
    finally:
        if os.path.exists(gpath):
            os.unlink(gpath)


def block_dim(b):
    return sum(int(re.match(r"(\d+)", a).group(1)) for a in b.split(","))


def verify_dim(d):
    t0 = time.time()
    tasks = []
    expected_by_fam = {}
    for fam_dir in sorted(os.listdir(QCAT / f"dim{d}")):
        if not fam_dir.startswith("dir."):
            continue
        sym = fam_dir[4:]
        if ";" not in sym:
            continue  # homogeneous
        # Count ground truth Q-classes in CARAT qcatalog
        cnt = 0
        for root, _, files in os.walk(QCAT / f"dim{d}" / fam_dir):
            cnt += sum(1 for f in files if f.startswith(("min.", "max.", "group.", "grp.")))
        expected_by_fam[sym] = cnt

        parts = sym.split(";")
        # Check if any block is 1^k (all atoms == '1')
        one_blocks = [b for b in parts if all(a == "1" for a in b.split(","))]
        if one_blocks:
            # Prefer k=1 if present, else smallest 1^k block
            one_blocks.sort(key=lambda b: len(b.split(",")))
            u_sym = one_blocks[0]
            k_blk = len(u_sym.split(","))
            rem = list(parts)
            rem.remove(u_sym)
            v_sym = ";".join(rem)
            v_groups = load_qcatalog_family_mats(d - k_blk, v_sym)
            tasks.append(("1bit", d, sym, (d - k_blk, k_blk, v_groups)))
        else:
            parts_sorted = sorted(parts, key=lambda b: (block_dim(b), b))
            u_sym = parts_sorted[0]
            v_sym = ";".join(parts_sorted[1:])
            d1 = block_dim(u_sym)
            d2 = d - d1
            u_groups = load_qcatalog_family_mats(d1, u_sym)
            v_groups = load_qcatalog_family_mats(d2, v_sym)
            tasks.append(("goursat", d, sym, (d1, d2, u_groups, v_groups)))

    tot_found = 0
    tot_exp = sum(expected_by_fam.values())
    mismatches = []
    errors = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
        for sym, cnt, err in ex.map(run_family_gap, tasks):
            if err:
                errors.append((sym, err))
            else:
                tot_found += cnt
                if cnt != expected_by_fam[sym]:
                    mismatches.append((sym, cnt, expected_by_fam[sym]))

    print(
        f"dim {d} reducible Q-classes ({len(tasks)} fams): found={tot_found}, expected={tot_exp}, "
        f"mismatches={len(mismatches)}, errors={len(errors)}, time={time.time()-t0:.1f}s",
        flush=True,
    )
    if mismatches:
        print("  MISMATCHES:", mismatches[:15], flush=True)
    if errors:
        print("  ERRORS:", errors[:5], flush=True)


def main():
    for d in [2, 3, 4, 5, 6]:
        verify_dim(d)


if __name__ == "__main__":
    main()
