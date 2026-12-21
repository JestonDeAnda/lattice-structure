#!/usr/bin/env python3
"""
Stage 3A: Complete 7D Bravais Lattice Enumeration for all 91 ';1' Crystal Families
(498 qcatalog/dim6/**/min.* files) using the Stage 0-verified Type A + Type B
exact minimal Q-class lift + QtoZ + Bravais_grp + hardened bravais_core deduplication.

Checkpoints per 6D family into data/stage3_7d_zclasses/with1_families/
and merges into data/stage3_7d_zclasses/with1_7d.json.
"""
import concurrent.futures
import itertools
import json
import os
import re
import subprocess
import tempfile
import time
from collections import defaultdict
from pathlib import Path
import numpy as np

import sys
sys.path.insert(0, "/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices/scripts")
from bravais_core import (
    ROOT, BIN, parse_bravais_block, format_carat_grp, compute_fdim_exact,
    carat_bravais_closure, make_bucket_sig, z_equiv_smart,
    get_integral_gens_and_block_signs, all_chars_any_group
)

OUT_DIR = ROOT / "data" / "stage3_7d_zclasses"
FAM_DIR = OUT_DIR / "with1_families"
LOG_FILE = ROOT / "logs" / "stage3_with1.log"


def log(msg):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}"
    print(line, flush=True)
    with open(LOG_FILE, "a") as lf:
        lf.write(line + "\n")


def process_one_min_file_7d(args):
    fam7_sym, mf_path = args
    raw = Path(mf_path).read_text()
    dim, gens, forms, _ = parse_bravais_block(raw)
    assert dim == 6, f"Expected dim 6 in {mf_path}, got {dim}"
    orig_fdim = compute_fdim_exact(gens, 6)
    target_fdim = orig_fdim + 1
    D = 7

    gens_b, r_mats = get_integral_gens_and_block_signs(mf_path, gens, 6)
    ord_m, chis, m_elem_keys = all_chars_any_group(gens_b, 6)

    H_list = []
    # Type A (order = ord_m): {(chi(h), h) : h in M_V}
    for chi in chis:
        h_gens = []
        for g, s in zip(gens_b, chi):
            M = [[s if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
            for r in range(6):
                for c in range(6):
                    M[r + 1][c + 1] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) == target_fdim:
            H_list.append((h_gens, ord_m))

    # Type B (order = 2 * ord_m): <(1, M_V), (-1, prod r_j^{eps_j})>
    r_arrs = [np.array(rm, dtype=np.int64) for rm in r_mats]
    seen_cosets = []
    for eps in itertools.product((0, 1), repeat=len(r_arrs)):
        S = np.eye(6, dtype=np.int64)
        for bit, ra in zip(eps, r_arrs):
            if bit:
                S = S @ ra
        if any(tuple(map(tuple, (S @ ps).tolist())) in m_elem_keys for ps in seen_cosets):
            continue
        seen_cosets.append(S)
        h_gens = []
        M_inv = [[-1 if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
        S_list = S.tolist()
        for r in range(6):
            for c in range(6):
                M_inv[r + 1][c + 1] = S_list[r][c]
        h_gens.append(M_inv)
        for g in gens_b:
            M = [[1 if (r == 0 and c == 0) else 0 for c in range(D)] for r in range(D)]
            for r in range(6):
                for c in range(6):
                    M[r + 1][c + 1] = g[r][c]
            h_gens.append(M)
        if compute_fdim_exact(h_gens, D) == target_fdim:
            H_list.append((h_gens, 2 * ord_m))

    local_buckets = {}
    errors = []
    for hgens, hord in H_list:
        txt = format_carat_grp(D, hgens, hord)
        with tempfile.NamedTemporaryFile("w", prefix="q7_", suffix=".grp", delete=False) as tf:
            tf.write(txt)
            p = tf.name
        try:
            qr = subprocess.run([str(BIN / "QtoZ"), "-q", p], capture_output=True, text=True, timeout=300)
            if qr.returncode != 0:
                errors.append({"mf": mf_path, "hord": hord, "err": f"QtoZ rc={qr.returncode} {qr.stderr[:120]}"})
                continue
            zblks = [b.strip() for b in re.split(r"(?=^#g\d+)", qr.stdout, flags=re.M) if b.strip().startswith("#g")]
            for zb in zblks:
                try:
                    bo, bf, bt = carat_bravais_closure(zb + "\n", timeout=120)
                except Exception as exc:
                    errors.append({"mf": mf_path, "hord": hord, "err": f"Bravais_grp: {exc}"})
                    continue
                if bf != target_fdim:
                    continue
                sig = make_bucket_sig(bt, bo, bf)
                if len(sig) == 4 and sig[2] == "REINER":
                    if sig not in local_buckets:
                        local_buckets[sig] = [bt]
                    continue
                lst = local_buckets.setdefault(sig, [])
                try:
                    is_dup = any(z_equiv_smart(u, bt, bo, bf, dim=7) for u in lst)
                except Exception as exc:
                    errors.append({"mf": mf_path, "hord": hord, "err": f"Z_equiv(ord={bo},fdim={bf}): {exc}"})
                    # Keep it rather than silently dropping; flag error loudly
                    is_dup = False
                if not is_dup:
                    lst.append(bt)
        except Exception as exc:
            errors.append({"mf": mf_path, "hord": hord, "err": str(exc)})
        finally:
            if os.path.exists(p):
                os.unlink(p)

    # Convert tuple keys to JSON-serializable lists
    items = []
    for sig, lst in local_buckets.items():
        for bt in lst:
            items.append({"sig": list(sig) if not (len(sig) == 4 and sig[2] == "REINER") else [sig[0], sig[1], sig[2], [list(sig[3][0]), sig[3][1]]], "order": sig[0], "fdim": sig[1], "raw": bt})
    return fam7_sym, mf_path, target_fdim, items, errors


def dedup_bucket_7d(args):
    sig_key_json, records = args
    sig = json.loads(sig_key_json)
    if len(sig) == 4 and sig[2] == "REINER":
        return sig_key_json, [records[0]], []
    bo, bf = sig[0], sig[1]
    uniq = []
    errs = []
    for rec in records:
        try:
            is_dup = any(z_equiv_smart(u["raw"], rec["raw"], bo, bf, dim=7) for u in uniq)
        except Exception as exc:
            errs.append({"sig": sig, "err": str(exc)})
            is_dup = False
        if not is_dup:
            uniq.append(rec)
    return sig_key_json, uniq, errs


def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    FAM_DIR.mkdir(parents=True, exist_ok=True)
    LOG_FILE.parent.mkdir(parents=True, exist_ok=True)
    LOG_FILE.write_text("")

    manifest = json.loads((ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json").read_text())
    raw_tasks = manifest["stage3_manifest"]["reducible_with_1_tasks"]
    tasks = [(t["family_7d"], t["min_file_abs"]) for t in raw_tasks]
    fam_syms = sorted(set(t["family_7d"] for t in raw_tasks))
    log(f"Stage 3A starting: {len(fam_syms)} ';1' families, {len(tasks)} min.* tasks on 12 workers.")

    t0 = time.time()
    by_fam = defaultdict(list)
    all_errors = []
    done_cnt = 0

    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        for fam7_sym, mf_path, target_fdim, items, errs in ex.map(process_one_min_file_7d, tasks):
            done_cnt += 1
            for it in items:
                it["source_family"] = fam7_sym
                by_fam[fam7_sym].append(it)
            all_errors.extend(errs)
            if done_cnt % 50 == 0 or done_cnt == len(tasks):
                raw_tot = sum(len(v) for v in by_fam.values())
                log(f"  Progress: {done_cnt}/{len(tasks)} min.* tasks done ({time.time()-t0:.1f}s), raw_items={raw_tot}, errors={len(all_errors)}")

    # Per-family deduplication + checkpointing
    log("Starting per-family deduplication and checkpointing...")
    all_global_buckets = defaultdict(list)
    fam_summary = {}
    for sym in fam_syms:
        fam_items = by_fam[sym]
        sub_b = defaultdict(list)
        for it in fam_items:
            sub_b[json.dumps(it["sig"])].append(it)
        fam_uniq = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
            for sk, uniq, errs in ex.map(dedup_bucket_7d, sub_b.items()):
                fam_uniq.extend(uniq)
                all_errors.extend(errs)
                for u in uniq:
                    all_global_buckets[sk].append(u)
        safe_name = sym.replace("'", "p").replace(";", "_").replace(",", "-")
        (FAM_DIR / f"{safe_name}.json").write_text(json.dumps({"symbol": sym, "count": len(fam_uniq), "groups": fam_uniq}, indent=2))
        fam_summary[sym] = len(fam_uniq)

    # Global deduplication across all 91 ';1' families (in case any min.* landed in another family of same fdim)
    log(f"Starting global deduplication across {len(all_global_buckets)} invariant buckets...")
    global_groups = []
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        for sk, uniq, errs in ex.map(dedup_bucket_7d, all_global_buckets.items()):
            global_groups.extend(uniq)
            all_errors.extend(errs)

    elapsed = time.time() - t0
    log(f"Stage 3A COMPLETE: {len(global_groups)} unique 7D ';1' Bravais groups (sum of per-family={sum(fam_summary.values())}), errors={len(all_errors)}, time={elapsed:.1f}s")

    out_payload = {
        "track": "3A_reducible_with_1",
        "families_count": len(fam_syms),
        "min_files_processed": len(tasks),
        "unique_bravais_count": len(global_groups),
        "sum_per_family_count": sum(fam_summary.values()),
        "errors_count": len(all_errors),
        "errors": all_errors,
        "elapsed_sec": round(elapsed, 2),
        "per_family_counts": fam_summary,
        "groups": global_groups,
    }
    (OUT_DIR / "with1_7d.json").write_text(json.dumps(out_payload, indent=2))


if __name__ == "__main__":
    main()
