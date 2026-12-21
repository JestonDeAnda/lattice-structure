#!/usr/bin/env python3
"""
Track Q2: Enumerate all 7D Geometric Crystal Classes (Q-classes) in the 91 'reducible_with_1'
crystal families (F_6;1) by 1-bit lifting every 6D Q-class in CARAT qcatalog/dim6/dir.<F_6>
and deduplicating up to exact GL(7, Q)-conjugacy in GAP 4.16.1.

Checkpoints each family to: data/qclasses_7d/with1_families/<safe_sym>.json
Writes merged summary to:   data/qclasses_7d/with1_7d.json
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

GAP_BIN = "/Users/wangjunqi/miniconda3/envs/gap-env/bin/gap"
GAP_LIB_PATH = ROOT / "scripts" / "qclasses_lib.g"
FAMILIES_PATH = ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json"
OUT_DIR = ROOT / "data" / "qclasses_7d" / "with1_families"
SUMMARY_PATH = ROOT / "data" / "qclasses_7d" / "with1_7d.json"


def safe_name(sym: str) -> str:
    return sym.replace(";", "__").replace(",", "_").replace("'", "p")


def load_qcatalog_family_mats(dim: int, fam_sym: str):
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


def run_one_family(task):
    sym, dim6_fam, expected_fdim, v_groups = task
    ckpt = OUT_DIR / f"{safe_name(sym)}.json"
    if ckpt.exists():
        data = json.loads(ckpt.read_text())
        if data.get("status") == "ok" and data.get("symbol") == sym:
            return sym, data["qclass_count"], data["dim6_qclass_count"], 0.0, None, True

    t0 = time.time()
    lines = [f'Read("{GAP_LIB_PATH}");', 'SetPrintFormattingStatus("*stdout*", false);', "cands := [];"]
    for gens in v_groups:
        lines.append(f"G := Group({gap_mat_list(gens)});")
        lines.append("Append(cands, LiftOneBlock(G, 6, 1));")
    lines.append("uniq := DedupQClasses(cands, 7);")
    lines.append('Print("CAND_COUNT=", Length(cands), "\\n");')
    lines.append('Print("RESULT_COUNT=", Length(uniq), "\\n");')
    lines.append(r"""
for i in [1..Length(uniq)] do
  G := uniq[i];
  info := FormDimAndSig(G);
  P := info[4];
  gens := GeneratorsOfGroup(G);
  if Length(gens) = 0 then gens := [IdentityMat(7)]; fi;
  Print("QCLASS|", i, "|", Size(P), "|", info[1], "|", Length(info[5]), "|", gens, "\n");
od;
QUIT;
""")

    with tempfile.NamedTemporaryFile("w", prefix="q7w1_", suffix=".g", delete=False) as tf:
        tf.write("\n".join(lines) + "\n")
        gpath = tf.name
    try:
        r = subprocess.run(
            [GAP_BIN, "-q", "--quitonbreak", "-o", "6g", gpath],
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            timeout=3600,
        )
        if r.returncode != 0:
            return sym, -1, len(v_groups), time.time() - t0, f"rc={r.returncode} stderr={r.stderr[:200]}", False
        m_cnt = re.search(r"RESULT_COUNT=(\d+)", r.stdout)
        m_cand = re.search(r"CAND_COUNT=(\d+)", r.stdout)
        if not m_cnt:
            return sym, -1, len(v_groups), time.time() - t0, f"no RESULT_COUNT stdout={r.stdout[-200:]}", False
        cnt = int(m_cnt.group(1))
        cand_cnt = int(m_cand.group(1)) if m_cand else -1

        qclasses = []
        for line in r.stdout.splitlines():
            if line.startswith("QCLASS|"):
                _, idx_s, ord_s, fdim_s, ncc_s, gens_s = line.split("|", 5)
                fdim_val = int(fdim_s)
                if fdim_val != expected_fdim:
                    return sym, -1, len(v_groups), time.time() - t0, f"fdim mismatch {fdim_val} != {expected_fdim}", False
                gens = json.loads(gens_s.replace(" ", ""))
                qclasses.append({
                    "order": int(ord_s),
                    "form_dim": fdim_val,
                    "num_cc": int(ncc_s),
                    "generators": gens,
                })
        if len(qclasses) != cnt:
            return sym, -1, len(v_groups), time.time() - t0, f"parsed {len(qclasses)} != {cnt}", False

        payload = {
            "status": "ok",
            "symbol": sym,
            "dim6_family": dim6_fam,
            "form_dim": expected_fdim,
            "dim6_qclass_count": len(v_groups),
            "raw_candidate_count": cand_cnt,
            "qclass_count": cnt,
            "elapsed_sec": round(time.time() - t0, 2),
            "qclasses": qclasses,
        }
        tmp_ckpt = ckpt.with_suffix(".tmp")
        tmp_ckpt.write_text(json.dumps(payload))
        tmp_ckpt.replace(ckpt)
        return sym, cnt, len(v_groups), time.time() - t0, None, False
    finally:
        if os.path.exists(gpath):
            os.unlink(gpath)


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fams = json.loads(FAMILIES_PATH.read_text())["families"]
    w1_fams = [f for f in fams if f["category"] == "reducible_with_1"]
    assert len(w1_fams) == 91, f"Expected 91 with1 families, got {len(w1_fams)}"

    tasks = []
    tot_6d = 0
    for f in w1_fams:
        v_groups = load_qcatalog_family_mats(6, f["dim6_family"])
        tot_6d += len(v_groups)
        tasks.append((f["symbol"], f["dim6_family"], f["form_dim"], v_groups))

    assert tot_6d == 7103, f"Expected 7103 6D Q-classes, got {tot_6d}"
    # Largest families first to minimize parallel tail latency
    tasks.sort(key=lambda x: -len(x[3]))

    results = {}
    errors = []
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(run_one_family, t): t[0] for t in tasks}
        for fut in concurrent.futures.as_completed(futs):
            sym, cnt, n6, dt, err, cached = fut.result()
            done += 1
            if err:
                errors.append((sym, err))
                print(f"[{done}/91] ERROR {sym}: {err}", flush=True)
            else:
                results[sym] = {"dim6_qclasses": n6, "qclasses_7d": cnt, "elapsed_sec": round(dt, 2)}
                if done % 10 == 0 or cnt >= 500 or done == 91:
                    print(f"[{done}/91] {sym}: 6D={n6} -> 7D={cnt} ({dt:.1f}s{' cached' if cached else ''})", flush=True)

    if errors:
        print(f"FAILED with {len(errors)} errors!", flush=True)
        sys.exit(1)

    total_7d = sum(v["qclasses_7d"] for v in results.values())
    summary = {
        "metadata": {
            "dimension": 7,
            "track": "Q2_reducible_with_1",
            "family_count": len(results),
            "input_6d_qclasses": tot_6d,
            "total_qclasses": total_7d,
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "families": dict(sorted(results.items())),
    }
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    print(f"Track Q2 DONE in {time.time()-t0:.1f}s: 91 families, total 7D Q-classes = {total_7d}", flush=True)


if __name__ == "__main__":
    main()
