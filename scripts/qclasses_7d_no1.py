#!/usr/bin/env python3
"""
Track Q3: Enumerate all 7D Geometric Crystal Classes (Q-classes) in the 43 'reducible_no_1'
crystal families:
  - 26 families containing a 1^k block (k in {2,3,4,5}): exact 1-bit lift LiftOneBlock(G, 7-k, k)
  - 17 families with no 1^k block: exact Goursat subdirect products GoursatSubdirectBatch(U, d1, V, d2)
    with optimal split U in {2-1, 2-2, 3} minimizing |U|*|V|.

Checkpoints each family to: data/qclasses_7d/no1_families/<safe_sym>.json
Writes merged summary to:   data/qclasses_7d/no1_7d.json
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
OUT_DIR = ROOT / "data" / "qclasses_7d" / "no1_families"
SUMMARY_PATH = ROOT / "data" / "qclasses_7d" / "no1_7d.json"


def safe_name(sym: str) -> str:
    return sym.replace(";", "__").replace(",", "_").replace("'", "p")


def block_dim(b: str) -> int:
    return sum(int(re.match(r"(\d+)", a).group(1)) for a in b.split(","))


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
    mode, sym, expected_fdim, payload = task
    ckpt = OUT_DIR / f"{safe_name(sym)}.json"
    if ckpt.exists():
        data = json.loads(ckpt.read_text())
        if data.get("status") == "ok" and data.get("symbol") == sym:
            return sym, mode, data["qclass_count"], 0.0, None, True

    t0 = time.time()
    lines = [f'Read("{GAP_LIB_PATH}");', 'SetPrintFormattingStatus("*stdout*", false);', "cands := [];"]
    if mode == "1bit":
        d_v, k_blk, v_sym, v_groups = payload
        for gens in v_groups:
            lines.append(f"G := Group({gap_mat_list(gens)});")
            lines.append(f"Append(cands, LiftOneBlock(G, {d_v}, {k_blk}));")
        meta_info = {"mode": "1bit", "d_v": d_v, "k_block": k_blk, "v_family": v_sym, "v_qclasses": len(v_groups)}
    else:
        d1, d2, u_sym, v_sym, u_groups, v_groups = payload
        lines.append("u_list := [")
        lines.append(",\n".join(f"  Group({gap_mat_list(g)})" for g in u_groups))
        lines.append("];")
        lines.append("v_list := [")
        lines.append(",\n".join(f"  Group({gap_mat_list(g)})" for g in v_groups))
        lines.append("];")
        lines.append(f"cands := GoursatSubdirectBatch(u_list, {d1}, v_list, {d2});")
        meta_info = {
            "mode": "goursat",
            "d1": d1,
            "d2": d2,
            "u_family": u_sym,
            "v_family": v_sym,
            "u_qclasses": len(u_groups),
            "v_qclasses": len(v_groups),
        }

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

    with tempfile.NamedTemporaryFile("w", prefix="q7no1_", suffix=".g", delete=False) as tf:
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
            return sym, mode, -1, time.time() - t0, f"rc={r.returncode} stderr={r.stderr[:200]}", False
        m_cnt = re.search(r"RESULT_COUNT=(\d+)", r.stdout)
        m_cand = re.search(r"CAND_COUNT=(\d+)", r.stdout)
        if not m_cnt:
            return sym, mode, -1, time.time() - t0, f"no RESULT_COUNT stdout={r.stdout[-200:]}", False
        cnt = int(m_cnt.group(1))
        cand_cnt = int(m_cand.group(1)) if m_cand else -1

        qclasses = []
        for line in r.stdout.splitlines():
            if line.startswith("QCLASS|"):
                _, idx_s, ord_s, fdim_s, ncc_s, gens_s = line.split("|", 5)
                fdim_val = int(fdim_s)
                if fdim_val != expected_fdim:
                    return sym, mode, -1, time.time() - t0, f"fdim mismatch {fdim_val} != {expected_fdim}", False
                gens = json.loads(gens_s.replace(" ", ""))
                qclasses.append({
                    "order": int(ord_s),
                    "form_dim": fdim_val,
                    "num_cc": int(ncc_s),
                    "generators": gens,
                })
        if len(qclasses) != cnt:
            return sym, mode, -1, time.time() - t0, f"parsed {len(qclasses)} != {cnt}", False

        payload_out = {
            "status": "ok",
            "symbol": sym,
            "form_dim": expected_fdim,
            **meta_info,
            "raw_candidate_count": cand_cnt,
            "qclass_count": cnt,
            "elapsed_sec": round(time.time() - t0, 2),
            "qclasses": qclasses,
        }
        tmp_ckpt = ckpt.with_suffix(".tmp")
        tmp_ckpt.write_text(json.dumps(payload_out))
        tmp_ckpt.replace(ckpt)
        return sym, mode, cnt, time.time() - t0, None, False
    except subprocess.TimeoutExpired:
        return sym, mode, -1, time.time() - t0, "TIMEOUT_900s", False
    finally:
        if os.path.exists(gpath):
            os.unlink(gpath)


def main():
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    fams = json.loads(FAMILIES_PATH.read_text())["families"]
    no1_fams = [f for f in fams if f["category"] == "reducible_no_1"]
    assert len(no1_fams) == 43, f"Expected 43 no1 families, got {len(no1_fams)}"

    tasks = []
    for f in no1_fams:
        sym = f["symbol"]
        parts = f["blocks"]
        one_blks = [b for b in parts if all(a == "1" for a in b.split(","))]
        if one_blks:
            one_blks.sort(key=lambda b: len(b.split(",")))
            k_blk = len(one_blks[0].split(","))
            rem = list(parts)
            rem.remove(one_blks[0])
            v_sym = ";".join(rem)
            v_groups = load_qcatalog_family_mats(7 - k_blk, v_sym)
            tasks.append(("1bit", sym, f["form_dim"], (7 - k_blk, k_blk, v_sym, v_groups)))
        else:
            best = None
            for b in set(parts):
                d1 = block_dim(b)
                if d1 in (2, 3):
                    rem = list(parts)
                    rem.remove(b)
                    v_sym = ";".join(rem)
                    u_groups = load_qcatalog_family_mats(d1, b)
                    v_groups = load_qcatalog_family_mats(7 - d1, v_sym)
                    cand = (len(u_groups) * len(v_groups), len(u_groups), d1, b, v_sym, u_groups, v_groups)
                    if best is None or cand < best:
                        best = cand
            _, _, d1, u_sym, v_sym, u_groups, v_groups = best
            tasks.append(("goursat", sym, f["form_dim"], (d1, 7 - d1, u_sym, v_sym, u_groups, v_groups)))

    # Heaviest tasks first
    def weight(t):
        if t[0] == "goursat":
            return 1000 + len(t[3][4]) * len(t[3][5])
        return len(t[3][3])

    tasks.sort(key=lambda t: -weight(t))

    results = {}
    errors = []
    done = 0
    with concurrent.futures.ProcessPoolExecutor(max_workers=12) as ex:
        futs = {ex.submit(run_one_family, t): t[1] for t in tasks}
        for fut in concurrent.futures.as_completed(futs):
            sym, mode, cnt, dt, err, cached = fut.result()
            done += 1
            if err:
                errors.append((sym, err))
                print(f"[{done}/43] ERROR {sym} ({mode}): {err}", flush=True)
            else:
                results[sym] = {"mode": mode, "qclasses_7d": cnt, "elapsed_sec": round(dt, 2)}
                print(f"[{done}/43] {sym:22s} ({mode:7s}): 7D={cnt:5d} ({dt:.1f}s{' cached' if cached else ''})", flush=True)

    if errors:
        print(f"FAILED with {len(errors)} errors!", flush=True)
        sys.exit(1)

    total_7d = sum(v["qclasses_7d"] for v in results.values())
    summary = {
        "metadata": {
            "dimension": 7,
            "track": "Q3_reducible_no_1",
            "family_count": len(results),
            "total_qclasses": total_7d,
            "elapsed_sec": round(time.time() - t0, 2),
        },
        "families": dict(sorted(results.items())),
    }
    SUMMARY_PATH.write_text(json.dumps(summary, indent=2))
    print(f"Track Q3 DONE in {time.time()-t0:.1f}s: 43 families, total 7D Q-classes = {total_7d}", flush=True)


if __name__ == "__main__":
    main()
