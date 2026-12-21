#!/usr/bin/env python3
"""
Stage 0: General n-dimensional Bravais lattice enumerator (tested on d = 1..6).
Generates all valid crystal family symbols from atoms, constructs the block-diagonal
representative G_F, runs CARAT's QtoZ to split into Z-classes, verifies Bravais closure
B(H) == H, and compares exact counts against OEIS A256413 (1, 5, 14, 64, 189, 841)
and CARAT's official dim1..dim6 family lists.
"""
import concurrent.futures
import json
import os
import re
import subprocess
import tempfile
import time
from pathlib import Path

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
CARAT_DIR = ROOT / "tools" / "carat"
CARAT_BIN = CARAT_DIR / "bin"
ATOMS_DIR = CARAT_DIR / "tables" / "atoms"
TABLES_DIR = CARAT_DIR / "tables"

# All atoms up to dimension 6: (name, dim, min_mult)
# Note: 2-1' and 2-2' have CM endomorphism algebra (dim_R F = 1 for m=1, m^2 for m>=2),
# so they only form distinct Bravais homogeneous blocks when multiplicity m >= 2.
ATOMS_UP_TO_6 = [
    ("1", 1, 1),
    ("2-1", 2, 1),
    ("2-1'", 2, 2),
    ("2-2", 2, 1),
    ("2-2'", 2, 2),
    ("3", 3, 1),
    ("4-1", 4, 1),
    ("4-1'", 4, 1),
    ("4-2", 4, 1),
    ("4-2'", 4, 1),
    ("4-3", 4, 1),
    ("4-3'", 4, 1),
    ("5-1", 5, 1),
    ("5-2", 5, 1),
    ("6-1", 6, 1),
    ("6-2", 6, 1),
    ("6-2'", 6, 1),
    ("6-3", 6, 1),
    ("6-3'", 6, 1),
    ("6-4", 6, 1),
    ("6-4'", 6, 1),
]


def parse_carat_atom(path: Path):
    """Parse a CARAT atom file (#gK ... order) and return (dim, generators, order)."""
    text = path.read_text()
    lines = [l.split("%")[0].strip() for l in text.splitlines()]
    lines = [l for l in lines if l]
    header = lines[0]
    m = re.match(r"#\s*g(\d+)", header)
    if not m:
        raise ValueError(f"Cannot parse header in {path}: {header}")
    ngens = int(m.group(1))
    # Parse order from the last line (e.g. '2^3 = 8;' or '2^2 = 4')
    order = None
    for l in reversed(lines):
        om = re.search(r"=\s*(\d+)", l)
        if om:
            order = int(om.group(1))
            break
    if order is None:
        # fallback: e.g. '2' on last line
        om = re.search(r"(\d+)", lines[-1])
        order = int(om.group(1))

    # Parse ngens matrices
    idx = 1
    gens = []
    dim = None
    for _ in range(ngens):
        # Matrix header: "2x  2" or "3" or "3x3" or "1d0"
        mh = lines[idx]
        idx += 1
        if "d0" in mh:
            d = int(mh.split("d")[0].strip())
            dim = d
            val = int(lines[idx])
            idx += 1
            mat = [[val if i == j else 0 for j in range(d)] for i in range(d)]
            gens.append(mat)
        else:
            dm = re.match(r"(\d+)\s*(?:x\s*(\d+))?", mh)
            d = int(dm.group(1))
            dim = d
            nums = []
            while len(nums) < d * d:
                nums.extend(int(x) for x in lines[idx].split())
                idx += 1
            mat = [nums[i * d : (i + 1) * d] for i in range(d)]
            gens.append(mat)
    return dim, gens, order


def generate_homogeneous_blocks(max_dim: int, atoms):
    """Generate all valid homogeneous blocks (atom_name, mult, total_dim, symbol)."""
    blocks = []
    for name, adim, min_m in atoms:
        for m in range(min_m, max_dim // adim + 1):
            sym = ",".join([name] * m)
            blocks.append((sym, name, m, adim * m))
    return blocks


def generate_crystal_families(target_dim: int, atoms):
    """Generate all valid crystal family symbols (multisets of homogeneous blocks summing to target_dim)."""
    blocks = generate_homogeneous_blocks(target_dim, atoms)
    # Sort blocks canonically (matching CARAT's descending-ish or lexicographical order)
    blocks.sort(key=lambda b: (b[3], b[0]), reverse=True)
    results = []

    def backtrack(rem, start_idx, chosen):
        if rem == 0:
            # Canonical symbol: sort blocks by CARAT convention for readability
            sym = ";".join(b[0] for b in chosen)
            results.append((sym, list(chosen)))
            return
        for i in range(start_idx, len(blocks)):
            b = blocks[i]
            if b[3] <= rem:
                chosen.append(b)
                backtrack(rem - b[3], i, chosen)
                chosen.pop()

    backtrack(target_dim, 0, [])
    return results


def build_group_from_blocks(blocks, atom_cache):
    """Build block-diagonal matrix generators and group order for a crystal family."""
    total_dim = sum(b[3] for b in blocks)
    all_gens = []
    total_order = 1
    offset = 0
    for sym, name, mult, bdim in blocks:
        adim, agens, aorder = atom_cache[name]
        total_order *= aorder
        for g in agens:
            mat = [[1 if i == j else 0 for j in range(total_dim)] for i in range(total_dim)]
            for k in range(mult):
                base = offset + k * adim
                for r in range(adim):
                    for c in range(adim):
                        mat[base + r][base + c] = g[r][c]
            all_gens.append(mat)
        offset += bdim
    return total_dim, all_gens, total_order


def format_carat_group(dim, gens, order):
    lines = [f"#g{len(gens)}"]
    for g in gens:
        lines.append(f"{dim}x{dim}")
        for row in g:
            lines.append(" ".join(str(x) for x in row))
    lines.append(f"{order}")
    return "\n".join(lines) + "\n"


def split_carat_groups(output_text):
    """Split QtoZ stdout into individual CARAT bravais_TYP group blocks."""
    # QtoZ outputs multiple groups separated by '#g...' headers
    parts = re.split(r"(?=^#g\d+)", output_text, flags=re.MULTILINE)
    groups = [p.strip() for p in parts if p.strip().startswith("#g")]
    return groups


def run_family(args):
    sym, blocks, atom_cache, verify_bravais = args
    dim, gens, order = build_group_from_blocks(blocks, atom_cache)
    grp_text = format_carat_group(dim, gens, order)
    with tempfile.NamedTemporaryFile("w", suffix=".grp", delete=False) as tf:
        tf.write(grp_text)
        tpath = tf.name
    try:
        # Compute form space first? QtoZ computes formspace automatically when missing
        proc = subprocess.run(
            [str(CARAT_BIN / "QtoZ"), "-q", tpath],
            capture_output=True,
            text=True,
            timeout=300,
        )
        if proc.returncode != 0:
            return {"symbol": sym, "error": proc.stderr.strip() or f"rc={proc.returncode}"}
        z_groups = split_carat_groups(proc.stdout)
        # Optional Bravais closure check on each Z-class
        non_bravais = 0
        if verify_bravais:
            for zg in z_groups:
                with tempfile.NamedTemporaryFile("w", suffix=".zgrp", delete=False) as zf:
                    zf.write(zg + "\n")
                    zpath = zf.name
                try:
                    bp = subprocess.run(
                        [str(CARAT_BIN / "Bravais_grp"), zpath],
                        capture_output=True,
                        text=True,
                        timeout=120,
                    )
                    # Check order of B(H) == order of H
                    om = re.search(r"=\s*(\d+)", bp.stdout.splitlines()[-1]) if bp.stdout.strip() else None
                    b_order = int(om.group(1)) if om else None
                    if b_order is None:
                        # fallback: run Order on Bravais_grp output
                        with tempfile.NamedTemporaryFile("w", suffix=".bgrp", delete=False) as bf:
                            bf.write(bp.stdout)
                            bpath = bf.name
                        try:
                            op = subprocess.run([str(CARAT_BIN / "Order"), bpath], capture_output=True, text=True, timeout=60)
                            m2 = re.search(r"=\s*(\d+)|^(\d+)$", op.stdout.strip(), re.MULTILINE)
                            b_order = int(m2.group(1) or m2.group(2)) if m2 else -1
                        finally:
                            os.unlink(bpath)
                    if b_order != order:
                        non_bravais += 1
                finally:
                    os.unlink(zpath)
        return {
            "symbol": sym,
            "order": order,
            "z_count": len(z_groups),
            "non_bravais": non_bravais,
            "error": None,
        }
    finally:
        if os.path.exists(tpath):
            os.unlink(tpath)


def normalize_carat_sym(s):
    """Canonicalize a crystal family symbol by sorting semicolon-separated blocks."""
    return ";".join(sorted(s.split(";")))


def main():
    atom_cache = {}
    for name, adim, _ in ATOMS_UP_TO_6:
        d, gens, order = parse_carat_atom(ATOMS_DIR / name)
        assert d == adim, f"Atom {name} dim mismatch: {d} vs {adim}"
        atom_cache[name] = (d, gens, order)
    print(f"Loaded {len(atom_cache)} CARAT atoms (dim 1..6) successfully.")

    expected_a256413 = {1: 1, 2: 5, 3: 14, 4: 64, 5: 189, 6: 841}
    out_dir = ROOT / "data" / "stage0_1d_6d"
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = {}

    for d in range(1, 7):
        t0 = time.time()
        families = generate_crystal_families(d, ATOMS_UP_TO_6)
        # Compare family symbols with CARAT tables/dim{d}
        carat_syms = set()
        for f in os.listdir(TABLES_DIR / f"dim{d}"):
            first = (TABLES_DIR / f"dim{d}" / f).read_text().splitlines()[0].strip() if (TABLES_DIR / f"dim{d}" / f).read_text().strip() else ""
            if re.match(r"^#\s*\d+", first):
                carat_syms.add(normalize_carat_sym(f))
        gen_syms = set(normalize_carat_sym(sym) for sym, _ in families)
        sym_match = (carat_syms == gen_syms)
        if not sym_match:
            print(f"DIM {d} SYMBOL MISMATCH! only_carat={carat_syms - gen_syms}, only_gen={gen_syms - carat_syms}")

        # Verify Bravais_grp for d <= 5 (and sample/all for d=6)
        verify_b = (d <= 6)
        tasks = [(sym, blocks, atom_cache, verify_b) for sym, blocks in families]
        results = []
        with concurrent.futures.ProcessPoolExecutor(max_workers=16) as ex:
            for r in ex.map(run_family, tasks):
                results.append(r)

        errors = [r for r in results if r["error"]]
        total_z = sum(r["z_count"] for r in results if not r["error"])
        total_non_b = sum(r["non_bravais"] for r in results if not r["error"])
        elapsed = time.time() - t0
        ok = (total_z == expected_a256413[d]) and (len(errors) == 0) and (total_non_b == 0) and sym_match
        print(
            f"dim={d}: families={len(families)} (CARAT match={sym_match}), "
            f"Z-classes={total_z} (expected={expected_a256413[d]}), "
            f"non_bravais={total_non_b}, errors={len(errors)}, "
            f"time={elapsed:.2f}s -> {'PASS' if ok else 'FAIL'}"
        )
        summary[str(d)] = {
            "families_count": len(families),
            "carat_family_match": sym_match,
            "z_classes_total": total_z,
            "expected_a256413": expected_a256413[d],
            "non_bravais_count": total_non_b,
            "errors": errors,
            "elapsed_sec": round(elapsed, 2),
            "pass": ok,
            "families": results,
        }
        (out_dir / f"dim{d}_results.json").write_text(json.dumps(summary[str(d)], indent=2))

    (out_dir / "summary_1d_6d.json").write_text(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "families"} for k, v in summary.items()}, indent=2))


if __name__ == "__main__":
    main()
