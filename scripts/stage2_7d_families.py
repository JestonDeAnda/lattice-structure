#!/usr/bin/env python3
"""
Stage 2: Complete Enumeration of 7-Dimensional Crystal Families & Stage 3 Task Manifest.

This script:
1. Uses the complete 22-atom crystal-family table for dimensions 1..7 (21 CARAT dim 1..6 atoms
   plus the single irreducible 7D crystal family atom `7`, which unites the 3 irreducible
   maximal finite Q-classes 7-1 [W(B_7)], 7-2 [W(A_7) x C_2], and 7-3 [W(E_7)] linked by
   common irreducible subgroups such as AGL(1,8) of order 56; Neubueser-Plesken-Wondratschek 1981).
2. Verifies that the exact same generator reproduces CARAT's crystal family counts
   (1, 4, 6, 23, 32, 91) AND exact canonical family symbol sets for dimensions 1..6.
3. Enumerates all 136 7-dimensional crystal families in CARAT canonical ordering
   and partitions them into 4 exact disjoint categories:
     - homogeneous_irred     (1 family: 7, uniting the 3 IMF Q-classes 7-1, 7-2, 7-3)
     - homogeneous_triclinic (1 family: 1,1,1,1,1,1,1)
     - reducible_with_1      (91 families: F_6;1 -> all 498 dim6 min.* files)
     - reducible_no_1        (43 families: canonical (U, V) split -> 66 min.* pairs)
4. Writes the complete family list and Stage 3 task manifest to:
   data/stage2_7d_qclasses/families_7d.json
"""

import glob
import json
import re
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
QCAT = ROOT / "data" / "qcatalog_extracted" / "qcatalog"
OUT_JSON = ROOT / "data" / "stage2_7d_qclasses" / "families_7d.json"

# Complete atom table for dimensions 1..7:
# (symbol, dim, min_mult, form_type, description)
# form_type:
#   "sym"  -> m*(m+1)/2  (E = Q, Type I)
#   "herm" -> m^2        (E = Q(i) or Q(zeta_3), Type IV, m >= 2)
#   "sym2" -> 2*m*(m+1)/2 (totally real subfield of degree 2)
#   "sym3" -> 3*m*(m+1)/2 (totally real subfield of degree 3)
ATOMS: List[Tuple[str, int, int, str, str]] = [
    ("1",    1, 1, "sym",  "C_2 = {+-1}, E = Q"),
    ("2-1",  2, 1, "sym",  "D_4 (square), E = Q"),
    ("2-1'", 2, 2, "herm", "C_4 (complex square, m>=2), E = Q(i)"),
    ("2-2",  2, 1, "sym",  "D_6 (hexagonal), E = Q"),
    ("2-2'", 2, 2, "herm", "C_6 (complex hexagonal, m>=2), E = Q(zeta_3)"),
    ("3",    3, 1, "sym",  "W(B_3) (cubic), E = Q"),
    ("4-1",  4, 1, "sym",  "W(F_4), E = Q"),
    ("4-1'", 4, 1, "sym2", "D_8 (octagonal), real subfield Q(sqrt(2))"),
    ("4-2",  4, 1, "sym",  "D_6 wr C_2, E = Q"),
    ("4-2'", 4, 1, "sym2", "D_12 (dodecagonal), real subfield Q(sqrt(3))"),
    ("4-3",  4, 1, "sym",  "W(A_4) x C_2, E = Q"),
    ("4-3'", 4, 1, "sym2", "D_10 (decagonal), real subfield Q(sqrt(5))"),
    ("5-1",  5, 1, "sym",  "W(B_5), E = Q"),
    ("5-2",  5, 1, "sym",  "W(A_5) x C_2, E = Q"),
    ("6-1",  6, 1, "sym",  "W(B_6), E = Q"),
    ("6-2",  6, 1, "sym",  "W(E_6) x C_2, E = Q"),
    ("6-2'", 6, 1, "sym3", "D_18 (9-fold), real subfield Q(cos(2*pi/9))"),
    ("6-3",  6, 1, "sym",  "W(A_6) x C_2, E = Q"),
    ("6-3'", 6, 1, "sym3", "D_14 (7-fold), real subfield Q(cos(2*pi/7))"),
    ("6-4",  6, 1, "sym",  "PGL_2(5) x C_2 (icosahedral 6D), E = Q"),
    ("6-4'", 6, 1, "sym2", "A_5 x C_2 (6D), real subfield Q(sqrt(5))"),
    ("7",    7, 1, "sym",  "Irreducible 7D crystal family uniting 3 IMF Q-classes: 7-1 (W(B_7)), 7-2 (W(A_7) x C_2), 7-3 (W(E_7))"),
]

ATOM_MAP: Dict[str, Tuple[str, int, int, str, str]] = {a[0]: a for a in ATOMS}

EXPECTED_CARAT_COUNTS = {1: 1, 2: 4, 3: 6, 4: 23, 5: 32, 6: 91}


def block_sort_key(block: str) -> Tuple[int, int, int, int]:
    """CARAT canonical descending sort key for homogeneous blocks in a family symbol."""
    atoms = block.split(",")
    atom = atoms[0]
    m = re.match(r"^(\d+)(?:-(\d+))?('?)$", atom)
    if not m:
        raise ValueError(f"Unrecognized atom symbol: {atom!r}")
    atom_dim = int(m.group(1))
    sub_idx = int(m.group(2)) if m.group(2) else 0
    is_primed = 1 if m.group(3) else 0
    return (-atom_dim, -sub_idx, -is_primed, -len(atoms))


def block_dim(block: str) -> int:
    """Dimension of a homogeneous block (e.g., '2-1,2-1' -> 4)."""
    atoms = block.split(",")
    return len(atoms) * ATOM_MAP[atoms[0]][1]


def block_form_dim(block: str) -> int:
    """Exact dimension of the invariant quadratic form space of a homogeneous block."""
    atoms = block.split(",")
    a = atoms[0]
    m = len(atoms)
    ftype = ATOM_MAP[a][3]
    if ftype == "sym":
        return m * (m + 1) // 2
    if ftype == "herm":
        return m * m
    if ftype == "sym2":
        return 2 * m * (m + 1) // 2
    if ftype == "sym3":
        return 3 * m * (m + 1) // 2
    raise ValueError(f"Unknown form_type {ftype!r} for atom {a!r}")


def family_form_dim(blocks: List[str]) -> int:
    """Exact dimension of the invariant quadratic form space of a crystal family."""
    return sum(block_form_dim(b) for b in blocks)


def generate_homogeneous_blocks(max_dim: int) -> List[Tuple[int, str]]:
    """Generate all valid homogeneous blocks of dimension <= max_dim."""
    blocks: List[Tuple[int, str]] = []
    for sym, adim, min_m, _, _ in ATOMS:
        m = min_m
        while m * adim <= max_dim:
            blocks.append((m * adim, ",".join([sym] * m)))
            m += 1
    blocks.sort(key=lambda x: block_sort_key(x[1]))
    return blocks


def generate_families(target_dim: int) -> List[List[str]]:
    """
    Generate all crystal families in dimension `target_dim` as lists of
    homogeneous blocks in CARAT canonical order.
    """
    blocks = generate_homogeneous_blocks(target_dim)
    results: List[List[str]] = []

    def backtrack(rem: int, start_idx: int, cur: List[str]) -> None:
        if rem == 0:
            results.append(list(cur))
            return
        for i in range(start_idx, len(blocks)):
            bd, bsym = blocks[i]
            if bd <= rem:
                cur.append(bsym)
                backtrack(rem - bd, i, cur)
                cur.pop()

    backtrack(target_dim, 0, [])
    return results


def verify_carat_dims_1_to_6() -> Dict[str, dict]:
    """
    Verify exact count AND exact canonical symbol set equality against
    CARAT qcatalog/dim1..dim6.
    """
    report = {}
    for d in range(1, 7):
        gen_fams = generate_families(d)
        gen_syms = [";".join(f) for f in gen_fams]
        assert len(gen_syms) == len(set(gen_syms)), f"Duplicate generated family in dim {d}"

        carat_syms = sorted(p.name[4:] for p in (QCAT / f"dim{d}").glob("dir.*"))
        assert len(gen_syms) == EXPECTED_CARAT_COUNTS[d], (
            f"dim {d}: generated {len(gen_syms)} != expected {EXPECTED_CARAT_COUNTS[d]}"
        )
        assert set(gen_syms) == set(carat_syms), (
            f"dim {d} symbol mismatch! "
            f"only_gen={set(gen_syms) - set(carat_syms)}, "
            f"only_carat={set(carat_syms) - set(gen_syms)}"
        )

        min_files = sorted(glob.glob(str(QCAT / f"dim{d}" / "**" / "min.*"), recursive=True))
        report[f"dim{d}"] = {
            "generated_count": len(gen_syms),
            "carat_count": len(carat_syms),
            "exact_canonical_symbol_match": True,
            "qcatalog_min_files": len(min_files),
        }
    return report


def list_qcatalog_min_files(dim: int, family_sym: str) -> List[Path]:
    """Return sorted list of min.* Paths for qcatalog/dim{dim}/dir.{family_sym}."""
    fam_dir = QCAT / f"dim{dim}" / f"dir.{family_sym}"
    if not fam_dir.exists():
        raise FileNotFoundError(f"Missing qcatalog directory: {fam_dir}")
    mins = sorted(Path(p) for p in glob.glob(str(fam_dir / "**" / "min.*"), recursive=True))
    if not mins:
        raise RuntimeError(f"No min.* files found in {fam_dir}")
    return mins


def build_7d_manifest() -> dict:
    """Enumerate all 7D crystal families and build the exact Stage 3 manifest."""
    verification = verify_carat_dims_1_to_6()
    fams7 = generate_families(7)

    families_records = []
    irred_fams = []
    triclinic_fams = []
    with_1_tasks = []
    no_1_tasks = []
    no_1_split_counts = {"(2, 5)": 0, "(3, 4)": 0}

    for blocks in fams7:
        sym = ";".join(blocks)
        bdims = [block_dim(b) for b in blocks]
        fdim = family_form_dim(blocks)

        if len(blocks) == 1 and blocks[0] == "7":
            category = "homogeneous_irred"
            rec = {
                "symbol": sym,
                "category": category,
                "blocks": blocks,
                "block_dims": bdims,
                "form_dim": fdim,
                "imf_qclasses": ["7-1", "7-2", "7-3"],
                "stage3_source": "stage1_imf7",
                "description": ATOM_MAP[blocks[0]][4],
            }
            irred_fams.append(rec)

        elif len(blocks) == 1 and blocks[0] == "1,1,1,1,1,1,1":
            category = "homogeneous_triclinic"
            rec = {
                "symbol": sym,
                "category": category,
                "blocks": blocks,
                "block_dims": bdims,
                "form_dim": fdim,
                "bravais_group": "{+-I_7}",
                "z_classes": 1,
                "stage3_source": "trivial_pm_I7",
            }
            triclinic_fams.append(rec)

        elif len(blocks) > 1 and "1" in blocks:
            category = "reducible_with_1"
            # Remove one copy of "1" to obtain the canonical 6D partner family F_6
            rem_blocks = list(blocks)
            rem_blocks.remove("1")
            rem_blocks.sort(key=block_sort_key)
            f6_sym = ";".join(rem_blocks)
            min_paths = list_qcatalog_min_files(6, f6_sym)
            min_rels = [str(p.relative_to(QCAT)) for p in min_paths]
            min_abss = [str(p) for p in min_paths]

            rec = {
                "symbol": sym,
                "category": category,
                "blocks": blocks,
                "block_dims": bdims,
                "form_dim": fdim,
                "dim6_family": f6_sym,
                "num_min_files": len(min_paths),
                "min_files_rel": min_rels,
                "min_files_abs": min_abss,
            }
            for p_rel, p_abs in zip(min_rels, min_abss):
                with_1_tasks.append({
                    "family_7d": sym,
                    "dim6_family": f6_sym,
                    "form_dim": fdim,
                    "min_file_rel": p_rel,
                    "min_file_abs": p_abs,
                })

        else:
            category = "reducible_no_1"
            assert len(blocks) > 1 and "1" not in blocks
            # Canonical split: (smallest_hom_block U, rest V)
            parts_by_dim = sorted(blocks, key=lambda b: (block_dim(b), b))
            u_sym = parts_by_dim[0]
            v_blocks = sorted(parts_by_dim[1:], key=block_sort_key)
            v_sym = ";".join(v_blocks)
            d1 = block_dim(u_sym)
            d2 = 7 - d1
            assert (d1, d2) in ((2, 5), (3, 4)), f"Unexpected split ({d1}, {d2}) for {sym}"
            no_1_split_counts[f"({d1}, {d2})"] += 1

            u_mins = list_qcatalog_min_files(d1, u_sym)
            v_mins = list_qcatalog_min_files(d2, v_sym)

            pairs = []
            for um in u_mins:
                for vm in v_mins:
                    pair_entry = {
                        "family_7d": sym,
                        "form_dim": fdim,
                        "u_family": u_sym,
                        "d1": d1,
                        "u_min_rel": str(um.relative_to(QCAT)),
                        "u_min_abs": str(um),
                        "v_family": v_sym,
                        "d2": d2,
                        "v_min_rel": str(vm.relative_to(QCAT)),
                        "v_min_abs": str(vm),
                    }
                    pairs.append(pair_entry)
                    no_1_tasks.append(pair_entry)

            rec = {
                "symbol": sym,
                "category": category,
                "blocks": blocks,
                "block_dims": bdims,
                "form_dim": fdim,
                "split": {
                    "u_family": u_sym,
                    "d1": d1,
                    "u_num_min": len(u_mins),
                    "u_min_files_rel": [str(p.relative_to(QCAT)) for p in u_mins],
                    "v_family": v_sym,
                    "d2": d2,
                    "v_num_min": len(v_mins),
                    "v_min_files_rel": [str(p.relative_to(QCAT)) for p in v_mins],
                    "num_pairs": len(pairs),
                },
            }

        families_records.append(rec)

    # Global sanity assertions
    all_dim6_mins = sorted(glob.glob(str(QCAT / "dim6" / "**" / "min.*"), recursive=True))
    assert len(with_1_tasks) == len(all_dim6_mins) == 498, (
        f"Expected 498 dim6 min.* tasks, got {len(with_1_tasks)} (disk: {len(all_dim6_mins)})"
    )
    assert set(t["min_file_abs"] for t in with_1_tasks) == set(all_dim6_mins)
    assert len(irred_fams) == 1
    assert len(triclinic_fams) == 1
    assert len([r for r in families_records if r["category"] == "reducible_with_1"]) == 91
    assert len([r for r in families_records if r["category"] == "reducible_no_1"]) == 43
    assert len(families_records) == 136

    manifest = {
        "metadata": {
            "dimension": 7,
            "total_families_7d": len(families_records),
            "irreducible_imf_qclasses_7d": 3,
            "category_counts": {
                "homogeneous_irred": len(irred_fams),
                "homogeneous_triclinic": len(triclinic_fams),
                "reducible_with_1": 91,
                "reducible_no_1": 43,
            },
            "reducible_no_1_split_dims": no_1_split_counts,
            "stage3_task_counts": {
                "reducible_with_1_min_files": len(with_1_tasks),
                "reducible_no_1_min_pairs": len(no_1_tasks),
                "total_reducible_tasks": len(with_1_tasks) + len(no_1_tasks),
            },
            "qcatalog_root": str(QCAT),
            "dim1_to_dim6_carat_verification": verification,
        },
        "atoms": [
            {
                "symbol": s,
                "dim": d,
                "min_mult": mm,
                "form_type": ft,
                "description": desc,
            }
            for s, d, mm, ft, desc in ATOMS
        ],
        "families": families_records,
        "stage3_manifest": {
            "homogeneous_irred": irred_fams,
            "homogeneous_triclinic": triclinic_fams,
            "reducible_with_1_tasks": with_1_tasks,
            "reducible_no_1_tasks": no_1_tasks,
        },
    }
    return manifest


def main() -> None:
    manifest = build_7d_manifest()
    OUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    OUT_JSON.write_text(json.dumps(manifest, indent=2) + "\n")

    meta = manifest["metadata"]
    print("=== Stage 2: 7D Crystal Families & Task Manifest ===")
    print("CARAT dim 1..6 verification:")
    for d in range(1, 7):
        v = meta["dim1_to_dim6_carat_verification"][f"dim{d}"]
        print(
            f"  dim {d}: {v['generated_count']}/{v['carat_count']} families "
            f"(exact canonical match: {v['exact_canonical_symbol_match']}, "
            f"min.* files: {v['qcatalog_min_files']})"
        )
    print(f"\n7D Crystal Families Total: {meta['total_families_7d']}")
    for cat, cnt in meta["category_counts"].items():
        print(f"  {cat:22s}: {cnt}")
    print(f"\nreducible_no_1 splits: {meta['reducible_no_1_split_dims']}")
    print("Stage 3 Task Manifest:")
    for k, v in meta["stage3_task_counts"].items():
        print(f"  {k:28s}: {v}")
    print(f"\nSaved manifest to: {OUT_JSON}")


if __name__ == "__main__":
    main()
