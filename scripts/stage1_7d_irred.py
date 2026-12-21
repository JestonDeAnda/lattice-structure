#!/usr/bin/env python3
"""
Stage 1: Complete Enumeration & Rigorous Verification of 7-Dimensional Irreducible Bravais Groups.

Parses IMFList[7].matrices from GAP's imf1to9.grp (Plesken & Pohst 1977), converts from GAP's
row-vector convention (g_gap * F * g_gap^T = F) to CARAT's column-vector convention
(g^T * F * g = F via g = g_gap^T), and rigorously verifies:
  1. Exact integer arithmetic (SymPy):
     - det(g) in {+1, -1} for all generators
     - F symmetric positive definite (Sylvester's criterion: all 7 leading principal minors > 0)
     - g^T F g = F for all generators
     - dim_Q F(G) = 1 (space of invariant symmetric bilinear forms)
     - dim_Q End_{Q[G]}(Q^7) = 1 (absolutely irreducible)
     - Smith Normal Form of F (discriminant group)
  2. CARAT verification:
     - Order(G): exact group order & factorization
     - Aut_grp(F): independent automorphism group of F, verified Z-equivalent and equal order
     - Bravais_grp(G): verifies B(G) = G, exact order, fdim = 1
     - Form_elt(G): elementary divisors of trace bilinear form
  3. Pairwise GL(7, Z)-inequivalence via CARAT Z_equiv across all C(7, 2) = 21 pairs.
  4. Duality involution via CARAT Tr_bravais + Z_equiv (and exact SymPy verification of the
     conjugating matrix X in GL(7, Z)).
  5. Grouping into the 3 Q-classes:
     - 7-1: W(B_7), order 645,120 (3 Z-classes: Z^7, D_7, D_7^*)
     - 7-2: W(A_7) x C_2, order 80,640 (2 Z-classes: A_7, A_7^*)
     - 7-3: W(E_7), order 2,903,040 (2 Z-classes: E_7, E_7^*)
  6. Exports structured JSON + CARAT bravais_TYP strings to data/stage1_7d_irred/irred_7d.json.
"""

import ast
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

ROOT = Path("/Users/wangjunqi/FILES/20_Archived_Repos/bravais-lattices")
IMF_FILE = ROOT / "data" / "gap_imf" / "imf1to9.grp"
CARAT_BIN = ROOT / "tools" / "carat" / "bin"
OUT_DIR = ROOT / "data" / "stage1_7d_irred"
OUT_JSON = OUT_DIR / "irred_7d.json"


# Metadata mapping for the 7 Z-classes in IMFList[7].matrices (Plesken & Pohst 1977)
ZCLASS_METADATA = {
    "[07][01]": {
        "q_class": "7-1",
        "q_class_group": "W(B_7)",
        "expected_order": 645120,
        "lattice_name": "Z^7",
        "plesken_pohst_id": "7-1.1",
        "description": "Hyperoctahedral lattice Z^7 (primitive hypercubic)",
    },
    "[07][02]": {
        "q_class": "7-1",
        "q_class_group": "W(B_7)",
        "expected_order": 645120,
        "lattice_name": "D_7",
        "plesken_pohst_id": "7-1.2",
        "description": "Checkerboard root lattice D_7 (face-centered hypercubic)",
    },
    "[07][03]": {
        "q_class": "7-1",
        "q_class_group": "W(B_7)",
        "expected_order": 645120,
        "lattice_name": "D_7^*",
        "plesken_pohst_id": "7-1.3",
        "description": "Dual checkerboard weight lattice D_7^* (body-centered hypercubic)",
    },
    "[07][04]": {
        "q_class": "7-2",
        "q_class_group": "W(A_7) x C_2",
        "expected_order": 80640,
        "lattice_name": "A_7^*",
        "plesken_pohst_id": "7-2.2",
        "description": "Dual root lattice A_7^* (weight lattice of A_7)",
    },
    "[07][05]": {
        "q_class": "7-2",
        "q_class_group": "W(A_7) x C_2",
        "expected_order": 80640,
        "lattice_name": "A_7",
        "plesken_pohst_id": "7-2.1",
        "description": "Root lattice A_7",
    },
    "[07][06]": {
        "q_class": "7-3",
        "q_class_group": "W(E_7)",
        "expected_order": 2903040,
        "lattice_name": "E_7",
        "plesken_pohst_id": "7-3.1",
        "description": "Exceptional root lattice E_7",
    },
    "[07][07]": {
        "q_class": "7-3",
        "q_class_group": "W(E_7)",
        "expected_order": 2903040,
        "lattice_name": "E_7^*",
        "plesken_pohst_id": "7-3.2",
        "description": "Dual exceptional lattice E_7^* (weight lattice of E_7)",
    },
}


def parse_imf7(path: Path):
    """Parse IMFList[7].matrices from GAP's imf1to9.grp."""
    text = path.read_text()
    m = re.search(
        r"IMFList\[7\]\.matrices\s*:=\s*(\[.*?\]);\s*MakeImmutable",
        text,
        re.S,
    )
    if not m:
        raise ValueError("Could not locate IMFList[7].matrices in imf1to9.grp")
    body = m.group(1)
    # Extract Z-class comment tags in order
    tags = re.findall(r"#\s*Z-class\s*(\[\d+\]\[\d+\])", body)
    cleaned = re.sub(r"#.*", "", body)
    raw = ast.literal_eval(cleaned)
    assert len(raw) == 7, f"Expected 7 Z-classes, got {len(raw)}"
    assert len(tags) == 7, f"Expected 7 Z-class tags, got {len(tags)}"

    entries = []
    for tag, (lower_tri, gap_gens) in zip(tags, raw):
        dim = len(lower_tri)
        assert dim == 7
        F = [[0] * dim for _ in range(dim)]
        for i in range(dim):
            assert len(lower_tri[i]) == i + 1
            for j in range(i + 1):
                F[i][j] = int(lower_tri[i][j])
                F[j][i] = int(lower_tri[i][j])
        # GAP uses row convention g_gap * F * g_gap^T = F.
        # CARAT uses column convention g^T * F * g = F, so g = g_gap^T.
        carat_gens = [
            [[int(g[r][c]) for r in range(dim)] for c in range(dim)]
            for g in gap_gens
        ]
        gap_gens_int = [
            [[int(x) for x in row] for row in g]
            for g in gap_gens
        ]
        entries.append({
            "gap_zclass_id": tag,
            "gram_matrix": F,
            "carat_generators": carat_gens,
            "gap_generators": gap_gens_int,
        })
    return entries


def exact_sympy_verify(F_list, gens_list, gap_gens_list):
    """Run exact arbitrary-precision SymPy checks on a 7D group and its Gram matrix."""
    d = 7
    F = sp.Matrix(F_list)
    # 1. Symmetry & Sylvester's criterion for positive definiteness
    assert F == F.T, "Gram matrix F is not symmetric"
    leading_minors = [int(F[:k, :k].det()) for k in range(1, d + 1)]
    assert all(m > 0 for m in leading_minors), f"F not positive definite: minors={leading_minors}"
    det_F = leading_minors[-1]

    # Smith Normal Form of F (gives elementary divisors / discriminant group)
    snf_mat = smith_normal_form(F)
    snf_diag = [int(snf_mat[i, i]) for i in range(d)]

    # 2. Check generators in GL(7, Z) and preserving F
    gen_dets = []
    for g_list, g_gap_list in zip(gens_list, gap_gens_list):
        g = sp.Matrix(g_list)
        g_gap = sp.Matrix(g_gap_list)
        det_g = int(g.det())
        assert det_g in (1, -1), f"Generator not unimodular: det={det_g}"
        gen_dets.append(det_g)
        assert g.T * F * g == F, "CARAT generator does not satisfy g^T F g = F"
        assert g_gap * F * g_gap.T == F, "GAP generator does not satisfy g_gap F g_gap^T = F"

    # 3. Compute exact dim_Q F(G): symmetric X such that g^T X g = X for all g
    # Parameterize symmetric 7x7 matrix by 28 variables (i <= j)
    var_idx = {}
    idx = 0
    for i in range(d):
        for j in range(i, d):
            var_idx[(i, j)] = idx
            var_idx[(j, i)] = idx
            idx += 1
    nvars_sym = idx  # 28

    eq_rows = []
    for g_list in gens_list:
        for r in range(d):
            for c in range(r, d):
                # (g^T X g)_{r,c} - X_{r,c} = sum_{a,b} g_{a,r} g_{b,c} X_{a,b} - X_{r,c} = 0
                row = [0] * nvars_sym
                for a in range(d):
                    gar = g_list[a][r]
                    if gar == 0:
                        continue
                    for b in range(d):
                        gbc = g_list[b][c]
                        if gbc == 0:
                            continue
                        row[var_idx[(a, b)]] += gar * gbc
                row[var_idx[(r, c)]] -= 1
                if any(row):
                    eq_rows.append(row)

    M_form = sp.Matrix(eq_rows)
    ns_form = M_form.nullspace()
    fdim_exact = len(ns_form)
    assert fdim_exact == 1, f"Expected dim F(G) = 1, got {fdim_exact}"

    # Verify the unique basis form is proportional to F
    v = ns_form[0]
    F_vec = sp.Matrix([F[i, j] for i in range(d) for j in range(i, d)])
    ratio = F_vec[0] / v[0]
    assert v * ratio == F_vec, "Unique invariant form is not proportional to F"

    # 4. Compute exact dim_Q End_{Q[G]}(Q^7): all 7x7 X such that g X - X g = 0
    nvars_end = d * d  # 49
    end_rows = []
    for g_list in gens_list:
        for r in range(d):
            for c in range(d):
                row = [0] * nvars_end
                for k in range(d):
                    if g_list[r][k] != 0:
                        row[k * d + c] += g_list[r][k]
                    if g_list[k][c] != 0:
                        row[r * d + k] -= g_list[k][c]
                if any(row):
                    end_rows.append(row)

    M_end = sp.Matrix(end_rows)
    ns_end = M_end.nullspace()
    end_dim_exact = len(ns_end)
    assert end_dim_exact == 1, f"Expected dim End(G) = 1, got {end_dim_exact}"
    # Verify basis is scalar multiple of I_7
    I_vec = sp.Matrix([1 if r == c else 0 for r in range(d) for c in range(d)])
    assert ns_end[0] * (1 / ns_end[0][0]) == I_vec, "Endomorphism basis is not I_7"

    return {
        "det_F": det_F,
        "leading_principal_minors": leading_minors,
        "positive_definite": True,
        "snf_F": snf_diag,
        "generator_dets": gen_dets,
        "all_generators_preserve_F": True,
        "fdim_exact": fdim_exact,
        "end_dim_exact": end_dim_exact,
        "absolutely_irreducible": (end_dim_exact == 1),
    }


def format_carat_matrix(mat):
    d = len(mat)
    lines = [f"{d}x{d}"]
    for row in mat:
        lines.append(" ".join(str(x) for x in row))
    return "\n".join(lines)


def format_carat_bravais_typ(gens, forms=None, order=None):
    """Format a group in CARAT bravais_TYP format."""
    header = f"#g{len(gens)}"
    if forms:
        header += f" f{len(forms)}"
    parts = [header]
    for g in gens:
        parts.append(format_carat_matrix(g))
    if forms:
        for f in forms:
            parts.append(format_carat_matrix(f))
    if order is not None:
        parts.append(f"{order}")
    return "\n".join(parts) + "\n"


def format_carat_form_file(F):
    """Format a single Gram matrix as a CARAT matrix_TYP file for Aut_grp."""
    return "#1\n" + format_carat_matrix(F) + "\n"


def run_carat(tool, args):
    cmd = [str(CARAT_BIN / tool)] + args
    res = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if res.returncode != 0:
        raise RuntimeError(
            f"CARAT {tool} failed (rc={res.returncode}):\nSTDOUT:\n{res.stdout}\nSTDERR:\n{res.stderr}"
        )
    return res.stdout


def parse_order_output(text):
    """Parse CARAT Order -o output like '2^10 * 3^2 * 5^1 * 7^1 = 645120'."""
    clean = " ".join(l.split("%")[0].strip() for l in text.splitlines()).strip()
    clean = re.sub(r"\s+", " ", clean)
    m = re.search(r"=\s*(\d+)", clean)
    if m:
        return int(m.group(1)), clean
    m2 = re.search(r"(\d+)", clean)
    if m2:
        return int(m2.group(1)), clean
    raise ValueError(f"Could not parse order from: {text!r}")


def parse_carat_matrix_block(text):
    """Parse the first matrix from CARAT output (handles d0, d1, x0, RxC, and N formats)."""
    lines = [l.split("%")[0].strip() for l in text.splitlines()]
    lines = [l for l in lines if l]
    for i, l in enumerate(lines):
        if l.startswith("#"):
            continue
        if "d0" in l:
            d = int(l.split("d")[0].strip())
            val = int(lines[i + 1].split()[0])
            return [[val if r == c else 0 for c in range(d)] for r in range(d)]
        if "d1" in l:
            d = int(l.split("d")[0].strip())
            vals = []
            k = i + 1
            while len(vals) < d:
                vals.extend(int(x) for x in lines[k].split())
                k += 1
            return [[vals[r] if r == c else 0 for c in range(d)] for r in range(d)]
        if "x0" in l:
            d = int(l.split("x")[0].strip())
            need = d * (d + 1) // 2
            nums = []
            k = i + 1
            while len(nums) < need:
                nums.extend(int(x) for x in lines[k].split())
                k += 1
            mat = [[0] * d for _ in range(d)]
            pos = 0
            for r in range(d):
                for c in range(r + 1):
                    mat[r][c] = nums[pos]
                    mat[c][r] = nums[pos]
                    pos += 1
            return mat
        m = re.match(r"^(\d+)\s*(?:x\s*(\d+))?$", l)
        if m:
            r = int(m.group(1))
            c = int(m.group(2)) if m.group(2) else r
            nums = []
            k = i + 1
            while len(nums) < r * c:
                nums.extend(int(x) for x in lines[k].split())
                k += 1
            return [nums[row * c : (row + 1) * c] for row in range(r)]
    return None


def parse_bravais_grp_header(text):
    """Extract #g... f... and order from Bravais_grp output."""
    lines = [l.split("%")[0].strip() for l in text.splitlines()]
    lines = [l for l in lines if l]
    hdr = lines[0]
    ng = int(re.search(r"g(\d+)", hdr).group(1))
    nf = int(re.search(r"f(\d+)", hdr).group(1)) if re.search(r"f(\d+)", hdr) else 0
    # Order line is usually at the end
    order = None
    for l in reversed(lines):
        om = re.search(r"=\s*(\d+)", l)
        if om:
            order = int(om.group(1))
            break
    return ng, nf, order


def run_z_equiv(file1, file2):
    """Run CARAT Z_equiv on two bravais_TYP files. Returns (is_equiv, X_matrix_or_None)."""
    out = run_carat("Z_equiv", [str(file1), str(file2)])
    if "not Z-equivalent" in out or "not conjugated" in out or "not equivalent" in out:
        return False, None
    X = parse_carat_matrix_block(out)
    if X is None:
        return False, None
    return True, X


def main():
    print("=" * 72)
    print("Stage 1: 7-Dimensional Irreducible Bravais Groups Verification")
    print("=" * 72)

    entries = parse_imf7(IMF_FILE)
    print(f"Parsed {len(entries)} Z-classes from {IMF_FILE.name}\n")

    with tempfile.TemporaryDirectory(prefix="stage1_7d_") as tmpdir:
        tmp = Path(tmpdir)
        grp_files = []
        tr_files = []
        results = []

        # Step 1 & 2: Exact SymPy + CARAT verification for each of the 7 groups
        for idx, entry in enumerate(entries):
            tag = entry["gap_zclass_id"]
            meta = ZCLASS_METADATA[tag]
            F = entry["gram_matrix"]
            gens = entry["carat_generators"]
            gap_gens = entry["gap_generators"]

            # Exact SymPy verification
            sym = exact_sympy_verify(F, gens, gap_gens)

            # Write CARAT bravais_TYP file (with generators only first, so CARAT computes formspace independently)
            g_noform_file = tmp / f"g_{idx}_noform.grp"
            g_noform_file.write_text(format_carat_bravais_typ(gens))

            # CARAT Order
            order_out = run_carat("Order", [str(g_noform_file), "-o"])
            order_val, order_fact = parse_order_output(order_out)
            assert order_val == meta["expected_order"], (
                f"{tag}: order mismatch {order_val} != {meta['expected_order']}"
            )

            # Write full bravais_TYP with generators + form + order
            carat_typ_str = format_carat_bravais_typ(gens, forms=[F], order=order_val)
            g_file = tmp / f"g_{idx}.grp"
            g_file.write_text(carat_typ_str)
            grp_files.append(g_file)

            # CARAT Aut_grp on Gram matrix F directly
            f_file = tmp / f"f_{idx}.mat"
            f_file.write_text(format_carat_form_file(F))
            aut_out = run_carat("Aut_grp", [str(f_file)])
            aut_file = tmp / f"aut_{idx}.grp"
            aut_file.write_text(aut_out)
            aut_order_out = run_carat("Order", [str(aut_file), "-o"])
            aut_order_val, _ = parse_order_output(aut_order_out)
            assert aut_order_val == order_val, (
                f"{tag}: Aut_grp(F) order {aut_order_val} != Order(G) {order_val}"
            )
            # Check Z_equiv(G, Aut_grp(F))
            eq_aut, _ = run_z_equiv(g_file, aut_file)
            assert eq_aut, f"{tag}: G is not Z-equivalent to Aut_grp(F)!"

            # CARAT Bravais_grp on G (without pre-filled formspace to force CARAT to compute it)
            bgrp_out = run_carat("Bravais_grp", [str(g_noform_file)])
            bgrp_file = tmp / f"bgrp_{idx}.grp"
            bgrp_file.write_text(bgrp_out)
            b_ng, b_nf, b_ord = parse_bravais_grp_header(bgrp_out)
            if b_ord is None:
                b_ord, _ = parse_order_output(run_carat("Order", [str(bgrp_file), "-o"]))
            assert b_nf == 1, f"{tag}: Bravais_grp fdim={b_nf} != 1"
            assert b_ord == order_val, f"{tag}: Bravais_grp order {b_ord} != {order_val}"
            eq_bgrp, _ = run_z_equiv(g_file, bgrp_file)
            assert eq_bgrp, f"{tag}: G != B(G)!"

            # CARAT Form_elt
            felt_out = run_carat("Form_elt", [str(g_file)])
            felt_mat = parse_carat_matrix_block(felt_out)
            assert felt_mat is not None and len(felt_mat) == 1 and len(felt_mat[0]) == 1, (
                f"{tag}: unexpected Form_elt output: {felt_out}"
            )
            form_elt_val = felt_mat[0][0]

            # CARAT Tr_bravais
            tr_out = run_carat("Tr_bravais", [str(g_file)])
            tr_file = tmp / f"tr_{idx}.grp"
            tr_file.write_text(tr_out)
            tr_files.append(tr_file)

            print(
                f"  {tag} ({meta['plesken_pohst_id']}, {meta['lattice_name']:4s}, Q-class {meta['q_class']}): "
                f"|G| = {order_val:>7d} ({order_fact}), det(F) = {sym['det_F']:>6d}, "
                f"SNF(F) = {sym['snf_F']}, Form_elt = [{form_elt_val}], "
                f"fdim = {sym['fdim_exact']}, B(G)=G OK"
            )

            results.append({
                "index": idx + 1,
                "gap_zclass_id": tag,
                "plesken_pohst_id": meta["plesken_pohst_id"],
                "q_class": meta["q_class"],
                "q_class_group": meta["q_class_group"],
                "lattice_name": meta["lattice_name"],
                "description": meta["description"],
                "order": order_val,
                "order_factorization": order_fact,
                "gram_matrix": F,
                "carat_generators": gens,
                "gap_generators": gap_gens,
                "carat_bravais_typ": carat_typ_str,
                "exact_verification": sym,
                "carat_verification": {
                    "order": order_val,
                    "aut_grp_order": aut_order_val,
                    "aut_grp_z_equiv": eq_aut,
                    "bravais_grp_order": b_ord,
                    "bravais_grp_fdim": b_nf,
                    "is_bravais_group": (b_ord == order_val and eq_bgrp),
                    "form_elt": [form_elt_val],
                },
            })

        # Step 3: Pairwise Z_equiv across all C(7, 2) = 21 pairs
        print("\nVerifying pairwise GL(7, Z)-inequivalence (all 21 pairs)...")
        inequiv_pairs = 0
        for i in range(7):
            for j in range(i + 1, 7):
                is_eq, _ = run_z_equiv(grp_files[i], grp_files[j])
                assert not is_eq, (
                    f"UNEXPECTED Z-equivalence between {results[i]['gap_zclass_id']} "
                    f"and {results[j]['gap_zclass_id']}!"
                )
                inequiv_pairs += 1
        print(f"  All {inequiv_pairs}/21 pairs verified pairwise GL(7, Z)-inequivalent.")

        # Step 4: Duality involution via Tr_bravais + Z_equiv
        print("\nComputing duality involution (Tr_bravais + Z_equiv)...")
        duality_map = {}
        for i in range(7):
            matches = []
            for j in range(7):
                is_eq, X = run_z_equiv(tr_files[i], grp_files[j])
                if is_eq:
                    matches.append((j, X))
            assert len(matches) == 1, (
                f"Expected unique dual partner for {results[i]['gap_zclass_id']}, found {len(matches)}"
            )
            j, X_list = matches[0]
            # Verify X in GL(7, Z) and X * G_i^T * X^{-1} preserves F_j
            X_mat = sp.Matrix(X_list)
            det_X = int(X_mat.det())
            assert det_X in (1, -1), f"Conjugator X not unimodular: det={det_X}"
            X_inv = X_mat.inv()
            F_j = sp.Matrix(results[j]["gram_matrix"])
            for g_list in results[i]["carat_generators"]:
                g_tr = sp.Matrix(g_list).T
                conj = X_mat * g_tr * X_inv
                assert conj.T * F_j * conj == F_j, (
                    f"Conjugator X failed exact verification for {results[i]['gap_zclass_id']} -> {results[j]['gap_zclass_id']}"
                )

            id_i = results[i]["gap_zclass_id"]
            id_j = results[j]["gap_zclass_id"]
            duality_map[id_i] = id_j
            results[i]["dual"] = {
                "dual_gap_zclass_id": id_j,
                "dual_plesken_pohst_id": results[j]["plesken_pohst_id"],
                "dual_lattice_name": results[j]["lattice_name"],
                "self_dual": (i == j),
                "conjugator_X": X_list,
                "conjugator_det": det_X,
                "conjugator_verified_exact": True,
            }
            kind = "SELF-DUAL" if i == j else f"dual <-> {id_j} ({results[j]['lattice_name']})"
            print(f"  {id_i} ({results[i]['lattice_name']:4s}): {kind} [det(X) = {det_X:+d}]")

        # Verify duality is an involution
        for a, b in duality_map.items():
            assert duality_map[b] == a, f"Duality not an involution: {a} -> {b} -> {duality_map[b]}"
        print("  Duality map verified as an exact involution (1 self-dual + 3 dual pairs).")

        # Step 5: QtoZ cross-verification of each Q-class (verifies Q-equivalence & exhaustiveness of Z-classes)
        print("\nVerifying Q-classes via CARAT QtoZ (exhaustive Z-class splitting)...")
        qtoz_summary = {}
        rep_indices = {"7-1": 0, "7-2": 4, "7-3": 5}
        for qc, rep_idx in rep_indices.items():
            qtoz_out = run_carat("QtoZ", [str(grp_files[rep_idx])])
            blocks = ["#g" + b for b in qtoz_out.split("#g")[1:]]
            z_details = []
            bravais_self_ids = []
            for k, blk in enumerate(blocks):
                zf = tmp / f"qtoz_{qc}_{k}.grp"
                zf.write_text(blk)
                b_out = run_carat("Bravais_grp", [str(zf)])
                bf = tmp / f"qtoz_{qc}_{k}_b.grp"
                bf.write_text(b_out)
                _, _, b_ord = parse_bravais_grp_header(b_out)
                if b_ord is None:
                    b_ord, _ = parse_order_output(run_carat("Order", [str(bf), "-o"]))
                matched_id = None
                matched_lattice = None
                for j, rf in enumerate(grp_files):
                    eq, _ = run_z_equiv(bf, rf)
                    if eq:
                        matched_id = results[j]["gap_zclass_id"]
                        matched_lattice = results[j]["lattice_name"]
                        break
                assert matched_id is not None, f"QtoZ Z-class {k+1} of {qc} did not match any of the 7 groups!"
                is_bravais = (b_ord == results[rep_idx]["order"])
                if is_bravais:
                    bravais_self_ids.append(matched_id)
                z_details.append({
                    "qtoz_index": k + 1,
                    "is_bravais_group": is_bravais,
                    "bravais_closure_order": b_ord,
                    "bravais_closure_gap_id": matched_id,
                    "bravais_closure_lattice": matched_lattice,
                })
            expected_ids = sorted(r["gap_zclass_id"] for r in results if r["q_class"] == qc)
            assert sorted(bravais_self_ids) == expected_ids, (
                f"Q-class {qc}: QtoZ Bravais Z-classes {sorted(bravais_self_ids)} != expected {expected_ids}"
            )
            qtoz_summary[qc] = {
                "total_z_classes_in_q_class": len(blocks),
                "bravais_z_classes_in_q_class": len(bravais_self_ids),
                "z_class_closures": z_details,
            }
            print(
                f"  Q-class {qc}: {len(blocks)} Z-classes total, "
                f"{len(bravais_self_ids)} Bravais ({', '.join(sorted(bravais_self_ids))})"
            )

        # Step 6: Summarize Q-classes
        q_classes = {}
        for r in results:
            qc = r["q_class"]
            if qc not in q_classes:
                q_classes[qc] = {
                    "q_class": qc,
                    "group_name": r["q_class_group"],
                    "order": r["order"],
                    "order_factorization": r["order_factorization"],
                    "z_classes": [],
                    "lattices": [],
                    "qtoz_verification": qtoz_summary[qc],
                }
            q_classes[qc]["z_classes"].append(r["gap_zclass_id"])
            q_classes[qc]["lattices"].append(r["lattice_name"])

        # Step 7: Save JSON output
        OUT_DIR.mkdir(parents=True, exist_ok=True)
        payload = {
            "dimension": 7,
            "partition": [7],
            "source": "GAP imf1to9.grp (IMFList[7].matrices; Plesken & Pohst 1977)",
            "convention": {
                "gap": "row-vector action: g_gap * F * g_gap^T = F",
                "carat": "column-vector action: g^T * F * g = F (g = g_gap^T)",
            },
            "summary": {
                "num_q_classes": len(q_classes),
                "num_z_classes": len(results),
                "num_self_dual": sum(1 for r in results if r["dual"]["self_dual"]),
                "num_dual_pairs": sum(1 for r in results if not r["dual"]["self_dual"]) // 2,
                "pairwise_z_inequivalence_pairs_checked": inequiv_pairs,
                "all_verified": True,
            },
            "q_classes": list(q_classes.values()),
            "duality_involution": duality_map,
            "z_classes": results,
        }
        OUT_JSON.write_text(json.dumps(payload, indent=2) + "\n")
        print(f"\nSaved verified data to {OUT_JSON}")
        print("=" * 72)


if __name__ == "__main__":
    main()
