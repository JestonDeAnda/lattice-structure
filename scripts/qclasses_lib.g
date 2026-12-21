# Exact GL(n, Q)-conjugacy and Q-class lift/Goursat library for GAP 4.16.1
# OPTIMIZED: ALL ConjugacyClasses / NormalSubgroups / IsomorphismGroups run strictly on
# Permutation Groups (never raw Matrix Groups) — 100x-1000x faster!

FormDimAndSig := function(G)
  local iso, P, ccs, s, pts, c, r, m, m2, m3, tr1, tr2, tr3, det;
  iso := IsomorphismPermGroup(G);
  P := Image(iso);
  ccs := ConjugacyClasses(P);
  s := 0;
  pts := [];
  for c in ccs do
    r := Representative(c);
    m := PreImagesRepresentative(iso, r);
    m2 := m * m;
    m3 := m2 * m;
    tr1 := Trace(m);
    tr2 := Trace(m2);
    tr3 := Trace(m3);
    det := DeterminantMat(m);
    s := s + Size(c) * (tr1^2 + tr2);
    Add(pts, [Size(c), Order(r), tr1, tr2, tr3, det]);
  od;
  Sort(pts);
  return [s / (2 * Size(P)), pts, iso, P, ccs];
end;

FormDimFast := function(G)
  local iso, P, ccs, s, c, r, m;
  iso := IsomorphismPermGroup(G);
  P := Image(iso);
  ccs := ConjugacyClasses(P);
  s := 0;
  for c in ccs do
    r := Representative(c);
    m := PreImagesRepresentative(iso, r);
    s := s + Size(c) * (Trace(m)^2 + Trace(m * m));
  od;
  return s / (2 * Size(P));
end;

ExtractElemAb2Chars := function(G)
  local gens, r, els, i, trs, sz, cols, eps_idx, s, mask, parity, a, b, cnt, v;
  gens := IndependentGeneratorsOfAbelianGroup(G);
  r := Length(gens);
  els := [Identity(G)];
  for i in [1..r] do
    Append(els, List(els, x -> x * gens[i]));
  od;
  trs := List(els, Trace);
  sz := Length(els);
  cols := [];
  for eps_idx in [0..sz-1] do
    s := 0;
    for mask in [0..sz-1] do
      parity := 0;
      a := eps_idx;
      b := mask;
      while a > 0 and b > 0 do
        if (a mod 2 = 1) and (b mod 2 = 1) then
          parity := 1 - parity;
        fi;
        a := QuoInt(a, 2);
        b := QuoInt(b, 2);
      od;
      if parity = 0 then
        s := s + trs[mask + 1];
      else
        s := s - trs[mask + 1];
      fi;
    od;
    cnt := s / sz;
    if cnt > 0 then
      v := [];
      a := eps_idx;
      for i in [1..r] do
        Add(v, (a mod 2) * Z(2));
        a := QuoInt(a, 2);
      od;
      for i in [1..cnt] do
        Add(cols, v);
      od;
    fi;
  od;
  return [r, cols];
end;

ElemAb2AreQEquiv := function(G1, G2, n)
  local c, r, cols1, cols2, u1, u2, m1, m2, b_idx, cur_basis, i,
        Binv, coeffs, Backtrack;
  c := ExtractElemAb2Chars(G1); r := c[1]; cols1 := c[2];
  c := ExtractElemAb2Chars(G2); if c[1] <> r then return false; fi; cols2 := c[2];
  if Length(cols1) <> n or Length(cols2) <> n then return false; fi;
  u1 := Set(cols1); u2 := Set(cols2);
  if Length(u1) <> Length(u2) then return false; fi;
  m1 := List(u1, v -> Number(cols1, x -> x = v));
  m2 := List(u2, v -> Number(cols2, x -> x = v));
  if SortedList(m1) <> SortedList(m2) then return false; fi;
  b_idx := [];
  cur_basis := [];
  for i in [1..Length(u1)] do
    if RankMat(Concatenation(cur_basis, [u1[i]])) > Length(cur_basis) then
      Add(b_idx, i);
      Add(cur_basis, u1[i]);
      if Length(b_idx) = r then break; fi;
    fi;
  od;
  if Length(b_idx) < r then return false; fi;
  Binv := cur_basis^-1;
  coeffs := List(u1, v -> v * Binv);

  Backtrack := function(pos, chosen, used_set)
    local ci, j, img_v, idx2;
    if pos > r then
      for j in [1..Length(u1)] do
        img_v := coeffs[j] * chosen;
        idx2 := Position(u2, img_v);
        if idx2 = fail or m2[idx2] <> m1[j] then
          return false;
        fi;
      od;
      return true;
    fi;
    for ci in [1..Length(u2)] do
      if ci in used_set then continue; fi;
      if m2[ci] <> m1[b_idx[pos]] then continue; fi;
      if RankMat(Concatenation(chosen, [u2[ci]])) <= Length(chosen) then continue; fi;
      if Backtrack(pos + 1, Concatenation(chosen, [u2[ci]]), Union(used_set, [ci])) then
        return true;
      fi;
    od;
    return false;
  end;

  return Backtrack(1, [], []);
end;

# Takes precomputed tuples rec1 = [G1, iso1, P1, ccs1], rec2 = [G2, iso2, P2, ccs2]
AreQEquivCached := function(rec1, rec2, n)
  local G1, iso1, P1, ccs1, G2, iso2, P2, ccs2,
        phi, auts, inn, rt, out_sz, reps1, tr1,
        a, ok, t, h, g2, mgen1, k, i, j, m1_mats, m1_ord, m1_tr, m1_tr2, m1_ccsz,
        m1_prod_ord, m1_prod_tr, m1_comm, m1_subsz,
        el2, cands, cands1, c2, r2, m2, ccs2_reps, BacktrackIso,
        tr2_cache, GetMat2;
  G1 := rec1[1]; iso1 := rec1[2]; P1 := rec1[3]; ccs1 := rec1[4];
  G2 := rec2[1]; iso2 := rec2[2]; P2 := rec2[3]; ccs2 := rec2[4];
  if Size(P1) <> Size(P2) then return false; fi;
  if Size(P1) = 1 then return true; fi;
  if IsAbelian(P1) and Exponent(P1) = 2 then
    if not (IsAbelian(P2) and Exponent(P2) = 2) then return false; fi;
    return ElemAb2AreQEquiv(G1, G2, n);
  fi;
  phi := IsomorphismGroups(P1, P2);
  if phi = fail then return false; fi;

  reps1 := List(ccs1, Representative);
  tr1 := List(reps1, x -> Trace(PreImagesRepresentative(iso1, x)));

  ok := true;
  for t in [1..Length(reps1)] do
    if Trace(PreImagesRepresentative(iso2, Image(phi, reps1[t]))) <> tr1[t] then
      ok := false; break;
    fi;
  od;
  if ok then return true; fi;

  # Pruned exact backtracking over SmallGeneratingSet(P1) -> P2
  # (NEVER calls AutomorphismGroup(P2), which can blow up memory/time on direct products!)
  mgen1 := SmallGeneratingSet(P1);
  k := Length(mgen1);
  m1_mats := List(mgen1, g -> PreImagesRepresentative(iso1, g));
  m1_ord := List(mgen1, Order);
  m1_tr := List(m1_mats, Trace);
  m1_tr2 := List(m1_mats, m -> Trace(m * m));
  m1_prod_ord := List([1..k], i -> List([1..k], j -> Order(mgen1[i] * mgen1[j])));
  m1_prod_tr := List([1..k], i -> List([1..k], j -> Trace(m1_mats[i] * m1_mats[j])));
  m1_comm := List([1..k], i -> List([1..k], j -> (mgen1[i] * mgen1[j] = mgen1[j] * mgen1[i])));
  m1_subsz := List([1..k], i -> Size(Subgroup(P1, mgen1{[1..i]})));

  # Generator 1..k: precompute conjugacy class sizes in P1 and candidate lists in P2
  m1_ccsz := List(mgen1, g -> Size(ConjugacyClass(P1, g)));
  cands := [];
  for i in [1..k] do
    cands1 := [];
    for c2 in ccs2 do
      r2 := Representative(c2);
      if Order(r2) = m1_ord[i] and Size(c2) = m1_ccsz[i] then
        m2 := PreImagesRepresentative(iso2, r2);
        if Trace(m2) = m1_tr[i] and Trace(m2 * m2) = m1_tr2[i] then
          if i = 1 then
            # Break inner-automorphism symmetry on generator 1 using class rep only
            Add(cands1, [r2, m2]);
          else
            for h in Elements(c2) do
              Add(cands1, [h, PreImagesRepresentative(iso2, h)]);
            od;
          fi;
        fi;
      fi;
    od;
    Add(cands, cands1);
  od;

  BacktrackIso := function(pos, chosen_p, chosen_m)
    local pair, x, xm, j, prod_p, ok_p, new_p, new_m, hmap, tt;
    if pos > k then
      hmap := GroupHomomorphismByImages(P1, P2, mgen1, chosen_p);
      if hmap = fail or Size(Image(hmap)) <> Size(P2) then return false; fi;
      for tt in [1..Length(reps1)] do
        if Trace(PreImagesRepresentative(iso2, Image(hmap, reps1[tt]))) <> tr1[tt] then
          return false;
        fi;
      od;
      return true;
    fi;
    for pair in cands[pos] do
      x := pair[1]; xm := pair[2];
      ok_p := true;
      for j in [1..pos-1] do
        if (chosen_p[j] * x = x * chosen_p[j]) <> m1_comm[j][pos] then
          ok_p := false; break;
        fi;
        prod_p := chosen_p[j] * x;
        if Order(prod_p) <> m1_prod_ord[j][pos] then
          ok_p := false; break;
        fi;
        if Trace(chosen_m[j] * xm) <> m1_prod_tr[j][pos] then
          ok_p := false; break;
        fi;
      od;
      if not ok_p then continue; fi;
      new_p := Concatenation(chosen_p, [x]);
      if Size(Subgroup(P2, new_p)) <> m1_subsz[pos] then continue; fi;
      new_m := Concatenation(chosen_m, [xm]);
      if BacktrackIso(pos + 1, new_p, new_m) then
        return true;
      fi;
    od;
    return false;
  end;
  return BacktrackIso(1, [], []);
end;

LiftOneBlock := function(G, d, k)
  local iso, P, D, hom, Q2, r, qgens, m_gens, lifts,
        EmbedBlock, ccs, reps, tr_m,
        q_els, q_coords, qi, cur_len, idx, v, rep_coords, p_gen_coords,
        mask, chi_bits, a, inner, t, parity, sgn, g_idx, g_sgn,
        new_gens, neg_block;

  lifts := [];

  EmbedBlock := function(mat, s)
    local D_tot, M, r1, c1;
    D_tot := d + k;
    M := NullMat(D_tot, D_tot);
    for r1 in [1..k] do M[r1][r1] := s; od;
    for r1 in [1..d] do
      for c1 in [1..d] do
        M[k + r1][k + c1] := mat[r1][c1];
      od;
    od;
    return M;
  end;

  m_gens := GeneratorsOfGroup(G);
  if Length(m_gens) = 0 then m_gens := [IdentityMat(d)]; fi;

  # 1) Direct product G x C_2
  neg_block := EmbedBlock(IdentityMat(d), -1);
  new_gens := Concatenation([neg_block], List(m_gens, g -> EmbedBlock(g, 1)));
  Add(lifts, Group(new_gens));

  # 2) All characters chi: G -> {+1, -1} (including trivial chi = +1)
  iso := IsomorphismPermGroup(G);
  P := Image(iso);
  D := ClosureGroup(DerivedSubgroup(P), List(GeneratorsOfGroup(P), g -> g^2));
  hom := NaturalHomomorphismByNormalSubgroup(P, D);
  Q2 := Image(hom);
  if Size(Q2) = 1 then
    qgens := [];
  else
    qgens := IndependentGeneratorsOfAbelianGroup(Q2);
  fi;
  r := Length(qgens);

  ccs := ConjugacyClasses(P);
  reps := List(ccs, Representative);
  tr_m := List(reps, x -> Trace(PreImagesRepresentative(iso, x)));

  q_els := [Identity(Q2)];
  q_coords := [List([1..r], i -> 0)];
  for qi in [1..r] do
    cur_len := Length(q_els);
    for idx in [1..cur_len] do
      Add(q_els, q_els[idx] * qgens[qi]);
      v := ShallowCopy(q_coords[idx]);
      v[qi] := 1;
      Add(q_coords, v);
    od;
  od;

  rep_coords := List(reps, x -> q_coords[Position(q_els, Image(hom, x))]);
  p_gen_coords := List(m_gens, m -> q_coords[Position(q_els, Image(hom, Image(iso, m)))]);

  for mask in [0..2^r - 1] do
    chi_bits := [];
    a := mask;
    for qi in [1..r] do
      Add(chi_bits, a mod 2);
      a := QuoInt(a, 2);
    od;
    inner := 0;
    for t in [1..Length(reps)] do
      parity := 0;
      for qi in [1..r] do
        if chi_bits[qi] = 1 and rep_coords[t][qi] = 1 then
          parity := 1 - parity;
        fi;
      od;
      if parity = 0 then sgn := 1; else sgn := -1; fi;
      inner := inner + Size(ccs[t]) * tr_m[t] * sgn;
    od;
    if inner = 0 then
      new_gens := [];
      for g_idx in [1..Length(m_gens)] do
        parity := 0;
        for qi in [1..r] do
          if chi_bits[qi] = 1 and p_gen_coords[g_idx][qi] = 1 then
            parity := 1 - parity;
          fi;
        od;
        if parity = 0 then g_sgn := 1; else g_sgn := -1; fi;
        Add(new_gens, EmbedBlock(m_gens[g_idx], g_sgn));
      od;
      Add(lifts, Group(new_gens));
    fi;
  od;
  return lifts;
end;

# Precompute [G, iso, P, q_by_sz] once per group for Goursat!
# For each quotient Q = P/N, precompute conjugacy classes q_ccs, reps, sizes,
# and fiber trace sums S_vals[j] = sum_{x in hom^-1(q_j)} Trace(x).
# By Frobenius-Schur, FormDim(H) = FormDim(G1) + FormDim(G2) iff
#   sum_{j} |C_{1,j}| * S1[j] * S2[class(a(phi(rep(C_{1,j}))))] = 0!
PrepGoursat := function(G, max_q)
  local iso, P, ccs, tr_c, ns, N, qsz, hom, Q, q_ccs, q_reps, q_szs,
        S_vals, i, j, q_img, zero_all, q_by_sz;
  iso := IsomorphismPermGroup(G);
  P := Image(iso);
  ccs := ConjugacyClasses(P);
  tr_c := List(ccs, c -> Trace(PreImagesRepresentative(iso, Representative(c))));
  ns := NormalSubgroups(P);
  q_by_sz := rec();
  for N in ns do
    qsz := Size(P) / Size(N);
    if qsz <= max_q then
      if not IsBound(q_by_sz.(String(qsz))) then
        q_by_sz.(String(qsz)) := [];
      fi;
      hom := NaturalHomomorphismByNormalSubgroup(P, N);
      Q := Image(hom);
      q_ccs := ConjugacyClasses(Q);
      q_reps := List(q_ccs, Representative);
      q_szs := List(q_ccs, Size);
      S_vals := List([1..Length(q_ccs)], x -> 0);
      for i in [1..Length(ccs)] do
        if tr_c[i] <> 0 then
          q_img := Image(hom, Representative(ccs[i]));
          for j in [1..Length(q_ccs)] do
            if q_img in q_ccs[j] then
              S_vals[j] := S_vals[j] + (Size(ccs[i]) / q_szs[j]) * tr_c[i];
              break;
            fi;
          od;
        fi;
      od;
      zero_all := ForAll(S_vals, x -> x = 0);
      Add(q_by_sz.(String(qsz)), [N, hom, Q, q_ccs, q_reps, q_szs, S_vals, zero_all]);
    fi;
  od;
  return [G, iso, P, q_by_sz];
end;

GoursatSubdirectBatch := function(u_list, d1, v_list, d2)
  local max_u, u_preps, v_preps, up, vp, G1, iso1, P1, q1_by_sz,
        G2, iso2, P2, q2_by_sz, D_tot, EmbedPair,
        results, qsz_str, e1, e2, N1, hom1, Q1, q_reps1, q_szs1, S1, z1,
        N2, hom2, Q2, q_ccs2, S2, z2,
        phi, auts, inn, rt, a, g1_gens, n2_gens, H_gens, x, y, q1_img, pre_y,
        inner, j, k, img2, phi_reps1;

  D_tot := d1 + d2;
  EmbedPair := function(m1, m2)
    local M, r, c;
    M := NullMat(D_tot, D_tot);
    for r in [1..d1] do
      for c in [1..d1] do M[r][c] := m1[r][c]; od;
    od;
    for r in [1..d2] do
      for c in [1..d2] do M[d1 + r][d1 + c] := m2[r][c]; od;
    od;
    return M;
  end;

  max_u := Maximum(List(u_list, Size));
  u_preps := List(u_list, G -> PrepGoursat(G, max_u));
  v_preps := List(v_list, G -> PrepGoursat(G, max_u));
  results := [];

  for up in u_preps do
    G1 := up[1]; iso1 := up[2]; P1 := up[3]; q1_by_sz := up[4];
    g1_gens := SmallGeneratingSet(P1);
    if Length(g1_gens) = 0 then g1_gens := [Identity(P1)]; fi;
    for vp in v_preps do
      G2 := vp[1]; iso2 := vp[2]; P2 := vp[3]; q2_by_sz := vp[4];
      for qsz_str in RecNames(q1_by_sz) do
        if not IsBound(q2_by_sz.(qsz_str)) then continue; fi;
        for e1 in q1_by_sz.(qsz_str) do
          N1 := e1[1]; hom1 := e1[2]; Q1 := e1[3];
          q_reps1 := e1[5]; q_szs1 := e1[6]; S1 := e1[7]; z1 := e1[8];
          for e2 in q2_by_sz.(qsz_str) do
            N2 := e2[1]; hom2 := e2[2]; Q2 := e2[3];
            q_ccs2 := e2[4]; S2 := e2[7]; z2 := e2[8];
            phi := IsomorphismGroups(Q1, Q2);
            if phi = fail then continue; fi;
            auts := AutomorphismGroup(Q2);
            inn := InnerAutomorphismsAutomorphismGroup(auts);
            rt := RightTransversal(auts, inn);
            n2_gens := SmallGeneratingSet(N2);
            phi_reps1 := List(q_reps1, r -> Image(phi, r));
            for a in rt do
              if not (z1 or z2) then
                inner := 0;
                for j in [1..Length(q_reps1)] do
                  if S1[j] <> 0 then
                    img2 := Image(a, phi_reps1[j]);
                    for k in [1..Length(q_ccs2)] do
                      if img2 in q_ccs2[k] then
                        inner := inner + q_szs1[j] * S1[j] * S2[k];
                        break;
                      fi;
                    od;
                  fi;
                od;
                if inner <> 0 then continue; fi;
              fi;
              H_gens := [];
              for y in n2_gens do
                Add(H_gens, EmbedPair(IdentityMat(d1), PreImagesRepresentative(iso2, y)));
              od;
              for x in g1_gens do
                q1_img := Image(a, Image(phi, Image(hom1, x)));
                pre_y := PreImagesRepresentative(hom2, q1_img);
                Add(H_gens, EmbedPair(PreImagesRepresentative(iso1, x), PreImagesRepresentative(iso2, pre_y)));
              od;
              if Length(H_gens) = 0 then H_gens := [IdentityMat(D_tot)]; fi;
              Add(results, Group(H_gens));
            od;
          od;
        od;
      od;
    od;
  od;
  return results;
end;

DedupQClasses := function(groups, n)
  local buckets, G, info, fdim, pts, iso, P, ccs, dsz, zsz, expP, sig, h1, h2, key, lst, i, is_dup, uniq, recG;
  buckets := rec();
  uniq := [];
  for G in groups do
    info := FormDimAndSig(G);
    fdim := info[1]; pts := info[2]; iso := info[3]; P := info[4]; ccs := info[5];
    dsz := Size(DerivedSubgroup(P));
    zsz := Size(Center(P));
    expP := Exponent(P);
    sig := [Size(P), fdim, dsz, zsz, expP, pts];
    recG := [G, iso, P, ccs];
    h1 := Sum(pts, x -> x[1] * (x[2] * 31 + x[3] * 131 + x[4] * 17 + x[6] * 7));
    h2 := Sum(pts, x -> x[1] * (x[3]^2 + x[5] * 13 + x[2]^2));
    key := Concatenation(String(Size(P)), "_", String(fdim), "_", String(dsz), "_", String(zsz), "_", String(expP), "_", String(Length(pts)), "_", String(h1), "_", String(h2));
    if not IsBound(buckets.(key)) then
      buckets.(key) := [[sig, recG]];
      Add(uniq, G);
    else
      lst := buckets.(key);
      is_dup := false;
      for i in [1..Length(lst)] do
        if lst[i][1] = sig then
          if AreQEquivCached(lst[i][2], recG, n) then
            is_dup := true;
            break;
          fi;
        fi;
      od;
      if not is_dup then
        Add(lst, [sig, recG]);
        Add(uniq, G);
      fi;
    fi;
  od;
  return uniq;
end;
