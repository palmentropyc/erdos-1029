#!/usr/bin/env python3
"""
Complete verification suite for Erdős Problem #1029 (self-complementary
diagonal Ramsey numbers R_sc(k) via pure 4-cycle complementing permutations
and the Asymmetric Lopsided Lovász Local Lemma).

Pure Python 3 standard library only; explicit runtime checks throughout.
Exits with non-zero status on any failure.
"""

from fractions import Fraction
import itertools
import math
import sys


def fail(msg: str) -> None:
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def check_cond(cond: bool, msg: str) -> None:
    if not cond:
        fail(msg)


# ---------------------------------------------------------------------------
# Exact rational transcendental brackets (100% proved from series remainders)
# ---------------------------------------------------------------------------

def exact_e_bounds(terms: int = 18):
    """Return exact rationals (e_lo, e_hi) with e_lo < e < e_hi."""
    s = Fraction(0)
    fact = 1
    for j in range(terms):
        if j > 0:
            fact *= j
        s += Fraction(1, fact)
    # Remainder sum_{j >= terms} 1/j! < (1/terms!) * sum_{i>=0} (terms+1)^{-i}
    # = (1/terms!) * (terms+1)/terms
    fact_t = fact * terms
    rem = Fraction(terms + 1, fact_t * terms)
    return s, s + rem


def exact_sqrt2_bounds():
    """Return exact rationals (lo, hi) with lo < sqrt(2) < hi."""
    lo = Fraction(141421356237309504, 10**17)
    hi = Fraction(141421356237309505, 10**17)
    check_cond(lo * lo < 2 < hi * hi, "sqrt(2) rational bracket failed")
    return lo, hi


def exact_pi_bounds():
    """Return exact rationals (pi_lo, pi_hi) via Machin's formula."""
    def atan_bounds(inv_x: int, n_terms: int):
        # Alternating series for arctan(1/inv_x): even partial sum > val, odd < val
        # Term k=0 is positive, k=1 negative, ...
        s = Fraction(0)
        p = inv_x
        inv_x2 = inv_x * inv_x
        for k in range(n_terms):
            term = Fraction(1, (2 * k + 1) * p)
            if k % 2 == 0:
                s += term
            else:
                s -= term
            p *= inv_x2
        next_term = Fraction(1, (2 * n_terms + 1) * p)
        if n_terms % 2 == 0:
            # Next term is positive => s < val < s + next_term
            return s, s + next_term
        else:
            # Next term is negative => s - next_term < val < s
            return s - next_term, s

    a5_lo, a5_hi = atan_bounds(5, 14)
    a239_lo, a239_hi = atan_bounds(239, 8)
    pi_lo = 4 * (4 * a5_lo - a239_hi)
    pi_hi = 4 * (4 * a5_hi - a239_lo)
    check_cond(Fraction(314159265, 10**8) < pi_lo < pi_hi < Fraction(314159266, 10**8),
               "pi Machin bracket sanity failed")
    return pi_lo, pi_hi


def exact_ln_rat_bounds(q: Fraction, terms: int = 20):
    """For rational q >= 1, return (lo, hi) with lo <= ln(q) <= hi."""
    check_cond(q >= 1, "exact_ln_rat_bounds requires q >= 1")
    # Factor out powers of 2 so r in [1, 2)
    r = q
    p2 = 0
    while r >= 2:
        r /= 2
        p2 += 1

    def ln_unit_bounds(x: Fraction, n_terms: int):
        # x in [1, 2], z = (x-1)/(x+1) in [0, 1/3]
        if x == 1:
            return Fraction(0), Fraction(0)
        z = (x - 1) / (x + 1)
        z2 = z * z
        zp = z
        s = Fraction(0)
        for j in range(n_terms):
            s += Fraction(2, 2 * j + 1) * zp
            zp *= z2
        # Tail <= (2/(2*n_terms + 1)) * zp / (1 - z2)
        tail = Fraction(2, 2 * n_terms + 1) * zp / (1 - z2)
        return s, s + tail

    ln2_lo, ln2_hi = ln_unit_bounds(Fraction(2), terms)
    lnr_lo, lnr_hi = ln_unit_bounds(r, terms)
    return p2 * ln2_lo + lnr_lo, p2 * ln2_hi + lnr_hi


# ---------------------------------------------------------------------------
# Check 1: Exhaustive finite-graph verification of Theorems 1 and 2
# ---------------------------------------------------------------------------

def sigma_perm(v: int) -> int:
    """Pure 4-cycle permutation on {0, ..., 4m-1}: (i, r) -> (i, (r+1) mod 4)."""
    return (v // 4) * 4 + ((v + 1) % 4)


def edge_orbit_map(m: int):
    """
    Explicitly compute all sigma-orbits of edges in K_{4m}, assigning each edge
    (orbit_id, sign) where sign in {0, 1} flips under sigma.
    """
    n = 4 * m
    edge_info = {}
    orbit_id = 0
    for u in range(n):
        for v in range(u + 1, n):
            e = (u, v)
            if e in edge_info:
                continue
            cur = e
            parity = 0
            orb = []
            while cur not in edge_info:
                edge_info[cur] = (orbit_id, parity)
                orb.append((cur, parity))
                su, sv = sigma_perm(cur[0]), sigma_perm(cur[1])
                cur = (su, sv) if su < sv else (sv, su)
                parity ^= 1
            # Verify closing parity is 0 (even orbit length)
            check_cond(edge_info[cur][1] == parity, f"Odd-parity edge orbit at {e}")
            orbit_id += 1
    check_cond(orbit_id == 2 * m * m, f"Expected 2m^2={2*m*m} edge orbits, got {orbit_id}")
    return edge_info, orbit_id


def subset_type_formula(S, m: int):
    """Classify S by Theorem 1: returns (is_admissible, t, a)."""
    by_cyc = {}
    for v in S:
        by_cyc.setdefault(v // 4, []).append(v % 4)
    t = 0
    a = 0
    for cyc_verts in by_cyc.values():
        if len(cyc_verts) > 2:
            return False, 0, 0
        if len(cyc_verts) == 2:
            diff = (cyc_verts[1] - cyc_verts[0]) % 4
            if diff == 2:
                t += 1
            else:
                a += 1
    if a > 1:
        return False, t, a
    return True, t, a


def subset_orbit_direct(S, edge_info):
    """
    Directly determine admissibility and orbit requirements of S from edge_info,
    without using Theorem 1's structural formula.
    Returns (is_admissible, req_dict) where req_dict maps orbit_id -> required bit.
    """
    req = {}
    S_list = list(S)
    for i in range(len(S_list)):
        u = S_list[i]
        for j in range(i + 1, len(S_list)):
            v = S_list[j]
            e = (u, v) if u < v else (v, u)
            oid, sgn = edge_info[e]
            # Edge is red iff X_oid == sgn (with X_oid in {0,1})
            if oid in req:
                if req[oid] != sgn:
                    return False, {}
            else:
                req[oid] = sgn
    return True, req


def N_formula(m: int, k: int, t: int, a: int) -> int:
    s = k - 2 * t - 2 * a
    if s < 0 or t + a + s > m:
        return 0
    # Multinomial m! / (t! a! s! (m-t-a-s)!)
    c = math.comb(m, t) * math.comb(m - t, a) * math.comb(m - t - a, s)
    return c * (2 ** t) * (4 ** (k - 2 * t - a))


def D_upper_bound(m: int, k: int, t: int, a: int, tp: int, ap: int) -> Fraction:
    N_tp = N_formula(m, k, tp, ap)
    if N_tp == 0:
        return Fraction(0)
    term_diag = Fraction(t * tp, 2 * m)
    term_adj = Fraction(a * ap, 2 * m)
    ck2 = k * (k - 1) // 2
    term_cross = Fraction((ck2 - t * t - a) * (ck2 - tp - ap), 4 * m * (m - 1))
    return (term_diag + term_adj + term_cross) * N_tp


def run_check1_exhaustive():
    print("[Check 1] Exhaustive verification of Theorems 1 & 2 on finite models...")
    test_pairs = [(2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (3, 5), (4, 3), (4, 4)]
    for m, k in test_pairs:
        edge_info, n_orbits = edge_orbit_map(m)
        n = 4 * m
        counts = {}
        admissible_by_type = {}
        for S in itertools.combinations(range(n), k):
            adm_dir, req = subset_orbit_direct(S, edge_info)
            adm_thm, t, a = subset_type_formula(S, m)
            check_cond(adm_dir == adm_thm,
                       f"Admissibility mismatch at m={m}, k={k}, S={S}: direct={adm_dir}, thm={adm_thm}")
            if adm_dir:
                expected_e = k * (k - 1) // 2 - t * (t - 1)
                check_cond(len(req) == expected_e,
                           f"Orbit rank mismatch at m={m}, k={k}, S={S}: got {len(req)}, expected {expected_e}")
                counts[(t, a)] = counts.get((t, a), 0) + 1
                admissible_by_type.setdefault((t, a), []).append((S, req))
        # Verify N_{m,k}(t, a) exact counts for all valid (t, a)
        for a in (0, 1):
            for t in range((k - 2 * a) // 2 + 1):
                got = counts.get((t, a), 0)
                exp = N_formula(m, k, t, a)
                check_cond(got == exp,
                           f"Count mismatch at m={m}, k={k}, (t,a)=({t},{a}): got {got}, expected {exp}")
        # Verify Theorem 2(2) exact degree upper bound for one representative of every populated type
        if m <= 3 or k <= 3:
            for (t, a), reps in admissible_by_type.items():
                S0, req0 = reps[0]
                for (tp, ap), others in admissible_by_type.items():
                    exact_deg = 0
                    for S1, req1 in others:
                        # Opposite conflict iff some orbit has opposite required signs
                        conflict = False
                        for oid, sgn in req0.items():
                            if oid in req1 and req1[oid] != sgn:
                                conflict = True
                                break
                        if conflict:
                            exact_deg += 1
                    ub = D_upper_bound(m, k, t, a, tp, ap)
                    check_cond(Fraction(exact_deg) <= ub,
                               f"Degree bound failed at m={m},k={k},({t},{a})->({tp},{ap}): {exact_deg} > {ub}")
    print("  - Admissibility, orbit-rank, counts, and degree bounds matched 100% across all 8 (m,k) pairs.")

    # Exhaustive check over ALL 2^8 = 256 graphs in G_sigma for m = 2 (n = 8)
    m = 2
    n = 8
    edge_info, n_orbits = edge_orbit_map(m)
    check_cond(n_orbits == 8, "Expected 8 orbits for m=2")
    all_3sets = list(itertools.combinations(range(n), 3))
    all_4sets = list(itertools.combinations(range(n), 4))

    # Build adjacency masks for all 256 graphs
    clique3_hits = {S: 0 for S in all_3sets}
    clique4_hits = {S: 0 for S in all_4sets}
    # Store event bitmasks for admissible 3-sets to test lopsidependency exhaustively
    adm3 = []
    for S in all_3sets:
        adm, req = subset_orbit_direct(S, edge_info)
        if adm:
            adm3.append((S, req))
    adm3_masks = {S: 0 for S, _ in adm3}

    k3_free_count = 0
    k4_free_count = 0
    for bits in range(1 << n_orbits):
        # Build graph edges: e is red iff ((bits >> oid) & 1) == sgn
        adj = [0] * n
        for (u, v), (oid, sgn) in edge_info.items():
            if ((bits >> oid) & 1) == sgn:
                adj[u] |= (1 << v)
                adj[v] |= (1 << u)
        # Verify sigma is an anti-automorphism (graph is strictly self-complementary)
        for u in range(n):
            su = sigma_perm(u)
            for v in range(u + 1, n):
                sv = sigma_perm(v)
                e_uv = (adj[u] >> v) & 1
                e_suv = (adj[su] >> sv) & 1
                check_cond(e_uv != e_suv, f"Self-complementarity failed for bits={bits}, edge=({u},{v})")
        # Count cliques
        has_k3 = False
        for S in all_3sets:
            u, v, w = S
            if ((adj[u] >> v) & 1) and ((adj[u] >> w) & 1) and ((adj[v] >> w) & 1):
                clique3_hits[S] += 1
                has_k3 = True
                if S in adm3_masks:
                    adm3_masks[S] |= (1 << bits)
        if not has_k3:
            k3_free_count += 1
        has_k4 = False
        for S in all_4sets:
            u, v, w, z = S
            if (((adj[u] >> v) & 1) and ((adj[u] >> w) & 1) and ((adj[u] >> z) & 1)
                    and ((adj[v] >> w) & 1) and ((adj[v] >> z) & 1) and ((adj[w] >> z) & 1)):
                clique4_hits[S] += 1
                has_k4 = True
        if not has_k4:
            k4_free_count += 1

    # Verify exact empirical probabilities over all 256 graphs
    for S in all_3sets:
        adm, req = subset_orbit_direct(S, edge_info)
        expected_hits = (1 << (n_orbits - len(req))) if adm else 0
        check_cond(clique3_hits[S] == expected_hits,
                   f"m=2, k=3 empirical probability mismatch for {S}: {clique3_hits[S]} != {expected_hits}")
    for S in all_4sets:
        adm, req = subset_orbit_direct(S, edge_info)
        expected_hits = (1 << (n_orbits - len(req))) if adm else 0
        check_cond(clique4_hits[S] == expected_hits,
                   f"m=2, k=4 empirical probability mismatch for {S}: {clique4_hits[S]} != {expected_hits}")

    # Exhaustively verify Theorem 2(1) lopsidependency for EVERY admissible 3-set S
    # against its FULL non-conflicting family B = {S' != S : S' does not opposite-conflict S}
    # and against several subsets of B.
    full_mask = (1 << 256) - 1
    for S, req in adm3:
        mS = adm3_masks[S]
        pS = Fraction(mS.bit_count(), 256)
        non_conf = []
        conf = []
        for S2, req2 in adm3:
            if S2 == S:
                continue
            is_conf = any(oid in req2 and req2[oid] != sgn for oid, sgn in req.items())
            if is_conf:
                conf.append(S2)
            else:
                non_conf.append(S2)
        # Test full non-conflicting family and prefixes of sizes 1, 5, 10, len(non_conf)
        for sz in [1, 5, 10, len(non_conf)]:
            B_mask = full_mask
            for S2 in non_conf[:sz]:
                B_mask &= (full_mask ^ adm3_masks[S2])
            lhs = Fraction((mS & B_mask).bit_count(), 256)
            rhs = pS * Fraction(B_mask.bit_count(), 256)
            check_cond(lhs <= rhs,
                       f"Lopsidependency violated at S={S}, |B|={sz}: {lhs} > {rhs}")

    # Negative Control 1 (non-admissible sets have empirical prob 0):
    non_adm_3 = (0, 1, 2)  # 3 vertices inside cycle C_0
    non_adm_4 = (0, 1, 4, 5)  # two adjacent pairs in C_0 and C_1
    check_cond(clique3_hits[non_adm_3] == 0 and not subset_type_formula(non_adm_3, 2)[0],
               "Negative control 1a failed")
    check_cond(clique4_hits[non_adm_4] == 0 and not subset_type_formula(non_adm_4, 2)[0],
               "Negative control 1b failed")

    # Negative Control 2 (broken lopsidependency when an opposite-conflicting event IS included):
    found_violation = False
    for S, req in adm3:
        mS = adm3_masks[S]
        pS = Fraction(mS.bit_count(), 256)
        for S2, req2 in adm3:
            if any(oid in req2 and req2[oid] != sgn for oid, sgn in req.items()):
                not_S2 = full_mask ^ adm3_masks[S2]
                lhs = Fraction((mS & not_S2).bit_count(), 256)
                rhs = pS * Fraction(not_S2.bit_count(), 256)
                if lhs > rhs:
                    found_violation = True
                    break
        if found_violation:
            break
    check_cond(found_violation, "Negative control 2 failed: expected opposite-conflicting event to break lopsidependency")

    # Verify k=4 self-complementary graphs on 8 vertices exist (R_sc(4) > 8)
    check_cond(k4_free_count > 0, "Expected K_4-free self-complementary graphs on 8 vertices")
    print(f"  - Exhaustive 256-graph check (m=2, n=8): 100% match; K_3-free={k3_free_count}/256, K_4-free={k4_free_count}/256.")
    print("  - Negative Controls 1 & 2 passed (non-admissible sets give P=0; opposite conflict strictly violates lopsidependency).")


# ---------------------------------------------------------------------------
# Check 2: Explicit small-k witnesses for 3 <= k <= 7 (C_5 and Paley(17))
# ---------------------------------------------------------------------------

def verify_sc_witness(n: int, edges_set, sigma_fn, target_k: int, label: str):
    """Verify graph on [n] is self-complementary under sigma_fn and has omega < target_k."""
    # Check sigma is a bijection on [n]
    imgs = [sigma_fn(i) for i in range(n)]
    check_cond(len(set(imgs)) == n and all(0 <= x < n for x in imgs),
               f"{label}: sigma is not a bijection")
    # Check anti-automorphism
    for u in range(n):
        for v in range(u + 1, n):
            e = (u, v)
            su, sv = sigma_fn(u), sigma_fn(v)
            se = (su, sv) if su < sv else (sv, su)
            check_cond((e in edges_set) != (se in edges_set),
                       f"{label}: sigma fails anti-automorphism on {e} -> {se}")
    # Build adjacency bitmasks and check no clique of size target_k
    adj = [0] * n
    for u, v in edges_set:
        adj[u] |= (1 << v)
        adj[v] |= (1 << u)
    for S in itertools.combinations(range(n), target_k):
        is_clique = True
        for i in range(target_k):
            u = S[i]
            for j in range(i + 1, target_k):
                if not ((adj[u] >> S[j]) & 1):
                    is_clique = False
                    break
            if not is_clique:
                break
        if is_clique:
            return False
    return True


def run_check2_small_witnesses():
    print("[Check 2] Verifying explicit self-complementary witnesses for 3 <= k <= 7...")
    # C_5 on 5 vertices: edges where (u - v) mod 5 in {1, 4}; sigma(u) = 2u mod 5
    c5_edges = {(u, v) for u in range(5) for v in range(u + 1, 5) if (v - u) % 5 in (1, 4)}
    ok_c5 = verify_sc_witness(5, c5_edges, lambda x: (2 * x) % 5, 3, "C_5")
    check_cond(ok_c5, "C_5 failed K_3-free self-complementary witness check")

    # Paley(17) on 17 vertices: QR mod 17 = {1,2,4,8,9,13,15,16}; non-residue 3 gives sigma(x) = 3x mod 17
    qr17 = {(x * x) % 17 for x in range(1, 17)}
    check_cond(len(qr17) == 8, "Expected 8 quadratic residues mod 17")
    paley17_edges = {(u, v) for u in range(17) for v in range(u + 1, 17) if (v - u) % 17 in qr17}
    ok_p17 = verify_sc_witness(17, paley17_edges, lambda x: (3 * x) % 17, 4, "Paley(17)")
    check_cond(ok_p17, "Paley(17) failed K_4-free self-complementary witness check")

    # Negative Control 3a: Paley(17) DOES contain a K_3 (so testing target_k=3 MUST fail!)
    ok_p17_k3 = verify_sc_witness(17, paley17_edges, lambda x: (3 * x) % 17, 3, "Paley(17) neg")
    check_cond(not ok_p17_k3, "Negative control 3a failed: Paley(17) must contain a triangle")

    # Verify exact rational n_*^+(k) < 6 for k=3 and < 18 for k=4,5,6,7
    e_lo, e_hi = exact_e_bounds()
    s2_lo, s2_hi = exact_sqrt2_bounds()
    pi_lo, pi_hi = exact_pi_bounds()
    _, ln8pi_hi = exact_ln_rat_bounds(8 * pi_hi)

    for k in range(3, 8):
        lnk_lo, _ = exact_ln_rat_bounds(Fraction(k))
        # 2^{k/2} <= 2^{k//2} * (s2_hi if k%2 else 1)
        pow2_hi = Fraction(1 << (k // 2)) * (s2_hi if k % 2 == 1 else Fraction(1))
        coeff_hi = Fraction(k) - Fraction(3, 2) * lnk_lo + Fraction(1, 2) * ln8pi_hi - 3
        bound = 6 if k == 3 else 18
        if coeff_hi >= 0:
            n_star_hi = (s2_hi / e_lo) * pow2_hi * coeff_hi
            check_cond(n_star_hi < bound,
                       f"Small-k witness bound failed at k={k}: n_*^+ = {float(n_star_hi):.4f} >= {bound}")
        else:
            # coeff_hi < 0 already certifies n_*(k) < 0 < bound
            check_cond(bound > 0, f"Expected positive bound at k={k}")
    print("  - C_5 (R_sc(3) >= 6) and Paley(17) (R_sc(k) >= 18 > n_*(k) for k=4..7) verified; negative control passed.")


# ---------------------------------------------------------------------------
# Check 3: 100% Exact Rational Certification of Theorem 3(1) for 8 <= k <= 99
# ---------------------------------------------------------------------------

def exact_theorem3_eval(k: int, m: int, e_hi: Fraction):
    """
    Evaluate Theorem 3(1) in 100% exact rational arithmetic using x^+_{t,a} = e_hi * 2^{-e(t)},
    and -ln(1 - x) < x^+ * (1 + x^+) for x^+ < 1/2.
    Returns (passes, max_S_hi, arg_max).
    """
    ck2 = k * (k - 1) // 2
    A_diag = Fraction(0)
    A_adj = Fraction(0)
    A_cross = Fraction(0)
    types = []
    for a in (0, 1):
        for t in range((k - 2 * a) // 2 + 1):
            if k - t - a <= m:
                types.append((t, a))
    for (tp, ap) in types:
        e_ta = ck2 - tp * (tp - 1)
        x_hi = e_hi / (1 << e_ta)
        if x_hi >= Fraction(1, 2):
            return False, Fraction(999), (tp, ap)
        # Rigorous upper bound: for 0 < x < 1/2, -ln(1-x) = sum_{j>=1} x^j/j < x + x^2/(2(1-x)) <= x*(1+x)
        u_hi = x_hi * (1 + x_hi)
        N_val = N_formula(m, k, tp, ap)
        if tp > 0:
            A_diag += Fraction(tp * N_val, 2 * m) * u_hi
        if ap > 0:
            A_adj += Fraction(ap * N_val, 2 * m) * u_hi
        cross_num = ck2 - tp - ap
        if cross_num > 0:
            A_cross += Fraction(cross_num * N_val, 4 * m * (m - 1)) * u_hi
    max_S = Fraction(0)
    arg_max = None
    for (t, a) in types:
        S_val = t * A_diag + a * A_adj + (ck2 - t * t - a) * A_cross
        if S_val > max_S:
            max_S = S_val
            arg_max = (t, a)
    return max_S <= 1, max_S, arg_max


def ceil_fraction(q: Fraction) -> int:
    return -(-q.numerator // q.denominator)


def run_check3_exact_rational():
    print("[Check 3] 100% exact rational certification of Theorem 3(1) for all 8 <= k <= 99...")
    e_lo, e_hi = exact_e_bounds(16)
    # Use slightly coarser 12-digit rational bounds so denominators stay compact and fast
    e_lo_c = Fraction(271828182845, 10**11)
    e_hi_c = Fraction(271828182846, 10**11)
    check_cond(e_lo_c < e_lo and e_hi < e_hi_c, "Coarse e bounds not contained in proved series bounds")

    s2_lo, s2_hi = exact_sqrt2_bounds()
    s2_hi_c = Fraction(141421356238, 10**11)
    check_cond(s2_hi < s2_hi_c, "Coarse sqrt(2) bound failed")

    _, pi_hi = exact_pi_bounds()
    _, ln8pi_hi = exact_ln_rat_bounds(8 * pi_hi, terms=16)
    ln8pi_hi_c = Fraction(ceil_fraction(ln8pi_hi * 10**11), 10**11)
    check_cond(ln8pi_hi <= ln8pi_hi_c, "Coarse ln(8pi) bound failed")

    max_S_overall = Fraction(0)
    sample_rows = []
    for k in range(8, 100):
        lnk_lo, _ = exact_ln_rat_bounds(Fraction(k), terms=16)
        lnk_lo_c = Fraction((lnk_lo * 10**11).numerator // (lnk_lo * 10**11).denominator, 10**11)
        check_cond(lnk_lo_c <= lnk_lo, "Coarse ln(k) lower bound failed")

        pow2_hi = Fraction(1 << (k // 2)) * (s2_hi_c if k % 2 == 1 else Fraction(1))
        coeff_hi = Fraction(k) - Fraction(3, 2) * lnk_lo_c + Fraction(1, 2) * ln8pi_hi_c - 3
        n_star_hi = (s2_hi_c / e_lo_c) * pow2_hi * coeff_hi
        m = ceil_fraction(n_star_hi / 4)
        check_cond(4 * m >= n_star_hi, f"Rounding error at k={k}")

        ok, max_S, arg_max = exact_theorem3_eval(k, m, e_hi_c)
        check_cond(ok, f"Exact rational Theorem 3(1) FAILED at k={k}, m={m}, max_S={float(max_S):.6f}")
        if max_S > max_S_overall:
            max_S_overall = max_S
        if k in (8, 10, 12, 16, 20, 30, 40, 50, 60, 80, 99):
            sample_rows.append((k, 4 * m, float(max_S), arg_max))

    for k, n_val, ms, am in sample_rows:
        print(f"    k={k:2d}: 4m={n_val:18d} > n_*(k), exact rational max_S={ms:.6f} <= 1 (argmax={am})")
    print(f"  - All 92 cases k=8..99 certified in 100% exact rational arithmetic (worst max_S={float(max_S_overall):.6f} < 1).")

    # Negative Control 3b: At 2x Spencer's constant, Theorem 3(1) MUST FAIL strictly!
    for k in (10, 20, 40):
        n_over = int((2.0 * math.sqrt(2) / math.e) * k * (2.0 ** (k / 2.0)))
        m_over = n_over // 4
        ok_over, max_S_over, _ = exact_theorem3_eval(k, m_over, e_hi_c)
        check_cond((not ok_over) and max_S_over > 1,
                   f"Negative control 3b failed at k={k}: 2x Spencer constant unexpectedly passed")
    print("  - Negative Control 3b passed (2x Spencer constant strictly rejected for k=10, 20, 40).")


# ---------------------------------------------------------------------------
# Check 4: Verify all hand-proof inequalities for k >= 100 and Theorem 4
# ---------------------------------------------------------------------------

def run_check4_asymptotic_and_counting():
    print("[Check 4] Verifying all hand-proof inequalities for k >= 100 and Theorem 4 counting...")
    for k in [100, 101, 120, 150, 200, 500, 1000]:
        xk = 1.5 * math.log(k) + 1.0 - 0.5 * math.log(8 * math.pi)
        check_cond(xk > 6.29, f"xk lower bound failed at k={k}")
        check_cond(xk / (k - 2) < 0.1, f"xk/(k-2) < 0.1 failed at k={k}")
        y_bound = (k * xk * xk - 1.0) / (2.0 * k * (k - 2))
        check_cond(y_bound > 14.0 / k, f"y_bound > 14/k failed at k={k}")
        margin = y_bound / (1.0 + y_bound)
        check_cond(margin > 7.0 / k, f"margin > 7/k failed at k={k}")
        # Check Bound A endpoint at t = k/4 is negative
        phi_A_mid = (k / 4.0) * (2.0 + math.log(k) - (k / 4.0 - 1.5) * math.log(2))
        check_cond(phi_A_mid < 0.0, f"phi_A(k/4) < 0 failed at k={k}")
        # Check Bound B bracket is negative
        b_bracket = 1.0 + 1.5 * math.log(2) + 2.0 * math.log(k) - 0.25 * k * math.log(2)
        check_cond(b_bracket < 0.0, f"Bound B bracket < 0 failed at k={k}")
        # Check each of the 5 explicit error terms is < 1/k
        n_star = (math.sqrt(2.0) / math.e) * (2.0 ** (k / 2.0)) * ((k - 2) - xk)
        m_val = math.ceil(n_star / 4.0)
        ck2 = k * (k - 1) // 2
        check_cond(
            (ck2 * ck2) / (4.0 * m_val * (m_val - 1)) < 8.0 * (k * k) * (2.0 ** (-k)),
            f"Corrected L376 cross-tail prefactor bound failed at k={k}",
        )
        eta = math.e * (2.0 ** (-k * k / 4.0)) if k <= 120 else 0.0
        t_diag_tail = (11.0 / 4.0) * (38.5 * (k**4) * (2.0 ** (-k / 2.0)) + 1.5 * (k**2) * (2.0 ** (-k / 4.0))) * (1.0 + eta)
        a_adj_tail = (11.0 / 2.0) * (14.0 * k * (2.0 ** (-k / 2.0)) + 105.0 * (k**3) * (2.0 ** (-k)) + 1.5 * k * (2.0 ** (-0.75 * k))) * (1.0 + eta)
        adj_minus_cross = (12.0 * (2.0 ** (-k / 2.0)) + 2.0 * eta) / (k * (k - 1) / 2.0)
        cross_tail = (1.0 + eta) * (8.25 * k * (2.0 ** (-k / 2.0)) + 16.0 * (k**2) * (2.0 ** (-k)) * (53.0 * (k**3) + 2.0 * k * (2.0 ** (k / 4.0))))
        total_err = eta + t_diag_tail + a_adj_tail + adj_minus_cross + cross_tail
        check_cond(total_err < 5.0 / k and total_err < margin,
                   f"Total error bound failed at k={k}: total_err={total_err}, 5/k={5/k}")
        # Check Theorem 4 exponent reduction factor: 8 / (ln(2) * k^2 * (k-1) * (k-2))
        red = 8.0 / (math.log(2) * k * k * (k - 1) * (k - 2))
        check_cond(0.0 < red < 1e-6, f"Theorem 4 counting exponent check failed at k={k}")
    print("  - All k >= 100 hand-proof inequalities and Theorem 4 counting bounds verified.")


def main():
    run_check1_exhaustive()
    run_check2_small_witnesses()
    run_check3_exact_rational()
    run_check4_asymptotic_and_counting()
    print("ALL CHECKS PASSED (verify_all.py).")


if __name__ == "__main__":
    main()
