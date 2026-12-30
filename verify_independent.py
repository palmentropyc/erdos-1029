#!/usr/bin/env python3
"""
Independent verification suite for Erdős Problem #1029 (self-complementary
diagonal Ramsey numbers R_sc(k)).

Imports nothing from verify_all.py. Uses raw adjacency matrices, log-space
evaluation, seeded constructive search on n=20, and independent positive
and negative controls. Pure Python 3 standard library only; explicit runtime checks throughout.
"""

import itertools
import math
import random
import sys


def abort(msg: str) -> None:
    print(f"INDEPENDENT CHECK FAILED: {msg}", file=sys.stderr)
    sys.exit(1)


def require(cond: bool, msg: str) -> None:
    if not cond:
        abort(msg)


# ---------------------------------------------------------------------------
# Part 1: Raw adjacency-matrix verification on m=2 (n=8) and m=3 (n=12)
# ---------------------------------------------------------------------------

def build_sigma_table(m: int):
    n = 4 * m
    return [(v & ~3) | ((v + 1) & 3) for v in range(n)]


def sample_sc_matrix(m: int, bit_fn):
    """
    Construct an n x n adjacency matrix (0/1) directly from a bit function
    defined on canonical orbit representatives, then verify sigma(A) = J - I - A.
    """
    n = 4 * m
    sig = build_sigma_table(m)
    A = [[-1] * n for _ in range(n)]
    for i in range(n):
        A[i][i] = 0
    orb_idx = 0
    for u in range(n):
        for v in range(u + 1, n):
            if A[u][v] != -1:
                continue
            val = bit_fn(orb_idx)
            cu, cv = u, v
            cur_val = val
            while A[cu][cv] == -1:
                A[cu][cv] = cur_val
                A[cv][cu] = cur_val
                cu, cv = sig[cu], sig[cv]
                cur_val ^= 1
            require(A[cu][cv] == cur_val, f"Parity inconsistency in orbit at ({u},{v})")
            orb_idx += 1
    # Verify A[sig[u]][sig[v]] == 1 - A[u][v] for all u != v
    for u in range(n):
        for v in range(u + 1, n):
            require(A[u][v] + A[sig[u]][sig[v]] == 1,
                    f"Matrix not self-complementary at ({u},{v})")
    return A, orb_idx


def check_raw_matrix_enumeration():
    print("[Independent 1] Raw adjacency-matrix verification (m=2, m=3) and wrong-formula negative control...")
    # Check orbit counts for m = 2 and m = 3
    for m in (2, 3):
        _, n_orb = sample_sc_matrix(m, lambda idx: 0)
        require(n_orb == 2 * m * m, f"Expected 2m^2={2*m*m} orbits for m={m}, got {n_orb}")

    # Exhaustive check of all 256 adjacency matrices for m=2 (n=8)
    n = 8
    cliques_k3 = {}
    cliques_k4 = {}
    for S in itertools.combinations(range(n), 3):
        cliques_k3[S] = 0
    for S in itertools.combinations(range(n), 4):
        cliques_k4[S] = 0

    for mask in range(256):
        A, _ = sample_sc_matrix(2, lambda idx, msk=mask: (msk >> idx) & 1)
        for S in cliques_k3:
            if A[S[0]][S[1]] and A[S[0]][S[2]] and A[S[1]][S[2]]:
                cliques_k3[S] += 1
        for S in cliques_k4:
            ok = True
            for i in range(4):
                for j in range(i + 1, 4):
                    if not A[S[i]][S[j]]:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                cliques_k4[S] += 1

    # Compare empirical probabilities against Theorem 1 formula independently
    for k, table in ((3, cliques_k3), (4, cliques_k4)):
        for S, hits in table.items():
            # Classify S by 4-cycle occupancy
            occ = {}
            for v in S:
                occ.setdefault(v // 4, []).append(v % 4)
            too_many = any(len(xs) > 2 for xs in occ.values())
            diag = sum(1 for xs in occ.values() if len(xs) == 2 and (xs[1] - xs[0]) % 4 == 2)
            adj_p = sum(1 for xs in occ.values() if len(xs) == 2 and (xs[1] - xs[0]) % 4 != 2)
            admissible = (not too_many) and (adj_p <= 1)
            if not admissible:
                require(hits == 0, f"Non-admissible {S} hit {hits} times")
            else:
                e_rank = k * (k - 1) // 2 - diag * (diag - 1)
                require(hits == (1 << (8 - e_rank)),
                        f"Empirical hits mismatch for {S}: {hits} != {1 << (8 - e_rank)}")

    # Negative Control 1: Wrong orbit-rank formula e_wrong = C(k,2) - t^2 MUST fail!
    # At m=2, k=4, S=(0, 2, 4, 5) has t=1 (diag pair {0,2}), a=1 (adj pair {4,5}),
    # true e(S) = 6 - 0 = 6 (hits = 2^{8-6} = 4), whereas e_wrong = 6 - 1 = 5 (predicts 8).
    S_test = (0, 2, 4, 5)
    true_hits = cliques_k4[S_test]
    wrong_pred = 1 << (8 - (6 - 1 * 1))
    require(true_hits == 4 and true_hits != wrong_pred,
            f"Negative control 1 failed: expected 4 != {wrong_pred}, got {true_hits}")
    print("  - All 256 raw adjacency matrices for m=2 verified; negative control (wrong orbit-rank) passed.")


# ---------------------------------------------------------------------------
# Part 2: Positive control — constructive witness on n=20 (m=5) avoiding K_5
# ---------------------------------------------------------------------------

def has_k_clique_adj(A, k: int) -> bool:
    n = len(A)
    # Bitmask branch-and-bound clique search (exact)
    adj_mask = [0] * n
    for i in range(n):
        m_i = 0
        for j in range(n):
            if A[i][j]:
                m_i |= (1 << j)
        adj_mask[i] = m_i

    def search(cand_mask: int, needed: int) -> bool:
        if needed == 0:
            return True
        if cand_mask.bit_count() < needed:
            return False
        while cand_mask:
            lsb = cand_mask & -cand_mask
            v = lsb.bit_length() - 1
            cand_mask ^= lsb
            if cand_mask.bit_count() + 1 < needed:
                return False
            if search(cand_mask & adj_mask[v], needed - 1):
                return True
        return False

    return search((1 << n) - 1, k)


def check_constructive_n20():
    print("[Independent 2] Constructive self-complementary K_5-free witness on n=20 (m=5)...")
    rng = random.Random(20261230)
    m = 5
    n = 20
    n_orb = 2 * m * m  # 50 orbits
    found = None
    for trial in range(1, 2001):
        bits = [rng.randint(0, 1) for _ in range(n_orb)]
        A, _ = sample_sc_matrix(m, lambda idx, b=bits: b[idx])
        if not has_k_clique_adj(A, 5):
            found = (trial, A)
            break
    require(found is not None, "Failed to find a K_5-free self-complementary graph on 20 vertices")
    trial, A = found
    # Independently check complement also has no K_5 (must hold by self-complementarity!)
    A_comp = [[1 - A[i][j] if i != j else 0 for j in range(n)] for i in range(n)]
    require(not has_k_clique_adj(A_comp, 5), "Complement of witness contains K_5")
    # Brute-force double-check over all C(20, 5) = 15,504 five-subsets
    k5_red = 0
    k5_blue = 0
    for S in itertools.combinations(range(n), 5):
        all_r = True
        all_b = True
        for i in range(5):
            u = S[i]
            for j in range(i + 1, 5):
                if A[u][S[j]]:
                    all_b = False
                else:
                    all_r = False
        if all_r:
            k5_red += 1
        if all_b:
            k5_blue += 1
    require(k5_red == 0 and k5_blue == 0, f"Brute-force check found K_5: red={k5_red}, blue={k5_blue}")
    print(f"  - Found and exhaustively verified K_5-free self-complementary graph on n=20 (trial {trial}, 0/15504 red/blue K_5).")


# ---------------------------------------------------------------------------
# Part 3: Independent log-space verification of Theorems 3 & 4 + Negative Control
# ---------------------------------------------------------------------------

def log_falling(m: int, r: int) -> float:
    return sum(math.log(m - j) for j in range(r))


def log_N_val(m: int, k: int, t: int, a: int) -> float:
    s = k - 2 * t - 2 * a
    r = t + a + s
    if s < 0 or r > m:
        return -math.inf
    return (log_falling(m, r) - math.lgamma(t + 1) - math.lgamma(a + 1) - math.lgamma(s + 1)
            + t * math.log(2.0) + (k - 2 * t - a) * math.log(4.0))


def eval_theorem3_logspace(k: int, m: int):
    ck2 = k * (k - 1) // 2
    types = [(t, a) for a in (0, 1) for t in range((k - 2 * a) // 2 + 1) if k - t - a <= m]
    A_diag = 0.0
    A_adj = 0.0
    A_cross = 0.0
    total_neg_ln = 0.0
    for (tp, ap) in types:
        e_ta = ck2 - tp * (tp - 1)
        lx = 1.0 - e_ta * math.log(2.0)
        if lx >= 0.0:
            return False, math.inf, math.inf
        x_val = math.exp(lx) if lx > -700.0 else 0.0
        if x_val >= 1.0:
            return False, math.inf, math.inf
        log_u = math.log(-math.log1p(-x_val)) if x_val > 1e-12 else lx
        lnN = log_N_val(m, k, tp, ap)
        total_neg_ln += math.exp(lnN + log_u)
        if tp > 0:
            A_diag += math.exp(math.log(tp / (2.0 * m)) + lnN + log_u)
        if ap > 0:
            A_adj += math.exp(math.log(ap / (2.0 * m)) + lnN + log_u)
        cnum = ck2 - tp - ap
        if cnum > 0 and m > 1:
            A_cross += math.exp(math.log(cnum / (4.0 * m * (m - 1))) + lnN + log_u)
    max_S = max(t * A_diag + a * A_adj + (ck2 - t * t - a) * A_cross for (t, a) in types)
    return max_S <= 1.0, max_S, total_neg_ln


def check_logspace_and_controls():
    print("[Independent 3] Log-space verification of Theorems 3 & 4 (k=8..120) and sharpness negative control...")
    c0 = 0.5 * math.log(8.0 * math.pi) - 3.0
    for k in range(8, 121):
        n_star = (math.sqrt(2.0) / math.e) * (2.0 ** (k / 2.0)) * (k - 1.5 * math.log(k) + c0)
        m = math.ceil(n_star / 4.0)
        ok, max_S, total_neg_ln = eval_theorem3_logspace(k, m)
        require(ok, f"Log-space Theorem 3 failed at k={k}, m={m}, max_S={max_S}")
        # Verify Theorem 4 counting upper bound on -ln P:
        # total_neg_ln <= 16*m*(m-1) / (k^2 * (k-1) * (k-2)) whenever m >= k
        if m >= k:
            thm4_ub = (16.0 * m * (m - 1)) / (k * k * (k - 1) * (k - 2))
            require(total_neg_ln <= thm4_ub * (1.0 + 1e-12),
                    f"Theorem 4 bound violated at k={k}: {total_neg_ln} > {thm4_ub}")

    # Bisect optimal 4*m_max(k) for sample k and check convergence to c0 = 0.5*ln(8*pi) - 3
    prev_diff = None
    for k in (20, 40, 60, 80, 100):
        n_est = (math.sqrt(2.0) / math.e) * k * (2.0 ** (k / 2.0))
        lo = max(k, int(n_est / 8.0))
        hi = int(n_est / 3.0) + 10
        while lo < hi:
            mid = (lo + hi + 1) // 2
            ok, _, _ = eval_theorem3_logspace(k, mid)
            if ok:
                lo = mid
            else:
                hi = mid - 1
        n_max = 4 * lo
        c_k = (n_max / ((math.sqrt(2.0) / math.e) * (2.0 ** (k / 2.0)))) - k + 1.5 * math.log(k)
        diff = c_k - c0
        require(diff > 0.0, f"Expected c_k > c0 at k={k}, got {c_k} <= {c0}")
        if prev_diff is not None:
            require(diff < prev_diff, f"Expected monotone convergence to c0 at k={k}: {diff} >= {prev_diff}")
        prev_diff = diff
        print(f"    k={k:3d}: optimal 4*m_max={n_max:18d}, c_k={c_k:+.4f} (target c0={c0:+.4f}, gap={diff:+.4f})")

    # Negative Control 2: Replacing c0 = 0.5*ln(8*pi)-3 by unrestricted c_unr = 0.5*ln(32*pi)-3
    # MUST FAIL Theorem 3(1) at k = 100 (proving the -ln(2) shift is sharp for this model!)
    c_unr = 0.5 * math.log(32.0 * math.pi) - 3.0
    k_neg = 100
    n_bad = (math.sqrt(2.0) / math.e) * (2.0 ** (k_neg / 2.0)) * (k_neg - 1.5 * math.log(k_neg) + c_unr)
    m_bad = math.ceil(n_bad / 4.0)
    ok_bad, max_S_bad, _ = eval_theorem3_logspace(k_neg, m_bad)
    require((not ok_bad) and max_S_bad > 1.0,
            f"Negative control 2 failed: unrestricted constant unexpectedly passed at k=100 (max_S={max_S_bad})")
    print(f"  - All 113 cases k=8..120 verified; Negative Control 2 passed (c_unr rejected at k=100 with max_S={max_S_bad:.4f} > 1).")


def main():
    check_raw_matrix_enumeration()
    check_constructive_n20()
    check_logspace_and_controls()
    print("ALL INDEPENDENT CHECKS PASSED (verify_independent.py).")


if __name__ == "__main__":
    main()
