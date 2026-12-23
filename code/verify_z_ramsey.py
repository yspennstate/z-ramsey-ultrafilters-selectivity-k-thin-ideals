r"""
Standalone zero-dependency exact verification script for:
  "Partition Regularity Outside k-Thin Ideals and Selectivity of G-Ramsey Ultrafilters"
Verifies:
  1. Theorem 1 & Proposition 2 (binary subset-sum m-cubes, strongly superincreasing
     A*-attachment, and k-thin counting bound s(s-1) <= k(3^m - 1)):
     - exhaustive check over ALL 2^2+2^4+2^8+2^16 = 65,812 subsets of BOTH
       powers-of-3 cubes (d_i = 3^{i-1}, satisfying d_j > 2*sum_{i<j} d_i, exact
       |D^+(Q_m)| = (3^m - 1)/2, max 1-thin sizes 2, 3, 5, 7) AND powers-of-2 cubes
       (d_i = 2^{i-1}, Q_m = {0..2^m-1}, |D^+(Q_m)| = 2^m - 1 < (3^m - 1)/2 for m>=2,
       max 1-thin sizes 2, 3, 4, 5);
     - explicit confirmation that for m=2, s=3 gives s(s-1)=6 < 8=3^2-1 (attaining the
       integer bound s<=3, NOT equality in s(s-1)<=3^2-1) and that Q_2={0,1,2,3} is 3-thin;
     - 100/100 inductive A*-attachment stages with d_j > 2*sum_{i<j} d_i inside q*N_+;
     - exact finite-cover thresholds m_0(k, t) defeating t-unions of k-thin sets;
     - exhaustive check that ALL 62,250 3-term APs in {1..500} are non-monochromatic
       under v_2(|y-x|) mod 2 (Proposition 2(i)).
  2. Theorem 3 Step 1 (2-adic valuation 4-coloring c_1): exhaustive check across all
     16,384 ordered gap pairs (g1, g2) in {1..128}^2 that equal c_1-color and equal
     2-adic valuation force v_2(g1 + g2) = v_2(g1) + 1, plus the unique-minimum
     valuation property across 500 synthetic c_1-monochromatic sequences.
  3. Theorem 3 Steps 2-4 (block decomposition J_j, c_2 separation, 1-thinness of every
     partial selector Y, and 1-thin coding): tested on both integer-limit (0) and
     non-integer 2-adic limit (-1/3 in Z_2) sequences.
  4. Corollary 4 (pullback & polycyclic-by-finite extension): exact pullback injectivity
     for Z^2 -> Z (119 fibers) and left-invariant subgroup coloring extension on the
     discrete Heisenberg group Heis_3(Z) (nilpotent, hence polycyclic-by-finite).
"""
import itertools
import random
import time

t0 = time.perf_counter()

def v2(n):
    assert n > 0
    return (n & -n).bit_length() - 1

def c1_color(d):
    k = v2(d)
    odd = d >> k
    return (k & 1, (odd & 3) >> 1)

# ---------------------------------------------------------------------------
# 1. Theorem 1 & Proposition 2: Binary m-cubes, k-thin bound, A*-attachment, AP_3
# ---------------------------------------------------------------------------
def audit_cubes(step_fn, label, expect_exact_diff_count):
    total_subsets = 0
    max_1thin = {}
    diff_counts = {}
    for m in (1, 2, 3, 4):
        ds = [step_fn(i) for i in range(m)]
        # Verify superincreasingness d_j > sum_{i<j} d_i
        for j in range(1, m):
            assert ds[j] > sum(ds[:j])
        Q = [sum(ds[i] for i in range(m) if (mask >> i) & 1) for mask in range(1 << m)]
        assert len(set(Q)) == (1 << m)
        pos_diffs = {Q[b] - Q[a] for a in range(len(Q)) for b in range(a + 1, len(Q))}
        diff_counts[m] = len(pos_diffs)
        assert len(pos_diffs) <= (3**m - 1) // 2
        if expect_exact_diff_count:
            for j in range(1, m):
                assert ds[j] > 2 * sum(ds[:j])
            assert len(pos_diffs) == (3**m - 1) // 2
        best1 = 0
        for smask in range(1 << len(Q)):
            S = [Q[i] for i in range(len(Q)) if (smask >> i) & 1]
            s = len(S)
            total_subsets += 1
            if s <= 1:
                best1 = max(best1, s)
            else:
                counts = {}
                for a in range(s):
                    sa = S[a]
                    for b in range(a + 1, s):
                        d = S[b] - sa
                        counts[d] = counts.get(d, 0) + 1
                k_S = max(counts.values())
                assert s * (s - 1) <= k_S * (3**m - 1)
                if k_S <= 1:
                    best1 = max(best1, s)
        max_1thin[m] = best1
    assert total_subsets == 4 + 16 + 256 + 65536
    return total_subsets, diff_counts, max_1thin

tot3, dc3, max3 = audit_cubes(lambda i: 3 ** i, "d_i=3^(i-1)", expect_exact_diff_count=True)
tot2, dc2, max2 = audit_cubes(lambda i: 2 ** i, "d_i=2^(i-1)", expect_exact_diff_count=False)
assert max3 == {1: 2, 2: 3, 3: 5, 4: 7}
assert max2 == {1: 2, 2: 3, 3: 4, 4: 5}
assert dc3 == {1: 1, 2: 4, 3: 13, 4: 40}
assert dc2 == {1: 1, 2: 3, 3: 7, 4: 15}
# Check m=1 equality vs m=2 strict inequality (6 < 8) and 3-thinness of {0,1,2,3}
assert 2 * 1 == 3**1 - 1
assert 3 * 2 == 6 < 8 == 3**2 - 1 and 4 * 3 == 12 > 8
Q2_bin = [0, 1, 2, 3]
diff_mult_1 = sum(1 for a in range(4) for b in range(a + 1, 4) if Q2_bin[b] - Q2_bin[a] == 1)
assert diff_mult_1 == 3  # {0,1,2,3} is 3-thin, NOT 2-thin!
print(f"[PASS] Theorem 1 & Prop 2(ii): {tot3} subsets (d_i=3^(i-1): |D+|={dc3}, max 1-thin={max3}) + {tot2} subsets (d_i=2^(i-1): |D+|={dc2}, max 1-thin={max2}); m=1 exact (2=2), m=2 int-tight (6<8), Q2(1,2) is 3-thin!")

# Inductive A*-attachment with strong superincreasingness d_j > 2*sum_{i<j} d_i
attach_ok = 0
for q in range(1, 21):
    F = [0, q]
    for m in range(1, 6):
        b = max(F)
        ds = [q * (3 ** i) for i in range(m + 1)]
        for j in range(1, m + 1):
            assert ds[j] > 2 * sum(ds[:j])
        d_shift = ds[m]
        Qm = [b + d_shift + sum(ds[i] for i in range(m) if (mask >> i) & 1) for mask in range(1 << m)]
        assert len(set(Qm)) == (1 << m) and min(Qm) > b
        F = sorted(F + Qm)
        for a in range(len(F)):
            for c_idx in range(a + 1, len(F)):
                assert (F[c_idx] - F[a]) % q == 0
        attach_ok += 1

m0_table = {}
for k in (1, 2, 5):
    for t in (1, 2, 4):
        m0 = 1
        while (1 << (2 * m0)) - t * (1 << m0) <= k * t * t * (3**m0 - 1):
            m0 += 1
        s = ((1 << m0) + t - 1) // t
        assert s * (s - 1) > k * (3**m0 - 1)
        m0_table[(k, t)] = m0
print(f"[PASS] Theorem 1 cube attachment ({attach_ok}/100 strongly superincreasing stages) & m0(k,t)={m0_table} verified!")

# Proposition 2(i): no monochromatic 3-AP under v_2(|y-x|) mod 2
ap3_checked = 0
for a in range(1, 501):
    for d in range(1, (500 - a) // 2 + 1):
        ap3_checked += 1
        assert (v2(d) & 1) != (v2(2 * d) & 1)
print(f"[PASS] Proposition 2(i): ALL {ap3_checked} 3-term APs in {{1..500}} are non-monochromatic under v2(|y-x|) mod 2!")

# ---------------------------------------------------------------------------
# 2. Theorem 3 Step 1: 2-adic valuation 4-coloring c_1
# ---------------------------------------------------------------------------
gap_pairs = 0
same_color_same_v2 = 0
for g1 in range(1, 129):
    k1 = v2(g1)
    col1 = c1_color(g1)
    for g2 in range(1, 129):
        gap_pairs += 1
        if c1_color(g2) == col1 and v2(g2) == k1:
            same_color_same_v2 += 1
            assert v2(g1 + g2) == k1 + 1
            assert c1_color(g1 + g2)[0] != col1[0]
assert gap_pairs == 16384

rng = random.Random(20261221)
seq_checked = 0
for _ in range(500):
    xs = [0]
    for _ in range(18):
        cands = []
        for exp in (0, 2, 4, 6, 8):
            for mult in (1, 5, 9, 13):
                g = (1 << exp) * mult
                x_new = xs[-1] + g
                if all(c1_color(x_new - x) == (0, 0) for x in xs):
                    cands.append(x_new)
        if not cands:
            break
        xs.append(rng.choice(cands))
    if len(xs) >= 4:
        vs = [v2(xs[i + 1] - xs[i]) for i in range(len(xs) - 1)]
        for i in range(len(xs)):
            for j in range(i + 1, len(xs)):
                mn = min(vs[i:j])
                assert vs[i:j].count(mn) == 1
                assert v2(xs[j] - xs[i]) == mn
        seq_checked += 1
assert seq_checked == 500
print(f"[PASS] Theorem 3 Step 1: {gap_pairs} ordered gap pairs ({same_color_same_v2} same-color/same-v2 -> v2+1) & {seq_checked}/500 unique-minimum sequences verified!")

# ---------------------------------------------------------------------------
# 3. Theorem 3 Steps 2-4: Block decomposition J_j, c_2 separation & 1-thinness
# ---------------------------------------------------------------------------
def build_and_verify_blocks(X0, e_func, label):
    M = [0]
    V, R, U = [], [], []
    blocks = []
    while True:
        Ms = M[-1]
        Fs = [x for x in X0 if e_func(x) < Ms]
        Vs = max([Ms] + [v2(abs(y - x)) for x, y in itertools.combinations(Fs, 2)])
        Rs = max([0] + [abs(y - x) for x, y in itertools.combinations(Fs, 2)])
        Us = max([0] + Fs)
        Ls = [y for y in X0 if y <= Us + Rs]
        M_next = max([Vs] + [e_func(y) for y in Ls]) + 1
        V.append(Vs)
        R.append(Rs)
        U.append(Us)
        M.append(M_next)
        blocks.append([x for x in X0 if Ms <= e_func(x) < M_next])
        if all(e_func(x) < M_next for x in X0):
            break
    Ms = M[-1]
    Fs = [x for x in X0 if e_func(x) < Ms]
    Vs = max([Ms] + [v2(abs(y - x)) for x, y in itertools.combinations(Fs, 2)])
    Rs = max([0] + [abs(y - x) for x, y in itertools.combinations(Fs, 2)])
    V.append(Vs)
    R.append(Rs)
    M.append(Vs + 1)

    total_selectors = 0
    total_within = 0
    total_cross = 0
    for eps in (0, 1):
        s_list = [s for s in range(len(blocks)) if s % 2 == eps and blocks[s]]
        J_list = [blocks[s] for s in s_list]
        if len(J_list) < 2:
            continue
        def c2(d):
            val = v2(d)
            for s in s_list:
                if M[s] <= val < M[s + 2]:
                    return 0 if d <= R[s + 1] else 1
            return 1

        for idx, (s, J) in enumerate(zip(s_list, J_list)):
            for x, y in itertools.combinations(J, 2):
                d = abs(y - x)
                assert M[s] <= v2(d) < M[s + 2] and d <= R[s + 1] and c2(d) == 0
                total_within += 1
            for idx2 in range(idx + 1, len(J_list)):
                for x in J:
                    for y in J_list[idx2]:
                        assert y > x
                        d = y - x
                        assert v2(d) == e_func(x) and M[s] <= v2(d) < M[s + 1] and d > R[s + 1] and c2(d) == 1
                        total_cross += 1

        for sel in itertools.product(*J_list):
            diffs = [sel[b] - sel[a] for a in range(len(sel)) for b in range(a + 1, len(sel))]
            assert len(diffs) == len(set(diffs))
            total_selectors += 1

    print(f"[PASS] Theorem 3 Steps 2-3 ({label}): {total_within} within-block (c2=0), {total_cross} cross-block (c2=1), {total_selectors}/{total_selectors} selectors 100% 1-thin!")

    # Step 4: 1-thin coding check
    rep_s = [s for s in range(len(blocks)) if s % 2 == 0 and blocks[s]]
    rep_Y = [blocks[s][0] for s in rep_s]
    diff_to_pair = {}
    for a in range(len(rep_Y)):
        for b in range(a + 1, len(rep_Y)):
            d = rep_Y[b] - rep_Y[a]
            assert d not in diff_to_pair
            diff_to_pair[d] = (rep_Y[a], rep_Y[b])
    rng_f = random.Random(42)
    f_col = {pair: rng_f.randrange(2) for pair in diff_to_pair.values()}
    def c_coded(x, y):
        d = abs(y - x)
        return f_col[diff_to_pair[d]] if d in diff_to_pair else 0
    for (x, y), expected in f_col.items():
        assert c_coded(x, y) == expected and c_coded(x + 17, y + 17) == expected

X0_int = sorted({(1 << e) * mult for e in range(1, 22) for mult in (1, 3)})
build_and_verify_blocks(X0_int, v2, "integer 2-adic limit 0")

def e_neg_third(x):
    return v2(3 * x + 1)
X0_rat = []
for e in range(1, 24):
    cnt = 0
    for mult in (1, 5, 7, 11):
        num = (1 << e) * mult - 1
        if num > 0 and num % 3 == 0:
            X0_rat.append(num // 3)
            cnt += 1
            if cnt >= 2:
                break
X0_rat = sorted(set(X0_rat))
build_and_verify_blocks(X0_rat, e_neg_third, "non-integer 2-adic limit -1/3")

# ---------------------------------------------------------------------------
# 4. Corollary 4: Pullback on Z^2 -> Z & subgroup extension on Heis_3(Z)
# ---------------------------------------------------------------------------
phi = lambda g: 2 * g[0] - 3 * g[1]
fibers = {}
for a in range(-12, 13):
    for b in range(-12, 13):
        fibers.setdefault(phi((a, b)), []).append((a, b))
H0 = [pts[0] for pts in fibers.values()]
assert len({phi(g) for g in H0}) == len(H0)
for g, h in itertools.combinations(H0, 2):
    assert phi((h[0] - g[0], h[1] - g[1])) != 0

# Discrete Heisenberg group Heis_3(Z) = {(a, b, c) in Z^3} with (a,b,c)*(a',b',c') = (a+a', b+b', c+c'+a*b')
# Subnormal chain: 1 < Z (center a=b=0) < K_2 (a=0) < Heis_3(Z), all quotients Z!
def hmul(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2] + x[0] * y[1])
def hinv(x):
    return (-x[0], -x[1], -x[2] + x[0] * x[1])
# Verify left-K_2-invariant coloring c_K extends to left-Heis_3(Z)-invariant coloring c_G!
def c_K(x, y):
    d = hmul(hinv(x), y)
    assert d[0] == 0
    return (d[1] ^ d[2]) & 1
def c_G(x, y):
    d = hmul(hinv(x), y)
    return c_K((0, 0, 0), d) if d[0] == 0 else 0
heis_sample = [(a, b, c) for a in (-2, -1, 0, 1, 2) for b in (-1, 0, 1) for c in (-1, 0, 1)]
# 45 points spanning all 5 layers a in {-2,-1,0,1,2} (9 in K_2 where a=0, 36 outside K_2)
heis_inv = 0
heis_sym = 0
heis_in_K = 0
heis_diff_coset_zero = 0
for x in heis_sample:
    for y in heis_sample:
        if x != y:
            val = c_G(x, y)
            assert val == c_G(y, x), f"Symmetry failed for {x}, {y}"
            heis_sym += 1
            if x[0] == 0 and y[0] == 0:
                assert val == c_K(x, y), f"Extension failed inside K_2 for {x}, {y}"
                heis_in_K += 1
            elif x[0] != y[0]:
                assert val == 0, f"Outside-coset zero failed for {x}, {y}"
                heis_diff_coset_zero += 1
            for g in ((1, -1, 2), (-2, 1, 0), (0, 2, -1)):
                assert c_G(hmul(g, x), hmul(g, y)) == val, f"Left-invariance failed for {g}, {x}, {y}"
                heis_inv += 1
assert heis_in_K == 9 * 8 and heis_diff_coset_zero > 0 and heis_sym == 45 * 44 and heis_inv == 3 * 45 * 44
print(f"[PASS] Corollary 4: Z^2->Z ({len(H0)} fibers) & Heis_3(Z) subgroup coloring extension "
      f"({heis_sym} pairs checked for symmetry, {heis_in_K} inside K_2 matching c_K, "
      f"{heis_diff_coset_zero} cross-coset zero, {heis_inv} left-translation checks) verified!")

print(f"\nALL_VERIFICATIONS_PASS in {time.perf_counter()-t0:.3f}s")
