#!/usr/bin/env python3
"""Exact rational (zero-float) global step verifier for Track T4 (Tao 102a, <= 99997/100000 = 1 - 3e-5).

Verifies:
1. Tapered edge-ball radius b(p) = k * min(R, m(p)/2, min_w |p - w|) with
   R = 84/1000, a = 2, ell = 6/5, S = 171/100, Y = 951/1000, C_charge = 589/100.
2. Orientation-dependent vertex charging on [ell - 1, a + 1] x [0, 1] (exact rational boxes).
3. Joint multiplicity trace lower bounds G(t) for the 6 locked radii
   t in {0.12, 0.15, 0.18, 0.36, 0.42, 0.90} with integer weights {12, 12, 108, 47, 99, 204}.
4. Exact rational global lower bound:
     empty_frac >= 3.002595e-5 > 3/100000 => phi_cong(T) <= 99997/100000 = 1 - 3e-5.
"""
from fractions import Fraction as Q
from itertools import combinations_with_replacement
from math import isqrt

def check(cond, *args):
    if not cond:
        raise ArithmeticError("GLOBAL CHECK FAILED: " + str(args))

def up(x):
    """Exact rational upper bound >= sqrt(x) for x >= 0."""
    if x <= 0:
        return Q(0)
    N = 10**12
    r = isqrt((x.numerator * N * N + x.denominator - 1) // x.denominator)
    if r * r * x.denominator < x.numerator * N * N:
        r += 1
    res = Q(r, N)
    check(res * res >= x, "up sqrt", x)
    return res

def down(x):
    """Exact rational lower bound <= sqrt(x) for x >= 0."""
    if x <= 0:
        return Q(0)
    N = 10**12
    r = isqrt((x.numerator * N * N) // x.denominator)
    res = Q(r, N)
    check(res * res <= x, "down sqrt", x)
    return res

def atan_bounds(x, n=24):
    """Alternating Taylor bounds for 0 < x < 1."""
    s = Q(0); p = x
    for i in range(n):
        s += p / (2 * i + 1) if i % 2 == 0 else -p / (2 * i + 1)
        p *= x * x
    rem = p / (2 * n + 1)
    return s - rem, s + rem

def pi_bounds():
    a_lo, a_hi = atan_bounds(Q(1, 5), 24)
    b_lo, b_hi = atan_bounds(Q(1, 239), 12)
    lo = 16 * a_lo - 4 * b_hi
    hi = 16 * a_hi - 4 * b_lo
    check(lo < hi and lo > Q(314159265358979, 10**14), "pi")
    return lo, hi

def f_cor(x):
    """Correia Lemma 5.1 lower bound on spherical wedge trace a_*(x)."""
    return Q(19591, 100000) - Q(28868, 100000) * x + Q(75, 1000) * x * x

# Tapered global parameters
a = Q(2)
ell = Q(6, 5)
S = Q(171, 100)
R = Q(84, 1000)
C_charge = Q(589, 100)
Y = Q(951, 1000)
K2 = Q(2, 9)
H0 = Q(81649, 100000)
k_up = up(K2)

# Locked 6-radius exact integer weights (W_30)
WEIGHTS = [
    (Q(12, 100), Q(12)),
    (Q(15, 100), Q(12)),
    (Q(18, 100), Q(108)),
    (Q(36, 100), Q(47)),
    (Q(42, 100), Q(99)),
    (Q(90, 100), Q(204)),
]
G_GOALS = [
    Q(1789, 10000),
    Q(1748, 10000),
    Q(1707, 10000),
    Q(1467, 10000),
    Q(1390, 10000),
    Q(820, 10000),
]

def clip_hi(q):
    if q < 0:
        return Q(1)
    w = up(3 - 2 * q * q) / 3
    return w if q >= 1 else (1 - 2 * q / 3 + w) / 2

def trace_lo(u, x0, x1, s_lim):
    """Exact rational lower bound on spherical trace allowing nearer end-face clipping."""
    if x1 >= s_lim:
        return Q(0)
    # Outward / perpendicular bisector (e . v0 >= 0): q >= u / s_lim
    out = f_cor(x1 / s_lim) - clip_hi(u / s_lim) * (Q(196, 1000) - Q(183, 1000) * x0 / s_lim)
    # Inward bisector (e . v0 < 0): q >= (u - x1 / sqrt(2)) / s_lim
    mass = clip_hi((u - up(Q(1, 2)) * x1) / s_lim)
    root = Q(1) / up(Q(1) / (1 - (x1 / s_lim)**2))
    inward = Q(19591, 100000) * (root - mass)
    return min(out, inward)

def cap_int_hi(center, m2, left, right):
    m = up(m2)
    if not m:
        return Q(0)
    x = max(-m, min(m, left - center))
    y = m if right is None else max(-m, min(m, right - center))
    return (y - x) * (m * m - (x * x + x * y + y * y) / 3)

def loss_hi(u, x):
    c = 1 - Q(1) / (a * a)
    i = c * cap_int_hi(u / c, (u * u / (a * a - 1) - x * x) / c, ell, a)
    j = cap_int_hi(u, 1 - x * x, a, None)
    return Q(3, 4) * (i + j)

def verify_vertex_charge():
    stack = [(ell - 1, a + 1, Q(0), Q(1))]
    n = 0
    while stack:
        u, v, x, y = stack.pop()
        top = loss_hi(v, x)
        if top == 0 or top <= C_charge * trace_lo(u, x, y, S):
            n += 1
            continue
        check(max(v - u, y - x) > Q(1, 10**7), "charge refine", u, v, x, y, top)
        if v - u > y - x:
            m = (u + v) / 2
            stack.extend([(u, m, x, y), (m, v, x, y)])
        else:
            m = (x + y) / 2
            stack.extend([(u, v, x, m), (u, v, m, y)])
    return n

def verify_y_trace(t, goal):
    stack = [(ell, a, Q(0), k_up * t)]
    n = 0
    while stack:
        l, h, x, y = stack.pop()
        r = t * k_up * h / a
        if x > r:
            continue
        u = l - up(r * r - x * x)
        if trace_lo(u, x, min(r, y), Y) >= goal:
            n += 1
            continue
        check(max(h - l, y - x) > Q(1, 10**7), "y_trace refine", t, goal)
        if h - l > y - x:
            m = (l + h) / 2
            stack.extend([(l, m, x, y), (m, h, x, y)])
        else:
            m = (x + y) / 2
            stack.extend([(l, h, x, m), (l, h, m, y)])
    return n

def verify_joint_cost():
    ts = [t for t, _ in WEIGHTS]
    ws = [w for _, w in WEIGHTS]
    W_suf = [sum(w * up(Q(1) / (1 - K2 * t * t)) for t, w in zip(ts[i:], ws[i:])) for i in range(len(ts))]
    best = Q(0)
    best_inds = None
    max_n = int(Q(1) / min(G_GOALS))
    for cnt in range(1, max_n + 1):
        for inds in combinations_with_replacement(range(len(ts)), cnt):
            if sum(G_GOALS[i] for i in inds) > 1:
                continue
            cost = sum(W_suf[i] for i in inds)
            if cost > best:
                best = cost
                best_inds = inds
    return best, best_inds

def main():
    check(H0 * H0 < Q(2, 3) and k_up * k_up >= K2 and a >= 2 and 1 < ell < a and a * R < Q(1, 2))
    check(4 * k_up * R < H0 and H0 * ell > k_up and S > 1 and H0 / 2 > R * (S + 1))
    check(k_up * WEIGHTS[-1][0] < Y < 1 and 4 * R * R < Q(1, 2))
    check(Q(28868, 100000) > 2 * Q(75, 1000))
    n_charge = verify_vertex_charge()
    n_mult = [verify_y_trace(t, g) for (t, _), g in zip(WEIGHTS, G_GOALS)]
    C_star, which = verify_joint_cost()
    I_lo = K2 * R * R * (6 - 12 * R * (2 * a / 3 + ell**3 / (3 * a * a)) - Q(16, 3) * Q(9562, 10000) * C_charge * R)
    check(I_lo > Q(3116719, 10**9))
    pi_lo, _ = pi_bounds()
    sq2_lo = down(Q(2))
    beta_lo = I_lo * 6 * sq2_lo * pi_lo / C_star
    empty_lo = beta_lo / (1 + beta_lo)
    def fmt_fixed(q, digits, round_up=False):
        s = q * (10 ** digits)
        n, d = s.numerator, s.denominator
        val = (n + d - 1) // d if round_up else n // d
        ds = str(val).rjust(digits + 1, "0")
        return ds[:-digits] + "." + ds[-digits:]

    def fmt_sci_e5(q, frac_digits, round_up=False):
        s = q * (10 ** (frac_digits + 5))
        n, d = s.numerator, s.denominator
        val = (n + d - 1) // d if round_up else n // d
        ds = str(val)
        check(len(ds) == frac_digits + 1, "unexpected sci scale", ds)
        return ds[0] + "." + ds[1:] + "e-05"

    c_str = fmt_fixed(C_star, 9, round_up=True)
    i_str = fmt_fixed(I_lo, 12, round_up=False)
    b_str = fmt_sci_e5(beta_lo, 10, round_up=False)
    e_str = fmt_sci_e5(empty_lo, 10, round_up=False)
    ratio_str = fmt_fixed(empty_lo * 10**5, 6, round_up=False)
    print(f"charge_boxes = {n_charge}")
    print(f"mult_boxes   = {n_mult}")
    print(f"C_star       <= {c_str}  (worst profile = {which})")
    print(f"I_global     >= {i_str}")
    print(f"beta         >= {b_str}")
    print(f"empty_frac   >= {e_str}")
    check(empty_lo > Q(3, 100000), "target 99997/100000 failed", empty_lo)
    print(f"PASS: Certified density <= 99997/100000 = 1 - 3e-5 (actual empty >= {e_str}, {ratio_str}x BG2026)!")

if __name__ == "__main__":
    main()
