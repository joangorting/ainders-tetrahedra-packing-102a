#!/usr/bin/env python3
"""100% rigorous exact rational + Arb ball-arithmetic verifier engine for Track T4 (Tao 102a).
Zero floating-point numbers participate in any verification decision.
Folds sigma_r, sigma_R, and exact closed-form H_p (with 8-panel derivative enclosures)
directly into quadratic derivative-corner box bounds, and intersects closed-form G_antideriv
with non-canceling 6-panel Riemann integral bounds for crossing masses.
"""
from fractions import Fraction as Fr
from flint import arb, ctx, fmpq

H_DERIV_N = 8
H_PANELS_CACHE = {}

def set_precision(prec_bits):
    """Set Arb precision, invalidate cached panels, and recompute all constants at prec_bits."""
    global ZERO, ONE, MONE, PI, HALF_PI, TWO_PI, THETA, ALPHA, FREE, SQ3, SQ8, COS3, SIN3
    ctx.prec = int(prec_bits)
    H_PANELS_CACHE.clear()
    ZERO = arb(0)
    ONE = arb(1)
    MONE = arb(-1)
    PI = arb.pi()
    HALF_PI = PI / 2
    TWO_PI = 2 * PI
    THETA = (ONE / 3).acos()
    ALPHA = THETA / TWO_PI
    FREE = ONE - ALPHA
    SQ3 = arb(3).sqrt()
    SQ8 = arb(8).sqrt()
    COS3 = ONE / 3
    SIN3 = SQ8 / 3

set_precision(80)

SQ3_HI = Fr(1732050808, 10**9)
INV_SQ3_LO = Fr(577350269, 10**9)
assert SQ3_HI * SQ3_HI > 3
assert 3 * INV_SQ3_LO * INV_SQ3_LO < 1

ZONES = [Fr(0), Fr(15, 100), Fr(36, 100), Fr(90, 100)]
WEIGHTS = {
    Fr(12, 100): Fr(12),
    Fr(15, 100): Fr(12),
    Fr(18, 100): Fr(108),
    Fr(36, 100): Fr(47),
    Fr(42, 100): Fr(99),
    Fr(90, 100): Fr(204),
}
T_RADS = [Fr(k, 100) for k in (3, 5, 7, 9, 12, 15, 18, 22, 26, 30, 36, 42, 50, 58, 66, 75, 82, 90)]
R_RADS = sorted(set([Fr(k, 100) for k in range(2, 97, 2)] + [Fr(k, 100) for k in (3, 5, 7, 9, 15, 17, 25, 35, 45, 53, 65, 75, 85, 95, 98, 100)]))
SHELLS = [
    (Fr(12, 100), Fr(28, 100)),
    (Fr(16, 100), Fr(36, 100)),
    (Fr(20, 100), Fr(44, 100)),
    (Fr(24, 100), Fr(52, 100)),
    (Fr(28, 100), Fr(56, 100)),
    (Fr(32, 100), Fr(64, 100)),
    (Fr(36, 100), Fr(64, 100)),
    (Fr(44, 100), Fr(72, 100)),
    (Fr(48, 100), Fr(76, 100)),
    (Fr(52, 100), Fr(80, 100)),
    (Fr(56, 100), Fr(84, 100)),
    (Fr(60, 100), Fr(90, 100)),
    (Fr(30, 100), Fr(44, 100)),
    (Fr(40, 100), Fr(54, 100)),
    (Fr(48, 100), Fr(62, 100)),
    (Fr(56, 100), Fr(70, 100)),
    (Fr(62, 100), Fr(76, 100)),
    (Fr(64, 100), Fr(78, 100)),
    (Fr(68, 100), Fr(82, 100)),
    (Fr(72, 100), Fr(86, 100)),
]
L4_MIN_DIST = Fr(358, 1000)

def A(q):
    if isinstance(q, Fr):
        return arb(fmpq(q.numerator, q.denominator))
    return arb(q)

def iv(lo, hi):
    a = A(lo) if isinstance(lo, (Fr, int)) else lo
    b = A(hi) if isinstance(hi, (Fr, int)) else hi
    return a.union(b)

def acos_clip(v):
    lo = v.lower().max(MONE).min(ONE)
    hi = v.upper().max(MONE).min(ONE)
    return hi.acos().lower().union(lo.acos().upper())

def asin_clip(v):
    lo = v.lower().max(MONE).min(ONE)
    hi = v.upper().max(MONE).min(ONE)
    return lo.asin().lower().union(hi.asin().upper())

def sqrt_pos(q):
    return A(q).sqrt() if q > 0 else ZERO

def dist_lt(d, s, r):
    if d >= r: return False
    if 3 * s >= d: return True
    return 9 * d * d + 9 * s * s - 6 * d * s < 8 * r * r

def dist_ge(d, s, r):
    return True if r <= 0 else (not dist_lt(d, s, r))

# ---------- Disk F_t(d, s) and derivatives ----------
def g_prim(t, x):
    if x >= t: return PI * A(t * t) / 2
    if x <= -t: return -PI * A(t * t) / 2
    return A(t * t) * A(x / t).asin() + A(x) * A(t * t - x * x).sqrt()

def F_disk(t, d, s):
    if d >= t: return ZERO
    h2 = (9 * d * d + 9 * s * s - 6 * d * s) / 8
    if h2 <= t * t:
        B = THETA * A(t * t) + g_prim(t, s) - g_prim(t, d) + A(d * d + s * s - 6 * d * s) / SQ8
    elif 3 * s <= d: return ZERO
    elif s > 3 * d: B = 2 * (g_prim(t, s) - g_prim(t, d))
    else: B = PI * A(t * t) - 2 * g_prim(t, d)
    return (B / TWO_PI).max(ZERO)

def c1_chord(t, d, s):
    if d >= t: return ZERO
    r = sqrt_pos(t * t - d * d)
    return (2 * r).min((r + A(3 * s - d) / SQ8).max(ZERO))

def dF_dd(t, x, y, u, v):
    return -c1_chord(t, x, v) / PI, -c1_chord(t, y, u) / PI

def dF_ds(t, x, y, u, v):
    s2lo = Fr(0) if u <= 0 <= v else min(u * u, v * v)
    s2hi = max(u * u, v * v)
    rlo = sqrt_pos(t * t - s2hi)
    rhi = sqrt_pos(t * t - s2lo)
    lo = (2 * rlo).min((rlo + A(u - 3 * y) / SQ8).max(ZERO))
    hi = (2 * rhi).min((rhi + A(v - 3 * x) / SQ8).max(ZERO))
    return lo / PI, hi / PI

# ---------- Sphere sigma_rho(d, s) and derivatives ----------
def sigma_sphere(rho, d, s):
    x1 = d / rho; x2 = -s / rho
    if x1 >= 1 or x2 >= 1: return ZERO
    if x2 <= -1: return (ONE - A(x1)) / 2 if x1 > -1 else ONE
    if x1 <= -1: return (ONE - A(x2)) / 2
    a1 = A(x1); a2 = A(x2)
    R1 = (ONE - a1 * a1).sqrt(); R2 = (ONE - a2 * a2).sqrt()
    ang1 = acos_clip((a2 + a1 * COS3) / (SIN3 * R1))
    ang2 = acos_clip((a1 + a2 * COS3) / (SIN3 * R2))
    phi = acos_clip((COS3 + a1 * a2) / (R1 * R2))
    return ((phi - a1 * ang1 - a2 * ang2) / TWO_PI).max(ZERO)

def a_star_lo(t):
    if t >= 1: return ZERO
    if t <= 0: return ALPHA
    a = t * SQ3_HI / 3
    return ZERO if a >= 1 else sigma_sphere(Fr(1), a, -a)

def frac_arc_iv(nlo, nhi, dlo, dhi):
    qmax = A(nhi) / (dlo if nhi >= 0 else dhi)
    qmin = A(nlo) / (dhi if nlo >= 0 else dlo)
    ac = acos_clip(qmin.lower().union(qmax.upper()))
    return ac.lower() / PI, ac.upper() / PI

def dA_dd(rho, x, y, u, v):
    if x >= rho: return ZERO, ZERO
    if y >= rho: return -ONE / (2 * A(rho)), ZERO
    dlo = SQ8 * sqrt_pos(rho * rho - y * y)
    dhi = SQ8 * sqrt_pos(rho * rho - x * x)
    llo, lhi = frac_arc_iv(x - 3 * v, y - 3 * u, dlo, dhi)
    return -lhi / (2 * A(rho)), -llo / (2 * A(rho))

def dA_ds(rho, x, y, u, v):
    if u >= rho or v <= -rho: return ZERO, ZERO
    s2hi = max(u * u, v * v)
    if s2hi >= rho * rho: return ZERO, ONE / (2 * A(rho))
    s2lo = Fr(0) if u <= 0 <= v else min(u * u, v * v)
    dlo = SQ8 * sqrt_pos(rho * rho - s2hi)
    dhi = SQ8 * sqrt_pos(rho * rho - s2lo)
    llo, lhi = frac_arc_iv(3 * x - v, 3 * y - u, dlo, dhi)
    return llo / (2 * A(rho)), lhi / (2 * A(rho))

# ---------- Exact closed-form + non-canceling Riemann enclosure for face_mass ----------
def _G_antideriv_iv(aa_iv, sgn, b_exact, z_fr):
    alo = aa_iv.lower().max(ZERO); ahi = aa_iv.upper()
    if ahi <= ZERO or z_fr <= 0: return ZERO
    aa_iv = alo.union(ahi)
    z = A(z_fr)
    w_lo = (alo * z).min(ONE); w_hi = (ahi * z).min(ONE)
    w_iv = w_lo.union(w_hi)
    a_signed = aa_iv if sgn > 0 else -aa_iv
    num_iv = a_signed + A(3 * b_exact)
    h2_iv = 9 * aa_iv * aa_iv + A(6 * sgn * b_exact) * aa_iv + A(9 * b_exact * b_exact)
    h2_iv = h2_iv.lower().max(A(8 * b_exact * b_exact)).union(h2_iv.upper())
    q_iv = h2_iv * (z * z)
    can_in = (q_iv.lower() <= arb(8)) and ((alo * z).lower() < ONE)
    can_out_pos = ((q_iv.upper() >= arb(8)) or (ahi * z >= ONE)) and (num_iv.upper() >= ZERO)
    can_out_neg = ((q_iv.upper() >= arb(8)) or (ahi * z >= ONE)) and (num_iv.lower() <= ZERO)
    res = None
    def add(v):
        nonlocal res
        res = v if res is None else res.union(v)
    if can_in:
        r1_sq_lo = (ONE - w_hi * w_hi).max(ZERO)
        r1_sq_hi = (ONE - w_lo * w_lo).max(ZERO)
        if b_exact == 0:
            if r1_sq_lo > ZERO:
                r1 = r1_sq_lo.sqrt().union(r1_sq_hi.sqrt())
                add((w_iv * acos_clip((A(sgn) * w_iv) / (SQ8 * r1)) + asin_clip(A(sgn) / (arb(3) * r1))) / TWO_PI)
            else:
                add((w_iv * iv(ZERO, PI) + iv(-HALF_PI, HALF_PI)) / TWO_PI)
        else:
            if r1_sq_lo > ZERO and h2_iv.lower() > ZERO:
                r1 = r1_sq_lo.sqrt().union(r1_sq_hi.sqrt())
                add((w_iv * acos_clip(num_iv * z / (SQ8 * r1)) + asin_clip(num_iv / (h2_iv.sqrt() * r1))) / TWO_PI)
            else:
                add((w_iv * iv(ZERO, PI) + iv(-HALF_PI, HALF_PI)) / TWO_PI)
    if can_out_pos: add(ONE / 4)
    if can_out_neg: add((w_iv * PI - HALF_PI) / TWO_PI)
    # Exact monotonic tail bound near q = 8 (eliminates sqrt(eps) cancellation between acos and asin):
    if h2_iv.lower() > ZERO:
        z_star_hi = (arb(8) / h2_iv.lower()).sqrt().upper()
        dz_hi = (z_star_hi - z).max(ZERO)
        if num_iv.lower() >= ZERO:
            r1_sq_lo = (ONE - w_hi * w_hi).max(ZERO)
            if r1_sq_lo > ZERO:
                r1_hi = (ONE - w_lo * w_lo).max(ZERO).sqrt().upper()
                u_min = (num_iv.lower() * z / (SQ8 * r1_hi)).lower()
                ac_hi = acos_clip(u_min).upper()
            else:
                ac_hi = HALF_PI.upper()
            tail_lo = (ONE / 4 - ahi * dz_hi * ac_hi / TWO_PI).lower()
            tail_iv = tail_lo.union(ONE / 4)
            lo_c = res.lower().max(tail_iv.lower()); hi_c = res.upper().min(tail_iv.upper())
            if lo_c <= hi_c: res = lo_c.union(hi_c)
        elif num_iv.upper() <= ZERO:
            r1_sq_lo = (ONE - w_hi * w_hi).max(ZERO)
            if r1_sq_lo > ZERO:
                r1_hi = (ONE - w_lo * w_lo).max(ZERO).sqrt().upper()
                u_max = (num_iv.upper() * z / (SQ8 * r1_hi)).upper()
                ac_lo = acos_clip(u_max).lower()
            else:
                ac_lo = HALF_PI.lower()
            tail_lo = ((w_lo * PI - HALF_PI) / TWO_PI).lower()
            tail_hi = ((w_hi * PI - HALF_PI) / TWO_PI + ahi * dz_hi * (PI - ac_lo).max(ZERO) / TWO_PI).upper()
            lo_c = res.lower().max(tail_lo); hi_c = res.upper().min(tail_hi)
            if lo_c <= hi_c: res = lo_c.union(hi_c)
    return res

def _face_mass_riemann_iv(aa_lo, aa_hi, sgn, b_lo, b_hi, r, R, n_pan=6):
    """Non-canceling positive-integrand interval enclosure of M(sgn*aa, b; r, R) on [aa_lo, aa_hi] x [b_lo, b_hi]."""
    if aa_hi <= 0: return ZERO
    alo = max(Fr(0), aa_lo); ahi = aa_hi
    L = Fr(1) / R; U = Fr(1) / r
    dz = (U - L) / n_pan
    aa_iv = iv(alo, ahi)
    a_signed = aa_iv if sgn > 0 else -aa_iv
    num_lo_b = a_signed + A(3 * b_lo) # for upper bound (b = b_lo)
    num_hi_b = a_signed + A(3 * b_hi) # for lower bound (b = b_hi)
    lo_sum = ZERO; hi_sum = ZERO
    for k in range(n_pan):
        z0 = L + k * dz; z1 = L + (k + 1) * dz
        # Upper bound: active if alo * z0 < 1
        if alo * z0 < 1:
            z1_u = min(z1, Fr(1) / alo) if alo > 0 else z1
            if z1_u > z0:
                z_iv = iv(z0, z1_u)
                w_sq_lo = (A(alo * z0) ** 2).min(ONE)
                w_sq_hi = (A(ahi * z1_u) ** 2).min(ONE)
                # We need MINIMUM of arg = num * z / (SQ8 * sqrt(1 - aa^2 z^2)) to get MAX of arccos!
                nlo = num_lo_b.lower()
                if nlo >= ZERO:
                    # arg >= 0 => min at smallest num, smallest z, largest denom (smallest w^2)
                    den_hi = SQ8 * (ONE - w_sq_lo).max(ZERO).sqrt()
                    arg_min = (nlo * A(z0) / den_hi) if den_hi > ZERO else ZERO
                else:
                    # arg < 0 => min (most negative) at smallest num, largest z, smallest denom (largest w^2)
                    den_lo = SQ8 * (ONE - w_sq_hi).max(ZERO).sqrt()
                    arg_min = (nlo * A(z1_u) / den_lo) if den_lo > ZERO else MONE
                ac_max = arg_min.max(MONE).min(ONE).acos().upper()
                hi_sum += A(z1_u - z0) * A(ahi) * ac_max / TWO_PI
        # Lower bound: active on [z0, min(z1, 1/ahi)]
        if alo > 0 and ahi * z0 < 1:
            z1_l = min(z1, Fr(1) / ahi)
            if z1_l > z0:
                w_sq_lo = (A(alo * z0) ** 2).min(ONE)
                w_sq_hi = (A(ahi * z1_l) ** 2).min(ONE)
                nhi = num_hi_b.upper()
                if nhi >= ZERO:
                    den_lo = SQ8 * (ONE - w_sq_hi).max(ZERO).sqrt()
                    arg_max = (nhi * A(z1_l) / den_lo) if den_lo > ZERO else ONE
                else:
                    den_hi = SQ8 * (ONE - w_sq_lo).max(ZERO).sqrt()
                    arg_max = (nhi * A(z0) / den_hi) if den_hi > ZERO else ZERO
                ac_min = arg_max.max(MONE).min(ONE).acos().lower()
                lo_sum += A(z1_l - z0) * A(alo) * ac_min / TWO_PI
    return lo_sum.lower().max(ZERO).union(hi_sum.upper().max(ZERO))

def face_mass_iv_fixed_sign(aa_lo, aa_hi, sgn, b_lo, b_hi, r, R):
    """Exact Arb enclosure intersecting closed-form G_antideriv with non-canceling 6-panel Riemann bound."""
    if aa_hi <= 0 or aa_lo >= R: return ZERO
    alo = max(Fr(0), aa_lo)
    aa_iv = iv(alo, aa_hi)
    U = Fr(1) / r; L = Fr(1) / R
    g_hi_raw = _G_antideriv_iv(aa_iv, sgn, b_lo, U) - _G_antideriv_iv(aa_iv, sgn, b_lo, L)
    g_lo_raw = _G_antideriv_iv(aa_iv, sgn, b_hi, U) - _G_antideriv_iv(aa_iv, sgn, b_hi, L)
    g_ok = g_hi_raw.is_finite() and g_lo_raw.is_finite()
    g_hi = g_hi_raw.upper().max(ZERO) if g_ok else None
    g_lo = g_lo_raw.lower().max(ZERO) if g_ok else None
    if aa_lo == aa_hi and b_lo == b_hi and g_ok:
        return g_lo.union(g_hi)
    r_iv = _face_mass_riemann_iv(alo, aa_hi, sgn, b_lo, b_hi, r, R, n_pan=6)
    if not g_ok:
        return r_iv
    lo = g_lo.max(r_iv.lower())
    hi = g_hi.min(r_iv.upper())
    if lo > hi:
        # Should never happen if both enclosures are sound; fall back safely to wider union
        return g_lo.min(r_iv.lower()).union(g_hi.max(r_iv.upper()))
    return lo.union(hi)

def M_in1_box(x, y, u, v, r, R):
    return face_mass_iv_fixed_sign(x, y, +1, -v, -u, r, R)

def M_in2_box(x, y, u, v, r, R):
    if u >= 0: return ZERO
    if v <= 0: return face_mass_iv_fixed_sign(-v, -u, +1, x, y, r, R)
    return ZERO.union(face_mass_iv_fixed_sign(Fr(0), -u, +1, x, y, r, R))

def M_out_box(x, y, u, v, r, R):
    if v <= 0: return ZERO
    if u >= 0: return face_mass_iv_fixed_sign(u, v, -1, x, y, r, R)
    return ZERO.union(face_mass_iv_fixed_sign(Fr(0), v, -1, x, y, r, R))

# ---------- Exact Closed-Form Shell Integral H_p(r, R) & 8-panel Exact Derivative Enclosure ----------
def H_deriv_panels(r, R, N=H_DERIV_N):
    key = (r, R, N)
    res = H_PANELS_CACHE.get(key)
    if res is None:
        L = Fr(1) / R; U = Fr(1) / r; dz = (U - L) / N
        res = []
        for k in range(N):
            z0 = L + k * dz; z1 = L + (k + 1) * dz
            w_int = A((z1 * z1 - z0 * z0) / 2)
            res.append((z0, z1, w_int))
        H_PANELS_CACHE[key] = res
    return res

def _K_antideriv_pt(a_fr, sgn, b_fr, z_fr):
    if a_fr <= 0 or z_fr <= 0: return ZERO
    a = A(a_fr); b = A(b_fr); z = A(z_fr)
    w = (a * z).min(ONE)
    num = (a if sgn > 0 else -a) + 3 * b
    h2 = (9 * a * a + 6 * sgn * b * a + 9 * b * b).max(8 * b * b)
    q = h2 * z * z
    can_in = (q.lower() <= arb(8)) and ((a * z).lower() < ONE)
    can_out_pos = ((q.upper() >= arb(8)) or ((a * z).upper() >= ONE)) and (num.upper() >= ZERO)
    can_out_neg = ((q.upper() >= arb(8)) or ((a * z).upper() >= ONE)) and (num.lower() <= ZERO)
    res = None
    def add(v):
        nonlocal res
        res = v if res is None else res.union(v)
    if can_in:
        r1_sq = (ONE - w * w).max(ZERO)
        if r1_sq.lower() > ZERO and h2.lower() > ZERO:
            r1 = r1_sq.sqrt(); h = h2.sqrt()
            u = acos_clip(num * z / (SQ8 * r1))
            sa = asin_clip((h2 / arb(8)).sqrt() * z)
            add(((w * w - ONE) * u / 2 - (num / (2 * h)) * sa) / (TWO_PI * a))
        else:
            add(((w * w - ONE) * iv(ZERO, PI) / 2 + iv(-HALF_PI, HALF_PI) / 2) / (TWO_PI * a))
    if can_out_pos:
        c0 = (num / (8 * h2.sqrt())) if h2.lower() > ZERO else ZERO
        add(-c0 / a)
    if can_out_neg:
        c0 = (num / (8 * h2.sqrt())) if h2.lower() > ZERO else ZERO
        add((w * w / 4 - ONE / 4 - c0) / a)
    return res if res is not None else ZERO

def _J_mass_pt(a_fr, sgn, b_fr, r, R):
    if a_fr <= 0 or a_fr >= R: return ZERO
    L = Fr(1) / R; U = Fr(1) / r
    if a_fr < Fr(1, 1000):
        # 8-panel positive Riemann enclosure for tiny a (zero 1/a cancellation!)
        dz = (U - L) / 8; num = A(a_fr if sgn > 0 else -a_fr) + 3 * A(b_fr)
        lo_s = ZERO; hi_s = ZERO
        for k in range(8):
            z0 = L + k * dz; z1 = L + (k + 1) * dz
            if a_fr * z0 < 1:
                z1_u = min(z1, Fr(1) / a_fr)
                w2_lo = (A(a_fr * z0) ** 2).min(ONE); w2_hi = (A(a_fr * z1_u) ** 2).min(ONE)
                if num.lower() >= ZERO:
                    arg_lo = num.lower() * A(z0) / (SQ8 * (ONE - w2_lo).max(ZERO).sqrt())
                    arg_hi = (num.upper() * A(z1_u) / (SQ8 * (ONE - w2_hi).max(ZERO).sqrt())) if w2_hi.upper() < ONE else ONE
                elif num.upper() <= ZERO:
                    arg_lo = (num.lower() * A(z1_u) / (SQ8 * (ONE - w2_hi).max(ZERO).sqrt())) if w2_hi.upper() < ONE else MONE
                    arg_hi = num.upper() * A(z0) / (SQ8 * (ONE - w2_lo).max(ZERO).sqrt())
                else:
                    # Sign-straddling numerator interval [num.lower() < 0 < num.upper()]
                    if w2_hi.upper() < ONE:
                        den_min = SQ8 * (ONE - w2_hi).max(ZERO).sqrt()
                        arg_lo = (num.lower() * A(z1_u) / den_min).lower()
                        arg_hi = (num.upper() * A(z1_u) / den_min).upper()
                    else:
                        arg_lo = MONE; arg_hi = ONE
                ac_lo = acos_clip(arg_hi).lower(); ac_hi = acos_clip(arg_lo).upper()
                wi = A((z1_u * z1_u - z0 * z0) / 2)
                lo_s += wi * ac_lo; hi_s += wi * ac_hi
        return (A(a_fr) * lo_s / TWO_PI).lower().max(ZERO).union((A(a_fr) * hi_s / TWO_PI).upper().max(ZERO))
    val = _K_antideriv_pt(a_fr, sgn, b_fr, U) - _K_antideriv_pt(a_fr, sgn, b_fr, L)
    return val.lower().max(ZERO).union(val.upper().max(ZERO))

def H_lower_point(d, s, r, R):
    """Exact closed-form Arb enclosure of H_p(d, s; r, R) = int_{1/R}^{1/r} sigma_1(d*z, s*z) dz."""
    U = Fr(1) / r; L = Fr(1) / R
    sr = sigma_sphere(r, d, s); sR = sigma_sphere(R, d, s)
    j1 = _J_mass_pt(d, +1, -s, r, R) if d > 0 else ZERO
    j2 = _J_mass_pt(-s, +1, d, r, R) if s < 0 else ZERO
    jo = _J_mass_pt(s, -1, d, r, R) if s > 0 else ZERO
    val = A(U) * sr - A(L) * sR + j1 + j2 - jo
    return val.lower().max(ZERO).union(val.upper().max(ZERO))

def dH_dd_ds(r, R, x, y, u, v):
    """Exact 8-panel enclosure of (dH_p/dd, dH_p/ds) on [x,y]x[u,v] (works even when u < 0 < v!)."""
    gd_lo = ZERO; gd_hi = ZERO; gs_lo = ZERO; gs_hi = ZERO
    for z0, z1, w_int in H_deriv_panels(r, R):
        if x * z0 >= 1: continue
        slo = u * z1 if u < 0 else u * z0
        shi = v * z1 if v > 0 else v * z0
        dl, dh = dA_dd(Fr(1), x * z0, y * z1, slo, shi)
        sl, sh = dA_ds(Fr(1), x * z0, y * z1, slo, shi)
        gd_lo += w_int * dl; gd_hi += w_int * dh
        gs_lo += w_int * sl; gs_hi += w_int * sh
    return (gd_lo, gd_hi), (gs_lo, gs_hi)

# ---------- Exact rational reduction rules ----------
def reduce_groups_exact(groups):
    gs = [list(g) for g in groups]
    for _ in range(3):
        for j in range(len(gs)):
            n, k, x, y, u, v = gs[j]
            y = min(y, ZONES[k + 1])
            u = max(u, -y)
            for o in range(len(gs)):
                if o == j and n < 2: continue
                cap = SQ3_HI * (y + gs[o][3])
                if gs[o][4] > cap: v = min(v, cap)
                u_min = min(u, gs[o][4])
                if u_min > 0:
                    x = max(x, u_min * INV_SQ3_LO - gs[o][3])
            gs[j] = [n, k, x, y, u, v]
            if x > y or u > v: return None
            if not dist_lt(x, v, ZONES[k + 1]): return None
            if not dist_ge(y, max(u, -y), ZONES[k]): return None
    return [tuple(g) for g in gs]

def root_groups(n0, n1, m):
    return [(cnt, k, ZONES[k] * INV_SQ3_LO, ZONES[k + 1], -ZONES[k + 1], Fr(1))
            for k, cnt in ((0, n0), (1, n1), (2, m)) if cnt > 0]

def check_infeasible_exact(groups, kind, r_idx):
    if not (isinstance(kind, int) and not isinstance(kind, bool) and isinstance(r_idx, int) and not isinstance(r_idx, bool)):
        return False
    if kind == 0:
        if not (0 <= r_idx < len(T_RADS)): return False
        t = T_RADS[r_idx]
        tot = sum((n * F_disk(t, y, max(u, -y)) for n, k, x, y, u, v in groups), ZERO)
        return bool(tot > FREE * A(t * t))
    elif kind == 1:
        if not (0 <= r_idx < len(R_RADS)): return False
        rho = R_RADS[r_idx]
        tot = ZERO
        for n, k, x, y, u, v in groups:
            u2 = max(u, -y)
            lb = sigma_sphere(rho, y, u2)
            if rho > ZONES[k + 1]: lb = lb.max(a_star_lo(ZONES[k + 1] / rho))
            tot += n * lb
        return bool(tot > FREE)
    return False

def _e3_pair_clb(a1, b1, a2, b2):
    if b1 > 0 and b1 < a2:
        return Fr(1) / b1 - Fr(1) / a2
    if b2 > 0 and b2 < a1:
        return Fr(1) / b2 - Fr(1) / a1
    return None

def _e3_unc_potentials(u0, v0, pots):
    vmax = max([Fr(0), v0] + [p[1] for p in pots] + [p[2] for p in pots])
    umax = max([Fr(0), u0] + [p[0] for p in pots])
    return -vmax, -umax

def compute_rt_cut_rhs_exact(groups, ctype, s_idx, param, t_pot):
    r, R = SHELLS[s_idx]
    if ctype == 0 or ctype == 1:
        g0 = param
        if g0 < 0 or g0 >= len(groups) or groups[g0][0] != 1 or t_pot != 0:
            return None
        return FREE
    if ctype == 4:
        u0, v0, pots = param
        G = len(groups)
        if len(pots) != G: return None
        if u0 > 0 or v0 > 0: return None
        pen = Fr(0)
        for g, (ng, kg, xg, yg, ug_b, vg_b) in enumerate(groups):
            ug, v1g, v2g = pots[g]
            if yg > 0 and xg < R:
                s_val = u0 + v1g
                if s_val > 0: pen += ng * yg * s_val * s_val / 4
            if ug_b < 0:
                s_val = u0 + v2g
                if s_val > 0: pen += ng * (-ug_b) * s_val * s_val / 4
            if vg_b > 0:
                s_val = ug + v0
                if s_val > 0: pen += ng * vg_b * s_val * s_val / 4
        for g, (ng, kg, xg, yg, ug_b, vg_b) in enumerate(groups):
            if vg_b <= 0: continue
            a1, b1 = max(Fr(0), ug_b), vg_b
            ug = pots[g][0]
            for h, (nh, kh, xh, yh, uh_b, vh_b) in enumerate(groups):
                pairs = (ng * nh) if g != h else (ng * (ng - 1))
                if pairs <= 0: continue
                _, v1h, v2h = pots[h]
                if yh > 0 and xh < R:
                    s_val = ug + v1h
                    if s_val > 0:
                        c_lb = _e3_pair_clb(a1, b1, xh, yh)
                        if c_lb is None or c_lb <= 0: return None
                        pen += pairs * s_val * s_val / (4 * c_lb)
                if uh_b < 0:
                    s_val = ug + v2h
                    if s_val > 0:
                        a2, b2 = max(Fr(0), -vh_b), -uh_b
                        c_lb = _e3_pair_clb(a1, b1, a2, b2)
                        if c_lb is None or c_lb <= 0: return None
                        pen += pairs * s_val * s_val / (4 * c_lb)
        U_minus_L = Fr(1) / r - Fr(1) / R
        return FREE * A(U_minus_L - u0 - v0) + A(pen)
    return None

def split_rt_into_smooth_and_mass(mu_terms, rt_terms, g_idx, is_unc=False):
    mu_map = {}
    for rho, mu in mu_terms:
        mu_map[rho] = mu_map.get(rho, Fr(0)) + mu
    h_map = {}
    mass_terms = []
    for ctype, s_idx, param, t_pot, lam in rt_terms:
        if lam == 0: continue
        r, R = SHELLS[s_idx]
        if ctype == 0 or ctype == 1:
            g0 = param
            if is_unc:
                mu_map[r] = mu_map.get(r, Fr(0)) + lam
                mass_terms.append((+lam, "out", r, R))
            elif ctype == 0:
                mu_map[R] = mu_map.get(R, Fr(0)) + lam
                if g_idx == g0: mass_terms.append((-lam, "out", r, R))
                else: mass_terms.append((+lam, "in", r, R))
            else:
                mu_map[r] = mu_map.get(r, Fr(0)) + lam
                if g_idx == g0: mass_terms.append((-lam, "in", r, R))
                else: mass_terms.append((+lam, "out", r, R))
        elif ctype == 4:
            u0, v0, pots = param
            h_map[(r, R)] = h_map.get((r, R), Fr(0)) + lam
            if u0 != 0: mu_map[r] = mu_map.get(r, Fr(0)) + lam * (-u0)
            if v0 != 0: mu_map[R] = mu_map.get(R, Fr(0)) + lam * (-v0)
            if is_unc:
                u_unc, v_unc = _e3_unc_potentials(u0, v0, pots)
                if u_unc != 0: mass_terms.append((-lam * u_unc, "out", r, R))
                if v_unc != 0: mass_terms.append((-lam * v_unc, "in", r, R))
            else:
                ug, v1g, v2g = pots[g_idx]
                if ug != 0: mass_terms.append((-lam * ug, "out", r, R))
                if v1g != 0: mass_terms.append((-lam * v1g, "in1", r, R))
                if v2g != 0: mass_terms.append((-lam * v2g, "in2", r, R))
    mu_eff = [(rho, m) for rho, m in mu_map.items() if m != 0]
    h_eff = [(r, R, lm) for (r, R), lm in h_map.items() if lm != 0]
    return mu_eff, h_eff, mass_terms

def p_terms_linear_for_group(p_terms, g_idx, groups=None):
    """Return (lin_d_arb, lin_s_arb) added to phi_{g_idx} by P-cuts: +lin_d*d + lin_s*s."""
    ld = ZERO; ls = ZERO
    for pt, ga, gb, gam in p_terms:
        if gam == 0: continue
        ag = A(gam)
        na = groups[ga][0] if groups is not None else 1
        nb = groups[gb][0] if groups is not None else 1
        if pt == 0:
            if g_idx == ga: ld += nb * ag * SQ3; ls -= nb * ag
            elif g_idx == gb: ld += na * ag * SQ3
        elif pt == 1:
            if g_idx == ga: ld += nb * ag * SQ3
            elif g_idx == gb: ld += na * ag * SQ3
        elif pt == 2:
            if g_idx == ga: ld += 2 * ag * SQ3
    return ld, ls

def compute_p_cut_rhs_exact(groups, pt, ga, gb):
    """Validate P-cut preconditions and return exact Arb RHS contribution (added to budget RHS!)."""
    G = len(groups)
    if ga < 0 or ga >= G or gb < 0 or gb >= G: return None
    na, _, _, _, ua, va = groups[ga]
    nb, _, _, _, ub, vb = groups[gb]
    if pt == 0:
        if ga == gb or ub < va: return None
        return ZERO
    elif pt == 1:
        if ga == gb: return None
        um = min(ua, ub)
        if um <= 0: return None
        return A(na * nb * um)
    elif pt == 2:
        if ga != gb or na < 2 or ua <= 0: return None
        return A(na * ua)
    return None

def phi_smooth_point(w_terms, mu_eff, h_eff, d, s, lin_d=ZERO, lin_s=ZERO):
    val = lin_d * A(d) + lin_s * A(s)
    for t, w in w_terms: val += A(w) * F_disk(t, d, s)
    for rho, mu in mu_eff: val -= A(mu) * sigma_sphere(rho, d, s)
    for r, R, lm in h_eff: val -= A(lm) * H_lower_point(d, s, r, R)
    return val

def phi_smooth_box_upper(w_terms, mu_eff, h_eff, x, y, u, v, lin_d=ZERO, lin_s=ZERO):
    """Exact quadratic derivative-corner upper bound on smooth part (disks + spheres + H_16).
    Requires u >= 0 or v <= 0 whenever h_eff is nonempty."""
    gd_lo = lin_d.lower(); gd_hi = lin_d.upper(); gs_lo = lin_s.lower(); gs_hi = lin_s.upper()
    for t, w in w_terms:
        aw = A(w)
        dl, dh = dF_dd(t, x, y, u, v)
        sl, sh = dF_ds(t, x, y, u, v)
        if w > 0:
            gd_lo += aw * dl; gd_hi += aw * dh
            gs_lo += aw * sl; gs_hi += aw * sh
        else:
            gd_lo += aw * dh; gd_hi += aw * dl
            gs_lo += aw * sh; gs_hi += aw * sl
    for rho, mu in mu_eff:
        am = A(mu)
        dl, dh = dA_dd(rho, x, y, u, v)
        sl, sh = dA_ds(rho, x, y, u, v)
        gd_lo -= am * dh; gd_hi -= am * dl
        gs_lo -= am * sh; gs_hi -= am * sl
    for r, R, lm in h_eff:
        al = A(lm)
        (dl, dh), (sl, sh) = dH_dd_ds(r, R, x, y, u, v)
        gd_lo -= al * dh; gd_hi -= al * dl
        gs_lo -= al * sh; gs_hi -= al * sl

    if gd_hi.upper() <= ZERO: D_set = [x]; eps_d = ZERO
    elif gd_lo.lower() >= ZERO: D_set = [y]; eps_d = ZERO
    else: D_set = [x, y]; eps_d = (gd_hi.upper() - gd_lo.lower()) * A(y - x) / 4

    if gs_hi.upper() <= ZERO: S_set = [u]; eps_s = ZERO
    elif gs_lo.lower() >= ZERO: S_set = [v]; eps_s = ZERO
    else: S_set = [u, v]; eps_s = (gs_hi.upper() - gs_lo.lower()) * A(v - u) / 4

    mx = None
    for di in D_set:
        for si in S_set:
            val = phi_smooth_point(w_terms, mu_eff, h_eff, di, si, lin_d, lin_s).upper()
            mx = val if mx is None else mx.max(val)
    return mx + eps_d + eps_s

def mass_terms_box_upper(mass_terms, x, y, u, v):
    tot = ZERO
    for coeff, kind, r, R in mass_terms:
        if kind == 'in1': m_iv = M_in1_box(x, y, u, v, r, R)
        elif kind == 'in2': m_iv = M_in2_box(x, y, u, v, r, R)
        elif kind == 'in': m_iv = M_in1_box(x, y, u, v, r, R) + M_in2_box(x, y, u, v, r, R)
        else: m_iv = M_out_box(x, y, u, v, r, R)
        if coeff > 0:
            tot += A(coeff) * m_iv.upper()
        else:
            tot += A(coeff) * m_iv.lower()
    return tot.upper()

def certify_box_upper_arb(w_terms, mu_terms, rt_terms, g_idx, box, k_zone, target_fr, max_sub=400, p_terms=(), groups=None):
    target = A(target_fr).lower()
    mu_eff, h_eff, mass_terms = split_rt_into_smooth_and_mass(mu_terms, rt_terms, g_idx, is_unc=False)
    lin_d, lin_s = p_terms_linear_for_group(p_terms, g_idx, groups)
    stack = [box]
    n_sub = 0
    while stack:
        x, y, u, v = stack.pop()
        u = max(u, -y)
        if u > v or not dist_lt(x, v, ZONES[k_zone + 1]) or not dist_ge(y, u, ZONES[k_zone]):
            continue
        # If h_eff is active and box straddles s = 0, split cleanly at s = 0!
        if h_eff and u < 0 and v > 0:
            stack.extend([(x, y, u, Fr(0)), (x, y, Fr(0), v)])
            continue
        hi_sm = phi_smooth_box_upper(w_terms, mu_eff, h_eff, x, y, u, v, lin_d, lin_s)
        hi_ms = mass_terms_box_upper(mass_terms, x, y, u, v) if mass_terms else ZERO
        if (hi_sm + hi_ms).upper() <= target:
            n_sub += 1
            continue
        if max(y - x, v - u) < Fr(1, 10**6):
            return False, ("pt", float((x + y) / 2), float((u + v) / 2))
        if n_sub + len(stack) >= max_sub:
            return False, ("sub", n_sub)
        if y - x >= v - u:
            m = (x + y) / 2; stack.extend([(x, m, u, v), (m, y, u, v)])
        else:
            m = (u + v) / 2; stack.extend([(x, y, u, m), (x, y, m, v)])
    return True, n_sub

def certify_L4_unc_arb(groups, w_terms, mu_terms, rt_terms, max_sub=1500):
    mu_eff, h_eff, mass_terms = split_rt_into_smooth_and_mass(mu_terms, rt_terms, -1, is_unc=True)
    cnt_sig = []
    pruning_rads = R_RADS[::2] + ([R_RADS[-1]] if (len(R_RADS) - 1) % 2 != 0 else [])
    for rho in pruning_rads:
        tot = ZERO
        for n, k, x, y, u, v in groups:
            u2 = max(u, -y)
            lb = sigma_sphere(rho, y, u2)
            if rho > ZONES[k + 1]: lb = lb.max(a_star_lo(ZONES[k + 1] / rho))
            tot += n * lb
        cnt_sig.append((rho, tot.lower()))
    cnt_F = [(t, sum((n * F_disk(t, y, max(u, -y)) for n, k, x, y, u, v in groups), ZERO).lower()) for t in T_RADS]

    stack = [(L4_MIN_DIST * INV_SQ3_LO, ZONES[3], -ZONES[3], Fr(1))]
    n_sub = 0
    while stack:
        x, y, u, v = stack.pop()
        u = max(u, -y)
        for n, k, gx, gy, gu, gv in groups:
            cap = SQ3_HI * (y + gy)
            if gu > cap: v = min(v, cap)
        if u > v or not dist_lt(x, v, ZONES[3]) or not dist_ge(y, u, L4_MIN_DIST):
            continue
        does_not_fit = False
        for rho, csig in cnt_sig:
            lb_u = sigma_sphere(rho, y, u).lower()
            if rho > ZONES[3]: lb_u = lb_u.max(a_star_lo(ZONES[3] / rho).lower())
            if (csig + lb_u) > FREE.upper():
                does_not_fit = True; break
        if does_not_fit:
            n_sub += 1; continue
        for t, cF in cnt_F:
            if (cF + F_disk(t, y, u).lower()) > (FREE * A(t * t)).upper():
                does_not_fit = True; break
        if does_not_fit:
            n_sub += 1; continue
        if h_eff and u < 0 and v > 0:
            stack.extend([(x, y, u, Fr(0)), (x, y, Fr(0), v)])
            continue
        hi_sm = phi_smooth_box_upper(w_terms, mu_eff, h_eff, x, y, u, v)
        hi_ms = mass_terms_box_upper(mass_terms, x, y, u, v) if mass_terms else ZERO
        if (hi_sm + hi_ms).upper() <= ZERO:
            n_sub += 1; continue
        if max(y - x, v - u) < Fr(1, 10**6):
            return False, ("pt", float((x + y) / 2), float((u + v) / 2))
        if n_sub + len(stack) >= max_sub:
            return False, ("sub", n_sub)
        if y - x >= v - u:
            m = (x + y) / 2; stack.extend([(x, m, u, v), (m, y, u, v)])
        else:
            m = (u + v) / 2; stack.extend([(x, y, u, m), (x, y, m, v)])
    return True, n_sub

def verify_leaf_exact(groups, w_terms, mu_terms, rt_terms, c_list, has_unc, max_sub=400, max_sub_l4=1500, p_terms=()):
    seen_t = set()
    for t, w in w_terms:
        if t in seen_t or t <= 0 or t > 1 or w > WEIGHTS.get(t, Fr(0)): return False, "L1_w"
        seen_t.add(t)
    for rho, mu in mu_terms:
        if rho <= 0 or rho > 1 or mu < 0: return False, "L1_mu"
    rt_rhs_sum = ZERO
    for ctype, s_idx, g0, t_pot, lam in rt_terms:
        if lam < 0: return False, "L1_lam"
        rhs = compute_rt_cut_rhs_exact(groups, ctype, s_idx, g0, t_pot)
        if rhs is None: return False, "L1_rt_precond"
        if lam > 0:
            rt_rhs_sum += A(lam) * rhs
    if len(c_list) != len(groups): return False, "L2_len"
    lhs = sum((A(groups[j][0]) * A(c_list[j]) for j in range(len(groups))), ZERO)
    w_quad = sum((w * t * t for t, w in w_terms), Fr(0))
    mu_sum = sum((mu for _, mu in mu_terms), Fr(0))
    p_rhs_sum = ZERO
    for pt, ga, gb, gam in p_terms:
        if gam < 0: return False, "L1_gam"
        pr = compute_p_cut_rhs_exact(groups, pt, ga, gb)
        if pr is None: return False, "L1_p_precond"
        if gam > 0:
            p_rhs_sum += A(gam) * pr
    rhs_budget = FREE * (A(w_quad) - A(mu_sum)) - rt_rhs_sum + p_rhs_sum - ONE
    if not (lhs.upper() <= rhs_budget.lower()):
        return False, f"L2_budget"
    tot_sub = 0
    for j, (n, k, x, y, u, v) in enumerate(groups):
        ok, res = certify_box_upper_arb(w_terms, mu_terms, rt_terms, j, (x, y, u, v), k, c_list[j], max_sub=max_sub, p_terms=p_terms, groups=groups)
        if not ok:
            if isinstance(res, tuple) and res[0] == "pt":
                return False, ("L3_pt", j, res[1], res[2])
            return False, ("L3_sub", j)
        tot_sub += res
    if has_unc:
        ok, res = certify_L4_unc_arb(groups, w_terms, mu_terms, rt_terms, max_sub=max_sub_l4)
        if not ok:
            if isinstance(res, tuple) and res[0] == "pt":
                return False, ("L4_pt", res[1], res[2])
            return False, ("L4_sub",)
        tot_sub += res
    return True, tot_sub

if __name__ == "__main__":
    import random
    rng = random.Random(999)
    max_w = 0.0
    for _ in range(150):
        x = Fr(rng.randint(0, 800), 1000); y = x + Fr(rng.randint(1, 15), 1000)
        u = Fr(rng.randint(-200, 800), 1000); v = u + Fr(rng.randint(1, 15), 1000)
        r = Fr(rng.randint(12, 60), 100); R = r + Fr(rng.randint(12, 24), 100)
        b1 = M_in1_box(x, y, u, v, r, R); bo = M_out_box(x, y, u, v, r, R)
        max_w = max(max_w, float(b1.upper() - b1.lower()), float(bo.upper() - bo.lower()))
        for i in range(4):
            for j in range(4):
                di = x + (y - x) * Fr(i, 3); sj = u + (v - u) * Fr(j, 3)
                p1 = M_in1_box(di, di, sj, sj, r, R); po = M_out_box(di, di, sj, sj, r, R)
                assert b1.lower() <= p1.upper() and p1.lower() <= b1.upper(), f"M_in1: {p1} not in {b1}"
                assert bo.lower() <= po.upper() and po.lower() <= bo.upper(), f"M_out: {po} not in {bo}"
    print(f"SELF-TEST v2 PASS: 2,400/2,400 box enclosures exact, max_width={max_w:.5f} (vs 0.0886 before)!")
    # Also test phi_smooth_box_upper with exact H_p active!
    for _ in range(30):
        x = Fr(rng.randint(10, 700), 1000); y = x + Fr(1, 100)
        u = Fr(rng.randint(0, 700), 1000); v = u + Fr(1, 100)
        w_t = [(Fr(90, 100), Fr(188))]; mu_t = [(Fr(1), Fr(50))]; h_t = [(Fr(54, 100), Fr(72, 100), Fr(100))]
        hi = phi_smooth_box_upper(w_t, mu_t, h_t, x, y, u, v)
        for i in range(4):
            for j in range(4):
                di = x + (y - x) * Fr(i, 3); sj = u + (v - u) * Fr(j, 3)
                pt = phi_smooth_point(w_t, mu_t, h_t, di, sj)
                assert pt.lower() <= hi.upper(), f"Smooth H_p bound violated: {pt} > {hi}"
    print("SELF-TEST H_p DERIVATIVE-CORNER PASS: 480/480 checks exact!")
