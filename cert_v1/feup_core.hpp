#pragma once
// Hardware FE_UPWARD directed-rounding interval geometry engine for Track T4 (Tao 102a).
// Compile ONLY with: -O2 -std=c++17 -frounding-math -ffp-contract=off (NO -ffast-math, NO FMA).
// Arithmetic Contract:
//   - Requires IEEE-754 binary64 arithmetic with hardware FE_UPWARD directed rounding
//     (verified on entry via ensure_fe_upward() and checked via fegetround() == FE_UPWARD
//     after global verification and on every thread/function exit).
//   - Zero fused multiply-add/subtract instructions (verified by objdump -d) and zero
//     calls to libm std::asin / std::acos (verified by nm -u).
//   - All rational inputs from JSON are finite arbitrary-precision BigInt rationals with
//     positive denominators; binary exponent scaling is bounds-checked to [-900, 900].
#pragma STDC FENV_ACCESS ON
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <limits>
#include <algorithm>
#include <vector>
#include <array>
#include <stdexcept>
#include <string>
#include <utility>

namespace feup {

inline void ensure_fe_upward() {
    if (std::fegetround() != FE_UPWARD) {
        if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
            throw std::runtime_error("FE_UPWARD rounding mode unavailable!");
        }
    }
    volatile double a = 1.0, b = 3.0;
    volatile double q = a / b;
    if (!(q * b > 1.0)) throw std::runtime_error("FE_UPWARD hardware self-test failed!");
    // Runtime self-test of sticky IEEE-754 exception flags (FE_OVERFLOW, FE_INVALID, FE_DIVBYZERO):
    std::feclearexcept(FE_ALL_EXCEPT);
    volatile double big = 1e308, z = 0.0, one = 1.0;
    volatile double ovf = big * big;
    if (!std::fetestexcept(FE_OVERFLOW) || !std::isinf(ovf))
        throw std::runtime_error("FE_OVERFLOW hardware self-test failed!");
    volatile double nan_v = z * ovf;
    if (!std::fetestexcept(FE_INVALID) || !std::isnan(nan_v))
        throw std::runtime_error("FE_INVALID hardware self-test failed!");
    volatile double dz = one / z;
    if (!std::fetestexcept(FE_DIVBYZERO) || !std::isinf(dz))
        throw std::runtime_error("FE_DIVBYZERO hardware self-test failed!");
    std::feclearexcept(FE_ALL_EXCEPT);
}

// Arbitrary-precision exact integer (base 2^32, little-endian) for zero-overflow exact rationals
struct BigInt {
    bool neg = false;
    std::vector<uint32_t> d;
    void norm() {
        while (!d.empty() && d.back() == 0) d.pop_back();
        if (d.empty()) neg = false;
    }
    bool is_zero() const { return d.empty(); }
    BigInt() = default;
    BigInt(int64_t v) {
        uint64_t u;
        if (v < 0) { neg = true; u = (uint64_t)(-(v + 1)) + 1ULL; }
        else u = (uint64_t)v;
        while (u) { d.push_back((uint32_t)(u & 0xFFFFFFFFULL)); u >>= 32; }
    }
    static BigInt from_dec(const std::string& s, size_t start, size_t end) {
        BigInt r;
        size_t p = start;
        bool ng = false;
        if (p < end && s[p] == '-') { ng = true; ++p; }
        if (p >= end) throw std::runtime_error("BigInt bad decimal");
        while (p < end) {
            char c = s[p++];
            if (c < '0' || c > '9') throw std::runtime_error("BigInt bad digit");
            r.mul_add_small(10U, (uint32_t)(c - '0'));
        }
        r.neg = ng;
        r.norm();
        return r;
    }
    void mul_add_small(uint32_t m, uint32_t add) {
        uint64_t carry = add;
        for (size_t i = 0; i < d.size(); ++i) {
            uint64_t cur = (uint64_t)d[i] * m + carry;
            d[i] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = cur >> 32;
        }
        if (carry) d.push_back((uint32_t)carry);
        norm();
    }
    uint32_t mod_small(uint32_t m) const {
        uint64_t rem = 0;
        for (size_t i = d.size(); i-- > 0;) rem = ((rem << 32) | d[i]) % m;
        return (uint32_t)rem;
    }
    void div_small(uint32_t m) {
        uint64_t rem = 0;
        for (size_t i = d.size(); i-- > 0;) {
            uint64_t cur = (rem << 32) | d[i];
            d[i] = (uint32_t)(cur / m);
            rem = cur % m;
        }
        norm();
    }
    int ctz_words_bits() const {
        if (d.empty()) return 0;
        size_t w = 0;
        while (w < d.size() && d[w] == 0) ++w;
        uint32_t x = d[w];
        int b = 0;
        while ((x & 1U) == 0U) { x >>= 1; ++b; }
        return (int)(w * 32) + b;
    }
    bool has_low_bits(int bits) const {
        if (bits <= 0 || d.empty()) return false;
        size_t full_w = (size_t)(bits / 32);
        int rem_b = bits % 32;
        for (size_t i = 0; i < full_w && i < d.size(); ++i)
            if (d[i] != 0) return true;
        if (rem_b > 0 && full_w < d.size()) {
            uint32_t mask = (1U << rem_b) - 1U;
            if ((d[full_w] & mask) != 0) return true;
        }
        return false;
    }
    std::string to_dec_abs() const {
        if (d.empty()) return "0";
        BigInt tmp = *this; tmp.neg = false;
        std::string s;
        while (!tmp.is_zero()) {
            s.push_back((char)('0' + tmp.mod_small(10U)));
            tmp.div_small(10U);
        }
        std::reverse(s.begin(), s.end());
        return s;
    }
    void shr(int bits) {
        if (bits <= 0 || d.empty()) return;
        size_t ws = (size_t)(bits / 32);
        int bs = bits % 32;
        if (ws >= d.size()) { d.clear(); neg = false; return; }
        if (ws > 0) d.erase(d.begin(), d.begin() + ws);
        if (bs > 0) {
            uint32_t carry = 0;
            for (size_t i = d.size(); i-- > 0;) {
                uint32_t nc = d[i] << (32 - bs);
                d[i] = (d[i] >> bs) | carry;
                carry = nc;
            }
        }
        norm();
    }
    int64_t to_i64() const {
        if (d.empty()) return 0;
        if (d.size() > 2) throw std::runtime_error("BigInt to_i64 overflow");
        uint64_t u = d[0];
        if (d.size() == 2) u |= ((uint64_t)d[1] << 32);
        if (neg) {
            if (u > (uint64_t)INT64_MAX + 1ULL) throw std::runtime_error("BigInt to_i64 underflow");
            return (u == (uint64_t)INT64_MAX + 1ULL) ? INT64_MIN : -(int64_t)u;
        }
        if (u > (uint64_t)INT64_MAX) throw std::runtime_error("BigInt to_i64 overflow");
        return (int64_t)u;
    }
    static int cmp_abs(const BigInt& a, const BigInt& b) {
        if (a.d.size() != b.d.size()) return a.d.size() < b.d.size() ? -1 : 1;
        for (size_t i = a.d.size(); i-- > 0;)
            if (a.d[i] != b.d[i]) return a.d[i] < b.d[i] ? -1 : 1;
        return 0;
    }
    static BigInt add_abs(const BigInt& a, const BigInt& b) {
        BigInt r;
        size_t n = std::max(a.d.size(), b.d.size());
        r.d.resize(n);
        uint64_t carry = 0;
        for (size_t i = 0; i < n; ++i) {
            uint64_t s = carry + (i < a.d.size() ? a.d[i] : 0ULL) + (i < b.d.size() ? b.d[i] : 0ULL);
            r.d[i] = (uint32_t)(s & 0xFFFFFFFFULL);
            carry = s >> 32;
        }
        if (carry) r.d.push_back((uint32_t)carry);
        return r;
    }
    static BigInt sub_abs(const BigInt& a, const BigInt& b) {
        // assumes |a| >= |b|
        BigInt r;
        r.d.resize(a.d.size());
        int64_t borrow = 0;
        for (size_t i = 0; i < a.d.size(); ++i) {
            int64_t s = (int64_t)a.d[i] - (i < b.d.size() ? (int64_t)b.d[i] : 0LL) - borrow;
            if (s < 0) { s += (1LL << 32); borrow = 1; } else borrow = 0;
            r.d[i] = (uint32_t)s;
        }
        r.norm();
        return r;
    }
    static BigInt mul_abs(const BigInt& a, const BigInt& b) {
        if (a.is_zero() || b.is_zero()) return BigInt();
        BigInt r;
        r.d.assign(a.d.size() + b.d.size(), 0);
        for (size_t i = 0; i < a.d.size(); ++i) {
            uint64_t carry = 0, ai = a.d[i];
            for (size_t j = 0; j < b.d.size(); ++j) {
                uint64_t cur = r.d[i + j] + ai * b.d[j] + carry;
                r.d[i + j] = (uint32_t)(cur & 0xFFFFFFFFULL);
                carry = cur >> 32;
            }
            size_t k = i + b.d.size();
            while (carry) {
                uint64_t cur = r.d[k] + carry;
                r.d[k] = (uint32_t)(cur & 0xFFFFFFFFULL);
                carry = cur >> 32;
                ++k;
            }
        }
        r.norm();
        return r;
    }
    BigInt operator-() const { BigInt r = *this; if (!r.is_zero()) r.neg = !r.neg; return r; }
    // Scaled positive enclosure: returns {mlo, hi} enclosing |this| * 2^(-shift) with shift = max(0, (k-2)*32)
    void abs_scaled_bounds(double& lo_out, double& hi_out, int& shift_out) const {
        if (d.empty()) { lo_out = 0.0; hi_out = 0.0; shift_out = 0; return; }
        size_t k = d.size();
        if (k == 1) { lo_out = (double)d[0]; hi_out = (double)d[0]; shift_out = 0; return; }
        double top32 = (double)d[k - 1] * 4294967296.0; // bit-exact (<= 32 bits * 2^32)
        double bot32 = (double)d[k - 2];                // bit-exact (<= 32 bits)
        // Under FE_UPWARD: hi_s >= top32 + bot32, -mlo_s <= top32 + bot32
        volatile double vh = top32 + bot32;
        volatile double vmlo = (-top32) + (-bot32);
        bool tail_nz = false;
        for (size_t i = 0; i + 2 < k; ++i) if (d[i] != 0) { tail_nz = true; break; }
        if (tail_nz) vh = vh + 1.0;
        lo_out = -vmlo;
        hi_out = vh;
        shift_out = (int)(k - 2) * 32;
    }
};
inline bool operator==(const BigInt& a, const BigInt& b) { return a.neg == b.neg && a.d == b.d; }
inline bool operator!=(const BigInt& a, const BigInt& b) { return !(a == b); }
inline bool operator<(const BigInt& a, const BigInt& b) {
    if (a.neg != b.neg) return a.neg;
    int c = BigInt::cmp_abs(a, b);
    return a.neg ? (c > 0) : (c < 0);
}
inline bool operator<=(const BigInt& a, const BigInt& b) { return !(b < a); }
inline bool operator>(const BigInt& a, const BigInt& b)  { return b < a; }
inline bool operator>=(const BigInt& a, const BigInt& b) { return !(a < b); }
inline BigInt operator+(const BigInt& a, const BigInt& b) {
    if (a.neg == b.neg) { BigInt r = BigInt::add_abs(a, b); r.neg = a.neg; r.norm(); return r; }
    int c = BigInt::cmp_abs(a, b);
    if (c == 0) return BigInt();
    if (c > 0) { BigInt r = BigInt::sub_abs(a, b); r.neg = a.neg; r.norm(); return r; }
    BigInt r = BigInt::sub_abs(b, a); r.neg = b.neg; r.norm(); return r;
}
inline BigInt operator-(const BigInt& a, const BigInt& b) { return a + (-b); }
inline BigInt operator*(const BigInt& a, const BigInt& b) {
    BigInt r = BigInt::mul_abs(a, b);
    r.neg = (a.neg != b.neg);
    r.norm();
    return r;
}

// Exact arbitrary-precision rational (zero overflow for any denominator size!)
struct Rat {
    BigInt n;
    BigInt d; // always > 0
    void reduce_small() {
        if (d.is_zero()) throw std::runtime_error("Rat division by zero");
        if (d.neg) { n = -n; d.neg = false; }
        if (n.is_zero()) { d = BigInt(1); return; }
        int sh = std::min(n.ctz_words_bits(), d.ctz_words_bits());
        if (sh > 0) { n.shr(sh); d.shr(sh); }
        while (n.mod_small(5U) == 0U && d.mod_small(5U) == 0U) { n.div_small(5U); d.div_small(5U); }
        while (n.mod_small(3U) == 0U && d.mod_small(3U) == 0U) { n.div_small(3U); d.div_small(3U); }
    }
    Rat() : n(0), d(1) {}
    Rat(int64_t num, int64_t den = 1) : n(num), d(den) { reduce_small(); }
    Rat(BigInt num, BigInt den = BigInt(1)) : n(std::move(num)), d(std::move(den)) { reduce_small(); }
    double to_double() const {
        if (n.is_zero()) return 0.0;
        double nl, nh, dl, dh; int ns, ds;
        n.abs_scaled_bounds(nl, nh, ns);
        d.abs_scaled_bounds(dl, dh, ds);
        double q = std::ldexp(0.5 * (nl + nh) / (0.5 * (dl + dh)), ns - ds);
        return n.neg ? -q : q;
    }
};
inline bool operator==(const Rat& a, const Rat& b) { return a.n * b.d == b.n * a.d; }
inline bool operator!=(const Rat& a, const Rat& b) { return !(a == b); }
inline bool operator<(const Rat& a, const Rat& b)  { return a.n * b.d < b.n * a.d; }
inline bool operator<=(const Rat& a, const Rat& b) { return a.n * b.d <= b.n * a.d; }
inline bool operator>(const Rat& a, const Rat& b)  { return b < a; }
inline bool operator>=(const Rat& a, const Rat& b) { return b <= a; }
inline Rat operator-(const Rat& a) { return Rat(-a.n, a.d); }
inline Rat operator+(const Rat& a, const Rat& b) { return Rat(a.n * b.d + b.n * a.d, a.d * b.d); }
inline Rat operator-(const Rat& a, const Rat& b) { return Rat(a.n * b.d - b.n * a.d, a.d * b.d); }
inline Rat operator*(const Rat& a, const Rat& b) { return Rat(a.n * b.n, a.d * b.d); }
inline Rat operator/(const Rat& a, const Rat& b) { return Rat(a.n * b.d, a.d * b.n); }

// Interval [lo, hi] stored as {mlo = -lo, hi} so EVERY bound is an upper bound under FE_UPWARD!
// Fail-closed contract: any nonfinite or unordered endpoint propagates quiet_NaN() and raises FE_INVALID.
inline double fmax_nan(double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b)) {
        std::feraiseexcept(FE_INVALID);
        return std::numeric_limits<double>::quiet_NaN();
    }
    return (a >= b) ? a : b;
}
inline double fmin_nan(double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b)) {
        std::feraiseexcept(FE_INVALID);
        return std::numeric_limits<double>::quiet_NaN();
    }
    return (a <= b) ? a : b;
}

struct Iv {
    double mlo; // >= -true_lo
    double hi;  // >= +true_hi
    inline double lo() const { return -mlo; }
    inline bool is_valid() const { return std::isfinite(mlo) && std::isfinite(hi) && (-mlo <= hi); }
    static inline Iv invalid() {
        std::feraiseexcept(FE_INVALID);
        double q = std::numeric_limits<double>::quiet_NaN();
        return {q, q};
    }
    static inline Iv point(double v) { return {-v, v}; }
    static inline Iv from_bounds(double l, double h) { return {-l, h}; }
    static inline Iv from_rat(const Rat& r) {
        if (r.n.is_zero()) return {0.0, 0.0};
        double nl, nh, dl, dh; int ns, ds;
        r.n.abs_scaled_bounds(nl, nh, ns);
        r.d.abs_scaled_bounds(dl, dh, ds);
        // Positive |r| in [nl/dh, nh/dl] * 2^(ns - ds), computed strictly under FE_UPWARD!
        volatile double hi_q = nh / dl;
        volatile double mlo_q = (-nl) / dh; // >= -(nl / dh) under FE_UPWARD!
        int diff = ns - ds;
        if (diff < -900 || diff > 900) throw std::runtime_error("Rat exponent out of exact ldexp range");
        double hi_s = std::ldexp(hi_q, diff);
        double mlo_s = std::ldexp(mlo_q, diff);
        Iv res = r.n.neg ? Iv{hi_s, mlo_s} : Iv{mlo_s, hi_s};
        if (!res.is_valid()) return invalid();
        return res;
    }
    static inline Iv rat(int64_t num, int64_t den) { return from_rat(Rat(num, den)); }
};

// Inner arithmetic relies on runtime-proven sticky IEEE-754 hardware flags (FE_OVERFLOW |
// FE_INVALID | FE_DIVBYZERO), checked on every leaf/case/global boundary together with Iv::is_valid().
inline Iv operator+(const Iv& a, const Iv& b) { return {a.mlo + b.mlo, a.hi + b.hi}; }
inline Iv operator-(const Iv& a) { return {a.hi, a.mlo}; }
inline Iv operator-(const Iv& a, const Iv& b) { return {a.mlo + b.hi, a.hi + b.mlo}; }

inline Iv operator*(const Iv& a, const Iv& b) {
    double al = -a.mlo, ah = a.hi, bl = -b.mlo, bh = b.hi;
    double p1 = al * bl, p2 = al * bh, p3 = ah * bl, p4 = ah * bh;
    double hi = std::max(std::max(p1, p2), std::max(p3, p4));
    double m1 = a.mlo * bl, m2 = a.mlo * bh, m3 = (-ah) * bl, m4 = (-ah) * bh;
    double mlo = std::max(std::max(m1, m2), std::max(m3, m4));
    return {mlo, hi};
}
inline Iv operator*(double c, const Iv& a) { return Iv::point(c) * a; }

inline Iv inv_pos(const Iv& b) {
    if (!(-b.mlo > 0.0)) return Iv::invalid();
    volatile double one = 1.0, mone = -1.0;
    double hi = one / (-b.mlo);
    double mlo = mone / b.hi;
    return {mlo, hi};
}
inline Iv operator/(const Iv& a, const Iv& b) { return a * inv_pos(b); }

inline Iv hull(const Iv& a, const Iv& b) { return {std::max(a.mlo, b.mlo), std::max(a.hi, b.hi)}; }
inline Iv max0(const Iv& a) { return Iv::from_bounds(std::max(0.0, a.lo()), std::max(0.0, a.hi)); }
inline Iv min_iv(const Iv& a, const Iv& b) { return Iv::from_bounds(std::min(a.lo(), b.lo()), std::min(a.hi, b.hi)); }
inline Iv max_iv(const Iv& a, const Iv& b) { return Iv::from_bounds(std::max(a.lo(), b.lo()), std::max(a.hi, b.hi)); }

// Certified enclosing constants (validated at runtime by verify_proven_constants() via
// Machin's alternating series and proven FE_UPWARD sqrt/asin — zero unverified assumptions!)
static const Iv PI_IV     = Iv::from_bounds(3.141592653589785, 3.141592653589802);
static const Iv TWO_PI_IV = Iv::from_bounds(6.283185307179570, 6.283185307179604);
static const Iv HALF_PI_IV= Iv::from_bounds(1.570796326794892, 1.570796326794902);
static const Iv SQ3_IV    = Iv::from_bounds(1.732050807568876, 1.732050807568879);
static const Iv SQ8_IV    = Iv::from_bounds(2.828427124746188, 2.828427124746193);
static const Iv COS3_IV   = Iv::from_bounds(0.3333333333333330, 0.3333333333333337);
static const Iv SIN3_IV   = Iv::from_bounds(0.9428090415820625, 0.9428090415820642);
static const Iv THETA_IV  = Iv::from_bounds(1.230959417340765, 1.230959417340785);
static const Iv ALPHA_IV  = Iv::from_bounds(0.195913276015300, 0.195913276015307);
static const Iv FREE_IV   = Iv::from_bounds(0.804086723984693, 0.804086723984700);
static const Iv ZERO_IV   = Iv::point(0.0);
static const Iv ONE_IV    = Iv::point(1.0);
static const Iv THREE_IV  = Iv::point(3.0);

// Self-contained FE_UPWARD sqrt enclosure: std::sqrt is used ONLY as an untrusted initial guess;
// BOTH endpoints are mathematically certified by FE_UPWARD multiplication alone!
inline Iv sqrt_iv(const Iv& a) {
    if (!a.is_valid()) return Iv::invalid();
    double h_in = std::max(0.0, a.hi);
    double l_in = std::max(0.0, a.lo());
    double r_lo = (l_in <= 0.0) ? 0.0 : std::sqrt(l_in);
    while (r_lo > 0.0) {
        volatile double sq_hi = r_lo * r_lo; // >= true r_lo^2 under FE_UPWARD
        if (sq_hi <= l_in) break;
        r_lo = std::nextafter(r_lo, 0.0);
    }
    double r_hi = (h_in <= 0.0) ? 0.0 : std::sqrt(h_in);
    while (h_in > 0.0) {
        volatile double neg_r = -r_hi;
        volatile double neg_sq = neg_r * r_hi; // >= -(true r_hi^2) under FE_UPWARD => -neg_sq <= true r_hi^2
        if (-neg_sq >= h_in) break;
        r_hi = std::nextafter(r_hi, INFINITY);
    }
    return Iv::from_bounds(r_lo, r_hi);
}

// Self-contained FE_UPWARD inverse-trig enclosures (ZERO calls to libm std::asin / std::acos!):
// On [0, 0.6], arcsin(x) = sum_{n>=0} c_n x^{2n+1} has all positive terms c_n with
// c_0 = 1, c_n = c_{n-1} * (2n-1)^2 / (2n*(2n+1)) < c_{n-1}.
// Therefore S_24(x) <= arcsin(x) <= S_24(x) + c_24 * x^49 / (1 - x^2).
// For x in (0.5, 1], exact half-angle reduction arccos(x) = 2 * arcsin(sqrt((1 - x)/2))
// maps y = sqrt((1 - x)/2) strictly into [0, 0.5] < 0.6!
inline const std::array<Iv, 25>& asin_maclaurin_coeffs() {
    static const std::array<Iv, 25> C = []() {
        ensure_fe_upward();
        std::array<Iv, 25> arr;
        arr[0] = ONE_IV;
        for (int n = 1; n <= 24; ++n) {
            double num = (double)(2 * n - 1) * (double)(2 * n - 1);
            double den = (double)(2 * n) * (double)(2 * n + 1);
            arr[n] = arr[n - 1] * Iv::point(num) / Iv::point(den);
        }
        return arr;
    }();
    return C;
}

inline Iv asin_small_point_iv(double x) {
    // Requires 0 <= x <= 0.6
    if (x <= 0.0) return ZERO_IV;
    if (x > 0.6) throw std::runtime_error("asin_small_point_iv domain");
    const auto& C = asin_maclaurin_coeffs();
    Iv xv = Iv::point(x);
    Iv x2 = xv * xv;
    Iv s = C[23];
    for (int n = 22; n >= 0; --n) s = C[n] + x2 * s;
    Iv main_iv = xv * s;
    // Exact geometric tail bound: c_24 * x^49 / (1 - x^2) >= sum_{n>=24} c_n x^{2n+1} >= 0
    Iv p2 = x2 * x2;         // x^4
    Iv p4 = p2 * p2;         // x^8
    Iv p8 = p4 * p4;         // x^16
    Iv p16 = p8 * p8;        // x^32
    Iv x49 = p16 * p8 * xv;  // x^49
    Iv tail_iv = (C[24] * x49) / (ONE_IV - x2);
    return Iv::from_bounds(main_iv.lo(), (Iv::point(main_iv.hi) + Iv::point(tail_iv.hi)).hi);
}

inline Iv acos_point_iv(double x) {
    if (x >= 1.0) return ZERO_IV;
    if (x <= -1.0) return PI_IV;
    if (x < 0.0) return PI_IV - acos_point_iv(-x);
    if (x <= 0.5) return HALF_PI_IV - asin_small_point_iv(x);
    Iv y = sqrt_iv((ONE_IV - Iv::point(x)) * Iv::point(0.5));
    double yl = std::max(0.0, y.lo()), yh = y.hi;
    if (yh > 0.6) throw std::runtime_error("acos half-angle domain");
    Iv lo_part = asin_small_point_iv(yl);
    Iv hi_part = asin_small_point_iv(yh);
    return Iv::point(2.0) * Iv::from_bounds(lo_part.lo(), hi_part.hi);
}

inline Iv asin_point_iv(double x) {
    if (x >= 1.0) return HALF_PI_IV;
    if (x <= -1.0) return -HALF_PI_IV;
    if (x < 0.0) return -asin_point_iv(-x);
    if (x <= 0.5) return asin_small_point_iv(x);
    return HALF_PI_IV - acos_point_iv(x);
}

inline Iv acos_clip(const Iv& a) {
    double l = std::max(-1.0, std::min(1.0, a.lo()));
    double h = std::max(-1.0, std::min(1.0, a.hi));
    // arccos is strictly decreasing on [-1, 1]
    double rl = std::max(0.0, acos_point_iv(h).lo());
    double rh = std::min(PI_IV.hi, acos_point_iv(l).hi);
    return Iv::from_bounds(rl, rh);
}

inline Iv asin_clip(const Iv& a) {
    double l = std::max(-1.0, std::min(1.0, a.lo()));
    double h = std::max(-1.0, std::min(1.0, a.hi));
    // arcsin is strictly increasing on [-1, 1]
    double rl = std::max(-HALF_PI_IV.hi, asin_point_iv(l).lo());
    double rh = std::min(HALF_PI_IV.hi, asin_point_iv(h).hi);
    return Iv::from_bounds(rl, rh);
}

inline Iv atan_inv_int_iv(int q, int n_even_pairs = 6) {
    // Alternating Taylor series for atan(1/q) (q >= 5): partial sum of 2m terms <= atan(1/q) <= partial sum of 2m+1 terms
    Iv inv_q = ONE_IV / Iv::point((double)q);
    Iv inv_q2 = inv_q * inv_q;
    Iv term = inv_q;
    Iv acc = ZERO_IV;
    Iv lo_sum = ZERO_IV, hi_sum = ZERO_IV;
    int last_odd = 2 * n_even_pairs - 1;
    int last_even = 2 * n_even_pairs;
    for (int k = 0; k <= last_even; ++k) {
        Iv t = term / Iv::point((double)(2 * k + 1));
        if (k % 2 == 0) acc = acc + t; else acc = acc - t;
        if (k == last_odd) lo_sum = acc;
        if (k == last_even) hi_sum = acc;
        term = term * inv_q2;
    }
    return Iv::from_bounds(lo_sum.lo(), hi_sum.hi);
}

inline void verify_proven_constants() {
    ensure_fe_upward();
    // 1. Prove PI_IV via Machin's exact identity pi = 16*atan(1/5) - 4*atan(1/239)
    Iv pi_m = Iv::point(16.0) * atan_inv_int_iv(5, 6) - Iv::point(4.0) * atan_inv_int_iv(239, 2);
    auto encloses = [](const Iv& outer, const Iv& inner) {
        return outer.lo() <= inner.lo() && inner.hi <= outer.hi;
    };
    if (!encloses(PI_IV, pi_m)) throw std::runtime_error("PI_IV enclosure failed!");
    if (!encloses(TWO_PI_IV, Iv::point(2.0) * pi_m)) throw std::runtime_error("TWO_PI_IV enclosure failed!");
    if (!encloses(HALF_PI_IV, Iv::point(0.5) * pi_m)) throw std::runtime_error("HALF_PI_IV enclosure failed!");
    // 2. Prove algebraic & tetrahedral constants strictly from FE_UPWARD arithmetic + proven acos
    if (!encloses(SQ3_IV, sqrt_iv(THREE_IV))) throw std::runtime_error("SQ3_IV enclosure failed!");
    if (!encloses(SQ8_IV, sqrt_iv(Iv::point(8.0)))) throw std::runtime_error("SQ8_IV enclosure failed!");
    if (!encloses(COS3_IV, ONE_IV / THREE_IV)) throw std::runtime_error("COS3_IV enclosure failed!");
    if (!encloses(SIN3_IV, sqrt_iv(Iv::point(8.0) / Iv::point(9.0)))) throw std::runtime_error("SIN3_IV enclosure failed!");
    Iv theta_m = acos_clip(COS3_IV);
    if (!encloses(THETA_IV, theta_m)) throw std::runtime_error("THETA_IV enclosure failed!");
    Iv alpha_m = theta_m / TWO_PI_IV;
    if (!encloses(ALPHA_IV, alpha_m)) throw std::runtime_error("ALPHA_IV enclosure failed!");
    if (!encloses(FREE_IV, ONE_IV - alpha_m)) throw std::runtime_error("FREE_IV enclosure failed!");
}

static const Rat SQ3_HI_R(1732050808LL, 1000000000LL);
static const Rat INV_SQ3_LO_R(577350269LL, 1000000000LL);
static const Rat ZONES_R[4] = {Rat(0,1), Rat(15,100), Rat(36,100), Rat(90,100)};
static const Rat L4_MIN_DIST_R(358, 1000);
static constexpr int H_N = 96;

inline bool dist_lt_r(const Rat& d, const Rat& s, const Rat& r) {
    if (d >= r) return false;
    if (Rat(3) * s >= d) return true;
    return Rat(9)*d*d + Rat(9)*s*s - Rat(6)*d*s < Rat(8)*r*r;
}
inline bool dist_ge_r(const Rat& d, const Rat& s, const Rat& r) {
    if (r <= Rat(0)) return true;
    return !dist_lt_r(d, s, r);
}
// Fast double-interval conservative domain check (returns false ONLY when provably empty!)
inline bool box_can_intersect_zone_iv(const Iv& x, const Iv& y, const Iv& u, const Iv& v, double z_lo, double z_hi) {
    // Check dist(x, v) < z_hi (using x.lo, v.hi — smallest possible distance!)
    double xl = x.lo(), vh = v.hi;
    if (xl >= z_hi) return false;
    if (3.0 * vh < xl) {
        // Compute LOWER bound on 9*xl^2 + 9*vh^2 - 6*xl*vh
        Iv ix = Iv::point(xl), ivv = Iv::point(vh);
        Iv lhs = 9.0 * ix * ix + 9.0 * ivv * ivv - 6.0 * ix * ivv;
        Iv rhs = 8.0 * Iv::point(z_hi) * Iv::point(z_hi);
        if (lhs.lo() >= rhs.hi) return false;
    }
    // Check dist(y, u) >= z_lo (using y.hi, u.lo — largest possible distance!)
    if (z_lo > 0.0) {
        double yh = y.hi, ul = u.lo();
        if (yh < z_lo) {
            if (3.0 * ul >= yh) return false;
            Iv iy = Iv::point(yh), iu = Iv::point(ul);
            Iv lhs = 9.0 * iy * iy + 9.0 * iu * iu - 6.0 * iy * iu;
            Iv rhs = 8.0 * Iv::point(z_lo) * Iv::point(z_lo);
            if (lhs.hi < rhs.lo()) return false;
        }
    }
    return true;
}

// ---------- Disk F_t(d, s) and derivatives ----------
inline Iv g_prim_iv(const Iv& t, const Iv& x) {
    Iv t2 = t * t;
    if (x.lo() >= t.hi) return PI_IV * t2 * Iv::point(0.5);
    if (x.hi <= -t.hi)  return -(PI_IV * t2 * Iv::point(0.5));
    Iv r = sqrt_iv(max0(t2 - x * x));
    return t2 * asin_clip(x / t) + x * r;
}

inline Iv F_disk_iv(const Iv& t, const Iv& d, const Iv& s) {
    if (d.lo() >= t.hi) return ZERO_IV;
    Iv t2 = t * t;
    Iv h2 = (9.0 * d * d + 9.0 * s * s - 6.0 * d * s) * Iv::point(0.125);
    bool can_c1 = (h2.lo() <= t2.hi);
    bool can_out = (h2.hi > t2.lo());
    bool has = false;
    Iv res = ZERO_IV;
    auto add = [&](const Iv& v) { res = has ? hull(res, v) : v; has = true; };
    if (can_c1) {
        Iv B = THETA_IV * t2 + g_prim_iv(t, s) - g_prim_iv(t, d) + (d * d + s * s - 6.0 * d * s) / SQ8_IV;
        add(max0(B / TWO_PI_IV));
    }
    if (can_out) {
        if (3.0 * s.lo() <= d.hi) add(ZERO_IV);
        if (3.0 * s.hi >= d.lo()) {
            if (s.hi >= 3.0 * d.lo()) {
                Iv B = 2.0 * (g_prim_iv(t, s) - g_prim_iv(t, d));
                add(max0(B / TWO_PI_IV));
            }
            if (s.lo() <= 3.0 * d.hi) {
                Iv B = PI_IV * t2 - 2.0 * g_prim_iv(t, d);
                add(max0(B / TWO_PI_IV));
            }
        }
    }
    return has ? res : ZERO_IV;
}

inline Iv c1_chord_iv(const Iv& t, const Iv& d, const Iv& s) {
    if (d.lo() >= t.hi) return ZERO_IV;
    Iv r = sqrt_iv(max0(t * t - d * d));
    return min_iv(2.0 * r, max0(r + (3.0 * s - d) / SQ8_IV));
}

inline std::pair<double, double> dF_dd_iv(const Iv& t, const Iv& x, const Iv& y, const Iv& u, const Iv& v) {
    // [-c1(t, x, v)/pi, -c1(t, y, u)/pi]
    Iv lo_iv = -c1_chord_iv(t, x, v) / PI_IV;
    Iv hi_iv = -c1_chord_iv(t, y, u) / PI_IV;
    return {lo_iv.lo(), hi_iv.hi};
}

inline std::pair<double, double> dF_ds_iv(const Iv& t, const Iv& x, const Iv& y, const Iv& u, const Iv& v) {
    double s2lo = (u.lo() <= 0.0 && 0.0 <= v.hi) ? 0.0 : std::min((u * u).lo(), (v * v).lo());
    double s2hi = std::max((u * u).hi, (v * v).hi);
    Iv t2 = t * t;
    Iv rlo = sqrt_iv(max0(t2 - Iv::point(s2hi)));
    Iv rhi = sqrt_iv(max0(t2 - Iv::point(s2lo)));
    Iv lo = min_iv(2.0 * rlo, max0(rlo + (u - 3.0 * y) / SQ8_IV)) / PI_IV;
    Iv hi = min_iv(2.0 * rhi, max0(rhi + (v - 3.0 * x) / SQ8_IV)) / PI_IV;
    return {lo.lo(), hi.hi};
}

// ---------- Sphere sigma_rho(d, s) and derivatives ----------
inline Iv sigma_sphere_iv(const Iv& rho, const Iv& d, const Iv& s) {
    Iv x1 = d / rho;
    Iv x2 = (-s) / rho;
    if (x1.lo() >= 1.0 || x2.lo() >= 1.0) return ZERO_IV;
    if (x2.hi <= -1.0) {
        if (x1.hi <= -1.0) return ONE_IV;
        return max0((ONE_IV - x1) * Iv::point(0.5));
    }
    if (x1.hi <= -1.0) return max0((ONE_IV - x2) * Iv::point(0.5));
    // Clamp x1, x2 to [-1, 1] inside core branch
    Iv a1 = Iv::from_bounds(std::max(-1.0, x1.lo()), std::min(1.0, x1.hi));
    Iv a2 = Iv::from_bounds(std::max(-1.0, x2.lo()), std::min(1.0, x2.hi));
    Iv R1 = sqrt_iv(max0(ONE_IV - a1 * a1));
    Iv R2 = sqrt_iv(max0(ONE_IV - a2 * a2));
    auto acos_div_nn = [](const Iv& num, const Iv& den) -> Iv {
        if (den.lo() > 0.0) return acos_clip(num / den);
        if (den.hi <= 0.0) {
            if (num.lo() > 0.0) return ZERO_IV;
            if (num.hi < 0.0) return PI_IV;
            return Iv::from_bounds(0.0, PI_IV.hi);
        }
        if (num.lo() > 0.0) {
            Iv qlo = Iv::point(num.lo()) / Iv::point(den.hi);
            return Iv::from_bounds(0.0, acos_clip(Iv::point(qlo.lo())).hi);
        }
        if (num.hi < 0.0) {
            Iv qhi = Iv::point(num.hi) / Iv::point(den.hi);
            return Iv::from_bounds(acos_clip(Iv::point(qhi.hi)).lo(), PI_IV.hi);
        }
        return Iv::from_bounds(0.0, PI_IV.hi);
    };
    Iv ang1 = acos_div_nn(a2 + a1 * COS3_IV, SIN3_IV * R1);
    Iv ang2 = acos_div_nn(a1 + a2 * COS3_IV, SIN3_IV * R2);
    Iv phi  = acos_div_nn(COS3_IV + a1 * a2, R1 * R2);
    return max0((phi - a1 * ang1 - a2 * ang2) / TWO_PI_IV);
}

inline double a_star_lo_d(const Iv& t) {
    if (t.lo() >= 1.0) return 0.0;
    if (t.hi <= 0.0) return ALPHA_IV.lo();
    Iv a = t * Iv::from_rat(SQ3_HI_R) / THREE_IV;
    if (a.hi >= 1.0) return 0.0;
    return sigma_sphere_iv(ONE_IV, Iv::point(a.hi), Iv::point(-a.hi)).lo();
}

inline std::pair<double, double> frac_arc_iv(const Iv& nlo, const Iv& nhi, const Iv& dlo, const Iv& dhi) {
    // Need qmax >= nhi / d and qmin <= nlo / d for d in [dlo.lo, dhi.hi]
    double qmax = (nhi.hi >= 0.0) ? (dlo.lo() > 0.0 ? (Iv::point(nhi.hi) / Iv::point(dlo.lo())).hi : 1.0)
                                  : (dhi.hi  > 0.0 ? (Iv::point(nhi.hi) / Iv::point(dhi.hi)).hi  : 0.0);
    double qmin = (nlo.lo() >= 0.0) ? (dhi.hi  > 0.0 ? (Iv::point(nlo.lo()) / Iv::point(dhi.hi)).lo()  : 0.0)
                                    : (dlo.lo() > 0.0 ? (Iv::point(nlo.lo()) / Iv::point(dlo.lo())).lo() : -1.0);
    Iv ac = acos_clip(Iv::from_bounds(qmin, qmax));
    Iv res = ac / PI_IV;
    return {res.lo(), res.hi};
}

inline std::pair<double, double> dA_dd_iv(const Iv& rho, const Iv& x, const Iv& y, const Iv& u, const Iv& v) {
    if (x.lo() >= rho.hi) return {0.0, 0.0};
    Iv r2 = rho * rho;
    if (y.hi >= rho.lo()) {
        Iv lb = -ONE_IV / (2.0 * rho);
        return {lb.lo(), 0.0};
    }
    Iv dlo = SQ8_IV * sqrt_iv(max0(r2 - y * y));
    Iv dhi = SQ8_IV * sqrt_iv(max0(r2 - x * x));
    if (dlo.lo() <= 0.0) {
        Iv lb = -ONE_IV / (2.0 * rho);
        return {lb.lo(), 0.0};
    }
    auto [llo, lhi] = frac_arc_iv(x - 3.0 * v, y - 3.0 * u, dlo, dhi);
    Iv dl = -Iv::point(lhi) / (2.0 * rho);
    Iv dh = -Iv::point(llo) / (2.0 * rho);
    return {dl.lo(), dh.hi};
}

inline std::pair<double, double> dA_ds_iv(const Iv& rho, const Iv& x, const Iv& y, const Iv& u, const Iv& v) {
    if (u.lo() >= rho.hi || v.hi <= -rho.hi) return {0.0, 0.0};
    double s2hi = std::max((u * u).hi, (v * v).hi);
    Iv r2 = rho * rho;
    if (s2hi >= r2.lo()) {
        Iv ub = ONE_IV / (2.0 * rho);
        return {0.0, ub.hi};
    }
    double s2lo = (u.lo() <= 0.0 && 0.0 <= v.hi) ? 0.0 : std::min((u * u).lo(), (v * v).lo());
    Iv dlo = SQ8_IV * sqrt_iv(max0(r2 - Iv::point(s2hi)));
    Iv dhi = SQ8_IV * sqrt_iv(max0(r2 - Iv::point(s2lo)));
    if (dlo.lo() <= 0.0) {
        Iv ub = ONE_IV / (2.0 * rho);
        return {0.0, ub.hi};
    }
    auto [llo, lhi] = frac_arc_iv(3.0 * x - v, 3.0 * y - u, dlo, dhi);
    Iv sl = Iv::point(llo) / (2.0 * rho);
    Iv sh = Iv::point(lhi) / (2.0 * rho);
    return {sl.lo(), sh.hi};
}

// ---------- Crossing mass M_in1, M_in2, M_out (closed-form G intersected with Riemann bound) ----------
inline Iv G_antideriv_iv(const Iv& aa_in, int sgn, const Iv& b_iv, const Iv& z) {
    double alo = std::max(0.0, aa_in.lo()), ahi = aa_in.hi;
    if (ahi <= 0.0 || z.hi <= 0.0) return ZERO_IV;
    Iv aa = Iv::from_bounds(alo, ahi);
    Iv w = Iv::from_bounds(std::min(1.0, (Iv::point(alo) * z).lo()), std::min(1.0, (Iv::point(ahi) * z).hi));
    Iv a_signed = (sgn > 0) ? aa : (-aa);
    Iv num = a_signed + 3.0 * b_iv;
    Iv b2 = b_iv * b_iv;
    Iv h2_raw = 9.0 * aa * aa + (6.0 * sgn) * (b_iv * aa) + 9.0 * b2;
    Iv h2 = Iv::from_bounds(std::max((8.0 * b2).lo(), h2_raw.lo()), h2_raw.hi);
    Iv q = h2 * (z * z);
    bool can_in = (q.lo() <= 8.0) && ((Iv::point(alo) * z).lo() < 1.0);
    bool can_out_pos = ((q.hi >= 8.0) || ((Iv::point(ahi) * z).hi >= 1.0)) && (num.hi >= 0.0);
    bool can_out_neg = ((q.hi >= 8.0) || ((Iv::point(ahi) * z).hi >= 1.0)) && (num.lo() <= 0.0);
    bool has = false;
    Iv res = ZERO_IV;
    auto add = [&](const Iv& v) { res = has ? hull(res, v) : v; has = true; };
    if (can_in) {
        Iv r1_sq = max0(ONE_IV - w * w);
        if (r1_sq.lo() > 0.0) {
            Iv r1 = sqrt_iv(r1_sq);
            if (b_iv.lo() == 0.0 && b_iv.hi == 0.0) {
                add((w * acos_clip((Iv::point((double)sgn) * w) / (SQ8_IV * r1)) + asin_clip(Iv::point((double)sgn) / (THREE_IV * r1))) / TWO_PI_IV);
            } else {
                Iv h = sqrt_iv(h2);
                if (h.lo() > 0.0) {
                    add((w * acos_clip((num * z) / (SQ8_IV * r1)) + asin_clip(num / (h * r1))) / TWO_PI_IV);
                } else {
                    add((w * Iv::from_bounds(0.0, PI_IV.hi) + Iv::from_bounds(-HALF_PI_IV.hi, HALF_PI_IV.hi)) / TWO_PI_IV);
                }
            }
        } else {
            add((w * Iv::from_bounds(0.0, PI_IV.hi) + Iv::from_bounds(-HALF_PI_IV.hi, HALF_PI_IV.hi)) / TWO_PI_IV);
        }
    }
    if (can_out_pos) add(Iv::point(0.25));
    if (can_out_neg) add((w * PI_IV - HALF_PI_IV) / TWO_PI_IV);
    if (has && h2.lo() > 0.0) {
        Iv z_star_hi = sqrt_iv(Iv::point(8.0) / Iv::point(h2.lo()));
        double dz_hi = std::max(0.0, (z_star_hi - z).hi);
        Iv r1_sq = max0(ONE_IV - w * w);
        if (num.lo() >= 0.0) {
            double ac_hi;
            if (r1_sq.lo() > 0.0) {
                Iv r1_hi = sqrt_iv(Iv::point(r1_sq.hi));
                Iv u_min = (Iv::point(num.lo()) * z) / (SQ8_IV * r1_hi);
                ac_hi = acos_clip(Iv::point(u_min.lo())).hi;
            } else {
                ac_hi = HALF_PI_IV.hi;
            }
            Iv tail_lo = Iv::point(0.25) - (Iv::point(ahi) * Iv::point(dz_hi) * Iv::point(ac_hi)) / TWO_PI_IV;
            double lo_c = std::max(res.lo(), tail_lo.lo());
            double hi_c = std::min(res.hi, 0.25);
            if (lo_c <= hi_c) res = Iv::from_bounds(lo_c, hi_c);
        } else if (num.hi <= 0.0) {
            double ac_lo;
            if (r1_sq.lo() > 0.0) {
                Iv r1_hi = sqrt_iv(Iv::point(r1_sq.hi));
                Iv u_max = (Iv::point(num.hi) * z) / (SQ8_IV * r1_hi);
                ac_lo = acos_clip(Iv::point(u_max.hi)).lo();
            } else {
                ac_lo = HALF_PI_IV.lo();
            }
            Iv t_lo = (Iv::point(w.lo()) * PI_IV - HALF_PI_IV) / TWO_PI_IV;
            Iv t_hi = (Iv::point(w.hi) * PI_IV - HALF_PI_IV) / TWO_PI_IV
                    + (Iv::point(ahi) * Iv::point(dz_hi) * Iv::point(std::max(0.0, (PI_IV - Iv::point(ac_lo)).hi))) / TWO_PI_IV;
            double lo_c = std::max(res.lo(), t_lo.lo());
            double hi_c = std::min(res.hi, t_hi.hi);
            if (lo_c <= hi_c) res = Iv::from_bounds(lo_c, hi_c);
        }
    }
    return has ? res : ZERO_IV;
}

inline Iv face_mass_riemann_iv(double alo, double ahi, int sgn, double b_lo, double b_hi, const Iv& r, const Iv& R, int n_pan = 6) {
    if (ahi <= 0.0) return ZERO_IV;
    alo = std::max(0.0, alo);
    Iv L = ONE_IV / R, U = ONE_IV / r;
    Iv dz = (U - L) / Iv::point((double)n_pan);
    Iv aa = Iv::from_bounds(alo, ahi);
    Iv a_s = (sgn > 0) ? aa : (-aa);
    Iv num_lo_b = a_s + Iv::point(3.0) * Iv::point(b_lo);
    Iv num_hi_b = a_s + Iv::point(3.0) * Iv::point(b_hi);
    Iv lo_sum = ZERO_IV, hi_sum = ZERO_IV;
    for (int k = 0; k < n_pan; ++k) {
        Iv z0 = L + Iv::point((double)k) * dz;
        Iv z1 = L + Iv::point((double)(k + 1)) * dz;
        if ((Iv::point(alo) * z0).lo() < 1.0) {
            Iv z1_u = (alo > 0.0) ? min_iv(z1, ONE_IV / Iv::point(alo)) : z1;
            Iv span = max0(z1_u - z0);
            if (span.hi > 0.0) {
                Iv w_sq_lo = min_iv(ONE_IV, (Iv::point(alo) * z0) * (Iv::point(alo) * z0));
                Iv w_sq_hi = min_iv(ONE_IV, (Iv::point(ahi) * z1_u) * (Iv::point(ahi) * z1_u));
                double nlo = num_lo_b.lo();
                double arg_min;
                if (nlo >= 0.0) {
                    Iv den_hi = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w_sq_lo.lo())));
                    arg_min = (den_hi.hi > 0.0) ? (Iv::point(nlo) * Iv::point(z0.lo()) / Iv::point(den_hi.hi)).lo() : 0.0;
                } else {
                    Iv den_lo = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w_sq_hi.hi)));
                    arg_min = (den_lo.lo() > 0.0) ? (Iv::point(nlo) * Iv::point(z1_u.hi) / Iv::point(den_lo.lo())).lo() : -1.0;
                }
                Iv ac_max = acos_clip(Iv::point(arg_min));
                hi_sum = hi_sum + span * Iv::point(ahi) * Iv::point(ac_max.hi) / TWO_PI_IV;
            }
        }
        if (alo > 0.0 && (Iv::point(ahi) * z0).hi < 1.0) {
            Iv z1_l = min_iv(z1, ONE_IV / Iv::point(ahi));
            Iv span = max0(z1_l - z0);
            if (span.lo() > 0.0) {
                Iv w_sq_lo = min_iv(ONE_IV, (Iv::point(alo) * z0) * (Iv::point(alo) * z0));
                Iv w_sq_hi = min_iv(ONE_IV, (Iv::point(ahi) * z1_l) * (Iv::point(ahi) * z1_l));
                double nhi = num_hi_b.hi;
                double arg_max;
                if (nhi >= 0.0) {
                    Iv den_lo = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w_sq_hi.hi)));
                    arg_max = (den_lo.lo() > 0.0) ? (Iv::point(nhi) * Iv::point(z1_l.hi) / Iv::point(den_lo.lo())).hi : 1.0;
                } else {
                    Iv den_hi = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w_sq_lo.lo())));
                    arg_max = (den_hi.hi > 0.0) ? (Iv::point(nhi) * Iv::point(z0.lo()) / Iv::point(den_hi.hi)).hi : 0.0;
                }
                Iv ac_min = acos_clip(Iv::point(arg_max));
                lo_sum = lo_sum + Iv::point(span.lo()) * Iv::point(alo) * Iv::point(ac_min.lo()) / TWO_PI_IV;
            }
        }
    }
    return Iv::from_bounds(std::max(0.0, lo_sum.lo()), std::max(0.0, hi_sum.hi));
}

inline Iv face_mass_iv_fixed_sign(double aa_lo, double aa_hi, int sgn, double b_lo, double b_hi, const Iv& r, const Iv& R) {
    if (aa_hi <= 0.0 || aa_lo >= R.hi) return ZERO_IV;
    double alo = std::max(0.0, aa_lo);
    Iv aa = Iv::from_bounds(alo, aa_hi);
    Iv L = ONE_IV / R, U = ONE_IV / r;
    Iv g_hi_iv = G_antideriv_iv(aa, sgn, Iv::point(b_lo), U) - G_antideriv_iv(aa, sgn, Iv::point(b_lo), L);
    Iv g_lo_iv = G_antideriv_iv(aa, sgn, Iv::point(b_hi), U) - G_antideriv_iv(aa, sgn, Iv::point(b_hi), L);
    double g_lo = std::max(0.0, g_lo_iv.lo()), g_hi = std::max(0.0, g_hi_iv.hi);
    if (aa_lo == aa_hi && b_lo == b_hi) return Iv::from_bounds(g_lo, g_hi);
    Iv r_iv = face_mass_riemann_iv(alo, aa_hi, sgn, b_lo, b_hi, r, R, 6);
    double lo = std::max(g_lo, r_iv.lo());
    double hi = std::min(g_hi, r_iv.hi);
    if (lo > hi) return Iv::from_bounds(std::min(g_lo, r_iv.lo()), std::max(g_hi, r_iv.hi));
    return Iv::from_bounds(lo, hi);
}

inline Iv M_in1_box_iv(double x, double y, double u, double v, const Iv& r, const Iv& R) {
    return face_mass_iv_fixed_sign(x, y, +1, -v, -u, r, R);
}
inline Iv M_in2_box_iv(double x, double y, double u, double v, const Iv& r, const Iv& R) {
    if (u >= 0.0) return ZERO_IV;
    if (v <= 0.0) return face_mass_iv_fixed_sign(-v, -u, +1, x, y, r, R);
    return hull(ZERO_IV, face_mass_iv_fixed_sign(0.0, -u, +1, x, y, r, R));
}
inline Iv M_out_box_iv(double x, double y, double u, double v, const Iv& r, const Iv& R) {
    if (v <= 0.0) return ZERO_IV;
    if (u >= 0.0) return face_mass_iv_fixed_sign(u, v, -1, x, y, r, R);
    return hull(ZERO_IV, face_mass_iv_fixed_sign(0.0, v, -1, x, y, r, R));
}

// ---------- Exact Closed-Form Shell Integral H_p(r, R) & 8-panel Exact Derivative Enclosure ----------
inline Iv K_antideriv_pt_iv(const Iv& a, int sgn, const Iv& b, const Iv& z) {
    if (a.hi <= 0.0 || z.hi <= 0.0) return ZERO_IV;
    Iv w = min_iv(ONE_IV, a * z);
    Iv a_s = (sgn > 0) ? a : (-a);
    Iv num = a_s + 3.0 * b;
    Iv b2 = b * b;
    Iv h2_raw = 9.0 * a * a + (6.0 * sgn) * (b * a) + 9.0 * b2;
    Iv h2 = Iv::from_bounds(std::max((8.0 * b2).lo(), h2_raw.lo()), h2_raw.hi);
    Iv q = h2 * (z * z);
    bool can_in = (q.lo() <= 8.0) && ((a * z).lo() < 1.0);
    bool can_out_pos = ((q.hi >= 8.0) || ((a * z).hi >= 1.0)) && (num.hi >= 0.0);
    bool can_out_neg = ((q.hi >= 8.0) || ((a * z).hi >= 1.0)) && (num.lo() <= 0.0);
    bool has = false;
    Iv res = ZERO_IV;
    auto add = [&](const Iv& v) { res = has ? hull(res, v) : v; has = true; };
    if (can_in) {
        Iv r1_sq = max0(ONE_IV - w * w);
        if (r1_sq.lo() > 0.0 && h2.lo() > 0.0) {
            Iv r1 = sqrt_iv(r1_sq), h = sqrt_iv(h2);
            Iv u = acos_clip((num * z) / (SQ8_IV * r1));
            Iv sa = asin_clip(sqrt_iv(h2 * Iv::point(0.125)) * z);
            add(((w * w - ONE_IV) * u * Iv::point(0.5) - (num / (2.0 * h)) * sa) / (TWO_PI_IV * a));
        } else {
            add(((w * w - ONE_IV) * Iv::from_bounds(0.0, PI_IV.hi) * Iv::point(0.5)
                 + Iv::from_bounds(-HALF_PI_IV.hi, HALF_PI_IV.hi) * Iv::point(0.5)) / (TWO_PI_IV * a));
        }
    }
    if (can_out_pos) {
        Iv c0 = (h2.lo() > 0.0) ? (num / (8.0 * sqrt_iv(h2))) : ZERO_IV;
        add((-c0) / a);
    }
    if (can_out_neg) {
        Iv c0 = (h2.lo() > 0.0) ? (num / (8.0 * sqrt_iv(h2))) : ZERO_IV;
        add((w * w * Iv::point(0.25) - Iv::point(0.25) - c0) / a);
    }
    return has ? res : ZERO_IV;
}

inline Iv J_mass_pt_iv(const Iv& a, int sgn, const Iv& b, const Iv& r, const Iv& R) {
    if (a.hi <= 0.0 || a.lo() >= R.hi) return ZERO_IV;
    Iv L = ONE_IV / R, U = ONE_IV / r;
    if (a.lo() < 1e-3) {
        // 8-panel positive-integrand Riemann enclosure for tiny a (zero 1/a cancellation!)
        Iv dz = (U - L) / Iv::point(8.0);
        Iv num = ((sgn > 0) ? a : (-a)) + 3.0 * b;
        Iv lo_s = ZERO_IV, hi_s = ZERO_IV;
        for (int k = 0; k < 8; ++k) {
            Iv z0 = L + Iv::point((double)k) * dz;
            Iv z1 = L + Iv::point((double)(k + 1)) * dz;
            if ((a * z0).lo() < 1.0) {
                Iv z1_u = (a.lo() > 0.0) ? min_iv(z1, ONE_IV / Iv::point(a.lo())) : z1;
                if (z1_u.hi > z0.lo()) {
                    Iv w2_lo = min_iv(ONE_IV, (a * z0) * (a * z0));
                    Iv w2_hi = min_iv(ONE_IV, (a * z1_u) * (a * z1_u));
                    double arg_lo, arg_hi;
                    if (num.lo() >= 0.0) {
                        Iv dhi = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w2_lo.lo())));
                        Iv dlo = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w2_hi.hi)));
                        arg_lo = (dhi.hi > 0.0) ? (Iv::point(num.lo()) * z0 / Iv::point(dhi.hi)).lo() : 0.0;
                        arg_hi = (dlo.lo() > 0.0) ? (Iv::point(num.hi) * z1_u / Iv::point(dlo.lo())).hi : 1.0;
                    } else if (num.hi <= 0.0) {
                        Iv dhi = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w2_lo.lo())));
                        Iv dlo = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w2_hi.hi)));
                        arg_lo = (dlo.lo() > 0.0) ? (Iv::point(num.lo()) * z1_u / Iv::point(dlo.lo())).lo() : -1.0;
                        arg_hi = (dhi.hi > 0.0) ? (Iv::point(num.hi) * z0 / Iv::point(dhi.hi)).hi : 0.0;
                    } else {
                        Iv dlo = SQ8_IV * sqrt_iv(max0(ONE_IV - Iv::point(w2_hi.hi)));
                        arg_lo = (dlo.lo() > 0.0) ? (Iv::point(num.lo()) * z1_u / Iv::point(dlo.lo())).lo() : -1.0;
                        arg_hi = (dlo.lo() > 0.0) ? (Iv::point(num.hi) * z1_u / Iv::point(dlo.lo())).hi : 1.0;
                    }
                    Iv ac_lo = acos_clip(Iv::point(arg_hi));
                    Iv ac_hi = acos_clip(Iv::point(arg_lo));
                    Iv wi = max0((z1_u * z1_u - z0 * z0) * Iv::point(0.5));
                    lo_s = lo_s + Iv::point(wi.lo()) * Iv::point(ac_lo.lo());
                    hi_s = hi_s + Iv::point(wi.hi) * Iv::point(ac_hi.hi);
                }
            }
        }
        return Iv::from_bounds(std::max(0.0, (a * lo_s / TWO_PI_IV).lo()),
                               std::max(0.0, (a * hi_s / TWO_PI_IV).hi));
    }
    Iv val = K_antideriv_pt_iv(a, sgn, b, U) - K_antideriv_pt_iv(a, sgn, b, L);
    return Iv::from_bounds(std::max(0.0, val.lo()), std::max(0.0, val.hi));
}

inline Iv H_lower_point_iv(const Iv& d, const Iv& s, const Iv& r, const Iv& R, int N = 8) {
    (void)N;
    Iv L = ONE_IV / R, U = ONE_IV / r;
    Iv sr = sigma_sphere_iv(r, d, s), sR = sigma_sphere_iv(R, d, s);
    Iv j1 = (d.hi > 0.0) ? J_mass_pt_iv(d, +1, -s, r, R) : ZERO_IV;
    Iv j2 = (s.lo() < 0.0) ? J_mass_pt_iv(-s, +1, d, r, R) : ZERO_IV;
    Iv jo = (s.hi > 0.0) ? J_mass_pt_iv(s, -1, d, r, R) : ZERO_IV;
    Iv val = U * sr - L * sR + j1 + j2 - jo;
    return Iv::from_bounds(std::max(0.0, val.lo()), std::max(0.0, val.hi));
}

inline void dH_dd_ds_iv(const Iv& r, const Iv& R, const Iv& x, const Iv& y, const Iv& u, const Iv& v,
                        double& gd_lo, double& gd_hi, double& gs_lo, double& gs_hi, int N = 8) {
    (void)N;
    const int ND = 8;
    Iv L = ONE_IV / R, U = ONE_IV / r;
    Iv dz = (U - L) / Iv::point((double)ND);
    Iv gdl = ZERO_IV, gdh = ZERO_IV, gsl = ZERO_IV, gsh = ZERO_IV;
    for (int k = 0; k < ND; ++k) {
        Iv z0 = L + Iv::point((double)k) * dz;
        Iv z1 = L + Iv::point((double)(k + 1)) * dz;
        if ((x * z0).lo() >= 1.0) continue;
        Iv slo = (u.lo() < 0.0) ? (u * z1) : (u * z0);
        Iv shi = (v.hi > 0.0) ? (v * z1) : (v * z0);
        auto [dl, dh] = dA_dd_iv(ONE_IV, x * z0, y * z1, slo, shi);
        auto [sl, sh] = dA_ds_iv(ONE_IV, x * z0, y * z1, slo, shi);
        Iv wi = max0((z1 * z1 - z0 * z0) * Iv::point(0.5));
        gdl = gdl + wi * Iv::point(dl); gdh = gdh + wi * Iv::point(dh);
        gsl = gsl + wi * Iv::point(sl); gsh = gsh + wi * Iv::point(sh);
    }
    gd_lo = gdl.lo(); gd_hi = gdh.hi;
    gs_lo = gsl.lo(); gs_hi = gsh.hi;
}

} // namespace feup
