// Standalone zero-Python, zero-Arb hardware FE_UPWARD C++17 verifier for Track T4 (Tao 102a).
// Compiles cleanly with BOTH Clang and GCC 15:
//   clang++ -O2 -std=c++17 -frounding-math -ffp-contract=off cert_v1/verify_cpp_feup.cpp -o cert_v1/verify_cpp_feup_clang
//   g++-15  -O2 -std=c++17 -frounding-math -ffp-contract=off cert_v1/verify_cpp_feup.cpp -o cert_v1/verify_cpp_feup_gcc
// Verified 0 FMA instructions via objdump -d.
#pragma STDC FENV_ACCESS ON
#include "feup_core.hpp"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <chrono>
#include <atomic>
#include <mutex>
#include <thread>

using namespace feup;

// ---------- Minimal self-contained canonical ASCII RFC 8259 JSON AST ----------
struct JVal {
    enum Kind { JNULL, JINT, JSTR, JARR, JOBJ } kind = JNULL;
    BigInt iv;
    std::string sv;
    std::vector<JVal> av;
    std::map<std::string, JVal> ov;
};

struct JParser {
    const std::string& s;
    size_t i = 0;
    void ws() { while (i < s.size() && (s[i]==' '||s[i]=='\n'||s[i]=='\r'||s[i]=='\t')) ++i; }
    JVal parse() {
        ws();
        if (i >= s.size()) throw std::runtime_error("JSON EOF");
        char c = s[i];
        if (c == '[') {
            ++i; JVal v; v.kind = JVal::JARR;
            ws();
            if (i < s.size() && s[i] == ']') { ++i; return v; }
            while (true) {
                v.av.push_back(parse());
                ws();
                if (i < s.size() && s[i] == ',') { ++i; continue; }
                if (i < s.size() && s[i] == ']') { ++i; return v; }
                throw std::runtime_error("JSON bad array");
            }
        }
        if (c == '{') {
            ++i; JVal v; v.kind = JVal::JOBJ;
            ws();
            if (i < s.size() && s[i] == '}') { ++i; return v; }
            while (true) {
                ws();
                if (i >= s.size() || s[i] != '"') throw std::runtime_error("JSON non-string object key");
                JVal k = parse();
                if (v.ov.count(k.sv)) throw std::runtime_error("JSON duplicate object key");
                ws(); if (i >= s.size() || s[i] != ':') throw std::runtime_error("JSON expected :");
                ++i;
                v.ov[k.sv] = parse();
                ws();
                if (i < s.size() && s[i] == ',') { ++i; continue; }
                if (i < s.size() && s[i] == '}') { ++i; return v; }
                throw std::runtime_error("JSON bad object");
            }
        }
        if (c == '"') {
            ++i; JVal v; v.kind = JVal::JSTR;
            // Canonical ASCII certificate JSON grammar: printable ASCII only, no backslash escapes.
            while (i < s.size() && s[i] != '"') {
                unsigned char uc = (unsigned char)s[i];
                if (uc < 0x20 || uc >= 0x7F || s[i] == '\\')
                    throw std::runtime_error("JSON non-canonical string character");
                v.sv.push_back(s[i++]);
            }
            if (i >= s.size()) throw std::runtime_error("JSON unclosed string");
            ++i; return v;
        }
        if (c == '-' || (c >= '0' && c <= '9')) {
            size_t start = i;
            if (s[i] == '-') ++i;
            if (i >= s.size() || s[i] < '0' || s[i] > '9') throw std::runtime_error("JSON bad number");
            if (s[i] == '0') {
                ++i;
                if (i < s.size() && s[i] >= '0' && s[i] <= '9')
                    throw std::runtime_error("JSON leading zero integer");
            } else {
                while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
            }
            if (i < s.size() && (s[i] == '.' || s[i] == 'e' || s[i] == 'E')) {
                if (s[i] == '.') {
                    ++i;
                    if (i >= s.size() || s[i] < '0' || s[i] > '9') throw std::runtime_error("JSON bad fraction");
                    while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
                }
                if (i < s.size() && (s[i] == 'e' || s[i] == 'E')) {
                    ++i;
                    if (i < s.size() && (s[i] == '+' || s[i] == '-')) ++i;
                    if (i >= s.size() || s[i] < '0' || s[i] > '9') throw std::runtime_error("JSON bad exponent");
                    while (i < s.size() && s[i] >= '0' && s[i] <= '9') ++i;
                }
                JVal v; v.kind = JVal::JNULL; return v; // float rejected wherever JINT is required
            }
            JVal v; v.kind = JVal::JINT;
            v.iv = BigInt::from_dec(s, start, i);
            return v;
        }
        if (s.compare(i, 4, "true") == 0) { i += 4; JVal v; v.kind = JVal::JNULL; return v; }
        if (s.compare(i, 5, "false") == 0) { i += 5; JVal v; v.kind = JVal::JNULL; return v; }
        if (s.compare(i, 4, "null") == 0) { i += 4; JVal v; v.kind = JVal::JNULL; return v; }
        throw std::runtime_error("JSON unexpected token");
    }
};

// ---------- Exact Constants matching exact_arb.py & verify_global_exact.py ----------
static const std::vector<Rat> T_RADS_R = {
    Rat(3,100), Rat(5,100), Rat(7,100), Rat(9,100), Rat(12,100), Rat(15,100),
    Rat(18,100), Rat(22,100), Rat(26,100), Rat(30,100), Rat(36,100), Rat(42,100),
    Rat(50,100), Rat(58,100), Rat(66,100), Rat(75,100), Rat(82,100), Rat(90,100)
};
static const std::vector<std::pair<Rat, Rat>> WEIGHTS_R = {
    {Rat(12,100), Rat(12,1)}, {Rat(15,100), Rat(12,1)}, {Rat(18,100), Rat(108,1)},
    {Rat(36,100), Rat(47,1)}, {Rat(42,100), Rat(99,1)}, {Rat(90,100), Rat(204,1)}
};
static const std::vector<Rat> G_GOALS_R = {
    Rat(1789,10000), Rat(1748,10000), Rat(1707,10000),
    Rat(1467,10000), Rat(1390,10000), Rat(820,10000)
};
static std::vector<Rat> build_R_rads() {
    std::vector<int> ks;
    for (int k = 2; k <= 96; k += 2) ks.push_back(k);
    int extra[] = {3, 5, 7, 9, 15, 17, 25, 35, 45, 53, 65, 75, 85, 95, 98, 100};
    for (int k : extra) ks.push_back(k);
    std::sort(ks.begin(), ks.end());
    ks.erase(std::unique(ks.begin(), ks.end()), ks.end());
    std::vector<Rat> out;
    for (int k : ks) out.emplace_back(k, 100);
    return out;
}
static const std::vector<Rat> R_RADS_R = build_R_rads();
static const std::vector<std::pair<Rat, Rat>> SHELLS_R = {
    {Rat(12,100), Rat(28,100)}, {Rat(16,100), Rat(36,100)}, {Rat(20,100), Rat(44,100)},
    {Rat(24,100), Rat(52,100)}, {Rat(28,100), Rat(56,100)}, {Rat(32,100), Rat(64,100)},
    {Rat(36,100), Rat(64,100)}, {Rat(44,100), Rat(72,100)}, {Rat(48,100), Rat(76,100)},
    {Rat(52,100), Rat(80,100)}, {Rat(56,100), Rat(84,100)}, {Rat(60,100), Rat(90,100)},
    {Rat(30,100), Rat(44,100)}, {Rat(40,100), Rat(54,100)}, {Rat(48,100), Rat(62,100)},
    {Rat(56,100), Rat(70,100)}, {Rat(62,100), Rat(76,100)}, {Rat(64,100), Rat(78,100)},
    {Rat(68,100), Rat(82,100)}, {Rat(72,100), Rat(86,100)},
};

static Rat weight_cap(const Rat& t) {
    for (const auto& kv : WEIGHTS_R) if (kv.first == t) return kv.second;
    return Rat(0, 1);
}

// ---------- Exact Integer-Arithmetic Certified Decimal Formatting ----------
// Formats positive finite IEEE-754 double val without any floating-point division or printf rounding:
//   round_up=false => decimal string <= val (guaranteed certified lower bound)
//   round_up=true  => decimal string >= val (guaranteed certified upper bound)
static BigInt double_scaled_int_exact(double val, int pow10, bool round_up) {
    if (!(val > 0.0) || !std::isfinite(val)) throw std::runtime_error("fmt_dec non-positive/non-finite");
    int exp2 = 0;
    double m = std::frexp(val, &exp2);
    uint64_t mant = (uint64_t)std::ldexp(m, 53);
    if (std::ldexp((double)mant, exp2 - 53) != val) throw std::runtime_error("fmt_dec frexp mismatch");
    BigInt num((int64_t)mant);
    for (int k = 0; k < pow10; ++k) num.mul_add_small(10U, 0U);
    int e = exp2 - 53;
    if (e >= 0) {
        for (int k = 0; k < e; ++k) num.mul_add_small(2U, 0U);
    } else {
        int sh = -e;
        bool rem = num.has_low_bits(sh);
        num.shr(sh);
        if (round_up && rem) num = BigInt::add_abs(num, BigInt(1));
    }
    return num;
}

static std::string fmt_fixed_bound(double val, int frac_digits, bool round_up) {
    std::string ds = double_scaled_int_exact(val, frac_digits, round_up).to_dec_abs();
    if ((int)ds.size() <= frac_digits) ds = std::string((size_t)(frac_digits + 1 - (int)ds.size()), '0') + ds;
    return ds.substr(0, ds.size() - (size_t)frac_digits) + "." + ds.substr(ds.size() - (size_t)frac_digits);
}

static std::string fmt_sci_bound(double val, int frac_digits, int neg_exp10, bool round_up) {
    // Formats val as d.ddddddde-NN where val * 10^neg_exp10 in [1, 10)
    std::string ds = double_scaled_int_exact(val, frac_digits + neg_exp10, round_up).to_dec_abs();
    if ((int)ds.size() != frac_digits + 1) throw std::runtime_error("fmt_sci unexpected exponent scale");
    char buf[32];
    std::snprintf(buf, sizeof(buf), "e-%02d", neg_exp10);
    return ds.substr(0, 1) + "." + ds.substr(1) + std::string(buf);
}

// ---------- Independent Global Step Verification in FE_UPWARD ----------
static Iv f_cor_iv(const Iv& x) {
    return Iv::rat(19591, 100000) - Iv::rat(28868, 100000) * x + Iv::rat(75, 1000) * (x * x);
}
static double clip_hi_feup(double q_lo) {
    if (q_lo < 0.0) return 1.0;
    Iv q = Iv::point(q_lo);
    Iv w = sqrt_iv(max0(THREE_IV - Iv::point(2.0) * q * q)) / THREE_IV;
    if (q_lo >= 1.0) return w.hi;
    return ((ONE_IV - Iv::point(2.0) * q / THREE_IV + w) * Iv::point(0.5)).hi;
}
static double trace_lo_feup(double u, double x0, double x1, const Iv& s_iv) {
    if (x1 >= s_iv.lo()) return 0.0;
    Iv xs1 = Iv::point(x1) / s_iv;
    Iv xs0 = Iv::point(x0) / s_iv;
    // Outward / perpendicular bisector case (e . v0 >= 0): q >= u / s
    double q_out = (Iv::point(u) / s_iv).lo();
    double cl_out = clip_hi_feup(q_out);
    Iv factor_out = Iv::rat(196, 1000) - Iv::rat(183, 1000) * xs0;
    double out = (f_cor_iv(xs1) - Iv::point(cl_out) * Iv::point(std::max(0.0, factor_out.hi))).lo();
    // Inward bisector case (e . v0 < 0): q >= (u - x1/sqrt(2)) / s
    Iv inv_sq2 = sqrt_iv(Iv::rat(1, 2));
    double q_in = ((Iv::point(u) - inv_sq2 * Iv::point(x1)) / s_iv).lo();
    double mass = clip_hi_feup(q_in);
    Iv root = sqrt_iv(max0(ONE_IV - xs1 * xs1));
    double inward = (Iv::rat(19591, 100000) * (root - Iv::point(mass))).lo();
    return std::min(out, inward);
}
static double cap_int_hi_feup(const Iv& center_iv, double m2_hi, const Iv& left_iv, bool has_right, const Iv& right_iv) {
    if (m2_hi <= 0.0) return 0.0;
    double m = sqrt_iv(Iv::point(m2_hi)).hi;
    double x = std::max(-m, std::min(m, (left_iv - center_iv).lo()));
    double y = has_right ? std::max(-m, std::min(m, (right_iv - center_iv).hi)) : m;
    if (y <= x) return 0.0;
    Iv ix = Iv::point(x), iy = Iv::point(y), im = Iv::point(m);
    Iv res = (iy - ix) * (im * im - (ix * ix + ix * iy + iy * iy) / THREE_IV);
    return std::max(0.0, res.hi);
}
static double loss_hi_feup(double u, double x) {
    const Iv a_iv = Iv::rat(2, 1), ell_iv = Iv::rat(6, 5);
    Iv c = ONE_IV - ONE_IV / (a_iv * a_iv);
    Iv iu = Iv::point(u), ix = Iv::point(x);
    double m2_1 = ((iu * iu / (a_iv * a_iv - ONE_IV) - ix * ix) / c).hi;
    double i1 = (c * Iv::point(cap_int_hi_feup(iu / c, m2_1, ell_iv, true, a_iv))).hi;
    double m2_2 = (ONE_IV - ix * ix).hi;
    double i2 = cap_int_hi_feup(iu, m2_2, a_iv, false, ZERO_IV);
    return (Iv::rat(3, 4) * (Iv::point(i1) + Iv::point(i2))).hi;
}

static void verify_global_feup() {
    std::feclearexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO);
    const Iv a_iv = Iv::rat(2, 1), ell_iv = Iv::rat(6, 5);
    const Iv S_iv = Iv::rat(171, 100), Cch_iv = Iv::rat(589, 100), Y_iv = Iv::rat(951, 1000);
    const Iv K2 = Iv::rat(2, 9);
    const Iv k_iv = sqrt_iv(K2);
    struct B4 { double u, v, x, y; };
    // Cover a certified superset of [ell - 1, a + 1] x [0, 1]
    std::vector<B4> st = {{(ell_iv - ONE_IV).lo(), (a_iv + ONE_IV).hi, 0.0, 1.0}};
    int n_ch = 0;
    while (!st.empty()) {
        auto b = st.back(); st.pop_back();
        double top = loss_hi_feup(b.v, b.x);
        double tr = trace_lo_feup(b.u, b.x, b.y, S_iv);
        if (top == 0.0 || top <= (Cch_iv * Iv::point(tr)).lo()) { ++n_ch; continue; }
        if (std::max(b.v - b.u, b.y - b.x) <= 1e-7) throw std::runtime_error("Global vertex charge failed!");
        if (b.v - b.u > b.y - b.x) {
            double m = 0.5 * (b.u + b.v);
            st.push_back({b.u, m, b.x, b.y}); st.push_back({m, b.v, b.x, b.y});
        } else {
            double m = 0.5 * (b.x + b.y);
            st.push_back({b.u, b.v, b.x, m}); st.push_back({b.u, b.v, m, b.y});
        }
    }
    for (size_t idx = 0; idx < WEIGHTS_R.size(); ++idx) {
        Iv t_iv = Iv::from_rat(WEIGHTS_R[idx].first);
        double goal_hi = Iv::from_rat(G_GOALS_R[idx]).hi;
        // Cover a certified superset of [ell, a] x [0, k*t]
        std::vector<B4> mst = {{ell_iv.lo(), a_iv.hi, 0.0, (k_iv * t_iv).hi}};
        while (!mst.empty()) {
            auto b = mst.back(); mst.pop_back();
            double r = (t_iv * k_iv * Iv::point(b.v) / a_iv).hi;
            if (b.x > r) continue;
            double r2mx2 = (Iv::point(r)*Iv::point(r) - Iv::point(b.x)*Iv::point(b.x)).hi;
            double u = (Iv::point(b.u) - sqrt_iv(max0(Iv::point(r2mx2)))).lo();
            if (trace_lo_feup(u, b.x, std::min(r, b.y), Y_iv) >= goal_hi) continue;
            if (std::max(b.v - b.u, b.y - b.x) <= 1e-7) throw std::runtime_error("Global y_trace failed!");
            if (b.v - b.u > b.y - b.x) {
                double m = 0.5 * (b.u + b.v);
                mst.push_back({b.u, m, b.x, b.y}); mst.push_back({m, b.v, b.x, b.y});
            } else {
                double m = 0.5 * (b.x + b.y);
                mst.push_back({b.u, b.v, b.x, m}); mst.push_back({b.u, b.v, m, b.y});
            }
        }
    }
    int M = (int)WEIGHTS_R.size();
    std::vector<double> W_suf(M, 0.0);
    for (int i = 0; i < M; ++i) {
        Iv acc = ZERO_IV;
        for (int j = i; j < M; ++j) {
            Iv tj = Iv::from_rat(WEIGHTS_R[j].first);
            Iv wj = Iv::from_rat(WEIGHTS_R[j].second);
            acc = acc + wj * sqrt_iv(ONE_IV / (ONE_IV - K2 * tj * tj));
        }
        W_suf[i] = acc.hi;
    }
    double C_star = 0.0;
    auto dfs_prof = [&](auto& self, int start, Rat g_sum, double cost) -> void {
        if (cost > C_star) C_star = cost;
        for (int i = start; i < M; ++i) {
            Rat ng = g_sum + G_GOALS_R[i];
            if (ng <= Rat(1, 1)) self(self, i, ng, (Iv::point(cost) + Iv::point(W_suf[i])).hi);
        }
    };
    dfs_prof(dfs_prof, 0, Rat(0, 1), 0.0);

    Iv R_iv = Iv::rat(84, 1000);
    Iv term1 = Iv::point(6.0) - Iv::point(12.0) * R_iv * (Iv::point(2.0)*a_iv/THREE_IV + (ell_iv*ell_iv*ell_iv)/(THREE_IV*a_iv*a_iv));
    Iv term2 = Iv::rat(16, 3) * Iv::rat(9562, 10000) * Cch_iv * R_iv;
    Iv I_iv = K2 * R_iv * R_iv * (term1 - term2);
    Iv sq2 = sqrt_iv(Iv::point(2.0));
    Iv beta = I_iv * Iv::point(6.0) * sq2 * PI_IV / Iv::point(C_star);
    Iv emp = beta / (ONE_IV + beta);
    if (std::fegetround() != FE_UPWARD || std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO) != 0)
        throw std::runtime_error("FE_UPWARD or IEEE-754 exception fault during global verification!");
    if (!I_iv.is_valid() || !beta.is_valid() || !emp.is_valid() || !std::isfinite(C_star))
        throw std::runtime_error("Nonfinite global bound in FE_UPWARD!");
    std::string c_str = fmt_fixed_bound(C_star, 9, true);
    std::string i_str = fmt_fixed_bound(I_iv.lo(), 12, false);
    std::string e_str = fmt_sci_bound(emp.lo(), 10, 5, false);
    std::printf("Global FE_UPWARD: charge_boxes=%d, C_star<=%s, I>=%s, empty>=%s\n",
                n_ch, c_str.c_str(), i_str.c_str(), e_str.c_str());
    if (!(emp.lo() > Iv::rat(3, 100000).hi)) throw std::runtime_error("Global target 99997/100000 FAILED in FE_UPWARD!");
    std::printf("Global PASS: phi_cong(T) <= 99997/100000 = 1 - 3e-5 certified!\n");
}

// ---------- Exact Arbitrary-Precision Rational Group & Tree Verification ----------
// All group box coordinates, splits, zone distance checks, and box reductions use exact
// arbitrary-precision BigInt rationals (matching exact_arb.py bit-for-bit, zero overflow!).
struct Group { int n, k; Rat x, y, u, v; };

static bool dist_lt_exact(const Rat& dr, const Rat& sr, const Rat& z_r) {
    if (Rat(3) * sr >= dr) return dr < z_r;
    return Rat(9) * (dr * dr + sr * sr) - Rat(6) * dr * sr < Rat(8) * z_r * z_r;
}
static bool dist_ge_exact(const Rat& dr, const Rat& sr, const Rat& z_r) {
    if (z_r <= Rat(0)) return true;
    if (Rat(3) * sr >= dr) return dr >= z_r;
    return Rat(9) * (dr * dr + sr * sr) - Rat(6) * dr * sr >= Rat(8) * z_r * z_r;
}

static bool reduce_groups(std::vector<Group>& gs) {
    for (int it = 0; it < 3; ++it) {
        for (size_t j = 0; j < gs.size(); ++j) {
            auto& g = gs[j];
            if (ZONES_R[g.k + 1] < g.y) g.y = ZONES_R[g.k + 1];
            if (-g.y > g.u) g.u = -g.y;
            for (size_t o = 0; o < gs.size(); ++o) {
                if (o == j && g.n < 2) continue;
                Rat cap = SQ3_HI_R * (g.y + gs[o].y);
                if (gs[o].u > cap && cap < g.v) g.v = cap;
                Rat um = (g.u < gs[o].u) ? g.u : gs[o].u;
                if (um > Rat(0)) {
                    Rat xlb = um * INV_SQ3_LO_R - gs[o].y;
                    if (xlb > g.x) g.x = xlb;
                }
            }
            if (g.x > g.y || g.u > g.v) return false;
            if (!dist_lt_exact(g.x, g.v, ZONES_R[g.k + 1])) return false;
            Rat u2 = (g.u > -g.y) ? g.u : -g.y;
            if (!dist_ge_exact(g.y, u2, ZONES_R[g.k])) return false;
        }
    }
    return true;
}

static std::vector<Group> root_groups(int n0, int n1, int m) {
    std::vector<Group> out;
    int cnts[3] = {n0, n1, m};
    for (int k = 0; k < 3; ++k) {
        if (cnts[k] > 0)
            out.push_back({cnts[k], k, ZONES_R[k] * INV_SQ3_LO_R, ZONES_R[k + 1], -ZONES_R[k + 1], Rat(1, 1)});
    }
    return out;
}

static bool check_infeasible_feup(const std::vector<Group>& gs, int kind, int r_idx) {
    if (kind == 0) {
        if (r_idx < 0 || r_idx >= (int)T_RADS_R.size()) return false;
        Iv t = Iv::from_rat(T_RADS_R[r_idx]);
        Iv tot = ZERO_IV;
        for (const auto& g : gs) {
            Rat u2 = (g.u > -g.y) ? g.u : -g.y;
            tot = tot + Iv::point((double)g.n) * F_disk_iv(t, Iv::from_rat(g.y), Iv::from_rat(u2));
        }
        return tot.lo() > (FREE_IV * t * t).hi;
    } else if (kind == 1) {
        if (r_idx < 0 || r_idx >= (int)R_RADS_R.size()) return false;
        Iv rho = Iv::from_rat(R_RADS_R[r_idx]);
        Iv tot = ZERO_IV;
        for (const auto& g : gs) {
            Rat u2 = (g.u > -g.y) ? g.u : -g.y;
            double lb = sigma_sphere_iv(rho, Iv::from_rat(g.y), Iv::from_rat(u2)).lo();
            if (R_RADS_R[r_idx] > ZONES_R[g.k + 1]) {
                lb = std::max(lb, a_star_lo_d(Iv::from_rat(ZONES_R[g.k + 1]) / rho));
            }
            tot = tot + Iv::point((double)g.n) * Iv::point(lb);
        }
        return tot.lo() > FREE_IV.hi;
    }
    return false;
}

static bool e3_pair_clb_lo(const Rat& a1, const Rat& b1, const Rat& a2, const Rat& b2, double& clb_lo) {
    if (b1 > Rat(0) && b1 < a2) { clb_lo = (ONE_IV / Iv::from_rat(b1) - ONE_IV / Iv::from_rat(a2)).lo(); return clb_lo > 0.0; }
    if (b2 > Rat(0) && b2 < a1) { clb_lo = (ONE_IV / Iv::from_rat(b2) - ONE_IV / Iv::from_rat(a1)).lo(); return clb_lo > 0.0; }
    return false;
}

struct WTerm { Iv t, w; };
struct MuTerm { Iv rho, mu; };
struct HTerm { Iv r, R, lam; };
struct MassTerm { Iv coeff; int kind; Iv r, R; };

static Iv phi_smooth_pt(const std::vector<WTerm>& wt, const std::vector<MuTerm>& mt, const std::vector<HTerm>& ht,
                        const Iv& ld, const Iv& ls, const Iv& d, const Iv& s) {
    Iv val = ld * d + ls * s;
    for (const auto& e : wt) val = val + e.w * F_disk_iv(e.t, d, s);
    for (const auto& e : mt) val = val - e.mu * sigma_sphere_iv(e.rho, d, s);
    for (const auto& e : ht) val = val - e.lam * H_lower_point_iv(d, s, e.r, e.R);
    return val;
}

static double phi_smooth_ub(const std::vector<WTerm>& wt, const std::vector<MuTerm>& mt, const std::vector<HTerm>& ht,
                            const Iv& ld, const Iv& ls, double x, double y, double u, double v) {
    Iv ix = Iv::point(x), iy = Iv::point(y), iu = Iv::point(u), ivv = Iv::point(v);
    Iv gd = ld, gs = ls;
    for (const auto& e : wt) {
        auto [dl, dh] = dF_dd_iv(e.t, ix, iy, iu, ivv);
        auto [sl, sh] = dF_ds_iv(e.t, ix, iy, iu, ivv);
        gd = gd + e.w * Iv::from_bounds(dl, dh);
        gs = gs + e.w * Iv::from_bounds(sl, sh);
    }
    for (const auto& e : mt) {
        auto [dl, dh] = dA_dd_iv(e.rho, ix, iy, iu, ivv);
        auto [sl, sh] = dA_ds_iv(e.rho, ix, iy, iu, ivv);
        gd = gd - e.mu * Iv::from_bounds(dl, dh);
        gs = gs - e.mu * Iv::from_bounds(sl, sh);
    }
    for (const auto& e : ht) {
        double dl, dh, sl, sh;
        dH_dd_ds_iv(e.r, e.R, ix, iy, iu, ivv, dl, dh, sl, sh);
        gd = gd - e.lam * Iv::from_bounds(dl, dh);
        gs = gs - e.lam * Iv::from_bounds(sl, sh);
    }
    if (!gd.is_valid() || !gs.is_valid()) return std::numeric_limits<double>::quiet_NaN();
    double Dp[2]; int nD = 0; double ed = 0.0;
    if (gd.hi <= 0.0) Dp[nD++] = x;
    else if (gd.lo() >= 0.0) Dp[nD++] = y;
    else {
        Dp[nD++] = x; Dp[nD++] = y;
        Iv ed_iv = (Iv::point(gd.hi) - Iv::point(gd.lo())) * (iy - ix) * Iv::point(0.25);
        if (!ed_iv.is_valid()) return std::numeric_limits<double>::quiet_NaN();
        ed = ed_iv.hi;
    }
    double Sp[2]; int nS = 0; double es = 0.0;
    if (gs.hi <= 0.0) Sp[nS++] = u;
    else if (gs.lo() >= 0.0) Sp[nS++] = v;
    else {
        Sp[nS++] = u; Sp[nS++] = v;
        Iv es_iv = (Iv::point(gs.hi) - Iv::point(gs.lo())) * (ivv - iu) * Iv::point(0.25);
        if (!es_iv.is_valid()) return std::numeric_limits<double>::quiet_NaN();
        es = es_iv.hi;
    }
    double mx = 0.0; bool have_mx = false;
    for (int i = 0; i < nD; ++i)
        for (int j = 0; j < nS; ++j) {
            Iv pt = phi_smooth_pt(wt, mt, ht, ld, ls, Iv::point(Dp[i]), Iv::point(Sp[j]));
            if (!pt.is_valid()) return std::numeric_limits<double>::quiet_NaN();
            mx = have_mx ? fmax_nan(mx, pt.hi) : pt.hi;
            have_mx = true;
        }
    if (!have_mx) return std::numeric_limits<double>::quiet_NaN();
    Iv res = Iv::point(mx) + Iv::point(ed) + Iv::point(es);
    return res.is_valid() ? res.hi : std::numeric_limits<double>::quiet_NaN();
}

static double mass_ub(const std::vector<MassTerm>& mst, double x, double y, double u, double v) {
    Iv tot = ZERO_IV;
    for (const auto& e : mst) {
        if (!e.coeff.is_valid()) return std::numeric_limits<double>::quiet_NaN();
        Iv m_iv;
        if (e.kind == 0) m_iv = M_in1_box_iv(x, y, u, v, e.r, e.R);
        else if (e.kind == 1) m_iv = M_in2_box_iv(x, y, u, v, e.r, e.R);
        else if (e.kind == 2) m_iv = M_in1_box_iv(x, y, u, v, e.r, e.R) + M_in2_box_iv(x, y, u, v, e.r, e.R);
        else m_iv = M_out_box_iv(x, y, u, v, e.r, e.R);
        tot = tot + e.coeff * m_iv;
        if (!tot.is_valid()) return std::numeric_limits<double>::quiet_NaN();
    }
    return tot.hi;
}

struct RTCut {
    int ct = 0, si = 0, g0 = 0;
    Rat u0, v0, lam;
    std::vector<std::array<Rat, 3>> pots;
};
struct PCut { int pt = 0, ga = 0, gb = 0; Rat gam; };

static bool req_int(const JVal& v) { return v.kind == JVal::JINT; }
static bool req_pos_int(const JVal& v) { return v.kind == JVal::JINT && v.iv > BigInt(0); }
static bool req_int_range(const JVal& v, int64_t lo, int64_t hi, int& out) {
    if (v.kind != JVal::JINT) return false;
    try {
        int64_t x = v.iv.to_i64();
        if (x < lo || x > hi) return false;
        out = (int)x;
        return true;
    } catch (...) { return false; }
}

static bool verify_leaf_node(const std::vector<Group>& gs, const JVal& rec, bool has_unc, int& n_rt_out, int& n_p_out) {
    std::feclearexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO);
    int G = (int)gs.size();
    if (rec.kind != JVal::JARR || (rec.av.size() != 5 && rec.av.size() != 6)) return false;
    if (rec.av[1].kind != JVal::JARR || rec.av[2].kind != JVal::JARR ||
        rec.av[3].kind != JVal::JARR || rec.av[4].kind != JVal::JARR) return false;
    if (rec.av.size() == 6 && rec.av[5].kind != JVal::JARR) return false;
    const auto& w_rec = rec.av[1].av;
    const auto& mu_rec = rec.av[2].av;
    const auto& rt_rec = rec.av[3].av;
    const auto& c_rec = rec.av[4].av;
    if ((int)c_rec.size() != G) return false;

    std::vector<WTerm> wt;
    std::vector<bool> seen_w(T_RADS_R.size(), false);
    Iv w_quad = ZERO_IV;
    for (const auto& e : w_rec) {
        int idx = 0;
        if (e.kind != JVal::JARR || e.av.size() != 3) return false;
        if (!req_int_range(e.av[0], 0, (int64_t)T_RADS_R.size() - 1, idx)) return false;
        if (!req_int(e.av[1]) || !req_pos_int(e.av[2])) return false;
        if (seen_w[idx]) return false; // reject duplicate disk-weight indices!
        seen_w[idx] = true;
        Rat w(e.av[1].iv, e.av[2].iv);
        if (w > weight_cap(T_RADS_R[idx])) return false;
        Iv t_iv = Iv::from_rat(T_RADS_R[idx]), w_iv = Iv::from_rat(w);
        wt.push_back({t_iv, w_iv});
        w_quad = w_quad + w_iv * t_iv * t_iv;
    }

    std::vector<std::pair<Rat, Rat>> mu_raw;
    Iv mu_sum = ZERO_IV;
    for (const auto& e : mu_rec) {
        int idx = 0;
        if (e.kind != JVal::JARR || e.av.size() != 3) return false;
        if (!req_int_range(e.av[0], 0, (int64_t)R_RADS_R.size() - 1, idx)) return false;
        if (!req_int(e.av[1]) || !req_pos_int(e.av[2])) return false;
        Rat mu(e.av[1].iv, e.av[2].iv);
        if (mu < Rat(0)) return false;
        mu_raw.push_back({R_RADS_R[idx], mu});
        mu_sum = mu_sum + Iv::from_rat(mu);
    }

    std::vector<RTCut> rts;
    Iv rt_rhs = ZERO_IV;
    for (const auto& e : rt_rec) {
        if (e.kind != JVal::JARR || e.av.size() < 2) return false;
        RTCut c{};
        if (!req_int_range(e.av[0], 0, 4, c.ct)) return false;
        if (!req_int_range(e.av[1], 0, (int64_t)SHELLS_R.size() - 1, c.si)) return false;
        Rat r = SHELLS_R[c.si].first, R = SHELLS_R[c.si].second;
        if (c.ct == 0 || c.ct == 1) {
            if (e.av.size() != 7) return false;
            if (!req_int_range(e.av[2], 0, G - 1, c.g0) || gs[c.g0].n != 1) return false;
            if (!req_int(e.av[3]) || e.av[3].iv != BigInt(0) || !req_pos_int(e.av[4])) return false;
            if (!req_int(e.av[5]) || !req_pos_int(e.av[6])) return false;
            c.lam = Rat(e.av[5].iv, e.av[6].iv);
            if (c.lam < Rat(0)) return false;
            rt_rhs = rt_rhs + Iv::from_rat(c.lam) * FREE_IV;
        } else if (c.ct == 4) {
            if (e.av.size() != 9) return false;
            if (!req_int(e.av[2]) || !req_pos_int(e.av[3]) || !req_int(e.av[4]) || !req_pos_int(e.av[5]) ||
                e.av[6].kind != JVal::JARR || !req_int(e.av[7]) || !req_pos_int(e.av[8])) return false;
            c.u0 = Rat(e.av[2].iv, e.av[3].iv);
            c.v0 = Rat(e.av[4].iv, e.av[5].iv);
            c.lam = Rat(e.av[7].iv, e.av[8].iv);
            if (c.u0 > Rat(0) || c.v0 > Rat(0) || c.lam < Rat(0)) return false;
            const auto& ps = e.av[6].av;
            if ((int)ps.size() != G) return false;
            for (int g = 0; g < G; ++g) {
                if (ps[g].kind != JVal::JARR || ps[g].av.size() != 6) return false;
                if (!req_int(ps[g].av[0]) || !req_pos_int(ps[g].av[1]) ||
                    !req_int(ps[g].av[2]) || !req_pos_int(ps[g].av[3]) ||
                    !req_int(ps[g].av[4]) || !req_pos_int(ps[g].av[5])) return false;
                c.pots.push_back({Rat(ps[g].av[0].iv, ps[g].av[1].iv), Rat(ps[g].av[2].iv, ps[g].av[3].iv), Rat(ps[g].av[4].iv, ps[g].av[5].iv)});
            }
            Iv pen = ZERO_IV;
            for (int g = 0; g < G; ++g) {
                const auto& gr = gs[g];
                const auto& pt = c.pots[g];
                if (gr.y > Rat(0) && gr.x < R) {
                    Rat sv = c.u0 + pt[1];
                    if (sv > Rat(0)) pen = pen + Iv::point((double)gr.n) * Iv::from_rat(gr.y) * Iv::from_rat(sv) * Iv::from_rat(sv) * Iv::point(0.25);
                }
                if (gr.u < Rat(0)) {
                    Rat sv = c.u0 + pt[2];
                    if (sv > Rat(0)) pen = pen + Iv::point((double)gr.n) * Iv::from_rat(-gr.u) * Iv::from_rat(sv) * Iv::from_rat(sv) * Iv::point(0.25);
                }
                if (gr.v > Rat(0)) {
                    Rat sv = pt[0] + c.v0;
                    if (sv > Rat(0)) pen = pen + Iv::point((double)gr.n) * Iv::from_rat(gr.v) * Iv::from_rat(sv) * Iv::from_rat(sv) * Iv::point(0.25);
                }
            }
            for (int g = 0; g < G; ++g) {
                const auto& gr = gs[g];
                if (gr.v <= Rat(0)) continue;
                Rat a1 = (gr.u > Rat(0)) ? gr.u : Rat(0), b1 = gr.v;
                const Rat& ug = c.pots[g][0];
                for (int h = 0; h < G; ++h) {
                    const auto& hr = gs[h];
                    int pairs = (g != h) ? (gr.n * hr.n) : (gr.n * (gr.n - 1));
                    if (pairs <= 0) continue;
                    if (hr.y > Rat(0) && hr.x < R) {
                        Rat sv = ug + c.pots[h][1];
                        if (sv > Rat(0)) {
                            double clb_lo = 0.0;
                            if (!e3_pair_clb_lo(a1, b1, hr.x, hr.y, clb_lo)) return false;
                            pen = pen + Iv::point((double)pairs) * Iv::from_rat(sv) * Iv::from_rat(sv) / (Iv::point(4.0) * Iv::point(clb_lo));
                        }
                    }
                    if (hr.u < Rat(0)) {
                        Rat sv = ug + c.pots[h][2];
                        if (sv > Rat(0)) {
                            Rat a2 = (-hr.v > Rat(0)) ? -hr.v : Rat(0), b2 = -hr.u;
                            double clb_lo = 0.0;
                            if (!e3_pair_clb_lo(a1, b1, a2, b2, clb_lo)) return false;
                            pen = pen + Iv::point((double)pairs) * Iv::from_rat(sv) * Iv::from_rat(sv) / (Iv::point(4.0) * Iv::point(clb_lo));
                        }
                    }
                }
            }
            Iv UL = ONE_IV / Iv::from_rat(r) - ONE_IV / Iv::from_rat(R);
            Iv rhs_e3 = FREE_IV * (UL - Iv::from_rat(c.u0) - Iv::from_rat(c.v0)) + pen;
            rt_rhs = rt_rhs + Iv::from_rat(c.lam) * rhs_e3;
        } else return false;
        rts.push_back(std::move(c));
    }

    std::vector<PCut> pcs;
    Iv p_rhs = ZERO_IV;
    if (rec.av.size() == 6) {
        for (const auto& e : rec.av[5].av) {
            if (e.kind != JVal::JARR || e.av.size() != 5) return false;
            PCut pc{};
            if (!req_int_range(e.av[0], 0, 2, pc.pt)) return false;
            if (!req_int_range(e.av[1], 0, G - 1, pc.ga)) return false;
            if (!req_int_range(e.av[2], 0, G - 1, pc.gb)) return false;
            if (!req_int(e.av[3]) || !req_pos_int(e.av[4])) return false;
            pc.gam = Rat(e.av[3].iv, e.av[4].iv);
            if (pc.gam < Rat(0)) return false;
            if (pc.pt == 0) {
                if (pc.ga == pc.gb || gs[pc.gb].u < gs[pc.ga].v) return false;
            } else if (pc.pt == 1) {
                if (pc.ga == pc.gb) return false;
                Rat um = (gs[pc.ga].u < gs[pc.gb].u) ? gs[pc.ga].u : gs[pc.gb].u;
                if (um <= Rat(0)) return false;
                p_rhs = p_rhs + Iv::from_rat(pc.gam) * Iv::point((double)(gs[pc.ga].n * gs[pc.gb].n)) * Iv::from_rat(um);
            } else if (pc.pt == 2) {
                if (pc.ga != pc.gb || gs[pc.ga].n < 2 || gs[pc.ga].u <= Rat(0)) return false;
                p_rhs = p_rhs + Iv::from_rat(pc.gam) * Iv::point((double)gs[pc.ga].n) * Iv::from_rat(gs[pc.ga].u);
            } else return false;
            pcs.push_back(pc);
        }
    }

    std::vector<Iv> c_ivs(G);
    Iv lhs = ZERO_IV;
    for (int g = 0; g < G; ++g) {
        if (c_rec[g].kind != JVal::JARR || c_rec[g].av.size() != 2) return false;
        if (!req_int(c_rec[g].av[0]) || !req_pos_int(c_rec[g].av[1])) return false;
        c_ivs[g] = Iv::from_rat(Rat(c_rec[g].av[0].iv, c_rec[g].av[1].iv));
        lhs = lhs + Iv::point((double)gs[g].n) * c_ivs[g];
    }
    Iv rhs_b = FREE_IV * (w_quad - mu_sum) - rt_rhs + p_rhs - ONE_IV;
    if (!w_quad.is_valid() || !mu_sum.is_valid() || !rt_rhs.is_valid() || !p_rhs.is_valid() ||
        !lhs.is_valid() || !rhs_b.is_valid() || !(lhs.hi <= rhs_b.lo())) return false;

    auto build_group_terms = [&](int g_idx, bool is_unc, std::vector<MuTerm>& mt, std::vector<HTerm>& ht, std::vector<MassTerm>& mst) {
        std::map<Rat, Iv> mmap;
        for (const auto& kv : mu_raw) {
            auto it = mmap.find(kv.first);
            if (it == mmap.end()) mmap[kv.first] = Iv::from_rat(kv.second);
            else it->second = it->second + Iv::from_rat(kv.second);
        }
        std::map<int, Iv> hmap;
        for (const auto& c : rts) {
            if (c.lam == Rat(0)) continue;
            Rat r = SHELLS_R[c.si].first, R = SHELLS_R[c.si].second;
            Iv r_iv = Iv::from_rat(r), R_iv = Iv::from_rat(R), lam_iv = Iv::from_rat(c.lam);
            auto add_mu = [&](const Rat& rad, const Iv& v) {
                auto it = mmap.find(rad);
                if (it == mmap.end()) mmap[rad] = v; else it->second = it->second + v;
            };
            if (c.ct == 0 || c.ct == 1) {
                if (is_unc) { add_mu(r, lam_iv); mst.push_back({lam_iv, 3, r_iv, R_iv}); }
                else if (c.ct == 0) {
                    add_mu(R, lam_iv);
                    if (g_idx == c.g0) mst.push_back({-lam_iv, 3, r_iv, R_iv});
                    else mst.push_back({lam_iv, 2, r_iv, R_iv});
                } else {
                    add_mu(r, lam_iv);
                    if (g_idx == c.g0) mst.push_back({-lam_iv, 2, r_iv, R_iv});
                    else mst.push_back({lam_iv, 3, r_iv, R_iv});
                }
            } else {
                auto it = hmap.find(c.si);
                if (it == hmap.end()) hmap[c.si] = lam_iv; else it->second = it->second + lam_iv;
                if (c.u0 != Rat(0)) add_mu(r, lam_iv * Iv::from_rat(-c.u0));
                if (c.v0 != Rat(0)) add_mu(R, lam_iv * Iv::from_rat(-c.v0));
                if (is_unc) {
                    Rat vmax = (c.v0 > Rat(0)) ? c.v0 : Rat(0);
                    Rat umax = (c.u0 > Rat(0)) ? c.u0 : Rat(0);
                    for (const auto& p : c.pots) {
                        if (p[1] > vmax) vmax = p[1];
                        if (p[2] > vmax) vmax = p[2];
                        if (p[0] > umax) umax = p[0];
                    }
                    if (vmax > Rat(0)) mst.push_back({lam_iv * Iv::from_rat(vmax), 3, r_iv, R_iv});
                    if (umax > Rat(0)) mst.push_back({lam_iv * Iv::from_rat(umax), 2, r_iv, R_iv});
                } else {
                    const auto& p = c.pots[g_idx];
                    if (p[0] != Rat(0)) mst.push_back({-(lam_iv * Iv::from_rat(p[0])), 3, r_iv, R_iv});
                    if (p[1] != Rat(0)) mst.push_back({-(lam_iv * Iv::from_rat(p[1])), 0, r_iv, R_iv});
                    if (p[2] != Rat(0)) mst.push_back({-(lam_iv * Iv::from_rat(p[2])), 1, r_iv, R_iv});
                }
            }
        }
        for (const auto& kv : mmap) mt.push_back({Iv::from_rat(kv.first), kv.second});
        for (const auto& kv : hmap) ht.push_back({Iv::from_rat(SHELLS_R[kv.first].first), Iv::from_rat(SHELLS_R[kv.first].second), kv.second});
    };

    struct Box { double x, y, u, v; };
    for (int g = 0; g < G; ++g) {
        std::vector<MuTerm> mt; std::vector<HTerm> ht; std::vector<MassTerm> mst;
        build_group_terms(g, false, mt, ht, mst);
        Iv ld = ZERO_IV, ls = ZERO_IV;
        for (const auto& pc : pcs) {
            Iv ag = Iv::from_rat(pc.gam);
            if (pc.pt == 0) {
                if (g == pc.ga) { Iv nb = Iv::point((double)gs[pc.gb].n); ld = ld + nb * ag * SQ3_IV; ls = ls - nb * ag; }
                else if (g == pc.gb) { Iv na = Iv::point((double)gs[pc.ga].n); ld = ld + na * ag * SQ3_IV; }
            } else if (pc.pt == 1) {
                if (g == pc.ga) ld = ld + Iv::point((double)gs[pc.gb].n) * ag * SQ3_IV;
                else if (g == pc.gb) ld = ld + Iv::point((double)gs[pc.ga].n) * ag * SQ3_IV;
            } else if (pc.pt == 2) {
                if (g == pc.ga) ld = ld + 2.0 * ag * SQ3_IV;
            }
        }
        for (const auto& m : mt) if (!m.mu.is_valid()) return false;
        for (const auto& h : ht) if (!h.lam.is_valid()) return false;
        for (const auto& m : mst) if (!m.coeff.is_valid()) return false;
        if (!ld.is_valid() || !ls.is_valid() || !c_ivs[g].is_valid()) return false;
        double bx_lo = Iv::from_rat(gs[g].x).lo(), bx_hi = Iv::from_rat(gs[g].y).hi;
        double bu_lo = Iv::from_rat(gs[g].u).lo(), bu_hi = Iv::from_rat(gs[g].v).hi;
        double z_lo = Iv::from_rat(ZONES_R[gs[g].k]).lo(), z_hi = Iv::from_rat(ZONES_R[gs[g].k + 1]).hi;
        double targ = c_ivs[g].lo();
        std::vector<Box> st = {{bx_lo, bx_hi, bu_lo, bu_hi}};
        int nsub = 0;
        while (!st.empty()) {
            Box b = st.back(); st.pop_back();
            double u = std::max(b.u, -b.y);
            if (u > b.v || !box_can_intersect_zone_iv(Iv::point(b.x), Iv::point(b.y), Iv::point(u), Iv::point(b.v), z_lo, z_hi)) continue;
            if (!ht.empty() && u < 0.0 && b.v > 0.0) { st.push_back({b.x, b.y, u, 0.0}); st.push_back({b.x, b.y, 0.0, b.v}); continue; }
            double hi_s = phi_smooth_ub(wt, mt, ht, ld, ls, b.x, b.y, u, b.v);
            double hi_m = mst.empty() ? 0.0 : mass_ub(mst, b.x, b.y, u, b.v);
            Iv sum_hi = Iv::point(hi_s) + Iv::point(hi_m);
            if (!sum_hi.is_valid()) return false;
            if (sum_hi.hi <= targ) { ++nsub; continue; }
            if (std::max(b.y - b.x, b.v - u) < 1e-6 || nsub + (int)st.size() >= 1500) return false;
            if (b.y - b.x >= b.v - u) { double m = 0.5*(b.x+b.y); st.push_back({b.x,m,u,b.v}); st.push_back({m,b.y,u,b.v}); }
            else { double m = 0.5*(u+b.v); st.push_back({b.x,b.y,u,m}); st.push_back({b.x,b.y,m,b.v}); }
        }
    }

    if (has_unc) {
        std::vector<MuTerm> mt; std::vector<HTerm> ht; std::vector<MassTerm> mst;
        build_group_terms(-1, true, mt, ht, mst);
        for (const auto& m : mt) if (!m.mu.is_valid()) return false;
        for (const auto& h : ht) if (!h.lam.is_valid()) return false;
        for (const auto& m : mst) if (!m.coeff.is_valid()) return false;
        std::vector<std::pair<Iv, double>> cnt_sig;
        for (size_t i = 0; i < R_RADS_R.size(); i += 2) {
            Iv rho = Iv::from_rat(R_RADS_R[i]);
            Iv tot = ZERO_IV;
            for (const auto& g : gs) {
                Rat u2 = (g.u > -g.y) ? g.u : -g.y;
                double lb = sigma_sphere_iv(rho, Iv::from_rat(g.y), Iv::from_rat(u2)).lo();
                if (R_RADS_R[i] > ZONES_R[g.k + 1]) lb = std::max(lb, a_star_lo_d(Iv::from_rat(ZONES_R[g.k + 1]) / rho));
                tot = tot + Iv::point((double)g.n) * Iv::point(lb);
            }
            if (!tot.is_valid()) return false;
            cnt_sig.push_back({rho, tot.lo()});
        }
        if ((R_RADS_R.size() - 1) % 2 != 0) {
            size_t i = R_RADS_R.size() - 1;
            Iv rho = Iv::from_rat(R_RADS_R[i]);
            Iv tot = ZERO_IV;
            for (const auto& g : gs) {
                Rat u2 = (g.u > -g.y) ? g.u : -g.y;
                double lb = sigma_sphere_iv(rho, Iv::from_rat(g.y), Iv::from_rat(u2)).lo();
                if (R_RADS_R[i] > ZONES_R[g.k + 1]) lb = std::max(lb, a_star_lo_d(Iv::from_rat(ZONES_R[g.k + 1]) / rho));
                tot = tot + Iv::point((double)g.n) * Iv::point(lb);
            }
            if (!tot.is_valid()) return false;
            cnt_sig.push_back({rho, tot.lo()});
        }
        std::vector<std::pair<Iv, double>> cnt_F;
        for (const auto& tr : T_RADS_R) {
            Iv t = Iv::from_rat(tr), tot = ZERO_IV;
            for (const auto& g : gs) {
                Rat u2 = (g.u > -g.y) ? g.u : -g.y;
                tot = tot + Iv::point((double)g.n) * F_disk_iv(t, Iv::from_rat(g.y), Iv::from_rat(u2));
            }
            if (!tot.is_valid()) return false;
            cnt_F.push_back({t, tot.lo()});
        }
        const Rat L4_MIN_R(358, 1000);
        const Iv l4_min_iv = Iv::from_rat(L4_MIN_R);
        const Iv z3_iv = Iv::from_rat(ZONES_R[3]);
        const Iv sq3_hi_iv = Iv::from_rat(SQ3_HI_R);
        const double l4_d_lo = Iv::from_rat(L4_MIN_R * INV_SQ3_LO_R).lo();
        std::vector<Box> st = {{l4_d_lo, z3_iv.hi, -z3_iv.hi, 1.0}};
        int nsub = 0;
        while (!st.empty()) {
            Box b = st.back(); st.pop_back();
            double u = std::max(b.u, -b.y), v = b.v;
            for (const auto& g : gs) {
                double cap = (sq3_hi_iv * (Iv::point(b.y) + Iv::point(Iv::from_rat(g.y).hi))).hi;
                if (Iv::from_rat(g.u).lo() > cap && cap < v) v = cap;
            }
            if (u > v || !box_can_intersect_zone_iv(Iv::point(b.x), Iv::point(b.y), Iv::point(u), Iv::point(v), l4_min_iv.lo(), z3_iv.hi)) continue;
            bool pruned = false;
            for (const auto& pr : cnt_sig) {
                double lb_u = sigma_sphere_iv(pr.first, Iv::point(b.y), Iv::point(u)).lo();
                if (pr.first.lo() > z3_iv.hi) lb_u = std::max(lb_u, a_star_lo_d(z3_iv / pr.first));
                if ((Iv::point(pr.second) + Iv::point(lb_u)).lo() > FREE_IV.hi) { pruned = true; break; }
            }
            if (pruned) { ++nsub; continue; }
            for (const auto& pt : cnt_F) {
                double lb_f = F_disk_iv(pt.first, Iv::point(b.y), Iv::point(u)).lo();
                if ((Iv::point(pt.second) + Iv::point(lb_f)).lo() > (FREE_IV * pt.first * pt.first).hi) { pruned = true; break; }
            }
            if (pruned) { ++nsub; continue; }
            if (!ht.empty() && u < 0.0 && v > 0.0) { st.push_back({b.x, b.y, u, 0.0}); st.push_back({b.x, b.y, 0.0, v}); continue; }
            double hi_s = phi_smooth_ub(wt, mt, ht, ZERO_IV, ZERO_IV, b.x, b.y, u, v);
            double hi_m = mst.empty() ? 0.0 : mass_ub(mst, b.x, b.y, u, v);
            Iv sum_hi = Iv::point(hi_s) + Iv::point(hi_m);
            if (!sum_hi.is_valid()) return false;
            if (sum_hi.hi <= 0.0) { ++nsub; continue; }
            if (std::max(b.y - b.x, v - u) < 1e-6 || nsub + (int)st.size() >= 3000) return false;
            if (b.y - b.x >= v - u) { double m = 0.5*(b.x+b.y); st.push_back({b.x,m,u,v}); st.push_back({m,b.y,u,v}); }
            else { double m = 0.5*(u+v); st.push_back({b.x,b.y,u,m}); st.push_back({b.x,b.y,m,v}); }
        }
    }

    if (std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO) != 0) return false;
    if (!rts.empty()) ++n_rt_out;
    if (!pcs.empty()) ++n_p_out;
    return true;
}

static bool verify_case_json(const std::string& path, int n0, int n1, int m,
                             int& leaves, int& rt_leaves, int& p_leaves, int& infeas, int& emp, int& splits,
                             int leaf_threads = 1) {
    std::feclearexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO);
    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    std::stringstream buf; buf << in.rdbuf();
    std::string content = buf.str();
    for (unsigned char b : content) {
        if (b == '\\' || b >= 0x7F || (b < 0x20 && b != '\t' && b != '\n' && b != '\r')) return false;
    }
    JVal root;
    try {
        JParser jp{content, 0};
        root = jp.parse();
        jp.ws();
        if (jp.i != content.size()) return false; // reject trailing garbage!
    } catch (...) { return false; }
    if (root.kind != JVal::JOBJ || !root.ov.count("case") || !root.ov.count("nodes")) return false;
    for (const auto& kv : root.ov) {
        if (kv.first != "case" && kv.first != "nodes" && kv.first != "stats") return false;
    }
    if (root.ov["case"].kind != JVal::JARR || root.ov["nodes"].kind != JVal::JARR) return false;
    const auto& c_arr = root.ov["case"].av;
    int cn0 = 0, cn1 = 0, cm = 0;
    if (c_arr.size() != 3 || !req_int_range(c_arr[0], 0, 5, cn0) || !req_int_range(c_arr[1], 0, 7, cn1) ||
        !req_int_range(c_arr[2], 0, 3, cm) || cn0 != n0 || cn1 != n1 || cm != m) return false;
    const auto& recs = root.ov["nodes"].av;
    size_t pos = 0;
    bool has_unc = (m == 3);

    struct LeafItem { std::vector<Group> gs; const JVal* rec; };
    std::vector<LeafItem> batch;
    if (leaf_threads > 1) batch.reserve(65536);
    auto flush_batch = [&]() -> bool {
        if (batch.empty()) return true;
        std::atomic<size_t> next_i{0};
        std::atomic<bool> bad{false};
        std::atomic<int> b_rt{0}, b_p{0};
        auto run_w = [&]() {
            ensure_fe_upward();
            int l_rt = 0, l_p = 0;
            while (!bad.load()) {
                size_t k = next_i.fetch_add(1);
                if (k >= batch.size()) break;
                if (!verify_leaf_node(batch[k].gs, *batch[k].rec, has_unc, l_rt, l_p)) {
                    bad.store(true);
                    return;
                }
            }
            if (std::fegetround() != FE_UPWARD || std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO) != 0) bad.store(true);
            b_rt.fetch_add(l_rt);
            b_p.fetch_add(l_p);
        };
        std::vector<std::thread> ths;
        for (int t = 0; t < leaf_threads; ++t) ths.emplace_back(run_w);
        for (auto& th : ths) th.join();
        rt_leaves += b_rt.load();
        p_leaves += b_p.load();
        leaves += (int)batch.size();
        batch.clear();
        return !bad.load();
    };

    auto walk = [&](auto& self, std::vector<Group> gs) -> bool {
        if (pos >= recs.size()) return false;
        const JVal& rec = recs[pos++];
        if (rec.kind != JVal::JARR || rec.av.empty() || rec.av[0].kind != JVal::JSTR) return false;
        const std::string& tag = rec.av[0].sv;
        bool ok_red = reduce_groups(gs);
        if (tag == "E") {
            if (rec.av.size() != 1 || ok_red) return false;
            ++emp; return true;
        }
        if (!ok_red) return false;
        if (tag == "I") {
            int kind = 0, r_idx = 0;
            if (rec.av.size() != 3 || !req_int_range(rec.av[1], 0, 1, kind)) return false;
            int64_t r_max = (kind == 0) ? (int64_t)T_RADS_R.size() - 1 : (int64_t)R_RADS_R.size() - 1;
            if (!req_int_range(rec.av[2], 0, r_max, r_idx)) return false;
            if (!check_infeasible_feup(gs, kind, r_idx)) return false;
            ++infeas; return true;
        }
        if (tag == "S") {
            int j = 0, ax = 0;
            if (rec.av.size() != 5 || !req_int_range(rec.av[1], 0, (int64_t)gs.size() - 1, j) ||
                !req_int_range(rec.av[2], 0, 1, ax) || !req_int(rec.av[3]) || !req_pos_int(rec.av[4])) return false;
            Rat mid(rec.av[3].iv, rec.av[4].iv);
            Group g = gs[j];
            Group b1 = g, b2 = g;
            if (ax == 0) {
                if (!(g.x < mid && mid < g.y)) return false;
                b1.y = mid; b2.x = mid;
            } else {
                if (!(g.u < mid && mid < g.v)) return false;
                b1.v = mid; b2.u = mid;
            }
            ++splits;
            for (int h = 0; h <= g.n; ++h) {
                std::vector<Group> ng(gs.begin(), gs.begin() + j);
                if (g.n - h > 0) { b1.n = g.n - h; ng.push_back(b1); }
                if (h > 0)       { b2.n = h;       ng.push_back(b2); }
                ng.insert(ng.end(), gs.begin() + j + 1, gs.end());
                if (!self(self, std::move(ng))) return false;
            }
            return true;
        }
        if (tag == "L") {
            if (leaf_threads > 1) {
                batch.push_back({std::move(gs), &rec});
                if (batch.size() >= 65536) return flush_batch();
                return true;
            }
            if (!verify_leaf_node(gs, rec, has_unc, rt_leaves, p_leaves)) return false;
            ++leaves; return true;
        }
        return false;
    };
    if (!walk(walk, root_groups(n0, n1, m))) return false;
    if (leaf_threads > 1 && !flush_batch()) return false;
    if (std::fegetround() != FE_UPWARD || std::fetestexcept(FE_INVALID | FE_OVERFLOW | FE_DIVBYZERO) != 0) return false;
    return pos == recs.size();
}

int main(int argc, char** argv) {
    ensure_fe_upward();
    verify_proven_constants();
    std::string nodes_dir = (argc > 1) ? argv[1] : "cert_v1/nodes";
    int n_threads = 1;
    for (int i = 1; i + 1 < argc; ++i) {
        if (std::string(argv[i]) == "--threads") n_threads = std::max(1, std::atoi(argv[i + 1]));
    }
    bool single_file = (argc >= 5 && std::string(argv[2]) != "--threads");
    auto t0 = std::chrono::steady_clock::now();
    if (single_file) {
        int n0 = std::atoi(argv[2]), n1 = std::atoi(argv[3]), m = std::atoi(argv[4]);
        int lv=0, rt=0, pl=0, inf=0, emp=0, sp=0;
        bool ok = verify_case_json(nodes_dir, n0, n1, m, lv, rt, pl, inf, emp, sp, n_threads);
        if (std::fegetround() != FE_UPWARD) ok = false;
        std::printf("SINGLE CASE (%d,%d,%d): %s (leaves=%d, rt=%d, p=%d, inf=%d, emp=%d)\n",
                    n0, n1, m, ok ? "PASS" : "FAIL", lv, rt, pl, inf, emp);
        return ok ? 0 : 1;
    }
    std::printf("=== Standalone C++17 Hardware FE_UPWARD Verifier (Track T4, Tao 102a) ===\n");
    verify_global_feup();

    double a0 = a_star_lo_d(Iv::from_rat(ZONES_R[1]));
    double a1 = a_star_lo_d(Iv::from_rat(ZONES_R[2]));
    double a2 = a_star_lo_d(Iv::from_rat(ZONES_R[3]));
    if (!((Iv::point(6.0) * Iv::point(a0)).lo() > FREE_IV.hi))
        throw std::runtime_error("max_n0=5 coverage bound failed!");
    for (int n0 = 0; n0 <= 5; ++n0) {
        if (!((Iv::point((double)n0) * Iv::point(a0) + Iv::point((double)(8 - n0)) * Iv::point(a1)).lo() > FREE_IV.hi))
            throw std::runtime_error("max_n1 coverage bound failed!");
    }
    struct Job { int n0, n1, m; std::string p; size_t sz; };
    std::vector<Job> big_jobs, small_jobs;
    for (int n0 = 0; n0 <= 5; ++n0) {
        for (int n1 = 0; n1 < 8 - n0; ++n1) {
            for (int m = 0; m < 4; ++m) {
                bool required = !((Iv::point((double)n0)*Iv::point(a0) + Iv::point((double)n1)*Iv::point(a1) + Iv::point((double)m)*Iv::point(a2)).lo() > FREE_IV.hi);
                std::string p = nodes_dir + "/case_" + std::to_string(n0) + "_" + std::to_string(n1) + "_" + std::to_string(m) + ".json";
                std::ifstream chk(p, std::ios::binary | std::ios::ate);
                if (!chk.good()) {
                    if (required) {
                        std::fprintf(stderr, "MISSING REQUIRED CASE (%d,%d,%d): %s\n", n0, n1, m, p.c_str());
                        return 1;
                    }
                    continue;
                }
                size_t sz = (size_t)chk.tellg();
                if (n_threads > 1 && sz >= 5000000ULL) big_jobs.push_back({n0, n1, m, p, sz});
                else small_jobs.push_back({n0, n1, m, p, sz});
            }
        }
    }
    std::sort(big_jobs.begin(), big_jobs.end(), [](const Job& a, const Job& b) { return a.sz > b.sz; });
    std::sort(small_jobs.begin(), small_jobs.end(), [](const Job& a, const Job& b) { return a.sz > b.sz; });
    int tot_cases = 0, tot_lv = 0, tot_rt = 0, tot_p = 0, tot_inf = 0, tot_emp = 0, tot_sp = 0;
    for (const auto& jb : big_jobs) {
        auto tc = std::chrono::steady_clock::now();
        int lv=0, rt=0, pl=0, inf=0, emp=0, sp=0;
        bool ok = verify_case_json(jb.p, jb.n0, jb.n1, jb.m, lv, rt, pl, inf, emp, sp, n_threads);
        if (!ok || std::fegetround() != FE_UPWARD) {
            std::fprintf(stderr, "FAIL CASE (%d,%d,%d)!\n", jb.n0, jb.n1, jb.m);
            return 1;
        }
        double dc = std::chrono::duration<double>(std::chrono::steady_clock::now() - tc).count();
        std::printf("  BIG CASE (%d,%d,%d): PASS (lv=%d, rt=%d, p=%d, inf=%d, emp=%d, sp=%d, %.1fs)\n",
                    jb.n0, jb.n1, jb.m, lv, rt, pl, inf, emp, sp, dc);
        std::fflush(stdout);
        ++tot_cases; tot_lv += lv; tot_rt += rt; tot_p += pl; tot_inf += inf; tot_emp += emp; tot_sp += sp;
    }
    std::atomic<size_t> next_idx{0};
    std::atomic<bool> failed{false};
    std::mutex mtx;
    auto worker = [&]() {
        ensure_fe_upward();
        while (!failed.load()) {
            size_t idx = next_idx.fetch_add(1);
            if (idx >= small_jobs.size()) break;
            const auto& jb = small_jobs[idx];
            int lv=0, rt=0, pl=0, inf=0, emp=0, sp=0;
            bool ok = verify_case_json(jb.p, jb.n0, jb.n1, jb.m, lv, rt, pl, inf, emp, sp, 1);
            if (std::fegetround() != FE_UPWARD) ok = false;
            if (!ok) {
                failed.store(true);
                std::lock_guard<std::mutex> lk(mtx);
                std::fprintf(stderr, "FAIL CASE (%d,%d,%d)!\n", jb.n0, jb.n1, jb.m);
                return;
            }
            std::lock_guard<std::mutex> lk(mtx);
            ++tot_cases; tot_lv += lv; tot_rt += rt; tot_p += pl; tot_inf += inf; tot_emp += emp; tot_sp += sp;
        }
    };
    if (n_threads <= 1) {
        worker();
    } else {
        std::vector<std::thread> ths;
        for (int t = 0; t < n_threads; ++t) ths.emplace_back(worker);
        for (auto& th : ths) th.join();
    }
    if (failed.load() || std::fegetround() != FE_UPWARD) return 1;
    double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::printf("ALL %d CASES VERIFIED IN %.2fs (%d threads)! leaves=%d (rt=%d, p=%d) infeas=%d empty=%d splits=%d\n",
                tot_cases, dt, n_threads, tot_lv, tot_rt, tot_p, tot_inf, tot_emp, tot_sp);
    std::printf("PASS: phi_cong(T) <= 99997/100000 = 1 - 3e-5 CERTIFIED BY STANDALONE C++17 FE_UPWARD!\n");
    return 0;
}
