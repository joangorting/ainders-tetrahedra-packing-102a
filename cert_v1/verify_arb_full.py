#!/usr/bin/env python3
"""Independent cold Python-Arb (80-bit / 128-bit) verifier for Track T4 (Tao 102a, <= 99997/100000).

Replays from scratch with zero trust in generator statistics:
  1. Exact zero-float rational global bound (verify_global_exact.py):
       phi_cong(T) <= 99997/100000 = 1 - 3e-5  (actual empty >= 3.002595e-5).
  2. Exact 132-case root-case coverage check via a_star_lo in Arb.
  3. Complete preorder tree reconstruction & exact rational box reduction for all 132 cases.
  4. Exact Arb verification of every Empty, Infeasible, and Leaf node (L1, L2, L3, L4, E3, P-cuts).
"""
import json, os, sys, time
from fractions import Fraction as Fr
from multiprocessing import Pool

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flint
import exact_arb as EA
import verify_global_exact as VG

def _no_dup_obj_hook(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise ValueError(f"duplicate JSON key: {k}")
        d[k] = v
    return d

def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)

def _reject_json_const(c):
    raise ValueError(f"disallowed JSON constant: {c}")

def load_canonical_ascii_json(path):
    """Enforce canonical ASCII RFC 8259 JSON certificate grammar identical to C++ JParser:
    printable ASCII only (plus \\t, \\r, \\n), zero backslash escapes, no duplicate keys, no NaN/Inf.
    """
    raw = open(path, "rb").read()
    for b in raw:
        if b == 0x5C:  # backslash
            raise ValueError("backslash escape disallowed in canonical ASCII JSON")
        if b < 0x20 and b not in (0x09, 0x0A, 0x0D):
            raise ValueError(f"control byte 0x{b:02x} disallowed")
        if b >= 0x7F:
            raise ValueError(f"non-ASCII byte 0x{b:02x} disallowed")
    return json.loads(raw.decode("ascii"), object_pairs_hook=_no_dup_obj_hook, parse_constant=_reject_json_const)

def verify_case_file(args):
    n0, n1, m, node_path, prec_bits = args
    EA.set_precision(prec_bits)
    t0 = time.time()
    try:
        data = load_canonical_ascii_json(node_path)
    except Exception as e:
        return (n0, n1, m), False, f"json_error:{e}", 0, 0.0
    if (not isinstance(data, dict) or not {"case", "nodes"}.issubset(data.keys())
            or not set(data.keys()).issubset({"case", "nodes", "stats"})
            or not isinstance(data["case"], list) or len(data["case"]) != 3
            or not all(_is_int(v) for v in data["case"]) or data["case"] != [n0, n1, m]
            or not isinstance(data["nodes"], list)):
        return (n0, n1, m), False, "case_mismatch", 0, 0.0
    recs = data["nodes"]
    has_unc = (m == 3)
    pos = [0]
    counts = {"leaves": 0, "rt_leaves": 0, "p_leaves": 0, "infeas": 0, "empty": 0, "splits": 0, "sub_boxes": 0}

    def walk(groups):
        if pos[0] >= len(recs):
            return False, "truncated_tree"
        rec = recs[pos[0]]
        pos[0] += 1
        if not isinstance(rec, list) or len(rec) < 1 or not isinstance(rec[0], str):
            return False, f"bad_rec_at_{pos[0]-1}"
        tag = rec[0]
        gs = EA.reduce_groups_exact(groups)
        if tag == "E":
            if len(rec) != 1 or gs is not None:
                return False, f"false_empty_at_{pos[0]-1}"
            counts["empty"] += 1
            return True, None
        if gs is None:
            return False, f"non_E_on_empty_at_{pos[0]-1}"
        if tag == "I":
            if len(rec) != 3 or not (isinstance(rec[1], int) and not isinstance(rec[1], bool)) or not (isinstance(rec[2], int) and not isinstance(rec[2], bool)):
                return False, f"bad_infeas_schema_at_{pos[0]-1}"
            kind, r_idx = rec[1], rec[2]
            if kind not in (0, 1):
                return False, f"bad_infeas_kind_at_{pos[0]-1}"
            if (kind == 0 and not (0 <= r_idx < len(EA.T_RADS))) or (kind == 1 and not (0 <= r_idx < len(EA.R_RADS))):
                return False, f"bad_infeas_idx_at_{pos[0]-1}"
            if not EA.check_infeasible_exact(gs, kind, r_idx):
                return False, f"false_infeas_at_{pos[0]-1}"
            counts["infeas"] += 1
            return True, None
        if tag == "S":
            if len(rec) != 5 or any(not (isinstance(v, int) and not isinstance(v, bool)) for v in rec[1:]):
                return False, f"bad_split_schema_at_{pos[0]-1}"
            j, ax, mn, md = rec[1], rec[2], rec[3], rec[4]
            if j < 0 or j >= len(gs) or ax not in (0, 1) or md <= 0:
                return False, f"bad_split_at_{pos[0]-1}"
            mid = Fr(mn, md)
            n, k, x, y, u, v = gs[j]
            if ax == 0:
                if not (x < mid < y): return False, f"mid_oob_d_at_{pos[0]-1}"
                b1 = (k, x, mid, u, v); b2 = (k, mid, y, u, v)
            else:
                if not (u < mid < v): return False, f"mid_oob_s_at_{pos[0]-1}"
                b1 = (k, x, y, u, mid); b2 = (k, x, y, mid, v)
            counts["splits"] += 1
            for h in range(n + 1):
                ng = list(gs[:j])
                if n - h > 0: ng.append((n - h, *b1))
                if h > 0: ng.append((h, *b2))
                ng.extend(gs[j+1:])
                ok, err = walk(ng)
                if not ok: return False, err
            return True, None
        if tag == "L":
            if len(rec) not in (5, 6) or any(not isinstance(rec[i], list) for i in range(1, len(rec))):
                return False, f"bad_L_schema_at_{pos[0]-1}"
            w_rec, mu_rec, rt_rec, c_rec = rec[1], rec[2], rec[3], rec[4]
            p_rec = rec[5] if len(rec) == 6 else []
            w_terms = []
            for e in w_rec:
                if not isinstance(e, list) or len(e) != 3 or not all(_is_int(v) for v in e): return False, "bad_w_rec"
                idx, num, den = e
                if idx < 0 or idx >= len(EA.T_RADS) or den <= 0: return False, "bad_w_rec"
                w_terms.append((EA.T_RADS[idx], Fr(num, den)))
            mu_terms = []
            for e in mu_rec:
                if not isinstance(e, list) or len(e) != 3 or not all(_is_int(v) for v in e): return False, "bad_mu_rec"
                idx, num, den = e
                if idx < 0 or idx >= len(EA.R_RADS) or den <= 0: return False, "bad_mu_rec"
                mu_terms.append((EA.R_RADS[idx], Fr(num, den)))
            rt_terms = []
            for r in rt_rec:
                if not isinstance(r, list) or len(r) < 2 or not _is_int(r[0]) or not _is_int(r[1]): return False, "bad_rt_schema"
                ct, si = r[0], r[1]
                if si < 0 or si >= len(EA.SHELLS): return False, "bad_rt_shell"
                if ct == 4:
                    if len(r) != 9 or not all(_is_int(r[k]) for k in (2, 3, 4, 5, 7, 8)) or not isinstance(r[6], list):
                        return False, "bad_e3_schema"
                    if r[3] <= 0 or r[5] <= 0 or r[8] <= 0 or len(r[6]) != len(gs): return False, "bad_e3_den"
                    pots = []
                    for p in r[6]:
                        if not isinstance(p, list) or len(p) != 6 or not all(_is_int(v) for v in p) or p[1] <= 0 or p[3] <= 0 or p[5] <= 0:
                            return False, "bad_e3_pden"
                        pots.append((Fr(p[0], p[1]), Fr(p[2], p[3]), Fr(p[4], p[5])))
                    rt_terms.append((4, si, (Fr(r[2], r[3]), Fr(r[4], r[5]), tuple(pots)), Fr(0), Fr(r[7], r[8])))
                elif ct in (0, 1):
                    if len(r) != 7 or not all(_is_int(v) for v in r[2:]) or r[4] <= 0 or r[6] <= 0: return False, "bad_rt_den"
                    rt_terms.append((ct, si, r[2], Fr(r[3], r[4]), Fr(r[5], r[6])))
                else:
                    return False, f"unknown_rt_ctype_{ct}"
            if len(c_rec) != len(gs): return False, "bad_c_len"
            c_list = []
            for e in c_rec:
                if not isinstance(e, list) or len(e) != 2 or not _is_int(e[0]) or not _is_int(e[1]) or e[1] <= 0:
                    return False, "bad_c_den"
                c_list.append(Fr(e[0], e[1]))
            p_terms = []
            for pr in p_rec:
                if not isinstance(pr, list) or len(pr) != 5 or not all(_is_int(v) for v in pr) or pr[4] <= 0:
                    return False, "bad_p_den"
                p_terms.append((pr[0], pr[1], pr[2], Fr(pr[3], pr[4])))
            ok, info = EA.verify_leaf_exact(gs, w_terms, mu_terms, rt_terms, c_list, has_unc, max_sub=1500, max_sub_l4=3000, p_terms=p_terms)
            if not ok:
                return False, f"leaf_fail_at_{pos[0]-1}:{info}"
            counts["leaves"] += 1
            if rt_terms: counts["rt_leaves"] += 1
            if p_terms: counts["p_leaves"] += 1
            counts["sub_boxes"] += int(info)
            return True, None
        return False, f"unknown_tag_{tag}"

    ok, err = walk(EA.root_groups(n0, n1, m))
    if ok and pos[0] != len(recs):
        return (n0, n1, m), False, f"trailing_nodes_{pos[0]}_of_{len(recs)}", counts, time.time() - t0
    return (n0, n1, m), ok, err, counts, time.time() - t0

def verify_root_case_coverage(cases_set):
    # Independently verify that every valid (n0, n1, m) with m = min(3, n2) is covered!
    a0 = EA.a_star_lo(EA.ZONES[1])
    a1 = EA.a_star_lo(EA.ZONES[2])
    a2 = EA.a_star_lo(EA.ZONES[3])
    max_n0 = 0
    while not ((max_n0 + 1) * a0 > EA.FREE): max_n0 += 1
    req = set()
    for n0 in range(max_n0 + 1):
        rem = EA.FREE - n0 * a0
        max_n1 = 0
        while not ((max_n1 + 1) * a1 > rem): max_n1 += 1
        for n1 in range(max_n1 + 1):
            rem2 = rem - n1 * a1
            max_m = 0
            while not ((max_m + 1) * a2 > rem2): max_m += 1
            for m in range(min(3, max_m) + 1):
                req.add((n0, n1, m))
    missing = req - cases_set
    if missing:
        raise RuntimeError(f"MISSING REQUIRED ROOT CASES: {sorted(missing)}")
    return len(req)

def main():
    prec = 128 if "--prec128" in sys.argv else 80
    EA.set_precision(prec)
    workers = 8
    cert_dir = os.path.dirname(os.path.abspath(__file__))
    nodes_dir = os.path.join(cert_dir, "nodes")
    for arg in sys.argv[1:]:
        if arg.startswith("--workers="): workers = int(arg.split("=")[1])
        elif arg.startswith("--nodes-dir="): nodes_dir = arg.split("=", 1)[1]

    print(f"=== Independent Cold Python-Arb Verifier (prec={prec} bits, workers={workers}) ===")
    print("Step 1: Verifying exact zero-float global bound...")
    VG.main()
    # Cross-check weights match between verify_global_exact and exact_arb!
    vg_w = dict(VG.WEIGHTS)
    if vg_w != EA.WEIGHTS:
        raise RuntimeError(f"WEIGHT MISMATCH: VG={vg_w} vs EA={EA.WEIGHTS}")
    print("Step 1b: Global vs Local weights match identically:", [(float(k), int(v)) for k, v in sorted(vg_w.items())])

    cases = []
    for n0 in range(6):
        for n1 in range(8 - n0):
            for m in range(4):
                p = os.path.join(nodes_dir, f"case_{n0}_{n1}_{m}.json")
                if os.path.exists(p):
                    cases.append((n0, n1, m, p, prec))
    n_req = verify_root_case_coverage({(c[0], c[1], c[2]) for c in cases})
    print(f"Step 2: Root case coverage VERIFIED ({len(cases)} case files cover all {n_req} required root cases + {len(cases)-n_req} extra).")

    t0 = time.time()
    tot = {"leaves": 0, "rt_leaves": 0, "p_leaves": 0, "infeas": 0, "empty": 0, "splits": 0, "sub_boxes": 0}
    fails = []
    with Pool(workers) as pool:
        for i, (case, ok, err, cnts, dt) in enumerate(pool.imap_unordered(verify_case_file, cases), 1):
            if not ok:
                fails.append((case, err))
                print(f"[{i:3d}/{len(cases)}] FAIL {case}: {err}", flush=True)
            else:
                for k in tot: tot[k] += cnts[k]
                if cnts["leaves"] >= 200 or i % 20 == 0 or i == len(cases):
                    print(f"[{i:3d}/{len(cases)}] PASS {case} | leaves={cnts["leaves"]:5d} (rt={cnts["rt_leaves"]:4d}, p={cnts["p_leaves"]:4d}) dt={dt:5.1f}s", flush=True)
    dt_all = time.time() - t0
    print(f"\n=== SUMMARY ({prec}-bit Arb, {dt_all:.1f}s) ===")
    print(f"  Cases verified: {len(cases) - len(fails)}/{len(cases)} (failures: {len(fails)})")
    print(f"  Totals: {tot}")
    if fails:
        sys.exit(1)
    print("ALL CHECKS PASSED: phi_cong(T) <= 99997/100000 = 1 - 3e-5 CERTIFIED IN EXACT ARB!")

if __name__ == "__main__":
    main()
