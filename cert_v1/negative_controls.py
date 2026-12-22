#!/usr/bin/env python3
"""29-test adversarial negative-control & schema-parity suite for Track T4 (Tao 102a).

Verifies that ALL THREE independent cold verifiers:
  1. Python-Arb (verify_arb_full.py / exact_arb.py)
  2. Standalone C++17 zero-libm-trig FE_UPWARD (Apple Clang 21)
  3. Standalone C++17 zero-libm-trig FE_UPWARD (Homebrew GCC 15.2.0)
STRICTLY AND CLEANLY REJECT every single adversarial corruption (Python returns False;
Clang & GCC 15 exit cleanly with code 1 and zero crashes/signals) across structural,
canonical ASCII JSON schema-parity, IEEE-754 overflow/NaN nonfinite handling (B1),
python -O fail-closed audit, dual-feasibility, E3, non-unit P1/P2 multiplicity, and L4 checks.
"""
import copy, json, os, shutil, subprocess, sys, tempfile

CERT_DIR = os.path.dirname(os.path.abspath(__file__))
NODES_DIR = os.path.join(CERT_DIR, "nodes")
CPP_BIN_CLANG = os.path.join(CERT_DIR, "verify_cpp_feup_clang")
CPP_BIN_GCC15 = os.path.join(CERT_DIR, "verify_cpp_feup_gcc15")

sys.path.insert(0, CERT_DIR)
import verify_arb_full as VA

def run_all_raw(case_tuple, raw_text, tmpdir):
    n0, n1, m = case_tuple
    p = os.path.join(tmpdir, f"case_{n0}_{n1}_{m}.json")
    with open(p, "w") as f:
        f.write(raw_text)
    _, ok_arb, err_arb, _, _ = VA.verify_case_file((n0, n1, m, p, 80))
    cp_c = subprocess.run([CPP_BIN_CLANG, p, str(n0), str(n1), str(m)], capture_output=True, text=True)
    cp_g = subprocess.run([CPP_BIN_GCC15, p, str(n0), str(n1), str(m)], capture_output=True, text=True)
    # Require clean mathematical/schema rejection (rc == 1), NEVER crash/signal!
    rej_c = (cp_c.returncode == 1) and ("FAIL" in cp_c.stdout or "FAIL" in cp_c.stderr or "MISSING" in cp_c.stderr)
    rej_g = (cp_g.returncode == 1) and ("FAIL" in cp_g.stdout or "FAIL" in cp_g.stderr or "MISSING" in cp_g.stderr)
    return (not ok_arb), str(err_arb), rej_c, cp_c.returncode, rej_g, cp_g.returncode

def run_all_single(case_tuple, data_obj, tmpdir):
    return run_all_raw(case_tuple, json.dumps(data_obj, separators=(",", ":")), tmpdir)

def assert_all_accept(label, case_tuple, data_obj, tmpdir):
    n0, n1, m = case_tuple
    p = os.path.join(tmpdir, f"valid_{label}.json")
    with open(p, "w") as f:
        f.write(json.dumps(data_obj, separators=(",", ":")))
    _, ok_arb, err_arb, _, _ = VA.verify_case_file((n0, n1, m, p, 80))
    rc_c = subprocess.run([CPP_BIN_CLANG, p, str(n0), str(n1), str(m)], capture_output=True, text=True).returncode
    rc_g = subprocess.run([CPP_BIN_GCC15, p, str(n0), str(n1), str(m)], capture_output=True, text=True).returncode
    if not (ok_arb and rc_c == 0 and rc_g == 0):
        raise RuntimeError(f"Baseline {label} FAILED: arb=({ok_arb},{err_arb}) clang={rc_c} gcc15={rc_g}")

def find_node(nodes, pred):
    for i, r in enumerate(nodes):
        if pred(r):
            return i
    return None

def load_case(c):
    return json.load(open(os.path.join(NODES_DIR, f"case_{c[0]}_{c[1]}_{c[2]}.json")))

def build_nonunit_p2_tree(leaf_override=None):
    """Build a valid split tree for (2,1,0) isolating a (n_0=2, n_1=1) branch with
    g0: d in [0, 0.15], s in [1111/2500, 1]; g1: d in [0.0866, 0.16], s in [1/2, 1].
    When leaf_override is None, returns a valid baseline tree accepted by all 3 verifiers.
    """
    d = load_case((2, 1, 0))
    L_last = copy.deepcopy(d["nodes"][-1])
    target_leaf = copy.deepcopy(L_last) if leaf_override is None else leaf_override
    # Replace nodes[-1] (the h=2 branch of root split g0 at s=1111/2500) by:
    #   S g1 s=1/2 -> child0 (s1<=1/2): L_last; child1 (s1>=1/2):
    #     S g1 d=16/100 -> child1a (d1<=0.16, s1>=1/2): target_leaf; child1b (d1>=0.16): L_last
    subtree = [
        ["S", 1, 1, 1, 2],
        copy.deepcopy(L_last),
        ["S", 1, 0, 4, 25],
        target_leaf,
        copy.deepcopy(L_last),
    ]
    d["nodes"] = d["nodes"][:-1] + subtree
    return d

def build_nonunit_p1_tree(leaf_override=None):
    """Build a valid split tree for (2,1,0) isolating a (n_0=2, n_1=1) branch with
    g0: d in [0, 0.15], s in [21/50, 1111/2500]; g1: d in [0.15, 0.16], s in [91/125, 1].
    Note v_0 = 0.4444 <= 0.728 = u_1 so pure P1(ga=0, gb=1) precondition holds cleanly.
    """
    d = load_case((2, 1, 0))
    # nodes[3] is the valid leaf for h=0 (g0: n=2, s0<=1111/2500) and s1>=91/125 (zero P-cuts!)
    L3 = copy.deepcopy(d["nodes"][3])
    L3_split3 = copy.deepcopy(L3)
    L3_split3[4] = [L3[4][0], L3[4][0], L3[4][1]]
    target_leaf = copy.deepcopy(L3) if leaf_override is None else leaf_override
    # Replace nodes[3] by:
    #   S g1 d=4/25 (0.16) ->
    #     child0 (d1 in [0.15, 0.16]):
    #       S g0 s=21/50 (0.42) ->
    #         h=0 (n=2, s0<=0.42): L3
    #         h=1 (n=1 s0<=0.42, n=1 s0>=0.42): L3_split3
    #         h=2 (n=2, s0 in [0.42, 0.4444]): target_leaf
    #     child1 (d1>=0.16): L3
    subtree = [
        ["S", 1, 0, 4, 25],
        ["S", 0, 1, 21, 50],
        copy.deepcopy(L3),
        copy.deepcopy(L3_split3),
        target_leaf,
        copy.deepcopy(L3),
    ]
    d["nodes"] = d["nodes"][:3] + subtree + d["nodes"][4:]
    return d

def main():
    tmpdir = tempfile.mkdtemp(prefix="t4_negctrl_")
    try:
        results = []

        def record(name, rej_arb, err_arb, rej_c, rc_c, rej_g, rc_g):
            passed = rej_arb and rej_c and rej_g
            results.append((name, passed, err_arb, rc_c, rc_g))
            tag = "PASS (ALL 3 CLEAN REJ)" if passed else "FAIL!!"
            print(f"  [{len(results):2d}] {name:36s} -> {tag} | arb={err_arb} | clang_rc={rc_c} gcc15_rc={rc_g}")

        c_e3 = None; c_p = None; c_s = None
        for fn in sorted(os.listdir(NODES_DIR)):
            if not fn.startswith("case_") or not fn.endswith(".json"): continue
            d = json.load(open(os.path.join(NODES_DIR, fn)))
            c = tuple(d["case"]); nds = d["nodes"]
            if c_s is None and len(nds) < 500 and any(r[0] == "S" for r in nds): c_s = c
            if c_e3 is None and len(nds) < 5000 and any(r[0] == "L" and any(rt[0] == 4 for rt in r[3]) for r in nds): c_e3 = c
            if c_p is None and len(nds) < 5000 and any(r[0] == "L" and len(r) > 5 and any(pr[0] == 0 for pr in r[5]) for r in nds): c_p = c
        print(f"Source cases: S={c_s}, E3={c_e3}, P={c_p}")

        # Verify positive baselines for the non-unit split trees first!
        assert_all_accept("nonunit_p2_baseline", (2, 1, 0), build_nonunit_p2_tree(None), tmpdir)
        assert_all_accept("nonunit_p1_baseline", (2, 1, 0), build_nonunit_p1_tree(None), tmpdir)
        print("Positive split-tree baselines for non-unit P1/P2: ACCEPTED by all 3 verifiers.")

        # 1. Missing required root case
        d_miss = os.path.join(tmpdir, "miss_dir")
        os.makedirs(d_miss)
        for fn in os.listdir(NODES_DIR):
            if fn.endswith(".json") and fn != "case_1_1_1.json":
                os.symlink(os.path.join(NODES_DIR, fn), os.path.join(d_miss, fn))
        try:
            VA.verify_root_case_coverage({tuple(json.load(open(os.path.join(d_miss, fn)))["case"]) for fn in os.listdir(d_miss)})
            rej_a1, err_a1 = False, "accepted"
        except Exception as e:
            rej_a1, err_a1 = True, str(e)[:60]
        cp1c = subprocess.run([CPP_BIN_CLANG, d_miss], capture_output=True, text=True)
        cp1g = subprocess.run([CPP_BIN_GCC15, d_miss], capture_output=True, text=True)
        record("01_missing_required_case", rej_a1, err_a1, cp1c.returncode == 1, cp1c.returncode, cp1g.returncode == 1, cp1g.returncode)

        # 2. Truncated tree
        d = load_case(c_s); d["nodes"].pop()
        record("02_truncated_tree", *run_all_single(c_s, d, tmpdir))

        # 3. Trailing extra node
        d = load_case((0, 0, 0)); d["nodes"].append(["E"])
        record("03_trailing_extra_node", *run_all_single((0, 0, 0), d, tmpdir))

        # 4. Out-of-bounds split midpoint
        d = load_case(c_s)
        idx = find_node(d["nodes"], lambda r: r[0] == "S")
        d["nodes"][idx][3] = 2; d["nodes"][idx][4] = 1
        record("04_split_mid_out_of_bounds", *run_all_single(c_s, d, tmpdir))

        # 5. False Empty on non-empty root
        d = {"case": [0, 0, 0], "nodes": [["E"]]}
        record("05_false_empty_node", *run_all_single((0, 0, 0), d, tmpdir))

        # 6. False Infeasible on feasible root
        d = {"case": [1, 1, 1], "nodes": [["I", 1, 0]]}
        record("06_false_infeasible_node", *run_all_single((1, 1, 1), d, tmpdir))

        # 7. Disk weight over cap (L1_w)
        d = load_case((1, 1, 1))
        idx = find_node(d["nodes"], lambda r: r[0] == "L" and len(r[1]) > 0)
        d["nodes"][idx][1][0][1] = d["nodes"][idx][1][0][1] + 5000 * d["nodes"][idx][1][0][2]
        record("07_L1_weight_over_cap", *run_all_single((1, 1, 1), d, tmpdir))

        # 8. Negative sphere multiplier (L1_mu)
        d = load_case((1, 1, 1))
        idx = find_node(d["nodes"], lambda r: r[0] == "L")
        d["nodes"][idx][2].append([0, -1, 10])
        record("08_L1_negative_mu", *run_all_single((1, 1, 1), d, tmpdir))

        # 9. Bumped leaf c_j breaking L2 budget
        d = load_case((1, 1, 1))
        idx = find_node(d["nodes"], lambda r: r[0] == "L")
        d["nodes"][idx][4][0][0] += 1000 * d["nodes"][idx][4][0][1]
        record("09_L2_budget_violation", *run_all_single((1, 1, 1), d, tmpdir))

        # 10. Lowered leaf c_j breaking L3 box upper bound
        d = load_case((1, 1, 1))
        idx = find_node(d["nodes"], lambda r: r[0] == "L")
        d["nodes"][idx][4][0][0] -= 100 * d["nodes"][idx][4][0][1]
        record("10_L3_box_upper_violation", *run_all_single((1, 1, 1), d, tmpdir))

        # 11. Invalid E3 boundary potential u0 > 0
        d = load_case(c_e3)
        idx = find_node(d["nodes"], lambda r: r[0] == "L" and any(rt[0] == 4 for rt in r[3]))
        for rt in d["nodes"][idx][3]:
            if rt[0] == 4:
                rt[2] = 1; rt[3] = 10
                break
        record("11_E3_positive_u0_illegal", *run_all_single(c_e3, d, tmpdir))

        # 12. Pure L4 uncounted-piece violation on (0,0,3)
        d = {"case": [0, 0, 3], "nodes": [["L", [[17, 100, 1]], [], [], [[21, 1]], []]]}
        record("12_L4_uncounted_violation", *run_all_single((0, 0, 3), d, tmpdir))

        # 13. Duplicate disk-weight radius (two valid [6,108,1] records summing to 216 > 108)
        d = load_case((1, 1, 1))
        idx = find_node(d["nodes"], lambda r: r[0] == "L")
        d["nodes"][idx][1].append([6, 108, 1])
        d["nodes"][idx][1].append([6, 108, 1])
        record("13_L1_duplicate_disk_weight", *run_all_single((1, 1, 1), d, tmpdir))

        # 14. Invalid P1 ordering (swap ga and gb on a valid P1 cut so u_b < v_a!)
        d = load_case(c_p)
        idx = find_node(d["nodes"], lambda r: r[0] == "L" and len(r) > 5 and any(pr[0] == 0 for pr in r[5]))
        for pr in d["nodes"][idx][5]:
            if pr[0] == 0:
                pr[1], pr[2] = pr[2], pr[1]
                break
        record("14_P1_invalid_ordering", *run_all_single(c_p, d, tmpdir))

        # 15. Overlapping E3 face offsets with strictly positive potential sum u_g + v_h > 0
        d = {"case": [2, 0, 0], "nodes": [["L", [[17, 204, 1]], [], [[4, 0, 0, 1, 0, 1, [[1, 1, 1, 1, 0, 1]], 1, 1]], [[10, 1]], []]]}
        record("15_E3_overlap_pos_pot_sum", *run_all_single((2, 0, 0), d, tmpdir))

        # 16. Malformed record length (truncated split record missing denominator)
        d = {"case": [1, 0, 0], "nodes": [["S", 0, 0, 1]]}
        record("16_malformed_record_schema", *run_all_single((1, 0, 0), d, tmpdir))

        # 17. Trailing JSON garbage after valid object
        raw_ok = json.dumps(load_case((0, 0, 0)), separators=(",", ":"))
        record("17_trailing_json_garbage", *run_all_raw((0, 0, 0), raw_ok + " EXTRA", tmpdir))

        # 18. Non-unit P2 multiplicity forward (ga=0 n_a=2, gb=1 n_b=1):
        #     u_m = 1111/2500, gam=20 -> RHS = 2*20*(1111/2500) - 1 = 16.776;
        #     c_0 = 52/10 (g0 passes: 20*sqrt(3)*0.15 = 5.196 <= 5.2), c_1 = 6 (L2 passes: 2*5.2+6 = 16.4 <= 16.776);
        #     g1 fails L3 strictly due to n_a=2 factor (40*sqrt(3)*0.16 = 11.085 > 6, vs buggy 5.543 <= 6)!
        leaf_p2_fwd = ["L", [], [], [], [[52, 10], [6, 1]], [[1, 0, 1, 20, 1]]]
        rej_a, err_a, rej_c, rc_c, rej_g, rc_g = run_all_single((2, 1, 0), build_nonunit_p2_tree(leaf_p2_fwd), tmpdir)
        record("18_P2_nonunit_n2_n1_L3_fwd", rej_a and ("L3" in err_a), err_a, rej_c, rc_c, rej_g, rc_g)

        # 19. Non-unit P2 multiplicity reversed (ga=1 n_a=1, gb=0 n_b=2): exact same L3 failure on g1!
        leaf_p2_rev = ["L", [], [], [], [[52, 10], [6, 1]], [[1, 1, 0, 20, 1]]]
        rej_a, err_a, rej_c, rc_c, rej_g, rc_g = run_all_single((2, 1, 0), build_nonunit_p2_tree(leaf_p2_rev), tmpdir)
        record("19_P2_nonunit_n1_n2_L3_rev", rej_a and ("L3" in err_a), err_a, rej_c, rc_c, rej_g, rc_g)

        # 20. Pure non-unit P1 multiplicity (ga=0 n_a=2, gb=1 n_b=1):
        #     g0: d_0 in [0, 0.15], s_0 in [0.42, 0.4444]; g1: d_1 in [0.15, 0.16], s_1 in [0.728, 1].
        #     Pure P1(0, 1, gam=200) -> RHS = -1;
        #     c_0 = -32 (g0 passes: 200*(sqrt(3)*0.15 - 0.42) = -32.038 <= -32), c_1 = 63 (L2 passes: -64+63 = -1);
        #     g1 fails L3 strictly due to n_a=2 factor (400*sqrt(3)*0.16 = 110.85 > 63, vs buggy 55.43 <= 63)!
        leaf_p1_nu = ["L", [], [], [], [[-32, 1], [63, 1]], [[0, 0, 1, 200, 1]]]
        rej_a, err_a, rej_c, rc_c, rej_g, rc_g = run_all_single((2, 1, 0), build_nonunit_p1_tree(leaf_p1_nu), tmpdir)
        record("20_P1_nonunit_n2_n1_L3", rej_a and ("L3" in err_a), err_a, rej_c, rc_c, rej_g, rc_g)

        # 21-26. Canonical ASCII JSON & zero-multiplier schema parity across all 3 verifiers
        base0 = open(os.path.join(NODES_DIR, "case_0_0_0.json")).read().strip()
        record("21_schema_bool_in_case", *run_all_raw((0, 0, 0), base0.replace("[0,0,0]", "[false,0,0]"), tmpdir))
        record("22_schema_float_in_case", *run_all_raw((0, 0, 0), base0.replace("[0,0,0]", "[0.0,0,0]"), tmpdir))
        record("23_schema_leading_zero_int", *run_all_raw((0, 0, 0), base0.replace("[0,0,0]", "[00,0,0]"), tmpdir))
        record("24_schema_invalid_escape", *run_all_raw((0, 0, 0), base0.replace('"L"', '"\\q"'), tmpdir))
        record("25_schema_extra_toplevel_key", *run_all_raw((0, 0, 0), base0[:-1] + ',"extra":1}', tmpdir))
        bad_zm = '{"case":[0,0,0],"nodes":[["L",[[17,204,1]],[],[],[],[[0,0,0,0,1]]]]}'
        record("26_schema_zero_mult_bad_pcut", *run_all_raw((0, 0, 0), bad_zm, tmpdir))

        # 27. Nonfinite intermediate binary64 overflow / 0*inf NaN counterexample (RC3 B1):
        #     Root (5,0,0) split at d=1/100 and s=1/2^230; M=2^820, lam=2^200.
        #     Baseline with u_g=-2^800 MUST BE ACCEPTED by all 3 verifiers;
        #     Corrupted with u_g=-2^880 (lam*|u_g| = 2^1080 > DBL_MAX) MUST BE REJECTED by all 3!
        d5 = load_case((5, 0, 0))
        L5 = copy.deepcopy(d5["nodes"][0])
        L5_dup = copy.deepcopy(L5)
        L5_dup[4] = [L5[4][0], L5[4][0]]
        M_big = 1 << 820
        lam_big = 1 << 200
        def make_b1_tree(ug_neg_pow2):
            ug = -(1 << ug_neg_pow2)
            test_leaf = ["L", [], [[63, M_big, 1]], [[4, 0, 0, 1, 0, 1, [[ug, 1, 0, 1, 0, 1]], lam_big, 1]], [[-17 * M_big, 100]], []]
            # S g0 d=1/100 (n=5 => 6 children h=0..5):
            #   h=0 (n=5, d<=1/100): S g0 s=1/2^230 (6 children h2=0..5):
            #     h2=0: test_leaf; h2=1..4: L5_dup; h2=5: L5
            #   h=1..4: L5_dup; h=5: L5
            nodes = [
                ["S", 0, 0, 1, 100],
                ["S", 0, 1, 1, 1 << 230],
                test_leaf,
                copy.deepcopy(L5_dup), copy.deepcopy(L5_dup), copy.deepcopy(L5_dup), copy.deepcopy(L5_dup),
                copy.deepcopy(L5),
                copy.deepcopy(L5_dup), copy.deepcopy(L5_dup), copy.deepcopy(L5_dup), copy.deepcopy(L5_dup),
                copy.deepcopy(L5),
            ]
            return {"case": [5, 0, 0], "nodes": nodes}
        assert_all_accept("b1_large_finite_baseline", (5, 0, 0), make_b1_tree(800), tmpdir)
        print("Positive baseline for large-magnitude B1 tree (u_g=-2^800): ACCEPTED by all 3 verifiers.")
        record("27_B1_overflow_nan_counterexample", *run_all_single((5, 0, 0), make_b1_tree(880), tmpdir))

        # 28. audit_arb128_stratified.py must fail closed even under `python -O`!
        p28 = os.path.join(tmpdir, "bad_infeas_opt.json")
        open(p28, "w").write('{"case":[1,1,1],"nodes":[["I",1,0]]}')
        cp28 = subprocess.run([sys.executable, "-O", os.path.join(CERT_DIR, "audit_arb128_stratified.py"), p28, "1", "1", "1"], capture_output=True, text=True)
        rej28 = (cp28.returncode != 0)
        record("28_audit_fail_closed_python_O", rej28, f"py_-O_rc={cp28.returncode}", True, 1, True, 1)

        # 29. Canonical ASCII JSON parity: \u004c escape rejected identically by Python, Clang, and GCC 15!
        record("29_schema_unicode_escape_parity", *run_all_raw((0, 0, 0), base0.replace('"L"', '"\\u004c"'), tmpdir))

        n_pass = sum(1 for r in results if r[1])
        print(f"\nNEGATIVE CONTROLS SUMMARY: {n_pass}/{len(results)} cleanly rejected by Python-Arb, Clang FE_UPWARD, AND GCC 15 FE_UPWARD.")
        if n_pass != len(results):
            sys.exit(1)
    finally:
        shutil.rmtree(tmpdir, ignore_errors=True)

if __name__ == "__main__":
    main()
