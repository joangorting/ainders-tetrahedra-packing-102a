#!/usr/bin/env python3
"""Deterministic reproducible systematic 128-bit Arb audit of the 7 largest cases (Track T4, Tao 102a).

For each of the 7 cases exceeding 10,000 leaves:
  (2,2,0), (2,1,1), (2,1,3), (2,0,3), (2,2,1), (3,1,0), (3,1,1)
1. Enforces the identical canonical ASCII RFC 8259 JSON certificate grammar and
   strict node-record schema validation as verify_arb_full.py (zero `assert`
   statements — 100% fail-closed even under `python -O` / `python -OO`).
2. Replays 100% of the exact-rational preorder tree structure, box reductions,
   split bounds, Empty ('E') nodes, and Infeasible ('I') nodes at 128-bit Arb.
3. Deterministically selects a systematic sample of leaves by 0-based leaf index:
     k < 10  or  k >= N - 10  or  (k % stride == 0),  stride = max(1, N // 100),
   and verifies every selected leaf (L1, L2, L3, L4) in 128-bit Python-Arb.
"""
import os, sys, time
from fractions import Fraction as Fr

CERT_DIR = os.path.dirname(os.path.abspath(__file__))
NODES_DIR = os.path.join(CERT_DIR, "nodes")
sys.path.insert(0, CERT_DIR)
import exact_arb as EA
import verify_arb_full as VA

LARGE_CASES = [
    (2, 2, 0),
    (2, 1, 1),
    (2, 1, 3),
    (2, 0, 3),
    (2, 2, 1),
    (3, 1, 0),
    (3, 1, 1),
]

def _require(cond, msg):
    if not cond:
        raise RuntimeError(msg)

def audit_case_path(n0, n1, m, path, target_samples=100):
    EA.set_precision(128)
    t0 = time.time()
    data = VA.load_canonical_ascii_json(path)
    _require(
        isinstance(data, dict)
        and {"case", "nodes"}.issubset(data.keys())
        and set(data.keys()).issubset({"case", "nodes", "stats"})
        and isinstance(data["case"], list)
        and len(data["case"]) == 3
        and all(VA._is_int(v) for v in data["case"])
        and data["case"] == [n0, n1, m]
        and isinstance(data["nodes"], list),
        f"case/schema mismatch in {path}",
    )
    recs = data["nodes"]
    has_unc = (m == 3)
    n_leaves_total = sum(1 for r in recs if isinstance(r, list) and r and r[0] == "L")
    stride = max(1, n_leaves_total // target_samples)
    selected_idx = set(range(min(10, n_leaves_total))) | set(range(max(0, n_leaves_total - 10), n_leaves_total))
    selected_idx |= set(range(0, n_leaves_total, stride))

    pos = [0]
    leaf_k = [0]
    cnts = {"leaves": 0, "splits": 0, "infeas": 0, "empty": 0, "arb_checked": 0, "arb_rt": 0, "arb_e3": 0, "arb_p": 0, "sub_boxes": 0}

    def walk(groups):
        _require(pos[0] < len(recs), f"truncated_tree at {pos[0]}")
        rec = recs[pos[0]]; pos[0] += 1
        _require(isinstance(rec, list) and len(rec) >= 1 and isinstance(rec[0], str), f"bad_rec at {pos[0]-1}")
        tag = rec[0]
        gs = EA.reduce_groups_exact(groups)
        if tag == "E":
            _require(len(rec) == 1 and gs is None, f"false_empty at {pos[0]-1}")
            cnts["empty"] += 1
            return
        _require(gs is not None, f"non_E_on_empty at {pos[0]-1}")
        if tag == "I":
            _require(len(rec) == 3 and VA._is_int(rec[1]) and VA._is_int(rec[2]), f"bad_infeas_schema at {pos[0]-1}")
            kind, r_idx = rec[1], rec[2]
            _require(kind in (0, 1), f"bad_infeas_kind at {pos[0]-1}")
            _require((kind == 0 and 0 <= r_idx < len(EA.T_RADS)) or (kind == 1 and 0 <= r_idx < len(EA.R_RADS)), f"bad_infeas_idx at {pos[0]-1}")
            _require(EA.check_infeasible_exact(gs, kind, r_idx), f"false_infeas at {pos[0]-1}")
            cnts["infeas"] += 1
            return
        if tag == "S":
            _require(len(rec) == 5 and all(VA._is_int(v) for v in rec[1:]), f"bad_split_schema at {pos[0]-1}")
            j, ax, mn, md = rec[1], rec[2], rec[3], rec[4]
            _require(0 <= j < len(gs) and ax in (0, 1) and md > 0, f"bad_split at {pos[0]-1}")
            mid = Fr(mn, md)
            n, k, x, y, u, v = gs[j]
            if ax == 0:
                _require(x < mid < y, f"mid_oob_d at {pos[0]-1}")
                b1 = (k, x, mid, u, v); b2 = (k, mid, y, u, v)
            else:
                _require(u < mid < v, f"mid_oob_s at {pos[0]-1}")
                b1 = (k, x, y, u, mid); b2 = (k, x, y, mid, v)
            cnts["splits"] += 1
            for h in range(n + 1):
                ng = list(gs[:j])
                if n - h > 0: ng.append((n - h, *b1))
                if h > 0: ng.append((h, *b2))
                ng.extend(gs[j + 1:])
                walk(ng)
            return
        if tag == "L":
            _require(len(rec) in (5, 6) and all(isinstance(rec[i], list) for i in range(1, len(rec))), f"bad_L_schema at {pos[0]-1}")
            idx = leaf_k[0]; leaf_k[0] += 1
            cnts["leaves"] += 1
            if idx in selected_idx:
                w_rec, mu_rec, rt_rec, c_rec = rec[1], rec[2], rec[3], rec[4]
                p_rec = rec[5] if len(rec) == 6 else []
                w_terms = []
                for e in w_rec:
                    _require(isinstance(e, list) and len(e) == 3 and all(VA._is_int(v) for v in e) and 0 <= e[0] < len(EA.T_RADS) and e[2] > 0, "bad_w_rec")
                    w_terms.append((EA.T_RADS[e[0]], Fr(e[1], e[2])))
                mu_terms = []
                for e in mu_rec:
                    _require(isinstance(e, list) and len(e) == 3 and all(VA._is_int(v) for v in e) and 0 <= e[0] < len(EA.R_RADS) and e[2] > 0, "bad_mu_rec")
                    mu_terms.append((EA.R_RADS[e[0]], Fr(e[1], e[2])))
                rt_terms = []
                for r in rt_rec:
                    _require(isinstance(r, list) and len(r) >= 2 and VA._is_int(r[0]) and VA._is_int(r[1]) and 0 <= r[1] < len(EA.SHELLS), "bad_rt_schema")
                    ct, si = r[0], r[1]
                    if ct == 4:
                        _require(len(r) == 9 and all(VA._is_int(r[k]) for k in (2, 3, 4, 5, 7, 8)) and isinstance(r[6], list) and r[3] > 0 and r[5] > 0 and r[8] > 0 and len(r[6]) == len(gs), "bad_e3_schema")
                        pots = []
                        for p in r[6]:
                            _require(isinstance(p, list) and len(p) == 6 and all(VA._is_int(v) for v in p) and p[1] > 0 and p[3] > 0 and p[5] > 0, "bad_e3_pden")
                            pots.append((Fr(p[0], p[1]), Fr(p[2], p[3]), Fr(p[4], p[5])))
                        rt_terms.append((4, si, (Fr(r[2], r[3]), Fr(r[4], r[5]), tuple(pots)), Fr(0), Fr(r[7], r[8])))
                    elif ct in (0, 1):
                        _require(len(r) == 7 and all(VA._is_int(v) for v in r[2:]) and r[4] > 0 and r[6] > 0, "bad_rt_den")
                        rt_terms.append((ct, si, r[2], Fr(r[3], r[4]), Fr(r[5], r[6])))
                    else:
                        raise RuntimeError(f"unknown_rt_ctype_{ct}")
                _require(len(c_rec) == len(gs), "bad_c_len")
                c_list = []
                for e in c_rec:
                    _require(isinstance(e, list) and len(e) == 2 and VA._is_int(e[0]) and VA._is_int(e[1]) and e[1] > 0, "bad_c_den")
                    c_list.append(Fr(e[0], e[1]))
                p_terms = []
                for pr in p_rec:
                    _require(isinstance(pr, list) and len(pr) == 5 and all(VA._is_int(v) for v in pr) and pr[4] > 0, "bad_p_den")
                    p_terms.append((pr[0], pr[1], pr[2], Fr(pr[3], pr[4])))
                ok, info = EA.verify_leaf_exact(gs, w_terms, mu_terms, rt_terms, c_list, has_unc, max_sub=1500, max_sub_l4=3000, p_terms=p_terms)
                _require(ok, f"FAIL {(n0,n1,m)} leaf {idx}: {info}")
                cnts["arb_checked"] += 1
                if rt_terms: cnts["arb_rt"] += 1
                if any(r[0] == 4 for r in rt_terms): cnts["arb_e3"] += 1
                if p_terms: cnts["arb_p"] += 1
                cnts["sub_boxes"] += int(info)
            return
        raise RuntimeError(f"Unknown tag {tag}")

    walk(EA.root_groups(n0, n1, m))
    _require(pos[0] == len(recs) and cnts["leaves"] == n_leaves_total, f"trailing records: {pos[0]} != {len(recs)}")
    dt = time.time() - t0
    print(f"PASS ({n0},{n1},{m}): tree=100% ({cnts['leaves']} leaves, {cnts['splits']} splits, "
          f"{cnts['infeas']} infeas, {cnts['empty']} empty) | 128-bit Arb sampled={cnts['arb_checked']} "
          f"(rt={cnts['arb_rt']}, e3={cnts['arb_e3']}, p={cnts['arb_p']}, sub_boxes={cnts['sub_boxes']}, stride={stride}) | {dt:.1f}s", flush=True)
    return cnts

def main():
    if len(sys.argv) == 5:
        audit_case_path(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[1])
        return
    t0 = time.time()
    tot = {"leaves": 0, "splits": 0, "infeas": 0, "empty": 0, "arb_checked": 0, "arb_rt": 0, "arb_e3": 0, "arb_p": 0, "sub_boxes": 0}
    for n0, n1, m in LARGE_CASES:
        p = os.path.join(NODES_DIR, f"case_{n0}_{n1}_{m}.json")
        cnts = audit_case_path(n0, n1, m, p, target_samples=100)
        for k in tot: tot[k] += cnts[k]
    print(f"\nSYSTEMATIC 128-BIT ARB AUDIT PASS (7/7 large cases, {time.time()-t0:.1f}s): {tot}")

if __name__ == "__main__":
    main()
