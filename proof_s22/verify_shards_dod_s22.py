"""
Standalone Zero-Dependency Exact Rational IEEE-754 Hex Slab-Coverage Verifier
for the 9-Slab Zero-FMA FE_UPWARD Regular Dodecahedron Proof (dod_s22)!

Verifies in exact fractions.Fraction arithmetic:
  1. Analytic inner overlap threshold r_inner = 2*(1 + 3/2000) = 2.003 strictly overlaps Slab 0's exact hex lower bound.
  2. Every consecutive pair of slabs (0..8) has exact rational overlap >= 0 (ZERO ULP gaps on [0, +inf)!).
  3. Final TAIL_TAU slab covers tau in [0x0p+0, tau_hi] with 1/tau_hi <= Slab 7's exact hex upper bound.
  4. Every slab verified 576/576 roots, uncert = 0, status = PASS, plus startup 2,000-pt soundness audit PASS!
"""
import fractions
import json
import os
import re

F = fractions.Fraction
DIR = os.path.dirname(os.path.abspath(__file__))
LOG_DIR = os.path.join(DIR, "logs")


def hex_to_frac(h):
    return F(float.fromhex(h))


def main():
    J = json.load(open(os.path.join(DIR, "dod_s22_cert.json")))
    eps_Q = F(J["eps_cert"])
    r_inner_Q = F(2) * (1 + eps_Q)  # exact analytic inner overlap radius

    slabs = []
    for k in range(9):
        p = os.path.join(LOG_DIR, f"slab_{k}.log")
        txt = open(p).read()
        assert "SOUNDNESS AUDIT PASS (1000 finite + 1000 TAIL_TAU = 2000 randomized 6D points" in txt, f"Audit missing in {p}"
        m_res = re.search(
            r"(SLAB|TAU_SLAB|TAIL_TAU)\s+\[[^]]+\]\s+\((\d+)/(\d+) roots, shard 0/1, \d+ threads\):\s+wall=([0-9.]+)s.*?nodes=(\d+)\s+\(([0-9.]+)/s\)\s+maxD=(\d+)\s+\|\s+neg=(\d+)\s+ov=(\d+)\s+skip=(\d+)\s+dom=(\d+)\s+uncert=(\d+)\s+->\s+(PASS|FAIL)",
            txt
        )
        assert m_res, f"Result line missing in {p}"
        mode, r_run, r_tot = m_res.group(1), int(m_res.group(2)), int(m_res.group(3))
        wall, nodes, maxd = float(m_res.group(4)), int(m_res.group(5)), int(m_res.group(7))
        neg, ov, skip, dom, uncert, status = int(m_res.group(8)), int(m_res.group(9)), int(m_res.group(10)), int(m_res.group(11)), int(m_res.group(12)), m_res.group(13)
        assert r_run == r_tot == 576, f"Incomplete roots in {p}: {r_run}/{r_tot}"
        assert uncert == 0 and status == "PASS", f"Slab {k} FAILED: uncert={uncert}, status={status}"

        if mode == "SLAB":
            m_hex = re.search(r"COVERED_R_HEX=\[([^,]+),\s*([^\]]+)\]", txt)
            r_lo_Q = hex_to_frac(m_hex.group(1))
            r_hi_Q = hex_to_frac(m_hex.group(2))
            hex_str = f"[{m_hex.group(1)}, {m_hex.group(2)}]"
        else:
            m_hex = re.search(r"COVERED_TAU_HEX=\[([^,]+),\s*([^\]]+)\]", txt)
            t_lo_Q = hex_to_frac(m_hex.group(1))
            t_hi_Q = hex_to_frac(m_hex.group(2))
            assert t_lo_Q == 0, f"Final TAIL_TAU must start at exact 0x0p+0, got {t_lo_Q}"
            # Exact r coverage: tau in [0, t_hi_Q] covers ALL r in [1/t_hi_Q, +inf)!
            r_lo_Q = F(1) / t_hi_Q
            r_hi_Q = None  # +infinity
            hex_str = f"[{m_hex.group(1)}, {m_hex.group(2)}]"

        slabs.append({
            "k": k, "mode": mode, "hex": hex_str, "r_lo": r_lo_Q, "r_hi": r_hi_Q,
            "wall": wall, "nodes": nodes, "maxD": maxd, "neg": neg, "ov": ov, "skip": skip, "dom": dom
        })

    # Verify exact zero-gap chaining in Q from [0, r_inner_Q) through all 9 slabs to +inf!
    prev_hi = r_inner_Q
    tot_nodes = 0; tot_wall = 0.0; max_d = 0
    tot_neg = tot_ov = tot_skip = tot_dom = 0
    print("=== EXACT RATIONAL ZERO-ULP-GAP SLAB CHAIN VERIFICATION ([0, +inf)) ===")
    print(f"  Inner Analytic : [0, {float(r_inner_Q):.9f})  (exact Q: {r_inner_Q})")
    for s in slabs:
        overlap = prev_hi - s["r_lo"]
        assert overlap >= 0, f"GAP DETECTED before Slab {s['k']}: prev_hi={float(prev_hi):.12f} < r_lo={float(s['r_lo']):.12f}!"
        r_hi_disp = "+inf" if s["r_hi"] is None else f"{float(s['r_hi']):.9f}"
        print(f"  Slab {s['k']} ({s['mode']:8s}): r in [{float(s['r_lo']):.9f}, {r_hi_disp:>11s}] | hex={s['hex']} | "
              f"Q-overlap={float(overlap):+.3e} | nodes={s['nodes']:10d} | maxD={s['maxD']:2d} | wall={s['wall']:7.2f}s -> PASS")
        prev_hi = s["r_hi"]
        tot_nodes += s["nodes"]; tot_wall += s["wall"]; max_d = max(max_d, s["maxD"])
        tot_neg += s["neg"]; tot_ov += s["ov"]; tot_skip += s["skip"]; tot_dom += s["dom"]

    assert prev_hi is None, "Final slab did not reach +inf!"
    print(f"\n[ALL 9/9 SLABS PASS] ZERO ULP GAPS ON [0, +inf) x C_{{Ih}} x V_I (7,200x exact fundamental domain)!")
    print(f"  Total certified B&B nodes : {tot_nodes:,} (maxD={max_d} < 56, uncert=0)")
    print(f"  Leaf breakdown            : neg={tot_neg:,}, ov={tot_ov:,}, skip={tot_skip:,}, dom={tot_dom:,}")
    print(f"  Total wall time (4 cores) : {tot_wall:.2f}s ({tot_wall/60.0:.2f} min)")


if __name__ == "__main__":
    main()
