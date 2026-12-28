"""
Standalone Zero-Dependency Archived Slab-Log Consistency Auditor
for the 10-Slab Zero-FMA FE_UPWARD Regular Dodecahedron Proof (dod_s28_s5, S0+S1+S5_rad).

SCOPE DISTINCTION:
  This script audits the mathematical and structural consistency of archived (or freshly
  replayed) slab logs; it does NOT re-execute the 6D C++ branch-and-bound search.
  To perform a live re-certification of any slab (or all 10 slabs), compile and run
  `certify_dod_s28_s5_tm3.cpp` (or `run_all_slabs_dod_s28_s5.sh`).

Verifies unconditionally (no Python `assert`, immune to `python3 -O`):
  1. SHA-256 digests of the C++ certifier source (`certify_dod_s28_s5_tm3.cpp`),
     exact rational certificate (`dod_s28_s5_cert.json`), interval header
     (`dod_s28_s5_cert.h`), and (in default archived-log mode) every `logs/slab_*.log`
     against `SHA256SUMS.txt`.
  2. Independent exact rational recomputation of the 576-box active root partition
     on [0, A_MAX_HI] x [0, B_MAX_HI] x [-T_I_HI, T_I_HI]^3 (NA=3, NB=4, NT=4).
  3. Exact slab inventory (`slab_0.log`..`slab_9.log`), single-line format, startup
     2,000-point soundness audit PASS, shard 0/1, 576/576 roots, uncert=0, status=PASS,
     and 2 <= maxD < 56.
  4. Per-slab 4-task-per-root binary-forest tree-count conservation:
       nodes + 4 * roots == 2 * (neg + ov + uncert) + dom
     together with 0 <= skip <= nodes - (neg + ov + uncert) and contact-shell pruning
     consistency (ov == 0, skip == 0 outside r >= 2.52 * (1 + eps)).
  5. Exact rational zero-ULP-gap chaining from [0, 2*(1+1/500)) through all 10 slabs
     to +infinity via final TAIL_TAU starting at exact 0x0p+0.
"""
import argparse
import fractions
import hashlib
import json
import os
import re

F = fractions.Fraction
DIR = os.path.dirname(os.path.abspath(__file__))

N_SLABS = 10
EXPECTED_EPS = F(1, 500)
EXPECTED_ROOTS = 576
MAX_DEPTH_LIMIT = 56
CERTIFIER_FILE = "certify_dod_s28_s5_tm3.cpp"
CERT_JSON_FILE = "dod_s28_s5_cert.json"
CERT_H_FILE = "dod_s28_s5_cert.h"

EXPECTED_PROGRAM_SHA256 = "113a2a4bdcaabd00451cfdff704bfefd7423167461372185fc64a92da4459d93"
EXPECTED_CERT_JSON_SHA256 = "56965820714582409a59c0998ab0f797e21e5230a8e3f9fcbf16d58ae3302fa6"
EXPECTED_CERT_H_SHA256 = "51fe42fa82905f114c5a220ea6518f51b59848ce40e4cdb3506cca6e3335559e"

AUDIT_LINE = (
    "SOUNDNESS AUDIT PASS (1000 finite + 1000 TAIL_TAU = 2000 randomized 6D points "
    "across C_{Ih} x V_I verified inside [lb, ub]!)"
)
RES_LINE_RE = re.compile(
    r"^(SLAB|TAU_SLAB|TAIL_TAU)\s+\[[^]]+\]\s+\((\d+)/(\d+) roots, shard (\d+)/(\d+), (\d+) threads\):\s+"
    r"wall=([0-9.]+)s\s+\(est_full=[0-9.]+s\)\s+\|\s+nodes=(\d+)\s+\(([0-9.]+)/s\)\s+maxD=(\d+)\s+\|\s+"
    r"neg=(\d+)\s+ov=(\d+)\s+skip=(\d+)\s+dom=(\d+)\s+uncert=(\d+)\s+->\s+(PASS|FAIL|CAPPED)$",
    re.MULTILINE,
)
HEX_R_RE = re.compile(r"^COVERED_R_HEX=\[([^,\s]+),\s*([^\]\s]+)\]", re.MULTILINE)
HEX_TAU_RE = re.compile(r"^COVERED_TAU_HEX=\[([^,\s]+),\s*([^\]\s]+)\]", re.MULTILINE)


def verify_check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILURE: {msg}")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_manifest(manifest_path):
    verify_check(os.path.isfile(manifest_path), f"missing manifest {manifest_path}")
    out = {}
    with open(manifest_path) as fp:
        for raw in fp:
            line = raw.strip()
            if not line:
                continue
            parts = line.split(None, 1)
            verify_check(len(parts) == 2 and len(parts[0]) == 64, f"malformed manifest line: {line}")
            digest, rel = parts[0], parts[1].strip()
            verify_check(rel not in out, f"duplicate manifest entry: {rel}")
            out[rel] = digest
    return out


def hex_to_frac(h):
    val = float.fromhex(h)
    verify_check(val == val and abs(val) != float("inf"), f"non-finite hex float {h}")
    return F(val)


def recompute_expected_root_count(hdr_path):
    with open(hdr_path) as fp:
        hdr = fp.read()

    def get_dbl(name):
        m = re.search(rf"{name}\s*=\s*([^;]+);", hdr)
        verify_check(m is not None, f"missing {name} in {hdr_path}")
        return F(float(m.group(1)))

    def get_iv(name):
        m = re.search(rf"{name}\s*=\s*\{{([^,]+),\s*([^}}]+)\}};", hdr)
        verify_check(m is not None, f"missing {name} in {hdr_path}")
        return F(float(m.group(1))), F(float(m.group(2)))

    a_max = get_dbl("A_MAX_HI")
    b_max = get_dbl("B_MAX_HI")
    t_max = get_dbl("T_I_HI")
    phi_iv = get_iv("PHI_IV")
    iphi_iv = get_iv("INV_PHI_IV")
    tan_iv = get_iv("TAN_PI10_IV")
    m_m6 = re.search(r"M6_IV\[6\]\[3\]\s*=\s*\{([^;]+)\};", hdr)
    verify_check(m_m6 is not None, f"missing M6_IV in {hdr_path}")
    flat = [(F(float(a)), F(float(b))) for a, b in re.findall(r"\{([^,{]+),\s*([^}]+)\}", m_m6.group(1))]
    verify_check(len(flat) == 18, f"expected 18 M6_IV entries, got {len(flat)}")
    m6 = [flat[3 * i:3 * i + 3] for i in range(6)]

    na, nb, nt = 3, 4, 4
    ag = [F(0) if i == 0 else (a_max if i == na else a_max * i / na) for i in range(na + 1)]
    bg = [F(0) if i == 0 else (b_max if i == nb else b_max * i / nb) for i in range(nb + 1)]
    tg = [-t_max if i == 0 else (t_max if i == nt else -t_max + 2 * t_max * i / nt) for i in range(nt + 1)]

    def iv_mul(x, y):
        ps = (x[0] * y[0], x[0] * y[1], x[1] * y[0], x[1] * y[1])
        return min(ps), max(ps)

    active = 0
    for ia in range(na):
        for ib in range(nb):
            if phi_iv[0] * ag[ia] + bg[ib] > iphi_iv[1]:
                continue
            for i1 in range(nt):
                for i2 in range(nt):
                    for i3 in range(nt):
                        ts = ((tg[i1], tg[i1 + 1]), (tg[i2], tg[i2 + 1]), (tg[i3], tg[i3 + 1]))
                        outside = False
                        for k in range(6):
                            p0 = iv_mul(m6[k][0], ts[0])
                            p1 = iv_mul(m6[k][1], ts[1])
                            p2 = iv_mul(m6[k][2], ts[2])
                            dlo = p0[0] + p1[0] + p2[0]
                            dhi = p0[1] + p1[1] + p2[1]
                            if dlo > tan_iv[1] or dhi < -tan_iv[1]:
                                outside = True
                                break
                        if not outside:
                            active += 1
    return active


def verify_slabs(log_dir, fresh_replay=False):
    prog_path = os.path.join(DIR, CERTIFIER_FILE)
    json_path = os.path.join(DIR, CERT_JSON_FILE)
    hdr_path = os.path.join(DIR, CERT_H_FILE)
    manifest_path = os.path.join(DIR, "SHA256SUMS.txt")

    prog_sha = sha256_file(prog_path)
    json_sha = sha256_file(json_path)
    hdr_sha = sha256_file(hdr_path)
    verify_check(
        prog_sha == EXPECTED_PROGRAM_SHA256,
        f"{CERTIFIER_FILE} SHA-256 mismatch: got {prog_sha}, expected {EXPECTED_PROGRAM_SHA256}",
    )
    verify_check(
        json_sha == EXPECTED_CERT_JSON_SHA256,
        f"{CERT_JSON_FILE} SHA-256 mismatch: got {json_sha}, expected {EXPECTED_CERT_JSON_SHA256}",
    )
    verify_check(
        hdr_sha == EXPECTED_CERT_H_SHA256,
        f"{CERT_H_FILE} SHA-256 mismatch: got {hdr_sha}, expected {EXPECTED_CERT_H_SHA256}",
    )

    manifest = None
    if not fresh_replay:
        manifest = parse_manifest(manifest_path)
        for rel, actual in (
            (CERTIFIER_FILE, prog_sha),
            (CERT_JSON_FILE, json_sha),
            (CERT_H_FILE, hdr_sha),
        ):
            verify_check(manifest.get(rel) == actual, f"SHA256SUMS.txt mismatch for {rel}")

    with open(json_path) as fp:
        J = json.load(fp)
    eps_Q = F(J["eps_cert"])
    verify_check(eps_Q == EXPECTED_EPS, f"unexpected eps_cert={eps_Q} (expected {EXPECTED_EPS})")
    r_inner_Q = F(2) * (1 + eps_Q)
    contact_shell_hi_Q = F(252, 100) * (1 + eps_Q)

    computed_roots = recompute_expected_root_count(hdr_path)
    verify_check(
        computed_roots == EXPECTED_ROOTS,
        f"root-partition geometry gave {computed_roots} active roots (expected {EXPECTED_ROOTS})",
    )

    verify_check(os.path.isdir(log_dir), f"missing log directory {log_dir}")
    actual_slab_files = sorted(f for f in os.listdir(log_dir) if re.fullmatch(r"slab_\d+\.log", f))
    expected_slab_files = [f"slab_{k}.log" for k in range(N_SLABS)]
    verify_check(
        actual_slab_files == expected_slab_files,
        f"slab log inventory mismatch: found {actual_slab_files}, expected {expected_slab_files}",
    )

    slabs = []
    for k in range(N_SLABS):
        fname = f"slab_{k}.log"
        p = os.path.join(log_dir, fname)
        if manifest is not None:
            rel_log = f"logs/{fname}"
            expected_log_sha = manifest.get(rel_log)
            verify_check(expected_log_sha is not None, f"missing {rel_log} in SHA256SUMS.txt")
            actual_log_sha = sha256_file(p)
            verify_check(
                actual_log_sha == expected_log_sha,
                f"archived log digest mismatch for {rel_log}: got {actual_log_sha}, expected {expected_log_sha}",
            )

        with open(p) as fp:
            txt = fp.read()

        audit_hits = [ln for ln in txt.splitlines() if ln.strip() == AUDIT_LINE]
        verify_check(len(audit_hits) == 1, f"expected exactly 1 soundness audit PASS line in {p}, found {len(audit_hits)}")

        res_matches = list(RES_LINE_RE.finditer(txt))
        verify_check(len(res_matches) == 1, f"expected exactly 1 result line in {p}, found {len(res_matches)}")
        m_res = res_matches[0]

        mode = m_res.group(1)
        r_run, r_tot = int(m_res.group(2)), int(m_res.group(3))
        shard_k, shard_m, threads = int(m_res.group(4)), int(m_res.group(5)), int(m_res.group(6))
        wall = float(m_res.group(7))
        nodes = int(m_res.group(8))
        maxd = int(m_res.group(10))
        neg, ov, skip, dom, uncert = (
            int(m_res.group(11)),
            int(m_res.group(12)),
            int(m_res.group(13)),
            int(m_res.group(14)),
            int(m_res.group(15)),
        )
        status = m_res.group(16)

        expected_mode = "TAIL_TAU" if k == N_SLABS - 1 else "SLAB"
        verify_check(mode == expected_mode, f"Slab {k} mode mismatch: got {mode}, expected {expected_mode}")
        verify_check(shard_k == 0 and shard_m == 1, f"Slab {k} incomplete shard {shard_k}/{shard_m}")
        verify_check(threads >= 1 and wall > 0.0, f"Slab {k} invalid threads/wall ({threads}, {wall})")
        verify_check(
            r_run == r_tot == EXPECTED_ROOTS,
            f"Incomplete root set in {p}: {r_run}/{r_tot} (expected {EXPECTED_ROOTS}/{EXPECTED_ROOTS})",
        )
        verify_check(uncert == 0 and status == "PASS", f"Slab {k} FAILED: uncert={uncert}, status={status}")
        verify_check(2 <= maxd < MAX_DEPTH_LIMIT, f"Slab {k} invalid maxD={maxd} (expected 2 <= maxD < {MAX_DEPTH_LIMIT})")
        verify_check(nodes > 0, f"Slab {k} non-positive node count: nodes={nodes}")
        verify_check(min(neg, ov, skip, dom) >= 0, f"Slab {k} negative leaf/skip counter")

        # Exact 4-task-per-root full-binary-forest conservation law:
        #   vertices = nodes + dom, leaves = neg + ov + uncert + dom,
        #   internal = nodes - (neg + ov + uncert), trees = 4 * r_run,
        #   leaves == internal + trees  <=>  nodes + 4 * r_run == 2 * (neg + ov + uncert) + dom.
        lhs_tree = nodes + 4 * r_run
        rhs_tree = 2 * (neg + ov + uncert) + dom
        verify_check(
            lhs_tree == rhs_tree,
            f"Slab {k} binary-forest tree conservation FAILED: "
            f"nodes+4*roots={lhs_tree} != 2*(neg+ov+uncert)+dom={rhs_tree}",
        )
        internal_nodes = nodes - (neg + ov + uncert)
        verify_check(
            0 <= skip <= internal_nodes,
            f"Slab {k} skip/internal inconsistency: skip={skip}, internal={internal_nodes}",
        )

        if mode == "SLAB":
            hex_matches = list(HEX_R_RE.finditer(txt))
            verify_check(len(hex_matches) == 1, f"Slab {k} expected exactly 1 COVERED_R_HEX line")
            m_hex = hex_matches[0]
            r_lo_Q = hex_to_frac(m_hex.group(1))
            r_hi_Q = hex_to_frac(m_hex.group(2))
            verify_check(0 < r_lo_Q < r_hi_Q, f"Slab {k} invalid finite interval [{r_lo_Q}, {r_hi_Q}]")
            if r_lo_Q >= contact_shell_hi_Q:
                verify_check(
                    ov == 0 and skip == 0,
                    f"Slab {k} outside contact shell has nonzero ov={ov} or skip={skip}",
                )
            hex_str = f"[{m_hex.group(1)}, {m_hex.group(2)}]"
        else:
            hex_matches = list(HEX_TAU_RE.finditer(txt))
            verify_check(len(hex_matches) == 1, f"Slab {k} expected exactly 1 COVERED_TAU_HEX line")
            m_hex = hex_matches[0]
            t_lo_Q = hex_to_frac(m_hex.group(1))
            t_hi_Q = hex_to_frac(m_hex.group(2))
            verify_check(t_lo_Q == 0, f"Final TAIL_TAU must start at exact 0x0p+0, got {t_lo_Q}")
            verify_check(t_hi_Q > 0, f"Final TAIL_TAU must have t_hi > 0, got {t_hi_Q}")
            verify_check(ov == 0 and skip == 0, f"Final TAIL_TAU has nonzero ov={ov} or skip={skip}")
            r_lo_Q = F(1) / t_hi_Q
            r_hi_Q = None
            hex_str = f"[{m_hex.group(1)}, {m_hex.group(2)}]"

        slabs.append({
            "k": k, "mode": mode, "hex": hex_str, "r_lo": r_lo_Q, "r_hi": r_hi_Q,
            "wall": wall, "nodes": nodes, "maxD": maxd, "neg": neg, "ov": ov, "skip": skip, "dom": dom,
        })

    prev_hi = r_inner_Q
    tot_nodes = 0
    tot_wall = 0.0
    max_d = 0
    tot_neg = tot_ov = tot_skip = tot_dom = 0

    mode_banner = (
        "FRESH-REPLAY SLAB-LOG CONSISTENCY AUDIT"
        if fresh_replay
        else "ARCHIVED SLAB-LOG CONSISTENCY AUDIT (NOT A LIVE C++ RE-PROOF)"
    )
    print(f"=== {mode_banner} ([0, +inf)) ===")
    print(f"  Certifier source : {CERTIFIER_FILE} (sha256={prog_sha})")
    print(f"  Certificate JSON : {CERT_JSON_FILE} (sha256={json_sha})")
    print(f"  Interval header  : {CERT_H_FILE} (sha256={hdr_sha})")
    print(f"  Active root set  : {computed_roots}/{EXPECTED_ROOTS} boxes (exact Q grid NA=3, NB=4, NT=4)")
    print(f"  Log hash check   : {'SKIPPED (--fresh-replay)' if fresh_replay else 'VERIFIED against SHA256SUMS.txt'}")
    print(f"  Inner Analytic   : [0, {float(r_inner_Q):.9f})  (exact Q: {r_inner_Q})")

    for s in slabs:
        overlap = prev_hi - s["r_lo"]
        verify_check(
            overlap >= 0,
            f"GAP DETECTED before Slab {s['k']}: prev_hi={float(prev_hi):.12f} < r_lo={float(s['r_lo']):.12f}!",
        )
        r_hi_disp = "+inf" if s["r_hi"] is None else f"{float(s['r_hi']):.9f}"
        print(
            f"  Slab {s['k']} ({s['mode']:8s}): r in [{float(s['r_lo']):.9f}, {r_hi_disp:>11s}] | hex={s['hex']} | "
            f"Q-overlap={float(overlap):+.3e} | nodes={s['nodes']:10d} | maxD={s['maxD']:2d} | "
            f"wall={s['wall']:7.2f}s | tree-OK -> PASS"
        )
        prev_hi = s["r_hi"]
        tot_nodes += s["nodes"]
        tot_wall += s["wall"]
        max_d = max(max_d, s["maxD"])
        tot_neg += s["neg"]
        tot_ov += s["ov"]
        tot_skip += s["skip"]
        tot_dom += s["dom"]

    verify_check(prev_hi is None, "Final slab did not reach +inf!")
    print(f"\n[ALL {N_SLABS}/{N_SLABS} SLAB LOGS CONSISTENT] ZERO ULP GAPS ON [0, +inf) x C_{{Ih}} x V_I (7,200x exact fundamental domain)!")
    print(f"  Tree conservation verified: nodes + 4*roots == 2*(neg+ov+uncert) + dom on {N_SLABS}/{N_SLABS} slabs")
    print(f"  Total certified B&B nodes : {tot_nodes:,} (maxD={max_d} < {MAX_DEPTH_LIMIT}, uncert=0)")
    print(f"  Leaf breakdown            : neg={tot_neg:,}, ov={tot_ov:,}, skip={tot_skip:,}, dom={tot_dom:,}")
    print(f"  Total wall time (4 cores) : {tot_wall:.2f}s ({tot_wall/60.0:.2f} min)")
    print(f"  Note: To live-recertify slabs from scratch, run `bash proof_s28_s5/run_all_slabs_dod_s28_s5.sh`.")


def main():
    ap = argparse.ArgumentParser(description="Archived/replayed slab-log consistency auditor for dod_s28_s5.")
    ap.add_argument("--log-dir", default=os.path.join(DIR, "logs"), help="Directory containing slab_0.log..slab_9.log")
    ap.add_argument(
        "--fresh-replay",
        action="store_true",
        help="Skip archived slab-log SHA256SUMS.txt comparison (for newly replayed logs with different wall times).",
    )
    args = ap.parse_args()
    verify_slabs(args.log_dir, fresh_replay=args.fresh_replay)


if __name__ == "__main__":
    main()
