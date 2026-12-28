"""
Standalone Zero-Dependency Negative & Optimization-Flag Regression Suite
for `dodecahedron-packing-bounds` (v1.1.0).

Verifies unconditionally (no Python `assert`, immune to `python3 -O`):
  1. Static check: zero `<cassert>` / `assert(...)` in both C++ certifiers and zero
     Python `assert` statements in all verifier scripts.
  2. Positive checks under both `python3 -I` and `python3 -I -O` for all 4 verifiers.
  3. Negative shard-log regressions (both proofs, both `-I` and `-I -O`, including
     `--fresh-replay` so structural checks are tested independently of SHA256SUMS.txt):
       - N28 audit counterexample: `nodes=0` in `slab_0.log`
       - off-by-1 `nodes` and off-by-1 `neg` (tree conservation violations)
       - `skip` exceeding internal node count
       - incomplete root set (`575/576`) even with conservation-adjusted `nodes`
       - `uncert=1` even with `status=PASS` and conservation-adjusted `nodes`
       - 1-ULP radial gap between consecutive slabs
       - non-zero `TAIL_TAU` lower endpoint (`0x1p-60`)
       - missing startup soundness audit line
       - unexpected extra `slab_99.log` file in log directory
       - tampered C++ certifier source (`certify_dod_*_tm3.cpp` SHA-256 mismatch)
       - wall-time-only log edit (rejected in default archived mode, accepted in `--fresh-replay`)
  4. Negative exact-verifier regressions under `python3 -I -O` (corrupted PSD matrix
     and corrupted outward-rounded header interval).
  5. C++ `-O3 -DNDEBUG -frounding-math -ffp-contract=off -fopenmp -Wall -Wextra -Werror`
     compilation, zero-FMA `objdump -d` verification, live tail smoke check with exact
     tree-conservation verification, and unconditional invalid-argument rejection.
"""
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.abspath(__file__))

PROOFS = [
    {
        "name": "proof_s28_s5",
        "n_slabs": 10,
        "exact_script": "verify_exact_dod_s28_s5.py",
        "shard_script": "verify_shards_dod_s28_s5.py",
        "cpp_file": "certify_dod_s28_s5_tm3.cpp",
        "json_file": "dod_s28_s5_cert.json",
        "hdr_file": "dod_s28_s5_cert.h",
    },
    {
        "name": "proof_s22",
        "n_slabs": 9,
        "exact_script": "verify_exact_dod_s22.py",
        "shard_script": "verify_shards_dod_s22.py",
        "cpp_file": "certify_dod_s26_tm3.cpp",
        "json_file": "dod_s22_cert.json",
        "hdr_file": "dod_s22_cert.h",
    },
]

RES_RE = re.compile(
    r"^(SLAB|TAU_SLAB|TAIL_TAU)\s+\[[^]]+\]\s+\((\d+)/(\d+) roots, shard (\d+)/(\d+), (\d+) threads\):.*?"
    r"nodes=(\d+)\s+\([0-9.]+/s\)\s+maxD=(\d+)\s+\|\s+neg=(\d+)\s+ov=(\d+)\s+skip=(\d+)\s+dom=(\d+)\s+uncert=(\d+)\s+->\s+(PASS|FAIL|CAPPED)$",
    re.MULTILINE,
)


def verify_check(cond, msg):
    if not cond:
        raise RuntimeError(f"REGRESSION FAILURE: {msg}")


def run_cmd(cmd, cwd=None):
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)


def check_static_no_assert():
    cpp_files = [os.path.join(ROOT, p["name"], p["cpp_file"]) for p in PROOFS]
    for path in cpp_files:
        txt = open(path).read()
        verify_check("#include <cassert>" not in txt, f"found <cassert> in {path}")
        verify_check(re.search(r"\bassert\s*\(", txt) is None, f"found assert(...) in {path}")

    py_files = [os.path.join(ROOT, p["name"], p["exact_script"]) for p in PROOFS]
    py_files += [os.path.join(ROOT, p["name"], p["shard_script"]) for p in PROOFS]
    for path in py_files:
        for lineno, line in enumerate(open(path), 1):
            stripped = line.lstrip()
            if stripped.startswith("#"):
                continue
            verify_check(
                re.match(r"assert\b", stripped) is None,
                f"found Python assert statement at {path}:{lineno}",
            )
    print("[PASS 1/5] Static hygiene: 0 <cassert>/assert in C++ certifiers, 0 assert statements in Python verifiers")


def check_positive_modes():
    total = 0
    for flags in (["-I"], ["-I", "-O"]):
        for p in PROOFS:
            pdir = os.path.join(ROOT, p["name"])
            for script in (p["exact_script"], p["shard_script"]):
                res = run_cmd([sys.executable, *flags, os.path.join(pdir, script)], cwd=pdir)
                verify_check(
                    res.returncode == 0,
                    f"positive run failed ({flags} {p['name']}/{script}): {res.stderr or res.stdout}",
                )
                total += 1
    print(f"[PASS 2/5] Positive baseline checks: {total}/{total} PASS under both `-I` and `-I -O`")


def expect_fail(cmd, cwd, expected_substr, label):
    res = run_cmd(cmd, cwd=cwd)
    combined = (res.stdout or "") + "\n" + (res.stderr or "")
    verify_check(res.returncode != 0, f"{label}: unexpectedly exited 0!\n{combined}")
    verify_check(
        expected_substr.lower() in combined.lower(),
        f"{label}: expected error containing {expected_substr!r}, got:\n{combined}",
    )


def check_negative_shard_regressions():
    cases_run = 0
    for p in PROOFS:
        src_dir = os.path.join(ROOT, p["name"])
        tail_idx = p["n_slabs"] - 1

        def run_case(label, mutator, extra_args, expected_substr, expect_pass=False):
            nonlocal cases_run
            for flags in (["-I"], ["-I", "-O"]):
                with tempfile.TemporaryDirectory() as tmp:
                    dst = os.path.join(tmp, p["name"])
                    shutil.copytree(src_dir, dst)
                    mutator(dst)
                    cmd = [sys.executable, *flags, os.path.join(dst, p["shard_script"]), *extra_args]
                    if expect_pass:
                        res = run_cmd(cmd, cwd=dst)
                        verify_check(
                            res.returncode == 0,
                            f"{p['name']} {label} ({flags}): expected PASS, got rc={res.returncode}\n{res.stderr}",
                        )
                    else:
                        expect_fail(cmd, dst, expected_substr, f"{p['name']} {label} ({flags})")
                    cases_run += 1

        # (a) N28 audit counterexample: nodes=0 in slab_0.log (both --fresh-replay and default mode)
        def mut_nodes_zero(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            with open(f, "w") as fp:
                fp.write(re.sub(r"nodes=\d+", "nodes=0", s))

        run_case("nodes=0 (--fresh-replay)", mut_nodes_zero, ["--fresh-replay"], "non-positive node count")
        run_case("nodes=0 (default manifest)", mut_nodes_zero, [], "archived log digest mismatch")

        # (b) Off-by-1 nodes tamper
        def mut_nodes_plus1(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            m = re.search(r"nodes=(\d+)", s)
            with open(f, "w") as fp:
                fp.write(s[:m.start(1)] + str(int(m.group(1)) + 1) + s[m.end(1):])

        run_case("nodes+1 (--fresh-replay)", mut_nodes_plus1, ["--fresh-replay"], "tree conservation FAILED")

        # (c) Off-by-1 neg leaf tamper
        def mut_neg_plus1(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            m = re.search(r"neg=(\d+)", s)
            with open(f, "w") as fp:
                fp.write(s[:m.start(1)] + str(int(m.group(1)) + 1) + s[m.end(1):])

        run_case("neg+1 (--fresh-replay)", mut_neg_plus1, ["--fresh-replay"], "tree conservation FAILED")

        # (d) skip exceeding internal nodes
        def mut_skip_huge(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            n_val = int(re.search(r"nodes=(\d+)", s).group(1))
            with open(f, "w") as fp:
                fp.write(re.sub(r"skip=\d+", f"skip={n_val}", s))

        run_case("skip>internal (--fresh-replay)", mut_skip_huge, ["--fresh-replay"], "skip/internal inconsistency")

        # (e) Incomplete roots 575/576 (even with nodes adjusted by +4 to satisfy tree conservation!)
        def mut_roots_575(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            n_val = int(re.search(r"nodes=(\d+)", s).group(1))
            s = s.replace("(576/576 roots", "(575/576 roots")
            s = re.sub(r"nodes=\d+", f"nodes={n_val + 4}", s)
            with open(f, "w") as fp:
                fp.write(s)

        run_case("roots=575/576 (--fresh-replay)", mut_roots_575, ["--fresh-replay"], "Incomplete root set")

        # (f) uncert=1 with status=PASS and nodes adjusted by +2 to satisfy tree conservation!
        def mut_uncert_1(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            n_val = int(re.search(r"nodes=(\d+)", s).group(1))
            s = s.replace("uncert=0", "uncert=1")
            s = re.sub(r"nodes=\d+", f"nodes={n_val + 2}", s)
            with open(f, "w") as fp:
                fp.write(s)

        run_case("uncert=1 (--fresh-replay)", mut_uncert_1, ["--fresh-replay"], "uncert=1")

        # (g) 1-ULP radial gap between Slab 0 and Slab 1
        def mut_radial_gap(dst):
            f0 = os.path.join(dst, "logs", "slab_0.log")
            f1 = os.path.join(dst, "logs", "slab_1.log")
            with open(f0) as fp:
                s0 = fp.read()
            with open(f1) as fp:
                s1 = fp.read()
            hi0 = float.fromhex(re.search(r"COVERED_R_HEX=\[[^,]+,\s*([^\]]+)\]", s0).group(1))
            gapped = math.nextafter(hi0, float("inf")).hex()
            m1 = re.search(r"(COVERED_R_HEX=\[)([^,]+)(,)", s1)
            with open(f1, "w") as fp:
                fp.write(s1[:m1.start(2)] + gapped + s1[m1.end(2):])

        run_case("1-ULP radial gap (--fresh-replay)", mut_radial_gap, ["--fresh-replay"], "GAP DETECTED")

        # (h) Non-zero TAIL_TAU lower endpoint
        def mut_tail_nonzero(dst):
            ft = os.path.join(dst, "logs", f"slab_{tail_idx}.log")
            with open(ft) as fp:
                s = fp.read()
            with open(ft, "w") as fp:
                fp.write(s.replace("COVERED_TAU_HEX=[0x0p+0,", "COVERED_TAU_HEX=[0x1p-60,"))

        run_case("nonzero TAIL_TAU start (--fresh-replay)", mut_tail_nonzero, ["--fresh-replay"], "exact 0x0p+0")

        # (i) Missing soundness audit line
        def mut_no_audit(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                lines = [ln for ln in fp.read().splitlines() if "SOUNDNESS AUDIT PASS" not in ln]
            with open(f, "w") as fp:
                fp.write("\n".join(lines) + "\n")

        run_case("missing audit line (--fresh-replay)", mut_no_audit, ["--fresh-replay"], "soundness audit PASS")

        # (j) Unexpected extra slab log
        def mut_extra_slab(dst):
            shutil.copy(
                os.path.join(dst, "logs", "slab_0.log"),
                os.path.join(dst, "logs", "slab_99.log"),
            )

        run_case("extra slab_99.log (--fresh-replay)", mut_extra_slab, ["--fresh-replay"], "inventory mismatch")

        # (k) Tampered C++ program source
        def mut_cpp_source(dst):
            fp_path = os.path.join(dst, p["cpp_file"])
            with open(fp_path, "a") as fp:
                fp.write("\n// tamper\n")

        run_case("tampered C++ source (--fresh-replay)", mut_cpp_source, ["--fresh-replay"], "SHA-256 mismatch")

        # (l) Wall-time-only edit: rejected in default mode, accepted in --fresh-replay
        def mut_wall_only(dst):
            f = os.path.join(dst, "logs", "slab_0.log")
            with open(f) as fp:
                s = fp.read()
            with open(f, "w") as fp:
                fp.write(re.sub(r"wall=[0-9.]+s", "wall=999.999s", s, count=1))

        run_case("wall-time edit (default archived mode)", mut_wall_only, [], "archived log digest mismatch")
        run_case("wall-time edit (--fresh-replay)", mut_wall_only, ["--fresh-replay"], "", expect_pass=True)

    print(f"[PASS 3/5] Negative shard-log regressions: {cases_run}/{cases_run} checks passed under `-I` and `-I -O`")


def check_negative_exact_regressions():
    cases_run = 0
    for p in PROOFS:
        src_dir = os.path.join(ROOT, p["name"])

        # Corrupt W0_int[0][0] -> -1 under python3 -I -O
        with tempfile.TemporaryDirectory() as tmp:
            dst = os.path.join(tmp, p["name"])
            shutil.copytree(src_dir, dst)
            jpath = os.path.join(dst, p["json_file"])
            J = json.load(open(jpath))
            J["W0_int"][0][0] = -1
            json.dump(J, open(jpath, "w"))
            expect_fail(
                [sys.executable, "-I", "-O", os.path.join(dst, p["exact_script"])],
                dst,
                "LDL^T FAILED",
                f"{p['name']} non-PSD W0 under -I -O",
            )
            cases_run += 1

        # Corrupt C_RAD[0] interval in header under python3 -I -O
        with tempfile.TemporaryDirectory() as tmp:
            dst = os.path.join(tmp, p["name"])
            shutil.copytree(src_dir, dst)
            hpath = os.path.join(dst, p["hdr_file"])
            hdr = open(hpath).read()
            m = re.search(r"(C_RAD\[[^\]]+\]\s*=\s*\{\{)([^,]+),", hdr)
            verify_check(m is not None, f"could not locate C_RAD[0] in {hpath}")
            hdr_bad = hdr[:m.start(2)] + "99.0" + hdr[m.end(2):]
            open(hpath, "w").write(hdr_bad)
            expect_fail(
                [sys.executable, "-I", "-O", os.path.join(dst, p["exact_script"])],
                dst,
                "does not enclose",
                f"{p['name']} corrupted C_RAD[0] under -I -O",
            )
            cases_run += 1

    print(f"[PASS 4/5] Negative exact-verifier regressions under `-I -O`: {cases_run}/{cases_run} rejected")


def check_cpp_ndebug_and_live_smoke():
    with tempfile.TemporaryDirectory() as tmp:
        for p in PROOFS:
            cpp = os.path.join(ROOT, p["name"], p["cpp_file"])
            bin_path = os.path.join(tmp, f"bin_{p['name']}")
            comp = run_cmd([
                "g++", "-O3", "-DNDEBUG", "-frounding-math", "-ffp-contract=off",
                "-fopenmp", "-Wall", "-Wextra", "-Werror", cpp, "-o", bin_path,
            ])
            verify_check(comp.returncode == 0, f"g++ -O3 -DNDEBUG failed on {cpp}:\n{comp.stderr}")

            dis = run_cmd(["objdump", "-d", bin_path])
            verify_check(dis.returncode == 0, f"objdump failed on {bin_path}")
            fma_hits = re.findall(r"\bv?fm(?:add|sub|nadd|nsub)\w*", dis.stdout, re.IGNORECASE)
            verify_check(len(fma_hits) == 0, f"found {len(fma_hits)} FMA instructions in {p['name']} -O3 -DNDEBUG build")

            # Positive live tail shard smoke run
            run = run_cmd([bin_path, "--tail", "6.50", "--shard", "0", "64"])
            verify_check(run.returncode == 0, f"live smoke run failed for {p['name']}:\n{run.stdout}\n{run.stderr}")
            verify_check("SOUNDNESS AUDIT PASS" in run.stdout, f"missing soundness audit in {p['name']} live run")
            m = RES_RE.search(run.stdout)
            verify_check(m is not None, f"missing result line in {p['name']} live run:\n{run.stdout}")
            r_run, r_tot = int(m.group(2)), int(m.group(3))
            nodes = int(m.group(7))
            neg, ov, skip, dom, uncert = map(int, m.group(9, 10, 11, 12, 13))
            status = m.group(14)
            verify_check(r_run == 9 and r_tot == 576 and uncert == 0 and status == "PASS", f"unexpected live smoke stats for {p['name']}")
            verify_check(
                nodes + 4 * r_run == 2 * (neg + ov + uncert) + dom,
                f"live smoke tree conservation failed for {p['name']}",
            )

            # Negative invalid shard argument rejected unconditionally under -O3 -DNDEBUG
            bad = run_cmd([bin_path, "--tail", "6.50", "--shard", "2", "2"])
            verify_check(bad.returncode != 0, f"invalid --shard 2 2 not rejected in {p['name']} under -O3 -DNDEBUG")

    print("[PASS 5/5] C++ `-O3 -DNDEBUG -Wall -Wextra -Werror` builds: 0 warnings, 0 FMAs, live smoke & tree conservation PASS")


def main():
    check_static_no_assert()
    check_positive_modes()
    check_negative_shard_regressions()
    check_negative_exact_regressions()
    check_cpp_ndebug_and_live_smoke()
    print("\nALL REGRESSION CHECKS PASSED.")


if __name__ == "__main__":
    main()
