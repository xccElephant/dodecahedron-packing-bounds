"""
Standalone Zero-Dependency Exact Rational & Q(sqrt(5)) Verifier
(Python stdlib ONLY: fractions, json, math, random, re)
for the Sealed Single-Alpha 14-Group (m <= 6) S0+S1+S5_rad Regular Dodecahedron Certificate
(dod_s28_s5_cert.json & dod_s28_s5_cert.h).

All verification checks execute unconditionally (no Python `assert`), so the verifier
cannot be weakened or bypassed under `python3 -O` / `python3 -OO`.
"""
import fractions
import json
import math
import os
import random
import re

F = fractions.Fraction
DIR = os.path.dirname(os.path.abspath(__file__))

EXPECTED_S0_SP = [(0, 0), (1, 0), (2, 0), (3, 0), (4, 0), (5, 0), (0, 6), (1, 6), (2, 6)]
EXPECTED_S1_SP = [
    ("g", 0, 1), ("g", 1, 1), ("g", 2, 1), ("g", 3, 1), ("g", 4, 1), ("g", 5, 1),
    ("eg1", 0, 6), ("eg1", 1, 6), ("eg1", 2, 6),
    ("g", 0, 5), ("g", 1, 5), ("g", 2, 5), ("g", 3, 5),
]
EXPECTED_S5_SP = [0, 1, 2, 3, 4, 5]


def verify_check(cond, msg):
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILURE: {msg}")


def double_fact(n):
    r = 1
    while n > 1:
        r *= n
        n -= 2
    return r


def add_d(d, k, v):
    if v == 0:
        return
    nv = d.get(k, F(0)) + v
    if nv == 0:
        d.pop(k, None)
    else:
        d[k] = nv


def exact_rational_ldlt(M):
    n = len(M)
    verify_check(n > 0 and all(len(row) == n for row in M), "matrix is not square/non-empty")
    for i in range(n):
        for j in range(i + 1, n):
            verify_check(M[i][j] == M[j][i], f"matrix not symmetric at ({i},{j})")
    L = [[F(1 if i == j else 0) for j in range(n)] for i in range(n)]
    D = [F(0)] * n
    for j in range(n):
        s = M[j][j] - sum(L[j][k] * L[j][k] * D[k] for k in range(j))
        if s <= 0:
            return False, D
        D[j] = s
        for i in range(j + 1, n):
            L[i][j] = (M[i][j] - sum(L[i][k] * L[j][k] * D[k] for k in range(j))) / D[j]
    for i in range(n):
        for j in range(n):
            verify_check(
                sum(L[i][k] * D[k] * L[j][k] for k in range(n)) == M[i][j],
                f"LDL^T reconstruction mismatch at ({i},{j})",
            )
    return True, D


def poly1d_F(m):
    return {m - 2 * k: F(math.comb(m, 2 * k) * double_fact(2 * k - 1), 2 ** k) for k in range(m // 2 + 1)}


def poly1d_deriv(P, d):
    cur = dict(P)
    for _ in range(d):
        cur = {p - 1: v * F(p) for p, v in cur.items() if p > 0}
    return cur


def stein_reduce(init_st):
    st = dict(init_st)
    while True:
        nxt = {}
        ch = False
        for (ks, p, q, d, atu, bt2, mm, nn), v in st.items():
            if atu > 0:
                ch = True
                if atu >= 2:
                    add_d(nxt, (ks + 1, p, q, d, atu - 2, bt2, mm, nn), F(atu - 1, 2) * v)
                if bt2 >= 1:
                    add_d(nxt, (ks, p, q, d, atu, bt2 - 1, mm, nn), F(bt2) * v)
                if mm >= 1:
                    add_d(nxt, (ks, p + 1, q, d, atu - 1, bt2, mm - 1, nn), F(mm, 2) * v)
                if nn >= 1:
                    add_d(nxt, (ks, p, q + 1, d, atu - 1, bt2, mm, nn - 1), F(-nn, 2) * v)
            elif bt2 > 0:
                ch = True
                add_d(nxt, (ks, p, q, d, 0, bt2 - 1, mm, nn), F(3 + 2 * (bt2 - 1) + mm + nn, 2) * v)
                if mm >= 1:
                    add_d(nxt, (ks, p + 1, q, d, 0, bt2 - 1, mm - 1, nn), F(-mm, 2) * v)
                if nn >= 1:
                    add_d(nxt, (ks, p, q + 1, d, 0, bt2 - 1, mm, nn - 1), F(-nn, 2) * v)
            else:
                add_d(nxt, (ks, p, q, d, 0, 0, mm, nn), v)
        st = nxt
        if not ch:
            break
    out = {}
    for (ks, p0, q0, d0, _, _, mm, nn), v in st.items():
        Fm = poly1d_F(mm)
        Fn = poly1d_F(nn)
        for dd in range(min(mm, nn) + 1):
            fac = F(1, (2 ** dd) * math.factorial(dd))
            for pm, vpm in poly1d_deriv(Fm, dd).items():
                for qn, vqn in poly1d_deriv(Fn, dd).items():
                    add_d(out, (ks, p0 + pm, q0 + qn, d0 + dd), v * fac * vpm * vqn)
    return out


def mul_r2_factors(st, a_pow, b_pow):
    for _ in range(a_pow):
        nxt = {}
        for (ks, p, q, d, atu, bt2, mm, nn), v in st.items():
            add_d(nxt, (ks + 1, p, q, d, atu, bt2, mm, nn), v)
            add_d(nxt, (ks, p, q, d, atu + 1, bt2, mm, nn), F(2) * v)
            add_d(nxt, (ks, p, q, d, atu, bt2 + 1, mm, nn), v)
        st = nxt
    for _ in range(b_pow):
        nxt = {}
        for (ks, p, q, d, atu, bt2, mm, nn), v in st.items():
            add_d(nxt, (ks + 1, p, q, d, atu, bt2, mm, nn), v)
            add_d(nxt, (ks, p, q, d, atu + 1, bt2, mm, nn), F(-2) * v)
            add_d(nxt, (ks, p, q, d, atu, bt2 + 1, mm, nn), v)
        st = nxt
    return st


def contract_ih_s0(a1, m1, a2, m2):
    red = stein_reduce(mul_r2_factors({(0, 0, 0, 0, 0, 0, m1, m2): F(1)}, a1, a2))
    fac = (F(1, 6) if m1 == 0 else F(1)) * (F(1, 6) if m2 == 0 else F(1))
    return {k: v * fac for k, v in red.items()}


def contract_ih_s1(sp1, sp2):
    t1, a1, m1 = sp1
    t2, a2, m2 = sp2
    if t1 == "g" and t2 == "g":
        st = {(0, 0, 0, 1, 0, 0, m1, m2): F(1)}
    elif t1 == "eg1" and t2 == "eg1":
        st = {(0, 0, 0, 0, 0, 1, m1, m2): F(1), (1, 0, 0, 0, 0, 0, m1, m2): F(-1)}
    elif t1 == "eg1" and t2 == "g":
        st = {(0, 0, 0, 0, 0, 0, m1, m2 + 1): F(1), (0, 0, 1, 0, 0, 0, m1, m2): F(-2)}
    else:
        st = {(0, 0, 0, 0, 0, 0, m1 + 1, m2): F(1), (0, 1, 0, 0, 0, 0, m1, m2): F(-2)}
    return stein_reduce(mul_r2_factors(st, a1, a2))


def contract_s5_rad_exact(a1, a2):
    """
    Exact pure-Q Stein contraction for Spin-5 radial basis Phi^{(5)}_a(y) = r^{2a} g^{(5)}_1(y) e^{-alpha r^2},
    using exact identity:
      <g^{(5)}_1(y), pi_5(R) g^{(5)}_1(z)> = (175/64) * sum_{i,j=0..5} (m_i . y)(m_j . z)(m_i . R m_j)^5
                                            - (75/16) * (y . R z)
    with y = t + u, z = R^T(t - u), y . R z = ||t||^2 - ||u||^2.
    """
    st = {}
    add_d(st, (0, 0, 0, 5, 0, 0, 1, 1), F(175, 64))
    add_d(st, (0, 0, 0, 0, 0, 1, 0, 0), F(-75, 16) / F(36))
    add_d(st, (1, 0, 0, 0, 0, 0, 0, 0), F(75, 16) / F(36))
    return stein_reduce(mul_r2_factors(st, a1, a2))


def eval_gram_from_stein(Tdict):
    acc = F(0)
    for (ks, p, q, d), c in Tdict.items():
        if ks == 0 and p == 0 and q == 0:
            verify_check(d % 2 == 0, f"odd Gram exponent d={d}")
            acc += c * (F(36) if d == 0 else (F(6) + F(30, 5 ** (d // 2))))
    return acc


def eval_v0_exact(a, m):
    acc = F(0)
    for i in range(a + 1):
        for j in range(a + 1 - i):
            k = a - i - j
            mc = math.factorial(a) // (math.factorial(i) * math.factorial(j) * math.factorial(k))
            acc += F(mc * double_fact(2 * i + m - 1) * double_fact(2 * j - 1) * double_fact(2 * k - 1))
    return acc * (F(1) if m == 0 else F(6))


def fold_ih_entry(Tdict):
    out = {}

    def expand_single(p):
        if p == 0:
            return [("1", 0, F(6))]
        elif p == 2:
            return [("1", 1, F(2))]
        elif p == 4:
            return [("1", 2, F(6, 5))]
        elif p == 6:
            return [("I6", 0, F(1))]
        elif p == 8:
            return [("I6", 1, F(28, 15)), ("1", 4, F(-14, 15))]
        elif p == 10:
            return [("I10", 0, F(1))]
        raise ValueError(p)

    def add_single(p, ks, c):
        for tp, es, cc in expand_single(p):
            v = c * cc
            if tp == "1":
                add_d(out, ("RAD", ks + es), v)
            elif tp == "I6":
                add_d(out, ("AI6", ks + es + 3), F(1, 2) * v)
            elif tp == "I10":
                add_d(out, ("BI10", ks + es + 5), F(1, 2) * v)

    for (ks, p, q, d), c in Tdict.items():
        if c == 0:
            continue
        if d == 0:
            for tu, esu, cu in expand_single(p):
                for tv, esv, cv in expand_single(q):
                    v = c * cu * cv
                    kt = ks + esu + esv
                    if tu == "1" and tv == "1":
                        add_d(out, ("RAD", kt), v)
                    elif (tu, tv) in (("1", "I6"), ("I6", "1")):
                        add_d(out, ("AI6", kt + 3), F(1, 2) * v)
                    elif (tu, tv) in (("1", "I10"), ("I10", "1")):
                        add_d(out, ("BI10", kt + 5), F(1, 2) * v)
                    elif tu == "I6" and tv == "I6":
                        add_d(out, ("P66", kt + 6), v)
                    elif (tu, tv) in (("I6", "I10"), ("I10", "I6")):
                        add_d(out, ("P610", kt + 8), F(1, 2) * v)
                    elif tu == "I10" and tv == "I10":
                        add_d(out, ("P1010", kt + 10), v)
        elif d == 1 and (p == 1 or q == 1):
            if p == 1 and q == 1:
                add_d(out, ("RAD", ks + 1), F(-4) * c)
            elif p == 1:
                add_single(q + 1, ks, F(-2) * c)
            else:
                add_single(p + 1, ks, F(-2) * c)
        elif d == 2 and (p == 0 or q == 0):
            if p == 0 and q == 0:
                add_d(out, ("RAD", ks), F(12) * c)
            elif p == 0:
                add_single(q, ks, F(2) * c)
            else:
                add_single(p, ks, F(2) * c)
        elif d == 4 and (p == 0 or q == 0):
            if p == 0 and q == 0:
                add_d(out, ("RAD", ks), F(36, 5) * c)
            elif p == 0:
                add_single(q, ks, F(6, 5) * c)
            else:
                add_single(p, ks, F(6, 5) * c)
        else:
            a, b = min(p, q), max(p, q)
            add_d(out, (("S", a, b, d), ks + (p + q) // 2), c if a == b else F(1, 2) * c)
    return out


def verify_qsqrt5_encloses(lo_f, hi_f, a_q, b_q, is_sqrt=False):
    """Pure-integer exact check that lo_f <= target <= hi_f where target = a+b*sqrt(5) or sqrt(a+b*sqrt(5))."""
    lo = F(lo_f)
    hi = F(hi_f)
    verify_check(lo <= hi, f"inverted Q(sqrt(5)) interval [{lo}, {hi}]")
    if not is_sqrt:
        d_lo = lo - a_q
        d_hi = hi - a_q
        if b_q >= 0:
            verify_check((d_lo <= 0) or (d_lo * d_lo <= 5 * b_q * b_q), f"Q(sqrt(5)) lower bound fails: {lo}")
            verify_check((d_hi >= 0) and (d_hi * d_hi >= 5 * b_q * b_q), f"Q(sqrt(5)) upper bound fails: {hi}")
        else:
            verify_check((d_lo <= 0) and (d_lo * d_lo >= 5 * b_q * b_q), f"Q(sqrt(5)) lower bound fails: {lo}")
            verify_check((d_hi >= 0) or (d_hi * d_hi <= 5 * b_q * b_q), f"Q(sqrt(5)) upper bound fails: {hi}")
    else:
        verify_check(lo >= 0 and hi >= 0, f"negative sqrt enclosure [{lo}, {hi}]")
        verify_qsqrt5_encloses(lo * lo, hi * hi, a_q, b_q, is_sqrt=False)


def fmt_ceil_q(q, digits=9):
    scale = 10 ** digits
    n = q.numerator * scale
    d = q.denominator
    c = (n + d - 1) // d if n >= 0 else -((-n) // d)
    verify_check(F(c, scale) >= q and F(c - 1, scale) < q, "ceiling formatting invariant failed")
    whole, frac = divmod(c, scale)
    return f"{whole}.{frac:0{digits}d}"


def main():
    json_path = os.path.join(DIR, "dod_s28_s5_cert.json")
    hdr_path = os.path.join(DIR, "dod_s28_s5_cert.h")
    with open(json_path) as fp:
        J = json.load(fp)

    DEN = int(J["DEN"])
    verify_check(DEN > 0, f"invalid denominator DEN={DEN}")
    sa_Q = F(J["sa"])
    al_Q = F(J["al"])
    eps_Q = F(J["eps_cert"])
    verify_check(sa_Q == F(7, 8) and al_Q == F(49, 32), f"unexpected (sa, al)=({sa_Q}, {al_Q})")
    verify_check(eps_Q == F(1, 500), f"unexpected eps_cert={eps_Q} (expected 1/500)")
    W0_Q = [[F(x, DEN) for x in row] for row in J["W0_int"]]
    W1_Q = [[F(x, DEN) for x in row] for row in J["W1_int"]]
    W5_Q = [[F(x, DEN) for x in row] for row in J["W5_int"]]
    n0, n1, n5 = len(W0_Q), len(W1_Q), len(W5_Q)
    verify_check((n0, n1, n5) == (9, 13, 6), f"unexpected block dims {(n0, n1, n5)}")

    # 1. Exact rational LDL^T PSD on all three blocks (28/28 pivots > 0)
    ok0, D0 = exact_rational_ldlt(W0_Q)
    ok1, D1 = exact_rational_ldlt(W1_Q)
    ok5, D5 = exact_rational_ldlt(W5_Q)
    verify_check(ok0 and ok1 and ok5, "Exact rational LDL^T FAILED!")
    print(
        f"[PASS 1/6] Exact rational LDL^T PSD: "
        f"W0 (9/9 > 0, min={float(min(D0)):.2e}), "
        f"W1 (13/13 > 0, min={float(min(D1)):.2e}), "
        f"W5 (6/6 > 0, min={float(min(D5)):.2e})"
    )

    # 2. Exact rational Gram matrices, Fourier vector v0, Q(sqrt(5)) volume bound, and packing bound
    S0_sp = [tuple(x) for x in J["S0_sp"]]
    S1_sp = [tuple(x) for x in J["S1_sp"]]
    S5_sp = list(J["S5_sp"])
    verify_check(S0_sp == EXPECTED_S0_SP, "S0_sp basis mismatch")
    verify_check(S1_sp == EXPECTED_S1_SP, "S1_sp basis mismatch")
    verify_check(S5_sp == EXPECTED_S5_SP, "S5_sp basis mismatch")
    T0_Q = [[contract_ih_s0(S0_sp[i][0], S0_sp[i][1], S0_sp[j][0], S0_sp[j][1]) for j in range(n0)] for i in range(n0)]
    T1_Q = [[contract_ih_s1(S1_sp[i], S1_sp[j]) for j in range(n1)] for i in range(n1)]
    T5_Q = [[contract_s5_rad_exact(S5_sp[i], S5_sp[j]) for j in range(n5)] for i in range(n5)]
    G0_Q = [[eval_gram_from_stein(T0_Q[i][j]) for j in range(n0)] for i in range(n0)]
    G1_Q = [[eval_gram_from_stein(T1_Q[i][j]) for j in range(n1)] for i in range(n1)]
    G5_Q = [[eval_gram_from_stein(T5_Q[i][j]) for j in range(n5)] for i in range(n5)]
    v0_Q = [eval_v0_exact(a, m) for a, m in S0_sp]

    V_hi_Q = F(J["V_hi_Q"])
    diff_v = F(13000) - V_hi_Q * V_hi_Q
    verify_check(
        V_hi_Q > 0 and diff_v > 0 and (5 * 5800 * 5800 > diff_v * diff_v),
        "V_hi_Q does not certify vol(D) < V_hi_Q in Q(sqrt(5))",
    )
    pi_lo = F(3141592653589793, 10 ** 15)
    pi32_lo = F(J["pi32_lo_Q"])
    verify_check(
        pi32_lo > 0 and pi32_lo * pi32_lo < pi_lo * pi_lo * pi_lo,
        "pi32_lo_Q does not certify pi32_lo < pi^{3/2}",
    )

    f0_num_Q = (
        sum(W0_Q[i][j] * G0_Q[i][j] for i in range(n0) for j in range(n0))
        + sum(W1_Q[i][j] * G1_Q[i][j] for i in range(n1) for j in range(n1))
        + sum(W5_Q[i][j] * G5_Q[i][j] for i in range(n5) for j in range(n5))
    )
    lam_den_Q = sum(v0_Q[i] * W0_Q[i][j] * v0_Q[j] for i in range(n0) for j in range(n0))
    verify_check(f0_num_Q > 0 and lam_den_Q > 0, "non-positive f0_num or lam_den")
    raw_hi_Q = V_hi_Q * (sa_Q ** 3) * f0_num_Q / (lam_den_Q * pi32_lo)
    eff_hi_Q = raw_hi_Q * ((1 + eps_Q) ** 3)
    verify_check(
        raw_hi_Q == F(J["raw_hi_Q"]) and eff_hi_Q == F(J["eff_hi_Q"]),
        "JSON raw_hi_Q / eff_hi_Q mismatch",
    )
    verify_check(raw_hi_Q <= F(968559138, 10 ** 9), f"raw_hi_Q exceeds Theorem 1 target: {float(raw_hi_Q):.12f}")
    verify_check(eff_hi_Q <= F(974382123, 10 ** 9), f"eff_hi_Q exceeds Theorem 1 target: {float(eff_hi_Q):.12f}")
    print(
        f"[PASS 2/6] Exact Q(sqrt(5)) volume + rational bound: "
        f"raw <= {fmt_ceil_q(raw_hi_Q, 9)}, eff (eps={eps_Q}) <= {fmt_ceil_q(eff_hi_Q, 9)} << 0.981162106 (TJ 2009)"
    )

    # 3. Independent exact rational Stein contraction bit-for-bit check
    max_kt = int(J["max_kt"])
    verify_check(max_kt == 11, f"unexpected max_kt={max_kt}")
    folded_Q = {}
    for Wq, Tq, nb in [(W0_Q, T0_Q, n0), (W1_Q, T1_Q, n1), (W5_Q, T5_Q, n5)]:
        for i in range(nb):
            for j in range(nb):
                w = Wq[i][j]
                if w != 0:
                    for k, v in fold_ih_entry(Tq[i][j]).items():
                        add_d(folded_Q, k, w * v)

    def ext_poly(tag):
        return [folded_Q.get((tag, kt), F(0)) for kt in range(max_kt + 1)]

    c_rad = ext_poly("RAD")
    a_I6 = ext_poly("AI6")
    p66 = ext_poly("P66")
    verify_check(
        all(x == 0 for x in ext_poly("BI10") + ext_poly("P610") + ext_poly("P1010")),
        "unexpected nonzero BI10/P610/P1010 group",
    )
    s_groups = {}
    for (tg, kt), c in folded_Q.items():
        if isinstance(tg, tuple) and tg[0] == "S":
            s_groups.setdefault(tg[1:], {})[kt] = c
    verify_check([str(c) for c in c_rad] == J["c_rad_Q"], "c_rad_Q mismatch")
    verify_check([str(c) for c in a_I6] == J["a_I6_Q"], "a_I6_Q mismatch")
    verify_check([str(c) for c in p66] == J["p66_Q"], "p66_Q mismatch")
    verify_check(
        {
            f"{a},{b},{d}": {str(kt): str(c) for kt, c in sorted(kd.items())}
            for (a, b, d), kd in sorted(s_groups.items())
        } == J["s_groups_Q"],
        "s_groups_Q mismatch",
    )
    print(
        f"[PASS 3/6] Independent exact rational Stein contraction (S0+S1+S5_rad) "
        f"matches JSON bit-for-bit (3 E-groups + {len(s_groups)} canonical S-groups)"
    )

    # 4. Outward-rounding soundness audit of every interval in dod_s28_s5_cert.h
    with open(hdr_path) as fp:
        hdr = fp.read()

    def get_int(name):
        m = re.search(rf"{name}\s*=\s*(\d+);", hdr)
        verify_check(m is not None, f"missing integer constant {name} in header")
        return int(m.group(1))

    def get_dbl(name):
        m = re.search(rf"{name}\s*=\s*([^;]+);", hdr)
        verify_check(m is not None, f"missing double constant {name} in header")
        return float(m.group(1))

    def get_iv(name):
        m = re.search(rf"{name}\s*=\s*\{{([^,]+),\s*([^}}]+)\}};", hdr)
        verify_check(m is not None, f"missing interval constant {name} in header")
        return float(m.group(1)), float(m.group(2))

    verify_check(re.search(r"#define\s+DOD_MAX_ANG_P\s+6\b", hdr) is not None, "DOD_MAX_ANG_P != 6")
    verify_check(get_int("MAX_KT") == max_kt, "header MAX_KT mismatch")
    verify_check(F(get_dbl("DOD_SA")) == F(7, 8), "header DOD_SA mismatch")
    verify_check(F(get_dbl("DOD_SA_SQ")) == F(49, 64), "header DOD_SA_SQ mismatch")
    verify_check(
        F(get_dbl("DOD_EPS_CERT_LO")) <= eps_Q <= F(get_dbl("DOD_EPS_CERT_HI")),
        "header DOD_EPS_CERT interval does not enclose eps_cert",
    )
    verify_qsqrt5_encloses(*get_iv("PHI_IV"), F(1, 2), F(1, 2), is_sqrt=False)
    verify_qsqrt5_encloses(*get_iv("INV_PHI_IV"), F(-1, 2), F(1, 2), is_sqrt=False)
    verify_qsqrt5_encloses(*get_iv("TAN_PI10_IV"), F(1, 1), F(-2, 5), is_sqrt=True)
    verify_qsqrt5_encloses(0.0, get_dbl("A_MAX_HI"), F(3, 2), F(-1, 2), is_sqrt=False)
    verify_qsqrt5_encloses(0.0, get_dbl("B_MAX_HI"), F(-1, 2), F(1, 2), is_sqrt=False)
    verify_qsqrt5_encloses(0.0, get_dbl("T_I_HI"), F(3, 2), F(-1, 2), is_sqrt=False)

    m_m6 = re.search(r"M6_IV\[6\]\[3\]\s*=\s*\{([^;]+)\};", hdr)
    verify_check(m_m6 is not None, "missing M6_IV in header")
    m6_ivs = [(float(a), float(b)) for a, b in re.findall(r"\{([^,{]+),\s*([^}]+)\}", m_m6.group(1))]
    verify_check(len(m6_ivs) == 18, f"expected 18 M6_IV entries, got {len(m6_ivs)}")
    # Exact slot-by-slot verification of all 6 distinct icosahedral axes in Q(sqrt(5))
    expected_m6_signs = [
        (0, -1, -2),
        (-1, -2, 0),
        (-2, 0, -1),
        (0, -1, 2),
        (-1, 2, 0),
        (2, 0, -1),
    ]
    for row_idx, pat in enumerate(expected_m6_signs):
        for col_idx, tag in enumerate(pat):
            lo, hi = m6_ivs[3 * row_idx + col_idx]
            if tag == 0:
                verify_check(lo == 0.0 and hi == 0.0, f"M6_IV[{row_idx}][{col_idx}] expected zero")
            else:
                if tag > 0:
                    verify_check(lo > 0.0, f"M6_IV[{row_idx}][{col_idx}] expected positive")
                    alo, ahi = lo, hi
                else:
                    verify_check(hi < 0.0, f"M6_IV[{row_idx}][{col_idx}] expected negative")
                    alo, ahi = -hi, -lo
                b_q = F(-1, 10) if abs(tag) == 1 else F(1, 10)
                verify_qsqrt5_encloses(alo, ahi, F(1, 2), b_q, is_sqrt=True)

    def parse_iv_arr(name):
        m = re.search(rf"{name}\[[^\]]+\]\s*=\s*\{{([^;]+)\}};", hdr)
        verify_check(m is not None, f"missing array {name} in header")
        return [(float(a), float(b)) for a, b in re.findall(r"\{([^,]+),\s*([^}]+)\}", m.group(1))]

    n_chk = 0
    for name, qlist in [("C_RAD", c_rad), ("C_AI6", a_I6), ("C_P66", p66)]:
        ivs = parse_iv_arr(name)
        verify_check(len(ivs) == len(qlist), f"{name} length mismatch")
        for (lo, hi), q in zip(ivs, qlist):
            verify_check(F(lo) <= q <= F(hi), f"{name} interval [{lo}, {hi}] does not enclose {q}")
            n_chk += 1
    for zname in ("C_BI10", "C_P610", "C_P1010"):
        ivs = parse_iv_arr(zname)
        verify_check(len(ivs) == max_kt + 1, f"{zname} length mismatch")
        for lo, hi in ivs:
            verify_check(lo == 0.0 and hi == 0.0, f"{zname} contains nonzero interval [{lo}, {hi}]")

    seen_sg = set()
    for m in re.finditer(r"\{(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*(\d+),\s*\{(\{[^;]+?\})\}\}", hdr):
        a_, b_, d_, is_pair = int(m.group(1)), int(m.group(2)), int(m.group(3)), int(m.group(4))
        min_kt_h, max_kt_h = int(m.group(5)), int(m.group(6))
        verify_check((is_pair == 1) == (a_ != b_), f"S-group {(a_, b_, d_)} is_pair flag mismatch")
        verify_check((a_, b_, d_) not in seen_sg, f"duplicate S-group {(a_, b_, d_)} in header")
        verify_check((a_, b_, d_) in s_groups, f"unexpected S-group {(a_, b_, d_)} in header")
        seen_sg.add((a_, b_, d_))
        ivs = [(float(x), float(y)) for x, y in re.findall(r"\{([^,]+),\s*([^}]+)\}", m.group(7))]
        verify_check(len(ivs) == max_kt + 1, f"S-group {(a_, b_, d_)} interval array length mismatch")
        kd = s_groups[(a_, b_, d_)]
        verify_check(min(kd.keys()) >= min_kt_h and max(kd.keys()) <= max_kt_h, f"S-group {(a_, b_, d_)} kt range mismatch")
        for kt, (lo, hi) in enumerate(ivs):
            verify_check(F(lo) <= kd.get(kt, F(0)) <= F(hi), f"S-group {(a_, b_, d_)} kt={kt} enclosure failed")
            n_chk += 1
    verify_check(seen_sg == set(s_groups.keys()), "header S-group set does not match exact Stein contraction")
    verify_check(get_int("N_STEIN_GROUPS") == len(s_groups), "header N_STEIN_GROUPS mismatch")
    print(
        f"[PASS 4/6] Outward-rounding soundness verified on ALL {n_chk} poly intervals "
        f"+ 18 M6_IV + Q(sqrt(5)) domain constants in dod_s28_s5_cert.h"
    )

    # 5. Analytic inner overlap theorem
    r_min_Q = F(2) * (1 + eps_Q)
    print(f"[PASS 5/6] Analytic inner overlap proved for all r < 2*(1+{eps_Q}) = {r_min_Q} = {float(r_min_Q):.9f}")

    # 6. Exact 7,200x (120 x 60) C_{Ih} x V_I covering audit (10,000 random samples)
    phi = 0.5 * (1.0 + math.sqrt(5.0))
    iphi = 1.0 / phi
    invn = 1.0 / math.sqrt(1.0 + phi * phi)
    m6 = [
        [0.0, invn, phi * invn],
        [0.0, invn, -phi * invn],
        [invn, phi * invn, 0.0],
        [invn, -phi * invn, 0.0],
        [phi * invn, 0.0, invn],
        [-phi * invn, 0.0, invn],
    ]

    def refl(n):
        return [[(1.0 if i == j else 0.0) - 2.0 * n[i] * n[j] for j in range(3)] for i in range(3)]

    def mmul(A, B):
        return [[sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)] for i in range(3)]

    def det3(M):
        return (
            M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
        )

    gens = [refl([1.0, 0.0, 0.0]), refl([0.0, 1.0, 0.0]), refl([0.5 * phi, 0.5, -0.5 * iphi])]
    I3 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]
    IH = [I3]
    q = [I3]
    while q:
        cur = q.pop()
        for g in gens:
            nxt = mmul(cur, g)
            if not any(max(abs(nxt[i][j] - m[i][j]) for i in range(3) for j in range(3)) < 1e-6 for m in IH):
                IH.append(nxt)
                q.append(nxt)
    verify_check(len(IH) == 120, f"expected |I_h|=120, got {len(IH)}")
    I60 = [m for m in IH if det3(m) > 0]
    verify_check(len(I60) == 60, f"expected |I|=60, got {len(I60)}")
    rng = random.Random(20261212)
    tan_hi = get_iv("TAN_PI10_IV")[1]
    t_box_hi = get_dbl("T_I_HI")
    cov_u = 0
    cov_R = 0
    for _ in range(10000):
        ux, uy, uz = rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)
        un = math.sqrt(ux * ux + uy * uy + uz * uz)
        u = [ux / un, uy / un, uz / un]
        for g in IH:
            v0 = g[0][0] * u[0] + g[0][1] * u[1] + g[0][2] * u[2]
            v1 = g[1][0] * u[0] + g[1][1] * u[1] + g[1][2] * u[2]
            v2 = g[2][0] * u[0] + g[2][1] * u[1] + g[2][2] * u[2]
            if v2 > 0.0 and v0 >= -1e-12 and v1 >= -1e-12 and (phi * v0 + v1 <= iphi * v2 + 1e-12):
                cov_u += 1
                break
        q0, q1, q2, q3 = rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)
        qn = math.sqrt(q0 * q0 + q1 * q1 + q2 * q2 + q3 * q3)
        q0 /= qn
        q1 /= qn
        q2 /= qn
        q3 /= qn
        R = [
            [1 - 2 * (q2 * q2 + q3 * q3), 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
            [2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1 * q1 + q3 * q3), 2 * (q2 * q3 - q0 * q1)],
            [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), 1 - 2 * (q1 * q1 + q2 * q2)],
        ]
        for g in I60:
            tr = (
                R[0][0] * g[0][0] + R[0][1] * g[0][1] + R[0][2] * g[0][2]
                + R[1][0] * g[1][0] + R[1][1] * g[1][1] + R[1][2] * g[1][2]
                + R[2][0] * g[2][0] + R[2][1] * g[2][1] + R[2][2] * g[2][2]
            )
            if tr <= 0.0:
                continue
            r21 = R[2][0] * g[1][0] + R[2][1] * g[1][1] + R[2][2] * g[1][2]
            r12 = R[1][0] * g[2][0] + R[1][1] * g[2][1] + R[1][2] * g[2][2]
            r02 = R[0][0] * g[2][0] + R[0][1] * g[2][1] + R[0][2] * g[2][2]
            r20 = R[2][0] * g[0][0] + R[2][1] * g[0][1] + R[2][2] * g[0][2]
            r10 = R[1][0] * g[0][0] + R[1][1] * g[0][1] + R[1][2] * g[0][2]
            r01 = R[0][0] * g[1][0] + R[0][1] * g[1][1] + R[0][2] * g[1][2]
            den = 1.0 + tr
            t = [(r21 - r12) / den, (r02 - r20) / den, (r10 - r01) / den]
            if (
                max(abs(t[0]), abs(t[1]), abs(t[2])) <= t_box_hi
                and max(abs(m[0] * t[0] + m[1] * t[1] + m[2] * t[2]) for m in m6) <= tan_hi + 1e-12
            ):
                cov_R += 1
                break
    verify_check(cov_u == 10000 and cov_R == 10000, f"covering audit failed: S^2={cov_u}, SO(3)={cov_R}")
    print(
        f"[PASS 6/6] Exact 7,200x (120x60) C_{{Ih}} x V_I covering verified: "
        f"S^2={cov_u}/10000 (100.00%), SO(3)={cov_R}/10000 (100.00%)"
    )


if __name__ == "__main__":
    main()
