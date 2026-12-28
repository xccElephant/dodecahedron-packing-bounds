/*
 * Zero-Gap, Zero-FMA Hardware FE_UPWARD Higham-gamma_n Single-Pass
 * Pure-Polynomial 5D-Angular Factored TM3 Certifier for the Sealed
 * Single-Alpha S0+S1+S5_rad Regular Dodecahedron Certificate (dod_s28_s5_cert.h).
 *
 * Certifies BOTH:
 *   1. Finite slabs [r_lo, r_hi] x C_{Ih} x V_I  (7,200x exact fundamental domain,
 *      with fast midpoint-screened symmetric TM1 overlap witness using outward-rounded M6_IV)
 *   2. Compact infinite outer tail r in [R_inf, +inf) via exact reciprocal substitution
 *      tau = 1/r in [0, div_up(1, R_inf)], proving r^{-22} P(r u_hat, R) < 0 on ALL tau in [0, tau_hi]
 *
 * Compile (STRICTLY ZERO FMA & STRICT ROUNDING):
 *   g++ -O2 -frounding-math -ffp-contract=off -mno-fma -fopenmp certify_dod_s28_s5_tm3.cpp -o ./certify_dod_s28_s5_tm3
 *
 * Usage:
 *   Finite slab:   ./certify_dod_s28_s5_tm3 <r_lo> <r_hi> [--bench N] [--shard k m] [--depth D]
 *   Tau slab:      ./certify_dod_s28_s5_tm3 --tau-slab <r_lo> <r_hi> [--bench N] [--shard k m]
 *   Infinite tail: ./certify_dod_s28_s5_tm3 --tail <R_inf> [--bench N] [--shard k m]
 */
#if !defined(__GNUC__) || defined(__clang__)
#pragma STDC FENV_ACCESS ON
#endif

#include <atomic>
#include <cfenv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
#include <vector>
#include <omp.h>

#include "dod_s28_s5_cert.h"

// ===========================================================================
// 1. Hardware FE_UPWARD Primitives & Interval Arithmetic
// ===========================================================================
static inline double add_up(double a, double b) { return a + b; }
static inline double add_dn(double a, double b) { return -((-a) + (-b)); }
static inline double sub_up(double a, double b) { return a - b; }
static inline double sub_dn(double a, double b) { return -(b - a); }
static inline double mul_up(double a, double b) { return a * b; }
static inline double mul_dn(double a, double b) { return -((-a) * b); }
static inline double div_up(double a, double b) { return a / b; }
static inline double div_dn(double a, double b) { return -((-a) / b); }
static inline double sqrt_up(double a) { return (a <= 0.0) ? 0.0 : std::sqrt(a); }
static inline double sqrt_dn(double a) {
    if (a <= 0.0) return 0.0;
    double r = std::sqrt(a);
    r = std::nextafter(r, -1e300); r = std::nextafter(r, -1e300);
    return r < 0.0 ? 0.0 : r;
}

struct Iv {
    double lo, hi;
    Iv() : lo(0.0), hi(0.0) {}
    Iv(double v) : lo(v), hi(v) {}
    Iv(double l, double h) : lo(l), hi(h) {}
    Iv(CertIv c) : lo(c.lo), hi(c.hi) {}
};
static inline Iv iv_add(Iv a, Iv b) { return Iv(add_dn(a.lo, b.lo), add_up(a.hi, b.hi)); }
static inline Iv iv_sub(Iv a, Iv b) { return Iv(sub_dn(a.lo, b.hi), sub_up(a.hi, b.lo)); }
static inline Iv iv_neg(Iv a) { return Iv(-a.hi, -a.lo); }
static inline Iv iv_mul(Iv a, Iv b) {
    double p1=mul_dn(a.lo,b.lo), p2=mul_dn(a.lo,b.hi), p3=mul_dn(a.hi,b.lo), p4=mul_dn(a.hi,b.hi);
    double q1=mul_up(a.lo,b.lo), q2=mul_up(a.lo,b.hi), q3=mul_up(a.hi,b.lo), q4=mul_up(a.hi,b.hi);
    return Iv(std::min(std::min(p1,p2),std::min(p3,p4)), std::max(std::max(q1,q2),std::max(q3,q4)));
}
static inline Iv iv_sqr(Iv a) {
    if (a.lo >= 0.0) return Iv(mul_dn(a.lo, a.lo), mul_up(a.hi, a.hi));
    if (a.hi <= 0.0) return Iv(mul_dn(a.hi, a.hi), mul_up(a.lo, a.lo));
    double m = std::max(-a.lo, a.hi);
    return Iv(0.0, mul_up(m, m));
}
static inline Iv iv_div_pos(Iv a, Iv b) {
    double lo = (a.lo >= 0.0) ? div_dn(a.lo, b.hi) : div_dn(a.lo, b.lo);
    double hi = (a.hi >= 0.0) ? div_up(a.hi, b.lo) : div_up(a.hi, b.hi);
    return Iv(lo, hi);
}
static inline Iv iv_sqrt(Iv a) { return Iv(sqrt_dn(a.lo), sqrt_up(a.hi)); }

static inline void fold_coeff(double lo, double hi, double& out, double& rerr) {
    double mid = 0.5 * (lo + hi);
    double e1 = sub_up(hi, mid), e2 = sub_up(mid, lo);
    double e = (e1 > e2) ? e1 : e2;
    if (e < 0.0) e = 0.0;
    out = mid; rerr = add_up(rerr, e);
}

// ===========================================================================
// 2. Index Tables (6D order: 0:a, 1:b, 2:t1, 3:t2, 4:t3, 5:r_or_tau)
// ===========================================================================
static const int Q2_I[3] = {0,0,1}, Q2_J[3] = {0,1,1};
static const int C2_I[4] = {0,0,0,1}, C2_J[4] = {0,0,1,1}, C2_K[4] = {0,1,1,1};
static int Q2_IDX[2][2], C2_IDX[2][2][2];
static int Q3_IDX[3][3], C3_IDX[3][3][3], Q3_I[6], Q3_J[6], C3_I[10], C3_J[10], C3_K[10];
static int Q5_IDX[5][5], C5_IDX[5][5][5], Q5_I[15], Q5_J[15], C5_I[35], C5_J[35], C5_K[35], C5_IQ[5][15];
static int Q6_IDX[6][6], C6_IDX[6][6][6], Q6_I[21], Q6_J[21], C6_I[56], C6_J[56], C6_K[56];
static int M2_2to5[3], M3_2to5[4], M2_3to5[6], M3_3to5[10], M2_5to6[15], M3_5to6[35];
static int C5_Q2_I5[3][5], C5_Q3_I5[6][5];
static int C6_Q5_R[15], Q6_I5_R[5], C6_I5_RR[5], Q6_RR, C6_RRR;

static void init_tables() {
    for (int q=0;q<3;++q) Q2_IDX[Q2_I[q]][Q2_J[q]] = Q2_IDX[Q2_J[q]][Q2_I[q]] = q;
    for (int c=0;c<4;++c) { int i=C2_I[c],j=C2_J[c],k=C2_K[c]; C2_IDX[i][j][k]=C2_IDX[i][k][j]=C2_IDX[j][i][k]=C2_IDX[j][k][i]=C2_IDX[k][i][j]=C2_IDX[k][j][i]=c; }
    int q=0; for(int i=0;i<3;++i) for(int j=i;j<3;++j){ Q3_IDX[i][j]=Q3_IDX[j][i]=q; Q3_I[q]=i; Q3_J[q]=j; ++q; }
    int c=0; for(int i=0;i<3;++i) for(int j=i;j<3;++j) for(int k=j;k<3;++k){ C3_IDX[i][j][k]=C3_IDX[i][k][j]=C3_IDX[j][i][k]=C3_IDX[j][k][i]=C3_IDX[k][i][j]=C3_IDX[k][j][i]=c; C3_I[c]=i; C3_J[c]=j; C3_K[c]=k; ++c; }
    q=0; for(int i=0;i<5;++i) for(int j=i;j<5;++j){ Q5_IDX[i][j]=Q5_IDX[j][i]=q; Q5_I[q]=i; Q5_J[q]=j; ++q; }
    c=0; for(int i=0;i<5;++i) for(int j=i;j<5;++j) for(int k=j;k<5;++k){ C5_IDX[i][j][k]=C5_IDX[i][k][j]=C5_IDX[j][i][k]=C5_IDX[j][k][i]=C5_IDX[k][i][j]=C5_IDX[k][j][i]=c; C5_I[c]=i; C5_J[c]=j; C5_K[c]=k; ++c; }
    for(int i=0;i<5;++i) for(int q2=0;q2<15;++q2) C5_IQ[i][q2]=C5_IDX[i][Q5_I[q2]][Q5_J[q2]];
    for(int q2=0;q2<3;++q2) for(int i=0;i<5;++i) C5_Q2_I5[q2][i]=C5_IDX[Q2_I[q2]][Q2_J[q2]][i];
    for(int q3=0;q3<6;++q3) for(int i=0;i<5;++i) C5_Q3_I5[q3][i]=C5_IDX[Q3_I[q3]+2][Q3_J[q3]+2][i];
    q=0; for(int i=0;i<6;++i) for(int j=i;j<6;++j){ Q6_IDX[i][j]=Q6_IDX[j][i]=q; Q6_I[q]=i; Q6_J[q]=j; ++q; }
    c=0; for(int i=0;i<6;++i) for(int j=i;j<6;++j) for(int k=j;k<6;++k){ C6_IDX[i][j][k]=C6_IDX[i][k][j]=C6_IDX[j][i][k]=C6_IDX[j][k][i]=C6_IDX[k][i][j]=C6_IDX[k][j][i]=c; C6_I[c]=i; C6_J[c]=j; C6_K[c]=k; ++c; }
    for(int i=0;i<3;++i) M2_2to5[i]=Q5_IDX[Q2_I[i]][Q2_J[i]];
    for(int i=0;i<4;++i) M3_2to5[i]=C5_IDX[C2_I[i]][C2_J[i]][C2_K[i]];
    for(int i=0;i<6;++i) M2_3to5[i]=Q5_IDX[Q3_I[i]+2][Q3_J[i]+2];
    for(int i=0;i<10;++i) M3_3to5[i]=C5_IDX[C3_I[i]+2][C3_J[i]+2][C3_K[i]+2];
    for(int i=0;i<15;++i){ M2_5to6[i]=Q6_IDX[Q5_I[i]][Q5_J[i]]; C6_Q5_R[i]=C6_IDX[Q5_I[i]][Q5_J[i]][5]; }
    for(int i=0;i<35;++i) M3_5to6[i]=C6_IDX[C5_I[i]][C5_J[i]][C5_K[i]];
    for(int i=0;i<5;++i){ Q6_I5_R[i]=Q6_IDX[i][5]; C6_I5_RR[i]=C6_IDX[i][5][5]; }
    Q6_RR = Q6_IDX[5][5]; C6_RRR = C6_IDX[5][5][5];
}

// ===========================================================================
// 3. Pure-Polynomial Exact 1D Radial TM3_1D (deg 22 in r, ZERO exp()!)
// ===========================================================================
struct TM3_1D {
    double c0, c1, c2, c3, rlo, rhi;
    TM3_1D() : c0(0), c1(0), c2(0), c3(0), rlo(0), rhi(0) {}
    inline double b1() const { return std::fabs(c1); }
    inline double b2() const { return std::fabs(c2); }
    inline double b3() const { return std::fabs(c3); }
    inline double rmag() const { return std::max(std::fabs(rlo), std::fabs(rhi)); }
};

struct RadCtx {
    static constexpr int MAX_M = 2 * MAX_KT; // 22
    Iv xmp[MAX_M + 1], xivp[MAX_M + 1], psa[MAX_KT + 1], h1, h2, h3, h4;
    bool tau_mode;
    RadCtx(double xm, double hx, bool tm) : tau_mode(tm) {
        Iv x_iv(sub_dn(xm, hx), add_up(xm, hx));
        xmp[0] = Iv(1.0); xivp[0] = Iv(1.0);
        for (int m = 1; m <= MAX_M; ++m) {
            xmp[m] = iv_mul(xmp[m-1], Iv(xm));
            xivp[m] = iv_mul(xivp[m-1], x_iv);
        }
        psa[0] = Iv(1.0);
        for (int k = 1; k <= MAX_KT; ++k) psa[k] = iv_mul(psa[k-1], Iv(DOD_SA_SQ));
        h1 = Iv(hx); h2 = iv_sqr(h1); h3 = iv_mul(h2, h1); h4 = iv_sqr(h2);
    }
    inline TM3_1D eval_poly(const CertIv* C, int min_k, int max_k) const {
        Iv d0(0.0), d1(0.0), d2(0.0), d3(0.0), d4(0.0);
        for (int k = min_k; k <= max_k; ++k) {
            if (C[k].lo == 0.0 && C[k].hi == 0.0) continue;
            Iv Ak = iv_mul(Iv(C[k]), psa[k]);
            int m = tau_mode ? (MAX_M - 2 * k) : (2 * k);
            d0 = iv_add(d0, iv_mul(Ak, xmp[m]));
            if (m >= 1) d1 = iv_add(d1, iv_mul(Ak, iv_mul(Iv((double)m), xmp[m-1])));
            if (m >= 2) d2 = iv_add(d2, iv_mul(Ak, iv_mul(Iv((double)(m*(m-1))/2.0), xmp[m-2])));
            if (m >= 3) d3 = iv_add(d3, iv_mul(Ak, iv_mul(Iv((double)(m*(m-1)*(m-2))/6.0), xmp[m-3])));
            if (m >= 4) d4 = iv_add(d4, iv_mul(Ak, iv_mul(Iv((double)(m*(m-1)*(m-2)*(m-3))/24.0), xivp[m-4])));
        }
        Iv t1 = iv_mul(d1, h1), t2 = iv_mul(d2, h2), t3 = iv_mul(d3, h3), rem4 = iv_mul(d4, h4);
        TM3_1D res; double re = 0.0;
        fold_coeff(d0.lo, d0.hi, res.c0, re);
        fold_coeff(t1.lo, t1.hi, res.c1, re);
        fold_coeff(t2.lo, t2.hi, res.c2, re);
        fold_coeff(t3.lo, t3.hi, res.c3, re);
        res.rlo = sub_dn(std::min(0.0, rem4.lo), re); res.rhi = add_up(std::max(0.0, rem4.hi), re);
        return res;
    }
};

// ===========================================================================
// 4. Higham-gamma_n Single-Pass FE_UPWARD Sub-Taylor Models (2D, 3D, 5D, 6D)
// ===========================================================================
struct TM3_2D {
    double c0, c1[2], c2[3], c3[4], rlo, rhi;
    TM3_2D() : c0(0), rlo(0), rhi(0) { c1[0]=c1[1]=0; c2[0]=c2[1]=c2[2]=0; c3[0]=c3[1]=c3[2]=c3[3]=0; }
    static TM3_2D var(double mid, double hw, int idx) { TM3_2D r; r.c0 = mid; r.c1[idx] = hw; return r; }
    inline double b1() const { return add_up(std::fabs(c1[0]), std::fabs(c1[1])); }
    inline double b2() const { return add_up(add_up(std::fabs(c2[0]), std::fabs(c2[1])), std::fabs(c2[2])); }
    inline double b3() const { return add_up(add_up(std::fabs(c3[0]), std::fabs(c3[1])), add_up(std::fabs(c3[2]), std::fabs(c3[3]))); }
    inline double rmag() const { return std::max(std::fabs(rlo), std::fabs(rhi)); }
    inline Iv range() const { double p=add_up(add_up(b1(),b2()),b3()); return Iv(sub_dn(add_dn(c0,rlo),p), add_up(add_up(c0,rhi),p)); }
};
static inline TM3_2D add2(const TM3_2D& a, const TM3_2D& b) {
    TM3_2D r;
    r.c0 = a.c0 + b.c0;
    for(int i=0;i<2;++i) r.c1[i] = a.c1[i] + b.c1[i];
    for(int q=0;q<3;++q) r.c2[q] = a.c2[q] + b.c2[q];
    for(int c=0;c<4;++c) r.c3[c] = a.c3[c] + b.c3[c];
    double mag = add_up(add_up(std::fabs(a.c0), std::fabs(b.c0)), add_up(add_up(a.b1(), b.b1()), add_up(add_up(a.b2(), b.b2()), add_up(a.b3(), b.b3()))));
    double re = add_up(mul_up(1.0e-14, mag), 1.0e-290);
    r.rlo = sub_dn(add_dn(a.rlo, b.rlo), re); r.rhi = add_up(add_up(a.rhi, b.rhi), re); return r;
}
static inline TM3_2D scale2_iv(const TM3_2D& t, Iv s) {
    TM3_2D r; double re = 0.0;
    Iv p = iv_mul(Iv(t.c0), s); fold_coeff(p.lo, p.hi, r.c0, re);
    for(int i=0;i<2;++i){ p = iv_mul(Iv(t.c1[i]), s); fold_coeff(p.lo, p.hi, r.c1[i], re); }
    for(int q=0;q<3;++q){ p = iv_mul(Iv(t.c2[q]), s); fold_coeff(p.lo, p.hi, r.c2[q], re); }
    for(int c=0;c<4;++c){ p = iv_mul(Iv(t.c3[c]), s); fold_coeff(p.lo, p.hi, r.c3[c], re); }
    Iv rr = iv_mul(Iv(t.rlo, t.rhi), s);
    r.rlo = sub_dn(rr.lo, re); r.rhi = add_up(rr.hi, re); return r;
}
static inline TM3_2D mul2(const TM3_2D& a, const TM3_2D& b) {
    TM3_2D r;
    r.c0 = a.c0 * b.c0;
    for(int i=0;i<2;++i) r.c1[i] = a.c0*b.c1[i] + a.c1[i]*b.c0;
    for(int q=0;q<3;++q) r.c2[q] = a.c0*b.c2[q] + a.c2[q]*b.c0;
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) r.c2[Q2_IDX[i][j]] += a.c1[i]*b.c1[j];
    for(int c=0;c<4;++c) r.c3[c] = a.c0*b.c3[c] + a.c3[c]*b.c0;
    for(int i=0;i<2;++i) for(int q=0;q<3;++q) r.c3[C2_IDX[i][Q2_I[q]][Q2_J[q]]] += a.c1[i]*b.c2[q] + a.c2[q]*b.c1[i];
    double a1=a.b1(),a2=a.b2(),a3=a.b3(),b1=b.b1(),b2=b.b2(),b3=b.b3();
    double hi_ord=add_up(add_up(mul_up(a1,b3),mul_up(a3,b1)),add_up(mul_up(a2,b2),add_up(mul_up(a2,b3),add_up(mul_up(a3,b2),mul_up(a3,b3)))));
    double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),bt=add_up(std::fabs(b.c0),add_up(b1,add_up(b2,b3)));
    double re=add_up(mul_up(1.0e-13, mul_up(at, bt)), 1.0e-280);
    double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static TM3_2D inv_sqrt2(const TM3_2D& x) {
    Iv Ivx = x.range(); double x0 = x.c0; TM3_2D dx = x; dx.c0 = 0.0;
    TM3_2D dx2 = mul2(dx, dx), dx3 = mul2(dx2, dx);
    Iv s0=iv_sqrt(Iv(x0)), s03=iv_mul(Iv(x0),s0), s05=iv_mul(s03,Iv(x0)), s07=iv_mul(s05,Iv(x0));
    Iv f0=iv_div_pos(Iv(1),s0), f1=iv_neg(iv_div_pos(Iv(0.5),s03)), f2=iv_div_pos(Iv(0.375),s05), f3=iv_neg(iv_div_pos(Iv(0.3125),s07));
    Iv rem4 = iv_mul(iv_div_pos(Iv(35.0/128.0), iv_mul(iv_mul(iv_sqr(Ivx),iv_sqr(Ivx)), iv_sqrt(Ivx))), iv_sqr(iv_sqr(dx.range())));
    TM3_2D r; double re=0; fold_coeff(f0.lo,f0.hi,r.c0,re); r.rlo=-re; r.rhi=re;
    r = add2(r, scale2_iv(dx,f1)); r = add2(r, scale2_iv(dx2,f2)); r = add2(r, scale2_iv(dx3,f3));
    r.rlo = add_dn(r.rlo, rem4.lo); r.rhi = add_up(r.rhi, rem4.hi); return r;
}

struct TM3_3D {
    double c0, c1[3], c2[6], c3[10], rlo, rhi;
    TM3_3D() : c0(0), rlo(0), rhi(0) { std::memset(c1,0,sizeof(c1)); std::memset(c2,0,sizeof(c2)); std::memset(c3,0,sizeof(c3)); }
    static TM3_3D var(double mid, double hw, int idx) { TM3_3D r; r.c0 = mid; r.c1[idx] = hw; return r; }
    inline double b1() const { double s=0; for(int i=0;i<3;++i) s=add_up(s,std::fabs(c1[i])); return s; }
    inline double b2() const { double s=0; for(int q=0;q<6;++q) s=add_up(s,std::fabs(c2[q])); return s; }
    inline double b3() const { double s=0; for(int c=0;c<10;++c) s=add_up(s,std::fabs(c3[c])); return s; }
    inline double rmag() const { return std::max(std::fabs(rlo), std::fabs(rhi)); }
    inline Iv range() const { double p=add_up(add_up(b1(),b2()),b3()); return Iv(sub_dn(add_dn(c0,rlo),p), add_up(add_up(c0,rhi),p)); }
};
static inline TM3_3D add3(const TM3_3D& a, const TM3_3D& b) {
    TM3_3D r;
    r.c0 = a.c0 + b.c0;
    for(int i=0;i<3;++i) r.c1[i] = a.c1[i] + b.c1[i];
    for(int q=0;q<6;++q) r.c2[q] = a.c2[q] + b.c2[q];
    for(int c=0;c<10;++c) r.c3[c] = a.c3[c] + b.c3[c];
    double mag = add_up(add_up(std::fabs(a.c0), std::fabs(b.c0)), add_up(add_up(a.b1(), b.b1()), add_up(add_up(a.b2(), b.b2()), add_up(a.b3(), b.b3()))));
    double re = add_up(mul_up(1.0e-14, mag), 1.0e-290);
    r.rlo=sub_dn(add_dn(a.rlo,b.rlo),re); r.rhi=add_up(add_up(a.rhi,b.rhi),re); return r;
}
static inline TM3_3D sub3(const TM3_3D& a, const TM3_3D& b) {
    TM3_3D nb=b; nb.c0=-b.c0; for(int i=0;i<3;++i)nb.c1[i]=-b.c1[i]; for(int q=0;q<6;++q)nb.c2[q]=-b.c2[q]; for(int c=0;c<10;++c)nb.c3[c]=-b.c3[c];
    nb.rlo=-b.rhi; nb.rhi=-b.rlo; return add3(a,nb);
}
static inline TM3_3D scale3_exact(const TM3_3D& a, double s) {
    TM3_3D r; r.c0=a.c0*s;
    for(int i=0;i<3;++i) r.c1[i]=a.c1[i]*s;
    for(int q=0;q<6;++q) r.c2[q]=a.c2[q]*s;
    for(int c=0;c<10;++c) r.c3[c]=a.c3[c]*s;
    double at=add_up(std::fabs(a.c0),add_up(a.b1(),add_up(a.b2(),a.b3())));
    double re=add_up(mul_up(1.0e-14, mul_up(at, std::fabs(s))), 1.0e-290);
    Iv rr=iv_mul(Iv(a.rlo,a.rhi),Iv(s)); r.rlo=sub_dn(rr.lo,re); r.rhi=add_up(rr.hi,re); return r;
}
static inline TM3_3D scale3_iv(const TM3_3D& t, Iv s) {
    TM3_3D r; double re = 0.0;
    Iv p = iv_mul(Iv(t.c0), s); fold_coeff(p.lo, p.hi, r.c0, re);
    for(int i=0;i<3;++i){ p = iv_mul(Iv(t.c1[i]), s); fold_coeff(p.lo, p.hi, r.c1[i], re); }
    for(int q=0;q<6;++q){ p = iv_mul(Iv(t.c2[q]), s); fold_coeff(p.lo, p.hi, r.c2[q], re); }
    for(int c=0;c<10;++c){ p = iv_mul(Iv(t.c3[c]), s); fold_coeff(p.lo, p.hi, r.c3[c], re); }
    Iv rr = iv_mul(Iv(t.rlo, t.rhi), s);
    r.rlo = sub_dn(rr.lo, re); r.rhi = add_up(rr.hi, re); return r;
}
static inline TM3_3D mul3(const TM3_3D& a, const TM3_3D& b) {
    TM3_3D r;
    r.c0 = a.c0 * b.c0;
    for(int i=0;i<3;++i) r.c1[i] = a.c0*b.c1[i] + a.c1[i]*b.c0;
    for(int q=0;q<6;++q) r.c2[q] = a.c0*b.c2[q] + a.c2[q]*b.c0;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) r.c2[Q3_IDX[i][j]] += a.c1[i]*b.c1[j];
    for(int c=0;c<10;++c) r.c3[c] = a.c0*b.c3[c] + a.c3[c]*b.c0;
    for(int i=0;i<3;++i) for(int q=0;q<6;++q) r.c3[C3_IDX[i][Q3_I[q]][Q3_J[q]]] += a.c1[i]*b.c2[q] + a.c2[q]*b.c1[i];
    double a1=a.b1(),a2=a.b2(),a3=a.b3(),b1=b.b1(),b2=b.b2(),b3=b.b3();
    double hi_ord=add_up(add_up(mul_up(a1,b3),mul_up(a3,b1)),add_up(mul_up(a2,b2),add_up(mul_up(a2,b3),add_up(mul_up(a3,b2),mul_up(a3,b3)))));
    double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),bt=add_up(std::fabs(b.c0),add_up(b1,add_up(b2,b3)));
    double re=add_up(mul_up(1.0e-13, mul_up(at, bt)), 1.0e-280);
    double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static TM3_3D inv3(const TM3_3D& x) {
    Iv Ivx=x.range(); double x0=x.c0; TM3_3D dx=x; dx.c0=0; TM3_3D dx2=mul3(dx,dx), dx3=mul3(dx2,dx);
    Iv x0i(x0), x02=iv_sqr(x0i), x03=iv_mul(x02,x0i), x04=iv_sqr(x02);
    Iv f0=iv_div_pos(Iv(1),x0i), f1=iv_neg(iv_div_pos(Iv(1),x02)), f2=iv_div_pos(Iv(1),x03), f3=iv_neg(iv_div_pos(Iv(1),x04));
    Iv rem4=iv_mul(iv_div_pos(Iv(1),iv_mul(iv_sqr(iv_sqr(Ivx)),Ivx)), iv_sqr(iv_sqr(dx.range())));
    TM3_3D r; double re=0; fold_coeff(f0.lo,f0.hi,r.c0,re); r.rlo=-re; r.rhi=re;
    r=add3(r,scale3_iv(dx,f1)); r=add3(r,scale3_iv(dx2,f2)); r=add3(r,scale3_iv(dx3,f3));
    r.rlo=add_dn(r.rlo,rem4.lo); r.rhi=add_up(r.rhi,rem4.hi); return r;
}

struct TM3_5D {
    double c0, c1[5], c2[15], c3[35], rlo, rhi;
    TM3_5D() : c0(0), rlo(0), rhi(0) { std::memset(c1,0,sizeof(c1)); std::memset(c2,0,sizeof(c2)); std::memset(c3,0,sizeof(c3)); }
    inline double b1() const { double s=0; for(int i=0;i<5;++i) s=add_up(s,std::fabs(c1[i])); return s; }
    inline double b2() const { double s=0; for(int q=0;q<15;++q) s=add_up(s,std::fabs(c2[q])); return s; }
    inline double b3() const { double s=0; for(int c=0;c<35;++c) s=add_up(s,std::fabs(c3[c])); return s; }
    inline double rmag() const { return std::max(std::fabs(rlo), std::fabs(rhi)); }
};
static inline TM3_5D promote2to5(const TM3_2D& a) {
    TM3_5D r; r.c0=a.c0; r.rlo=a.rlo; r.rhi=a.rhi; r.c1[0]=a.c1[0]; r.c1[1]=a.c1[1];
    for(int q=0;q<3;++q) r.c2[M2_2to5[q]]=a.c2[q];
    for(int c=0;c<4;++c) r.c3[M3_2to5[c]]=a.c3[c];
    return r;
}
static inline TM3_5D promote3to5(const TM3_3D& a) {
    TM3_5D r; r.c0=a.c0; r.rlo=a.rlo; r.rhi=a.rhi;
    for(int i=0;i<3;++i) r.c1[i+2]=a.c1[i];
    for(int q=0;q<6;++q) r.c2[M2_3to5[q]]=a.c2[q];
    for(int c=0;c<10;++c) r.c3[M3_3to5[c]]=a.c3[c];
    return r;
}
static inline TM3_5D add5(const TM3_5D& a, const TM3_5D& b) {
    TM3_5D r;
    r.c0 = a.c0 + b.c0;
    for(int i=0;i<5;++i) r.c1[i] = a.c1[i] + b.c1[i];
    for(int q=0;q<15;++q) r.c2[q] = a.c2[q] + b.c2[q];
    for(int c=0;c<35;++c) r.c3[c] = a.c3[c] + b.c3[c];
    double mag = add_up(add_up(std::fabs(a.c0), std::fabs(b.c0)), add_up(add_up(a.b1(), b.b1()), add_up(add_up(a.b2(), b.b2()), add_up(a.b3(), b.b3()))));
    double re = add_up(mul_up(1.0e-14, mag), 1.0e-290);
    r.rlo=sub_dn(add_dn(a.rlo,b.rlo),re); r.rhi=add_up(add_up(a.rhi,b.rhi),re); return r;
}
static inline TM3_5D neg5(const TM3_5D& a) {
    TM3_5D r=a; r.c0=-a.c0; for(int i=0;i<5;++i)r.c1[i]=-a.c1[i]; for(int q=0;q<15;++q)r.c2[q]=-a.c2[q]; for(int c=0;c<35;++c)r.c3[c]=-a.c3[c];
    r.rlo=-a.rhi; r.rhi=-a.rlo; return r;
}
static inline TM3_5D scale5_iv(const TM3_5D& t, Iv s) {
    TM3_5D r; double re = 0.0;
    Iv p = iv_mul(Iv(t.c0), s); fold_coeff(p.lo, p.hi, r.c0, re);
    for(int i=0;i<5;++i){ p = iv_mul(Iv(t.c1[i]), s); fold_coeff(p.lo, p.hi, r.c1[i], re); }
    for(int q=0;q<15;++q){ p = iv_mul(Iv(t.c2[q]), s); fold_coeff(p.lo, p.hi, r.c2[q], re); }
    for(int c=0;c<35;++c){ p = iv_mul(Iv(t.c3[c]), s); fold_coeff(p.lo, p.hi, r.c3[c], re); }
    Iv rr = iv_mul(Iv(t.rlo, t.rhi), s);
    r.rlo = sub_dn(rr.lo, re); r.rhi = add_up(rr.hi, re); return r;
}
static inline TM3_5D mul_2d_3d(const TM3_2D& a, const TM3_3D& b) {
    TM3_5D r;
    r.c0 = a.c0 * b.c0;
    for(int i=0;i<2;++i) r.c1[i] = a.c1[i]*b.c0;
    for(int j=0;j<3;++j) r.c1[j+2] = a.c0*b.c1[j];
    for(int q=0;q<3;++q) r.c2[M2_2to5[q]] = a.c2[q]*b.c0;
    for(int q=0;q<6;++q) r.c2[M2_3to5[q]] = a.c0*b.c2[q];
    for(int i=0;i<2;++i) for(int j=0;j<3;++j) r.c2[Q5_IDX[i][j+2]] = a.c1[i]*b.c1[j];
    for(int c=0;c<4;++c) r.c3[M3_2to5[c]] = a.c3[c]*b.c0;
    for(int c=0;c<10;++c) r.c3[M3_3to5[c]] = a.c0*b.c3[c];
    for(int i=0;i<2;++i) for(int q=0;q<6;++q) r.c3[C5_IDX[i][Q3_I[q]+2][Q3_J[q]+2]] = a.c1[i]*b.c2[q];
    for(int q=0;q<3;++q) for(int j=0;j<3;++j) r.c3[C5_IDX[Q2_I[q]][Q2_J[q]][j+2]] = a.c2[q]*b.c1[j];
    double a1=a.b1(),a2=a.b2(),a3=a.b3(),b1=b.b1(),b2=b.b2(),b3=b.b3();
    double hi_ord=add_up(add_up(mul_up(a1,b3),mul_up(a3,b1)),add_up(mul_up(a2,b2),add_up(mul_up(a2,b3),add_up(mul_up(a3,b2),mul_up(a3,b3)))));
    double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),bt=add_up(std::fabs(b.c0),add_up(b1,add_up(b2,b3)));
    double re=add_up(mul_up(1.0e-13, mul_up(at, bt)), 1.0e-280);
    double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static inline TM3_5D mul_2d_5d(const TM3_2D& a, const TM3_5D& b) {
    TM3_5D r;
    r.c0 = a.c0 * b.c0;
    for(int i=0;i<5;++i) r.c1[i] = a.c0 * b.c1[i];
    for(int i=0;i<2;++i) r.c1[i] += a.c1[i] * b.c0;
    for(int q=0;q<15;++q) r.c2[q] = a.c0 * b.c2[q];
    for(int q=0;q<3;++q) r.c2[M2_2to5[q]] += a.c2[q] * b.c0;
    for(int i=0;i<2;++i) { double ai = a.c1[i]; for(int j=0;j<5;++j) r.c2[Q5_IDX[i][j]] += ai * b.c1[j]; }
    for(int c=0;c<35;++c) r.c3[c] = a.c0 * b.c3[c];
    for(int c=0;c<4;++c) r.c3[M3_2to5[c]] += a.c3[c] * b.c0;
    for(int i=0;i<2;++i) {
        const int* ciq = C5_IQ[i]; double ai = a.c1[i];
        for(int q=0;q<15;++q) r.c3[ciq[q]] += ai * b.c2[q];
    }
    for(int q=0;q<3;++q) {
        double aq = a.c2[q];
        for(int j=0;j<5;++j) r.c3[C5_Q2_I5[q][j]] += aq * b.c1[j];
    }
    double a1=a.b1(),a2=a.b2(),a3=a.b3(),b1=b.b1(),b2=b.b2(),b3=b.b3();
    double hi_ord=add_up(add_up(mul_up(a1,b3),mul_up(a3,b1)),add_up(mul_up(a2,b2),add_up(mul_up(a2,b3),add_up(mul_up(a3,b2),mul_up(a3,b3)))));
    double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),bt=add_up(std::fabs(b.c0),add_up(b1,add_up(b2,b3)));
    double re=add_up(mul_up(1.0e-13, mul_up(at, bt)), 1.0e-280);
    double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static inline TM3_5D mul_3d_5d(const TM3_3D& a, const TM3_5D& b) {
    TM3_5D r;
    r.c0 = a.c0 * b.c0;
    for(int i=0;i<5;++i) r.c1[i] = a.c0 * b.c1[i];
    for(int i=0;i<3;++i) r.c1[i+2] += a.c1[i] * b.c0;
    for(int q=0;q<15;++q) r.c2[q] = a.c0 * b.c2[q];
    for(int q=0;q<6;++q) r.c2[M2_3to5[q]] += a.c2[q] * b.c0;
    for(int i=0;i<3;++i) { double ai = a.c1[i]; for(int j=0;j<5;++j) r.c2[Q5_IDX[i+2][j]] += ai * b.c1[j]; }
    for(int c=0;c<35;++c) r.c3[c] = a.c0 * b.c3[c];
    for(int c=0;c<10;++c) r.c3[M3_3to5[c]] += a.c3[c] * b.c0;
    for(int i=0;i<3;++i) {
        const int* ciq = C5_IQ[i+2]; double ai = a.c1[i];
        for(int q=0;q<15;++q) r.c3[ciq[q]] += ai * b.c2[q];
    }
    for(int q=0;q<6;++q) {
        double aq = a.c2[q];
        for(int j=0;j<5;++j) r.c3[C5_Q3_I5[q][j]] += aq * b.c1[j];
    }
    double a1=a.b1(),a2=a.b2(),a3=a.b3(),b1=b.b1(),b2=b.b2(),b3=b.b3();
    double hi_ord=add_up(add_up(mul_up(a1,b3),mul_up(a3,b1)),add_up(mul_up(a2,b2),add_up(mul_up(a2,b3),add_up(mul_up(a3,b2),mul_up(a3,b3)))));
    double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),bt=add_up(std::fabs(b.c0),add_up(b1,add_up(b2,b3)));
    double re=add_up(mul_up(1.0e-13, mul_up(at, bt)), 1.0e-280);
    double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static inline TM3_5D mul5(const TM3_5D& a, const TM3_5D& b) {
    TM3_5D r;
    r.c0 = a.c0 * b.c0;
    for(int i=0;i<5;++i) r.c1[i] = a.c0*b.c1[i] + a.c1[i]*b.c0;
    for(int q=0;q<15;++q) r.c2[q] = a.c0*b.c2[q] + a.c2[q]*b.c0;
    for(int i=0;i<5;++i){ double ai=a.c1[i]; for(int j=0;j<5;++j) r.c2[Q5_IDX[i][j]] += ai*b.c1[j]; }
    for(int c=0;c<35;++c) r.c3[c] = a.c0*b.c3[c] + a.c3[c]*b.c0;
    for(int i=0;i<5;++i){
        const int* ciq=C5_IQ[i]; double ai=a.c1[i], bi=b.c1[i];
        for(int q=0;q<15;++q) r.c3[ciq[q]] += ai*b.c2[q] + a.c2[q]*bi;
    }
    double a1=a.b1(),a2=a.b2(),a3=a.b3(),b1=b.b1(),b2=b.b2(),b3=b.b3();
    double hi_ord=add_up(add_up(mul_up(a1,b3),mul_up(a3,b1)),add_up(mul_up(a2,b2),add_up(mul_up(a2,b3),add_up(mul_up(a3,b2),mul_up(a3,b3)))));
    double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),bt=add_up(std::fabs(b.c0),add_up(b1,add_up(b2,b3)));
    double re=add_up(mul_up(1.0e-13, mul_up(at, bt)), 1.0e-280);
    double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static inline TM3_5D sqr5(const TM3_5D& a) {
    TM3_5D r;
    r.c0 = a.c0 * a.c0;
    double two_c0 = 2.0 * a.c0;
    for(int i=0;i<5;++i) r.c1[i] = two_c0 * a.c1[i];
    for(int q=0;q<15;++q) r.c2[q] = two_c0 * a.c2[q];
    for(int i=0;i<5;++i){
        double ai = a.c1[i];
        r.c2[Q5_IDX[i][i]] += ai * ai;
        double two_ai = 2.0 * ai;
        for(int j=i+1;j<5;++j) r.c2[Q5_IDX[i][j]] += two_ai * a.c1[j];
    }
    for(int c=0;c<35;++c) r.c3[c] = two_c0 * a.c3[c];
    for(int i=0;i<5;++i){
        const int* ciq = C5_IQ[i]; double two_ai = 2.0 * a.c1[i];
        for(int q=0;q<15;++q) r.c3[ciq[q]] += two_ai * a.c2[q];
    }
    double a1=a.b1(), a2=a.b2(), a3=a.b3();
    double hi_ord = add_up(mul_up(2.0, mul_up(a1, a3)), add_up(mul_up(a2, a2), add_up(mul_up(2.0, mul_up(a2, a3)), mul_up(a3, a3))));
    double at = add_up(std::fabs(a.c0), add_up(a1, add_up(a2, a3)));
    double re = add_up(mul_up(1.0e-13, mul_up(at, at)), 1.0e-280);
    double rm = a.rmag();
    double rem = add_up(add_up(hi_ord, re), add_up(mul_up(2.0, mul_up(rm, at)), mul_up(rm, rm)));
    r.rlo = -rem; r.rhi = rem; return r;
}

struct TM3_6D {
    double c0, c1[6], c2[21], c3[56], rlo, rhi, p_l1_bound;
    TM3_6D() : c0(0), rlo(0), rhi(0), p_l1_bound(0) { std::memset(c1,0,sizeof(c1)); std::memset(c2,0,sizeof(c2)); std::memset(c3,0,sizeof(c3)); }
    inline void add_rad1d(const TM3_1D& g) {
        double re=0;
        fold_coeff(add_dn(c0,g.c0), add_up(c0,g.c0), c0, re);
        fold_coeff(add_dn(c1[5],g.c1), add_up(c1[5],g.c1), c1[5], re);
        fold_coeff(add_dn(c2[Q6_RR],g.c2), add_up(c2[Q6_RR],g.c2), c2[Q6_RR], re);
        fold_coeff(add_dn(c3[C6_RRR],g.c3), add_up(c3[C6_RRR],g.c3), c3[C6_RRR], re);
        double gt = add_up(std::fabs(g.c0), add_up(g.b1(), add_up(g.b2(), g.b3())));
        p_l1_bound = add_up(p_l1_bound, gt);
        rlo=sub_dn(add_dn(rlo,g.rlo),re); rhi=add_up(add_up(rhi,g.rhi),re);
    }
    inline void add_ang5_rad1(const TM3_5D& a, const TM3_1D& g) {
        c0 += a.c0 * g.c0;
        c1[5] += a.c0 * g.c1;
        c2[Q6_RR] += a.c0 * g.c2;
        c3[C6_RRR] += a.c0 * g.c3;
        for(int i=0;i<5;++i){
            c1[i] += a.c1[i]*g.c0;
            c2[Q6_I5_R[i]] += a.c1[i]*g.c1;
            c3[C6_I5_RR[i]] += a.c1[i]*g.c2;
        }
        for(int q=0;q<15;++q){
            c2[M2_5to6[q]] += a.c2[q]*g.c0;
            c3[C6_Q5_R[q]] += a.c2[q]*g.c1;
        }
        for(int c=0;c<35;++c) c3[M3_5to6[c]] += a.c3[c]*g.c0;
        double a1=a.b1(),a2=a.b2(),a3=a.b3(),g1=g.b1(),g2=g.b2(),g3=g.b3();
        double hi_ord=add_up(add_up(mul_up(a1,g3),mul_up(a3,g1)),add_up(mul_up(a2,g2),add_up(mul_up(a2,g3),add_up(mul_up(a3,g2),mul_up(a3,g3)))));
        double at=add_up(std::fabs(a.c0),add_up(a1,add_up(a2,a3))),gt=add_up(std::fabs(g.c0),add_up(g1,add_up(g2,g3)));
        double prod = mul_up(at, gt);
        p_l1_bound = add_up(p_l1_bound, prod);
        double re=add_up(mul_up(2.0e-13, add_up(prod, p_l1_bound)), 1.0e-280);
        double rem=add_up(add_up(hi_ord,re),add_up(mul_up(a.rmag(),gt),add_up(mul_up(at,g.rmag()),mul_up(a.rmag(),g.rmag()))));
        rlo=sub_dn(rlo,rem); rhi=add_up(rhi,rem);
    }
    inline double upper_bound() const {
        double u = add_up(c0, rhi);
        for (int i=0;i<6;++i) {
            double a=c2[Q6_IDX[i][i]], b=std::fabs(c1[i]);
            if (a < 0.0 && b < mul_dn(-2.0, a)) u = add_up(u, div_up(mul_up(b, b), mul_dn(-4.0, a)));
            else u = add_up(u, add_up(b, a));
        }
        for (int q=0;q<21;++q) if (Q6_I[q]!=Q6_J[q]) u = add_up(u, std::fabs(c2[q]));
        for (int c=0;c<56;++c) u = add_up(u, std::fabs(c3[c]));
        return u;
    }
    inline double lower_bound() const {
        double l = add_dn(c0, rlo);
        for (int i=0;i<6;++i) {
            double a=c2[Q6_IDX[i][i]], b=std::fabs(c1[i]);
            if (a > 0.0 && b < mul_dn(2.0, a)) l = sub_dn(l, div_up(mul_up(b, b), mul_dn(4.0, a)));
            else l = add_dn(l, sub_dn(a, b));
        }
        for (int q=0;q<21;++q) if (Q6_I[q]!=Q6_J[q]) l = sub_dn(l, std::fabs(c2[q]));
        for (int c=0;c<56;++c) l = sub_dn(l, std::fabs(c3[c]));
        return l;
    }
    inline void dim_scores(double sc[6]) const {
        for(int i=0;i<6;++i) sc[i]=std::fabs(c1[i]);
        for(int q=0;q<21;++q){
            double v=(Q6_I[q]==Q6_J[q])?std::max(0.0,c2[q]):std::fabs(c2[q]);
            sc[Q6_I[q]]=add_up(sc[Q6_I[q]],v); if(Q6_I[q]!=Q6_J[q]) sc[Q6_J[q]]=add_up(sc[Q6_J[q]],v);
        }
        for(int c=0;c<56;++c){
            double v=std::fabs(c3[c]);
            sc[C6_I[c]]=add_up(sc[C6_I[c]],v);
            if(C6_J[c]!=C6_I[c]) sc[C6_J[c]]=add_up(sc[C6_J[c]],v);
            if(C6_K[c]!=C6_J[c]) sc[C6_K[c]]=add_up(sc[C6_K[c]],v);
        }
    }
};

// ===========================================================================
// 5. Full 6D Factored I_h TM3 Evaluation (Finite & Compact Infinite Tail!)
// ===========================================================================
struct Box6 { double lo[6], hi[6]; };

static TM3_6D eval_P_tm3(const Box6& B, bool tau_mode) {
    double mid[6], hw[6];
    for (int d=0;d<6;++d) {
        mid[d] = 0.5*(B.lo[d] + B.hi[d]);
        double h1 = sub_up(B.hi[d], mid[d]), h2 = sub_up(mid[d], B.lo[d]);
        hw[d] = (h1 > h2) ? h1 : h2;
    }
    // u_hat = (a, b, 1) / sqrt(1 + a^2 + b^2):
    TM3_2D a=TM3_2D::var(mid[0],hw[0],0), b=TM3_2D::var(mid[1],hw[1],1);
    TM3_2D one2; one2.c0=1.0;
    TM3_2D ni = inv_sqrt2(add2(one2, add2(mul2(a,a), mul2(b,b))));
    TM3_2D uh[3] = { mul2(a,ni), mul2(b,ni), ni };

    // mu[k] = M6_IV[k] . u_hat (exact outward-rounded M6_IV!) and powers 1..DOD_MAX_ANG_P:
    TM3_2D muP[DOD_MAX_ANG_P + 1][6];
    for (int k=0; k<6; ++k) {
        TM3_2D acc;
        for (int c=0; c<3; ++c) {
            if (M6_IV[k][c].lo != 0.0 || M6_IV[k][c].hi != 0.0)
                acc = add2(acc, scale2_iv(uh[c], Iv(M6_IV[k][c])));
        }
        muP[1][k] = acc;
        for (int p=2; p<=DOD_MAX_ANG_P; ++p) muP[p][k] = mul2(muP[p-1][k], acc);
    }
    TM3_2D i6u2;
    for (int k=0; k<6; ++k) i6u2 = add2(i6u2, muP[6][k]);
#if DOD_MAX_ANG_P >= 10
    TM3_2D i10u2;
    for (int k=0; k<6; ++k) i10u2 = add2(i10u2, muP[10][k]);
#endif

    // R(t1, t2, t3) in TM3_3D:
    TM3_3D t1=TM3_3D::var(mid[2],hw[2],0), t2=TM3_3D::var(mid[3],hw[3],1), t3=TM3_3D::var(mid[4],hw[4],2);
    TM3_3D t1s=mul3(t1,t1), t2s=mul3(t2,t2), t3s=mul3(t3,t3), one3; one3.c0=1.0;
    TM3_3D iden = inv3(add3(one3, add3(t1s, add3(t2s, t3s))));
    TM3_3D t12=mul3(t1,t2), t13=mul3(t1,t3), t23=mul3(t2,t3);
    TM3_3D R[3][3] = {
        { mul3(sub3(add3(one3,t1s),add3(t2s,t3s)),iden), mul3(scale3_exact(sub3(t12,t3),2.0),iden), mul3(scale3_exact(add3(t13,t2),2.0),iden) },
        { mul3(scale3_exact(add3(t12,t3),2.0),iden), mul3(sub3(add3(one3,t2s),add3(t1s,t3s)),iden), mul3(scale3_exact(sub3(t23,t1),2.0),iden) },
        { mul3(scale3_exact(sub3(t13,t2),2.0),iden), mul3(scale3_exact(add3(t23,t1),2.0),iden), mul3(sub3(add3(one3,t3s),add3(t1s,t2s)),iden) }
    };

    // RM[j][r] = (R @ M6_IV[j])[r], M[i][j] = M6_IV[i] . RM[j], and powers M^1..DOD_MAX_ANG_P:
    TM3_3D RM[6][3];
    for (int j=0; j<6; ++j) {
        for (int r=0; r<3; ++r) {
            TM3_3D acc;
            for (int c=0; c<3; ++c) {
                if (M6_IV[j][c].lo != 0.0 || M6_IV[j][c].hi != 0.0)
                    acc = add3(acc, scale3_iv(R[r][c], Iv(M6_IV[j][c])));
            }
            RM[j][r] = acc;
        }
    }
    TM3_3D MP[DOD_MAX_ANG_P + 1][6][6];
    for (int i=0; i<6; ++i) {
        for (int j=0; j<6; ++j) {
            TM3_3D acc;
            for (int r=0; r<3; ++r) {
                if (M6_IV[i][r].lo != 0.0 || M6_IV[i][r].hi != 0.0)
                    acc = add3(acc, scale3_iv(RM[j][r], Iv(M6_IV[i][r])));
            }
            MP[1][i][j] = acc;
            for (int d=2; d<=DOD_MAX_ANG_P; ++d) MP[d][i][j] = mul3(MP[d-1][i][j], acc);
        }
    }

    TM3_5D mvP[DOD_MAX_ANG_P + 1][6];
    for (int j=0; j<6; ++j) {
        TM3_5D acc = neg5(add5(add5(mul_2d_3d(uh[0], RM[j][0]), mul_2d_3d(uh[1], RM[j][1])), mul_2d_3d(uh[2], RM[j][2])));
        mvP[1][j] = acc;
        mvP[2][j] = sqr5(acc);
        for (int q=3; q<=DOD_MAX_ANG_P; ++q) {
            if (q % 2 == 0) mvP[q][j] = sqr5(mvP[q/2][j]);
            else mvP[q][j] = mul5(mvP[q-1][j], acc);
        }
    }
    TM3_5D i6v;
    for (int j=0; j<6; ++j) i6v = add5(i6v, mvP[6][j]);
#if DOD_MAX_ANG_P >= 10
    TM3_5D i10v;
    for (int j=0; j<6; ++j) i10v = add5(i10v, mvP[10][j]);
#endif

    RadCtx rctx(mid[5], hw[5], tau_mode);
    TM3_6D P;
    P.add_rad1d(rctx.eval_poly(C_RAD, 0, MAX_KT));
    P.add_ang5_rad1(add5(promote2to5(i6u2), i6v), rctx.eval_poly(C_AI6, 0, MAX_KT));
    P.add_ang5_rad1(mul_2d_5d(i6u2, i6v), rctx.eval_poly(C_P66, 0, MAX_KT));
#if DOD_MAX_ANG_P >= 10
    P.add_ang5_rad1(add5(promote2to5(i10u2), i10v), rctx.eval_poly(C_BI10, 0, MAX_KT));
    P.add_ang5_rad1(add5(mul_2d_5d(i6u2, i10v), mul_2d_5d(i10u2, i6v)), rctx.eval_poly(C_P610, 0, MAX_KT));
    P.add_ang5_rad1(mul_2d_5d(i10u2, i10v), rctx.eval_poly(C_P1010, 0, MAX_KT));
#endif

    // Cache M_cache[p][d][j] = sum_{i=0..5} muP[p][i] * MP[d][i][j] (using fast mul_2d_3d!)
    bool has_M[10][11] = {};
    TM3_5D M_cache[10][11][6];
    auto get_M = [&](int p, int d, int j) -> const TM3_5D& {
        if (!has_M[p][d]) {
            for (int jj=0; jj<6; ++jj) {
                TM3_5D acc;
                for (int ii=0; ii<6; ++ii) acc = add5(acc, mul_2d_3d(muP[p][ii], MP[d][ii][jj]));
                M_cache[p][d][jj] = acc;
            }
            has_M[p][d] = true;
        }
        return M_cache[p][d][j];
    };

    auto compute_S = [&](int p, int q, int d) -> TM3_5D {
        if (p == 0 && q == 0) {
            TM3_3D acc; for(int i=0;i<6;++i) for(int j=0;j<6;++j) acc = add3(acc, MP[d][i][j]);
            return promote3to5(acc);
        }
        if (p == 0) {
            TM3_5D acc;
            for (int j=0; j<6; ++j) {
                TM3_3D col; for(int i=0;i<6;++i) col = add3(col, MP[d][i][j]);
                acc = add5(acc, mul_3d_5d(col, mvP[q][j]));
            }
            return acc;
        }
        if (q == 0) {
            TM3_5D acc;
            for (int i=0; i<6; ++i) {
                TM3_3D row; for(int j=0;j<6;++j) row = add3(row, MP[d][i][j]);
                acc = add5(acc, mul_2d_3d(muP[p][i], row));
            }
            return acc;
        }
        TM3_5D acc;
        for (int j=0; j<6; ++j) acc = add5(acc, mul5(get_M(p, d, j), mvP[q][j]));
        return acc;
    };

    for (int g=0; g<N_STEIN_GROUPS; ++g) {
        const SteinGroup& G = STEIN_GROUPS[g];
        TM3_5D S = compute_S(G.p, G.q, G.d);
        if (G.is_pair) S = add5(S, compute_S(G.q, G.p, G.d));
        P.add_ang5_rad1(S, rctx.eval_poly(G.c, G.min_kt, G.max_kt));
    }
    return P;
}

// ===========================================================================
// 6. Fast Midpoint-Screened Symmetric Affine+Rotational TM1 Overlap Witness for D
// ===========================================================================
struct TM1 {
    double c0, c1[6], rlo, rhi;
    TM1() : c0(0), rlo(0), rhi(0) { for(int i=0;i<6;++i) c1[i]=0; }
    static TM1 con(double v) { TM1 r; r.c0=v; return r; }
    static TM1 var(double m, double h, int idx) { TM1 r; r.c0=m; r.c1[idx]=h; return r; }
    inline double b1() const { double s=0; for(int i=0;i<6;++i) s=add_up(s,std::fabs(c1[i])); return s; }
    inline double rmag() const { return std::max(std::fabs(rlo), std::fabs(rhi)); }
    inline Iv range() const { double p=b1(); return Iv(sub_dn(add_dn(c0,rlo),p), add_up(add_up(c0,rhi),p)); }
    inline double upper() const { return add_up(add_up(c0,rhi), b1()); }
    inline double abs_upper() const {
        double p = b1();
        double hi = add_up(add_up(c0, rhi), p);
        double lo = sub_dn(add_dn(c0, rlo), p);
        return std::max(std::fabs(hi), std::fabs(lo));
    }
};
static TM1 tm1_add(const TM1& a, const TM1& b) {
    TM1 r; double re=0; fold_coeff(add_dn(a.c0,b.c0), add_up(a.c0,b.c0), r.c0, re);
    for(int i=0;i<6;++i) fold_coeff(add_dn(a.c1[i],b.c1[i]), add_up(a.c1[i],b.c1[i]), r.c1[i], re);
    r.rlo=sub_dn(add_dn(a.rlo,b.rlo),re); r.rhi=add_up(add_up(a.rhi,b.rhi),re); return r;
}
static TM1 tm1_sub(const TM1& a, const TM1& b) {
    TM1 nb=b; nb.c0=-b.c0; for(int i=0;i<6;++i)nb.c1[i]=-b.c1[i]; nb.rlo=-b.rhi; nb.rhi=-b.rlo; return tm1_add(a,nb);
}
static TM1 tm1_scale(const TM1& a, double s) {
    TM1 r; double re=0; fold_coeff(mul_dn(a.c0,s), mul_up(a.c0,s), r.c0, re);
    for(int i=0;i<6;++i) fold_coeff(mul_dn(a.c1[i],s), mul_up(a.c1[i],s), r.c1[i], re);
    Iv rr=iv_mul(Iv(a.rlo,a.rhi),Iv(s)); r.rlo=sub_dn(rr.lo,re); r.rhi=add_up(rr.hi,re); return r;
}
static TM1 tm1_scale_iv(const TM1& a, Iv s) {
    TM1 r; double re=0; Iv p=iv_mul(Iv(a.c0),s); fold_coeff(p.lo,p.hi,r.c0,re);
    for(int i=0;i<6;++i){ p=iv_mul(Iv(a.c1[i]),s); fold_coeff(p.lo,p.hi,r.c1[i],re); }
    Iv rr=iv_mul(Iv(a.rlo,a.rhi),s); r.rlo=sub_dn(rr.lo,re); r.rhi=add_up(rr.hi,re); return r;
}
static TM1 tm1_mul(const TM1& a, const TM1& b) {
    TM1 r; double re=0; fold_coeff(mul_dn(a.c0,b.c0), mul_up(a.c0,b.c0), r.c0, re);
    for(int i=0;i<6;++i) fold_coeff(add_dn(mul_dn(a.c0,b.c1[i]),mul_dn(a.c1[i],b.c0)), add_up(mul_up(a.c0,b.c1[i]),mul_up(a.c1[i],b.c0)), r.c1[i], re);
    double a1=a.b1(),b1=b.b1(),at=add_up(std::fabs(a.c0),a1),bt=add_up(std::fabs(b.c0),b1);
    double rem=add_up(add_up(mul_up(a1,b1),re), add_up(mul_up(a.rmag(),bt),add_up(mul_up(at,b.rmag()),mul_up(a.rmag(),b.rmag()))));
    r.rlo=-rem; r.rhi=rem; return r;
}
static TM1 tm1_inv(const TM1& x) {
    Iv Ivx=x.range(); double x0=x.c0; TM1 dx=x; dx.c0=0;
    Iv f0=iv_div_pos(Iv(1),Iv(x0)), f1=iv_neg(iv_div_pos(Iv(1),iv_sqr(Iv(x0))));
    Iv rem2=iv_mul(iv_div_pos(Iv(1),iv_mul(iv_sqr(Ivx),Ivx)), iv_sqr(dx.range()));
    TM1 r; double re=0; fold_coeff(f0.lo,f0.hi,r.c0,re);
    for(int i=0;i<6;++i){ Iv p=iv_mul(Iv(dx.c1[i]),f1); fold_coeff(p.lo,p.hi,r.c1[i],re); }
    Iv rr=iv_mul(Iv(dx.rlo,dx.rhi),f1); r.rlo=add_dn(sub_dn(rr.lo,re),rem2.lo); r.rhi=add_up(add_up(rr.hi,re),rem2.hi); return r;
}
static TM1 tm1_inv_sqrt(const TM1& x) {
    Iv Ivx=x.range(); double x0=x.c0; TM1 dx=x; dx.c0=0;
    Iv s0=iv_sqrt(Iv(x0)), f0=iv_div_pos(Iv(1),s0), f1=iv_neg(iv_div_pos(Iv(0.5),iv_mul(Iv(x0),s0)));
    Iv rem2=iv_mul(iv_div_pos(Iv(0.375),iv_mul(iv_sqr(Ivx),iv_sqrt(Ivx))), iv_sqr(dx.range()));
    TM1 r; double re=0; fold_coeff(f0.lo,f0.hi,r.c0,re);
    for(int i=0;i<6;++i){ Iv p=iv_mul(Iv(dx.c1[i]),f1); fold_coeff(p.lo,p.hi,r.c1[i],re); }
    Iv rr=iv_mul(Iv(dx.rlo,dx.rhi),f1); r.rlo=add_dn(sub_dn(rr.lo,re),rem2.lo); r.rhi=add_up(add_up(rr.hi,re),rem2.hi); return r;
}

static double M6_MID[6][3];
static void init_m6_mid() {
    for (int k=0; k<6; ++k) for (int c=0; c<3; ++c) M6_MID[k][c] = 0.5 * (M6_IV[k][c].lo + M6_IV[k][c].hi);
}

// Heuristic midpoint witness finder for Dodecahedron D = {y : |M6_MID[k] . y| <= 1}
// Strictly heuristic seed ONLY; 100% soundness is proved by the subsequent FE_UPWARD TM1 check!
static void find_dod_midpoint_witness(const double xm[3], const double Rm[3][3], double ym[3], double& best_s) {
    double r2 = xm[0]*xm[0] + xm[1]*xm[1] + xm[2]*xm[2];
    double r_out_lim = 2.52 * (1.0 + DOD_EPS_CERT_HI);
    if (r2 >= r_out_lim * r_out_lim) { best_s = 10.0; ym[0]=ym[1]=ym[2]=0; return; }

    // 24 half-space constraints: +-m_k . y <= s and +- (R m_k) . (y - x) <= s
    double A[24][3], B[24];
    for (int k = 0; k < 6; ++k) {
        A[2*k][0]   =  M6_MID[k][0]; A[2*k][1]   =  M6_MID[k][1]; A[2*k][2]   =  M6_MID[k][2]; B[2*k]   = 0.0;
        A[2*k+1][0] = -M6_MID[k][0]; A[2*k+1][1] = -M6_MID[k][1]; A[2*k+1][2] = -M6_MID[k][2]; B[2*k+1] = 0.0;
        double rm0 = Rm[0][0]*M6_MID[k][0] + Rm[0][1]*M6_MID[k][1] + Rm[0][2]*M6_MID[k][2];
        double rm1 = Rm[1][0]*M6_MID[k][0] + Rm[1][1]*M6_MID[k][1] + Rm[1][2]*M6_MID[k][2];
        double rm2 = Rm[2][0]*M6_MID[k][0] + Rm[2][1]*M6_MID[k][1] + Rm[2][2]*M6_MID[k][2];
        double bx = rm0*xm[0] + rm1*xm[1] + rm2*xm[2];
        A[12+2*k][0]   =  rm0; A[12+2*k][1]   =  rm1; A[12+2*k][2]   =  rm2; B[12+2*k]   =  bx;
        A[12+2*k+1][0] = -rm0; A[12+2*k+1][1] = -rm1; A[12+2*k+1][2] = -rm2; B[12+2*k+1] = -bx;
    }
    auto eval_max = [&](const double y[3]) {
        double mx = -1e300;
        for (int k = 0; k < 24; ++k) {
            double v = A[k][0]*y[0] + A[k][1]*y[1] + A[k][2]*y[2] - B[k];
            if (v > mx) mx = v;
        }
        return mx;
    };

    ym[0] = 0.5*xm[0]; ym[1] = 0.5*xm[1]; ym[2] = 0.5*xm[2];
    best_s = eval_max(ym);
    double lim_fast = 1.0 + DOD_EPS_CERT_LO;
    if (best_s < lim_fast - 0.08) return;

    double seeds[3][3] = {
        {0.5*xm[0], 0.5*xm[1], 0.5*xm[2]},
        {0.75*xm[0], 0.75*xm[1], 0.75*xm[2]},
        {0.25*xm[0], 0.25*xm[1], 0.25*xm[2]}
    };
    double y[3] = {ym[0], ym[1], ym[2]};
    for (int si = 1; si < 3; ++si) {
        double sv = eval_max(seeds[si]);
        if (sv < best_s) { best_s = sv; ym[0]=y[0]=seeds[si][0]; ym[1]=y[1]=seeds[si][1]; ym[2]=y[2]=seeds[si][2]; }
    }

    const double betas[4] = {15.0, 100.0, 800.0, 6000.0};
    for (int bi = 0; bi < 4; ++bi) {
        double beta = betas[bi];
        for (int it = 0; it < 7; ++it) {
            double vals[24], mx = -1e300;
            for (int k = 0; k < 24; ++k) {
                vals[k] = A[k][0]*y[0] + A[k][1]*y[1] + A[k][2]*y[2] - B[k];
                if (vals[k] > mx) mx = vals[k];
            }
            if (mx < best_s) { best_s = mx; ym[0]=y[0]; ym[1]=y[1]; ym[2]=y[2]; }
            double w[24], wsum = 0.0;
            for (int k = 0; k < 24; ++k) {
                double e = beta * (vals[k] - mx);
                w[k] = (e > -50.0) ? std::exp(e) : 0.0;
                wsum += w[k];
            }
            double g[3] = {0,0,0}, lam = 0.5;
            double H[3][3] = {{lam,0,0},{0,lam,0},{0,0,lam}};
            for (int k = 0; k < 24; ++k) {
                double pk = w[k] / wsum;
                g[0] += pk*A[k][0]; g[1] += pk*A[k][1]; g[2] += pk*A[k][2];
            }
            for (int k = 0; k < 24; ++k) {
                double pk = w[k] / wsum;
                if (pk <= 0.0) continue;
                double e0=A[k][0]-g[0], e1=A[k][1]-g[1], e2=A[k][2]-g[2], bp=beta*pk;
                H[0][0]+=bp*e0*e0; H[0][1]+=bp*e0*e1; H[0][2]+=bp*e0*e2;
                H[1][1]+=bp*e1*e1; H[1][2]+=bp*e1*e2; H[2][2]+=bp*e2*e2;
            }
            H[1][0]=H[0][1]; H[2][0]=H[0][2]; H[2][1]=H[1][2];
            double det = H[0][0]*(H[1][1]*H[2][2]-H[1][2]*H[2][1])
                       - H[0][1]*(H[1][0]*H[2][2]-H[1][2]*H[2][0])
                       + H[0][2]*(H[1][0]*H[2][1]-H[1][1]*H[2][0]);
            if (std::fabs(det) < 1e-18) break;
            double invd = 1.0 / det;
            double dy[3] = {
                -invd*((H[1][1]*H[2][2]-H[1][2]*H[2][1])*g[0] + (H[0][2]*H[2][1]-H[0][1]*H[2][2])*g[1] + (H[0][1]*H[1][2]-H[0][2]*H[1][1])*g[2]),
                -invd*((H[1][2]*H[2][0]-H[1][0]*H[2][2])*g[0] + (H[0][0]*H[2][2]-H[0][2]*H[2][0])*g[1] + (H[0][2]*H[1][0]-H[0][0]*H[1][2])*g[2]),
                -invd*((H[1][0]*H[2][1]-H[1][1]*H[2][0])*g[0] + (H[0][1]*H[2][0]-H[0][0]*H[2][1])*g[1] + (H[0][0]*H[1][1]-H[0][1]*H[1][0])*g[2])
            };
            double step = 1.0, cur_f = mx; bool moved = false;
            for (int ls = 0; ls < 14; ++ls) {
                double ny[3] = {y[0]+step*dy[0], y[1]+step*dy[1], y[2]+step*dy[2]};
                double nf = eval_max(ny);
                if (nf < cur_f - 1e-14) { y[0]=ny[0]; y[1]=ny[1]; y[2]=ny[2]; moved=true; if(nf<best_s){best_s=nf; ym[0]=ny[0];ym[1]=ny[1];ym[2]=ny[2];} break; }
                step *= 0.5;
            }
            if (!moved || dy[0]*dy[0]+dy[1]*dy[1]+dy[2]*dy[2] < 1e-16) break;
        }
    }
    y[0]=ym[0]; y[1]=ym[1]; y[2]=ym[2];
    double alpha_sg = 0.06;
    for (int it = 0; it < 16; ++it) {
        int bk = 0; double mx = -1e300;
        for (int k = 0; k < 24; ++k) {
            double v = A[k][0]*y[0] + A[k][1]*y[1] + A[k][2]*y[2] - B[k];
            if (v > mx) { mx = v; bk = k; }
        }
        if (mx < best_s) { best_s = mx; ym[0]=y[0]; ym[1]=y[1]; ym[2]=y[2]; }
        y[0] -= alpha_sg * A[bk][0]; y[1] -= alpha_sg * A[bk][1]; y[2] -= alpha_sg * A[bk][2];
        alpha_sg *= 0.85;
    }
}

static bool box_wholly_inside_overlap(const Box6& B, int& ov_split_dim, bool& mid_overlaps) {
    ov_split_dim = -1; mid_overlaps = false;
    double mid[6], hw[6];
    for (int d=0;d<6;++d) { mid[d]=0.5*(B.lo[d]+B.hi[d]); hw[d]=std::max(sub_up(B.hi[d],mid[d]), sub_up(mid[d],B.lo[d])); }
    double a_m=mid[0], b_m=mid[1], t1m=mid[2], t2m=mid[3], t3m=mid[4], r_m=mid[5];
    double invn = 1.0/std::sqrt(1.0 + a_m*a_m + b_m*b_m);
    double xm[3] = { r_m*a_m*invn, r_m*b_m*invn, r_m*invn };
    double den = 1.0 + t1m*t1m + t2m*t2m + t3m*t3m;
    double Rm[3][3] = {
        {(1+t1m*t1m-t2m*t2m-t3m*t3m)/den, 2*(t1m*t2m-t3m)/den, 2*(t1m*t3m+t2m)/den},
        {2*(t1m*t2m+t3m)/den, (1-t1m*t1m+t2m*t2m-t3m*t3m)/den, 2*(t2m*t3m-t1m)/den},
        {2*(t1m*t3m-t2m)/den, 2*(t2m*t3m+t1m)/den, (1-t1m*t1m-t2m*t2m+t3m*t3m)/den}
    };
    double ym[3], best_s = 10.0;
    find_dod_midpoint_witness(xm, Rm, ym, best_s);
    double lim = add_dn(1.0, DOD_EPS_CERT_LO);
    if (best_s >= lim) return false;
    mid_overlaps = true;

    double zm[3];
    for(int j=0;j<3;++j) zm[j]=Rm[0][j]*(ym[0]-xm[0])+Rm[1][j]*(ym[1]-xm[1])+Rm[2][j]*(ym[2]-xm[2]);
    TM1 a=TM1::var(mid[0],hw[0],0), b=TM1::var(mid[1],hw[1],1), r=TM1::var(mid[5],hw[5],5);
    TM1 ni=tm1_inv_sqrt(tm1_add(TM1::con(1), tm1_add(tm1_mul(a,a), tm1_mul(b,b))));
    TM1 x[3]={tm1_mul(r,tm1_mul(a,ni)), tm1_mul(r,tm1_mul(b,ni)), tm1_mul(r,ni)};
    TM1 t1=TM1::var(mid[2],hw[2],2), t2=TM1::var(mid[3],hw[3],3), t3=TM1::var(mid[4],hw[4],4);
    TM1 t1s=tm1_mul(t1,t1), t2s=tm1_mul(t2,t2), t3s=tm1_mul(t3,t3);
    TM1 iden=tm1_inv(tm1_add(TM1::con(1), tm1_add(t1s, tm1_add(t2s, t3s))));
    TM1 t12=tm1_mul(t1,t2), t13=tm1_mul(t1,t3), t23=tm1_mul(t2,t3);
    TM1 R[3][3]={
        {tm1_mul(tm1_sub(tm1_add(TM1::con(1),t1s),tm1_add(t2s,t3s)),iden), tm1_mul(tm1_scale(tm1_sub(t12,t3),2.0),iden), tm1_mul(tm1_scale(tm1_add(t13,t2),2.0),iden)},
        {tm1_mul(tm1_scale(tm1_add(t12,t3),2.0),iden), tm1_mul(tm1_sub(tm1_add(TM1::con(1),t2s),tm1_add(t1s,t3s)),iden), tm1_mul(tm1_scale(tm1_sub(t23,t1),2.0),iden)},
        {tm1_mul(tm1_scale(tm1_sub(t13,t2),2.0),iden), tm1_mul(tm1_scale(tm1_add(t23,t1),2.0),iden), tm1_mul(tm1_sub(tm1_add(TM1::con(1),t3s),tm1_add(t1s,t2s)),iden)}
    };
    TM1 y[3], ymx[3];
    for(int i=0;i<3;++i){
        TM1 dx=tm1_sub(x[i],TM1::con(xm[i]));
        TM1 dRz=tm1_add(tm1_scale(tm1_sub(R[i][0],TM1::con(Rm[i][0])),zm[0]),
                tm1_add(tm1_scale(tm1_sub(R[i][1],TM1::con(Rm[i][1])),zm[1]), tm1_scale(tm1_sub(R[i][2],TM1::con(Rm[i][2])),zm[2])));
        y[i]=tm1_add(TM1::con(ym[i]), tm1_scale(tm1_add(dx,dRz),0.5));
        ymx[i]=tm1_sub(y[i],x[i]);
    }
    auto pick_dim = [&](const TM1& acc) {
        int bd = 0; double bv = -1.0;
        if (acc.rmag() > 0.5 * acc.b1()) {
            for (int d=0; d<6; ++d) { double v = hw[d]*(d==5?1.0:(d>=2?2.0:1.2)); if (v > bv) { bv=v; bd=d; } }
        } else {
            for (int d=0; d<6; ++d) { double v = std::fabs(acc.c1[d]); if (v > bv) { bv=v; bd=d; } }
        }
        ov_split_dim = bd;
    };
    // 100% SOUND FE_UPWARD check: |M6_IV[k] . y(B)| < lim for all k = 0..5!
    for (int k=0; k<6; ++k) {
        TM1 acc;
        for (int c=0; c<3; ++c) {
            if (M6_IV[k][c].lo != 0.0 || M6_IV[k][c].hi != 0.0)
                acc = tm1_add(acc, tm1_scale_iv(y[c], Iv(M6_IV[k][c])));
        }
        if (!(acc.abs_upper() < lim)) { pick_dim(acc); return false; }
    }
    // 100% SOUND FE_UPWARD check: |M6_IV[k] . (R^T (y - x))| < lim for all k = 0..5!
    TM1 w[3];
    for(int j=0;j<3;++j) w[j]=tm1_add(tm1_mul(R[0][j],ymx[0]), tm1_add(tm1_mul(R[1][j],ymx[1]), tm1_mul(R[2][j],ymx[2])));
    for (int k=0; k<6; ++k) {
        TM1 acc;
        for (int c=0; c<3; ++c) {
            if (M6_IV[k][c].lo != 0.0 || M6_IV[k][c].hi != 0.0)
                acc = tm1_add(acc, tm1_scale_iv(w[c], Iv(M6_IV[k][c])));
        }
        if (!(acc.abs_upper() < lim)) { pick_dim(acc); return false; }
    }
    return true;
}

// ===========================================================================
// 7. Point Evaluator & 2,000-Point Startup Soundness Audit (Finite + TAIL_TAU!)
// ===========================================================================
static double eval_P_point(double a, double b, double t1, double t2, double t3, double x5, bool tau_mode) {
    double invn = 1.0/std::sqrt(1.0 + a*a + b*b);
    double uh[3]={a*invn, b*invn, invn};
    double den=1.0+t1*t1+t2*t2+t3*t3;
    double R[3][3]={
        {(1+t1*t1-t2*t2-t3*t3)/den, 2*(t1*t2-t3)/den, 2*(t1*t3+t2)/den},
        {2*(t1*t2+t3)/den, (1-t1*t1+t2*t2-t3*t3)/den, 2*(t2*t3-t1)/den},
        {2*(t1*t3-t2)/den, 2*(t2*t3+t1)/den, (1-t1*t1-t2*t2+t3*t3)/den}
    };
    double vh[3]; for(int j=0;j<3;++j) vh[j]=-(uh[0]*R[0][j]+uh[1]*R[1][j]+uh[2]*R[2][j]);
    double mu[6], mv[6], M[6][6];
    for(int k=0;k<6;++k){
        mu[k]=M6_MID[k][0]*uh[0]+M6_MID[k][1]*uh[1]+M6_MID[k][2]*uh[2];
        mv[k]=M6_MID[k][0]*vh[0]+M6_MID[k][1]*vh[1]+M6_MID[k][2]*vh[2];
    }
    for(int i=0;i<6;++i) for(int j=0;j<6;++j){
        double rm0=R[0][0]*M6_MID[j][0]+R[0][1]*M6_MID[j][1]+R[0][2]*M6_MID[j][2];
        double rm1=R[1][0]*M6_MID[j][0]+R[1][1]*M6_MID[j][1]+R[1][2]*M6_MID[j][2];
        double rm2=R[2][0]*M6_MID[j][0]+R[2][1]*M6_MID[j][1]+R[2][2]*M6_MID[j][2];
        M[i][j]=M6_MID[i][0]*rm0+M6_MID[i][1]*rm1+M6_MID[i][2]*rm2;
    }
    double i6u=0,i6v=0,i10u=0,i10v=0;
    for(int k=0;k<6;++k){
        double u2=mu[k]*mu[k], v2=mv[k]*mv[k];
        double u6=u2*u2*u2, v6=v2*v2*v2;
        i6u+=u6; i6v+=v6; i10u+=u6*u2*u2; i10v+=v6*v2*v2;
    }
    auto rad = [&](const CertIv* C, int mn, int mx) {
        double acc = 0.0;
        for (int k=mn; k<=mx; ++k) {
            if (C[k].lo==0.0 && C[k].hi==0.0) continue;
            int m = tau_mode ? (2*MAX_KT - 2*k) : (2*k);
            acc += 0.5*(C[k].lo+C[k].hi) * std::pow(DOD_SA_SQ, k) * std::pow(x5, m);
        }
        return acc;
    };
    double ps = rad(C_RAD,0,MAX_KT) + (i6u+i6v)*rad(C_AI6,0,MAX_KT) + (i10u+i10v)*rad(C_BI10,0,MAX_KT)
              + (i6u*i6v)*rad(C_P66,0,MAX_KT) + (i6u*i10v+i10u*i6v)*rad(C_P610,0,MAX_KT) + (i10u*i10v)*rad(C_P1010,0,MAX_KT);
    for (int g=0; g<N_STEIN_GROUPS; ++g) {
        const SteinGroup& G = STEIN_GROUPS[g];
        double S1=0, S2=0;
        for(int i=0;i<6;++i) for(int j=0;j<6;++j){
            double md = std::pow(M[i][j], G.d);
            S1 += std::pow(mu[i], G.p) * std::pow(mv[j], G.q) * md;
            if (G.is_pair) S2 += std::pow(mu[i], G.q) * std::pow(mv[j], G.p) * md;
        }
        ps += (S1 + S2) * rad(G.c, G.min_kt, G.max_kt);
    }
    return ps;
}

static bool run_soundness_audit_all() {
    std::srand(20261212);
    auto urand = [](double lo, double hi) { return lo + (hi - lo) * ((double)std::rand() / RAND_MAX); };
    int tested_fin = 0, tested_tau = 0;
    for (int b=0; b<40; ++b) {
        bool tm = (b >= 20);
        double w = (b % 2 == 0) ? 0.015 : 0.035;
        Box6 B;
        B.lo[0]=urand(0.0, A_MAX_HI - w); B.hi[0]=B.lo[0]+w;
        double bmax = std::max(0.02, INV_PHI_IV.lo - PHI_IV.hi * B.hi[0]);
        B.lo[1]=urand(0.0, std::max(0.0, bmax - w)); B.hi[1]=std::min(B_MAX_HI, B.lo[1]+w);
        for(int d=2;d<5;++d){ B.lo[d]=urand(-T_I_HI, T_I_HI - w); B.hi[d]=B.lo[d]+w; }
        if (!tm) {
            double r0 = (b < 7) ? urand(2.01, 2.55) : ((b < 14) ? urand(2.55, 3.80) : urand(3.80, 5.50));
            B.lo[5] = r0; B.hi[5] = r0 + w;
        } else {
            B.lo[5] = (b < 26) ? 0.0 : urand(0.0, 0.25);
            B.hi[5] = B.lo[5] + 0.015;
        }
        TM3_6D P = eval_P_tm3(B, tm);
        double lb = P.lower_bound(), ub = P.upper_bound();
        for (int p=0; p<50; ++p) {
            double pt[6]; for(int d=0;d<6;++d) pt[d]=urand(B.lo[d], B.hi[d]);
            double val = eval_P_point(pt[0],pt[1],pt[2],pt[3],pt[4],pt[5], tm);
            double tol = 1e-9 * std::max(1.0, std::fabs(val));
            if (val < lb - tol || val > ub + tol) {
                printf("AUDIT FAIL (box=%d tau=%d): val=%.12e outside [%.12e, %.12e]!\n", b, (int)tm, val, lb, ub);
                return false;
            }
            if (tm) tested_tau++; else tested_fin++;
        }
    }
    for (int i = 1; i <= 100; ++i) {
        double a = 0.01 * i * i;
        double d = sqrt_dn(a), u = sqrt_up(a);
        if (!(d >= 0.0 && d <= u && mul_up(d, d) <= a && a <= mul_dn(u, u))) {
            printf("AUDIT FAIL (sqrt): a=%.12e d=%.12e u=%.12e!\n", a, d, u);
            return false;
        }
    }
    printf("SOUNDNESS AUDIT PASS (%d finite + %d TAIL_TAU = %d randomized 6D points across C_{Ih} x V_I verified inside [lb, ub]!)\n",
           tested_fin, tested_tau, tested_fin + tested_tau);
    std::fflush(stdout);
    return true;
}

// ===========================================================================
// 8. Branch-and-Bound Driver (Exact 7,200x C_{Ih} x V_I Fundamental Domain!)
// ===========================================================================
static std::atomic<long long> g_nodes{0}, g_dom{0}, g_ov{0}, g_neg{0}, g_skip{0}, g_uncert{0};
static std::atomic<int> g_reached_depth{0};
static int g_max_depth = 56;
static long long g_max_nodes = 0;
static bool g_tau_mode = false;

static inline bool box_outside_fundamental_domain(const Box6& B) {
    // (1) Exact Coxeter chamber C_{Ih}: a >= 0, b >= 0, PHI * a + b <= INV_PHI!
    if (add_dn(mul_dn(PHI_IV.lo, B.lo[0]), B.lo[1]) > INV_PHI_IV.hi) return true;
    // (2) Exact 600-cell Voronoi cell V_I: |M6_IV[k] . t| <= TAN_PI10_IV for all k = 0..5!
    Iv t0(B.lo[2], B.hi[2]), t1(B.lo[3], B.hi[3]), t2(B.lo[4], B.hi[4]);
    for (int k=0; k<6; ++k) {
        Iv dot = iv_add(iv_add(iv_mul(Iv(M6_IV[k][0]), t0), iv_mul(Iv(M6_IV[k][1]), t1)), iv_mul(Iv(M6_IV[k][2]), t2));
        if (dot.lo > TAN_PI10_IV.hi || dot.hi < -TAN_PI10_IV.hi) return true;
    }
    return false;
}

static void certify_box(const Box6& B, int depth) {
    if (g_uncert.load(std::memory_order_relaxed) >= 8) return;
    if (g_max_nodes > 0 && g_nodes.load(std::memory_order_relaxed) >= g_max_nodes) return;
    if (box_outside_fundamental_domain(B)) {
        g_dom.fetch_add(1, std::memory_order_relaxed); return;
    }
    g_nodes.fetch_add(1, std::memory_order_relaxed);
    int prev_d = g_reached_depth.load(std::memory_order_relaxed);
    while (depth > prev_d && !g_reached_depth.compare_exchange_weak(prev_d, depth, std::memory_order_relaxed)) {}

    int ov_split_dim = -1;
    bool mid_overlaps = false;
    // Contact shell max radius is 2 * gamma * (1 + eps) < 2.52 * (1 + eps_hi):
    if (!g_tau_mode && B.lo[5] < mul_up(2.52, add_up(1.0, DOD_EPS_CERT_HI))) {
        if (box_wholly_inside_overlap(B, ov_split_dim, mid_overlaps)) { g_ov.fetch_add(1, std::memory_order_relaxed); return; }
        if (mid_overlaps && ov_split_dim >= 0 && depth < g_max_depth) {
            double m0=0.5*(B.lo[0]+B.hi[0]), m1=0.5*(B.lo[1]+B.hi[1]), m2=0.5*(B.lo[2]+B.hi[2]),
                   m3=0.5*(B.lo[3]+B.hi[3]), m4=0.5*(B.lo[4]+B.hi[4]), m5=0.5*(B.lo[5]+B.hi[5]);
            if (eval_P_point(m0, m1, m2, m3, m4, m5, false) > -1e-6) {
                g_skip.fetch_add(1, std::memory_order_relaxed);
                double m = 0.5*(B.lo[ov_split_dim] + B.hi[ov_split_dim]);
                Box6 L = B, R = B; L.hi[ov_split_dim] = m; R.lo[ov_split_dim] = m;
                certify_box(L, depth + 1);
                certify_box(R, depth + 1);
                return;
            }
        }
    }

    TM3_6D P = eval_P_tm3(B, g_tau_mode);
    double ub = P.upper_bound();
    if (ub < 0.0) { g_neg.fetch_add(1, std::memory_order_relaxed); return; }

    if (depth >= 24 && P.c0 > 0.0 && !mid_overlaps) {
        double mid[6]; for(int d=0;d<6;++d) mid[d]=0.5*(B.lo[d]+B.hi[d]);
        double pv = eval_P_point(mid[0], mid[1], mid[2], mid[3], mid[4], mid[5], g_tau_mode);
        if (pv > 0.0) {
            g_uncert.fetch_add(1, std::memory_order_relaxed);
            if (g_uncert.load() <= 8) {
                printf("  GENUINE_POS depth=%d P(mid)=%+.4e d5=%.6f a=%.5f b=%.5f t=[%.5f,%.5f,%.5f]\n",
                       depth, pv, mid[5], mid[0], mid[1], mid[2], mid[3], mid[4]);
                std::fflush(stdout);
            }
            return;
        }
    }

    if (depth >= g_max_depth) {
        g_uncert.fetch_add(1, std::memory_order_relaxed);
        if (g_uncert.load() <= 5) {
            printf("  UNCERT depth=%d ub=%+.3e d5=[%.5f,%.5f] a=[%.4f,%.4f] b=[%.4f,%.4f] t=[%.4f,%.4f,%.4f]\n",
                   depth, ub, B.lo[5], B.hi[5], B.lo[0], B.hi[0], B.lo[1], B.hi[1],
                   0.5*(B.lo[2]+B.hi[2]), 0.5*(B.lo[3]+B.hi[3]), 0.5*(B.lo[4]+B.hi[4]));
            std::fflush(stdout);
        }
        return;
    }

    int best_d = 0;
    if (mid_overlaps && ov_split_dim >= 0 && P.c0 > 0.0) {
        best_d = ov_split_dim;
    } else {
        double sc[6]; P.dim_scores(sc);
        double rmag = std::max(std::fabs(P.rlo), std::fabs(P.rhi)), p_spread = 0.0;
        double max_w = 0.0, min_w = 1e30;
        int widest_d = 0;
        for(int d=0;d<6;++d) {
            p_spread = add_up(p_spread, sc[d]);
            double w = B.hi[d] - B.lo[d];
            if (w < min_w) min_w = w;
            double ww = w * (d==5 ? 1.2 : 1.0);
            if (ww > max_w) { max_w = ww; widest_d = d; }
        }
        if (rmag > 0.20 * p_spread || max_w > 12.0 * min_w) {
            best_d = widest_d;
        } else {
            double best_v = -1.0;
            for(int d=0;d<6;++d) if(sc[d]>best_v){best_v=sc[d]; best_d=d;}
        }
    }
    double m = 0.5*(B.lo[best_d] + B.hi[best_d]);
    Box6 L = B, R = B; L.hi[best_d] = m; R.lo[best_d] = m;
    certify_box(L, depth + 1);
    certify_box(R, depth + 1);
}

static void verify_fail(const char* where, const char* msg) {
    std::fprintf(stderr, "VERIFICATION FAILURE [%s]: %s\n", where, msg);
    std::fflush(stderr);
    std::_Exit(1);
}

static void require_fe_upward(const char* where) {
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        verify_fail(where, "failed to activate hardware FE_UPWARD rounding mode");
    }
    volatile double one = 1.0, three = 3.0, tiny = 1e-17;
    double d_dn = div_dn(one, three), d_up = div_up(one, three);
    double a_dn = add_dn(one, tiny), a_up = add_up(one, tiny);
    if (!(d_dn < d_up && a_dn == 1.0 && a_up > 1.0)) {
        verify_fail(where, "hardware FE_UPWARD directed-rounding self-test failed");
    }
}

static double parse_dn(const char* s) {
    int prev = std::fegetround();
    if (std::fesetround(FE_DOWNWARD) != 0 || std::fegetround() != FE_DOWNWARD) {
        verify_fail("parse_dn", "failed to activate FE_DOWNWARD");
    }
    char* endp = nullptr;
    double v = std::strtod(s, &endp);
    if (std::fesetround(prev) != 0 || std::fegetround() != prev) {
        verify_fail("parse_dn", "failed to restore rounding mode");
    }
    if (!s || endp == s || *endp != '\0' || !std::isfinite(v)) {
        verify_fail("parse_dn", "invalid numeric endpoint");
    }
    return v;
}
static double parse_up(const char* s) {
    int prev = std::fegetround();
    if (std::fesetround(FE_UPWARD) != 0 || std::fegetround() != FE_UPWARD) {
        verify_fail("parse_up", "failed to activate FE_UPWARD");
    }
    char* endp = nullptr;
    double v = std::strtod(s, &endp);
    if (std::fesetround(prev) != 0 || std::fegetround() != prev) {
        verify_fail("parse_up", "failed to restore rounding mode");
    }
    if (!s || endp == s || *endp != '\0' || !std::isfinite(v)) {
        verify_fail("parse_up", "invalid numeric endpoint");
    }
    return v;
}

int main(int argc, char** argv) {
    require_fe_upward("main");
    init_tables();
    init_m6_mid();

    double d5_lo = 2.0, d5_hi = 2.55;
    double r_req_lo = 2.0, r_req_hi = 2.55;
    int bench_roots = 0, range_start = -1, range_end = -1, shard_k = 0, shard_m = 1;
    const char* mode_tag = "SLAB";
    int argi = 1;
    if (argi < argc && std::strcmp(argv[argi], "--tail") == 0) {
        g_tau_mode = true; mode_tag = "TAIL_TAU"; ++argi;
        const char* s_lo = (argi < argc) ? argv[argi++] : "4.20";
        r_req_lo = parse_dn(s_lo); r_req_hi = INFINITY;
        d5_lo = 0.0; d5_hi = div_up(1.0, r_req_lo);
    } else if (argi < argc && std::strcmp(argv[argi], "--tau-slab") == 0) {
        g_tau_mode = true; mode_tag = "TAU_SLAB"; ++argi;
        const char* s_lo = (argi < argc) ? argv[argi++] : "3.20";
        const char* s_hi = (argi < argc) ? argv[argi++] : "4.20";
        r_req_lo = parse_dn(s_lo); r_req_hi = parse_up(s_hi);
        d5_lo = div_dn(1.0, r_req_hi); d5_hi = div_up(1.0, r_req_lo);
    } else {
        if (argi < argc) { d5_lo = r_req_lo = parse_dn(argv[argi++]); }
        if (argi < argc) { d5_hi = r_req_hi = parse_up(argv[argi++]); }
    }
    while (argi < argc) {
        if (std::strcmp(argv[argi], "--shard") == 0 && argi + 2 < argc) {
            shard_k = std::atoi(argv[argi+1]); shard_m = std::atoi(argv[argi+2]); argi += 3;
        } else if (std::strcmp(argv[argi], "--range") == 0 && argi + 2 < argc) {
            range_start = std::atoi(argv[argi+1]); range_end = std::atoi(argv[argi+2]); argi += 3;
        } else if (std::strcmp(argv[argi], "--bench") == 0 && argi + 1 < argc) {
            bench_roots = std::atoi(argv[argi+1]); argi += 2;
        } else if (std::strcmp(argv[argi], "--depth") == 0 && argi + 1 < argc) {
            g_max_depth = std::atoi(argv[argi+1]); argi += 2;
        } else if (std::strcmp(argv[argi], "--max-nodes") == 0 && argi + 1 < argc) {
            g_max_nodes = std::atoll(argv[argi+1]); argi += 2;
        } else {
            if (bench_roots == 0) bench_roots = std::atoi(argv[argi]);
            else g_max_depth = std::atoi(argv[argi]);
            ++argi;
        }
    }

    if (shard_m < 1 || shard_k < 0 || shard_k >= shard_m) {
        verify_fail("main", "invalid --shard parameters");
    }

    if (!run_soundness_audit_all()) return 2;

    // Exact 7,200x C_{Ih} x V_I root partition:
    //   a in [0, A_MAX_HI], b in [0, B_MAX_HI] (NA=3, NB=4), t_i in [-T_I_HI, T_I_HI] (NT=4)
    //   Note: every root box is constructed via exact endpoint grid so adjacent roots share exact faces!
    std::vector<Box6> roots;
    const int NA = 3, NB = 4, NT = 4;
    double ag[NA+1], bg[NB+1], tg[NT+1];
    for (int i=0;i<=NA;++i) ag[i] = (i==0)?0.0:((i==NA)?A_MAX_HI:(A_MAX_HI*i/NA));
    for (int i=0;i<=NB;++i) bg[i] = (i==0)?0.0:((i==NB)?B_MAX_HI:(B_MAX_HI*i/NB));
    for (int i=0;i<=NT;++i) tg[i] = (i==0)?(-T_I_HI):((i==NT)?T_I_HI:(-T_I_HI + (2.0*T_I_HI)*i/NT));

    for(int ia=0;ia<NA;++ia) for(int ib=0;ib<NB;++ib){
        Box6 test_ab = {{ag[ia], bg[ib], 0, 0, 0, d5_lo}, {ag[ia+1], bg[ib+1], 0, 0, 0, d5_hi}};
        if (add_dn(mul_dn(PHI_IV.lo, test_ab.lo[0]), test_ab.lo[1]) > INV_PHI_IV.hi) continue;
        for(int i1=0;i1<NT;++i1) for(int i2=0;i2<NT;++i2) for(int i3=0;i3<NT;++i3){
            Box6 B = {{ag[ia], bg[ib], tg[i1], tg[i2], tg[i3], d5_lo},
                      {ag[ia+1], bg[ib+1], tg[i1+1], tg[i2+1], tg[i3+1], d5_hi}};
            if (box_outside_fundamental_domain(B)) continue;
            roots.push_back(B);
        }
    }

    int total_roots = (int)roots.size();
    std::vector<int> idxs;
    if (range_start >= 0 && range_end > range_start) {
        int rs = std::max(0, range_start), re = std::min(total_roots, range_end);
        for (int i = rs; i < re; ++i) idxs.push_back(i);
    } else if (bench_roots > 0 && bench_roots < total_roots) {
        for (int i = 0; i < bench_roots; ++i) idxs.push_back((int)((long long)i*total_roots/bench_roots));
    } else {
        for (int i = 0; i < total_roots; ++i) if (i % shard_m == shard_k) idxs.push_back(i);
    }
    int run_n = (int)idxs.size();

    std::vector<Box6> work;
    work.reserve(idxs.size() * 4);
    for (int idx : idxs) {
        const Box6& R0 = roots[idx];
        double m5 = 0.5*(R0.lo[5] + R0.hi[5]);
        Box6 H[2] = {R0, R0}; H[0].hi[5] = m5; H[1].lo[5] = m5;
        for (int h=0; h<2; ++h) {
            double m2 = 0.5*(H[h].lo[2] + H[h].hi[2]);
            Box6 Q0 = H[h], Q1 = H[h]; Q0.hi[2] = m2; Q1.lo[2] = m2;
            work.push_back(Q0); work.push_back(Q1);
        }
    }
    int n_work = (int)work.size();

    double t0 = omp_get_wtime();
    #pragma omp parallel
    {
        require_fe_upward("omp-worker");
        #pragma omp for schedule(dynamic, 1)
        for (int k=0; k<n_work; ++k) certify_box(work[k], 2);
    }
    double dt = omp_get_wtime() - t0;
    double est = dt * ((double)total_roots / std::max(1, run_n));
    bool capped = (g_max_nodes > 0 && g_nodes.load() >= g_max_nodes);
    const char* status = capped ? "CAPPED" : ((g_uncert.load() == 0) ? "PASS" : "FAIL");
    if (g_tau_mode) {
        printf("COVERED_TAU_HEX=[%a, %a] (strictly covers r in [%a, %a], dec=[%.9f, %.9f])\n",
               d5_lo, d5_hi, r_req_lo, r_req_hi, r_req_lo, r_req_hi);
    } else {
        printf("COVERED_R_HEX=[%a, %a] (dec=[%.9f, %.9f])\n", d5_lo, d5_hi, d5_lo, d5_hi);
    }
    printf("%s [%.6f, %.6f] (%d/%d roots, shard %d/%d, %d threads): wall=%.3fs (est_full=%.2fs) | nodes=%lld (%.0f/s) maxD=%d | neg=%lld ov=%lld skip=%lld dom=%lld uncert=%lld -> %s\n",
           mode_tag, d5_lo, d5_hi, run_n, total_roots, shard_k, shard_m, omp_get_max_threads(),
           dt, est, g_nodes.load(), g_nodes.load()/std::max(1e-6, dt), g_reached_depth.load(),
           g_neg.load(), g_ov.load(), g_skip.load(), g_dom.load(), g_uncert.load(), status);
    return (!capped && g_uncert.load() == 0) ? 0 : 1;
}
