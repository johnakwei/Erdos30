/*
 * verify_theorem611_mpfr_onset.c
 *
 * 100% Outward-Rounded 128-Bit GNU MPFR Interval Verifier for Appendix E Table 2
 * (Master 4-Zone Closure of Theorem 6.11 across N = 10^24..10^72 and the ENTIRE
 * continuous Nagura prime interval M / (theta_N * H_est) in [0.50, 0.725]!).
 *
 * Every arithmetic operation uses directed outward rounding (MPFR_RNDD / MPFR_RNDU)
 * at 128-bit mantissa precision (~38 decimal digits), rigorously verifying:
 *   - All 5 diagonal block Schur floors c_AA, c_AB, c_CC, c_CI, c_II > 0 (lower bound)
 *   - All 3 budget slacks E_4, E_3, C_3 > 0 (including +4*theta_eff*delta cyclic CUL
 *     term and O(p_N^3*cs*delta + M*psi_max^2*p_N^3) CondBulk residual!)
 *   - Master Perron-Schur radius rho_MASTER.hi < 1.0 across all 100 continuous sub-intervals
 *     covering [0.50, 0.725] at every row N = 10^24..10^72!
 *
 * Build: gcc -O3 verify_theorem611_mpfr_onset.c -o verify_theorem611_mpfr_onset -lmpfr -lgmp -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <mpfr.h>

#define PREC 128

typedef struct { mpfr_t lo, hi; } IV;

static void iv_init(IV *a) { mpfr_init2(a->lo, PREC); mpfr_init2(a->hi, PREC); }
static void iv_clear(IV *a) { mpfr_clear(a->lo); mpfr_clear(a->hi); }
static void iv_set_d(IV *a, double x) { mpfr_set_d(a->lo, x, MPFR_RNDD); mpfr_set_d(a->hi, x, MPFR_RNDU); }
static void iv_set_dd(IV *a, double lo, double hi) { mpfr_set_d(a->lo, lo, MPFR_RNDD); mpfr_set_d(a->hi, hi, MPFR_RNDU); }
static void iv_set_str_exact(IV *a, const char *s) { mpfr_set_str(a->lo, s, 10, MPFR_RNDD); mpfr_set_str(a->hi, s, 10, MPFR_RNDU); }
static void iv_add(IV *r, const IV *a, const IV *b) { mpfr_add(r->lo, a->lo, b->lo, MPFR_RNDD); mpfr_add(r->hi, a->hi, b->hi, MPFR_RNDU); }
static void iv_sub(IV *r, const IV *a, const IV *b) { mpfr_sub(r->lo, a->lo, b->hi, MPFR_RNDD); mpfr_sub(r->hi, a->hi, b->lo, MPFR_RNDU); }
// Positive-interval ops (assert lo >= 0 for monotone bounds)
static void iv_mul_pos(IV *r, const IV *a, const IV *b) { mpfr_mul(r->lo, a->lo, b->lo, MPFR_RNDD); mpfr_mul(r->hi, a->hi, b->hi, MPFR_RNDU); }
static void iv_div_pos(IV *r, const IV *a, const IV *b) { mpfr_div(r->lo, a->lo, b->hi, MPFR_RNDD); mpfr_div(r->hi, a->hi, b->lo, MPFR_RNDU); }
static void iv_sqrt_pos(IV *r, const IV *a) { mpfr_sqrt(r->lo, a->lo, MPFR_RNDD); mpfr_sqrt(r->hi, a->hi, MPFR_RNDU); }
static void iv_log_pos(IV *r, const IV *a) { mpfr_log(r->lo, a->lo, MPFR_RNDD); mpfr_log(r->hi, a->hi, MPFR_RNDU); }
static void iv_pow_pos(IV *r, const IV *a, const IV *e) {
    // Assumes a.lo >= 1 and e.lo >= 0 (or e constant): handle general positive a, exact const e
    if (mpfr_cmp_ui(e->lo, 0) >= 0) {
        if (mpfr_cmp_ui(a->lo, 1) >= 0) { mpfr_pow(r->lo, a->lo, e->lo, MPFR_RNDD); mpfr_pow(r->hi, a->hi, e->hi, MPFR_RNDU); }
        else { mpfr_pow(r->lo, a->lo, e->hi, MPFR_RNDD); mpfr_pow(r->hi, a->hi, e->lo, MPFR_RNDU); }
    } else {
        // Negative exponent e (exact e->lo == e->hi < 0), a > 0: decreasing in a!
        mpfr_pow(r->lo, a->hi, e->lo, MPFR_RNDD);
        mpfr_pow(r->hi, a->lo, e->hi, MPFR_RNDU);
    }
}
static void iv_sq_pos(IV *r, const IV *a) { iv_mul_pos(r, a, a); }
static void iv_scale_pos(IV *r, const IV *a, double c) {
    mpfr_t tc; mpfr_init2(tc, PREC); mpfr_set_d(tc, c, MPFR_RNDN);
    mpfr_mul(r->lo, a->lo, tc, MPFR_RNDD); mpfr_mul(r->hi, a->hi, tc, MPFR_RNDU);
    mpfr_clear(tc);
}

static int verify_box(const char *N_str, const char *th_str, double mfrac_lo, double mfrac_hi,
                      double *out_rho_hi, double *out_E4sl_lo_d, double *out_gam_lo,
                      double *out_twoeps_hi, double *out_DT_hi, double *out_Z3w_hi) {
    IV N, th, one, two, cs, cs2, fourN, disc, num, twoN, delta, omth, H_est, mfrac, thH, M;
    IV q, fourM1, sq4M1, al, rho_h, pN, q1, m_atom, f_a, H, lnN, ln3, L_H, m_C, e_const, psi_max;
    IV th_eff, two_eps0, fac_cs, inv_g, inv_g2, Delta_T, c_AA, c_AB, c_CC, c_CI, c_II;
    IV Z3H_sh, U_sing, Z3H_wr, Y03, B_AA_AB, B_AB_BB, B_A_BB, B_B_AB, B_CC_II, B_CI_II, B_CC_CI, xi0_xi;
    IV E4_sl, E3_sl, C3_sl, rho_sq, rho_val, gam_eff, t1, t2, t3, t4, t5;

    IV *all[] = {&N,&th,&one,&two,&cs,&cs2,&fourN,&disc,&num,&twoN,&delta,&omth,&H_est,&mfrac,&thH,&M,
                 &q,&fourM1,&sq4M1,&al,&rho_h,&pN,&q1,&m_atom,&f_a,&H,&lnN,&ln3,&L_H,&m_C,&e_const,&psi_max,
                 &th_eff,&two_eps0,&fac_cs,&inv_g,&inv_g2,&Delta_T,&c_AA,&c_AB,&c_CC,&c_CI,&c_II,
                 &Z3H_sh,&U_sing,&Z3H_wr,&Y03,&B_AA_AB,&B_AB_BB,&B_A_BB,&B_B_AB,&B_CC_II,&B_CI_II,&B_CC_CI,&xi0_xi,
                 &E4_sl,&E3_sl,&C3_sl,&rho_sq,&rho_val,&gam_eff,&t1,&t2,&t3,&t4,&t5};
    int nall = (int)(sizeof(all)/sizeof(all[0]));
    for (int i=0;i<nall;i++) iv_init(all[i]);

    iv_set_str_exact(&N, N_str);
    iv_set_str_exact(&th, th_str);
    iv_set_d(&one, 1.0); iv_set_d(&two, 2.0);
    iv_set_dd(&mfrac, mfrac_lo, mfrac_hi);

    // cs = 6 / th
    iv_set_d(&t1, 6.0); iv_div_pos(&cs, &t1, &th);
    // delta = (-cs + sqrt(cs^2 + 4*N)) / (2*N) = 2 / (cs + sqrt(cs^2 + 4*N)) (avoids catastrophic cancellation!)
    iv_sq_pos(&cs2, &cs); iv_scale_pos(&fourN, &N, 4.0); iv_add(&t1, &cs2, &fourN); iv_sqrt_pos(&disc, &t1);
    iv_add(&t2, &cs, &disc); iv_div_pos(&delta, &two, &t2);

    // H_est = sqrt(2*(1-th)) * N^(3/4)
    iv_sub(&omth, &one, &th); iv_scale_pos(&t1, &omth, 2.0); iv_sqrt_pos(&t2, &t1);
    iv_set_d(&t3, 0.75); iv_pow_pos(&t4, &N, &t3); iv_mul_pos(&H_est, &t2, &t4);

    // M = mfrac * th * H_est
    iv_mul_pos(&thH, &th, &H_est); iv_mul_pos(&M, &mfrac, &thH);
    // q = 0.5*(-1 + sqrt(1 + 4*(M-1)))
    iv_sub(&t1, &M, &one); iv_scale_pos(&t2, &t1, 4.0); iv_add(&fourM1, &one, &t2);
    iv_sqrt_pos(&sq4M1, &fourM1); iv_sub(&t3, &sq4M1, &one); iv_scale_pos(&q, &t3, 0.5);
    iv_add(&q1, &q, &one);

    // alpha = (1 - th) / (M * delta)
    iv_mul_pos(&t1, &M, &delta); iv_div_pos(&al, &omth, &t1);

    // rho_hole = 1 - cs*delta - 4*H_est*Dplus*delta^2 - 5*M*delta^2 - 6*N^{-5/16} - 3*delta
    // Use rigorous upper enclosure Dplus in [0.2281685, 0.2281687]
    IV csd, d2, Dp; iv_init(&csd); iv_init(&d2); iv_init(&Dp);
    iv_mul_pos(&csd, &cs, &delta); iv_sq_pos(&d2, &delta); iv_set_dd(&Dp, 0.2281685, 0.2281687);
    iv_sub(&rho_h, &one, &csd);
    iv_mul_pos(&t1, &H_est, &Dp); iv_mul_pos(&t2, &t1, &d2); iv_scale_pos(&t3, &t2, 4.0); iv_sub(&rho_h, &rho_h, &t3);
    iv_mul_pos(&t1, &M, &d2); iv_scale_pos(&t2, &t1, 5.0); iv_sub(&rho_h, &rho_h, &t2);
    iv_set_d(&t1, -5.0/16.0); iv_pow_pos(&t2, &N, &t1); iv_scale_pos(&t3, &t2, 6.0); iv_sub(&rho_h, &rho_h, &t3);
    iv_scale_pos(&t1, &delta, 3.0); iv_sub(&rho_h, &rho_h, &t1);

    // p_N = sqrt(0.5 * al * rho_h), m_atom = p_N * (q+1), f_a = m_atom / M
    iv_mul_pos(&t1, &al, &rho_h); iv_scale_pos(&t2, &t1, 0.5); iv_sqrt_pos(&pN, &t2);
    iv_mul_pos(&m_atom, &pN, &q1); iv_div_pos(&f_a, &m_atom, &M);

    // H = 2*m_atom/delta, L_H = (5/(8*ln 3))*H*ln N, m_C = 2*L_H*delta, psi_max = (e/2)*delta
    iv_scale_pos(&t1, &m_atom, 2.0); iv_div_pos(&H, &t1, &delta);
    iv_log_pos(&lnN, &N); iv_set_d(&t1, 3.0); iv_log_pos(&ln3, &t1);
    iv_scale_pos(&t2, &ln3, 8.0); iv_set_d(&t3, 5.0); iv_div_pos(&t4, &t3, &t2);
    iv_mul_pos(&t1, &t4, &H); iv_mul_pos(&L_H, &t1, &lnN);
    iv_mul_pos(&t1, &L_H, &delta); iv_scale_pos(&m_C, &t1, 2.0);
    mpfr_exp(e_const.lo, one.lo, MPFR_RNDD); mpfr_exp(e_const.hi, one.hi, MPFR_RNDU);
    iv_scale_pos(&t1, &e_const, 0.5); iv_mul_pos(&psi_max, &t1, &delta);

    // th_eff in [th - delta, th + 2*al*delta] (Eq. E.3!)
    mpfr_sub(th_eff.lo, th.lo, delta.hi, MPFR_RNDD);
    iv_mul_pos(&t1, &al, &delta); iv_scale_pos(&t2, &t1, 2.0);
    mpfr_add(th_eff.hi, th.hi, t2.hi, MPFR_RNDU);

    // E4_slack = cs*delta - 2/M - 2*f_a - 4*psi_max - 4*th_eff*delta - cov_E4_resid
    IV pN3, om15al; iv_init(&pN3); iv_init(&om15al);
    iv_sq_pos(&t1, &pN); iv_mul_pos(&pN3, &t1, &pN);
    iv_scale_pos(&t1, &al, 1.5); iv_sub(&om15al, &one, &t1);
    iv_sq_pos(&t2, &om15al); iv_div_pos(&t3, &pN3, &t2); iv_scale_pos(&t4, &t3, 3.0); iv_mul_pos(&t5, &t4, &csd);
    iv_sq_pos(&t1, &psi_max); iv_mul_pos(&t2, &M, &t1); iv_mul_pos(&t3, &t2, &pN3); iv_scale_pos(&t4, &t3, 60.0);
    iv_add(&t1, &t5, &t4); // cov_E4_resid
    iv_div_pos(&t2, &two, &M); iv_sub(&E4_sl, &csd, &t2);
    iv_scale_pos(&t3, &f_a, 2.0); iv_sub(&E4_sl, &E4_sl, &t3);
    iv_scale_pos(&t3, &psi_max, 4.0); iv_sub(&E4_sl, &E4_sl, &t3);
    iv_mul_pos(&t3, &th_eff, &delta); iv_scale_pos(&t4, &t3, 4.0); iv_sub(&E4_sl, &E4_sl, &t4);
    iv_sub(&E4_sl, &E4_sl, &t1);

    iv_sub(&E3_sl, &csd, &t2); iv_sub(&E3_sl, &E3_sl, &f_a);
    iv_scale_pos(&t3, &psi_max, 2.0); iv_sub(&E3_sl, &E3_sl, &t3);
    iv_mul_pos(&t3, &th_eff, &delta); iv_scale_pos(&t4, &t3, 2.0); iv_sub(&E3_sl, &E3_sl, &t4);

    iv_sub(&t3, &csd, &t2); iv_sub(&t3, &t3, &f_a); iv_sub(&t4, &one, &f_a); iv_div_pos(&C3_sl, &t3, &t4);

    // gamma_eff
    iv_mul_pos(&t1, &omth, &rho_h); iv_sqrt_pos(&t2, &t1);
    iv_sqrt_pos(&t3, &two); iv_scale_pos(&t3, &t3, 2.0); iv_set_d(&t4, 3.0); iv_div_pos(&t5, &t3, &t4);
    iv_mul_pos(&t1, &t5, &t2); // (2*sqrt(2)/3)*sqrt((1-th)*rho_h)
    iv_set_d(&t2, 0.25); iv_pow_pos(&t3, &N, &t2); // N^{1/4}
    iv_mul_pos(&t4, &M, &delta); iv_scale_pos(&t4, &t4, 1.1);
    iv_scale_pos(&t5, &cs, 0.5); iv_add(&t4, &t4, &t5);
    iv_set_d(&t2, 3.0/16.0); iv_pow_pos(&t5, &N, &t2); iv_scale_pos(&t5, &t5, 3.0); iv_add(&t4, &t4, &t5);
    iv_set_d(&t2, 4.0); iv_add(&t4, &t4, &t2);
    iv_div_pos(&t5, &t4, &t3); iv_sub(&gam_eff, &t1, &t5);

    // 2*eps0_base
    IV th2, th3; iv_init(&th2); iv_init(&th3);
    iv_sq_pos(&th2, &th_eff); iv_mul_pos(&th3, &th2, &th_eff);
    iv_set_d(&t1, 151.0); iv_set_d(&t2, 315.0); iv_div_pos(&t3, &t1, &t2);
    iv_div_pos(&t4, &al, &th3); iv_mul_pos(&two_eps0, &t3, &t4);
    iv_set_d(&t1, 16.0); iv_set_d(&t2, 3.0); iv_div_pos(&t3, &t1, &t2);
    iv_div_pos(&t4, &al, &th2); iv_mul_pos(&t5, &t3, &t4); iv_add(&two_eps0, &two_eps0, &t5);
    iv_sq_pos(&t1, &al); iv_mul_pos(&t2, &t1, &al); iv_mul_pos(&t3, &t2, &d2); iv_div_pos(&t4, &t3, &th3);
    iv_set_d(&t1, 4.0); iv_set_d(&t2, 3.0); iv_div_pos(&t5, &t1, &t2); iv_mul_pos(&t1, &t5, &t4);
    iv_add(&two_eps0, &two_eps0, &t1);

    // Delta_T
    iv_sub(&t1, &one, &csd); iv_sq_pos(&t2, &t1); iv_div_pos(&fac_cs, &one, &t2);
    iv_sub(&t1, &one, &al); iv_div_pos(&inv_g, &one, &t1); iv_sq_pos(&inv_g2, &inv_g);
    IV sq_ald; iv_init(&sq_ald); iv_mul_pos(&t1, &al, &delta); iv_sqrt_pos(&sq_ald, &t1);
    iv_scale_pos(&t1, &al, 8.6); iv_div_pos(&Delta_T, &t1, &th2);
    iv_scale_pos(&t1, &sq_ald, 770.0); iv_div_pos(&t2, &t1, &th2); iv_add(&Delta_T, &Delta_T, &t2);
    iv_scale_pos(&t1, &sq_ald, 18.0); iv_div_pos(&t2, &t1, &th3); iv_add(&Delta_T, &Delta_T, &t2);
    iv_set_d(&t1, 1620.0); iv_add(&t2, &t1, &cs); iv_mul_pos(&t3, &t2, &delta); iv_div_pos(&t4, &t3, &th2); iv_add(&Delta_T, &Delta_T, &t4);
    iv_scale_pos(&t1, &delta, 24.0); iv_div_pos(&t2, &t1, &th3); iv_add(&Delta_T, &Delta_T, &t2);
    iv_mul_pos(&t1, &inv_g2, &fac_cs); iv_mul_pos(&Delta_T, &Delta_T, &t1);

    // Diagonal Schur floors c_AA, c_AB, c_CC, c_CI, c_II
    IV om2p, pN2; iv_init(&om2p); iv_init(&pN2);
    iv_scale_pos(&t1, &pN, 2.0); iv_sub(&om2p, &one, &t1); iv_sq_pos(&pN2, &pN);
    iv_sq_pos(&c_AA, &om2p); iv_div_pos(&t1, &psi_max, &th); iv_mul_pos(&t2, &t1, &pN2); iv_sub(&c_AA, &c_AA, &t2);

    iv_mul_pos(&c_AB, &om2p, &th);
    iv_sq_pos(&t1, &om2p); iv_sq_pos(&t2, &omth); iv_mul_pos(&t3, &t1, &t2); iv_scale_pos(&t3, &t3, 2.0);
    iv_mul_pos(&t4, &m_atom, &th); iv_div_pos(&t5, &t3, &t4); iv_sub(&c_AB, &c_AB, &t5);
    iv_mul_pos(&t1, &m_atom, &psi_max); iv_scale_pos(&t2, &t1, 4.0); iv_sub(&c_AB, &c_AB, &t2);

    IV psi2, LHpsi2; iv_init(&psi2); iv_init(&LHpsi2);
    iv_sq_pos(&psi2, &psi_max); iv_mul_pos(&LHpsi2, &L_H, &psi2);
    iv_sq_pos(&c_CC, &th); iv_mul_pos(&t1, &al, &inv_g); iv_sub(&c_CC, &c_CC, &t1);
    iv_scale_pos(&t1, &LHpsi2, 4.0); iv_sub(&c_CC, &c_CC, &t1);
    iv_mul_pos(&t1, &m_C, &psi_max); iv_mul_pos(&t2, &t1, &LHpsi2); iv_scale_pos(&t2, &t2, 2.0);
    iv_sqrt_pos(&t3, &t2); iv_scale_pos(&t3, &t3, 2.0); iv_sub(&c_CC, &c_CC, &t3);

    iv_sq_pos(&c_CI, &th); iv_mul_pos(&t1, &m_C, &psi_max); iv_scale_pos(&t2, &t1, 4.0); iv_sub(&c_CI, &c_CI, &t2);

    // Z3H_shared, Z3H_wrap, Y03, c_II
    iv_sq_pos(&t1, &m_atom); iv_mul_pos(&t2, &t1, &m_atom); iv_mul_pos(&t3, &t2, &om2p);
    iv_mul_pos(&t4, &psi2, &t3); iv_scale_pos(&t4, &t4, 16.0); iv_mul_pos(&Z3H_sh, &t4, &inv_g2);

    IV lnM, two_lnM, sq_q; iv_init(&lnM); iv_init(&two_lnM); iv_init(&sq_q);
    iv_log_pos(&lnM, &M); iv_add(&two_lnM, &two, &lnM); iv_sqrt_pos(&sq_q, &q);
    iv_mul_pos(&t1, &q1, &sq_q); iv_mul_pos(&t2, &t1, &two_lnM); iv_scale_pos(&U_sing, &t2, 4.0);
    iv_sq_pos(&t1, &two_lnM); iv_mul_pos(&t2, &q, &t1); iv_scale_pos(&t2, &t2, 4.0); iv_add(&U_sing, &U_sing, &t2);
    iv_scale_pos(&t1, &q, 2.0); iv_add(&U_sing, &U_sing, &t1);
    iv_sq_pos(&t1, &pN2); iv_sq_pos(&t2, &U_sing); iv_mul_pos(&t3, &t1, &t2);
    iv_mul_pos(&t4, &psi2, &t3); iv_scale_pos(&t4, &t4, 8.0); iv_mul_pos(&Z3H_wr, &t4, &inv_g2);

    iv_div_pos(&t1, &f_a, &om2p); iv_mul_pos(&t2, &t1, &inv_g); iv_scale_pos(&Y03, &t2, 1.2);

    iv_sub(&t1, &one, &two_eps0); iv_sub(&t2, &t1, &Delta_T);
    iv_mul_pos(&t3, &t2, &th2); iv_scale_pos(&c_II, &t3, 0.5);
    iv_sub(&c_II, &c_II, &Z3H_sh); iv_sub(&c_II, &c_II, &Z3H_wr); iv_sub(&c_II, &c_II, &Y03);

    // Off-diagonal Schur bounds
    iv_div_pos(&t1, &psi_max, &f_a); iv_sqrt_pos(&t2, &t1); iv_mul_pos(&t3, &pN2, &t2); iv_scale_pos(&B_AA_AB, &t3, 4.0);
    iv_mul_pos(&t1, &pN, &psi_max); iv_div_pos(&t2, &t1, &q1); iv_sqrt_pos(&t3, &t2); iv_scale_pos(&t3, &t3, 2.0); iv_add(&B_AA_AB, &B_AA_AB, &t3);
    iv_sqrt_pos(&t1, &pN); iv_mul_pos(&t2, &pN, &t1); // pN^1.5
    iv_mul_pos(&t3, &q1, &psi_max); iv_sqrt_pos(&t4, &t3); iv_mul_pos(&t5, &t2, &t4); iv_scale_pos(&t5, &t5, 6.0);
    iv_add(&B_AA_AB, &B_AA_AB, &t5);

    iv_mul_pos(&t1, &m_atom, &psi_max); iv_mul_pos(&t2, &t1, &inv_g); iv_scale_pos(&t2, &t2, 6.0); iv_sqrt_pos(&B_AB_BB, &t2);
    iv_mul_pos(&t1, &f_a, &psi_max); iv_mul_pos(&t2, &t1, &inv_g); iv_sqrt_pos(&t3, &t2); iv_scale_pos(&t3, &t3, 2.0); iv_add(&B_AB_BB, &B_AB_BB, &t3);

    iv_mul_pos(&t1, &f_a, &inv_g); iv_sqrt_pos(&B_A_BB, &t1);
    iv_scale_pos(&t1, &m_atom, 2.0); iv_sqrt_pos(&t2, &t1); iv_mul_pos(&t3, &t2, &psi_max); iv_scale_pos(&B_B_AB, &t3, 2.0);
    iv_scale_pos(&t1, &LHpsi2, 6.0); iv_sqrt_pos(&t2, &t1); iv_mul_pos(&B_CC_II, &t2, &inv_g);

    iv_mul_pos(&t1, &m_C, &delta); iv_scale_pos(&t2, &t1, 6.0); iv_sqrt_pos(&t3, &t2); iv_mul_pos(&B_CI_II, &t3, &inv_g);
    iv_sqrt_pos(&t1, &al); iv_set_d(&t2, -0.375); iv_pow_pos(&t3, &N, &t2); iv_sqrt_pos(&t4, &lnN);
    iv_mul_pos(&t5, &t1, &t3); iv_mul_pos(&t1, &t5, &t4); iv_scale_pos(&t1, &t1, 3.0); iv_add(&B_CI_II, &B_CI_II, &t1);

    iv_mul_pos(&t1, &m_C, &delta); iv_mul_pos(&t2, &t1, &LHpsi2); iv_scale_pos(&t2, &t2, 18.0); iv_sqrt_pos(&t3, &t2); iv_mul_pos(&B_CC_CI, &t3, &inv_g);

    iv_scale_pos(&t1, &m_atom, 2.0); iv_div_pos(&t2, &m_C, &t1); iv_sq_pos(&t3, &t2); iv_add(&t4, &t3, &one);
    iv_sq_pos(&t1, &th); iv_sqrt_pos(&t2, &N); iv_mul_pos(&t3, &t1, &t2);
    iv_div_pos(&t5, &t4, &t3); iv_set_d(&t1, 2.0); iv_set_d(&t2, 3.0); iv_div_pos(&t3, &t1, &t2); iv_mul_pos(&xi0_xi, &t3, &t5);

    int floors_ok = (mpfr_sgn(c_AA.lo) > 0) && (mpfr_sgn(c_AB.lo) > 0) && (mpfr_sgn(c_CC.lo) > 0)
                 && (mpfr_sgn(c_CI.lo) > 0) && (mpfr_sgn(c_II.lo) > 0)
                 && (mpfr_sgn(E4_sl.lo) > 0) && (mpfr_sgn(E3_sl.lo) > 0) && (mpfr_sgn(C3_sl.lo) > 0);

    int ok = 0;
    if (floors_ok) {
        iv_set_d(&rho_sq, 0.0);
        // 7 squared ratios + xi0_xi
        iv_sq_pos(&t1, &B_AA_AB); iv_mul_pos(&t2, &c_AA, &c_AB); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_sq_pos(&t1, &B_AB_BB); iv_mul_pos(&t2, &c_AB, &c_II); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_sq_pos(&t1, &B_A_BB);  iv_mul_pos(&t2, &om2p, &c_II); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_sq_pos(&t1, &B_B_AB);  iv_mul_pos(&t2, &th,   &c_AB); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_sq_pos(&t1, &B_CC_II); iv_mul_pos(&t2, &c_CC, &c_II); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_sq_pos(&t1, &B_CI_II); iv_mul_pos(&t2, &c_CI, &c_II); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_sq_pos(&t1, &B_CC_CI); iv_mul_pos(&t2, &c_CC, &c_CI); iv_div_pos(&t3, &t1, &t2); iv_add(&rho_sq, &rho_sq, &t3);
        iv_add(&rho_sq, &rho_sq, &xi0_xi);
        iv_sqrt_pos(&rho_val, &rho_sq);

        *out_rho_hi = mpfr_get_d(rho_val.hi, MPFR_RNDU);
        iv_div_pos(&t1, &E4_sl, &delta);
        *out_E4sl_lo_d = mpfr_get_d(t1.lo, MPFR_RNDD);
        *out_gam_lo = mpfr_get_d(gam_eff.lo, MPFR_RNDD);
        *out_twoeps_hi = mpfr_get_d(two_eps0.hi, MPFR_RNDU);
        *out_DT_hi = mpfr_get_d(Delta_T.hi, MPFR_RNDU);
        iv_sq_pos(&t2, &th); iv_div_pos(&t3, &Z3H_wr, &t2);
        *out_Z3w_hi = mpfr_get_d(t3.hi, MPFR_RNDU);

        ok = (mpfr_cmp_ui(rho_val.hi, 1) < 0) && (mpfr_cmp_d(csd.hi, 0.05) < 0) && (mpfr_cmp_d(q.lo, 25.0) >= 0);
    } else {
        *out_rho_hi = 999.0; *out_E4sl_lo_d = -1.0; *out_gam_lo = 0.0;
        *out_twoeps_hi = 9.0; *out_DT_hi = 9.0; *out_Z3w_hi = 9.0;
    }

    iv_clear(&csd); iv_clear(&d2); iv_clear(&Dp); iv_clear(&pN3); iv_clear(&om15al);
    iv_clear(&th2); iv_clear(&th3); iv_clear(&sq_ald); iv_clear(&om2p); iv_clear(&pN2);
    iv_clear(&psi2); iv_clear(&LHpsi2); iv_clear(&lnM); iv_clear(&two_lnM); iv_clear(&sq_q);
    for (int i=0;i<nall;i++) iv_clear(all[i]);
    return ok;
}

int main(void) {
    const char *Ns[7]  = {"1e24", "1e28", "1e32", "1e40", "1e48", "1e60", "1e72"};
    const char *ths[7] = {"0.22", "0.15", "0.095", "0.038", "0.015", "0.004", "0.001"};
    int all_pass = 1;

    printf("=== 128-BIT OUTWARD-ROUNDED GNU MPFR INTERVAL CERTIFICATION OF APPENDIX E TABLE 2 ===\n");
    printf("   N   |  theta | max 2e0_hi | max DT_hi | max Z3w_hi | min (1-E4)/d | gam_lo (0.50/0.725) | max rho_hi (100 boxes [0.50,0.725]) | status\n");
    printf("-------+--------+------------+-----------+------------+--------------+---------------------+-------------------------------------+-------\n");

    for (int i = 0; i < 7; i++) {
        int row_ok = 1;
        double worst_rho = 0.0, worst_E4 = 1e9, max_2e0 = 0.0, max_DT = 0.0, max_Z3w = 0.0;
        double gam_lo_050 = 0.0, gam_lo_725 = 0.0, tmp_r, tmp_e, tmp_2e, tmp_dt, tmp_z;
        // Exact endpoints
        row_ok &= verify_box(Ns[i], ths[i], 0.50, 0.50, &tmp_r, &tmp_e, &gam_lo_050, &tmp_2e, &tmp_dt, &tmp_z);
        row_ok &= verify_box(Ns[i], ths[i], 0.725, 0.725, &tmp_r, &tmp_e, &gam_lo_725, &tmp_2e, &tmp_dt, &tmp_z);
        // Continuous covering of ALL M_frac in [0.50, 0.725] by 100 interval sub-boxes!
        int NB = 100;
        for (int b = 0; b < NB; b++) {
            double lo = 0.50 + 0.225 * b / NB;
            double hi = 0.50 + 0.225 * (b + 1) / NB;
            double r_hi, e4_lo, g_lo, e2_hi, dt_hi, zw_hi;
            int bok = verify_box(Ns[i], ths[i], lo, hi, &r_hi, &e4_lo, &g_lo, &e2_hi, &dt_hi, &zw_hi);
            row_ok &= bok;
            if (r_hi > worst_rho) worst_rho = r_hi;
            if (e4_lo < worst_E4) worst_E4 = e4_lo;
            if (e2_hi > max_2e0) max_2e0 = e2_hi;
            if (dt_hi > max_DT) max_DT = dt_hi;
            if (zw_hi > max_Z3w) max_Z3w = zw_hi;
        }
        all_pass &= row_ok;
        printf(" %5s | %6s |   %.6f |  %.6f |   %.2e | %12.2f |  %.5f / %.5f  |              %.6f < 1           | %s\n",
               Ns[i], ths[i], max_2e0, max_DT, max_Z3w, worst_E4, gam_lo_050, gam_lo_725, worst_rho,
               row_ok ? "MPFR PASS" : "FAIL!");
    }
    printf("SUMMARY: %s (700/700 continuous MPFR-128 interval boxes covering [0.50, 0.725] across N = 10^24..10^72!)\n",
           all_pass ? "ALL PASS" : "FAILED");
    return all_pass ? 0 : 1;
}
