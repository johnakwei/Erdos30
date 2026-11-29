# Theorem A: every WT-triple has alpha*beta >= 8/9 (proof draft v01)

11 November 2026. Stage 1 of `docs/planning/PLAN_SIDON_COT_WT_TRIPLE_NOTE.md`.

**Status.** A complete written draft by the assistant. It has NOT been
independently reviewed; that is Stage 5. The core argument is not new: it is
Akwei's (Section 9 and `STAGE0_PRIOR_CLAIMS.md`). The float checks in the
appendix are not part of the proof.

## 0. Setting and statement

Definitions are those of Carter–O'Bryant–Tao, arXiv 2610.36207v1, Sections
2.1–2.2. A random function is a finite list of atoms f_1..f_K with
probabilities p_1..p_K > 0 summing to 1; a pair of random functions shares
the index. Every atom is bounded, measurable and compactly supported.
E[.] means sum_i p_i (.). Convolution is (f*g)(x) = int f(y) g(x-y) dy.

A triple of positive reals (ups, alpha, beta) is a **WT-triple** if there are
sigma >= 2 ups and random functions w, t, with every w_i supported in
[0, ups] and every t_i supported in [-ups, sigma], such that

    (i)   t_i(x) = 1 for x in (0, sigma - ups), for every i;
    (ii)  int w_i = 1 for every i;
    (iii) E ||t||^2 <= sigma + alpha;
    (iv)  E ||w||^2 <= beta;
    (v)   R(x) >= 0 for every real x, where R(x) := E int w(y) w(y+x) dy;
    (vi)  E (w*t)(x) >= 1 for every x in (0, sigma).

(Their (v) is written with the reversed function; it is the same R, which is
even.) Atoms may take negative values. No symmetry is assumed.

**Theorem A.** For every WT-triple, alpha * beta >= 8/9. Consequently
alpha + beta >= 2 sqrt(alpha beta) >= 4 sqrt(2)/3 = 1.885618...

## 1. Basic objects

- a0 := R(0) = E ||w||^2, so a0 <= beta by (iv). By (ii) and Cauchy–Schwarz
  on [0, ups], 1 <= ups ||w_i||^2, so a0 >= 1/ups > 0.
- R is continuous, even, supported in [-ups, ups]. By (ii),
  int_R R = E (int w)^2 = 1, so int_0^inf R = 1/2. By (v), R >= 0.
- G := int_R |s| R(s) ds and T(tau) := int_tau^inf R(s) ds for tau >= 0.
  Thus T(0) = 1/2.
- For psi supported in [0, ups] with int psi = 1, Q_psi(u) := int_u^inf psi.
  So Q_psi(0) = 1 and Q_psi = 0 on [ups, inf).
- Reflected window: wbar_i(x) := w_i(ups - x). It satisfies (ii), is
  supported in [0, ups], and has the same R (substitute z = ups - y).
- For a finite signed Borel measure nu on [0, inf) and psi as above,
  (nu.psi)(u) := int_{[0,u]} psi(u - tau) nu(dtau). It is bounded and, by
  Young's inequality, square integrable.

## 2. Lemma 1: the table splits into two half-line problems

For each atom define, on [0, inf), with u the distance from the outer end:

    eR_i(u) := t_i(sigma - u) - 1  for 0 <= u <= ups,   0 for u > ups;
    eL_i(u) := t_i(u - ups) - 1    for 0 <= u <= ups,   0 for u > ups.

Put EnR := E int_0^ups (2 eR + eR^2) du, EnL likewise with eL, and for
tau >= 0

    FR(tau) := E int_0^ups w(x) eR(tau + x) dx,
    FL(tau) := E int_0^ups wbar(x) eL(tau + x) dx.

**Lemma 1.** (a) E ||t||^2 = sigma + ups + EnL + EnR, hence
alpha >= ups + EnL + EnR. (b) FR >= 0 and FL >= 0 on [0, inf).

*Proof.* Since sigma - ups >= ups > 0, the sets [-ups, 0], (0, sigma - ups),
[sigma - ups, sigma] cover [-ups, sigma] and overlap in null sets. Directly
from the definitions and (i):

    t_i(z) = 1 + eR_i(sigma - z)   for every z in (0, sigma),        (2.1)
    t_i(z) = 1 + eL_i(z + ups)     for every z in (-ups, sigma - ups). (2.2)

(In (2.1), z < sigma - ups gives sigma - z > ups, where eR_i = 0 and
t_i = 1. In (2.2), z > 0 gives z + ups > ups, likewise.)

(a) ||t_i||^2 = (sigma - ups) + int_0^ups (1 + eL_i)^2 + int_0^ups (1 + eR_i)^2
= sigma + ups + int (2 eL_i + eL_i^2) + int (2 eR_i + eR_i^2). Take E and
use (iii).

(b) Right end. Fix tau in (0, ups) and x0 = sigma - tau. For y in [0, ups],
x0 - y lies in [sigma - tau - ups, sigma - tau], inside (0, sigma) because
sigma - tau - ups > sigma - 2 ups >= 0. By (2.1) and (ii),

    (w_i * t_i)(x0) = int_0^ups w_i(y) [1 + eR_i(tau + y)] dy
                    = 1 + int_0^ups w_i(y) eR_i(tau + y) dy.

Taking E and using (vi) at x0 gives FR(tau) = E(w*t)(sigma - tau) - 1 >= 0.

Left end. Fix tau in (0, ups) and x0 = tau. For y in [0, ups], x0 - y lies in
[tau - ups, tau], inside (-ups, sigma - ups) because tau < ups <= sigma - ups.
By (2.2), (ii) and the substitution x = ups - y,

    (w_i * t_i)(tau) = 1 + int_0^ups w_i(y) eL_i(tau - y + ups) dy
                     = 1 + int_0^ups wbar_i(x) eL_i(tau + x) dx,

so FL(tau) = E(w*t)(tau) - 1 >= 0.

For tau >= ups both integrands vanish, so FR = FL = 0. At tau = 0 use
continuity: |F(tau) - F(0)| <= sum_i p_i sup|w_i| int |e_i(tau + x) - e_i(x)| dx,
which tends to 0 because translation is continuous in L^1. ∎

## 3. Lemma 2: one end

**Lemma 2.** Let psi, e be random functions with a common index, every
psi_i supported in [0, ups] with int psi_i = 1, every e_i supported in
[0, ups], and suppose F(tau) := E int_0^ups psi(x) e(tau + x) dx >= 0 for all
tau >= 0. Let nu be a finite signed Borel measure on [0, inf) such that
mu := 4 Leb + nu is a nonnegative measure. Then

    E int_0^ups (2e + e^2) du  >=  - E int_0^inf ( Q_psi(u) - (nu.psi)(u)/4 )^2 du.

*Proof.* F vanishes on [ups, inf) and is bounded, and mu is finite on
[0, ups], so int F dmu is finite and nonnegative. By Fubini (bounded
integrands on a set of finite measure) and u = tau + x,

    int F dmu = E int_0^ups e(u) (mu.psi)(u) du.

For 0 <= u <= ups, (4 Leb . psi_i)(u) = 4 int_0^u psi_i = 4 (1 - Q_i(u)), so
(mu.psi_i)(u) = 4(1 - Q_i(u)) + (nu.psi_i)(u). Therefore, with
c_i := Q_i - (nu.psi_i)/4,

    E int_0^ups (2e + e^2) - (1/2) int F dmu
      = E int_0^ups [ e^2 + 2 e c ] du
      = E int_0^ups [ (e + c)^2 - c^2 ] du  >=  - E int_0^ups c^2 du.

Since int F dmu >= 0 and c^2 >= 0 on (ups, inf), the claim follows. ∎

## 4. Proposition 3: the two-end inequality

**Proposition 3.** For every finite signed Borel measure nu on [0, inf) with
4 Leb + nu >= 0,

    alpha  >=  G + int T dnu - (1/8) int int R(tau - tau') nu(dtau) nu(dtau').

*Proof.* Apply Lemma 2 to (w, eR) and to (wbar, eL), which is allowed by
Lemma 1(b), with the same nu, and add. With Lemma 1(a),

    alpha >= ups - E int_0^inf c_w^2 - E int_0^inf c_wbar^2,
    c_psi := Q_psi - (nu.psi)/4.

Expand each square. Three identities, for psi in {w, wbar}, with
r_i(s) := int psi_i(y) psi_i(y+s) dy (so E r = R in both cases):

(I1) E int_0^inf (nu.psi)^2 du = int int R(tau - tau') nu(dtau) nu(dtau').
Indeed int_R psi_i(u - tau) psi_i(u - tau') du = r_i(tau - tau'), and
nu.psi_i vanishes on the negative axis.

(I2) E int_0^inf Q_psi (nu.psi) du = int T dnu. Indeed, for fixed tau,
int_tau^inf psi_i(u - tau) Q_i(u) du is the integral of psi_i(x) psi_i(y)
over y - x > tau, which is int_tau^inf r_i(s) ds.

(I3) E int_0^ups (Q_w^2 + Q_wbar^2) du = ups - G. Indeed
Q_wbar_i(u) = 1 - Q_w_i(ups - u), so the two integrands, after v = ups - u in
the second, sum to 1 - 2 Q_i(v)(1 - Q_i(v)); and
int_0^ups 2 Q_i (1 - Q_i) dv is the integral of w_i(x) w_i(y) |x - y| over
the square, which is int |s| r_i(s) ds.

Fubini is justified by boundedness, compact support of the atoms and
finiteness of nu. Collecting terms:

    alpha >= ups - (ups - G) + (1/2)(2 int T dnu) - (1/16)(2 int int R nu nu). ∎

Note that ups has cancelled and the right side depends on the witness only
through R.

## 5. Lemma 4: the renewal function

**Lemma 4.** There is a unique locally bounded measurable r on [0, inf) with

    r(x) = 1_{[0,1)}(x) + int_{max(x-1,0)}^x r(y) dy.                (5.1)

Write g := r - 2 and G1(x) := int_0^x g. Then:

(a) r(x) = e^x on [0,1); r is continuous on [1, inf) with r(1) = e - 1;
    r >= 0; and g(x) = int_{x-1}^x g for x >= 1.
(b) int_{x-1}^x (y - x + 1) g(y) dy = 0 for every x >= 1.
(c) sup_{[n+1,n+2]} |g| <= (1/2) sup_{[n,n+1]} |g| for every integer n >= 1.
    Hence g is bounded and decays exponentially; g is in L^1 and L^2.
(d) G1(x) = int_{x-1}^x G1 for x >= 1, and 1 - 2 ln 2 <= G1(x) <= 0 for all
    x >= 0.

*Proof.* On [0,1), (5.1) reads r = 1 + int_0^x r, so r = e^x. On [n, n+1),
n >= 1, with r known on [0, n), (5.1) reads r(x) = c_n(x) + int_n^x r with
c_n(x) := int_{x-1}^n r continuous. Its unique locally bounded solution is
r(x) = c_n(x) + int_n^x e^{x-y} c_n(y) dy (put rho = int_n^x r; then
rho' = c_n + rho, rho(n) = 0). Inductively c_n >= 0, so r >= 0. For x >= 1,
r(x) = int_{x-1}^x r is continuous, r(1) = int_0^1 e^y = e - 1, and
subtracting int_{x-1}^x 2 = 2 gives the equation for g. This is (a).

(b) Let Lam(x) be the left side. Writing M(x) := int_0^x (y+1) g(y) dy,
Lam(x) = M(x) - M(x-1) - x (G1(x) - G1(x-1)). M and G1 are absolutely
continuous, and for almost every x > 1,
Lam'(x) = (x+1)g(x) - x g(x-1) - (G1(x) - G1(x-1)) - x(g(x) - g(x-1))
= g(x) - int_{x-1}^x g = 0 by (a). So Lam is constant on [1, inf), and
Lam(1) = int_0^1 y (e^y - 2) dy = 1 - 1 = 0.

(c) For x >= 1, by (a) and (b),
g(x) = int_{x-1}^x g - 2 Lam(x) = int_{x-1}^x (1 - 2(y - x + 1)) g(y) dy, and
int_0^1 |1 - 2v| dv = 1/2, so |g(x)| <= (1/2) sup_{[x-1,x]} |g|. Let
S_n := sup_{[n,n+1]} |g| for n >= 1, attained since g is continuous there.
Pick x* in [n+1, n+2] with |g(x*)| = S_{n+1}. As [x*-1, x*] lies in
[n, n+2], S_{n+1} <= (1/2) max(S_n, S_{n+1}). If S_{n+1} > S_n this forces
S_{n+1} = 0, a contradiction; so S_{n+1} <= S_n and then S_{n+1} <= S_n / 2.
On [0,1), |g| <= 1.

(d) Integrate (b) by parts (G1 is absolutely continuous):
0 = [(y - x + 1) G1(y)]_{x-1}^{x} - int_{x-1}^x G1 = G1(x) - int_{x-1}^x G1.
On [0,1], G1(x) = e^x - 1 - 2x decreases on [0, ln 2] and increases on
[ln 2, 1], with G1(0) = 0, G1(ln 2) = 1 - 2 ln 2 and G1(1) = e - 3 < 0. So
m0 := 1 - 2 ln 2 <= G1 <= 0 on [0,1]. Suppose m0 <= G1 on [0, n]. For x in
[n, n+1], D := G1 - m0 satisfies
D(x) = int_{x-1}^n D + int_n^x D >= int_n^x D. Then I(x) := int_n^x D has
I' = D >= I and I(n) = 0, so (e^{-x} I)' >= 0, I >= 0 and D >= I >= 0. The
upper bound is the same argument applied to -G1. ∎

## 6. Lemma 5: the correlation of g

**Lemma 5.** Let A(x) := int_0^inf g(y) g(y + x) dy for x >= 0. Then A is
continuous, A(x) <= A(0), A(x) -> 0 as x -> inf, and

    A(x) = e^x - 2x - 2/3   for 0 <= x <= 1.     In particular A(0) = 1/3.

*Proof.* Continuity, A(x) <= A(0) (Cauchy–Schwarz) and A(x) -> 0 follow from
Lemma 4(c). Extend g by -2 on the negative axis (that is, r = 0 there). By
Lemma 4(a), on [0, inf) the function g is an absolutely continuous function
minus 1_{[1,inf)}: it has derivative g(z) - g(z-1) for almost every z > 0
(on (0,1) this is e^z = g(z) + 2) and one jump, of size -1, at z = 1. So for
y >= 0 and 0 <= x1 < x2,

    g(y + x2) - g(y + x1)
      = int_{x1}^{x2} [ g(y+x) - g(y+x-1) ] dx - 1[ x1 < 1 - y <= x2 ].

Multiply by g(y) and integrate over y > 0 (Fubini: bounded, exponentially
decaying). The last term gives int_{x1}^{x2} g(1-x) 1[x<1] dx. Hence A is
locally Lipschitz and, for almost every x,

    A'(x) = A(x) - B(x) - g(1-x) 1[x<1],   B(x) := int_0^inf g(y) g(y+x-1) dy.

For x > 1, B(x) = A(x-1). For 0 < x < 1, splitting at y = 1 - x,
B(x) = -2 G1(1-x) + A(1-x). With G1 and g explicit on [0,1],
2 G1(1-x) - g(1-x) = e^{1-x} + 4x - 4. So

    A'(x) = A(x) - A(1-x) + e^{1-x} + 4x - 4    (0 < x < 1),      (6.1)
    A'(x) = A(x) - A(x-1)                        (x > 1).          (6.2)

Put D(x) := A(x) - A(1-x) on [0,1]. Adding (6.1) at x and at 1-x,
D' = e^x + e^{1-x} - 4, and D(1/2) = 0, so D(x) = e^x - e^{1-x} - 4x + 2.
Then (6.1) reads A' = e^x - 2, so A(x) = e^x - 2x + C on [0,1].

By (6.2), Phi(x) := A(x) - int_{x-1}^x A has Phi' = 0 on (1, inf); as
A -> 0, Phi = 0 on [1, inf). Then Psi(x) := int_{x-1}^x (s - x + 1) A(s) ds
has Psi' = Phi = 0 and Psi -> 0, so Psi = 0 on [1, inf). Finally
Psi(1) = int_0^1 s (e^s - 2s + C) ds = 1 - 2/3 + C/2, so C = -2/3. ∎

## 7. Lemma 6: the weight

**Lemma 6.** Let h(x) := 2x + 2 + 2 G1(x) - g(x) - A(x) for x > 0. Then
h(x) = 8/3 for 0 < x < 1, and h(x) >= 17/3 - 4 ln 2 > 8/3 for x > 1.

*Proof.* On (0,1) substitute g = e^x - 2, G1 = e^x - 1 - 2x and
A = e^x - 2x - 2/3: the exponentials and the terms in x cancel and
2 - 2 + 2 + 2/3 = 8/3 remains. For x > 1, Lemma 4(a) gives
g(x) = G1(x) - G1(x-1), so h(x) = 2x + 2 + G1(x) + G1(x-1) - A(x). By
Lemma 4(d) and Lemma 5, h(x) >= 2 + 2 + 2(1 - 2 ln 2) - 1/3 = 17/3 - 4 ln 2.
This exceeds 8/3 exactly when ln 2 < 3/4, that is 16 < e^3, which holds
since e > 2.7 and 2.7^3 = 19.683. ∎

## 8. Proof of Theorem A

Fix lam > 0 and let nu_lam := 2 lam delta_0 + 2 g(tau/lam) dtau on [0, inf).
It is a finite signed measure (Lemma 4(c)), and
4 Leb + nu_lam = 2 lam delta_0 + 2 r(tau/lam) dtau >= 0 (Lemma 4(a)). Apply
Proposition 3. Using evenness of R, T(0) = 1/2 and Fubini:

    int T dnu_lam = lam + 2 lam int_0^inf R(s) G1(s/lam) ds;

    (1/8) int int R dnu_lam dnu_lam
        = (lam^2/2) a0 + lam int_0^inf R(s) g(s/lam) ds
                       + lam int_0^inf R(s) A(s/lam) ds

(atom–atom 4 lam^2 R(0); atom–density, twice, 8 lam int_0^inf R g(./lam);
density–density 8 lam int_0^inf R(s) A(s/lam) ds);

    G = lam int_0^inf R(s) 2(s/lam) ds,     lam = lam int_0^inf R(s) 2 ds.

Adding,

    alpha >= lam int_0^inf R(s) h(s/lam) ds - (lam^2/2) a0.

By Lemma 6, h >= 8/3 off a null set; by (v), R >= 0; and int_0^inf R = 1/2.
So alpha >= (4/3) lam - (a0/2) lam^2 for every lam > 0. Taking
lam = 4/(3 a0) gives alpha >= 8/(9 a0). Since 0 < a0 <= beta,
alpha * beta >= alpha * a0 >= 8/9. ∎

## 9. Where each hypothesis is used, and what is not new

| Hypothesis | Used in |
|---|---|
| supports, sigma >= 2 ups | Lemma 1: the two ends never meet one window |
| (i) plateau | Lemma 1, identities (2.1), (2.2) |
| (ii) unit mass | int R = 1 and T(0) = 1/2; Lemma 1(b); Lemma 2; identity (I3) |
| (iii) | Lemma 1(a) |
| (iv) | last line of Section 8 |
| (v) | Section 8 only, to bound int R h below |
| (vi) | Lemma 1(b) |

Not used: nonnegativity of any atom, any symmetry, any grid, the value of
ups, or more than two moments.

Attribution of the argument:

- Proposition 3, with Lemma 2, is Lemma 3.1 of Akwei's "The limit of
  vector-valued smoothing for Sidon sets", proved there for two-sided
  continuum certificates with nonnegative kernels. The proof here is the
  same computation. That its right side depends on the kernels only through
  R is stated there.
- Lemma 5 is Akwei's Lemma 4.2, with the same proof.
- Lemma 6 on (0,1), the choice of nu_lam and Section 8 are Akwei's
  Lemma 4.3 and Theorem 4.4.
- The extension from nonnegative kernels to signed ones with nonnegative
  aggregate correlation is this repository's 10 October derivation, there
  for reflected kernels on a grid.
- Different here: Lemma 1 (the passage from Definition 2.2); Lemma 4(b)–(d),
  which replace the cited renewal theorem and Wald identity by one averaging
  identity; and the bound G1 >= 1 - 2 ln 2, which removes the case split in
  the proof of Lemma 6 for x > 1.

## 10. Obligations for review (Stage 5)

1. Re-derive Lemma 1 from the paper's Definition 2.2 without this text,
   including which end pairs with the reflected window.
2. Check the three Fubini uses and the almost-everywhere differentiation in
   Lemmas 4(b) and 5.
3. Confirm with the PDF, not the text extraction, that (ii) is per atom and
   that (v) is the autocorrelation as read here.
4. Confirm the statement numbers quoted from Akwei's manuscripts against the
   PDFs.
5. Decide whether the note should also state the result for general square
   integrable random functions; nothing here needs finiteness of the mixture
   beyond convenience.

## Appendix: float checks (not proof)

Scratch scripts outside the repository, run 11 November 2026, numpy and
scipy only, a few seconds each.

- Renewal lemma, grid step 1/4000 on [0, 14]: min G1 = -0.386294 at
  x = 0.6933 (claim 1 - 2 ln 2 = -0.386294 at ln 2); max G1 = 0;
  G1(14) = -0.333333; the identities of Lemma 4(b) and 4(d) hold to 4e-9;
  successive ratios of sup |g| on unit intervals are at most 0.181;
  A(0) = 0.3333333; A matches e^x - 2x - 2/3 on [0,1] to 2e-8; h = 2.6666667
  on (0,1); min of h on [1, 10) is 3.666917, just after x = 1.
- Embedding: two-sided ramp certificates written literally as WT witnesses
  satisfy (i)–(vi) on the grid to 1e-15, with alpha = 1 + EnL + EnR and
  beta = a0 in window-length units; 2 sqrt(alpha beta) = 1.8858482 at
  m = 32, L = 8 and 1.8856757 at m = 64, L = 8.
