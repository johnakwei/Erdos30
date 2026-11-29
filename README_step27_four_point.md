# Step 27 — a sharp uniform bound for ρ on the hole block, and Theorem 27

Continues Step 26 (step26_four_point/README_step26_four_point.md). Same model: cyclic bulk model on ℤ_n, n odd, θ = 0.3,
δ = (−2.8 + √(7.84 + 4n))/(2n), ℓ = ⌊0.7/δ⌋, θ_e = 1 − δℓ, hole lags 2 ≤ d < 2ℓ, Q = γ_c²/(δθ_e), γ_c = 0.65.
Step 26's Lemma X reduced the line-constant term of B_L(ε₀) to ℓ·sup over off-diagonal hole pairs of |ρ| (plus O(1/ℓ)),
and fed it Step 24's global ρ̄ ≈ 2.95/ℓ. This step proves a bound for the hole block itself.

Labels: **proved**, **certified** (finite computation, floating point), **measured**.

## Outcome

| item | answer |
|---|---|
| The ask | Prove a sharper uniform bound for ρ on the hole block (bound 2.95/ℓ, measured about 1.6/ℓ) and push it into the limit. |
| Lemma H | **Proved, every odd n ≥ 495:** sup over off-diagonal hole pairs of \|ρ\| ≤ ρ_H(n), an explicit function of n (§2). |
| How sharp | **Certified:** ρ_H is within 0.1–0.9% of the exact ℓ·sup_hole\|ρ\| at n = 801, 1601, 3201 (1.454 / 1.442, 1.683 / 1.680, 1.629 / 1.628). **Proved (limit):** ℓ·sup_hole\|ρ\| → (δℓ)²(Q/ℓ + 8/5) = 0.49·(2.01190 + 1.6) = **1.76983**, attained at the corner pair (2, 3), and ℓρ_H → the same number. This lever is now exhausted: the earlier "measured 1.44–1.68" was moderate-n values of a quantity whose limit is 1.770. |
| Theorem 27 | **Proved:** ℓ‖Δ_CUL(ξ)‖ ≤ U₂₇(n) for every odd n ≥ 495, ξ ≤ 3; U₂₇ is U₂₆ with ρ̄ replaced by min(ρ̄, ρ_H(n)) in Lemma X, nothing else changed. |
| How much it gains | **Certified (single n):** U₂₇(801) = 2,852 (U₂₆ 2,970), U₂₇(3201) = 1,022 (1,100), U₂₇(100,001) = 481 (538). **Measured (tail):** U₂₇ → **396.6** (U₂₆ → 447.9). Line-constant term c₁ℓX: 128.3 → 77.1 in the limit. |
| What is left | Limit 396.6 = B_η 162.6 + line constants 77.1 + line deviations 157.0 + B_L(e) 0.02. Against the measured ℓ‖Δ_CUL‖ ≈ 10–13 this is 30–40×. The line-constant input is now sharp, so further gains must come from V_band (157), B_η (163), or Step 23's Lemma 2 itself (the factor 8(δℓ)²(1 + 25/4ℓ)/p, which takes no cancellation in Ŵ). |

## 1. Where the maximum is

Exact ρ on every off-diagonal hole pair (check27.py, from Step 23's closed form): the maximum of \|ρ\| is always at the corner
pair {2, 3}, and it is positive. Write x = d/ℓ, y = d′/ℓ. In the limit ℓ·ρ → (δℓ)²(Q/ℓ + a(x, y) − κ(x, y)) with
a(x, y) = ∫(1 − g(s)g(s − x)g(s + y)g(s + y − x)) ds (the window deficit, g(s) = min(1, \|s\|)) and κ = (2/(δℓ))(g(y − x) + g(x + y))
(the four coincidences). At the corner a = 2∫₀¹(1 − s⁴) ds = 8/5 and κ = 0. Elsewhere a grows by at most the hull length
x + y while κ grows at rate 2/(δℓ) = 2.86 per unit of x + y, so the corner wins; the most negative value is −0.687 at
(x, y) = (0, 1). Step 24's ρ̄ took the worst window deficit (4ℓ) and the smallest Coin (0) at the same time; on the hole block
they cannot happen together, because a large deficit needs the four windows spread out, and that forces large coincidence terms.

## 2. Lemma H — proved

Hole pair k = {d, d′}, 2 ≤ d < d′ ≤ 2ℓ − 1, Δ = d′ − d, σ = d + d′ ∈ [5, 4ℓ − 3]. The window centres are 0, d, −d′, d − d′, all
in the interval [−d′, d] of length σ. From the closed form, 1 + ρ_k = (Q + n − Coin_k)/(n − Def_k), with
Def_k = A_k + Zs_k − Sm_k, A_k = Σ_t (1 − ΠG(t)), Zs = Σ_{t∈Z} ΠG ≥ 0 (13 zero points), 0 ≤ Sm ≤ 12 (72 smear points × 1/6).

**(H1) Def_k ≤ Dhi(σ) := min(4ℓ, σ + 1 + Tail(σ)) + Zb(σ).**
ΠG(t) ≥ ∏ of G at the four distances from t to the centres. On the σ + 1 points of [−d′, d] the term 1 − ΠG is at most 1.
At t = d + s or −d′ − s (s ≥ 1) the four distances are at least s, s + 1, s + ⌈(σ + 1)/2⌉, s + σ (because d ≥ 2, Δ ≥ 1 and
max(d, d′) ≥ (σ + 1)/2), so Tail(σ) = 2Σ_{s=1}^{ℓ−1}(1 − G(s)G(s + 1)G(s + h)G(s + σ)), h = ⌈(σ + 1)/2⌉. The union bound gives A ≤ 4ℓ.
Zeros: a form αt + β with \|α\| = 2 and β odd puts its zero near n/2 (ΠG ≤ 1); there are 4 such forms when σ is even (d, d′ both
odd) and 3 when σ is odd, none when both are even. Every other zero z has \|z\| ≤ 2σ, so ΠG(z) ≤ G(3σ)⁴.
Hence Zs ≤ Zb(σ) := nf + (13 − nf)G(3σ)⁴, nf = 4 (σ even), 3 (σ odd).

**(H2) Coin_k ≥ (2/δ)(1 − 3η̄)G(σ).** The four coincidences are the triples {0, d, d′}, {0, d, d − d′} (each G(Δ)/δ times
smear and η factors) and {0, d, d + d′}, {0, d, −d′} (each G(σ)/δ). The last two are never 3-term progressions for d ≠ d′, smear
factors are ≥ 1 and each η-sum is ≥ −3η̄. The first two are ≥ 0.

**(H3) Def_k ≥ ℓ + 2H(d) + H(Δ) − 12**, H(g) = Σ_{s=1}^{g} u(min(s, g − s)), u = 1 − G. Since 1 − ΠG ≥ max_i u(t − c_i), A is at
least the mass of the union of four tents. Sorted, the centres are −d′ < d − d′ < 0 < d with gaps d, Δ, d; between two consecutive
centres the maximum is attained by one of the two, which gives exactly ℓ + 2H(d) + H(Δ). (H(0) = 0, H(1) = 1,
H(g + 1) − H(g) = u(⌈g/2⌉), so 0 ≤ H(g + 1) − H(g) ≤ 1.)

**(H4) Coin_k ≤ ((1 + 3η̄)/δ)·c_k**, c_k = 2G(Δ)f₁ + 2G(σ)f₂ with f₁ = (1 + h(σ) + h(\|2d − d′\|) + h(\|2d′ − d\|))·1[d′ ≠ 2d],
f₂ = 1 + h(Δ), h(b) = 1/6 for b ∈ {2, 4, 6}. (The smear arguments of the σ-triples are Δ, 2d + d′ ≥ 7, d + 2d′ ≥ 8.)
In fact Coin_k = (1/δ)Σ_i c_i(1 + η-sum_i) exactly, so δCoin_k/c_k ∈ [1 − 3η̄, 1 + 3η̄].

**(H5) Corner pairs.** For σ ≤ σ₀ (σ₀ = 60; every pair when ℓ ≤ 150; σ₀ = 30 for ℓ > 2000) Def_k is evaluated exactly (the rho_fast.py
formula; it depends on ℓ only once n ≥ 18ℓ + 6, which holds for n ≥ 495: the window and near points are fixed integers, the far
points sit at distance ≥ ℓ from every centre, and coincidences among them are integer relations), and with (H4)

    (Q + n − ((1 + 3η̄)/δ)c_k)/(n − Def_k) − 1  ≤  ρ_k  ≤  (Q + n − ((1 − 3η̄)/δ)c_k)/(n − Def_k) − 1.

**Statement.** sup over off-diagonal hole pairs of \|ρ_k\| ≤ ρ_H(n) := max(R⁺, R⁻), where R⁺ is the maximum of the (H5) upper value over
corner pairs and of (Q + n − (2/δ)(1 − 3η̄)G(σ))/(n − Dhi(σ)) − 1 over σ > σ₀, and R⁻ is the maximum of minus the (H5) lower value
over corner pairs and of (max_k(Chi_k − Dlo_k) − Q)₊/(n − 4ℓ − 13) over the rest (Def ≤ 4ℓ + 13, Step 24).

*Making it O(ℓ) per n.* For ℓ > 150: Tail(σ) is non-increasing in σ, so it is evaluated on a geometric grid of levels and used at the
level below σ. For the negative side, pairs with a smear factor in (H4) (σ = 6, \|2d − d′\|, \|2d′ − d\| or Δ ∈ {2, 4, 6}; O(ℓ) pairs) are
listed exactly; for the others c_k ≤ 2G(Δ) + 2G(σ), and Φ(d, Δ) = 2w(G(Δ) + G(2d + Δ)) − (ℓ + 2H(d) + H(Δ) − 12), w = (1 + 3η̄)/δ,
is increasing in d while 2d + Δ + 2 ≤ ℓ (its step is 4w/ℓ − 2u(⌈d/2⌉) > 0 since w > ℓ/2) and non-increasing once 2d + Δ ≥ ℓ
(G(σ) = 1, H non-decreasing). So its maximum over d is at d ∈ {2, d_c, d_c + 1, d_max}, d_c = ⌊(ℓ − Δ)/2⌋. Checked against the
brute-force maximum over all pairs at ℓ = 16, 40, 160, 222 (equal). ∎

## 3. Exact checks — certified (check27.py)

Against the exact ρ, Def, Coin of every off-diagonal hole pair, and the exact η (check27_<n>.json):

| n (ℓ) | pairs | min Dhi − Def | min Def − Dlo | min Coin − Clo | min Chi − Coin | δCoin/c range (1 ± 3η̄) | sup\|η\|/η̄ | ℓ sup_hole\|ρ\| | ℓρ_H | ratio | ℓρ̄ (Step 24) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 495 (16) | 435 | 9.91 | 13.97 | 1.44 | 3.19 | 0.935–1.000 (0.890–1.110) | 0.62 | 1.428 | 1.524 | 0.937 | 4.707 |
| 801 (20) | 703 | 5.18 | 14.79 | 0.81 | 2.32 | 0.950–1.000 (0.924–1.076) | 0.69 | 1.442 | 1.454 | 0.992 | 4.113 |
| 1601 (29) | 1540 | 2.63 | 16.39 | 0.33 | 1.44 | 0.965–1.001 (0.954–1.046) | 0.77 | 1.680 | 1.683 | 0.998 | 3.691 |
| 3201 (40) | 3003 | 2.09 | 18.37 | 0.15 | 0.97 | 0.975–1.000 (0.970–1.030) | 0.84 | 1.628 | 1.629 | 0.999 | 3.329 |

Def_k from lemmas27.def_exact equals rho_fast.py's to 0 at all four n. (H1) and (H3) against the exact Def_k on every hole pair,
and n-freeness (Def_k identical at the two ends of the ℓ-class), at n = 495, 3201, 20001, 50001, 100001, 300001 (ℓ up to 384;
check27_def_<n>.json): all hold, max difference between class ends 0.

## 4. Theorem 27: values and scan

Certified values (uniform27_values.jsonl):

| n (ℓ) | ℓρ̄ (Step 24) | ℓρ_H | ℓX (Step 26) | ℓX (Step 27) | c₁ℓX (26) | c₁ℓX (27) | U₂₆ | U₂₇ |
|---|---|---|---|---|---|---|---|---|
| 495 (16) | 4.707 | 1.524 | 7.517 | 4.335 | 361.8 | 208.6 | 14,009 | 13,856 |
| 801 (20) | 4.113 | 1.454 | 5.561 | 2.903 | 246.4 | 128.6 | 2,970 | 2,852 |
| 1,107 (24) | 3.874 | 1.608 | 4.927 | 2.661 | 249.9 | 135.0 | 2,447 | 2,332 |
| 1,601 (29) | 3.691 | 1.683 | 4.415 | 2.408 | 233.4 | 127.3 | 1,922 | 1,816 |
| 3,201 (40) | 3.329 | 1.629 | 3.680 | 1.981 | 168.2 | 90.5 | 1,100 | 1,022 |
| 6,401 (56) | 3.154 | 1.635 | 3.346 | 1.826 | 144.4 | 78.8 | 804 | 739 |
| 20,001 (99) | 3.060 | 1.693 | 3.144 | 1.777 | 136.4 | 77.1 | 631 | 572 |
| 100,001 (222) | 3.017 | 1.749 | 3.048 | 1.780 | 135.1 | 78.9 | 538 | 481 |
| 10⁶ + 1 (700) | 2.961 | 1.759 | 2.970 | 1.767 | 129.3 | 76.9 | 471 | 419 |
| 10⁹ + 1 | 2.946 | 1.770 | 2.947 | 1.770 | 128.3 | 77.1 | 448.5 | 397.3 |
| 10¹¹ + 1 (limit) | 2.946 | 1.770 | 2.946 | 1.770 | 128.3 | 77.1 | 447.9 | 396.6 |

At small n the gain in U is smaller than the gain in ℓX because B_L(e) and V_band dominate there (n = 801: B_η 451, c₂V 659, B_L(e) 1,613).

**Measured (tail):** tail_scan27.json: 401 sampled ℓ-classes, ℓ = 990 … 99,790 in steps of 247 (both ends of each class); the
class values decrease throughout, from 415.8 at ℓ = 990 (n ≈ 2.0·10⁶) to 396.75 at ℓ = 99,790 (n ≈ 2.03·10¹⁰);
U₂₇(10⁹ + 1) = 397.27, U₂₇(10¹¹ + 1) = 396.64. (Coarser than Step 26's step of 24, because Lemma H's tables cost O(ℓ) per class.)

**Certified (full scan, every odd n from 495 to 2,000,001; 999,754 values; run in the cloud in four parts and merged):**
every n passes (first_ok_n = 495), the per-class maxima decrease from ℓ = 17 on, and

| for all odd n ≥ | 495 | 801 | 1,107 | 1,601 | 3,201 | 6,401 | 20,001 | 100,001 | 10⁶ + 1 |
|---|---|---|---|---|---|---|---|---|---|
| U₂₇(n) ≤ | 15,012 | 4,719 | 2,648 | 1,816 | 1,174 | 865 | 623 | 488 | 424 |

(class maxima; the n ≥ 495 value comes from the ℓ = 17 class at n = 523, where B_L(e) is large.) Step 26's own scan is still
running on the laptop, so a side-by-side threshold table is not filled in here.

## 5. What is left

1. **V_band** (157 in the limit): the P(q)-window pairing in V (Step 26 §8 item 2).
2. **B_η** (163): untouched since Step 24.
3. **Lemma 2 itself.** Its line-constant input is now sharp (1.770, the true limit), so c₁ℓX = 77 can only shrink through the
   factor 8(δℓ)²(1 + 25/(4ℓ))/p, i.e. through cancellation in Ŵ_ij (Step 23 §1 takes none).
4. **Moderate n.** At n ≤ 1601 B_L(e) and the non-band ℓ¹ term still dominate (Step 26 §8 item 3).

## Files

lemmas27.py (Lemma H as a function of n), uniform27.py (Theorem 27; values, scan in parts, merge), check27.py (every inequality
against the exact solution; --def mode for large ℓ), tail_scan27.py (sampled tail), _paths.py; outputs check27_<n>.json,
check27_def_<n>.json, check27_log.txt, uniform27_values.jsonl, uniform27_scan.json, uniform27_thresholds.json, tail_scan27.json;
certificate_step27.txt. Needs step21/lib, step23, step24, step25, step26 on the path (_paths.py).
Run: `python check27.py 495 801 1601 3201`, `python uniform27.py 801 3201`, `python uniform27.py --scan 495 2000001` (about 70 min
single process; or `--part` in four pieces and `--merge`).
