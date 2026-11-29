# Genuine end atoms through three points: N = 5000, the eigenvalue trend, and the whole end zone (15 November 2026)

Open question (Part XII): *Genuine end atoms, as a construction. … Still open: N = 5000, where the eigenvalue margin (0.31δ at
N = 2000, 0.15δ at N = 3000) shows whether the trend holds; and a genuine whole end zone, which the deterministic-atom hole model
cannot carry (it would need 2|D|·δ ≈ 7.4 against 1).*

## Answer in brief

1. **N = 5000 passes.** The genuine-atom point with m = 5 marks per end (t = 1.2, c_s = 1) passes every three-point check at
   **every one of its 4758 conditioning points**. That is a full pass, run on the laptop on 15 November; a first sample of 722
   points had already found the same minimum. Lifted budgets are ≤ 1, complement excess is 0, λ(M_z) ≥ 0.0556δ (z = 2524) and
   λ(M − M_z) ≥ 0.2549δ (z = 4170).
   Σf = 75.521, with a shortfall of 3.12 against √N + (2√2/3)N^(1/4) (3.20 at N = 2000, 3.73 at N = 3000). The best pair-level
   genuine-atom point (det_atoms.py) has Σf = 76.593 (m = 6), so the three-point cost is 1.07 here, against 0.38 and 0.36 before.
   m = 6 does badly once the slack c_s = 1 is required: its cap binds, its pair covariance has no room left, and Σf ≤ 72.76.
   It was not run through the three-point check.
2. **The trend is not an N-trend.** The margin did keep falling along the sequence of chosen points (0.310 → 0.155 → 0.056δ).
   But at a fixed number of marks it **rises** with N: m = 3 goes 0.310 → 0.399δ (N = 2000 → 3000); m = 4 goes −0.052 → +0.155
   → +0.353δ (N = 2000 → 3000 → 5000); m = 5 goes −0.256 → +0.056δ (N = 3000 → 5000). What shrinks the margin is the ratio m/m₀ of marks to the
   full atom size m₀ = N^(1/4)/√2, which the best-Σf choice pushes toward 1. At a fixed ratio the margin also rises with N:
   - at m/m₀ ≈ 0.65 it goes from 0.310δ (N = 2000) to 0.353δ (N = 5000);
   - at m/m₀ ≈ 0.85 it goes from −0.052δ (N = 2000) to +0.056δ (N = 5000).

   Every point with m/m₀ ≤ 0.8 passed.
3. **The binding conditioning point is structural.** At N = 2000 and N = 5000 the minimum of λ(M_z) is a sharp, isolated dip
   at the bulk site wedged among the removed midpoints of two marks at the centre: z = 999 at N = 2000, z = 2524 at N = 5000,
   where 2z lies among the cross sums R1 + R2. Background values nearby are about 0.09δ at N = 5000.
4. **Whole end zone: the 7.4 is a zero-frequency effect, and it can be removed.** Making the zone genuine moves its internal pairs onto the lags of D
   with weight 1, and frees the fractional zone–zone pair mass at every other lag below w. Giving that mass back to the bulk at
   those lags, in the shape of the fractional zone's autocorrelation, cancels the zero-frequency deficit. The low-frequency hole
   symbol falls from 145, 365 and 761 to 86, 85 and 85 ≈ 1/ψ_max (N = 10⁴; κ = w/H = 0.5, 1, 1.5). This is at the pair level.
   **Two other constraints then bind**, and the whole zone is still not carried at O(1) cost for N ≤ 10⁵:
   - the zone's own Fourier peaks, sup over θ ≥ 2π/w of |Ẑ_L(θ)|² + |Ẑ_R(θ)|². These must stay below about 1/ψ_max ≈ 0.74√N,
     but random-like zones reach about k·log w (136–366 at N = 10⁴–10⁵, κ ≥ 1);
   - forced emptiness at Z ± D just past the zone. It covers a fixed fraction of [w, 2w) at every N (0.1, 0.4 and 0.6 at
     κ = 0.5, 1 and 1.5), so left alone it costs Θ(N^(1/4)). Giving the mass back on the allowed sites recovers only part of it
     at N = 10⁴.

Everything here is floating-point numerics on explicit points. Nothing is a proof.

## 1. The three-point check at N = 5000

**Code.** `ga3f.py` is a faster re-implementation of `ga3.py` (13 November). It builds the same point and the same lift (forced
zeros, Kirkwood with zeros on progressions and at mark lags, Theorem 6.8's reductions) and runs the same checks. The changes:
zero patterns come from index lists, lag sums use one bincount, the Schur complements are applied as operators with the z
coordinate decoupled, eigsh is warm-started, spawned worker processes memory-map the point from the work directory, and
per-chunk files make runs resumable. Per-z results are kept.

**Regression against the 13 November record (N = 2000, m = 3).**
- `test_equiv.py` gives an identical δ, W and Γ. T, E and B_red agree to 1e-14 at 7 conditioning points, with and without
  reductions, and the eigenvalues agree to 10 digits.
- The full pass 1 reproduces R_max = 0.0658 with no capped lags.
- Pass 2 over the index ranges where the 13 November minima occurred reproduces λ(M_z) = 0.3101δ (z = 999) and
  λ(M − M_z) = 0.4194δ (z = 317).
- Pass 1 is 6× faster on one worker.

**Choice of point.** All runs use c_s = 1 and three-point Σf. m = 6 loses because the cap 1/(1 + 2|D|) binds there.

| m | t = 1.0 | t = 1.2 | t = 1.414 |
|---|---|---|---|
| 4 | 74.241 | 74.104 | 73.957 |
| 5 | 75.494 | **75.521** | 75.373 |
| 6 | 72.758 | 71.692 | 70.401 |

**Result (N = 5000, m = 5, t = 1.2).**
- δ√N = 1.0249, Σf = 75.521, 4758 bulk sites.
- Pair covariance λ_min = 17.8δ²; every pair budget ≤ 1.
- Pass 1 over all 4758 points: largest reduction 0.033, no lag whose excess exceeds its reducible mass.
- Pass 2 at all 4758 points (laptop, 12 workers, 81 min): max lifted budget 1.000000, complement excess 0,
  λ(M_z)/δ ≥ +0.0556 (z = 2524), λ(M − M_z)/δ ≥ +0.2549 (z = 4170). Pass 1 there reproduced the sandbox exactly (largest
  reduction 0.0328, 7261 nonzero reductions).
- The earlier sandbox sample of 722 points (every 8th, the centre ±60, 12 at each edge) gave λ(M_z)/δ ≥ +0.0556 (z = 2524) and
  λ(M − M_z)/δ ≥ +0.2550 (z = 4173).
- Sherali–Adams inputs: max ψ = 1.357δ, W ∈ [0, 3.54], max ψW² = 0.246, 2·max ψ·max W = 0.139.

**Coverage.** Every conditioning point was checked. The sampling argument used before the full pass holds up. Outside the
midpoint cluster, λ(z) is smooth: adjacent points differ by at most 0.0012δ, and samples 8 apart by at most 0.0017δ. The only
dips are next to removed sites, so the 722-point sample had already found the minimum of λ(M_z). The lowest of the 4036 points
the sample skipped is 0.0903δ. The minimum of λ(M − M_z) moved by 0.0001δ.

The full pass took 81 min on the laptop with 12 workers (`python ga3f.py 5000 5 1.2 1.0 1 12`; about 11 GB of RAM). Pass 1
took 5 min. The log is `run_5000_m5_full_laptop.log`.

## 2. What drives the margin

| N | m | m/m₀ | t | z checked | λ(M_z)/δ min | λ(M − M_z)/δ min | pair λ_min/δ² | Σf | shortfall |
|---|---|---|---|---|---|---|---|---|---|
| 2000 | 3 | 0.63 | 1.0 | all 1957 (13 Nov) | +0.310 | +0.419 | 19.2 | 47.830 | 3.20 |
| 2000 | 4 | 0.85 | 1.0 | 209 | **−0.052** | +0.133 | 5.8 | 47.677 | 3.35 |
| 3000 | 3 | 0.57 | 1.0 | 284 | +0.399 | +0.435 | 24.2 | 57.883 | 3.87 |
| 3000 | 4 | 0.76 | 1.0 | 271, centre dense | +0.155 | +0.300 | 16.2 | 58.022 | 3.73 |
| 3000 | 5 | 0.96 | 1.2 | 271 | **−0.256** | +0.021 | 1.0 | 59.290 | 2.46 |
| 5000 | 4 | 0.67 | 1.0 | 251 | +0.353 | +0.407 | 28.6 | 74.241 | 4.40 |
| 5000 | 5 | 0.84 | 1.2 | all 4758 | +0.056 | +0.255 | 17.8 | 75.521 | 3.12 |

"z checked" is every 16th point (every 32nd at N = 5000, m = 4), plus the centre ±40 and 12 points at each edge, unless stated.
Every failure is in λ(M_z) at the centre. Lifted budgets and complements passed in every run.

The N = 3000, m = 4 recheck samples the centre densely and confirms the published 13 November value (0.1546δ; the earlier run
used every 15th point). Smaller m buys margin at a cost in Σf of roughly 1.3 per mark at N = 5000. Points near m/m₀ ≈ 1 fail
for two reasons. Their pair covariance has little room left (λ_min/δ² of 1–6, against 16–28 for the points that pass). And the
midpoint cluster at the centre grows like m².

## 3. A genuine whole end zone at the pair level (`zone.py`)

**Model.**
- Left zone Z_L ⊂ [0, w), w = κH: the compact Ruzsa half R1 of det_atoms plus ramp points, one per unit of the fractional
  profile's mass on [z₀, w). Each ramp point is jittered within its quantile cell and snapped to the nearest site that keeps
  Z_L ∪ Z_R Sidon; the best of 9 draws is kept, then the spectrum is flattened by coordinate descent. The right zone is built
  in the same way.
- The bulk carries the same renewal profile on [w, N − w], capped as in det_atoms.
- **Forced at the pair level by a genuine zone.** Every lag d ∈ D = Z − Z already carries a zone–zone pair, so its budget is full.
  Hence ψ_y = 0 when |y − a| ∈ D for some zone point a, and Γ(x, y) = 0 for bulk pairs at lags in D.
- **Compensation.** At lags d ∉ D below N/2, W = 1 + b(d) with b = min(β·s(d), budget room). Here s is the fractional
  ramp–ramp plus atom–ramp pair mass, which the genuine ramp now concentrates on D, rescaled so that Σ s = the number of non-atom
  hole lags.
- **Checks:** every budget (FFT), W ≥ 0, ψW ≤ 1, and λ_min of the bulk covariance on its support (Lanczos with FFT matvecs).
  This is ĥ₂ with c_s = 0: no distinct sums and no three-point constraints.

**What the 7.4 was.** At κ = 1.5, t = 1.2 the zone has about 2N^(1/4) points per end and 2|D_int|/√N = 7.60 (N = 10⁴). That is
the figure quoted in Part XII, and in the hole model it sits at zero frequency. Symbol on bulk lags at δ√N = 1, N = 10⁴:

| κ | zone points per end | hole model, sup | with compensation, θ < 2π/w | with compensation, θ ≥ 2π/w | 1/ψ_max | binding eigenvector |
|---|---|---|---|---|---|---|
| 0.5 | 9 | 145 | 86 | 71 | 85 | lowest mode at low frequency (all power below 2π/w) |
| 1.0 | 14 | 365 | 85 | 120 (period 52) | 85 | oscillating (no power below 2π/w) |
| 1.5 | 20 | 761 | 85 | 156 (period 18) | 98 | oscillating, 89% of mass beyond 2w from the ends |

**Values (pair level, c_s = 0).** Shortfall is against √N + (2√2/3)N^(1/4).

| N | m | κ | model | δ√N | Σf | shortfall |
|---|---|---|---|---|---|---|
| 2000 | 3 | 0 | hole (= det_atoms) | 1.0245 | 48.210 | 2.82 |
| 2000 | 3 | 0.5 | hole | 1.0496 | 47.833 | 3.19 |
| 2000 | 3 | 0 | cut-only | 1.0579 | 49.586 | 1.44 |
| 2000 | 3 | 0.5 | compensated, flattened | 1.0804 | 49.356 | 1.67 |
| 2000 | 3 | 1.0 | hole | infeasible at δ√N = 0.5 | | |
| 2000 | 3 | 1.0 | compensated, flattened | 1.1745 | 44.567 | 6.46 |
| 10⁴ | 7 | 0 | cut-only | 1.0394 | 107.645 | 1.78 |
| 10⁴ | 7 | 0.5 | compensated, flattened, mass returned | 1.0291 | 106.772 | 2.66 |
| 10⁴ | 7 | 1.0 | compensated, flattened | 1.1127 | 102.271 | 7.16 |
| 10⁴ | 7 | 1.0 | + mass returned (window 1200) | 1.0193 | 104.266 | 5.16 |
| 10⁴ | 7 | 1.5 | compensated, flattened | 0.8556 | 76.197 | 33.2 |
| 10⁵ | 13 | 0 | cut-only (det_atoms: 330.962) | 1.0360 | 330.970 | 2.02 |
| 10⁵ | 13 | 0.5 | compensated, β = 1 / 1.15 | 0.9995 / 1.0106 | 323.995 / 326.734 | 9.00 / 6.26 |
| 10⁵ | 13 | 1.0 | compensated, flattened | 0.8820 | 278.341 | 54.7 |

**Reading.**
- At N = 10⁵ the full-size atoms (m = 13 ≈ m₀) already use all the zero-frequency room by themselves: the atom hole symbol is
  313 = 1/ψ_max. Any residual of the ramp's compensation then lowers δ. At κ = 0.5 the residual is 5 units, which costs about
  1.6% of δ.
- For κ ≥ 1 the binding mode is the zone's own Fourier peak. That is a finite-size effect for random-like zones
  (k·log w/√N ~ N^(−1/4)·log N), but at N ≤ 10⁵ it dominates.
- The forced emptiness of Z ± D past the zone is scale-invariant. It is the one cost here that could be Θ(N^(1/4)); whether the
  bulk can carry density δ on the allowed sites (a fraction 1 − φ of [w, 2w)) at O(1) cost is open.
- Side observation: at κ = 0, cutting W only at over-full lags, instead of lowering δ, raises det_atoms' point (shortfall 1.44
  against 2.82 at N = 2000, 1.78 against 2.10 at N = 10⁴). Those points have λ_min = 0, so they leave no room at three points.

## Still open

- N = 10⁴ with m/m₀ ≈ 0.8. The full pass at N = 5000 is done.
- The whole end zone:
  - zones with flatter spectra (an optimisation over Sidon placements, not jitter);
  - an exactly matched compensation when the atoms are full size;
  - the cost of the forced emptiness of Z ± D, which decides whether a whole genuine zone costs O(1) or Θ(N^(1/4)) at the pair
    level;
  - then the three-point version (cross sums of the whole zone, progressions, midpoints, slack).

## Files

**Three-point check**
- `ga3f.py`, `test_equiv.py`
- `results_genuine_atoms_N5000.json`: every ga3f result
- `ga3f.py` runs on Windows as well: its workers are spawned and memory-map the point from the work directory. It needs
  `ga3.py`, `det_atoms.py`, `construct.py`, `sets.py` and `renewal.py` in the same folder.
- `ga3f_5000_5_full.csv`: the full pass at N = 5000, m = 5, all 4758 conditioning points (z-index, site, λ(M_z)/δ,
  λ(M − M_z)/δ to 4 decimals). Lifted budgets are ≤ 1 and the complement excess is 0 at every one of them. At the 722 points it
  shares with the sandbox sample, the two runs agree to all 6 decimals the laptop export printed.
- `ga3f_5000_5_per_z.csv`: the 722-point sandbox sample at N = 5000, m = 5 (index, site, λ(M_z)/δ, λ(M − M_z)/δ).

**Whole end zone**
- `zone.py`, `zscan.py`, `zscan2.py`, `zdiag.py`

**Logs**
- `logs_genuine_atoms_N5000.txt`: every sandbox run log of both parts, with progress lines removed
- `run_5000_m5_full_laptop.log`: the full pass at N = 5000 on the laptop
- `zone_console_runs.txt`: the zone runs that printed to the console, and a note on superseded rows in `zone_scaling.log`

**Dependencies** (unchanged, in the project): `ga3.py`, `det_atoms.py`, `construct.py`, `sets.py`, `renewal.py`.

**Usage**
- `python3 ga3f.py N m t c_s [zstep] [workers] [zlist.npy | auto:hw]`
- `python3 zscan2.py N t m kappa renorm seeds flatten_passes [c_s]`, with the environment variable `BETA` for β
