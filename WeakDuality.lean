/-
SidonBarriers/WeakDuality.lean — corrected Module 4 (statements only).

Follows "The limit of vector-valued smoothing for Sidon sets": §2.2 (two-sided
certificates), §2.3 (continuum certificates), Lemma 2.5, Proposition 2.3,
Lemma 4.1, Theorem 4.4, Corollary 4.5, Theorem 5.1. Built on HRQ
(github.com/d0d1/singer-theorem-lean @ 0c89058), Lean v4.29.0, Mathlib v4.29.0.
NOT YET COMPILED: every `sorry` is a proof still owed.

Changes from the original Module 4:
* The old `smoothing_spectral_lower_bound` was false: `b` was a free real, and its
  Wiener–Hopf hypothesis holds for `R*`, so `b = 0` gave `a·b = 0 < 8/9`. The floor is
  now a statement about `ContinuumCertificate`, with `a` and `b` computed from the data.
* The Wiener–Hopf identity is a standalone theorem about `R*`, not a hypothesis.
* Integrability is part of the certificate. In Lean a non-integrable function
  integrates to 0, so without these fields `a` and `b` could be gamed.
* New: discrete two-sided certificates over ℚ, the bridge to HRQ's `sidonMaximum`
  (Proposition 2.3), and the headline target `sidonMaximum_le_gamma_lin512`.
-/
import Mathlib
import Erdos30.FormalStatement

namespace SidonBarriers

open MeasureTheory

/-! ## The renewal density of `U(0, 1)` (Lemma 4.1) -/

/-- Renewal density `r = Σ_{n ≥ 1} U^{*n}` of the uniform distribution on `[0, 1]`, in
closed form: `r(t) = eᵗ + Σ_{j=1}^{⌊t⌋} (-1)ʲ t (t - j)^{j-1} e^{t-j} / j!` for `t ≥ 0`.
It is the derivative of the classical renewal function. Checked numerically against
Lemma 4.1(a) at t = 0.3, 0.99, 1.2, 1.7, 2.5, 3.3, 4.9, 7.25. -/
noncomputable def renewalDensity (t : ℝ) : ℝ :=
  if t < 0 then 0 else
    Real.exp t + ∑ j ∈ Finset.Icc 1 ⌊t⌋₊,
      (-1 : ℝ) ^ j * t * (t - j) ^ (j - 1) * Real.exp (t - j) / (j.factorial : ℝ)

theorem renewalDensity_of_lt_one {t : ℝ} (h0 : 0 ≤ t) (h1 : t < 1) :
    renewalDensity t = Real.exp t := by
  sorry

theorem renewalDensity_of_one_le_of_lt_two {t : ℝ} (h1 : 1 ≤ t) (h2 : t < 2) :
    renewalDensity t = Real.exp t - t * Real.exp (t - 1) := by
  sorry

/-- Lemma 4.1(a): the renewal equation `r = 𝟙_[0,1) + ∫_{max(0,t-1)}^t r`. -/
theorem renewalDensity_eq {t : ℝ} (ht : 0 ≤ t) :
    renewalDensity t =
      (if t < 1 then 1 else 0) + ∫ s in (max 0 (t - 1))..t, renewalDensity s := by
  sorry

/-- Lemma 4.1(b): `r - 2` decays exponentially. -/
theorem renewalDensity_sub_two_decay :
    ∃ C κ : ℝ, 0 < κ ∧ ∀ t : ℝ, 0 ≤ t → |renewalDensity t - 2| ≤ C * Real.exp (-κ * t) := by
  sorry

/-- The renewal multiplier `μ_w = 2w·δ₀ + 2 r(u/w) du` on `[0, ∞)`. It is used inside the
proof of Theorem 4.4 (`ContinuumCertificate.b_ge`); no statement depends on it. -/
noncomputable def renewalMultiplier (w : ℝ) : Measure ℝ :=
  ENNReal.ofReal (2 * w) • Measure.dirac 0 +
    (volume.restrict (Set.Ici 0)).withDensity
      (fun u => ENNReal.ofReal (2 * renewalDensity (u / w)))

/-! ## The linear kernel and its autocorrelation -/

/-- The extremal kernel `ρ(x) = 2x` on `[0, 1]`, zero elsewhere. -/
noncomputable def linKernel (x : ℝ) : ℝ := if 0 ≤ x ∧ x ≤ 1 then 2 * x else 0

/-- `R*(s) = (2/3)(1 - |s|)²(2 + |s|)` on `[-1, 1]`, zero elsewhere. -/
noncomputable def Rstar (s : ℝ) : ℝ :=
  if |s| ≤ 1 then 2 / 3 * (1 - |s|) ^ 2 * (2 + |s|) else 0

theorem Rstar_eq_autocorrelation (s : ℝ) :
    Rstar s = ∫ x in (0:ℝ)..1, linKernel x * linKernel (x + s) := by
  sorry

/-- Wiener–Hopf identity `(μ₁ ⋆ R*)(u) = 4` for `u ≥ 0` (proof of Theorem 5.1).
Checked numerically at u = 0, 0.3, 0.7, 1, 1.5, 2.4, 5. -/
theorem wienerHopf_Rstar {u : ℝ} (hu : 0 ≤ u) :
    2 * Rstar u + 2 * ∫ v in Set.Ioi (0:ℝ), Rstar (u - v) * renewalDensity v = 4 := by
  sorry

/-! ## Continuum certificates (§2.3) -/

/-- A continuum certificate with `K` kernels. -/
structure ContinuumCertificate (K : ℕ) where
  lam : Fin K → ℝ
  rho : Fin K → ℝ → ℝ
  ω : Fin K → ℝ → ℝ
  ω' : Fin K → ℝ → ℝ
  lam_nonneg : ∀ k, 0 ≤ lam k
  lam_sum : ∑ k, lam k = 1
  rho_nonneg : ∀ k x, 0 ≤ rho k x
  rho_support : ∀ k x, x ∉ Set.Icc (0:ℝ) 1 → rho k x = 0
  rho_integral : ∀ k, ∫ x in (0:ℝ)..1, rho k x = 1
  rho_memL2 : ∀ k, MemLp (rho k) 2 (volume.restrict (Set.Icc (0:ℝ) 1))
  ω_integrable : ∀ k, IntegrableOn (fun t => ω k t - 1) (Set.Ici 0)
  ω_memL2 : ∀ k, MemLp (fun t => ω k t - 1) 2 (volume.restrict (Set.Ici 0))
  ω'_integrable : ∀ k, IntegrableOn (fun t => ω' k t - 1) (Set.Ici 0)
  ω'_memL2 : ∀ k, MemLp (fun t => ω' k t - 1) 2 (volume.restrict (Set.Ici 0))
  /-- Covering at the end that sees `ρ_k`. -/
  cover : ∀ u : ℝ, 0 ≤ u → 1 ≤ ∑ k, lam k * ∫ x in (0:ℝ)..1, rho k x * ω k (u + x)
  /-- Covering at the end that sees the reflected kernel `ρ̄_k(x) = ρ_k(1 - x)`. -/
  cover' : ∀ u : ℝ, 0 ≤ u → 1 ≤ ∑ k, lam k * ∫ x in (0:ℝ)..1, rho k (1 - x) * ω' k (u + x)

namespace ContinuumCertificate

variable {K : ℕ} (c : ContinuumCertificate K)

/-- Kernel energy `a = Σ_k λ_k ‖ρ_k‖₂²`. -/
noncomputable def a : ℝ := ∑ k, c.lam k * ∫ x in (0:ℝ)..1, c.rho k x ^ 2

/-- Boundary cost `b = 1 + Σ_k λ_k ∫₀^∞ (ω_k² + ω'_k² - 2)`. -/
noncomputable def b : ℝ :=
  1 + ∑ k, c.lam k * ∫ t in Set.Ici (0:ℝ), (c.ω k t ^ 2 + c.ω' k t ^ 2 - 2)

/-- `a ≥ 1`, by Cauchy–Schwarz on each kernel and `Σ λ_k = 1`. -/
theorem one_le_a : 1 ≤ c.a := by
  sorry

/-- Theorem 4.4: `b ≥ 4w/3 - (w²/2)·a` for every `w > 0`.
Proof: weak duality (Lemma 3.1) with the multiplier `renewalMultiplier w`, plus the
renewal identity of Lemma 4.3. -/
theorem b_ge (w : ℝ) (hw : 0 < w) : 4 * w / 3 - w ^ 2 / 2 * c.a ≤ c.b := by
  sorry

/-- Corollary 4.5: `a·b ≥ 8/9`. Proof: `b_ge` at `w = 4/(3a)`, using `one_le_a`. -/
theorem eight_ninths_le_ab : 8 / 9 ≤ c.a * c.b := by
  sorry

/-- The floor for the second-order constant: `γ = √(ab) ≥ 2√2/3`. -/
theorem gamma_floor : 2 * Real.sqrt 2 / 3 ≤ Real.sqrt (c.a * c.b) := by
  sorry

end ContinuumCertificate

/-! ## Sharpness (Theorem 5.1) -/

/-- The boundary profile `ω = ¼(μ₁ ⋆ ρ)` of the linear kernel, written for all `t ≥ 0`:
`ω(t) = t·𝟙_[0,1)(t) + ∫₀¹ x·r(t - x) dx`, which is `eᵗ - 1` on `[0, 1)`. -/
noncomputable def linOmega (t : ℝ) : ℝ :=
  (if t < 1 then t else 0) + ∫ x in (0:ℝ)..1, x * renewalDensity (t - x)

theorem linOmega_of_lt_one {t : ℝ} (h0 : 0 ≤ t) (h1 : t < 1) :
    linOmega t = Real.exp t - 1 := by
  sorry

/-- The linear certificate of Theorem 5.1: `ρ(x) = 2x`, `ω = ¼(μ₁ ⋆ ρ)`, `ω' ≡ 1`.
Each field is true (covering sums equal 1, checked numerically at u = 0, 0.4, 1, 2.3, 6);
the proofs are owed. -/
noncomputable def linearCertificate : ContinuumCertificate 1 where
  lam _ := 1
  rho _ := linKernel
  ω _ := linOmega
  ω' _ _ := 1
  lam_nonneg := sorry
  lam_sum := sorry
  rho_nonneg := sorry
  rho_support := sorry
  rho_integral := sorry
  rho_memL2 := sorry
  ω_integrable := sorry
  ω_memL2 := sorry
  ω'_integrable := sorry
  ω'_memL2 := sorry
  cover := sorry      -- the covering sum equals ¼(μ₁ ⋆ R*)(u) = 1 by `wienerHopf_Rstar`
  cover' := sorry     -- ∫₀¹ ρ(1 - x)·1 dx = ∫₀¹ 2(1 - x) dx = 1

theorem linearCertificate_a : linearCertificate.a = 4 / 3 := by
  sorry

/-- `b = 2/3`; numerically `1 + ∫₀¹² (ω² - 1) = 0.666666666674`. -/
theorem linearCertificate_b : linearCertificate.b = 2 / 3 := by
  sorry

/-- The floor `a·b ≥ 8/9` is attained. -/
theorem ab_floor_attained : ∃ c : ContinuumCertificate 1, c.a * c.b = 8 / 9 :=
  ⟨linearCertificate, by rw [linearCertificate_a, linearCertificate_b]; norm_num⟩

/-! ## Discrete two-sided certificates (§2.2) and the bridge to `h(N)` -/

/-- Boundary weights `w ∈ ℚ^n`, extended by `1` beyond index `n`. -/
def extOne {n : ℕ} (w : Fin n → ℚ) (j : ℕ) : ℚ := if h : j < n then w ⟨j, h⟩ else 1

/-- A two-sided certificate at resolution `(m, L, K)`, with exact rational data so that
the covering inequalities can be checked by computation. -/
structure TwoSidedCertificate (m L K : ℕ) where
  p : Fin K → Fin m → ℚ
  lam : Fin K → ℚ
  u : Fin K → Fin (L * m) → ℚ
  v : Fin K → Fin (L * m) → ℚ
  p_nonneg : ∀ k i, 0 ≤ p k i
  p_sum : ∀ k, ∑ i, p k i = 1
  lam_nonneg : ∀ k, 0 ≤ lam k
  lam_sum : ∑ k, lam k = 1
  cover : ∀ q : Fin (L * m + 1),
    1 ≤ ∑ k, lam k * ∑ i : Fin m, p k i * extOne (u k) ((q : ℕ) + (i : ℕ))
  cover' : ∀ q : Fin (L * m + 1),
    1 ≤ ∑ k, lam k * ∑ i : Fin m, p k (Fin.rev i) * extOne (v k) ((q : ℕ) + (i : ℕ))

namespace TwoSidedCertificate

variable {m L K : ℕ} (C : TwoSidedCertificate m L K)

/-- `a = m · Σ_k λ_k Σ_i (p_i^(k))²` (2.2). -/
def a : ℚ := m * ∑ k, C.lam k * ∑ i, C.p k i ^ 2

/-- `b = 1 + (1/m) Σ_k λ_k Σ_{j < Lm} ((u_j^(k))² + (v_j^(k))² - 2)`. -/
def b : ℚ := 1 + (∑ k, C.lam k * ∑ j, (C.u k j ^ 2 + C.v k j ^ 2 - 2)) / m

/-- Lemma 2.5: read kernels and boundary vectors as step functions on cells of width `1/m`. -/
theorem exists_continuum :
    ∃ c : ContinuumCertificate K, c.a = (C.a : ℝ) ∧ c.b = (C.b : ℝ) := by
  sorry

/-- `b > 0`, from `exists_continuum` and `ContinuumCertificate.eight_ninths_le_ab`. -/
theorem b_pos : 0 < C.b := by
  sorry

/-- Proposition 2.3 (Hou–Zhao Theorem 2.1, two-sided form; proof in Appendix C):
`h(N) ≤ √N + √(ab)·N^{1/4} + O(1)`, stated against HRQ's `sidonMaximum`. -/
theorem sidonMaximum_le :
    ∃ c₀ : ℝ, ∃ N₀ : ℕ, ∀ N : ℕ, N₀ ≤ N →
      (Erdos30.sidonMaximum N : ℝ) ≤
        Real.sqrt N + Real.sqrt ((C.a * C.b : ℚ) : ℝ) * (N : ℝ) ^ ((1 : ℝ) / 4) + c₀ := by
  sorry

end TwoSidedCertificate

/-- **Headline target.** The verified linear-kernel certificate (m = 512, L = 8,
γ < 0.942809522) gives a machine-checked bound with constant below the 1 of HRQ's
`sidonMaximum_le_lindstrom`. Follows from `TwoSidedCertificate.sidonMaximum_le` once that
certificate is imported as a `TwoSidedCertificate 512 8 1` and its 8194 covering
inequalities and `a·b < 0.942809522²` are checked by computation. -/
theorem sidonMaximum_le_gamma_lin512 :
    ∃ c₀ : ℝ, ∃ N₀ : ℕ, ∀ N : ℕ, N₀ ≤ N →
      (Erdos30.sidonMaximum N : ℝ) ≤
        Real.sqrt N + 0.942809522 * (N : ℝ) ^ ((1 : ℝ) / 4) + c₀ := by
  sorry

end SidonBarriers
