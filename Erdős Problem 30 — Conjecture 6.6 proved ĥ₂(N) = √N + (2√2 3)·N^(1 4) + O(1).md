# Erdős Problem 30 — Conjecture 6.6 proved: ĥ₂(N) = √N + (2√2/3)·N^(1/4) + O(1)

Oct 14, 2026 · @John Akwei

## Summary

Conjecture 6.6 is now a theorem: ĥ₂(N) = √N + (2√2/3)·N^(1/4) + O(1), so the pair-level relaxation has second-order constant exactly 2√2/3. The lower half is proved with shortfall at most 2 + (8/3)D₊ + o(1) = 2.608 + o(1), where D₊ = 0.22817 is a constant of the renewal density. The same point also satisfies the distinct-sums and Sherali–Adams constraints (Lemma 6), so the result holds for the larger pair-level relaxation of Section 7.4.

- **Lower half (new).** The construction of Section 7.3 is modified in one way: the whole continuum measure, atoms and renewal profile together, is averaged over the same window of ℓ ≈ √N sites. The window commutes with the pair function. Of the four errors listed under Conjecture 6.6, the atom width and the short-lag atom–bulk pairs disappear, the reduction ψ̃ < ψ becomes the explicit constant D₊, and discretization becomes a lattice-count error of relative size 2/ℓ.
- **Upper half (closed gap).** Proposition 6.3 alone gives only the limsup. The O(1) upper bound follows from the certificates of Proposition 5.2 taken at resolution m ≈ N^(1/8)·√(log N), fed through Corollary C.2.
- **Dependencies.** Nothing new is assumed. The proof uses Lemma 4.1(b) (constants C₀, κ), Lemma 7.4, Lemma 7.5, Propositions 5.2 and 7.3 and Corollary C.2 of the limit manuscript. Because C₀ and κ are not explicit, the threshold N₀ is ineffective, exactly as in Proposition 5.2.
- **Checks.** The explicit points are feasible at N = 10⁴, 10⁵, 10⁶ and 10⁷, with shortfalls 2.70 to 2.62, each under the proved bound. A sharper lattice estimate, not written out, would lower the constant to about 1.1.

## Statement

Throughout, r is the renewal density of the uniform law on \[0, 1), g = r − 2, G₁(t) = ∫₀^t g and A(s) = ∫₀^∞ g(x)g(x + s) dx. The proof uses four facts from the limit manuscript, all already proved there.

- **(R1)** 1 ≤ r ≤ e, so −1 ≤ g ≤ e − 2. The upper bound is Lemma B.1(b). The lower bound holds on \[0, 2) by the explicit formulas (r = e^x ≥ 1 on \[0, 1) and r ≥ e − 1 on \[1, 2)), and r(x) = ∫ from x−1 to x of r carries it to all x.
- **(R2)** |g(x)| ≤ C₀e^(−κx) (Lemma 4.1(b)); in particular ‖g‖₁ ≤ C₀/κ.
- **(R3)** ∫₀^∞ g = −1/3 and ∫₀^∞ g² = 1/3 (proof of Lemma 7.4; Lemma 4.2).
- **(R4)** ℬ(s) ≤ s/2 for every s > 0, with equality on (0, 1) (Lemma 7.4). Here ℬ(s) = 1/6 − ½G₁(s) + ¼(g(s) + A(s)).

One new constant enters, the deficit of the end profile below the bulk:

```latex
D_+ \;=\; \int_0^\infty \Bigl(1-\tfrac{r(u)}{2}\Bigr)_+\,du \;=\; 0.228168\ldots
```

The value is numerical, accurate to about 10⁻⁸; analytically D₊ ≤ ½‖g‖₁. Only its finiteness matters for the O(1) claim.

**Theorem 6.6.** ĥ₂(N) = √N + (2√2/3)·N^(1/4) + O(1). More precisely:

1. **(Lower half.)** There is N₀, depending only on C₀ and κ, such that for every N ≥ N₀

```latex
\hat h_2(N) \;\ge\; \sqrt N + \tfrac{2\sqrt2}{3}N^{1/4} - 2 - \tfrac83 D_+ - 2\sqrt2\,N^{-1/4} - \varepsilon(N),\qquad \varepsilon(N)=O\bigl(N^{1/4}e^{-\kappa N^{1/4}/2}\bigr).
```

2. **(Upper half.)** With C₁ the constant of Proposition 5.2,

```latex
\hat h_2(N) \;\le\; \sqrt N + \tfrac{2\sqrt2}{3}N^{1/4} + \tfrac49 + \tfrac{3C_1}{32\sqrt2} + o(1).
```

In particular (ĥ₂(N) − √N)/N^(1/4) → 2√2/3. The lower constant is 2 + (8/3)D₊ = 2.6084…

| Object | Limit manuscript | V5 report |
| --- | --- | --- |
| Pair-level relaxation ĥ₂(N) | Definition 7.2 | Definition 6.2 |
| Every certificate bounds ĥ₂ | Proposition 7.3 | Proposition 6.3 |
| Flat pair function, ℬ(s) ≤ s/2 | Lemma 7.4 | Lemma 6.4 |
| Fejér hole, Γ = ffᵀ + D(I − δΦ\_ℓ)D + diag(ε) | Lemma 7.5 | construction text, Part VI |
| Explicit feasible points, numerical | Theorem 7.6 | Theorem 6.5 |
| This statement | Conjecture 7.7 | Conjecture 6.6 |
| Certificates with ab ≤ 8/9 + C₁(log m)/m² | Proposition 5.2 | Proposition 5.2 |
| Smoothing inequality, explicit O(1) | Corollary C.2 | Proposition 3.1, (3.4) |

## The construction

The feasible point is the Section 7.3 point with one change: the renewal profile is averaged over the same ℓ-site window as the atoms. The atom weight stays at β = 1, and H is lowered slightly instead.

**Parameters.** Given N, put

```latex
\delta=(N+2\sqrt N)^{-1/2},\qquad \ell=\lfloor 1/\delta\rfloor,\qquad c=\tfrac{\ell-1}{2},\qquad b=N-1-c,
```

```latex
H=\sqrt{2\ell(N-\ell)+16\ell^2D_+^2}\;-\;4\ell D_+,\qquad \mathcal L=\frac{N-\ell}{H},\qquad m_a=\frac{\delta H}{2}.
```

H is the positive root of H²/(2ℓ) = N − ℓ − 4HD₊, the balance the hole needs in Lemma 3.

**Continuum measure.** On \[c, b\] let

```latex
\rho(dy)=\delta\,\varphi\!\Bigl(\frac{y-c}{H}\Bigr)dy+m_a(\delta_c+\delta_b),\qquad \varphi(u)=1+\tfrac12 g(u)+\tfrac12 g(\mathcal L-u)\quad(0\le u\le \mathcal L).
```

By (R1), φ ≥ 0. In units of H this is the measure of Section 7.3 with both ends in place: bulk density 1, and at each end an atom ½ followed by the density ½r, that is ¼μ₁.

**Window average and hole.** Put

```latex
f(x)=\frac1\ell\,\rho\bigl([x-\tfrac\ell2,\;x+\tfrac\ell2)\bigr),\qquad \tilde\psi(x)=\min\Bigl\{f(x),\;\sqrt{\tfrac{\delta f(x)(1-f(x))}{1-\delta}}\Bigr\},
```

and let Γ = ffᵀ + D(I − δΦ\_ℓ)D + diag(ε), with D = diag(ψ̃/√δ) and ε = f − f² − (1 − δ)ψ̃²/δ, exactly as in Lemma 7.5.

**Elementary properties** (N ≥ N₀).

- f vanishes outside {0, …, N − 1}. The atom at c lies in the window of x exactly when x = 0, …, ℓ − 1, and the atom at b exactly when x = N − ℓ, …, N − 1. So f carries the plateau m\_a/ℓ on the first and last ℓ sites, as in (7.9).
- Every point of ℝ lies in exactly ℓ windows, so Σf = ρ(ℝ) = δ(N − ℓ) + δH(1 + G₁(𝓛)).
- √N − 1/√N < ℓ ≤ √N + 1, 1 − δ < δℓ ≤ 1 and δN ≥ √N − 1.
- √(2ℓ(N − ℓ)) − 4ℓD₊ ≤ H ≤ √(2ℓN), and 𝓛 ≥ N^(1/4)/2.
- m\_a/ℓ = δH/(2ℓ) ≥ δ, and f ≤ m\_a/ℓ + (e − 1)δ ≤ N^(−1/4) + 2N^(−1/2) < 1 − δ.

**Why the window.** Averaging a measure over a window of ℓ sites convolves its pair function with the triangle Λ\_ℓ(t) = ℓ⁻²(ℓ − |t|)₊ (Lemma 1). Lemma 7.4 makes the continuum pair function flat on (0, H), and convolution keeps it flat. The atoms' self-pairs become exactly (2m\_a²/ℓ)(1 − d/ℓ)₊, which is the profile of the Fejér hole.

In (7.9) only the atoms were spread. Atom–profile pairs at short lags and the finite atom width then had to be estimated separately; here they are part of one convolution.

## Four lemmas

Lemmas 1 and 2 give the pair sums of f; Lemma 3 bounds the hole from below; Lemma 4 handles lags within 2ℓ of N.

**Lemma 1 (window identity).** Let ρ be a finite positive measure on ℝ, ℓ ≥ 1 an integer, f(x) = ℓ⁻¹ρ(\[x − ℓ/2, x + ℓ/2)) for x ∈ ℤ, and μ the law of z − y under ρ⊗ρ. Then Σ\_x f(x) = ρ(ℝ), and for every integer d ≥ 1

```latex
\sum_x f(x)f(x+d)=\int \Lambda_\ell(d-t)\,\mu(dt)+E(d),\qquad \Lambda_\ell(t)=\frac{(\ell-|t|)_+}{\ell^2},\qquad |E(d)|\le \frac{1}{\ell^2}\,\mu\bigl(\{t:\ |t-d|<\ell,\ t\notin\mathbb Z\}\bigr).
```

*Proof.* A point y lies in the window of x exactly when x ∈ (y − ℓ/2, y + ℓ/2\], an interval holding ℓ integers; this gives Σf = ρ(ℝ). For the pair sum, write w = z − d. Then Σ\_x f(x)f(x + d) = ℓ⁻²∫∫ n(y, w) ρ(dy)ρ(dz), where n(y, w) counts the integers in (max(y, w) − ℓ/2, min(y, w) + ℓ/2\].

That half-open interval is empty when |y − w| ≥ ℓ and otherwise has length λ = ℓ − |y − w|. It holds ⌊λ⌋ or ⌈λ⌉ integers, and exactly λ when λ is an integer, that is when z − y ∈ ℤ. So n − (ℓ − |y − w|)₊ lies in (−1, 1) and vanishes unless |z − y − d| < ℓ and z − y ∉ ℤ. ∎

For the measure ρ of the construction, μ has atoms only at 0 (mass 2m\_a², the atoms paired with themselves) and at ±(b − c) = ±(N − ℓ). All three are integers, so E(d) involves only the absolutely continuous part μ\_ac. The atom at 0 contributes exactly (2m\_a²/ℓ)(1 − d/ℓ)₊.

**Lemma 2 (continuum pair density).** Let ϱ = φ(u)du + ½δ₀ + ½δ\_𝓛 on \[0, 𝓛\]. The law of v − u under ϱ⊗ϱ is ½δ₀ + ¼(δ\_𝓛 + δ₋𝓛) + p(s)ds, with p even, p = 0 for |s| > 𝓛, and for 0 < s < 𝓛

```latex
p(s)=\mathcal L-s+2\mathcal B(s)+W(\mathcal L-s)+\Theta(s),\qquad W(v)=\tfrac13+G_1(v)+\tfrac12 g(v)+\tfrac14 (g*g)(v),
```

with |Θ(s)| ≤ (C₀/κ + C₀²/(4κ) + C₀²𝓛/4)·e^(−κ𝓛). Put B₀ = sup|ℬ| ≤ ½ + ½‖g‖₁ and W\_max = sup|W| ≤ 5/6 + (5/4)‖g‖₁. If 𝓛 ≥ 2(2B₀ + W\_max + 1), then

```latex
\sup_{0<|s|<\mathcal L} p(s)\;\le\;\mathcal L+\varepsilon_{\mathcal L},\qquad \varepsilon_{\mathcal L}=\sup_{v\ge \mathcal L/2}|W(v)|+\sup|\Theta|\;\le\; C_2(1+\mathcal L)\,e^{-\kappa\mathcal L/2},
```

with C₂ depending only on C₀ and κ.

*Proof.* Write ϱ = λ + τ₁ + τ₂, where λ is Lebesgue measure on \[0, 𝓛\], τ₁ = ½δ₀ + ½g·1\_\[0,𝓛\], and τ₂ is the reflection of τ₁ under u ↦ 𝓛 − u. Expanding the product and folding τ₂ onto τ₁ by the reflection gives, for 0 < s < 𝓛,

```latex
p(s)=(\mathcal L-s)+2\tau_1([s,\mathcal L])+2\tau_1([0,\mathcal L-s])+2c_{11}(s)+k(\mathcal L-s)+k'(\mathcal L+s).
```

Here c₁₁(s) = ½·½g(s) + ¼∫₀^(𝓛−s) g(u)g(u + s)du is the pair density within one end, k(v) = ½g(v) + ¼(g∗g)(v) is the density of τ₁∗τ₁ (one end paired with the other), and k′(𝓛 + s) = ¼∫ from s to 𝓛 of g(w)g(𝓛 + s − w)dw. With ∫₀^∞ g = −1/3 from (R3), the untruncated terms combine to 𝓛 − s + 2ℬ(s) + W(𝓛 − s). Three remainders are left: G₁(𝓛) + 1/3, the tail −½∫ from 𝓛−s to ∞ of g(u)g(u + s)du, and k′. By (R2) they are at most (C₀/κ)e^(−κ𝓛), (C₀²/(4κ))e^(−κ𝓛) and (C₀²𝓛/4)e^(−κ𝓛).

For the bound, take first s ≤ 𝓛/2. Then 2ℬ(s) − s ≤ 0 by (R4), and v = 𝓛 − s ≥ 𝓛/2, so W(v) ≤ ε\_𝓛. For s > 𝓛/2, p(s) − 𝓛 ≤ 2B₀ − s + W\_max + 1 ≤ 2B₀ + W\_max + 1 − 𝓛/2 ≤ 0, once 𝓛 is large enough that |Θ| ≤ 1. The bounds on B₀ and W\_max follow from |g| ≤ 1, |G₁| ≤ ‖g‖₁, |A| ≤ ∫g² = 1/3 and |g∗g| ≤ ‖g‖₁. Finally |W(v)| ≤ (C₀/κ + C₀/2 + C₀²v/4)e^(−κv) by (R2). ∎

Numerically B₀ = 0.50 and W\_max = 0.372, so 𝓛 ≥ 6.8 suffices. The formula for p agrees with a brute-force discretization of ϱ to 3×10⁻⁴ at 𝓛 = 4, 6 and 9. On (1, ∞) the margin is large: 2ℬ(s) − s ≤ −0.50.

**Lemma 3 (hole).** Suppose f ≥ δ on the first and last ℓ sites and f ≤ 1 − δ everywhere. Then for 1 ≤ d < ℓ

```latex
\sum_{x=0}^{N-1-d}\tilde\psi(x)\tilde\psi(x+d)\;\ge\;\delta^2\,(N-d-4HD_+).
```

*Proof.* Put m = min(f, δ). If f ≤ δ, then δf(1 − f)/(1 − δ) ≥ f², so ψ̃ = f = m. If δ ≤ f ≤ 1 − δ, then f(1 − f) ≥ δ(1 − δ), so ψ̃ ≥ δ = m. Hence ψ̃ ≥ m ≥ 0, with m = δ on the plateaus.

For ℓ ≤ x < N − ℓ the window of x lies inside \[c, b\] and contains no atom. By convexity, (δ − f(x))₊ ≤ ℓ⁻¹∫ over the window of (δ − δφ((y − c)/H))₊ dy. Each y lies in at most ℓ windows, so

```latex
\sum_x\bigl(\delta-m(x)\bigr)\;\le\;\delta H\int_0^{\mathcal L}\bigl(1-\varphi(u)\bigr)_+du\;\le\;2\,\delta H D_+,
```

using (1 − φ(u))₊ ≤ (−½g(u))₊ + (−½g(𝓛 − u))₊. For values in \[0, δ\], m(x)m(y) ≥ δ² − δ(δ − m(x)) − δ(δ − m(y)). Summing over the N − d pairs at lag d gives δ²(N − d) − 2δ·2δHD₊. ∎

**Lemma 4 (large lags).** For N − 2ℓ < d ≤ N − 1,

```latex
\sum_x f(x)f(x+d)\;\le\;\frac{m_a^2}{\ell}+4\delta m_a+8\delta.
```

*Proof.* Write f = α + ψ\_s, where α is the two plateaus m\_a/ℓ and ψ\_s is the averaged density, with ψ\_s ≤ (e − 1)δ < 2δ by (R1). Fewer than 2ℓ values of x contribute. Plateau–plateau pairs need x < ℓ and x + d ≥ N − ℓ, so there are at most ℓ of them, giving at most m\_a²/ℓ. Plateau–density pairs give at most 2ℓ·(m\_a/ℓ)·2δ = 4δm\_a, and density–density pairs at most 2ℓ·4δ² ≤ 8δ, since δℓ ≤ 1. ∎

## Proof of the lower bound

Fix N ≥ N₀, large enough for the elementary properties of the construction and for 𝓛 ≥ 2(2B₀ + W\_max + 1) with |Θ| ≤ 1. The point (f, Γ) is then feasible for (6.2), and Σf gives part 1 of the theorem.

**Step 1: conditions (i)–(iii).** Lemma 7.5 applies, since 0 ≤ f ≤ 1, |ψ̃| ≤ f, (1 − δ)ψ̃² ≤ δ(f − f²) and 1 ≤ ℓ ≤ 1/δ. So (i)–(iii) hold, and by (7.8) the difference sums are

```latex
P(d)=\sum_x f(x)f(x+d)-\Bigl(1-\frac d\ell\Bigr)_+\sum_x\tilde\psi(x)\tilde\psi(x+d).
```

**Step 2: lags 1 ≤ d ≤ N − 2ℓ.** The measure ρ is δH times the image of ϱ under u ↦ c + Hu, so μ\_ac has density δ²H·p(t/H). The interval (d − ℓ, d + ℓ) stays inside (−(N − ℓ), N − ℓ), where Lemma 2 bounds that density by δ²H(𝓛 + ε\_𝓛). Lemma 1 then gives

```latex
\sum_x f(x)f(x+d)\;\le\;\frac{2m_a^2}{\ell}\Bigl(1-\frac d\ell\Bigr)_+ +\;\delta^2H(\mathcal L+\varepsilon_{\mathcal L})\Bigl(1+\frac2\ell\Bigr).
```

The last factor collects the main term and |E(d)| ≤ ℓ⁻²·2ℓ·δ²H(𝓛 + ε\_𝓛). Note H𝓛 = N − ℓ, and by the choice of H, 2m\_a²/ℓ = δ²H²/(2ℓ) = δ²(N − ℓ − 4HD₊).

- For ℓ ≤ d ≤ N − 2ℓ there is no hole and no triangle, so P(d) ≤ δ²(N − ℓ + Hε\_𝓛)(1 + 2/ℓ).
- For 1 ≤ d < ℓ, Lemma 3 gives a hole of at least (1 − d/ℓ)δ²(N − ℓ − 4HD₊), which cancels the triangle. The same bound follows.

It remains to check δ²(N − ℓ + Hε\_𝓛)(1 + 2/ℓ) ≤ 1, that is, (N − ℓ)(1 + 2/ℓ) + Hε\_𝓛(1 + 2/ℓ) ≤ N + 2√N. The first term equals N − ℓ + 2N/ℓ − 2. Since 2N/ℓ − ℓ decreases in ℓ and ℓ > √N − 1/√N, it is at most N + √N − 1 for N ≥ 16. The second term is below √N + 1 for N ≥ N₀, because H ≤ √(2ℓN) and ε\_𝓛 decays like e^(−κN^(1/4)/4).

**Step 3: lags N − 2ℓ < d ≤ N − 1.** Here d ≥ ℓ, so there is no hole. In Lemma 4, m\_a²/ℓ = ½δ²(N − ℓ − 4HD₊) ≤ ½ and 4δm\_a = 2δ²H ≤ 3N^(−1/4). So P(d) ≤ ½ + 3N^(−1/4) + 8N^(−1/2) < 1 for N ≥ 5000.

**Step 4: the count.** Σf = δ(N − ℓ) + δH(1 + G₁(𝓛)), and 1 + G₁(𝓛) = 2/3 − ∫ from 𝓛 to ∞ of g ≥ 2/3 − (C₀/κ)e^(−κ𝓛). From the parameter ranges:

- δ(N − ℓ) ≥ √N − 2, since δN ≥ √N − 1 and δℓ ≤ 1.
- δH ≥ √(2·δℓ·δ(N − ℓ)) − 4D₊·δℓ ≥ √(2(1 − δ)(√N − 2)) − 4D₊ ≥ √2·N^(1/4) − 3√2·N^(−1/4) − 4D₊. The last step uses (1 − δ)(1 − 2N^(−1/2)) ≥ 1 − 3N^(−1/2) and √(1 − y) ≥ 1 − y.
- δH ≤ √(2·δℓ·δN) ≤ √2·N^(1/4).

Therefore

```latex
\sum_x f(x)\;\ge\;\sqrt N-2+\tfrac23\bigl(\sqrt2N^{1/4}-3\sqrt2N^{-1/4}-4D_+\bigr)-\sqrt2N^{1/4}\tfrac{C_0}{\kappa}e^{-\kappa\mathcal L}
=\sqrt N+\tfrac{2\sqrt2}{3}N^{1/4}-2-\tfrac83D_+-2\sqrt2N^{-1/4}-\varepsilon(N).
```

Since 𝓛 ≥ N^(1/4)/2, ε(N) ≤ √2(C₀/κ)N^(1/4)e^(−κN^(1/4)/2). As (f, Γ) is feasible, ĥ₂(N) ≥ Σf. ∎

The costs are visible separately. Of the constant 2, about 1.5 pays for the crude lattice factor 1 + 2/ℓ and the slack in δ, and about ½ is the window itself, since the bulk spans N − ℓ sites. The term (8/3)D₊ ≈ 0.61 pays for lowering H so that the hole, at most min(f, δ) per site, still covers the atoms.

## Proof of the upper bound

Proposition 6.3 bounds ĥ₂ through each certificate, but any fixed certificate has γ > 2√2/3, so it gives only the limsup. Letting the resolution grow slowly with N gives O(1). The V5 sentence "The upper half is Proposition 6.3" should cite this argument instead.

*Proof of part 2.* Let (f, Γ) be feasible and κ̂ = Σf. For m ≥ 2 take the certificate of Proposition 5.2. It has one kernel, depth L\_m = max(2, ⌈(2/κ)log m⌉), a ≤ 4/3 and a·b ≤ 8/9 + C₁(log m)/m². Also b ≥ 8/(9a) ≥ 2/3 by Theorem 4.4, and b ≤ 1 for m ≥ m₀ by (B.2).

Proposition 6.3 (7.3) gives κ̂² ≤ (N − 1 + bH)(1 + (κ̂ − 1)a/H) for every H = mh with N ≥ 2L\_mH, together with κ̂ ≤ √(2N) + 1. The proof of Corollary C.2 uses nothing else. It yields, with γ = √(ab) and N₁ = N + bm,

```latex
\hat\kappa\;\le\;\sqrt{N_1}+\gamma N_1^{1/4}+\frac{\gamma^2}{2}+\frac{\gamma^3}{8N_1^{1/4}},
```

provided N ≥ 2L\_mH for its choice H < √(Nκ̂a/b) + m. Since a/b ≤ 2, that H is below 2N^(3/4) + m.

Choose m = ⌈N^(1/8)·(log N)^(1/2)⌉. Then L\_m = O(log N), so N ≥ 2L\_m(2N^(3/4) + m) for N ≥ N₀′. Since √(8/9 + y) ≤ 2√2/3 + 3y/(4√2),

```latex
\gamma\;\le\;\frac{2\sqrt2}{3}+\frac{3C_1}{4\sqrt2}\cdot\frac{\log m}{m^2},\qquad \frac{\log m}{m^2}\le\Bigl(\frac18+o(1)\Bigr)N^{-1/4}.
```

So γN₁^(1/4) ≤ (2√2/3)N^(1/4) + 3C₁/(32√2) + o(1). Also √N₁ ≤ √N + bm/(2√N) = √N + o(1), and γ²/2 ≤ 4/9 + o(1). This is part 2. ∎

C₁ depends on C₀ and κ through Appendix B, so the upper constant is not explicit either. Chen's forum argument, a continuous kernel at exactly 2√2/3, would give an explicit constant if it carries over to ĥ₂; it is not needed here.

## Extension: distinct sums and Sherali–Adams

The same point also satisfies the two further families of pair-level constraints listed in Section 7.4, so the theorem holds for the larger relaxation. The proof rests on one symmetry: f is its own reflection, which turns every sum into a difference.

Let ĥ₂⁺(N) be the maximum of Σf subject to (i)–(iv) and, for 0 ≤ s ≤ 2N − 2 and all x, y,

```latex
\sum_{x<y,\;x+y=s}\Gamma(x,y)\;+\;[s\ \text{even}]\,f(s/2)\;\le\;1,\qquad f(x)+f(y)-1\;\le\;\Gamma(x,y)\;\le\;f(x).
```

**Corollary.** ĥ₂⁺(N) = √N + (2√2/3)·N^(1/4) + O(1), with the same constants as Theorem 6.6; the lower bound holds for N ≥ N₀⁺ = max(N₀, 10⁴). The upper half is immediate, since ĥ₂⁺ ≤ ĥ₂. The lower half follows from Lemma 6: the point of Theorem 6.6 is feasible.

**Lemma 5 (reflection).** f(N − 1 − x) = f(x) for every x. Consequently, for 0 ≤ s ≤ 2N − 2,

```latex
(f*f)(s)\;=\;\sum_x f(x)f(s-x)\;=\;\sum_x f(x)f(x+d),\qquad d=|N-1-s|.
```

*Proof.* ρ is invariant under y ↦ N − 1 − y, because φ(𝓛 − u) = φ(u) and the atoms at c and b = N − 1 − c have equal mass. The reflection maps the window of x onto the window of x′ = N − 1 − x, except possibly at its endpoints x′ ± ℓ/2. An atom sits at such an endpoint only if x′ ∈ {−½, ℓ − ½, N − ℓ − ½, N − ½}, which never happens for an integer x′. So f(x′) = f(x), and then f(s − x) = f(x + N − 1 − s). ∎

Every sum constraint is therefore half a difference sum at lag d = |N − 1 − s|, plus a diagonal term. The central sum s ≈ N − 1 corresponds to lag 0, where the two atoms pair with each other.

**Lemma 6 (sums and Sherali–Adams).** For N ≥ N₀⁺ the point (f, Γ) satisfies the Sherali–Adams inequalities and, for every s,

```latex
\sum_{x<y,\;x+y=s}\Gamma(x,y)+[s\ \text{even}]\,f(s/2)\;\le\;1-2\delta^2HD_++2\delta\;<\;1.
```

*Proof.* **Sherali–Adams.** For x ≠ y, Γ(x, y) = f(x)f(y) − (1 − |x − y|/ℓ)₊ψ̃(x)ψ̃(y) lies in \[0, f(x)f(y)\], because 0 ≤ ψ̃ ≤ f. Hence Γ(x, y) ≤ f(x), and Γ(x, y) ≥ 0 > f(x) + f(y) − 1 because f < ½. On the diagonal, Γ(x, x) = f(x) satisfies both.

**Sums.** Off the diagonal Γ(x, y) ≤ f(x)f(y), so the left side is at most ½(f∗f)(s) + \[s even\]f(s/2). Let d = |N − 1 − s|.

- **Case A: d ≤ N − 1 − 2ℓ.** Then s/2 lies at least ℓ from both ends, off the plateaus, where f ≤ (e − 1)δ < 2δ. Lemma 1 and Step 2 hold verbatim for d = 0 as well. By Lemma 5, (f∗f)(s) ≤ (2m\_a²/ℓ)(1 − d/ℓ)₊ + δ²(N − ℓ + Hε\_𝓛)(1 + 2/ℓ) ≤ δ²(N − ℓ − 4HD₊) + 1, using 2m\_a²/ℓ = δ²(N − ℓ − 4HD₊) and the bound ≤ 1 from Step 2. Since δ²(N − ℓ) ≤ 1, half of this is at most 1 − 2δ²HD₊; adding f(s/2) < 2δ gives the claim.
- **Case B: d > N − 1 − 2ℓ,** that is, s < 2ℓ or s > 2N − 2 − 2ℓ. By Lemma 5 take s < 2ℓ. Only x ∈ \[0, s\] contribute, f ≤ m\_a/ℓ + 2δ everywhere, and at most ℓ values of x put both x and s − x on the plateau. So (f∗f)(s) ≤ m\_a²/ℓ + 8δm\_a + 12δ, and with m\_a²/ℓ ≤ ½, 4δm\_a = 2δ²H ≤ 3N^(−1/4) and m\_a/ℓ ≤ N^(−1/4) the left side is at most ¼ + 4N^(−1/4) + 8N^(−1/2) < 1 for N ≥ 10⁴.

The margin 2δ²HD₊ − 2δ = 2δ(δHD₊ − 1) is positive once δH > 1/D₊ ≈ 4.4, which holds for N ≥ 10⁴. ∎

**Where it is tight.** The largest left side is 0.915, 0.957, 0.978 and 0.988 at N = 10⁴, 10⁵, 10⁶ and 10⁷, always at the central sum s = N − 2. The proved bounds there are 0.961, 0.972, 0.982 and 0.989. The margin times N^(1/4) is 0.85, 0.77, 0.71 and 0.68, falling toward 2√2·D₊ = 0.645, the leading term of the proved margin 2δ²HD₊.

So the central sums are tight up to exactly what lowering H buys. In the continuum the reason is clean: the sum law of ϱ is its difference law shifted by 𝓛, so the extremal pair-level configuration also comes within O(N^(−1/4)) of saturating the central distinct-sum constraints. The small numerical gains of Section 7.4 (0.019 at N = 12, 0.006 at N = 100) are therefore bounded by a constant for all N.

## Numerical confirmation

With exactly the parameters of the proof, the construction is feasible at N = 10⁴ to 10⁷, and every shortfall is below the proved bound. Condition (iv) was evaluated at every lag by FFT in double precision; the renewal density was tabulated at step 5×10⁻⁵ and checked against ∫g = −1/3, ∫g² = 1/3 and A(s) = e^s − 2s − 2/3.

| N | δ√N | ℓ | H/N^(3/4) | 𝓛 | max over d of P(d) | Σf | Shortfall | Proved bound |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 10⁴ | 0.990148 | 100 | 1.31881 | 7.51 | 0.970589 | 106.7301 | 2.698 | 2.891 |
| 10⁵ | 0.996853 | 317 | 1.36318 | 13.00 | 0.990565 | 330.3431 | 2.650 | 2.768 |
| 10⁶ | 0.999001 | 1000 | 1.38494 | 22.81 | 0.997006 | 1027.1704 | 2.644 | 2.698 |
| 10⁷ | 0.999684 | 3163 | 1.39801 | 40.21 | 0.999052 | 3212.6723 | 2.623 | 2.659 |

Shortfall is √N + (2√2/3)N^(1/4) − Σf. The proved bound is 2 + (8/3)D₊ + 2√2·N^(−1/4); the exponential term is below 10⁻⁵ at these sizes.

- **Each lemma separately.** At N = 10⁴, 10⁵ and 10⁶ the bounds of Lemmas 1–4 and the balance 2m\_a²/ℓ = δ²(N − ℓ − 4HD₊) were checked directly. Lemma 3 holds with 580 to 15,900 sites to spare.
- **The lattice factor is not real.** For N ≥ 10⁵ the largest P(d) equals the flat value δ²(N − ℓ) to seven digits, so the factor 1 + 2/ℓ is pure proof slack.
- **End-to-end at N = 3000.** With Γ formed explicitly, the moment matrix has smallest eigenvalue 2.0×10⁻⁴, diag(Γ) = f to 3×10⁻¹⁷, min Γ = 1.6×10⁻⁶ and largest difference sum 0.947. Direct summation at N = 10⁴ reproduces the FFT value 0.970588621.

| N | Proof parameters | δ = (N − ℓ + 2N^(1/4))^(−1/2) | Best δ, by bisection | V5 Table 11 construction |
| --- | --- | --- | --- | --- |
| 10⁴ | 2.698 | 1.239 | 1.129 | 0.99 |
| 10⁵ | 2.650 | 1.186 | 1.127 | 1.02 |
| 10⁶ | 2.644 | 1.149 | 1.117 | 1.02 |
| 10⁷ | 2.623 | 1.133 | — | 1.01 |

Shortfalls under four choices. The middle columns keep the new construction and only enlarge δ; all are feasible. The last column is the old construction with t and β optimized numerically, which remains about 0.1 better but has no written proof.

## Remarks

**A sharper constant (optional).** For 0 ≤ w − y < ℓ the lattice error in Lemma 1 is exactly {w − ℓ/2} − {y + ℓ/2}, a difference of fractional parts. Against a function of bounded variation, the sawtooth {t} − ½ integrates to at most ⅛ of the variation plus the endpoint values. The density of ρ has variation O(δ), so |E(d)| = O(N^(−3/4)) rather than 2δ²(N − ℓ)/ℓ.

That allows δ² = 1/(N − ℓ + CN^(1/4)) and a lower constant of ½ + (8/3)D₊ + o(1) ≈ 1.11, which the second table confirms (1.13 at N = 10⁷). Writing it out takes about a page and is not needed for the theorem.

**What remains open around the theorem.**

- **Effective constants.** C₀ and κ in Lemma 4.1(b) are taken from renewal theory and are not explicit, so N₀ and the upper constant are ineffective. One route to explicit values is the delay equation together with the invariant ∫ from t−1 to t of (s − t + 1)g(s)ds = 0 for t ≥ 1, which follows from g(t) = ∫ from t−1 to t of g.
- **Refereeing.** The proof is new and unrefereed, and it relies on Lemmas 4.1–4.3 and 7.4, which are also unrefereed.
- **The old construction.** Numerically the Section 7.3 construction is about 0.1 better than the best window construction found here. It has no written proof, and none is needed now.

**What it means for the programme.** The pair-level relaxation is now determined to O(1). That keeping the variance term at the pair level gains only O(1) is a theorem, not a computation, and it stays true with the distinct-sums and Sherali–Adams constraints added. For Stage 2T(b), the two-atom plus hyperuniform-bulk configuration is attained by an explicit point with a proof, but it remains a statement about the relaxation, not about genuine Sidon sets. The follow-up section finds that integrality acting only on short differences does not help at the sizes that can be computed.

**Edits for V6.**

- **Part VI.** Conjecture 6.6 becomes Theorem 6.6, with this proof or a summary plus an appendix. Theorem 6.5 stays as the numerical record of the old construction. The "Other pair constraints" paragraph can cite the Corollary: those constraints also gain only O(1).
- **Part VI, upper half.** Replace "The upper half is Proposition 6.3" by the growing-resolution argument above.
- **Table 18.** In the Stage 2T(c) row, "keeping the variance term at the pair level gains only O(1)" is now proved. In the Stage 2T(b) row, drop "error analysis (Conjecture 6.6) unwritten".
- **Rigor audit.** Replace the row "Pair relaxation within 1.03 of the bound, N = 10⁴–10⁷ · Numerical" by "ĥ₂(N) = √N + (2√2/3)N^(1/4) + O(1) · Proved · lower constant at most 2.61; constants depend on C₀, κ; unrefereed".
- **Limit manuscript.** Conjecture 7.7 becomes a theorem, and the abstract can say "has second-order constant exactly 2√2/3, up to O(1)".

## Follow-up: the interval short-difference test

Theorem 6.6 and Lemma 6 show that pair-level constraints cannot push the constant below 2√2/3, so any improvement has to use arithmetic. This section tests one candidate: an integrality condition that looks only at which differences below H = √2·N^(3/4) a set uses. At the sizes that can be computed, the answer is negative.

**Why this candidate.**

- **The cyclic model.** For n = q² − 1, every allowed difference is used exactly once. Integer counts on a single quotient ℤ\_e then rule out about 93% of the impossible forbidden sets at n ≤ 63, including every case where the four-point relaxation fails.
- **The interval.** A Sidon set in \[0, N) uses only about half of its 2N ordered differences, so a quotient argument on the whole set has nothing to bite on.
- **The analog.** The only exactly full part of the extremal configuration is the short differences: every d below H is used once, which is the balance in Lemma 3. So the natural analog asks whether using every short difference is arithmetically hard for genuine Sidon sets.

**Method.**

- **Genuine sets.** A C program enumerates every Sidon set of size h(N) in \[0, N) containing 0, for N = 20–100. For each it records the longest run 1, 2, …, P of used differences, and how many differences up to M = round(H) are used. The published optimal Golomb rulers for k = 6–28 are added at N = length + 1, each checked to be Sidon with the optimal length.
- **Relaxation.** The larger relaxation ĥ₂⁺ of Lemma 6 gets one extra constraint: every difference 1, …, M is used. Two thresholds are recorded: the largest M with no cost, and the largest M keeping the value at least h(N).

**Genuine optimal sets.** The fewest short differences missed by any set of size h(N):

| k = h(N) | N | Fewest missed below H |
| --- | --- | --- |
| 6 | 20–25 | 0–2 |
| 7 | 26–34 | 1 |
| 8 | 35–44 | 0–2 |
| 9 | 45–55 | 0–2 (0 for N = 46–52) |
| 10 | 56–72 | 0 at every N; OGR-10 uses all of 1–35 |
| 11 | 73–85 | 2–4 at every N; longest run only 25–29 |
| 12 | 86–100 | 0 at every N; OGR-12 uses all of 1–47 |

Among the published rulers, every difference below H is used for k = 6, 10, 12, 14, 18, 26 and 28. One is missing for k = 20 and 24, and 2–11 for the rest. OGR-28, at N = 586, uses all of 1–171 against H = 168.

**Reach: genuine sets against the relaxation.** Reach is the largest M for which every difference 1, …, M can be used.

| N | h(N) | Relaxation, no cost | Relaxation, value ≥ h(N) | Best genuine set |
| --- | --- | --- | --- | --- |
| 46 | 9 | 1.12H | 1.24H | 1.08H (1–27) |
| 56 | 10 | 1.17H | 1.24H | 1.21H (1–35) |
| 73 | 11 | 1.25H | 1.30H | 0.71H (1–25) |

In the k = 11 block integrality does limit the short-difference structure: every genuine set misses 3 of the 35 differences below H, while the relaxation can use them all for free. It costs nothing in size, though, because the relaxation value at N = 73 is 11.39, which already rounds down to h(73) = 11.

**The decisive check.** An extra argument can only help at small N where the relaxation rounds above h(N). Two such cases were found, N = 55 (h = 9, relaxation 10.05) and N = 72 (h = 10, relaxation 11.32).

| N | h(N) | Relaxation value | Unused short differences the relaxation allows a set of size h(N) + 1 | Best genuine set of size h(N) + 1 |
| --- | --- | --- | --- | --- |
| 55 | 9 | 10.05 | at most 2.4 of 29 | misses 0 of 29 (OGR-10, N = 56) |
| 72 | 10 | 11.32 | at most 6.3 of 35 | misses 3 of 35 (N = 73) |

In both cases genuine sets of the excluded size meet the relaxation's requirement, in the shortest interval where they fit. So short-difference coverage cannot certify h(55) = 9 or h(72) = 10. What excludes those sets is that they do not fit in the interval, which is information about positions, not about which short differences appear.

**Conclusion.** Integrality restricted to short differences is real but weak. It shows up as a reach gap in some blocks (k = 7 and 11), and elsewhere optimal sets match the relaxation's short-difference structure exactly. In no case tested does it improve a bound. The cyclic quotient argument worked because the whole difference budget was full. On the interval, an arithmetic argument would have to tie the short differences to positions, or to the slack in the long differences.

**Caveats.**

- **Small N only.** Everything is at N ≤ 586, where optimal sets do sit near the relaxation bound, with excess between 0.64 and 0.92 times N^(1/4). Whether the shortfall in the weak blocks grows like N^(1/4), the scale that would matter, cannot be read from these sizes.
- **Fractional against integer.** The relaxation's forcing bounds are fractional; the genuine counts are integers.
- **Solver accuracy.** Clarabel reports "optimal\_inaccurate" throughout. The values are consistent across runs but have not been confirmed with a second solver.

## Files

These scripts reproduce every number in this note. c66\_verify.py needs only numpy; the follow-up scripts also need cvxpy with Clarabel, and a C compiler.

| File | What it does |
| --- | --- |
| c66\_verify.py | Renewal tables and D₊; the Lemma 2 checks (flatness on (0, 1) to 2×10⁻¹¹, brute force against the formula); the construction at each N; condition (iv) at every lag; Lemmas 1–4 one by one; Lemmas 5–6 (reflection, distinct sums, Sherali–Adams); the refined δ; the N = 3000 explicit-Γ check and direct summation at N = 10⁴ |
| out\_c66\_verify.txt | Its output for N = 10⁴, 10⁵, 10⁶ and 10⁷ |
| interval\_short\_diff.py | Follow-up test: relaxation reach and forcing (modes reach and forcing) and coverage by the published rulers (mode ogr) |
| isd\_enum.c | Exhaustive enumeration of Sidon sets of size k in \[0, N): gcc -O3 -o enum isd\_enum.c, then ./enum N k M |
| out\_interval\_short\_diff.txt | Full log of the follow-up test |
| cyclic\_arith\_test.py, out\_cyclic\_arith\_test.txt | The cyclic-model quotient test cited in the follow-up, and its log |

To re-run: `python3 c66_verify.py 1e4 1e5 1e6 1e7`. The N = 10⁷ case needs about 1.5 GB of memory; the rest runs in under a minute.
