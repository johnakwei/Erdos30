# Appendix D. Symmetric certificates reach 2√2/3: the discrete limit

Oct 13, 2026 · @John Akwei

## Purpose

Symmetric certificates reach the limit: γ\*\_sym = 2√2/3. Explicit certificates of the original Hou–Zhao framework, with n centred uniform kernels at resolution m = 2n, satisfy a·b ≤ 8/9 + C/n² for every n. Together with Theorem 4.4 this closes the question left open in Section 6.4 of the limit paper and in V5, Parts V and VIII.

The argument follows Appendix B and uses three facts from the limit paper: the dual identity behind Lemma 3.1, the constant weight of the renewal multiplier (Lemma 4.3 and Theorem 4.4), and the Wiener–Hopf identity (μ₁ ⋆ R\*)(u) = 4 of Theorem 5.1. It is simpler than Appendix B in two places.

- The kernels are constant on cells, so averaging the boundary profiles over cells changes no covering sum.
- The covering defect decays exponentially, so it is repaired by an exponentially decaying increment rather than a uniform one. This removes the log m in Proposition 5.2 and gives the rate 1/n², the rate the exactly optimal certificates show.

Notation is that of the limit paper. Lemma 4.1(b) supplies constants C₀, κ > 0 with |g(x)| ≤ C₀e^(−κx), where g = r − 2 and r is the renewal density of U(0,1). Lemma B.1(b) gives |g| ≤ 2. Constants written C, C′, … depend only on C₀ and κ.

## Statement

Fix n ≥ 1 and put m = 2n. For 1 ≤ l ≤ n let p^(l) ∈ ℝ^m be uniform on the 2l central cells, and let the mixing weights be λ\_l:

```latex
p^{(l)}_i = \frac{1}{2l}\ \ (n-l \le i \le n+l-1),\qquad p^{(l)}_i = 0\ \ \text{otherwise};\qquad \lambda_l = \frac{4l^3}{n^4}\ \ (1\le l<n),\qquad \lambda_n = \frac{2n-1}{n^2}.
```

Each p^(l) reads the same in reverse order, so these are kernels of the original, symmetric Hou–Zhao framework.

**Theorem D.1.** There are constants C, C′ and L₀ ≥ 3, depending only on C₀ and κ, with the following property. For every n ≥ 1 and every L ≥ L₀ there are boundary vectors w^(l) ∈ ℝ^(Lm) such that (p, w, λ) is a symmetric certificate at resolution (m, L, n), with

```latex
a = \frac43 - \frac{1}{3n^2},\qquad b \le \frac23 + \frac{C}{n^2} + C' L e^{-\kappa L}.
```

In particular, with L = max(L₀, ⌈(3/κ) log(n + 1)⌉), a·b ≤ 8/9 + C″/n² for a constant C″ depending only on C₀ and κ.

**Corollary D.2.** γ\*\_sym = 2√2/3. The infimum over the symmetric certificates of Hou and Zhao equals the infimum over two-sided certificates, and the symmetric certificates of Theorem D.1 approach it at rate O(1/m²).

*Proof of the corollary.* Theorem D.1 gives γ\*\_sym ≤ √(8/9 + C″/n²) for every n, so γ\*\_sym ≤ 2√2/3. Corollary 4.5 gives γ\*\_sym ≥ 2√2/3. ∎

Every certificate of Theorem D.1 has b ≥ 8/(9a) > 0 by Theorem 4.4. So Proposition 2.1 (Hou–Zhao, Theorem 2.1) applies to it directly, and no two-sided extension is needed.

## The kernels and their autocorrelation

The mixture of the n kernels has exactly the autocorrelation of the linear kernel discretized at resolution n. This is the discrete form of the identity R\* = ∫₀¹ 4h³ T\_h dh.

Write I\_j = \[j/m, (j+1)/m) for the cells. Read as a step function, p^(l) is the density ρ\_l = m·p^(l)\_i on I\_i, that is, the uniform density on the interval J\_l = \[(n − l)/m, (n + l)/m) of length h\_l = l/n. It is symmetric about ½, so its reflection ρ̄\_l(x) = ρ\_l(1 − x) is ρ\_l itself. Its autocorrelation is the triangle T\_h with h = h\_l, and the mixed autocorrelation is R\_n:

```latex
T_h(s) = \frac{(h-|s|)_+}{h^2},\qquad R_n = \sum_{l=1}^{n} \lambda_l\, T_{l/n}.
```

Let ρ^(n) be the cell averages of 2x on the coarser grid of mesh 1/n, so ρ^(n) = (2i + 1)/n on \[i/n, (i+1)/n).

**Lemma D.3.** (a) R\_n is the autocorrelation of ρ^(n). (b) Σ\_l λ\_l = 1, every λ\_l > 0, and a = m Σ\_l λ\_l Σ\_i (p^(l)\_i)² = R\_n(0) = 4/3 − 1/(3n²).

*Proof.* Let p\_i = (2i + 1)/n² for 0 ≤ i < n, and let r(k) = Σ\_i p\_i p\_(i+k) be its discrete autocorrelation, with r(k) = 0 for k ≥ n. Summing over the n − k admissible i, with t = n − k:

```latex
n^4\, r(k) = \sum_{i<t} (2i+1)(2i+1+2k) = \frac{t(4t^2-1)}{3} + 2k t^2 = -\frac23 t^3 + 2n t^2 - \frac{t}{3},\qquad 0 \le k \le n.
```

The second difference of this cubic in k is −4t + 4n = 4k. Hence the second differences Δ²r(l) = r(l+1) − 2r(l) + r(l−1) are

```latex
\Delta^2 r(l) = \frac{4l}{n^4}\ \ (1 \le l \le n-1),\qquad \Delta^2 r(n) = r(n-1) = \frac{2n-1}{n^4},
```

the last because r(n) = r(n+1) = 0. Put d(l) = r(l) − r(l−1), which vanishes for l ≥ n + 1. Summation by parts gives, for 0 ≤ k ≤ n,

```latex
\sum_{l=k+1}^{n} (l-k)\,\Delta^2 r(l) = \sum_{l=k+1}^{n} (l-k)\,\big(d(l+1)-d(l)\big) = -\sum_{l=k+1}^{n} d(l) = r(k).
```

With λ\_l = l²·Δ²r(l), which are the weights of the statement, this reads r(k) = Σ\_l λ\_l (l − k)₊/l² for 0 ≤ k ≤ n.

Now compare R\_n with the autocorrelation S of ρ^(n). At a node s = k/n, S(k/n) = n·r(k) and T\_(l/n)(k/n) = n(l − k)₊/l², so R\_n(k/n) = S(k/n) for every k. Both functions are even and linear between consecutive nodes. For S this holds because ρ^(n) is a step function on the grid of mesh 1/n. For R\_n it holds because each T\_(l/n) has its corners at 0 and ±l/n. Hence R\_n = S, which is (a).

For (b), the weights are positive by the formulas above. Integrating (a) gives Σ\_l λ\_l = ∫R\_n = (∫ρ^(n))² = 1. Each p^(l) has 2l entries equal to 1/(2l), so m Σ\_i (p^(l)\_i)² = n/l, and a = Σ\_l λ\_l n/l = R\_n(0) = S(0) = n·r(0) = (4n² − 1)/(3n²). ∎

For l < n the weight λ\_l = 4h\_l³·(1/n) is a Riemann sum for the density 4h³ of the continuum mixture. The last weight, λ\_n ≈ 2/n, puts extra mass on the full-width uniform kernel.

## Distance to the extremal autocorrelation

The mixture misses R\* by at most 3/n² at every lag.

**Lemma D.4.** Let E = R\_n − R\*. Then E is even, continuous and supported in \[−1, 1\], ∫E = 0, and |E(s)| ≤ ε for every s, where ε = 3/n².

*Proof.* Both R\_n and R\* are autocorrelations of probability densities supported in \[0, 1\]. So E is even and continuous, vanishes outside \[−1, 1\], and has ∫E = 1 − 1 = 0. By evenness it suffices to take s ≥ 0.

Write ρ(x) = 2x on \[0, 1\] and ρ^(n) = ρ + δ by Lemma D.3. On each cell C\_i = \[i/n, (i+1)/n) with midpoint c\_i, δ(x) = −2(x − c\_i). So |δ| ≤ 1/n, ∫\_(C\_i) δ = 0, and the following hold.

```latex
\int_{C_i} |\delta| = \frac{1}{2n^2},\qquad \int_{C_i} \delta(x)\,x\,dx = -2\int_{C_i}(x-c_i)^2\,dx = -\frac{1}{6n^3},\qquad \int_0^1 \delta^2 = \frac{1}{3n^2}.
```

Expanding the autocorrelation of ρ + δ gives E = A + B + D:

```latex
A(s) = \int \delta(x)\,\rho(x+s)\,dx,\qquad B(s) = \int \rho(x)\,\delta(x+s)\,dx,\qquad D(s) = \int \delta(x)\,\delta(x+s)\,dx .
```

The cells fall into three kinds for A.

- If C\_i + s ⊂ \[0, 1), then ρ(x + s) = 2x + 2s on C\_i. Its contribution is 2∫δ(x)x dx = −1/(3n³), using ∫δ = 0.
- If C\_i + s ⊂ \[1, ∞), then ρ(x + s) = 0 and the contribution is 0.
- At most one cell straddles the point 1 − s. There |ρ| ≤ 2, so the contribution is at most 2∫|δ| = 1/n².

There are n cells, so |A(s)| ≤ n/(3n³) + 1/n² = 4/(3n²). Substituting y = x + s turns B into ∫δ(y)ρ(y − s)dy, and the same three cases give |B(s)| ≤ 4/(3n²). By Cauchy–Schwarz, |D(s)| ≤ ∫δ² = 1/(3n²). Adding, |E(s)| ≤ 3/n². ∎

The bound is crude. Numerically sup|E| ≈ 1/(2n²), attained near s = 1, and E(0) = −1/(3n²). Only the order 1/n² matters below.

## Boundaries generated by a multiplier

When both ends carry the boundary profiles ω\_k = ¼(μ ⋆ ρ\_k) generated by one multiplier μ, the covering sums and the cost depend on the kernels only through R. This is the equality case of Lemma 3.1, written as an identity.

For a multiplier μ = 4·Leb + ν and an autocorrelation R, write B(R, μ) for the right-hand side of (3.2):

```latex
B(R,\mu) = G + \int T\,d\nu - \frac18 \iint R(u-v)\,\nu(du)\,\nu(dv),\qquad G = \int |s|\,R(s)\,ds,\quad T(v) = \int_v^\infty R .
```

**Lemma D.5.** Let ρ\_1, …, ρ\_K be symmetric probability densities on \[0, 1\] with weights λ\_k and mixed autocorrelation R. Let μ = 4·Leb + ν be a multiplier, and put ω\_k = ¼(μ ⋆ ρ\_k) and Δ = ¼(μ ⋆ R) − 1 on \[0, ∞). Assume ω\_k − 1 ∈ L¹ ∩ L² and Δ ∈ L¹(μ). Then for every u ≥ 0

```latex
\text{(i)}\quad \sum_k \lambda_k \int_0^1 \rho_k(x)\,\omega_k(u+x)\,dx = 1 + \Delta(u),\qquad\qquad \text{(ii)}\quad 1 + 2\sum_k \lambda_k \int_0^\infty (\omega_k^2 - 1) = B(R,\mu) + \int_0^\infty \Delta\,d\mu .
```

*Proof.* (i) Substitute ω\_k(t) = ¼∫ρ\_k(t − v) μ(dv) and use Fubini:

```latex
\sum_k \lambda_k \int \rho_k(x)\,\omega_k(u+x)\,dx = \frac14 \int \mu(dv) \sum_k \lambda_k \int \rho_k(x)\,\rho_k(x+u-v)\,dx = \frac14 (\mu \star R)(u).
```

(ii) Put e\_k = ω\_k − 1, so that ½(μ ⋆ ρ\_k) = 2(e\_k + 1). Pointwise, 2e\_k + e\_k² − ½e\_k(μ ⋆ ρ\_k) = −e\_k². Integrate over \[0, ∞), weight by λ\_k and sum:

```latex
\sum_k \lambda_k \int_0^\infty (2e_k + e_k^2) = \frac12 \sum_k \lambda_k \int_0^\infty e_k\,(\mu\star\rho_k) \;-\; \sum_k \lambda_k \int_0^\infty e_k^2 .
```

By Fubini, as in (i), the first term is ½∫Δ dμ: substituting t = v + x gives ∫e\_k(μ ⋆ ρ\_k) = ∫μ(dv)∫ρ\_k(x)e\_k(v + x)dx, and the λ-average of the inner integral is Δ(v) by (i).

The second term is −Σ\_k λ\_k ∫(¼(μ ⋆ ρ\_k) − 1)². The proof of Lemma 3.1 evaluates this quantity at each end, with ρ\_k at one end and ρ̄\_k at the other, and shows that the two ends sum to B(R, μ) − 1. Here ρ̄\_k = ρ\_k, so both ends are equal and −2Σ\_k λ\_k ∫e\_k² = B(R, μ) − 1.

Doubling the display, since both ends carry ω\_k, and noting ω\_k² − 1 = 2e\_k + e\_k², gives (ii). ∎

**The renewal multiplier.** Take μ = μ₁ = 2δ₀ + 2r(u)du, so ν = 2δ₀ + 2g. If R is supported in \[−1, 1\], the computation in the proof of Theorem 4.4 at w = 1 is an equality, because the bracket there equals exactly 8/3 on (0, 1) by Lemma 4.3. Hence

```latex
B(R,\mu_1) = \frac83 \int_0^\infty R - \frac12 R(0) = \frac43 - \frac{R(0)}{2}.
```

For R = R\_n this is 4/3 − ½(4/3 − 1/(3n²)) = 2/3 + 1/(6n²). For R = R\*, Theorem 5.1 gives Δ ≡ 0 and recovers b = 2/3 for any decomposition of R\* into symmetric kernels, in particular for the continuum mixture ∫₀¹ 4h³ T\_h dh.

## The covering defect

With μ = μ₁, the covering sums of the n kernels differ from 1 by O(1/n²), and the difference decays like e^(−κu).

Let ω\_l = ¼(μ₁ ⋆ ρ\_l) and Δ = ¼(μ₁ ⋆ R\_n) − 1. Theorem 5.1 gives ¼(μ₁ ⋆ R\*) ≡ 1 on \[0, ∞), so Δ = ¼(μ₁ ⋆ E) with E = R\_n − R\* as in Lemma D.4.

**Lemma D.6.** For every u ≥ 0, with ε = 3/n² and C₂ = max(7/2, C₀),

```latex
|\Delta(u)| \le C_2\,\varepsilon\,e^{-\kappa (u-1)_+},\qquad \int_0^\infty |\Delta|\,d\mu_1 \le 2C_2\,\varepsilon\,\Big(1 + e + \frac{e}{\kappa}\Big).
```

*Proof.* Write μ₁ = 2δ₀ + 4·Leb + 2g(v)dv. The flat part gives ∫\_(−∞)^u E, and since E is even with ∫E = 0, ∫\_(−∞)^0 E = 0. Hence

```latex
\Delta(u) = \frac12 E(u) + \int_0^u E(s)\,ds + \frac12 \int_0^\infty g(v)\,E(u-v)\,dv .
```

The last integral runs over v ∈ \[u − 1, u + 1\] ∩ \[0, ∞), because E vanishes outside \[−1, 1\].

*Case 0 ≤ u ≤ 1.* The three terms are at most ε/2, ε, and ½·ε·2·2 = 2ε, using |g| ≤ 2 on an interval of length at most 2. So |Δ(u)| ≤ (7/2)ε.

*Case u ≥ 1.* Here E(u) = 0 and ∫₀^u E = ½∫E = 0. On \[u − 1, u + 1\], |g(v)| ≤ C₀e^(−κ(u−1)), so |Δ(u)| ≤ ½·ε·2·C₀e^(−κ(u−1)).

For the integral, Lemma B.1(b) gives r ≤ e. So ∫|Δ|dμ₁ ≤ 2|Δ(0)| + 2e∫₀^∞|Δ|, and ∫₀^∞ e^(−κ(u−1)₊)du = 1 + 1/κ. ∎

In particular Δ ∈ L¹(μ₁), and ω\_l − 1 ∈ L¹ ∩ L² by the decay bound (D.1) below. So Lemma D.5 applies to the n kernels with μ = μ₁.

## Proof of Theorem D.1

The boundary is built in three steps: repair the continuum profiles ω\_l by a decaying increment, average over cells, and truncate at depth L. Each step keeps every covering sum at least 1 and adds O(1/n²) or O(Le^(−κL)) to b. Throughout, ε = 3/n² ≤ 3, β = C₂ε, and ω\_l = ¼(μ₁ ⋆ ρ\_l) ≥ 0.

Two elementary bounds are used repeatedly. First, for t ≥ 1 the atom of μ₁ does not reach the support of ρ\_l, and the flat part integrates ρ\_l to 1, so

```latex
\omega_l(t) - 1 = \frac12 \int_{t-1}^{t} \rho_l(t-v)\,g(v)\,dv,\qquad |\omega_l(t) - 1| \le \frac{C_0}{2}\,e^{-\kappa(t-1)}\quad (t \ge 1). \tag{D.1}
```

Second, for every nonincreasing φ ≥ 0 on \[0, ∞),

```latex
\int_0^\infty \omega_l\,\varphi = \frac14 \int \mu_1(dv) \int \rho_l(x)\,\varphi(v+x)\,dx \le \frac14 \int \varphi\,d\mu_1 \le \frac14\Big(2\varphi(0) + 2e\int_0^\infty \varphi\Big). \tag{D.2}
```

**Step 1: a decaying repair.** Put η(t) = β e^(−κ(t−2)₊) and Ω\_l = ω\_l + η. Since η is nonincreasing and ρ\_l lives on \[0, 1\], the repair raises every covering sum by at least η(u + 1) = βe^(−κ(u−1)₊). By Lemma D.5(i) and Lemma D.6, for every u ≥ 0,

```latex
\sum_l \lambda_l \int \rho_l(x)\,\Omega_l(u+x)\,dx \;\ge\; 1 + \Delta(u) + \beta e^{-\kappa(u-1)_+} \;\ge\; 1 .
```

The continuum cost of the repaired profiles is B\_∞ = 1 + 2Σ\_l λ\_l ∫₀^∞ (Ω\_l² − 1). Expand Ω\_l² − 1 = (ω\_l² − 1) + 2ω\_l η + η². By Lemma D.5(ii), the first part contributes B(R\_n, μ₁) + ∫Δ dμ₁. By (D.2) with φ = e^(−κ(t−2)₊), ∫ω\_l η ≤ βC₄ with C₄ = ½ + (e/2)(2 + 1/κ). And ∫η² = β²(2 + 1/(2κ)). Using Lemma D.6,

```latex
B_\infty \le \frac23 + \frac{1}{6n^2} + 2C_2\varepsilon\Big(1+e+\frac{e}{\kappa}\Big) + 4\beta C_4 + 2\beta^2\Big(2 + \frac{1}{2\kappa}\Big) \;\le\; \frac23 + \frac{C}{n^2}.
```

**Step 2: cell averages.** Put w̃^(l)\_j = m∫\_(I\_j) Ω\_l for every j ≥ 0. The kernels are constant on cells, ρ\_l = m·p^(l)\_i on I\_i. Hence, for every q ≥ 0,

```latex
\sum_i p^{(l)}_i\,\tilde w^{(l)}_{q+i} = \sum_i \rho_l\big|_{I_i} \int_{I_{q+i}} \Omega_l = \int_0^1 \rho_l(x)\,\Omega_l(q/m + x)\,dx .
```

So each discrete covering sum equals the continuum covering sum at u = q/m, and is at least 1 by Step 1. Unlike Appendix B, there is no averaging error to repair. By Cauchy–Schwarz on each cell, (w̃\_j)² ≤ m∫\_(I\_j) Ω², so

```latex
1 + \frac2m \sum_l \lambda_l \sum_{j \ge 0} \big((\tilde w^{(l)}_j)^2 - 1\big) \le B_\infty .
```

The sum converges by the decay bound in Step 3.

**Step 3: truncation.** By (D.1) and the definition of η, for t ≥ 2,

```latex
|\Omega_l(t) - 1| \le \frac{C_0}{2} e^{-\kappa(t-1)} + \beta e^{-\kappa(t-2)} \le C_6\,e^{-\kappa t},\qquad C_6 = \frac{C_0}{2}e^{\kappa} + 3C_2 e^{2\kappa}.
```

Put ε\_L = C₆e^(−κ(L−1)), and let L₀ be the least L ≥ 3 with ε\_L ≤ 1. Cell averages inherit the bound, so |w̃^(l)\_j − 1| ≤ ε\_L for every cell I\_j ⊂ \[L − 1, ∞). For L ≥ L₀ define the certificate's boundary vectors by

```latex
w^{(l)}_j = \tilde w^{(l)}_j + \varepsilon_L\quad (j < Lm),\qquad w^{(l)}_j = 1\quad (j \ge Lm).
```

*Covering.* For q ≤ Lm − m every cell q + i lies in the box. The sum is then the Step 2 sum plus ε\_L, so it is at least 1. For Lm − m < q ≤ Lm, split the kernel cells into those inside the box and those past it:

```latex
\sum_l \lambda_l \sum_i p^{(l)}_i w^{(l)}_{q+i} = 1 - \sum_l \lambda_l \sum_{i:\ q+i<Lm} p^{(l)}_i \big(1 - \tilde w^{(l)}_{q+i} - \varepsilon_L\big) \;\ge\; 1 .
```

Every cell inside the box at such a shift lies in \[L − 1, L), where 1 − w̃ ≤ ε\_L, so each term in the subtracted sum is at most 0. As in Appendix B, the deficit carries the in-box mass as a factor, so one increment of size ε\_L repairs all far-end shifts at once.

*Cost.* With the discrete b of (2.2),

```latex
b = \Big[1 + \frac2m \sum_l \lambda_l \sum_{j\ge 0} (\tilde w_j^2 - 1)\Big] - \frac2m \sum_l \lambda_l \sum_{j \ge Lm} (\tilde w_j^2 - 1) + \frac{4\varepsilon_L}{m} \sum_l \lambda_l \sum_{j<Lm} \tilde w_j + 2L\varepsilon_L^2 .
```

The four terms are bounded as follows.

1. The bracket is at most B\_∞ by Step 2.
2. For j ≥ Lm, |w̃\_j − 1| ≤ C₆e^(−κj/m) ≤ 1, so |w̃\_j² − 1| ≤ 3|w̃\_j − 1|. Also (1/m)Σ\_(j≥Lm) e^(−κj/m) ≤ (1 + 1/κ)e^(−κL). So the tail term is at most 6C₆(1 + 1/κ)e^(−κL).
3. (1/m)Σ\_(j\<Lm) w̃\_j = ∫₀^L Ω\_l. By (D.2) with φ = 𝟙\_\[0,L\], ∫₀^L ω\_l ≤ ½ + (e/2)L, and ∫η ≤ 3C₂(2 + 1/κ). So the third term is at most 4ε\_L(½ + (e/2)L + 3C₂(2 + 1/κ)).
4. The last term is 2Lε\_L² ≤ 2Lε\_L.

Since ε\_L = C₆e^κ e^(−κL), terms 2 to 4 together are at most C′Le^(−κL). Hence

```latex
a = \frac43 - \frac{1}{3n^2},\qquad b \le \frac23 + \frac{C}{n^2} + C' L e^{-\kappa L},\qquad a\,b \le \frac89 + \frac43\Big(\frac{C}{n^2} + C' L e^{-\kappa L}\Big),
```

using Lemma D.3 for a, and a ≤ 4/3 for the product. Finally, if L = max(L₀, ⌈(3/κ)log(n+1)⌉), then e^(−κL) ≤ (n+1)^(−3) and L ≤ L₀ + 1 + (3/κ)log(n+1). So Le^(−κL) ≤ C‴/n², and a·b ≤ 8/9 + C″/n². ∎

## Remarks

**Rate.** The bound a·b ≤ 8/9 + C″/n² has the order of the exactly optimal certificates for these kernels, a·b = 8/9 + 2/(9n²) − 1/(9n⁴) up to an e^(−2κL) truncation term. Proposition 5.2 has an extra log m, because Appendix B spreads a uniform increment over the whole box. Here the covering defect decays like e^(−κu) (Lemma D.6), so the repair can decay too, and only the far-end increment ε\_L depends on L. The same device should remove the log m from Proposition 5.2, as the remark after Appendix B anticipates; that is not proved here.

**What the proof uses.** It uses Lemmas 3.1, 4.1, 4.3 and B.1(b), Theorems 4.4 and 5.1, and Proposition 2.1, and no numerical input. It does not need the exact discrete renewal multiplier recorded in README\_symmetric\_certificates. That multiplier would give the exact infinite-box value b = 2/3 + 1/(3n²), but it has been checked only for n ≤ 30.

**Number of kernels.** The construction uses K = n kernels, growing with the resolution. Whether a bounded number of symmetric kernels reaches 2√2/3 remains open. A single symmetric kernel cannot reproduce R\* exactly, because the Fourier transform of R\* has simple zeros and so is not the square of an entire function.

**Numerical check.** `appD_construct.py` builds the certificate of the proof literally. It uses κ = 2, the exact renewal function of U(0, 1) (Irwin–Hall sums in 50-digit arithmetic), the smallest β that the inequality of Step 1 allows for the computed defect, and the smallest far-end increment τ. Every covering sum is at least 1 in double precision. The constants of the proof are crude, and the table shows the actual sizes. The last column uses the exactly optimal boundary at L = 8 for the same kernels.

| n | m | n²·max\|Δ\| on \[0, 1\] | β·n² | τ at L = 8 | n²(a·b − 8/9), this construction | n²(a·b − 8/9), optimal boundary |
| --- | --- | --- | --- | --- | --- | --- |
| 4 | 8 | 0.144 | 0.144 | 1×10⁻¹⁶ | 1.274 | 0.215 |
| 8 | 16 | 0.172 | 0.146 | 4.3×10⁻⁸ | 1.312 | 0.221 |
| 16 | 32 | 0.191 | 0.146 | 5.3×10⁻⁸ | 1.314 | 0.222 |
| 32 | 64 | 0.201 | 0.146 | 5.6×10⁻⁸ | 1.316 | 0.222 |

The proof's bound on the defect is n²·max|Δ| ≤ 3·7/2 = 10.5, against about 0.2 in practice. The construction's n²(a·b − 8/9) settles near 1.32. That is about six times the optimal 2/9, as expected from a repair that is not optimized, and it is bounded in n, as Theorem D.1 asserts. `appD_checks.py` gives n²·sup|R\_n − R\*| = 0.33, 0.40, 0.45, 0.47, 0.49 and 0.50 at n = 1, 4, 8, 16, 64 and 256, against the bound 3 of Lemma D.4.
