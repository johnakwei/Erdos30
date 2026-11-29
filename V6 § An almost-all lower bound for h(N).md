# V6 §: An almost-all lower bound for h(N)

Oct 16, 2026 · @John Akwei

For all N outside a set of density zero, the lower-bound deficit √N − h(N) is at most N^{1/43+ε}. That is far below the N^{1/4} scale where the upper bound sits.

## Why look at typical N

V4 and V5 record the lower side of Erdős #30 as √N − O(N^{0.2625}), from Baker–Harman–Pintz, and call it an asymmetry: the lower exponent is worse than the proved upper exponent 1/4. That comparison is a worst case over N. The exponent 0.2625 is set by the longest prime gaps near √N, and those gaps are rare.

R. Li's preprint [arXiv:2308.04458](https://arxiv.org/abs/2308.04458) (v8, October 2025) proves that \[x − x^{0.52}, x\] contains a prime for all large x. That lowers the uniform figure to √N − O(N^{0.26}), and Li states the Sidon consequence himself (his Theorem 10). V6 should update the V4/V5 figure; the asymmetry with 1/4 survives either way.

This section asks how large √N − h(N) is for typical N. The answer comes from exceptional-set theorems for primes in short intervals, the same input van Doorn and Tang use for gaps in multiplicative Sidon sets (van Doorn–Tang, 2026, §§3–4). No new construction is needed: Singer sets and the Hulak–Ramos–de Queiroz transfer suffice.

The local-lemma part of van Doorn–Tang does not transfer. The sub-project's Milestone 2 check found that a near-extremal Singer core admits no single addable point, and that a prime gap can be bridged from below by at most one extra element (repair\_feasibility.py). The exceptional-set part transfers directly.

## Setup: the deficit is a backward prime gap

For every prime p with 5 ≤ p ≤ √N, h(N) ≥ p + 1. So the deficit √N − h(N) is bounded pointwise by the distance from √N back to the previous prime.

**Lemma 1 (Singer transfer).** Let p ≥ 5 be prime with p² ≤ N. Then h(N) ≥ p + 1.

*Proof.* Singer's construction gives a Sidon set of size p + 1 modulo M = p² + p + 1. Deleting its largest cyclic gap leaves an interval Sidon set of full size whenever N ≥ p² + p + 2 − ⌊3p/2⌋ (Hulak–Ramos–de Queiroz, 2026, §4.5; Lean: `IsSidonMod.exists_full_intervalSidon_of_singer_parameters_clean`). Since ⌊3p/2⌋ = p + ⌊p/2⌋, the threshold equals p² + 2 − ⌊p/2⌋, which is at most p² once p ≥ 4. ∎

Write P(x) for the largest prime ≤ x and G(x) = x − P(x) for the backward prime gap at x. Lemma 1 with p = P(√N) gives, for √N ≥ 5,

```latex
\sqrt{N} - h(N) \;\le\; G(\sqrt{N}) - 1 \;<\; G(\sqrt{N}).
```

For 0 < α < 1 define the bad set B\_α = {x ≥ 1 : (x − x^α, x\] contains no prime}, equivalently {x : G(x) ≥ x^α}. If √N ≥ 5 and √N ∉ B\_α, then √N − h(N) < N^{α/2}. Everything below bounds how many N have √N in B\_α.

**Lemma 2 (shape of B\_α).** On \[1, X\], B\_α is a union of at most π(X) + 1 intervals.

*Proof.* The map φ(x) = x − x^α has φ′(x) = 1 − αx^{α−1} ≥ 1 − α > 0 for x ≥ 1, so it is increasing. For x in a prime gap \[p\_k, p\_{k+1}), x ∈ B\_α exactly when φ(x) ≥ p\_k. That is a single interval \[φ^{−1}(p\_k), p\_{k+1}) or empty. ∎

**Lemma 3 (from x to N).** If B ⊆ \[1, X\] is a union of K intervals of total length m, then #{N ≤ X² : √N ∈ B} ≤ 2Xm + K.

*Proof.* An interval \[u, v) contains √N for at most v² − u² + 1 ≤ 2X(v − u) + 1 integers N. Sum over the K intervals. ∎

## Proposition A: density one, deficit N^{1/43+ε}

For almost all N the deficit is at most a fixed small power, 1/43 + ε, with exceptions of relative density (log Y)^{−B}.

**Input (R. Li, 2024).** Let θ = 1/21.5 + ε. For every B > 0 and all large X, all integers n ∈ \[X, 2X\] outside a set of O\_{ε,B}(X(log X)^{−B}) satisfy: \[n, n + n^θ\] contains a prime ([arXiv:2407.05651](https://arxiv.org/abs/2407.05651), Theorem 1.1). This sharpens Jia's θ = 1/20 + ε ([Acta Arith. 76 (1996), 21–84](https://www.impan.pl/pl/wydawnictwa/czasopisma-i-serie-wydawnicze/acta-arithmetica/all/76/1/109022/almost-all-short-intervals-containing-prime-numbers)).

**Proposition A.** Fix ε > 0 and B > 0. For all N ≤ Y outside a set of O\_{ε,B}(Y(log Y)^{−B}) integers,

```latex
h(N) \;>\; \sqrt{N} - 3\,N^{1/43+\varepsilon}.
```

*Proof.* Apply the input with ε replaced by 2ε, so θ/2 = 1/43 + ε. Put x = √N and n = n(N) = ⌊x − 2x^θ⌋.

1. *A good n gives a prime just below √N.* If n is not exceptional, take a prime p ∈ \[n, n + n^θ\]. Then p ≥ n > x − 2x^θ − 1 ≥ x − 3x^θ, and p ≤ n + n^θ ≤ x − x^θ < x. For large N, p ≥ 5 and p² ≤ N, so Lemma 1 gives h(N) ≥ p + 1 > √N − 3N^{θ/2}.
2. *Each n serves few N.* The map x ↦ x − 2x^θ has derivative at least 1 − 2θ > 1/2, so {x : n(x) = n} is an interval of length at most 2 lying in \[n, 2n\] for large n. By Lemma 3 it contains √N for at most 8n + 1 integers N.
3. *Sum over exceptional n.* Split n ≤ √Y into dyadic blocks \[Z, 2Z\]. A block with Z ≥ Y^{1/4} has O(Z(log Z)^{−B}) exceptional n, each serving O(Z) values of N, so O(Z²(log Y)^{−B}) in all. These blocks sum to O(Y(log Y)^{−B}). Blocks with Z < Y^{1/4} serve at most O(Y^{1/2}) values of N. ∎

With Jia's published θ in place of Li's, the same proof gives deficit N^{1/40+ε}. Li's preprint has gone through six versions, one correcting an error in the proof, so the V6 text should cite both until it appears.

A later preprint by Li, *Primes in almost all short intervals II* ([Cambridge Open Engage, 2025](https://www.researchgate.net/publication/396669425_Primes_in_almost_all_short_intervals_II)), claims θ = 1/22 + ε for intervals \[n − n^θ, n\]. The same proof would give deficit N^{1/44+ε}. Only its abstract has been checked.

## Proposition B: power-saving exceptional sets

Any bound on the measure of prime-free short intervals converts into a count of exceptional N with a power saving. The conversion costs a square root: measure X^ν in x becomes Y^{(1+ν)/2} in N.

**Definition.** For 0 < α < 1 let ν(α) be the least ν ≥ 0 such that, for every ε > 0 and all large X, the set of y ∈ \[0, X\] for which (y, y + y^α\] contains no prime has measure at most X^{ν+ε}. In van Doorn–Tang's notation ν(α) ≤ λ(α) ≤ µ(α) (their Definitions 3.1 and 4.1), since their exceptional sets are larger.

**Proposition B.** Let 0 < α < 1 and ε > 0. For all N ≤ Y outside a set of O(Y^{(1+ν(α))/2+ε} + Y^{1/2}) integers,

```latex
h(N) \;>\; \sqrt{N} - N^{\alpha/2}.
```

*Proof.* Let x ∈ B\_α ∩ \[1, X\] and y = φ(x) = x − x^α. Since y^α ≤ x^α, the interval (y, y + y^α\] lies inside (y, x\], which has no prime. So y is in the exceptional set of the definition. As φ′ ≥ 1 − α, the measure of B\_α ∩ \[1, X\] is at most (1 − α)^{−1}X^{ν+ε}. Lemma 2 makes B\_α ∩ \[1, X\] a union of at most π(X) + 1 intervals. Lemma 3 with X = √Y bounds the N ≤ Y with √N ∈ B\_α by O(Y^{(1+ν)/2+ε}) + π(√Y) + 1. Every other N with √N ≥ 5 has deficit below N^{α/2}. ∎

Two instances matter most.

**Corollary B1 (unconditional).** Gafni and Tao's bounds give µ(α) ≤ 10/11 for every α > 10/33, as read by van Doorn and Tang (2026, proof of Theorem 4.2). Hence h(N) > √N − N^{5/33+ε} for all N ≤ Y outside O(Y^{21/22+ε}). Here 5/33 ≈ 0.152 and 21/22 ≈ 0.955.

**Corollary B2 (Lindelöf).** The Lindelöf Hypothesis gives µ(α) ≤ 1 − α for all α ∈ \[0, 1\] (Bazzanella, 2009, Lemma 4, via van Doorn–Tang §4). Taking α = 2δ: for every δ > 0, h(N) > √N − N^δ for all N ≤ Y outside O(Y^{1−δ+ε}).

Corollary B2 is the lower half of Erdős #30 with a power-saving exceptional set, for every exponent at once. Under Lindelöf, the only N where the lower half could fail form a set of size Y^{1−δ+ε} below Y.

## The regimes side by side

Unconditionally, the deficit exponent falls from 0.26 for every N to 1/43 + ε for almost every N. Each step down is paid for with a larger exceptional set.

| Prime input | Deficit √N − h(N) ≪ | Exceptional N ≤ Y | Assumption |
| --- | --- | --- | --- |
| Baker–Harman–Pintz (2001): all gaps ≪ x^{0.525} | N^{0.2625} | none | none |
| R. Li (2023): all gaps ≪ x^{0.52} | N^{0.26} | none | none (preprint) |
| Stadlmann (2022): λ(α) ≤ 1.23 − α | N^{α/2}, any α > 0.23 | Y^{(2.23−α)/2+ε} | none |
| Gafni–Tao (2025): µ(α) ≤ 10/11 for α > 10/33 | N^{5/33+ε} ≈ N^{0.152} | Y^{21/22+ε} ≈ Y^{0.955} | none |
| Jia (1996): θ = 1/20 + ε | N^{1/40+ε} | o(Y) | none |
| R. Li (2024): θ = 1/21.5 + ε | N^{1/43+ε} ≈ N^{0.023} | Y(log Y)^{−B} | none (preprint) |
| R. Li (2025): θ = 1/22 + ε | N^{1/44+ε} | o(Y) | none (preprint) |
| Cramér (1920): all gaps ≪ √x log x | N^{1/4} log N | none | RH |
| Selberg (1943): almost all (x, x + ψ(x) log² x\] | ψ(N) log² N, any ψ → ∞ | o(Y) | RH |
| Bazzanella (2009): µ(α) ≤ 1 − α | N^δ, any δ > 0 | Y^{1−δ+ε} | Lindelöf |
| Subpolynomial gaps (Cramér model) | N^ε, any ε > 0 | none | conjecture |

The θ rows go through Proposition A, the λ and µ rows through Proposition B, and the uniform rows through Lemma 1 alone. The λ and µ inputs are as stated by van Doorn and Tang (2026, §§3–4). Under RH the uniform deficit N^{1/4} log N matches the upper-bound scale, while Selberg's almost-all bound is logarithmic.

## A numerical look, N ≤ 10^14

Up to 10^14 the backward gap D(N) = √N − P(√N), which bounds the deficit by Lemma 1, has a median near 0.6·ln √N. On the top two decades it never exceeds 0.12·N^{1/4}.

| Y | Median D(N) | Median D(N)/ln √N | 99.9th pct. D(N) | Max D(N) | Max D(N)/N^{1/4}, N ∈ (Y/100, Y\] | Share of N ≤ Y with D(N) > N^{1/8} |
| --- | --- | --- | --- | --- | --- | --- |
| 10^8 | 4.94 | 0.568 | 32.3 | 36 | 0.922 | 27.1% |
| 10^10 | 6.39 | 0.581 | 51.6 | 72 | 0.406 | 16.5% |
| 10^12 | 7.96 | 0.599 | 70.0 | 114 | 0.218 | 7.3% |
| 10^14 | 9.52 | 0.610 | 85.6 | 154 | 0.113 | 2.1% |

Medians and the 99.9th percentile come from 2·10^6 uniform samples of N per row. The maxima and the shares are exact over all prime gaps up to √Y. The maxima are the known maximal prime gaps below 10^4, …, 10^7 (36, 72, 114, 154), a check on the code (almost\_all\_illustration.py).

The last column is Proposition B at α = 1/4 seen in a finite range: the share of N whose deficit bound exceeds N^{1/8} falls from 27% to 2.1%. The medians sit below the Poisson-model value ln 2 ≈ 0.69 and rise with Y.

These numbers are an illustration, not evidence for any asymptotic claim. D(N) is only an upper bound for the deficit: shifted windows of larger Singer sets can do better, and h(N) is known exactly only for N ≤ 586.

## What this changes for Erdős #30

In the almost-all sense, Erdős #30 is a question about the upper bound alone. The asymmetry recorded in V4 and V5 reverses for typical N.

**Two-sided bound for almost all N.** Proposition A and the upper bound of V5 Part V give, for all N outside a set of density zero,

```latex
-3\,N^{1/43+\varepsilon} \;<\; h(N) - \sqrt{N} \;\le\; 0.9428096\,N^{1/4} + O(1).
```

For typical N the lower error is the smaller of the two by a power of N.

**The upper half implies an almost-all Erdős #30.** Suppose the upper half holds: h(N) ≤ √N + C\_ε N^ε for every ε > 0 (SidonUpperBoundHypothesis in Hulak–Ramos–de Queiroz). Then |h(N) − √N| ≪ N^ε for almost all N:

- unconditionally, for every ε > 1/43 (Proposition A);
- under Lindelöf, for every ε > 0, with O(Y^{1−ε+o(1)}) exceptions below Y (Corollary B2).

The all-N version needs subpolynomial prime gaps instead, beyond the √x log x gaps that RH gives.

**True/false framing.** Hulak–Ramos–de Queiroz prove that subpolynomial prime gaps together with the upper half imply Erdős #30 (Corollary 6.3, `erdos30_of_gap_and_upper`). So a negative answer needs one of two things:

1. prime gaps of size x^c infinitely often, for some c > 0, against the Cramér model; or
2. a failure of the upper half: some c > 0 with (h(N) − √N)/N^c unbounded. The proved upper bound forces c ≤ 1/4.

Under route 1 the failing N lie inside the exceptional sets above, so they have density zero for each fixed ε > 1/43, and a power-saving count under Lindelöf. Route 2 is the one the smoothing work (V5 Parts III–VI) bears on.

**What the result does not do.**

- *It says nothing about the exceptional N.* Monotonicity of h cannot reach them. Bridging an exceptional N from a good N′ < N costs √N − √N′, which is again a prime gap.
- *It needs no new construction, and suggests none.* Singer, Bose–Chowla and Ruzsa sets all need prime or prime-power parameters (V5, Stage 0). The Milestone-2 check found that a Singer core gains at most one element across a prime gap. Covering every N needs short prime gaps everywhere or a construction not indexed by primes.
- *It does not touch the upper bound,* where the open part of the problem now sits.

## Novelty and literature status

The uniform Sidon consequence of prime-gap bounds is classical, and R. Li states it for gaps x^{0.52}. The almost-all version was not found in any source checked. It is a short consequence of known theorems, so V6 should present it as a remark, not as a new theorem, until the open checks below are done.

| Source | What it says on this point |
| --- | --- |
| [erdosproblems.com/30](https://www.erdosproblems.com/latex/30) | Upper bounds to Carter–Hunter–O'Bryant's 0.98183; lower bound only Singer's (1 − o(1))√N. No almost-all statement. |
| [Hulak–Ramos–de Queiroz (2026)](https://arxiv.org/abs/2605.03274) | Uniform reductions only: Bertrand, BHP, and subpolynomial gaps (Corollary 6.3). |
| [van Doorn–Tang (2026)](https://arxiv.org/abs/2606.07428) | The exceptional-set method, applied to multiplicative Sidon gaps only. |
| [R. Li (2023)](https://arxiv.org/abs/2308.04458) | Uniform x^{0.52} gaps; Theorem 10 gives the uniform Sidon consequence. |
| [R. Li (2024)](https://arxiv.org/abs/2407.05651) | Almost-all primes; the applications seen are to integer parts, three primes and Goldbach, not Sidon sets. |

Open checks before V6 goes out:

- [ ] O'Bryant's annotated bibliography of Sidon sequences (Electron. J. Combin. DS11) and its later updates.
- [ ] The full applications sections of Li (2024, §8) and Li (2025).
- [ ] A zbMATH or MathSciNet search for Sidon sets with "almost all" and "short intervals".

The exceptional-set idea should be credited to van Doorn and Tang's use of it for multiplicative Sidon sets. Li's 2023 and 2024 results are preprints with eight and six versions, so the refereed citations remain Baker–Harman–Pintz (uniform) and Jia (almost all).

## References for this section

R. C. Baker, G. Harman and J. Pintz, The difference between consecutive primes, II. *Proc. London Math. Soc.* (3) 83 (2001), no. 3, 532–562.

D. Bazzanella, Prime numbers in intervals starting at a fixed power of the integers. *J. Aust. Math. Soc.* 87 (2009), 83–99. Cited through van Doorn–Tang, §4.

H. Cramér, Some theorems concerning prime numbers. *Ark. Mat. Astron. Fys.* 15 (1920), no. 5, 1–33.

A. Gafni and T. Tao, On the number of exceptional intervals to the prime number theorem in short intervals. [arXiv:2505.24017](https://arxiv.org/abs/2505.24017) (2025). Cited through van Doorn–Tang, proof of Theorem 4.2.

D. B. Hulak, A. F. Ramos and R. J. G. B. de Queiroz, Formalizing Singer Sidon constructions and Sidon set infrastructure in Lean 4. [arXiv:2605.03274](https://arxiv.org/abs/2605.03274) (2026).

C. Jia, Almost all short intervals containing prime numbers. *Acta Arith.* 76 (1996), 21–84. [DOI 10.4064/aa-76-1-21-84](https://www.impan.pl/pl/wydawnictwa/czasopisma-i-serie-wydawnicze/acta-arithmetica/all/76/1/109022/almost-all-short-intervals-containing-prime-numbers).

R. Li, The number of primes in short intervals and numerical calculations for Harman's sieve. [arXiv:2308.04458](https://arxiv.org/abs/2308.04458) (2023; v8, 2025).

R. Li, Primes in almost all short intervals. [arXiv:2407.05651](https://arxiv.org/abs/2407.05651) (2024; v6).

R. Li, Primes in almost all short intervals II. Cambridge Open Engage, [doi:10.33774/coe-2025-jrnjl](https://www.researchgate.net/publication/396669425_Primes_in_almost_all_short_intervals_II) (2025).

A. Selberg, On the normal density of primes in small intervals, and the difference between consecutive primes. *Arch. Math. Naturvid.* 47 (1943), no. 6, 87–105.

J. Stadlmann, On the mean square gap between primes. [arXiv:2212.10867](https://arxiv.org/abs/2212.10867) (2022). Cited through van Doorn–Tang, §4.

W. van Doorn and Q. Tang, Gaps in multiplicative Sidon sets II. [arXiv:2606.07428](https://arxiv.org/abs/2606.07428) (2026).

Code: almost\_all\_illustration.py (numerical section) and repair\_feasibility.py (Milestone-2 check).
