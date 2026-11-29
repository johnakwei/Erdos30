# Audit Documentation of Three Claims in the Erdős Problem 30 Repository

**Prepared:** 28 November 2026  
**Scope:** Independent source-level and computational audit of three external review observations concerning the monograph (*A Data Science Analysis of Erdős Problem 30*, 27 Nov 2026 revision) and the companion drafts (`Erdos30_Section6_10_AppendixE.tex`, `Erdos30_FourPoint_Living_Document.md`, `Erdos30_TrackA_BulkDesign_Companion.tex`).  
**Epistemic Labels Used (matching project conventions):** **Proved**, **Certified** (exhaustive or direct check in compiled code), **Measured** (numerical/empirical, not a proof), **Unverified Externally**, and **Retracted / Bug Found**.

---

## Executive Summary

| # | Claim Under Review | Audit Verdict | Status of Underlying Mathematical Claim | Immediate Action Needed |
| :---: | :--- | :--- | :--- | :--- |
| **1** | *"Theorem 6.11 claims the four-point limit is $\frac{2\sqrt{2}}{3}$. That would settle the Doc's open question, but only the AI that wrote it has checked it."* | **Critique Confirmed (and strengthened)** | **Unverified Externally** — 5 specific proof/verification gaps & a missing-scripts reproducibility gap identified below. | Keep **out** of the main monograph until all 5 gaps are written out rigorously, the 4 cited C scripts are deposited in `Erdos30\`, and an independent verifier checks every step. |
| **2** | *"A Bose class at $2^{12}$ gives excess `19.87`, which beats Singer's `18.73` (certified). That means Table 28b is wrong."* | **Confirmed & Independently Certified** | **Certified** (`19.869466` at $d = 12$, $t^* = 1{,}350{,}227$, $4{,}084$ marks in $N = 16{,}517{,}157$; full $O(m^2)$ interval Sidon check **PASS**). | **Table 28b's `17.19 (3)` is accurate only under its restricted `d <= 8` header**, but the monograph's **prose conclusions (P171, P2748) are factually wrong**; add an `any d` column and correct P171/P2748. |
| **3** | *"It claims a proof that no 21-mark ruler exists at $N = 420$."* | **Critical Soundness Bug Found** | **Retracted as Proof** (concerning Fejér-ban $h_{F_{\text{Fej}}}(420) \le 20$; unrestricted $h(420) = 23$). Unpatched `prove_fejer_v27_avx_mt.c` silently drops `~1.1%–1.6%` of valid rulers! | **Retract** the `N = 420` (Gap Sets 2–4) and `N = 447` UNSAT proof claims in the Living Doc & Companion `.tex`; apply the 1-line fix and re-verify (or settle via `settle_fejer2.py`). |

---

## Claim 1 · Theorem 6.11 and the Four-Point Limit $\frac{2\sqrt{2}}{3}$

> **Reviewed Statement:** *"Theorem 6.11 claims the four-point limit is $2\sqrt{2}/3$. That would settle the Doc's open question, but only the AI that wrote it has checked it."*

### 1.1 Exact Source and Mathematical Statement
- **Primary draft:** `Erdos30_Section6_10_AppendixE.tex` (dated `22 November 2026`, authored by *John Akwei and Antigravity Research Companion*, 558 lines), mirrored in `Erdos30_FourPoint_Living_Document.md` (Parts II–III, lines 185–429).
- **Theorem 6.11 statement (`Erdos30_Section6_10_AppendixE.tex`, lines 97–105):** For the four-point Lasserre/Sherali–Adams interval relaxation $\hat{h}_4(N)$ (degree-2 moment matrix $M_2(y) \succeq 0$ with Hankel symmetry, exact Sidon 3-AP and additive-quadruple zeros, nonnegativity, Sherali–Adams, pair/3-point/complement-3-point/4-point difference and distinct-sum budgets, and all $N$ complement matrices $M_1 - M_1^{(z)} \succeq 0$), for every fixed $0 < \eta < \frac{1}{16}$,
  $$\hat{h}_4(N) \ge \sqrt{N} + \frac{2\sqrt{2}}{3}\,N^{1/4} - O_\eta\!\left(N^{1/4 - \eta}\right), \qquad\text{hence}\qquad \lim_{N \to \infty}\frac{\hat{h}_4(N) - \sqrt{N}}{N^{1/4}} = \frac{2\sqrt{2}}{3},$$
  claimed to close unconditionally with zero measured constants from $N_0 = 10^{24}$.
- **Relation to the monograph's open question:**
  - The monograph (*A Data Science Analysis of Erdős Problem 30*, Parts VI, X, XII) and its ongoing `step21_four_point\`–`step27_four_point\` folder sequence (through `28 Nov 2026`, `step27_four_point/README_step27_four_point.md`) pursue the **deep-hole ($\alpha = 1, \theta = 0.3$) cyclic `SmearCUL` programme** (aiming for $O(1)$ error, currently at uniform cyclic hole-block bound $U_{27} \to 396.6$ vs. measured `10–13`).
  - Theorem 6.11 instead pivots to a **shallow-hole, zero-smear, decoupled atom-width regime** ($\theta_N = N^{-\eta} \to 0$, $M = q^2 + q + 1 \in [0.50, 0.725]\,\theta_N H$, $\alpha_N = (1-\theta_N)/(M\delta) \ll \theta_N^3$, $c_s = 6/\theta_N$), trading the $O(1)$ error term for $-O_\eta(N^{1/4-\eta})$ in order to bypass the deep-hole $\theta_{\text{eff}} \approx 0.20$ wall and avoid numerical continuum grids.
  - If Theorem 6.11 were completely verified, it *would* settle the leading-constant question $\lim_{N\to\infty}(\hat{h}_4(N)-\sqrt{N})/N^{1/4} = \frac{2\sqrt{2}}{3}$ (leaving the $O(1)$ second-order error open).

### 1.2 Verification Provenance & Reproducibility Gap
- **Self-disclosed lack of external verification:** Section 6.10 (*Reading and caveats*, line 137 of `Erdos30_Section6_10_AppendixE.tex`) explicitly confirms the critique:
  > *"Appendix E has undergone an internal adversarial referee pass (Referee Pass 1...), with every intermediate bound audited in compiled C, but it has not yet undergone independent external peer review or Lean formalization."*
- **Critical missing-files gap in `Erdos30\`:** Section E.6 (lines 551–556) cites **four** compiled C verification scripts:
  1. `verify_tight_CT_complete.c`
  2. `verify_singer_2d_hankel_exact.c`
  3. `verify_theorem15_8_refereed.c`
  4. `verify_cyclic_to_interval_bridge.c`
  
  **None of these four files exists in `c:\Users\johna\Dropbox\Programming\Science\Erdos30\`.** All four currently exist only in the agent's local scratch folder (`C:\Users\johna\.gemini\antigravity\brain\bc5e32ac-142f-4987-b841-3c872794e22f\scratch\`). An external reviewer working from `Erdos30\` therefore cannot inspect or rerun the cited verification suite.

### 1.3 Concrete Mathematical & Verification Gaps Found in This Audit
A line-by-line review of `Erdos30_Section6_10_AppendixE.tex` and its four C scripts surfaced **five concrete gaps** that must be closed before Theorem 6.11 can be treated as a proved theorem:

1. **(G1) Missing explicit formula and full Hankel-symmetrization proof for the combined tensor $y(S)$ on $V = A \sqcup B_C \sqcup B_I$:**
   - Proposition E.7(3) (line 416) describes `CondBulk` only by its *un-symmetrized* rank-one congruence scaling $I_e(A_{\text{end}})/p_e$ on $e \in Z_{BB}$. For a 4-set $\{b_1, b_2, b_3, b_4\} \subset B$, that un-symmetrized scaling produces $\mathbb{E}_{\mu_A}[I_{12} I_{34}]/(p_{12} p_{34})$ on entry $(\{b_1,b_2\},\{b_3,b_4\})$, which differs from $\mathbb{E}_{\mu_A}[I_{13} I_{24}]/(p_{13} p_{24})$ on $(\{b_1,b_3\},\{b_2,b_4\})$, violating Hankel symmetry.
   - Restoring exact Hankel symmetry (e.g., via 6-pair conditioning $\mathbb{E}[\prod_{1\le i<j\le 4} I_{ij}]$ or pairing symmetrization) is referenced conceptually, but **the exact symmetrized formulas for $y_3$ and $y_4$ are never written out in Appendix E**, and Lemma E.7a's proof (line 442) bounds only pairwise indicator covariances $\Cov(I_{13}, I_{24})/(p_{13} p_{24})$ without controlling 3- to 6-way indicator cumulants or verifying that Sherali–Adams and exact $\xi=0$ `CUL` constraints survive symmetrization.

2. **(G2) Major stated results lack proof blocks in Appendix E:**
   - **Proposition E.7** (lines 407–422) has **no proof block** in `Erdos30_Section6_10_AppendixE.tex`; in particular, Eq. (E.14) for $c_{AB}$ and the $(Z_{AA}, Z_{BB})$ cross-term bound $Y_{03} \le 1.2 f_a / ((1-2p_N)(1-\alpha_N))$ are asserted without derivation.
   - **Theorem E.8** (lines 462–473) also has **no proof block**: the inhomogeneous Boolean–Wick collar floors $c_{CC}, c_{CI}$ (Eq. (E.18)) after Sidon-zero deletion and the interval $\xi = 0 \leftrightarrow \xi \neq 0$ duality bound $\xi_{0\leftrightarrow \neq 0} \le \frac{2}{3}((m_C/(2m_{\text{atom}}))^2 + 1)/(\theta_N^2 \sqrt{N})$ (item 3) are stated without proof.

3. **(G3) Omitted `CondBulk` correlation cancellation in Section E.5 Step 1 ($E_4(z, w; d) \le 1$):**
   - Section E.5 Step 1 (lines 491–496) bounds $E_4(z, w; d) \le 1 - c_s\delta + \frac{2}{M} + 2f_a + 4\psi_{\max}$ by invoking a pointwise inequality $y_3(z, x, x+d) \le f_z y_2(x, x+d)$ (and analogously for $y_4$).
   - **Why that one-line argument is incomplete:** Under `CondBulk`, for two bulk pairs $e_1 = \{z, w\}$ ($d_1 = w - z < M$) and $e_2 = \{x, x+d_2\}$ ($d_2 < M$) whose unique Singer difference pairs in $S$ share a vertex, $I_{e_1}$ and $I_{e_2}$ are positively correlated with $\Cov_{\mu_A}(I_{e_1}, I_{e_2}) = \Theta(p_N^3) > 0$. Along $\theta_N = N^{-\eta}$, $p_N^3 \sim N^{3\eta/2 - 3/8} \gg c_s\delta \sim 6 N^{\eta - 1/2}$ (larger by a factor $N^{1/8 + \eta/2} > 10^3$ at $N = 10^{24}$!). Thus the bulk factor $\mathbb{E}[I_{e_1} I_{e_2}]/(p_{e_1} p_{e_2}) = 1 + \Theta(p_N^3)$ individually overshoots $1$ by far more than $c_s\delta$.
   - The overshoot can cancel only when the atom contribution $E_A(d_2) - \Cov(X_1, X_2)/p_{e_1}$ and the bulk contribution $E_2^B(d_2)(1 + \Cov(X_1, X_2)/(p_{e_1} p_{e_2}))$ are summed together, leaving $\frac{\Cov(X_1, X_2)}{p_{e_1}}\bigl(\frac{E_2^B(d_2)}{p_{e_2}} - 1\bigr) \approx -\frac{\Cov}{p_{e_1} p_{e_2}} c_s\delta$. That exact cancellation — together with the residual from Hankel 6-pair symmetrization and negative-covariance pairs — is **not written or proved** in Appendix E.

4. **(G4) Compressed constants in Lemmas E.3 & E.5, and an inaccurate proof sentence in Lemma E.2(1):**
   - In **Lemma E.2(1)** (line 241), the stated PSD inequality $C_{\text{simp}}(\xi) \succeq \frac{1}{2}P(\xi)$ is **true** (because $P(\xi) = \sum_j \sigma_j^{\text{base}} v_j v_j^\top$ is the principal submatrix obtained by deleting $d = 0$ from the full $\mathbb{Z}_{2n}$-circulant, so halving one nonnegative rank-1 summand preserves $\succeq \frac{1}{2}P(\xi)$). However, the proof sentence *"Every eigenvalue of $C_{\text{simp}}(\xi)$ equals either $1$ or $\frac{1}{2}$ times the corresponding eigenvalue of $P(\xi)$"* is inaccurate because $v_{\text{add}}$ is not an eigenvector of the compressed matrix $P(\xi)$ on $\{1, \dots, m\}$.
   - In **Lemmas E.3 and E.5** (lines 305, 320–325, 379–383), numerous numerical constants (`4.5`, `11`, `42`, `32`, `36`, `24`, `90`, `100`, `210`, `65`) are given as summary numbers without line-by-line derivations.

5. **(G5) Scope limits of the four C verification scripts in Section E.6:**
   - Re-compiling and running all four scripts (`verify_tight_CT_complete.c`, `verify_singer_2d_hankel_exact.c`, `verify_theorem15_8_refereed.c`, and `verify_cyclic_to_interval_bridge.c`) on 28 Nov 2026 exits cleanly with code `0` and reproduces every printed number in Tables 1 and 2 of `Erdos30_Section6_10_AppendixE.tex`.
   - **However, direct code inspection shows important scope limits:**
     - `verify_theorem15_8_refereed.c` **Part A** ($N = 34, 38$, $\dim = 596, 742$) tests a uniform Gaussian/Wick bulk at $E_2 \le 0.30$ ($\sum f = 3.657 < \sqrt{34}$) using un-normalized `ok2` indicators (no `1/p_e` division), with **no** cyclic `CUL` interior $B_I$, **no** renewal collar $B_C$, and **no** renewal density overshoot $w_b = e/2$. It validates the small-$N$ coupled Singer + Wick idea, **not** the full Theorem 6.11 construction.
     - `verify_theorem15_8_refereed.c` **Part B** only evaluates the closed-form algebraic formulas of Section E.5 in IEEE-754 double precision (not interval arithmetic); it checks the arithmetic of Table 2, not the validity of the inequalities feeding into it.
     - `verify_cyclic_to_interval_bridge.c` tests the earlier v1.0 parameters ($\gamma = 1.5\theta, c_s = 2.8$) rather than the Appendix E v1.2 parameters ($\gamma = 2\theta_{\text{eff}}, c_s = 6/\theta_N$).
     - `verify_tight_CT_complete.c` evaluates $n = 101, 201, 301$ where the proved bound on $\|E_\varepsilon\|_2$ is `1.17–3.28 > 1` (outside Lemma E.3's contractive regime, requiring `fmax(0.2, 1.0 - 1.05 * bnd_Eeps)` on line 322), and its upper bound on $\|R_{\text{rem}}\|_2/\delta^2$ is `2,000×–12,000×` larger than the measured value (`0.19–0.37` vs `542–4314`), so passing at $n \le 301$ does not tightly test the individual constants.

### 1.4 Verdict & Checklist for External Verification
**Verdict:** The review statement is **completely accurate**. Theorem 6.11 is an ambitious, promising *draft proof architecture*, **not** yet an independently verified theorem. Before it can be cited as settling the monograph's four-point open question, it requires:
1. Depositing all four C scripts (updated to match v1.2 parameters) into `Erdos30\` with SHA-256 hashes;
2. Writing out full, self-contained proofs of Proposition E.7, Theorem E.8, the exact Hankel-symmetrized $y(S)$ definition (including 3- to 6-way indicator cumulants), the `CondBulk` $E_4$ cancellation, and the line-by-line constants of Lemmas E.3 and E.5 (fixing Lemma E.2(1)'s wording);
3. Converting Part B's onset table ($N_0 = 10^{24}$) to outward-rounded interval arithmetic; and
4. Independent line-by-line review by a human mathematician or a separate AI/proof assistant (e.g., Lean 4).

---

## Claim 2 · Characteristic-2 Bose $q = 2^{12}$ Excess `19.87` vs. Singer `18.73` and Table 28b

> **Reviewed Statement:** *"A Bose class at $2^{12}$ gives excess `19.87`, which beats Singer's `18.73` (certified). That means Table 28b is wrong."*

### 2.1 Independent Exhaustive Verification (New Audit Runs, 28 Nov 2026)
To settle Claim 2 without relying on any prior output, we wrote and ran two completely independent C verifiers from scratch:
- `audit_bose_2_12_v211.c` (12 threads, `96.74s`): exhaustively scans all `138,240` multiplier classes at $q = 2^{12}$ ($n = 2^{24} - 1 = 16{,}777{,}215$) across **`d = 0..250`** (expanding `bose_char2_check.c`'s `d <= 8` window by `31×`).
- `audit_bose_e7_to_e11_v211.c`: exhaustively scans all classes for $e = 7, 8, 9, 10, 11$ ($q = 2^7\text{–}2^{11}$) across **`d = 0..100`**.

#### Algebraic & Structural Checks Verified at $q = 2^{12}$
- Primitive polynomial over $\mathbb{F}_2$: $F = \text{0x100001B}$ ($x^{24} + x^4 + x^3 + x + 1$, irreducible and primitive of exact order $n = 2^{24} - 1 = 16{,}777{,}215 = 3^2 \cdot 5 \cdot 7 \cdot 13 \cdot 17 \cdot 241$).
- Totient & orbit count: $\varphi(n) = 6{,}635{,}520$; since $-1 \notin \langle 2 \rangle \pmod n$ ($2^{12} \equiv +1 \pmod{4095}$ and $-1 \pmod{4097}$), every $\langle 2, -1 \rangle$-orbit on $(\mathbb{Z}/n\mathbb{Z})^\times$ has exact size $4e = 48$ (`0` non-48 orbits), giving exactly $\varphi(n)/48 = 138{,}240$ multiplier classes.
- Base set $B_1 = \{d \in \mathbb{Z}_n : \operatorname{Tr}_{\mathbb{F}_{2^{24}}/\mathbb{F}_{2^{12}}}(\alpha^d) = 1\}$:
  - $|B_1| = 4{,}096$, Frobenius invariance $2B_1 = B_1$ verified;
  - **Full modular Sidon check mod $n$:** **PASS** (note that `bose_char2_check.c` skipped the Sidon check for $e > 8$, outputting `sidon:-1`);
  - **Affine Bose equivalence:** directly verified that $\{d \in \mathbb{Z}_n : \alpha^d \in \alpha + \mathbb{F}_{2^{12}}\}$ equals $B_1 + 16{,}764{,}924 \pmod n$ (exact cyclic translate, identical gap multiset).

#### Exact $q = 2^{12}$ Best-Arc Witness & Direct $O(m^2)$ Interval Sidon Certification
Using the monograph's exact excess convention $(q - d) - \sqrt{n - G + 1}$ (where $G$ is the largest sum of $d + 1$ cyclically consecutive gaps and $N = n - G + 1$):

| Drop count $d$ | Best class $t^*$ (mod $n$, for $F = \text{0x100001B}$) | Marks $m = q - d$ | Largest $(d+1)$-gap $G$ | Interval $N = n - G + 1$ | Span $L = N - 1$ | Excess $m - \sqrt{N}$ | Beats Singer `18.73`? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0` (plain cut) | `356,231` | `4,096` | `106,368` ($25.969q$) | `16,670,848` | `16,670,847` | `13.005021` | No |
| `3` (best $d \le 8$) | `356,231` | `4,093` | `165,010` ($40.286q$) | `16,612,206` | `16,612,205` | `17.192595` | No |
| `11` | `1,350,227` | `4,085` | `246,852` ($60.267q$) | `16,530,364` | `16,530,363` | `19.244966` | **Yes (`+0.51`)** |
| **`12` (global opt.)** | **`1,350,227`** | **`4,084`** | **`260,059` ($63.491q$)** | **`16,517,157`** | **`16,517,156`** | **`19.869466` (`19.87`)** | **Yes (`+1.14`)** |
| `13` | `1,350,227` | `4,083` | `261,748` ($63.903q$) | `16,515,468` | `16,515,467` | `19.077265` | **Yes (`+0.35`)** |
| `14` | `1,350,227` | `4,082` | `272,773` ($66.595q$) | `16,504,443` | `16,504,442` | `19.433939` | **Yes (`+0.70`)** |
| `15` | `1,350,227` | `4,081` | `274,383` ($66.988q$) | `16,502,833` | `16,502,832` | `18.632094` | No |
| `22` (best $d \in [20, 39]$) | `293,857` | `4,074` | `317,563` ($77.530q$) | `16,459,653` | `16,459,652` | `16.950210` | No |

- **Direct $O(m^2)$ interval Sidon check of the `d = 12` winner (`t* = 1,350,227`):** Shifting the complementary arc of `4,084` marks to start at `0` yields a strictly increasing integer sequence in `[0, 16,517,156]` whose $\binom{4084}{2} = 8{,}337{,}486$ pairwise differences are **100% distinct** (`mono=PASS`, `interval_Sidon=PASS`), with exact excess `4084 - sqrt(16517157) = 19.869466` (or `19.869589` against $\sqrt{L}$).
- **Monotone tail decay beyond $d = 22$:** Decade maxima fall strictly: `10.59` ($d=40$), `3.96` ($d=60$), `-5.11` ($d=80$), `-13.61` ($d=100$), ..., `-74.22` ($d=240$), confirming `19.8695` at `d = 12` is the true global maximum across all multiplier classes and drop counts.

### 2.2 Complete Audited Table 28b ($q = 2^7\text{–}2^{12}$): `d <= 8` vs. `any d`

| $q$ | Bose classes $\varphi(n)/(4e)$ | Bose, plain cut ($d=0$) | Bose, best arc $d \le 8$ ($d$) [Table 28b] | **Bose, best arc `any d` ($d$) [Audited]** | Singer, best arc `any d` ($d$) [Monograph Tables 4 & 28b] | Leader (`any d`) |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $2^7$ | `378` | `5.65` | `5.74 (1)` | **`5.74 (1)`** | `6.75 (2)` | Singer (`+1.01`) |
| $2^8$ | `1,024` | `7.82` | `8.04 (1)` | **`8.04 (1)`** | `8.03 (2)` | **Bose (`+0.01`)** |
| $2^9$ | `3,888` | `8.94` | `9.50 (4)` | **`9.50 (4)`** | `10.32 (0)` | Singer (`+0.82`) |
| $2^{10}$ | `12,000` | `10.25` | `12.36 (3)` | **`12.36 (3)`** | `12.14 (2)` | **Bose (`+0.22`)** |
| $2^{11}$ | `60,016` | `13.72` | `15.04 (2)` | **`15.04 (2)`** | `16.70 (3)` | Singer (`+1.66`) |
| **$2^{12}$** | **`138,240`** | **`13.01`** | `17.19 (3)` *(truncated!)* | **`19.87 (12)`** (`19.8695`) | `18.73 (6)` | **Bose (`+1.14`)** |

### 2.3 Exact Diagnosis of What Is Wrong in Table 28b & Historical Disambiguation
1. **Why the monograph missed `19.87`:** In `Erdos30\bose_char2_check.c` (line 41), the loop hardcodes `for (int d = 0; d < 9 && (u64)d < q - 1; d++)`. That `d <= 8` cutoff happened to capture the global optimum for $q = 2^7\text{–}2^{11}$, **but silently missed the peak at $d = 11\text{–}14$ for $q = 2^{12}$**.
2. **Exact status of Table 28b vs. its prose (11/27 Monograph, `A Data Science Analysis of Erdős Problem 30.docx`):**
   - **Literally**, Table 28b's cell `17.19 (3)` is numerically correct *only* for its narrow column header `Bose, best arc d <= 8 (d)`.
   - **Substantively**, Table 28b is **misleading / incomplete** because (unlike Table 4 for Singer, which reports both `d <= 8` and `any d` alongside Rokicki–Dogon) Table 28b omits `any d`, and **the monograph's two prose summaries draw a factually FALSE conclusion from that truncated column**:
     - **Change Log (P171) & Part VIII (P2748):** *"Bose leads Singer only at $2^8$ and $2^{10}$, by $0.01$ and $0.22$, and trails by $1.7$ and $1.5$ at $2^{11}$ and $2^{12}$. That fits Table 28a, where Bose records lead only from $2^{16}$."*
     - **Correction:** When compared on equal `any d` footing, **Bose beats Singer at $2^8$ (`+0.01`), $2^{10}$ (`+0.22`), AND $2^{12}$ (`+1.14`: `19.87` at $d = 12$ vs. Singer's certified `18.73` at $d = 6$)**. Thus Bose records lead well before $2^{16}$.
3. **Disambiguating two different `19.8x` numbers in the repository history (critical for transparency):**
   - **8 Nov 2026 (Invalid draft — properly rejected):** `Google_Antigravity_Argon_4_Replacement_Sections.md` (line 99) contained an **erroneous** Table 28b row for $q = 2^{12}$ claiming a plain-cut ($d=0$) gap `G_max = 162,456`, multiplier `t* = 1,619`, and excess `+19.880` (alongside incorrect totients for $e = 7, 9, 10, 11$). Claude rightly rejected that table on 8 Nov (`Erdos30_Claude_chat_history.md`, line 233) and wrote `bose_char2_check.c` (capped at `d <= 8`).
   - **Later update (Genuine, certified witness):** `Erdos30_FourPoint_Living_Document.md` (§4.1, line 435) ran `check_bose_2_12_d25.c` using `bose_char2_check.c`'s exact corrected $B_1$ out to `d = 25`, reproducing `d <= 8 = 17.1926` identically and finding the **genuine** `19.8695` (`19.87`) at `d = 12`, `t* = 1,350,227` — now independently confirmed and interval-Sidon-verified here. (However, `check_bose_2_12_d25.c` was never copied into `Erdos30\`, so the monograph team had no standalone script to re-verify it.)

---

## Claim 3 · Proof That "No 21-Mark Ruler Exists at $N = 420$"

> **Reviewed Statement:** *"It claims a proof that no 21-mark ruler exists at $N = 420$."*

### 3.1 First Clarification: Unrestricted vs. Fejér-Ban Golomb Rulers
- **Unrestricted Golomb rulers on $[0, 420)$:** A 21-mark unrestricted Golomb ruler trivially exists: the optimal 21-mark Golomb ruler has length $G(21) = 333 < 420$, and in fact $G(23) = 372 < 420 < 425 = G(24)$, so $h(420) = 23$.
- **Fejér-ban Sidon sets on $[0, 420)$:** The companion documents (`Erdos30_FourPoint_Living_Document.md` §4.3, lines 613 & 624; `Erdos30_TrackA_BulkDesign_Companion.tex` line 630) specifically claim an exhaustive UNSAT proof for **Fejér-ban** rulers avoiding the 11 forbidden differences
  $$F_{\text{Fej}}(420) = \{1, 2, 3, 4, 5, 6, 8, 9, 11, 13, 17\},$$
  claiming $h_{F_{\text{Fej}}}(420) \le 20$.
- **Forbidden-set formula match:** Checking `build_fejer_F(420)` in `prove_fejer_v27_avx_mt.c` (lines 69–83) yields $\{1, 2, 3, 4, 5, 6, 8, 9, 11, 13, 17\}$, which matches the monograph's `Fejér_searches_420_480_README.md`, `sandbox_420.txt`, `settle_fejer2.py` (`F420`), and `witness480/run_witness.py` **byte-for-byte**, with the exact same gap bound $B = 21$ ($K = 20$ consecutive gaps) and exact same **4 gap sets** of lengths `417, 418, 419, 419`.

### 3.2 CRITICAL SOUNDNESS BUG DISCOVERED IN `prove_fejer_v27_avx_mt.c` (and `v28`–`v210`)
A line-by-line code audit of the actual solver that produced the `N = 420` UNSAT claim (`scratch\prove_fejer_v27_avx_mt.c`) uncovered a **genuine soundness bug that silently drops valid rulers (false negatives)**.

#### Exact Location and Mechanism of the Bug (`prove_fejer_v27_avx_mt.c`, lines 311–314, 322, 344–359)
```c
    // Lines 311-314:
    } else if (!(valid_ends & (valid_ends - 1))) {
        pinned_end = __builtin_ctz(valid_ends);
        final_fixed_by_deg1 = 1;
    }
    // Line 322:
    if (pinned_end >= 0) { ... cands &= ~(1U << pinned_end); ... }
    // Lines 344-348 (BUG: pinned_end is NOT removed from d2m!):
        uint32_t d2m = deg2_mask & ~cands;
        while (d2m) {
            int u = __builtin_ctz(d2m); d2m &= d2m - 1;
            if (u < first_idx || final_fixed_by_deg1) {
                /* forces BOTH neighbors v, w of u into a consecutive 3-sum g[v]+g[u]+g[w] */
```
- **Why this is unsound:** When `valid_ends` (remaining gaps with index `> first_idx`) shrinks to a single gap `{e}`, lines 311–313 set `pinned_end = e` and `final_fixed_by_deg1 = 1`, and line 322 clears `e` from `cands`.
- If that unique final gap `e` happens to have **degree 2** in the remaining adjacency graph (`e` $\in$ `deg2_mask`), then `d2m = deg2_mask & ~cands` **still contains `e`** (the guard `if (pinned_end >= 0) d2m &= ~(1U << pinned_end);` was omitted here, even though it had been included in the separate benchmark file `prove_fejer_v27_N420_mt.c` line 326!).
- Because `final_fixed_by_deg1 == 1`, lines 348–357 **wrongly treat the final endpoint `u = e` as an interior vertex** of the Hamiltonian path and prune the branch whenever `g[v] + g[e] + g[w]` (or an adjacent 4-sum) collides with `used` or `>= rem_sum` — **even though the final gap `e` uses only ONE of its two neighbors in the ruler!**

#### Direct Empirical Proof of False Negatives Against Zero-Pruning Brute Force
We verified the bug directly (`test_fejer_v27_bug_v211.c` and zero-pruning brute-force counter `test_fejer_brute_vs_v25_patched_v211.c`) by counting **all** valid Fejér-ban rulers (up to reversal, `first_gap < last_gap`) on smaller lengths for the exact $F_{420}$ and $F_{380}$ bans:

| Test Instance (Gap Set) | Pure Brute-Force Exact Ruler Count | **Patched** `v27_avx` (`d2m &= ~(1U << pinned_end)`) | **Buggy** `v27_avx` (as run for `N = 420`, `447`) | **Valid Rulers Falsely Dropped** | Illegal Prunes |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `F420`, $K = 10$, $L = 152$ | **`7,728`** | **`7,728`** (exact!) | `7,607` | **`121` (`1.57%`)** | `335` |
| `F420`, $K = 11$, $L = 174$ | **`7,486`** | **`7,486`** (exact!) | `7,406` | **`80` (`1.07%`)** | `623` |
| `F420`, $K = 12$, $L = 197$ | — | `6,963` | `6,874` | **`89` (`1.28%`)** | `1,913` |
| `F420`, $K = 13$, $L = 221$ | — | `4,674` | `4,622` | **`52` (`1.11%`)** | `6,694` |
| `F380`, $K = 13$, $L = 208$ | — | `862` | `856` | **`6` (`0.70%`)** | `2,156` |

- **Why existing sanity tests missed it:** `prove_fejer_v27_avx_mt.c` tested `N = 234` and `N = 274` only for *existence* (stopping at the first ruler found). Because those instances possess many valid rulers, dropping `~1%` of them still returned `FOUND`, masking the soundness defect completely!

### 3.3 Exact Blast Radius Across All Claimed Fejér-Ban Results

| Target $N$ | Solver Actually Run | Contains `pinned_end`/`d2m` Bug? | Current Audit Status |
| :---: | :--- | :---: | :--- |
| `N = 341, 368` | `prove_fejer_v24_mt.c` | **No** (`final_fixed_by_deg1` only from deg-1) | Clean of this bug (should still be archived in `Erdos30\` & solution-count checked) |
| `N = 398` | `prove_fejer_v25_uni_mt.c` | **No** (`final_fixed_by_deg1` only from deg-1) | Clean of this bug (same note) |
| **`N = 418`** (= Gap Set 1 of `420`, $L = 417$) | `prove_fejer_v25_uni_mt.c` | **No** | Clean of this bug (`h_F(418) <= 20` unaffected by `v27_avx` bug) |
| **`N = 420` (Gap Sets 2, 3, 4: $L = 418, 419a, 419b$)** | **`prove_fejer_v27_avx_mt.c`** | **YES (CONFIRMED)** | **RETRACTED AS PROOF** — $h_{F_{\text{Fej}}}(420) \le 20$ and $h_{F_{\text{Fej}}}(419) \le 20$ are **NOT PROVED** |
| **`N = 447` ($K = 21$)** | **`prove_fejer_v29_N447_full_mt.c`** | **YES (CONFIRMED)** | **RETRACTED AS PROOF** — $h_{F_{\text{Fej}}}(447) \le 21$ is **NOT PROVED** |
| `N = 480` ($K = 22$ benchmark) | `bench_fejer_v210_N480_mt.c` | **YES (CONFIRMED)** | Benchmark invalid as exact solver — **however, `h_F(480) <= 22` was ALREADY independently settled on 10 Nov 2026 by the monograph's `settle_fejer2.py` (`results_480.jsonl`, all `9,240` jobs NONE/SKIP)!** |

### 3.4 Additional Cross-Sync & Reproducibility Findings for Claim 3
1. **Independent laptop witness search (`Erdos30\witness480\`):** Since `27 Nov 2026`, `witness480\run_witness.py` (`rdfs.exe`) has completed 24+ two-hour randomized-restart slices (`~48+` worker-hours in `witness_seeds.jsonl`) searching for a 21-mark Fejér-ban ruler of length $\le 419$ for `F420` (and 37+ slices searching for a 22-mark ruler of length $\le 479$ for `F480`), with **`0` witnesses found** so far. Thus $h_{F_{\text{Fej}}}(420) = 20$ remains empirically plausible, but unproved.
2. **Missing sources in `Erdos30\`:** As with Claim 1, none of the `prove_fejer_*.c` source files or execution logs was copied into `Erdos30\`, preventing independent inspection by the monograph team.
3. **Two cross-sync omissions in `Erdos30_FourPoint_Living_Document.md`:**
   - **Line 624** listed the best known Fejér-ban lower bound at $N = 420$ as `19 (415)`, overlooking the verified **20-mark ruler of length 419** already documented in `Fejér_searches_420_480_README.md` (line 14):  
     `0 7 19 29 49 82 119 146 160 191 217 249 267 283 311 335 350 371 396 419`.
   - **Line 615 & Roadmap** proposed proving $h_{F_{\text{Fej}}}(480) \le 22$ as a new $K = 22$ record, overlooking that `Erdos30\results_480.jsonl` (`9,240` lines, `10 Nov 2026`) and `Erdos30_Claude_chat_history.md` (line 273) had **already settled $h_{F_{\text{Fej}}}(480) \le 22$**.

---

## Consolidated Remediation Plan

| Priority | Target | Exact Action Required |
| :---: | :--- | :--- |
| **P0** | **Claim 3 (`N = 420`, `N = 447`)** | Immediately mark the `N = 420` (Gap Sets 2–4) and `N = 447` UNSAT claims as **retracted / uncertified** in `Erdos30_FourPoint_Living_Document.md` and `Erdos30_TrackA_BulkDesign_Companion.tex`. Add `if (pinned_end >= 0) d2m &= ~(1U << pinned_end);`, add mandatory **full-solution-count** regression tests (`7,728` at $K=10$, `7,486` at $K=11$ against brute force), and re-run `N = 420` (Gap Sets 2–4, ~1 hr on 12T) and `N = 447` (~30 min on 12T) — or settle `N = 420` independently via `settle_fejer2.py 420` (`gapperm.c`) and archive the `.jsonl` log in `Erdos30\`. Also update the `N = 420` lower bound to `20 (419)` and note `results_480.jsonl` already settled $h_{F_{\text{Fej}}}(480) \le 22$. |
| **P1** | **Claim 2 (Monograph Table 28b)** | Update `A Data Science Analysis of Erdős Problem 30.docx` Table 28b to add a **`Bose, best arc any d (d)`** column showing **`19.87 (12)`** at $q = 2^{12}$ (leaving $2^7\text{–}2^{11}$ unchanged), correct the false prose at P171 and P2748 (*"Bose leads Singer at $2^8, 2^{10}$, and $2^{12}$ (+1.14), beating Singer's certified `18.73`"*), and copy a standalone `bose_char2_check.c` update (extending `d` past `8`, plus full Sidon verification) into `Erdos30\`. |
| **P2** | **Claim 1 (Theorem 6.11)** | Do **not** merge `Erdos30_Section6_10_AppendixE.tex` into the monograph as proved until: (1) all four Section E.6 C scripts are deposited in `Erdos30\` (and updated to match v1.2 parameters); (2) Gaps G1–G5 above are written out completely (explicit symmetrized $y(S)$, full proofs of Prop. E.7 & Thm. E.8, `CondBulk` $E_4$ cancellation, line-by-line Lemmas E.3/E.5 constants, interval-arithmetic Part B); and (3) an independent external referee or formal proof assistant verifies the complete proof. |

---

## Audit Artifacts & Verification Scripts Referenced
- **Monograph & Workspace Sources Inspected:**
  - `A Data Science Analysis of Erdős Problem 30.docx` (`27 Nov 2026`, P171, P498–P525 [Table 4], P2745–P2791 [Prop. 8.2 & Table 28b])
  - `Erdos30_Section6_10_AppendixE.tex` (`22 Nov 2026`, lines 1–558)
  - `Erdos30_FourPoint_Living_Document.md` (`27 Nov 2026`, §§2–4)
  - `Erdos30_TrackA_BulkDesign_Companion.tex` (`27 Nov 2026`, lines 1–100, 595–645)
  - `Google_Antigravity_Argon_4_Replacement_Sections.md` (`8 Nov 2026`, lines 60–120)
  - `Erdos30_Claude_chat_history.md` (lines 215–310, 520–635)
  - `bose_char2_check.c`, `out_bose_char2_check.txt`, `bose_ruzsa_enum.py`
  - `bitforbid2.c`, `fejer_fixed.c`, `settle_fejer2.py`, `Fejér_searches_420_480_README.md`, `sandbox_420.txt`, `sandbox_480.txt`, `results_480.jsonl`
  - `witness480/run_witness.py`, `witness480/rdfs.c`, `witness480/witness_seeds.jsonl`
  - `step27_four_point/README_step27_four_point.md`, `step27_four_point/DOC_EDITS_step27.md`, `thm68_deposit/README_low_theta_27nov.md`, `genuine_whole_zone/README_genuine_whole_zone.md`
- **New Independent Audit Scripts Run (28 Nov 2026, stored in local scratch directory):**
  - `audit_bose_2_12_v211.c` (12-thread exhaustive $q = 2^{12}$ scan, `d = 0..250`, full modular & interval Sidon verification)
  - `audit_bose_e7_to_e11_v211.c` (exhaustive $q = 2^7\text{–}2^{11}$ scan, `d = 0..100`)
  - `test_fejer_v27_bug_v211.c` (exact ruler-count comparison of unpatched vs. patched `prove_fejer_v27_avx_mt.c`)
  - `test_fejer_brute_vs_v25_patched_v211.c` (zero-pruning brute-force exact ruler count on `F420` $K = 10, 11$)
  - Re-compilation & execution of all four Appendix E.6 scripts (`verify_tight_CT_complete.c`, `verify_singer_2d_hankel_exact.c`, `verify_theorem15_8_refereed.c`, `verify_cyclic_to_interval_bridge.c`)


---

## 6. Completed Remediation Log (28 November 2026)

All three Recommended Next Actions (**P0, P1, P2**) — plus the `.docx` export of `Erdos30_FourPoint_Living_Document.md` — have been executed and verified:

### P0 (Claim 3 — `N = 420` & `N = 447` Fejér-Ban Retraction & Patched Re-Run)
- **Retractions applied:** Marked the unpatched `v27_avx` / `v29` / `v210` UNSAT claims at `N = 420` (Gap Sets 2–4) and `N = 447` (and the `v210` `N = 480` benchmark) as **RETRACTED / UNCERTIFIED** in both [Erdos30_FourPoint_Living_Document.md](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_FourPoint_Living_Document.md) (bumped to `v2.10a`) and [Erdos30_TrackA_BulkDesign_Companion.tex](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_TrackA_BulkDesign_Companion.tex).
- **Cross-sync fixes applied:** Updated `N = 420`'s verified constructive lower bound to **`20` marks (`len = 419`)** (`Fejér_searches_420_480_README.md`, 10 Nov 2026) and documented that `results_480.jsonl` (10 Nov 2026, independent codebase) already settled $h_{F_{\text{Fej}}}(480) \le 22$.
- **Patched prover deposited & verified against brute force:** Deposited [prove_fejer_patched_mt.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/prove_fejer_patched_mt.c) (`if (pinned_end >= 0) d2m &= ~(1U << pinned_end);`), passing all built-in zero-pruning brute-force exact ruler-count regressions (`F420 K=10 L=152: 7728 == 7728`, `F420 K=11 L=174: 7486 == 7486`, `F380 K=10 L=142: 2626 == 2626`) plus `N = 234, 274 FOUND` and `N = 296 (154.52M), 323 (414.78M) UNSAT`.
- **Full patched re-run (`N = 420` all 4/4 gap sets + `N = 447`) — 100% COMPLETE!** Logged to [out_prove_fejer_patched_420_447.txt](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/out_prove_fejer_patched_420_447.txt):
  - **`N = 420` (ALL 4/4 gap sets UNSAT — `69,531,965,187` nodes, `3,769.53s` 12T):**
    - Gap Set 1/4 (`L = 417`, `top3 = 29,30,31`): **UNSAT** (`17,327,631,161` nodes, `1,003.09s`, `17.27M/s`)
    - Gap Set 2/4 (`L = 418`, `top3 = 29,30,32`): **UNSAT** (`16,759,466,256` nodes, `1,000.90s`, `16.74M/s`)
    - Gap Set 3/4 (`L = 419`, `top3 = 29,30,33`): **UNSAT** (`17,015,353,062` nodes, `895.13s`, `19.01M/s`)
    - Gap Set 4/4 (`L = 419`, `top3 = 29,31,32`): **UNSAT** (`18,429,514,708` nodes, `858.44s`, `21.47M/s`)
    - **Certified result:** **$h_{F_{\text{Fej}}}(420) \le 20$** (and **$h_{F_{\text{Fej}}}(420) = 20$ EXACT** combined with the verified 20-mark `len = 419` ruler in `Fejér_searches_420_480_README.md`, plus $h_{F_{\text{Fej}}}(419) \le 20$!).
  - **`N = 447` (`1/1` gap set UNSAT — `37,869,448,978` nodes, `2,088.23s` 12T):**
    - Self-proved `G_F(2..15) = 7 16 27 40 55 71 89 108 128 149 171 194 218 243` (`28.23s`).
    - Gap Set 1/1 (`L = 446`, `top3 = 30,31,32`): **UNSAT** across ALL `5,470 / 5,470` tasks (`37,869,448,978` nodes, `2,060.00s`, `18.38M/s`).
    - **Certified result:** **$h_{F_{\text{Fej}}}(447) \le 21 = \lfloor\sqrt{447}\rfloor$**.
  - Both [Erdos30_FourPoint_Living_Document.md](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_FourPoint_Living_Document.md) (`v2.10b`), [Erdos30_FourPoint_Living_Document.docx](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_FourPoint_Living_Document.docx), and [Erdos30_TrackA_BulkDesign_Companion.tex](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_TrackA_BulkDesign_Companion.tex) have been updated to reflect the completed patched re-certifications while preserving the retraction audit trail of the unpatched `v27_avx`/`v29` runs.

### P1 (Claim 2 — Monograph Table 28b & Bose `2^12` Excess `19.87`)
- **Standalone verifier deposited & run:** [bose_char2_anyd_verify.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/bose_char2_anyd_verify.c) + verified log [out_bose_char2_anyd_verify.txt](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/out_bose_char2_anyd_verify.txt): confirms full modular Sidon for all $e = 7..12$, reproduces $d \le 8$ identically, confirms $2^7\text{–}2^{11}$ unchanged for any $d$, and directly verifies interval Sidon (`intSidon=PASS`) for `q = 2^12` class `t* = 1,350,227` (`F = 0x100001B`) at **`d = 12`** attaining excess **`19.8695` (`19.87`)** (`4,084` marks, $G = 260{,}059$, $N = 16{,}517{,}157$; plus `d = 11, 13, 14` all $> 18.73$).
- **Monograph `.docx` updated & XML-validated:** [A Data Science Analysis of Erdős Problem 30.docx](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/A%20Data%20Science%20Analysis%20of%20Erd%C5%91s%20Problem%2030.docx) updated cleanly (pre-edit backup preserved in `scratch\A Data Science Analysis of Erdős Problem 30.docx.bak_20261128`):
  - Added 7th column **`Bose, best arc any d (d)`** (`5.74 (1)`, `8.04 (1)`, `9.50 (4)`, `12.36 (3)`, `15.04 (2)`, **`19.87 (12)`**) to **Table 28b** (widths rebalanced to exact `9359` dxa) and updated the Singer header to `Singer, best arc any d (d)`.
  - Corrected **P2748** (Part VIII prose), **P2791** (Table 28b caption), **P171** (8 Nov Change Log row annotated + new `28 Nov 2026` row inserted at top of Change Log), and **Appendix A Row 8**.

### P2 (Claim 1 — Theorem 6.11 & Appendix E Gaps G1–G5 + Script Deposit)
- **All 5 verification scripts deposited & verified in `Erdos30\`:**
  - [verify_singer_2d_hankel_exact.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/verify_singer_2d_hankel_exact.c) (`7/7` primes $q = 5..29$ PASS)
  - [verify_tight_CT_complete.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/verify_tight_CT_complete.c) (v1.3 zero-clamp audit + $\int_{-2}^2 \kappa^3 = 1979/7560$ to `2.16e-15`, ALL PASS)
  - [verify_cyclic_to_interval_bridge.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/verify_cyclic_to_interval_bridge.c) (v1.3 canonical $\gamma = 2\theta_{\text{eff}}$ on $B_I$ + renewal $B_C$, ALL PASS)
  - [verify_theorem15_8_refereed.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/verify_theorem15_8_refereed.c) (Part A1 homogeneous + **NEW Part A2 literal 3-zone $A \sqcup B_C \sqcup B_I$ + $1/p_e$ `CondBulk` + 3-pairing Hankel $y_4$** at $N = 36, 40$, $\dim = 667, 821$: `M2 = +0.03716, +0.03430`, `SA = 0.0`, `comp = 0` fails, ALL PASS)
  - [verify_theorem611_mpfr_onset.c](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/verify_theorem611_mpfr_onset.c) (**NEW 128-bit outward-rounded GNU MPFR interval certifier**: `700/700` continuous sub-boxes covering $M/(\theta_N H_{\text{est}}) \in [0.50, 0.725]$ across $N = 10^{24}..10^{72}$, $\rho_{\text{MASTER}}^{\text{hi}} = 0.8898 \to 0.0785 < 1$, ALL PASS)
  - Accompanied by [out_thm611_verification.txt](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/out_thm611_verification.txt), [README_thm611_verification.md](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/README_thm611_verification.md), and [SHA256SUMS_thm611.txt](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/SHA256SUMS_thm611.txt).
- **Appendix E v1.3 (`Gaps G1–G5` filled):** Updated [Erdos30_Section6_10_AppendixE.tex](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_Section6_10_AppendixE.tex) (`nonAscii=0`, `beginProof=9, endProof=9`, `beginEnv=82, endEnv=82`) with the explicit 3-pairing Hankel-symmetric $y(S)$ definition (zero higher cumulants), complete `\begin{proof}` blocks for Proposition E.7 and Theorem E.8, exact `CondBulk` $E_4$ $\Theta(p_N^3)$ cancellation + $+4\theta_{\text{eff}}\delta$ cyclic `CUL` shift, fixed Lemma E.2(1) principal-submatrix PSD proof, expanded line-by-line Lemmas E.3/E.5 bounds, and MPFR-128 Table 2 — **while retaining the explicit caveat that independent external peer review / Lean formalization is still required before treating Theorem 6.11 as settled in the main monograph.**

### Living Document `.docx` Export
- Exported the updated `v2.10a` living document to [Erdos30_FourPoint_Living_Document.docx](file:///c:/Users/johna/Dropbox/Programming/Science/Erdos30/Erdos30_FourPoint_Living_Document.docx) (`206,507` bytes; `34` headings, `14` formatted repeating-header tables, `33` centered display equations, Unicode + superscript/subscript Cambria Math, XML-validated).
