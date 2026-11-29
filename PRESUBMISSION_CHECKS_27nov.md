# arXiv pre-submission checks: "The limit of vector-valued smoothing for Sidon sets is 2√2/3"

Checked 27 November 2026 against the laptop copy `limit_vector_smoothing.tex` (16 Nov, 147,196 bytes).
Nothing was changed on the laptop. Proposed fixes are in this folder as a separate copy.

## Passes

| Check | Result |
|---|---|
| Build | pdflatex (TeX Live 2023, the version arXiv runs) compiles cleanly in 3 passes: no errors, no undefined references or citations, no overfull boxes, 2 harmless underfull boxes in the bibliography. 38 pages. The text is identical to the 16 Nov PDF. |
| Source package | Only `amsart` plus standard packages; inline bibliography (no .bib/.bbl needed); 3 figure PDFs (v1.4, all fonts embedded). A zip of tex + figures rebuilds from scratch. |
| Cross-references | Every `\cite` has a `\bibitem` and every `\bibitem` is cited; no duplicate or missing labels. |
| Not already on arXiv | arXiv search for "Akwei" finds no copy of this paper. |
| Abstract length | 1,512 characters in the tex (arXiv limit 1,920). |
| Hou–Zhao [HZ] | arXiv:2607.01169 is still at v3 (4 Sep 2026), as cited; γ₀ = 0.94349… < 0.9435 matches Table 1. |
| Carter–O'Bryant–Tao [COT] | Still v1 only (26 Oct). "0.94304 for k ≥ 483" matches their 1.88607 k^{3/2} bound. Remark 4.7's "Conjecture 5.3" exists in v1 (2√(αβ) ≳ 1.886), checked against Tao_Sidon_Sets.pdf. |
| Chen [Chen] | v3 (10 Oct, Zenodo 23273526, still the latest version) states N ≥ 4,600,000, as in Table 1 and Related work. |
| MathIS figure γ = 0.942809069680 (item 3 of the submission sheet) | Confirmed in writing: the Zenodo record of MathIS v1.5.0 (23600836) states an exact symmetric witness with 2048 kernels at M = 4096, L = 30 proving √(ab) < 0.942809069680, and the joint WT paper v05 says the same. This is Williams's own report, not a replay by us (*certified by her, not re-checked by us*). |
| Varlamov PR #335 | Exists, "5a: independent certificate for the 0.9428095 bound", merged 22 Nov. |
| Canli replay | `arhancanli/quantavane-replays/c5a` exists. |
| AI disclosure, licence | Acknowledgements disclose AI assistance (Claude). CC BY 4.0 matches the Zenodo deposits. |

## Needs fixing (applied in the proposed copy)

1. **[AW-WT] is still "in preparation".** It was published 17 Nov as v05, doi:10.5281/zenodo.24326518.
2. **Ref [4] title is wrong.** Zenodo 24138215 is titled "Symmetric certificates for the Sidon set bound h(N) ≤ N^(1/2) + 0.9428095·N^(1/4) + O(1) (Erdős problem 30)", not "Certificates for …".
3. **Ref [5] title differs.** Zenodo 24163953 is "Two-kernel smoothing certificates for Sidon sets, re: Carter–O'Bryant–Tao WT." (the paper drops the "re:" part). Either form is defensible; the copy uses the exact title.
4. **The single-kernel gap is 10⁻¹³ in the published WT paper,** while §6.4 says 10⁻¹⁴. The 10⁻¹⁴ statement is still true (weaker); the copy uses 10⁻¹³ to match the source. *Constant change: your call.*
5. **The MathIS remark** now names the v1.5.0 certificate (2048 kernels, m = 4096, L = 30).
6. **Table 1 omits the best known certificate.** Williams's 0.942809069680 is below this paper's 0.9428095. The copy adds a row "Williams [MathIS23], symmetric certificate, m = 4096 · 0.94280907 · 2026". Optional, but a reader comparing records will notice.
7. **The LM-ruler remark** (planned) is added as a new paragraph "The same constant elsewhere" in §8, citing Gupta–O'Bryant (arXiv:2605.14229), Williams's two LM papers (asymptotic v2 doi:10.5281/zenodo.24363243; exact doi:10.5281/zenodo.24362078), and Gupta–van Doorn. **Two things to check:** (a) Gupta–van Doorn has no public paper (arXiv search finds nothing), so it is cited as "personal communication, November 2026", and you heard it through Ariel, so ask Ariel or Gupta whether they are happy with that; (b) the sentence that the optimal rulers' gap counts "grow linearly" comes from the project notes on Ariel's (r − 1) profile, and I have not re-checked it against her paper.
8. **Varlamov reference** now says the PR was merged on 22 Nov.
9. **Date line** now reads "This version 27 November 2026". Change it to the day you submit.

## Not fixed in the copy, for you to decide

- **Endorsement.** You have no arXiv papers, so math.CO will almost certainly ask for an endorser. This is the main practical blocker; only you can arrange it.
- **Form abstract ≠ tex abstract.** `ARXIV_SUBMISSION.md` drops the sentence "Arguments of this type therefore cannot move the constant below 2√2/3, nor the exponent 1/4 in Erdős Problem 30" and rewords the last sentence. Pick one. If you use the tex version in the form, replace `\dd x` by `dx` and keep `\rho(x)=2x`.
- **"Carter, Georgiev, Gómez-Serrano, Hunter, O'Bryant, Tao, Wagner (announced), 0.97633"** in Table 1 has no citation. The AlphaEvolve paper (arXiv:2511.02864) has a different author list (Georgiev, Gómez-Serrano, Tao, Wagner) and is dated 2025, not 2026. Give a source for the announcement or drop the row.
- **Chen title.** The paper uses the PDF's long title; the Zenodo record's title is the short "An explicit second-order bound for Sidon sets". Fine either way.
- **Williams-pair date.** The PDF is dated 23 Oct; the Zenodo record (23607543) is dated 24 Oct and titled "MathIS Sidon Frontier: Pair-Moment Proof Preprint and Exact Certificates". Fine either way.
- **Figures** use Type 3 fonts (matplotlib default). arXiv accepts them; if you want to avoid them later, set `matplotlib.rcParams['pdf.fonttype'] = 42` in `figs.py`.
- **Your e-mail address** is printed in the author block and will be public on arXiv.
- **Comments field.** Still "38 pages, 3 figures", which is right for the proposed copy.
- **Missing upload zip.** `ARXIV_SUBMISSION.md` says to upload `limit_arxiv_source.zip`, but no such file is in the laptop folder. `limit_arxiv_source_PROPOSED.zip` here is built from the proposed copy and rebuilds cleanly.

## Files in this folder

- `limit_vector_smoothing_16nov.tex`: the laptop original, unchanged
- `limit_vector_smoothing.tex`: the proposed copy (SHA-256 d9583366eefe535fed85a53c46daf925d74c69a1976d1e5ea240f353d5670a1d)
- `proposed_fixes.diff`: unified diff between the two
- `limit_vector_smoothing_proposed.pdf`: the build of the proposed copy
- `limit_arxiv_source_PROPOSED.zip`: tex + 3 figures, ready to upload once approved (SHA-256 be1b57a24f3697e38762730c09aefd79612806f8a094627bc2dffc967295160f)
- `fig1_weight.pdf`, `fig2_profiles.pdf`, `fig3_scans.pdf`: unchanged from the laptop
