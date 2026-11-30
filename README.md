# Erdos30
The Erdos Problem 30 research program of John Akwei, Senior Data Scientist

## Executive Summary & Selection Criteria  
Across September–November 2026, the Erdős Problem 30 research programme investigated the classic conjecture h(N) = √N + Oε(Nε) from every major analytical, computational, and formal angle—moving from classical algebraic constructions (Singer, Bose, Ruzsa) to proving the exact fixed-kernel smoothing ceiling γ* = (2√2)/3 ≈ 0.94280904, establishing moment-hierarchy barriers through two, three, and four points (ĥ2, ĥ2+, ĥ3, ĥ4), reproducing a Characteristic-2 Bose interval value (19.87 at q = 2¹²) that equals the Rokicki–Dogon affine record and beats Singer at that size, auditing cyclic Bose rigidity across 15.195 billion perturbations, finding and retracting a soundness bug in the Fejér-ban UNSAT runs at N = 420 and 447; a patched rerun is pending independent replication, submitting three new OEIS sequences, and constructing a Lean 4 formalization blueprint.  

#### Online Publications  
1) An effective four-unit bracket for noncyclic Sidon pair relaxations (with Ariel Williams): https://zenodo.org/records/24015162
2) Certificates for V6 Theorem 5.4 (h(N) ≤ √N + 0.9428095·N^(1/4) + O(1)): https://doi.org/10.5281/zenodo.24138215
3) Two-kernel smoothing certificates for Sidon sets, re: Carter–O'Bryant–Tao WT: https://zenodo.org/records/24163953
4) The sharp WT-triple bound: stability and witness width (with Ariel Williams): https://zenodo.org/records/24326518
5) The threshold g₀(b) for g-Golomb rulers via padded LM rulers: https://zenodo.org/records/24369830
6) Contributor: a(n) is the minimum diameter of a n-element set of integers: https://oeis.org/A392517
7) Theorem 6.8 (Erdős Problem 30): DOI: 10.5281/zenodo.24587509 https://zenodo.org/records/24587509
8) Subsets in which every positive difference d occurs at most d-1 times: https://oeis.org/A400045

#### From several hundred working files, logs, and intermediate scripts in Erdos30\, this dossier identifies the twenty most significant documents, organized into six thematic pillars:  
•  Pillar I (Docs #1–#4): Flagship Monographs, arXiv Limit Paper, Publication Review & Living Technical Log.  
•  Pillar II (Docs #5–#8): Two-Point, Three-Point, Symmetric-Limit & WT-Triple Barrier Proofs.  
•  Pillar III (Docs #9–#12): The Four-Point Moment Barrier (Track B Theorem 6.11, Track A Zero-Gap Overlap & MPFR-128 / Dense Certifiers).  
•  Pillar IV (Docs #13–#15): Independent Audit Integrity, Soundness Retraction & Patched Fejér-Ban Solver (N = 420/447 UNSAT claims retracted, rerun unreplicated).  
•  Pillar V (Docs #16–#18): Algebraic Constructions, Step-27 Analytic Closure & Original OEIS Contributions.  
•  Pillar VI (Docs #19–#20): Lean 4 Formalization Blueprint & arXiv Pre-Submission Verification.  

## List of Documents  
A_Data_Science_Analysis_of_Erdos_Problem_30_V6.pdf  
Akwei_g0_threshold.pdf  
Appendix D. Symmetric certificates reach  
bose_char2_anyd_verify.c  
Erdős Problem 30 — Conjecture 6.6 proved  
Erdos30_Section6_10_AppendixE.tex  
Erdos30_Three_Claims_Audit.md  
Erdos30_TrackA_BulkDesign_Companion.tex  
Fejér_searches_420_480_README.md  
limit_vector_smoothing.tex  
OEIS_submissions.md  
PRESUBMISSION_CHECKS_27nov.md  
prove_fejer_patched_mt.c  
README_genuine_atoms_N5000.md  
README_K2_certificates.md  
README_low_theta_27nov.md  
README_step27_four_point.md  
THEOREM_A_PROOF_v01.md  
V6 § An almost-all lower bound for h(N).md
verify_theorem611_mpfr_onset.c  
verify_theorem15_8_refereed.c  
WeakDuality.lean  
