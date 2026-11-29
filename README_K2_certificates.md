# Two-sided K = 2 certificates (m = 32 to 256) and the re-optimized symmetric m = 512 certificate

These certificates appear in V4 Table A1 and in the limit paper's two-sided scan. They were first produced on
27 September 2026 in the chat "Project status summary", but only the scripts survived. On 8–9 October 2026 the
optimizers were re-run with the same scripts, and every certificate was verified in exact arithmetic and written
out as plain-text integers.

## Results

| certificate | covering inequalities | verified γ (re-run) | certified bound | original |
|---|---|---|---|---|
| two-sided, m = 32 | 258 | 0.9429206679 | γ < 0.942920669 | 0.9429206688 |
| two-sided, m = 64 | 514 | 0.9428374016 | γ < 0.942837403 | 0.9428374024 |
| two-sided, m = 128 | 1026 | 0.9428162089 | γ < 0.942816210 | 0.9428162103 |
| two-sided, m = 256 | 2050 | 0.9428108628 | γ < 0.942810864 | 0.9428108643 (γ < 0.942810866) |
| symmetric, m = 512, re-optimized | 2049 | 0.9428108915 | γ < 0.942810893 | 0.9428108915 (γ < 0.942810893) |

All are at L = 4, K = 2. Each row was verified twice: by `certify2.py`, which rounds, repairs and checks every
inequality in integer arithmetic, and by `check_lin_cert.py`, which reads only the exported text files. The two
agree to every digit (`log_certify.txt`, `out_check_K2.txt`).

* **Symmetric m = 512: reproduced exactly.** The run started from the project's `cert_m512_*` files with the same
  seed-11 perturbation. The exact inner program gives 0.9428110934 at the start; 450 iterations then reach
  0.9428108915, the original value, with the same mixing weights (0.3383, 0.6617). It was stopped at the same point
  as the original, while still falling by about 3×10⁻⁹ per 50 iterations.
* **Two-sided scan: γ reproduced to eight digits.** The new certificates are lower by about 10⁻⁹ at every
  resolution. At m = 256 the run was stopped after 1050 iterations, once γ changed by under 10⁻¹⁰ per 150
  iterations. That improves Theorem B's bound from γ* < 0.942810866 to γ* < 0.942810864. Richardson extrapolation
  from m = 128 and 256 gives 0.94280908, as before, 3.9×10⁻⁸ above 2√2/3.
* **The mixing weights of the two-sided optimum differ from the original:** λ ≈ (0.67, 0.33) here, against
  (0.15, 0.85) before, with γ equal to eight digits. The restarts from different perturbations at m = 32, 64 and
  128 all reached the same γ. So the optimum has flat directions, as the caveat in the paper says. Only γ is
  determined; the individual values of a, b and λ in Table A1/A2 are not, and V5 should not present them as
  converged quantities.

## Files

* **Certificates**, all integers to be divided by 10^12, in the same format as the linear-kernel certificates:
  `asym_m{32,64,128,256}_L4_K2_*.txt` and `sym_m512_L4_K2_*.txt`.
  * `_P.txt` has one column per kernel.
  * `_lam.txt` holds the mixing weights.
  * `_W_end1.txt` holds the boundary weights at the end that sees the kernels.
  * `_W_end2.txt` holds those at the end that sees the reversed kernels (two-sided only).
* **Optimizer drivers.** `refine.py`, `chunked.py` and `sym512c.py` are verbatim from the 27 Sep chat.
  `run32.py` is the chat's multi-start driver, ported from `hz.py` to `hz2.py`. Since `hz2.Model` has no
  `random_x`, the random starts are drawn in the driver itself.
* **Verification.** `certify2.py`, `export_cert.py` and `check_lin_cert.py`, the same as in the
  linear-kernel package. `hz2.py`, the solver, is already in the project.
* **The pipeline.** `run_chain.sh`, plus the logs `log_m32_K2_asym.txt`, `log_ref_K2.txt`, `log_sym512c.txt`,
  `log_c256.txt` and `log_certify.txt`.

The `.pkl` optimizer checkpoints are binary and are not included; the text certificates are the deposit.

## Running time (one core)

* m = 32 multi-start: about 4 minutes.
* m = 64 and m = 128 refinements: about 30 seconds and 15 minutes.
* Symmetric m = 512: about 95 seconds per 50 iterations.
* Two-sided m = 256: about 75 seconds per 150 iterations.
* Each exact verification: under 2 minutes.

Upload the `.txt`, `.py`, `.sh` and `.md` files to the project individually, not as a zip.
