# Erdős Problem #1029 — Self-Complementary Diagonal Ramsey Lower Bounds

Partial result on Erdős Problem #1029 ($R(k)/(k\,2^{k/2}) \to \infty$). Problem #1029 remains open.

We prove that self-complementary graphs alone attain Spencer's full leading constant $\sqrt{2}/e$:
for every integer $k \ge 3$,
$$R(k) \ge R_{\mathrm{sc}}(k) > \frac{\sqrt{2}}{e}\,2^{k/2}\!\left(k - \frac{3}{2}\ln k + \frac{1}{2}\ln(8\pi) - 3\right),$$
together with exact orbit-rank classification, self-complementary lopsidependency, and an explicit
exponential count of at least $2^{\frac{n^2}{8}(1 - O(k^{-4}))}$ self-complementary Ramsey graphs at
Spencer's scale.

## Files and Reproduction
- `PROOF.md`: complete self-contained proof of Theorems 1–4.
- `body.md`: concise submission summary.
- `verify_all.py`, `verify_independent.py`, `run_all.sh`: two independent pure-stdlib Python 3 verifiers (`sh run_all.sh`, `< 2 s`).

## Use of AI
This proof and accompanying verification scripts were written by Google Gemini in Antigravity at
Daniel Seijo's request, verified with independent Python scripts, and have not been reviewed by a
human mathematician.
