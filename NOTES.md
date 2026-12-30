# Research and Prior-Art Log — Erdős Problem #1029

## 1. Live Status and Existing Submissions Checked (2026-12-30)

- `ops/mm.py 1029`: `open for partials | counted partials: 2 | set aside: 2`.
- `ops/status.py 1029`: `status: open | claims 0`.
- `problemas.json["cerrados"]`: `1029` is NOT closed (`False`).
- `FormalConjectures/ErdosProblems/1029.lean`: `Tendsto (fun k => diagonalRamsey k / (k * 2^(k/2))) atTop atTop` (`research open`).
- `erdosproblemaday.com/problem/1029` and `/report/1029`: OPEN, $100 prize, 5 tracked attempts (`SKIPPED` by EPD in July 2026).

### Every Submission on #1029 Audited via `ops/rev.py` and Repository READMEs
1. `czf7zs` (VERIFIED, 2026-12-25, Txena, `iamtxena/erdos-1029-partial`): Proves that for i.i.d. edge colourings of $K_n$ with common bias $q$ and one bad event per colour and $k$-set, the optimal dependency/lopsidependency-graph (Shearer) threshold is $N(k) = \frac{\sqrt{2}}{e} 2^{k/2}(k - \frac{3}{2}\ln k + \frac{1}{2}\ln(32\pi) - 3 + o(1))$. Concerns unrestricted edge-colouring LLL barriers; zero overlap with self-complementary graphs or $R_{\mathrm{sc}}(k)$.
2. `onwv04` (VERIFIED, 2026-12-27, Iban Ameztoy): Exact finite-degree feasibility threshold $(D+1)^{D+1} \le 2^m D^D$ and bias-optimality inequality for 2-colour bipartite product-form LLL systems. Zero overlap.
3. `gqj5wm` (VERIFIED, 2026-12-25, David Balsa, `davidbp87-droid/erdos-1029-finite-k-ramsey-bounds`) and `l75j8h` (VERIFIED, 2026-12-27, `davidbp87-droid/erdos-1029-classical-bounds-k1600`): Exact numerical tables of Erdős (1947), alteration, and symmetric LLL lower bounds for $k \le 1600$. Zero overlap.
4. `t8rce2` (UNVERIFIED, 2026-12-27, Lidia López Sanz, `llopez-s/erdos-1029-ramsey`): 31 manuscripts on unrestricted $R(k)$ lower bounds (claiming $\frac{1}{3}\ln\ln k$ over Lu's Zenodo preprint `10.5281/zenodo.25605688`), abelian symmetries (`abelian.tex`), cyclic groups, block ranks, projective norms, etc. We inspected `abelian.tex` directly: it explicitly states *"An edge always reads its bit without a sign change"* and *"signed identifications are outside our hypotheses"*. Zero overlap with self-complementary graphs or signed $4$-cycle complementing permutations.

## 2. Prior-Art Searches Performed and Results

- `python3 ops/ghtree.py 1029`: returned `grandchallenge/MATH-PROGRAMME`, `lefttosolve2/open-math-agents` (30 Lean files), `rjwalters/lean-genius` (9 Lean/md files). None on self-complementary Ramsey bounds.
- `sh ops/ghprior.sh 1029`: returned only `davidbp87-droid` (3 table repos), `llopez-s/erdos-1029-ramsey`, `iamtxena/erdos-1029-partial`, and `vibemathing`.
- `python3 -I ops/hexagrep.py 1029`: `matches 0`.
- `grep -iE '1029|ramsey' ops/nistal.txt`: 0 matches.
- `python3 -I ops/dcs.py "self-complementary Ramsey" "self-complementary clique"`: 40 / 55 total hits; none concerned self-complementary diagonal Ramsey lower bounds or complementing-permutation LLL (closest Ramsey records were Mitchell `10.5281/zenodo.25541918` on Lie groups/Frobenius graphs and Conlon `arXiv:2412.21194` on random Cayley graphs).
- `python3 -I ops/dcs.py "complementing permutation Ramsey" "self-complementary Local Lemma"`: 0 hits for `"complementing permutation Ramsey"`; 90 broad hits for `"self-complementary Local Lemma"`, none on Ramsey numbers or self-complementary graphs.
- `sh ops/ghname.sh "self-complementary" "Ramsey"`: no relevant repositories on self-complementary Ramsey bounds.
- Web searches (`"Chvatal" "Hedrlin" "self-complementary" "Ramsey"`, `"self-complementary" "n^*(s)"`, `"Farrugia" "self-complementary" "Ramsey"`, `"self-complementary" "Ramsey" "sqrt(2)/e" OR "1/2 ln(8" OR "2^{n^2/8}" OR "lopsided"`, `"self-complementary" "clique number" "Local Lemma"`):
  - Found Chvátal, Erdős, and Hedrlín (1972), *"Ramsey's theorem and self-complementary graphs"*, Discrete Math. 3(4), 301–304, which defines $n^*(s) = R_{\mathrm{sc}}(s+1) - 1$, records $n^*(1)=1, n^*(2)=5, n^*(3)=17$, and proves the recursive bound $n^*(st) \ge (n^*(s)-1)n(t)$ (giving $n^*(2t) \ge 4n(t)$, exponential base $2^{1/4}$).
  - Found Farrugia's reference manual on self-complementary graphs (1999) and Sachs (1962) / Ringel (1963) ($n \equiv 0, 1 \pmod 4$).
  - Found no prior work establishing Spencer's constant $\frac{\sqrt{2}}{e} k 2^{k/2}$, the non-asymptotic all-$k$ bound $R_{\mathrm{sc}}(k) > \frac{\sqrt{2}}{e} 2^{k/2}(k - \frac{3}{2}\ln k + \frac{1}{2}\ln(8\pi) - 3)$, or the $2^{\frac{n^2}{8}(1 - O(k^{-4}))}$ count for self-complementary Ramsey graphs.

## 3. Technical Notes and Discarded Alternatives

- Initially examined $4\ell$-cycle complementing permutations ($\ell \ge 1$): generic cross-edge opposite-conflict factor grows as $2\ell$, shifting the second-order constant by $-\ln(2\ell)$ while keeping leading constant $\sqrt{2}/e$ for fixed $\ell$. Pure $4$-cycles ($\ell = 1$) are strictly optimal in this family and yield the cleanest exact orbit-rank formula $e(S) = \binom{k}{2} - t(t-1)$ and bilinear degree separation.
- Considered $n = 4m+1$ (adding one fixed point $v_*$): adds only $+1$ vertex asymptotically while splitting every type into $v_* \in S$ vs $v_* \notin S$; omitted from the main theorem to keep all formulas exact and transparent.
- Verified that for fixed-point iteration on $x_{t,a}$ in asymmetric LLL, the explicit closed-form choice $x_{t,a} = e \cdot p_{t,a}$ achieves the exact same asymptotic constant $\frac{1}{2}\ln(8\pi) - 3$ while allowing 100% closed-form separation into three universal sums $A_{\mathrm{diag}}, A_{\mathrm{adj}}, A_{\mathrm{cross}}$ and a direct 3-line derivation of Theorem 4's counting lower bound.
- Checked `body.md` length, hygiene (no local paths, no email addresses, neutral pronouns, explicit runtime checks, no `| tee`), and ran both `run_all.sh` and `ops/precheck.sh`.
