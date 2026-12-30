### Statement

Let $R(k) = R(k,k)$ be the diagonal Ramsey number: the least integer $n$ such that every $2$-colouring of $E(K_n)$ contains a monochromatic $K_k$. Erdős Problem #1029 asks whether $R(k)/(k\,2^{k/2}) \to \infty$ as $k \to \infty$.

### Status

**Partial result (all-$k$ non-asymptotic theorem and exponential count for self-complementary diagonal Ramsey numbers).** Erdős Problem #1029 itself remains open; we neither prove nor disprove $R(k)/(k\,2^{k/2}) \to \infty$ and do not improve the best known lower bound for unrestricted $R(k)$.

### Known

Erdős (1947) proved $R(k) > (1-o(1))\frac{1}{e\sqrt{2}} k 2^{k/2}$, and Spencer (1975) raised the leading constant to $\frac{\sqrt{2}}{e}$ via the Lovász Local Lemma. Restricting to **self-complementary** graphs ($G \cong \overline{G}$, existing iff $n \equiv 0,1 \pmod 4$ by Sachs 1962 / Ringel 1963 and satisfying $\omega(G) = \alpha(G)$), Chvátal, Erdős, and Hedrlín (1972) defined $n^*(s) = R_{\mathrm{sc}}(s+1) - 1$, where
$$
R_{\mathrm{sc}}(k) := 1 + \max\{n \in \mathbb{N} : \exists\text{ self-complementary } G \text{ on } n \text{ vertices with } \omega(G) < k\} \le R(k).
$$
Their recursive product bound $n^*(st) \ge (n^*(s)-1)n(t)$ gives $n^*(2t) \ge 4n(t)$, achieving only exponential base $2^{1/4}$ rather than $2^{1/2}$. Earlier verified submissions on #1029 (`czf7zs`, `onwv04`, `gqj5wm`, `l75j8h`) study unrestricted i.i.d. edge-colouring local-lemma criteria and finite tables; none treats self-complementary graphs or signed complementing-permutation actions.

### Result

We prove that **self-complementary graphs alone achieve Spencer's full leading constant $\frac{\sqrt{2}}{e}$**, with a non-asymptotic bound for **all** $k \ge 3$ and an exponential count at Spencer's scale.

Let $V = [m] \times \mathbb{Z}_4$ ($n = 4m$), $\sigma(i,r) = (i, r+1 \bmod 4)$ with blocks $C_i = \{i\} \times \mathbb{Z}_4$, $\mathcal{G}_\sigma$ be the uniform space of all $2^{2m^2} = 2^{n^2/8}$ $\sigma$-self-complementary graphs on $V$, and $E_S = \{S \text{ is a clique in } G\}$.

1. **Theorem 1 (Admissibility, Orbit-Rank, and Enumeration).** For $k \ge 2$, a $k$-subset $S \subseteq V$ has $\mathbb{P}(E_S) > 0$ (admissible) iff $|S \cap C_i| \le 2$ for every $i$ and at most one block meets $S$ in an adjacent pair $\{(i,r),(i,r+1)\}$. If $S$ has $t(S)$ diagonal pairs $\{(i,0),(i,2)\}$ or $\{(i,1),(i,3)\}$ and $a(S) \in \{0,1\}$ adjacent pairs, then $\binom{S}{2}$ meets exactly $e(S) = \binom{k}{2} - t(S)(t(S)-1)$ distinct $\sigma$-orbits, so $\mathbb{P}(E_S) = 2^{-\binom{k}{2} + t(S)(t(S)-1)}$, and the count of admissible $k$-sets of type $(t,a)$ is $N_{m,k}(t,a) = \binom{m}{t,\,a,\,k-2t-2a} 2^t 4^{k-2t-a}$.

2. **Theorem 2 (Lopsidependency and Bilinear Degree Bound).** The opposite-conflict relation $S \sim S'$ ($\exists\,e \in \binom{S}{2}, e' \in \binom{S'}{2}$ with $e' \in \{\sigma(e),\sigma^3(e)\}$) is a valid lopsidependency graph for $\{E_S\}$ on $\mathcal{G}_\sigma$. By $(\mathbb{Z}_4)^m \rtimes S_m$-transitivity, the opposite-conflict degree from any type-$(t,a)$ set to type-$(t',a')$ sets satisfies
   $$
   D(S; t',a') \le \left[\frac{t\,t'}{2m} + \frac{a\,a'}{2m} + \frac{(\binom{k}{2}-t^2-a)(\binom{k}{2}-t'-a')}{4m(m-1)}\right] N_{m,k}(t',a').
   $$

3. **Theorem 3 (All-$k$ Non-Asymptotic Spencer-Sharp Bound).** Taking $x_{t,a} = e \cdot 2^{-\binom{k}{2}+t(t-1)}$ separates the Asymmetric Lopsided Local Lemma load into $S(t,a) \le t A_{\mathrm{diag}} + a A_{\mathrm{adj}} + (\binom{k}{2}-t^2-a) A_{\mathrm{cross}}$; whenever $\max_{t,a} S(t,a) \le 1$, we have $R(k) \ge R_{\mathrm{sc}}(k) > 4m$. Consequently, for **every** integer $k \ge 3$,
   $$
   R(k) \ge R_{\mathrm{sc}}(k) > \frac{\sqrt{2}}{e}\,2^{k/2}\!\left(k - \frac{3}{2}\ln k + \frac{1}{2}\ln(8\pi) - 3\right).
   $$
   Hence $\liminf_{k\to\infty} R_{\mathrm{sc}}(k)/(k 2^{k/2}) \ge \sqrt{2}/e$, losing only $-\ln 2$ in the $O(1)$ additive term relative to the optimal unrestricted lopsided LLL expansion.

4. **Theorem 4 (Exponential Count at Spencer's Scale).** Whenever $k \ge 4$ and $m \ge k$ certify Theorem 3 (including every $k \ge 8$ at $n = 4\lceil n_*(k)/4 \rceil$), there are at least $2^{\frac{n^2}{8}(1 - \frac{8}{(\ln 2)k^2(k-1)(k-2)})}$ labelled $\sigma$-self-complementary graphs on $n$ vertices (and at least $1/n!$ as many non-isomorphic ones) with $\omega(G) = \alpha(G) < k$.

### Method

Theorem 1 classifies orbit collisions under $\sigma$ and $\sigma^2$. Theorem 2 proves lopsidependency from scratch by conditioning on unshared orbit bits, sign-flipping $\mathcal{O}^-(S)$, and applying Harris's inequality, then derives the bilinear degree bound by $(\mathbb{Z}_4)^m \rtimes S_m$ double counting. In Theorem 3, $-t^2 A_{\mathrm{cross}}$ dominates $+t A_{\mathrm{diag}}$ for all $t \ge 1$; for $k \ge 100$ a hand proof using Stirling's lower bound and two convexity/endpoint bounds on $W(t',a')$ yields $\max S(t,a) < 1 - 2/k$. Cases $8 \le k \le 99$ are certified in exact `Fraction` arithmetic via proved series brackets; cases $3 \le k \le 7$ follow from $C_5$ and $\mathrm{Paley}(17)$. Theorem 4 follows in three lines from $\binom{k}{2} A_{\mathrm{cross}} \le 1$.

### How to check

Run `sh run_all.sh` (pure Python 3 stdlib, `< 2 s`). `verify_all.py` checks Theorems 1–2 exhaustively (all 256 graphs for $m=2$), verifies $C_5$ and $\mathrm{Paley}(17)$, certifies $k=8..99$ in exact rational arithmetic, spot-checks the $k \ge 100$ bounds, and runs negative controls. `verify_independent.py` independently checks raw adjacency matrices, finds a concrete $K_5$-free self-complementary graph on $n=20$, re-verifies Theorems 3–4 in log-space, and runs sharpness negative controls.

### What is not ours

Unrestricted diagonal Ramsey bounds (Erdős 1947, Spencer 1975), the lopsided Local Lemma (Erdős–Spencer 1991), Harris's inequality (1960), Robbins's Stirling bound (1955), and the self-complementary Ramsey parameter $n^*(s)$ (Chvátal–Erdős–Hedrlín 1972).
