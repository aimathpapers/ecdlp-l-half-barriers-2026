# JW-1 — Audit of `joint-windows.md` (semi-integer Fourier grid, common shell weights)

**Note audited:** `math/preprints/A-deterministic-subexponential-algorithm-for-elliptic-curve-discrete-logarithms-December-15-2026/supplement/research/joint-windows.md` (Chinese, 421 lines; theorem at §1, eq. (1)–(2)).
**Dependencies read:** `paper/residue.tex` (`lem:residue` L21–49; `thm:residue`), `notes/normalized-theta.md` (statement), `notes/paired-signs.md` (cited bound), `research/joint-windows.md` §§1–8.
**Status:** COMPLETE (2026-12-21). Scope: theorem of §1 only.
**Scripts:** `checks.py` (output `checks.log`) — all numbers below come from it; all 12 checks PASS.

---

## 0. Verdict

**PASS.** The theorem in §1 (eq. (1)–(2)) holds as stated. No gap found in the proof chain; every constant in the layer reduction, the extrapolations and the final error budget checks out numerically (checks.log [1]–[12]). The proof takes the normalized theta theorem and the common shell weight lemma (`lem:residue`, residue.tex L21–49) as inputs, exactly as declared at L35; the parameter match for the latter is verified (S1), but it was not re-proved.

---

## 1. Statement and hypotheses (L8–31)

- L8–13: $S=\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}\mathrm e(Q(z))\prod_{i=1}^d 1_{[a_i,a_i+L_i)}(p_i(z))$; $G,Q$ rational quadratic (or lower), quadratic part of $G$ positive definite; $p_i$ integer affine, arbitrary linear relations allowed; $a_i,L_i\in\mathbb Z$, $1\le L_i\le L$.
- L13–18: known integer $b\ge0$ with $\min_{\mathbb R^s}G\ge-b$ and $\sum_{z\in\mathbb Z^s}e^{-\pi G(z)}\le2^b$.
- L20–27: rational/integer data, $b$ and $M$ of bit length $n^{O(1)}$; deterministic multi-tape TM computes (1) to absolute error $2^{-M}$ in bit time (2), work bits $2^{O(s+d\log\log(n+4))}n^{O(1)}$.
- L27–31: for $s=O(\sqrt n)$, $d=\Theta(\sqrt{n/\log_2 n})$, $\log_2L=O(\sqrt{n\log_2 n})$: time $2^{O(\sqrt n)}n^{(1/2+o(1))d}$, work bits $2^{O(\sqrt n)}$; main constant $3\sqrt2\to2\sqrt3$ (§7, L366–381).

## 2. Proof chain — key steps

**S1. Lemma 1: rational common shell weights (L39–59). CORRECT** (CONDITIONAL on `lem:residue`). $T=A^2+1$ with $A\ge2$ even; $H_T=\lfloor m(4T)^2/12\rfloor$ matches residue.tex's $M_j=\lfloor jN_0^2/12\rfloor$ with $N_0=DB=4T$ (L21–49 there, branch $(\epsilon,u,B,D)=(0,A,A^2+1,4)$, $p$ odd, $A$ even, $p\nmid B$). Existence (L56): mod-$\ell$ solvability for all odd $\ell\nmid2T$ plus a rational row-combination contradiction (clear denominators, pick $\ell\nmid$ RHS). Construction (L58–59): layerwise span of product rows in $\mathbb Q[X]/(X^{H_T+1})\oplus\mathbb Q$; dimension $\le H_T+2$; coefficient height $\le(1+2\lfloor\sqrt{H_T}\rfloor)^{2m}$; polynomial bit cost from rational elimination and subdeterminant bounds. Checked by hand; `lem:residue` not re-proved.

**S2. One reduction layer (L87–126). CORRECT.** (6) from Lemma 1 with $r=y-Tw-Av$, $R=\|r\|^2+\|v\|^2$; $w$ unique for $(r,v)$ (L95). Cauchy: $\|e\|^2\le TR\le TH_T\le\frac43mT^3$, $\|w\|^2\le2mW^2/T^2+\frac83mT$ (L95–99). Split $\prod_iH(y_i)$ into $3^m$ branches (L104–108); on a nonzero difference $|y_i|\le|y_i-Tw_i|=|e_i|$, giving the common constraint (8) $J_I\le TH_T$ (L110–114), valid on the enlarged support. Then $\|y'\|^2\le J_I+\|w\|^2<\frac43mT^3+2mW^2/T^2+\frac83mT<1400\,mW^{6/5}$ (L120–124) using $W^{2/5}\le T\le10W^{2/5}$; $1400<1600=40^2$ gives $W\leftarrow\lceil40W^{3/5}\rceil$. **VERIFIED** [1],[2]: bounds hold for $W=2\dots10^{12}$, worst ratio $0.056$.

**S3. Recursion depth and terminal enumeration (L130–148). CORRECT.** $l=\lceil\log_{5/3}\log_2W_0\rceil=O(\log\log n)$; $W_l\le41^{5/2}W_0^{(3/5)^l}\le2\cdot41^{5/2}=21527$ (L135) [3]. Terminal ball point count $\le(e^\pi(1+W_l))^m=2^{O(m)}$ (L144–145) [12]. Total $\le2l+2$ sum-of-squares constraints (initial ball, per layer (6) and (8), terminal equality), $2ml$ new integer variables, old constraints retained so every layer's $w$ is bounded (L148).

**S4. Simultaneous multi-constraint extraction (L150–194). CORRECT.** $V=\sum_iJ_i/(m_i+1)$ has positive-definite quadratic part by the layer-by-layer kernel induction (L156–158; no single constraint controls all coordinates). Gaussian mass $B_*$ with poly bits (9) (L160–166). Filter (10) with $P_f=P+\lceil\log_2B_*\rceil+g\lceil\log_2A_*\rceil+12$, $L_i'=8g(m_i+1)$: exact inside each constraint; outside, some $J_i\ge L_i'$ gives $V\ge8g$, so the aliasing sum is $\le B_*A_*^g e^{\pi P_f g-4\pi P_f g}<2^{-P-5}$ (L179–181) — exponent hugely negative, so $2^{-P-5}$ is safe. Fourier inversion (L183–189): $N_f=\prod_iL_i'$, outer-weight $\ell^1$ norm $W_f=\prod_i[(m_i+1)2^{5P_f}A_*]$; normalized theta applies after completing the square (L191). All arithmetic-precision claims are polynomial in $n$ (L193–194).

**S5. Counting, assembly, extrapolations (L198–207, 209–360, 362–381). CORRECT.** $N_f\le(2B)^{O(1)}(2gm)^{O(l+1)}\le n^{O(1)}2^{O(m\log\log(n+4))}$ (11); theta dimension $s+m+2ml$, branches $2^{O(m(l+1))}$ (L207). §4: $N_G\le[O(1+\log_2(2L)+\log_2(n+2))]^d$ (12), $l_0=1024\Lambda$ nodes, Cauchy remainder (14) [4] and weight bound $(258l_0)^{l_0}/l_0!<2^{10l_0}$ [4]. §5: half-shift Poisson summation, error $<2^{-2R}$ (16) [6]. §6: $A(t,r)$ parametrization, Cauchy (17) [5], geometric identity (19) [7], weights (18) with exact moments [8], (20) fits Lemma 2 with $m=2d$, $2d$ short variables; final budget L358 [9].

## 3. Parameter substitution (L366–381)

$X=\sqrt{n\log_2n}$, $d\sim c\sqrt{n/\log_2n}$, $s=O(\sqrt n)$, $\log_2L=O(X)$, $\log_2Y=(1/c+o(1))X$. Then $d\log\log(n+4)=o(\sqrt n)$ and $(1+\log_2(2L)+\log_2(n+2))^d=n^{(1/2+o(1))d}$, so (2) gives $2^{O(\sqrt n)}n^{(1/2+o(1))d}$ time and $2^{O(\sqrt n)}$ work bits [10]. The $(\log L)^d$ factor comes from $N_G$ in §4, not from Lemma 2 (whose endpoints are $\mathrm{poly}(n)$, absorbed in $n^{O(1)}$) — consistent with L30. Main constant $\max\{6/c+c/2,\,10/c\}$; $c=\sqrt{12}$ gives $6/c+c/2=2\sqrt3$, $10/c=5/\sqrt3<2\sqrt3$, $12/c=2\sqrt3$ [11]. Consistent.

## 4. G6: does L0^4 absorb (7)'s O(.) constant? (to fill)

**DONE (orchestrator, 2026-12-21).** Yes. (7)'s error is
$O(W^2\log(3+|t|)\,Y^{-1/12})$; G6 uses $\varepsilon=L_0^4 e^{-W/12}=L_0^4Y^{-1/12}$.
In the first range $|t|\le e^{W/48}$, so $\log(3+|t|)\le W/48+O(1)$ and the
condition is $W^2(W/48+1)\ll L_0^4$. `check_absorb.py` evaluates both sides in
the two G6 regimes: margin (bits) grows from 36.4 (small regime, $\ell=10$) to
422.7 (main regime, $L_0=2^{132}$); always positive. So any absolute $O(\cdot)$
constant is absorbed once $q$ is large enough. **VERIFIED**.

## 5. Gap list

- **No gap** in the theorem's chain. All five steps are structurally sound and the constants are consistent.
- Inputs used as black boxes, as declared at L35: normalized theta theorem; `lem:residue` for mod-$\ell$ solvability in Lemma 1 (parameter match checked, not re-proved); the paired-signs window bound $|f_i(x)|\le2^5e^{-\pi x^2/4}$ (L235) not re-derived.
- Cosmetic points, none affecting validity: (i) L313 "$\le1/(5A_1)$" uses $l_1\le A_1/5$, true since $A_1=64J+4l_1$ and $l_1=O(R\log R)$, $J=8R^2$ [5]; (ii) L317 bound $2/(\pi|r|)\le1$ is loose by a factor 2 (fine); (iii) L135 uses $2\cdot41^{5/2}$, and the recursion with $+1$ rounding stays below it [3].
- Lemma 2's arithmetic subclaims (Taylor series, dyadic rounding, polynomial bit lengths) are stated, not detailed; standard, no effect on the statement.

## 6. Labels

- **VERIFIED:** statement transcription; all numeric inequalities [1]–[12] in `checks.log`.
- **DERIVED:** proof-chain algebra S1–S5, checked by hand against the cited lines.
- **CONDITIONAL:** S1 existence on residue.tex `lem:residue`; S5 smoothing on `paired-signs.md`; theta input.
- **SPECULATIVE:** none.
