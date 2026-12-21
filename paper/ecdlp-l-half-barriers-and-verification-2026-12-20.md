# Barriers, Concrete Costs, and Formal Verification in the December 2026 $L[1/2]$ Elliptic-Curve Discrete Logarithm Algorithms

**Author:** John Savva (`aimathpapers@gmail.com`)  
**Date:** December 21, 2026 (v2.0; v1.0 December 20, 2026)  
**Code, Lean 4 proofs & logs:** `https://github.com/aimathpapers/ecdlp-l-half-barriers-2026` · **DOI:** `10.5281/zenodo.25470259`

*v2.0 (December 21, 2026).* Adds the post-publication audit (§8): a full-proof audit of Kiltz `2612.03048v1` (§4–§23), the true triple-sum $|\mathcal B|$ and the §15 runtime status, closure of every natural worst-case speedup route (zero-test precision, frequency-loop fusion, tensor networks, multivariate Poisson/Hiary, $m=3$ Semaev, separable endomorphisms, the trace identity, deployed targets), the discharge of the zero-free hypothesis (Z) by the OpenAI quasi-Riemann-Hypothesis preprints, the transfer audit status, and five new Lean 4 theorems (`lean/ECDLPBarriers.lean`, now 18).

*AI-assistance and verification disclosure.* Frontier AI coding and mathematical-reasoning agents assisted with systematic literature auditing, parameter bookkeeping, script generation, Lean 4 proof authoring, and manuscript drafting under human direction. Numerical tables and counterexamples are backed by standalone Python scripts (`scripts/`); selected algebraic and arithmetic inequalities (18 theorems: the abstract AM–GM floors, the normalized $E^{2k}$ isotropic-pencil parity lemma, the Kronecker digit-pullback obstruction, the $n = 259$ integer-count inequalities, and the v2.0 additions — the Call-2 weight lemma, the cubic third difference, the exact triple-sum $|\mathcal B|$ count, and the one-quaternary-coordinate CCZ gadget identity) are formalized in `lean/ECDLPBarriers.lean`; and Zhang's `Sqrt12.Theorem12` was independently built and replayed with `leanchecker --verbose --fresh` (`sqrt12-verification/`), using only standard axioms `[propext, Classical.choice, Quot.sound]`. Theorems 4.1–4.3 (BoxGauss) are prose arguments and are not formalized in Lean.

---

## Abstract

On December 15–16, 2026, two unrefereed, primarily AI-generated preprints—by Kaiyi Zhang (`hexagon:2612.02490`) and Eike Kiltz (`hexagon:2612.03048`)—proposed the first worst-case $L_q[1/2]$ classical algorithms for the elliptic-curve discrete logarithm problem (ECDLP) over arbitrary finite fields, with leading constants $\sqrt{12}$ and $2$, respectively. Because the asymptotic leading term $\exp(2\sqrt{\ln q\ln\ln q})$ evaluates to roughly $2^{87.5}$ at $256$ bits—well below Pollard's rho ($2^{128}$)—an urgent question immediately arose in the cryptography and complexity communities: *how close are these algorithms to threatening deployed 256-bit elliptic curves, and how easily can the constant $2$ or the exponent $1/2$ be improved?*

We present a rigorous theoretical, computational, and formal-verification analysis of the Zhang–Kiltz framework, establishing five main results:

1. **Concrete 256-bit operation counts for Kiltz's written algorithm ($> 2^{508}$ ignoring paths; $> 2^{729}$ without radius assumptions; $> 2^{869}$ at $W_8 \approx 81.5$).** For Kiltz's explicitly specified algorithm using Theorem G.1's $J_0 = 2^r$ parity-class averaging (independent of unspecified $O(\cdot)$ constants inside Appendices F–H, though not independent of replacing Theorem G.1 itself), the App. I.1 precision floor locks the short-box reduction depth at $k \ge 8$ at $n = 259$, inflating the lattice rank from $s = 55$ to $r = 429$. Even ignoring short-box paths completely, the $g = 2$ digit-table frequency loop times Theorem G.1's $2^{429}$ parity classes exceeds **$2^{508}$ operations** ($2^{508.75}$). If the written algorithm enumerates all $2^m \cdot 3^{mk}$ endpoint/difference patterns alongside Theorem G.1's $2^{429}$ parity classes, the count exceeds **$2^{729}$ operations** ($2^{729.95}$) with zero assumption on $W_8$, and exceeds **$2^{869}$ operations** ($2^{869.82}$) at the exact stalled App. E radius $W_8 \approx 81.5$. Separately, in an *estimated instantiation* of Kiltz's unspecified $O(\cdot)$ terms (`B2` §8), even with a free Gaussian sum and zero short-box tower, the 13 non-Gaussian algebraic-geometry residual terms total $\approx 4{,}261$ bits.
2. **Architectural rigidity of $c = 2$ and the $L[1/2]$ exponent.** Inside the Zhang–Kiltz cost profile $T \le D_* Y^\kappa n^{\beta d}$ ($\kappa = 2, \beta = 1/2$), we close every natural sub-$2$ lever on the $\kappa$-side: we refute the conjecture that the common-weight support $H_d$ (Zhang Lemma 6.1 / Kiltz Lemma A.1) shrinks from $O(dB^2)$ to $O(dB)$—exhibiting an explicit counterexample $H_{\min}(1, 52901) = 53329 > B$ driven by Landau–Ramanujan sparsity of sums of two squares ($H_{\min}(1,B) \sim 0.30\,B\sqrt{\ln B}$) and establishing $\dim V_d = \Theta_d(B^2)$ for $d \ge 2$; we show that Fourier-side table compression saves zero frequencies at Kiltz's parameters (full rank); we rule out non-radial positive-definite quadratic statistics; and we prove that generalizing Kiltz's $E^4$ complete-sum construction to $E^{2k}$ admits an affine maximal-isotropic pencil **if and only if $k$ is even**, leaving $\kappa = 2$ and $c = 2$ invariant. Three elementary AM–GM / Cauchy–Schwarz lemmas show that deterministic covering ($d\log_2 Y \ge n$) locks the framework at $L[1/2]$.
3. **Parameterized complexity of incomplete Box–Gauss sums (the sole surviving asymptotic lever).** The single remaining lever that could reduce the worst-case constant from $2$ to $0$ (time $2^{O(\sqrt{n})}$) is $\mathrm{BoxGauss}(d, L, N, M)$: evaluating $\sum_{x \in \prod [a_i, a_i+L_i)} e^{-\pi G(x)} e(Q(x))$ in $2^{O(d)}\operatorname{poly}(\log L, \log N, M)$ time. Relative to Montanaro (Prop. 6) and Bu–Koh (Thm. 16), we show that unparameterized $\mathrm{BoxGauss}$ is $\mathrm{FP}^{\#\mathrm{P}}$-complete; tighten the IQP reduction via sparse circuits to obtain **$2^{\Theta(d)}$ complexity at $L = 2$ under #ETH**; and prove a **compression barrier**: under #ETH, any reduction from $L = 2$ to $(d', L')$ must satisfy $d'\log_2(1 + \log_2(2L') + \log_2(n'+2)) = \Omega(d)$, pinning the sharpest possible refutation at $d' = \Theta(n/\log\log L')$ and showing hardness lives at $L = 2$ while Zhang's algorithm wins only at $L \gg \log n$. On the algorithmic side, we prove that multivariate Hiary/Poisson loses $|\det(2B)|$ per step (median $1.9 \times 10^6$ at $m=48$ for dense $B$) and breaks bump closure, discrete integration by parts does not close, and $3/5$ shell contraction is optimal in its family.
4. **Independent Lean 4 kernel verification of Zhang's unannounced `Sqrt12` proof.** While Zhang's published 508-module `ec-dlog-lean` establishes only an existential constant $\exists c > 0$, we identify the exact 12 missing `ECIdentity` modules required to repair the broken build script of his unannounced 85-module, 134,645-line `Sqrt12/` tree, compile it cleanly under Lean `v4.30.0-rc2` (`-DwarningAsError=true`, 0 warnings), and complete a full `leanchecker --verbose --fresh Sqrt12.Theorem12` kernel replay with standard axioms `[propext, Classical.choice, Quot.sound]` for `SearchAt (Real.sqrt 12)`—while documenting its noncomputable `Classical.choose` overhead and human-reviewed specification caveats. We also report a 19/19 numerical verification of Kiltz §16–§21 in characteristic $0$ (uncovering severe numerical ill-conditioning at $\tau = i$ vs. 40-order separation at $\tau = 0.2i$), provide a standalone Lean 4 companion file (`ECDLPBarriers.lean`, 18 theorems) formalizing our core algebraic/arithmetic inequalities, and catalog the portions of Kiltz's proof left unverified in v1.0 (§4–§15, §18 frame coherence, mod-$p$ reduction, §23) — audited in §8.1 (v2.0) with no surviving gap.
5. **Audit and reframing of Zhang's Chinese smooth-order supplement.** Zhang's research supplement contains an unreviewed subfamily bound of $L_q[16/49, O(1)]$ ($16/49 < 1/3$) for $q^{1-o(1)}$ curves over almost all prime and prime-square fields. We verify the analytic engine (`four-sevenths`, modulo Ford 2002), optimize its asymptotic threshold by 10 orders of magnitude ($L = \ln P \ge 10^{27.5} \to 10^{17.35}$; two-layer `nested-blocks` requires $L \ge 10^{29.86}$ as written, $10^{27.24}$ sharpened), and place it in its proper classical context: it is **not** an average-case or positive-density sub-$L[1/2]$ result (density is $q^{-o(1)} \to 0$; prime-order curves fail every non-vacuous check), but rather an unconditional, deterministic, polynomial-space derandomization of the classical Pohlig–Hellman (1978) + Lenstra ECM (1987) pipeline.

**v2.0 additions (December 21, 2026).** A further audit of Kiltz's proof finds no surviving mathematical gap in §4–§23 (the reported "level mismatch" in §19 was a PDF-extraction artifact; both calls to Theorem 3.2 use principal polarizations at level $N = 4$ — $(E^4, L_E^{\boxtimes 4})$ on the first call and $(A_1 = E^4/K_U,\, L_1)$ on the second), while the true triple-sum tensor gives $|\mathcal B| = 7.1387\times10^{64}$ and an interpolation system with $\log_2(\#\text{unknowns}) \approx 10^{67}$–$10^{170}$ bits (§8.2). Every natural worst-case speedup route inside the Zhang–Kiltz framework is now closed (§8.3): exact zero-testing needs $\Omega(\ell)$ bits, the fused frequency–lattice phase is cubic, tensor-network contraction has maximal Schmidt rank, multivariate Poisson/Hiary suffers the $|\det(2B)|$ blow-up, the $m=3$ Semaev bridge fails, separable endomorphisms cannot bypass $s \ge p$, and the trace identity gives only the trivial $d=n$ reduction; pairing curves, binary curves and class groups see no impact. On the supplement: the fixed-width zero-free band (Z) is now a theorem (the OpenAI quasi-Riemann-Hypothesis preprints, $\Re s > 7/8$, Lean-verified), discharging the last external hypothesis of the subfamily layer; `transfer.md` §1–§8 passes 8/8 after a bug fix in the audit script, and `joint-windows.md` passes audit (§8.4).

---

## 1. Introduction

Until late 2026, the best known classical algorithms for the elliptic-curve discrete logarithm problem (ECDLP) over general prime fields $\mathbb{F}_p$ remained generic square-root methods—Pollard's rho (1978) in $O(\sqrt{r})$ group operations—matching Shoup's (1997) generic-group lower bound $\Omega(\sqrt{r})$ for a prime-order subgroup of size $r$. Non-generic index-calculus attacks (Gaudry, Enge–Gaudry, Diem) achieved subexponential time only over special extension-field families $\mathbb{F}_{q^d}$ with growing extension degree $d$ or on high-genus curves.

In December 2026, two distinct waves of AI-assisted preprints broke the $O(\sqrt{q})$ worst-case barrier over prime fields:

- **Tensor-network contraction wave (early Dec 2026).** Akshima et al. (ePrint 2026/3187) gave expected time $2^{O(b/(\log b)^{1/4})}$ for $b$-bit prime fields via Boolean tensor networks; Liu–Zhang–Ren (ePrint 2026/3020, corrected by Saroha, ePrint 2026/3145) gave $2^{O(b/\sqrt{\log\log b})}$ under a contraction hypothesis; Kaarelson gave $p^{2/m+o(1)}$ for fixed $m \ge 2$. All of these remain strictly above $L_q[1/2]$ and explicitly "galactic."
- **Theta-series / lattice Gaussian-sum wave (Dec 15–16, 2026).** Kaiyi Zhang (`hexagon:2612.02490`) presented a deterministic single-tape algorithm solving ECDLP over any finite field $\mathbb{F}_q$ in worst-case bit time
  $$L_q[1/2, \sqrt{12}] = \exp\!\Big((\sqrt{12} + o(1))\sqrt{\ln q \ln\ln q}\Big),$$
  accompanied by a 508-module Lean 4 formalization (`ec-dlog-lean`) proving an *existential* bound $\exists c > 0,\; L_q[1/2, c]$ for a related algorithm. Within 24 hours, Eike Kiltz (`hexagon:2612.03048`, explicitly disclosing heavy assistance from GPT 6.3 Astra and noting most parts had not been human-checked) lowered the leading constant to $2$: deterministic $L_\ell[1/2, 2]$ given prime $\ell = \operatorname{ord}(P)$ (Theorem 1.1), and Las Vegas $L_q[1/2, 2]$ in general without a factored group order (Corollary 1.2).

At $b = 256$ bits, the asymptotic leading terms are striking:
$$\log_2 \exp\!\big(c\sqrt{\ln(2^{256})\ln\ln(2^{256})}\big) \approx \begin{cases} 151.5 & (c = \sqrt{12}), \\ 87.5 & (c = 2), \end{cases}$$
against Pollard's rho at $128$ bits (with crossover at $b \approx 387$ bits for $\sqrt{12}$ and $b \approx 97$ bits for $c = 2$; beating rho at 256 bits requires $c < 2.93$ in the leading term). Unsurprisingly, commentators—including Scott Aaronson, who asked *"how little would need to improve at this point, for Bitcoin to be in danger?"*, and follow-up authors proposing to shrink Zhang's weight-table support from $O(hB^2)$ to $O(hB)$—immediately focused on whether tightening constants could produce a practical 256-bit attack.

This paper provides a systematic answer. Every claim below is labeled by its epistemic status (**Proved**, **Computed** via exact reproducible scripts, **Kernel-Checked** in Lean 4, or **Audited** against unrefereed manuscripts). Table 1 summarizes our findings.

| Topic | Main finding | Status | Sec. |
|---|---|---|---|
| Kiltz 256-bit cost ($n=259$) | Written alg. (Thm. G.1): $> 2^{508}$ ($N_f \cdot 2^{429}$); if all $3^{mk}$ patterns enumerated: $> 2^{729}$ ($W_8$-free), $> 2^{869}$ ($W_8 \approx 81.5$); est. upper $\approx 2^{17099}$ | Proved (written alg.) + Est. (`B2`) | §3 |
| Lemma 6.1 / A.1 support | **Refuted.** Counterexample $H_{\min}(1,52901)$ $= 53329 > B$; $H_{\min}(1,B)$ scales as $0.30\,B\sqrt{\ln B}$; $\dim V_d = \Theta_d(B^2)$ for $d \ge 2$ | Proved (mech.) + Computed | §2.2 |
| Fourier & non-radial weights | Minimal DFT support $|S| = \dim V_d = \Theta(B^2)$ (raw & enveloped); full rank at Kiltz params; all PD $Q$ are $\Theta(B^2)$ | Computed (exact mod $q$) | §2.2 |
| Higher sums on $E^{2k}$ | Affine isotropic pencil exists **iff $k$ is even** ($E^{4m}$); $L_V \cong \mathbb{Z}^{2k}$ fails typically at $2k \ge 12$; $\kappa=2, c=2$ invariant | Proved (norm. in Lean) + Computed | §2.3 |
| $L[1/3]$ in Zhang–Kiltz | Blocked by deterministic covering + AM–GM / Cauchy–Schwarz floors | Proved (ineq. in Lean) | §2.1 |
| $\mathrm{BoxGauss}$ complexity | $\mathrm{FP}^{\#\mathrm{P}}$-complete; $2^{\Theta(d)}$ at $L=2$ (#ETH); compression barrier $d'\log\log L' = \Omega(d)$; open for $L \gg \log n$ | Proved (rel. Bu–Koh / Montanaro) | §4 |
| `Sqrt12` Lean 4 tree | 12 missing `ECIdentity` modules found; 85/85 build + `leanchecker --fresh Sqrt12.Theorem12` exit 0, standard 3 axioms | Kernel-Checked (build report) | §5.1 |
| Kiltz §16–§21 check | 19/19 PASS at $\tau = 0.2i$; ill-conditioned at $\tau = i$ ($\ell \ge 37$); §4–§15, §18 frames, mod-$p$, §23: unaudited in §5.2, **audited in §8.1** (no surviving gap) | Computed | §5.2, §8.1 |
| Zhang Chinese supplement | Deterministic $L_q[16/49]$ on a **density-zero** $q^{1-o(1)}$ smooth-order subfamily; engine $L \ge 10^{17.35}$ (`nested-blocks` §2: $10^{29.86}$); PH + ECM pipeline | Audited + Computed | §6 |

---

## 2. Architectural Rigidity of $c = 2$ and the $L[1/2]$ Barrier

Let $n = 3 + \lceil \log_2 q \rceil$ (or $3 + \lceil \log_2 \ell \rceil$), $\lambda = \log_2 n$, and $X_n = \sqrt{n\lambda}$, so that $L_q[1/2, c] = 2^{(c + o(1))X_n}$ asymptotically (since $\sqrt{\ln q \ln\ln q}/\ln 2 \sim X_n$). Both Zhang and Kiltz expand the unknown scalar $x \in [0, \ell)$ in base $Y = B^g$ across $d$ positions ($Y^d \ge 2^n$), where $a = \lceil \sqrt{n}\rceil$, $g = \lceil a/d \rceil$, $A_{\mathrm{rad}} = 2^{\lceil n/(2a)\rceil}$, and $B = A_{\mathrm{rad}}^2 + 1$.

Write $D_* = 2^{O(\sqrt{n})}$ for factors whose logarithms are $o(X_n)$. The total cost in both papers takes the product form
$$T \;\le\; D_* \cdot \underbrace{Y^{\kappa}}_{\text{frequencies / nodes}} \cdot \underbrace{n^{\beta d}}_{\text{interval groups}}, \qquad \log_2 T = \kappa \log_2 Y + \beta d \log_2 n + O(\sqrt{n}),$$
with $(\kappa, \beta) = (6, \frac{1}{2})$ (plus an array-access term $Y^{10}$) in Zhang, and $(\kappa, \beta) = (2, \frac{1}{2})$ in Kiltz. Setting $d = \alpha\sqrt{n/\lambda}$ and $\log_2 Y = (n/d)(1+o(1)) = X_n/\alpha$ gives
$$\frac{\log_2 T}{X_n} = \frac{\kappa}{\alpha} + \beta\alpha + o(1) \;\ge\; 2\sqrt{\kappa\beta} + o(1),$$
attained uniquely at $\alpha^* = \sqrt{\kappa/\beta}$. Kiltz's reduction from $\sqrt{12}$ to $2$ arises strictly from replacing Zhang's elliptic-net denominator weight by a sum of four theta functions on $E^4$, which removes Zhang's $Y^2$ interpolation nodes ($\kappa: 6 \to 4$) and halves the base-$B$ digit depth from $2g$ to $g$ ($\kappa: 4 \to 2$). At $(\kappa, \beta) = (2, \frac{1}{2})$, the constant $2 = 1 + 1$ splits equally between the $Y^2$ frequency count ($2\log_2 Y = X_n$) and the $n^{d/2}$ interval expansion ($\frac{d}{2}\log_2 n = X_n$).

### 2.1 Why the Architecture Cannot Reach $L[1/3]$

Every known $L[1/3]$ algorithm in computational number theory (NFS, FFS) achieves exponent $1/3$ by combining algebraic norm compression ($n \to n^{2/3}$), a smoothness/rare-event probability $\rho(u) = u^{-u}$, and sparse linear algebra. The Zhang–Kiltz architecture has none of these: its weights are exact ($\sum a(w) F(j(w)) = D_w \sum F(j)$, total weight $1$) and it must deterministically cover all $2^n$ candidate indices.

**Theorem 2.1 (Architectural Floors).**
1. *(AM–GM floor)* Suppose a query's log-cost satisfies $\sum_{i=1}^r (\kappa_i u_i + \frac{d_i}{2}\lambda)$ with $u_i = \log_2 Y_i \ge 0$, $d_i \ge 0$, and deterministic covering $\sum_{i=1}^r d_i u_i \ge n$. Then the log-cost is at least $\sqrt{2\kappa_{\min}}\,X_n$, with equality only when a single coordinate carries all of $n$.
2. *(Additive splitting / 2-D scalar decompositions)* Partitioning $n = \sum_{i=1}^r n_i$ across $r$ independent positional expansions (including mixed-radix expansions, 2-D chains, or GLV endomorphism splits $x = x_1 + x_2\phi$) yields log-cost at least $\sum_{i=1}^r \sqrt{2\kappa_i n_i \lambda} \ge \sqrt{2\kappa_{\min}}\,X_n$ (degrading by $\sqrt{r}$ for a forced equal split).
3. *(Per-query floor)* Any query summing over a box of $2^{n'}$ indices under this cost profile requires $\exp(\Theta(\sqrt{n'\log n'}))$ time; hence an outer loop over a factor base of size $L = L_q[1/3]$ cannot lower the exponent below $1/2$ unless $n' = o(n)$ (i.e., unless a genuine rare-event relation predicate replaces covering).

*Proof.* For (1), AM–GM on each coordinate gives $\kappa_i u_i + \frac{d_i}{2}\lambda \ge \sqrt{2\kappa_i \lambda}\,\sqrt{u_i d_i}$. Summing over $i$ and using $\sum_i \sqrt{u_i d_i} \ge \sqrt{\sum_i u_i d_i} \ge \sqrt{n}$ yields the claim; strict subadditivity of $\sqrt{\cdot}$ forces equality onto a single coordinate. (2) follows identically from $\sum \sqrt{n_i} \ge \sqrt{\sum n_i}$ (with equality for equal splits giving $\sqrt{r}\sqrt{n}$). (3) applies (1) with $n \mapsto n'$. $\square$

*Remark (Why multiplicative decompositions fail).* Attempting an NFS-like multiplicative split $x = x_1 x_2$ breaks all three pillars of the evaluation machinery: (i) elliptic-net degree bounds (`lemma:net`) require indices to be *affine* in the summation variables; a bilinear index raises the degree from $O(s^2 Y^2)$ to $2^{\Theta(n)}$; (ii) the lattice Gaussian routine requires a quadratic phase $Q$ of degree $\le 2$; and (iii) balanced-digit isolation (`lemma:isolation`) has no multiplicative analogue.

### 2.2 Closing Every Lever on the $\kappa = 2$ (Frequency / Weight-Table) Side

The factor $Y^2 = B^{2g}$ comes exclusively from the length $H_d + 1$ of the common-weight table in Zhang Lemma 6.1 / Kiltz Lemma A.1: for $A$ even, $B = A^2 + 1$, and $z \in (\mathbb{Z}/B)^d$, define the shell representation count
$$a_j(z) := \#\big\{(v, w) \in \mathbb{Z}^{2d} : v + Aw \equiv z \pmod B,\; \|v\|^2 + \|w\|^2 = j\big\},$$
and let
$$H_{\min}(d, B) := \min\big\{H \ge 0 : \mathbf{1} \in \operatorname{span}_{\mathbb{Q}}\{a_j : 0 \le j \le H\}\big\}.$$
Lemma A.1 bounds $H_{\min}(d, B) \le H_d := \lfloor d(4B)^2/12\rfloor = \lfloor \frac{4}{3} d B^2 \rfloor$ via the valence formula on $\Gamma_1(4B)$ (index $\sim B^2$). If $H_{\min}(d, B)$ were $O(dB)$, then $N_f = (H_{\min}+1)^g$ would drop from $Y^2$ to $Y$, immediately lowering Kiltz's worst-case constant from $2$ to $\sqrt{2} \approx 1.414$. At tiny $B \le 257$ and $d = 1$, $H_{\min}(1, B)/B$ sits in $[0.20, 0.53]$, tempting multiple independent observers (including public commenters on Zhang's preprint) to conjecture $H_{\min}(d, B) = O(dB)$.

**Finding 2.2 (Refutation of $H_d = O(dB)$).** *The conjecture $H_{\min}(d, B) = O(dB)$ is false both for $d = 1$ and for $d \ge 2$, for two distinct structural reasons:*

1. **For $d = 1$: Landau–Ramanujan sparsity forces $H_{\min}(1, B) \sim c_1 B\sqrt{\ln B}$.**  
   Because $L_B = \{(v,w) : v + Aw \equiv 0 \pmod B\}$ is the Gaussian-integer ideal $(A - i)\mathbb{Z}[i]$, multiplication by $i$ is an isometry sending coset $z \mapsto Az$, giving $n_{\mathrm{orb}} = (B+3)/4$ distinct theta columns $\theta_z$. Since $a_j \equiv 0$ unless $j$ is a sum of two squares, $\operatorname{rank}\{a_j : j \le H\} \le S(H) := \#\{j \le H : j = v^2 + w^2\}$. By the Landau–Ramanujan theorem, $S(H) \sim K_0 H/\sqrt{\ln H}$ ($K_0 \approx 0.7642$), so reaching rank $n_{\mathrm{orb}} \approx B/4$ requires $H \gtrsim \frac{1}{4 K_0} B\sqrt{\ln B} \approx 0.327\,B\sqrt{\ln B}$. Exact blocked elimination modulo two independent primes ($p = 1000003$ and $999983$, full rank verified throughout) confirms $H_{\min}(1, B)/(B\sqrt{\ln B}) \to 0.306$ and yields the explicit counterexample:
   $$A = 230,\quad B = 52{,}901 \implies H_{\min}(1, 52901) = \mathbf{53{,}329} > B.$$

2. **For $d \ge 2$ (the algorithmic regime): $\dim V_d = \Theta_d(B^2)$.**  
   By Lagrange's four-square theorem, every $j \ge 0$ is a sum of $2d$ squares for $d \ge 2$, so sum-of-squares sparsity disappears. Instead, the theta column space $V_d = \operatorname{span}\{\prod_{i=1}^d \theta_{z_i}\} \subseteq \operatorname{Sym}^d V_1$ has dimension $\Theta_d(B^2)$ ($\dim V_2 = \binom{n_{\mathrm{orb}}+1}{2} - O(n_{\mathrm{orb}}) = \frac{1}{32}B^2(1+o(1))$), and empirically $H_{\min}(d, B) \in [0.67, 1.00]\cdot \dim V_d$. Already at $B = 37, d = 2$, $H_{\min}(2, 37) = 40 > 26 = 2 H_{\min}(1, 37)$ (refuting $H_{\min}(d, B) = dH_{\min}(1, B)$); at $B = 257, d = 2$, $H_{\min}(2, 257) = 1472$ ($\dim V_2 = 2035$).

| $d$ ($H_{\min} / \dim V_d$) | $B=5$ | $17$ | $37$ | $65$ | $101$ | $257$ | Growth |
|---|---:|---:|---:|---:|---:|---:|---|
| $d=1$ | $1/2$ | $5/5$ | $13/10$ | $29/17$ | $41/26$ | $136/65$ | $0.30\,B\sqrt{\ln B}$ |
| $d=2$ | $2/3$ | $10/15$ | **$40/54$** | $98/144$ | $248/350$ | $1472/2035$ | $\Theta(B^2)$ |
| $d=3$ | $3/4$ | $31/34$ | $163/164$ | $477/478$ | — | — | $\Theta(B^2)$ |

**Finding 2.3 (Non-radial quadratic statistics and Fourier-side sparsity are also closed).**

- *Non-radial positive-definite quadratic forms $Q$ on $\mathbb{Z}^{2d}$ (`E1`):* Positive definiteness is required for Kiltz's Gaussian envelope (B.2) to decay. For every $Q$, $H_{\min}^{(Q)}(d, B) \ge \rho(Q) := \max_z \min\{Q(x) : x \equiv z \pmod{L_B}\}$ (the covering radius). Forms that couple residues linearly are not well-rounded on $L_B$ and immediately have $\rho(Q) = \Theta(B^2)$ (e.g., $\rho \approx B^2/2$ at $d=2, B=257$). For all six well-rounded non-radial forms tested ($\rho(Q) = \Theta(B)$), exact modular elimination gives $H_{\min}^{(Q)}/B^2 \in [0.022, 0.40]$ with log–log slopes $1.8$–$2.0$ in $B$.
- *Fourier-side frequency support (`F1`):* Since Kiltz counts *Fourier frequencies* $|S|$ satisfying $\mathbf{1} = \sum_{b \in S} \alpha_b A_b$ where $A_b(z) = \sum_j a_j(z)\zeta^{bj}$ (not primal table support), one might hope for sparse Fourier support $|S| = B^{1+o(1)}$. Exact DFT computations over $\mathbb{F}_q$ ($q \equiv 1 \pmod{L_0}$, $L_0 = H_d+1$) for $d \in \{1,2,3\}$ and $B \le 101$—testing raw tables, exponentially enveloped tables $a_j \rho^j$ ($\rho \in \{2,3,5,7\}$, modeling Kiltz (B.2)), and finer grids $L' = 2L_0, 4L_0$—show that $|S| = \dim V_d = \Theta(B^2)$ for $d \ge 2$, and the actual B.4 weight vector $c$ has **full** DFT support $|\operatorname{supp}\hat c| = L_0$ (forced by the uncertainty principle $|\operatorname{supp} c|\cdot|\operatorname{supp}\hat c| \ge L_0$). Crucially, at Kiltz's actual algorithmic parameters ($n = 259, d = 11, B \ge 1025$),
  $$\binom{n_{\mathrm{orb}} + d - 1}{d} \ge 1.0 \times 10^{19} \;\gg\; H_d + 1 \approx 1.5 \times 10^7,$$
  so the $a_j$ rows are **full rank** ($\dim V_d = H_d + 1$) and Fourier-side compression saves **zero** frequencies.

### 2.3 Higher Complete Sums on $E^{2k}$

Kiltz's outer layer evaluates two nested complete sums over a maximal isotropic plane $V_X \subset \mathbb{F}_\ell^4$ using a product of four theta functions on $E^4$. A natural question is whether generalizing from $E^4$ to $E^{2k}$ amortizes the frequency count across $k$ generators.

**Theorem 2.2 (Isotropic Pencil Parity Obstruction).** *Let $\ell$ be an odd prime, and equip $\mathbb{F}_\ell^{2k}$ with a split symmetric bilinear form $(\cdot, \cdot)$. Suppose $V_X = \operatorname{rowspace}(A + XB) \subset \mathbb{F}_\ell^{2k}$ ($X \in \mathbb{F}_\ell$) is an affine 1-parameter family of maximal isotropic $k$-dimensional subspaces with $V_X \cap V_{X'} = \{0\}$ for all $X \neq X'$, and $\ell > k + 1$. Then **$k$ is even**. Conversely, for every even $k = 2m$, such a family exists.*

*Proof.* Since $O^+(2k, \ell)$ acts transitively on maximal isotropic subspaces, assume $V_0 = \langle e_1, \dots, e_k\rangle$ in a hyperbolic basis where the Gram matrix is $G = \begin{pmatrix} 0 & I_k \\ I_k & 0 \end{pmatrix}$. After row operations, $A = [I_k \mid 0]$ and $B = [C \mid D]$ for $k\times k$ blocks $C, D$. Isotropy of $V_X$ for all $X$ yields
$$(A + XB)G(A + XB)^\top = X(D^\top + D) + X^2(CD^\top + DC^\top) = 0,$$
so $D^\top = -D$ is **skew-symmetric**. Wherever $\det(I_k + XC) \neq 0$, $V_X$ is the graph of $f(X) = X(I_k + XC)^{-1} D$. Because $\det(I_k + XC)$ has degree $\le k$ and value $1$ at $X = 0$, and $\ell - 1 > k$, there exists $X_0 \in \mathbb{F}_\ell^\times$ with $\det(I_k + X_0 C) \neq 0$. Since $V_{X_0} \cap V_0 = \{0\}$, $f(X_0)$—and hence $D$—must be invertible. An invertible skew-symmetric $k\times k$ matrix exists over $\mathbb{F}_\ell$ if and only if $k$ is even. Conversely, for $k = 2m$, $C = 0$ and $D = \operatorname{diag}(J, \dots, J)$ with $J = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$ gives $V_X = \operatorname{graph}(XD)$, which is maximal isotropic and satisfies $V_X \cap V_{X'} = \{0\}$ for $X \neq X'$. $\square$

*(Why affine in $X$ is forced: the algorithm can evaluate $[a + bx]P = [a]P + [b]Q$ from $P, Q$ without knowing $x$, whereas quadratic dependence in $X$ would require $[x^2]P$.)*

Thus $E^4$ is the minimal abelian power admitting Kiltz's construction, and $E^6, E^{10}$ are impossible. Furthermore, lifting $V \subset \mathbb{F}_\ell^{2k}$ to the unimodular lattice $L_V = \ell^{-1/2}\{z \in \mathbb{Z}^{2k} : z \bmod \ell \in V\}$ (required by Kiltz Lemma 16.1 to be isomorphic to $\mathbb{Z}^{2k}$ so that $MM^\top = \ell I_{2k}$) reveals a sharp lattice-theoretic transition:

- **$2k \le 8$:** $L_V \cong \mathbb{Z}^{2k}$ automatically for *every* maximal isotropic $V$ (Hermite's constant $\gamma_n < 2$ for $n \le 7$; at $2k = 8$, $L_V$ is odd because $\|\ell e_1\|^2/\ell = \ell$ is odd, ruling out the even lattice $E_8$).
- **$2k = 12, 16$:** A random isotropic $V$ typically fails—in 20 random trials at $\ell = 13, 2k = 12$, $L_V \cong \mathbb{Z}^4 \oplus E_8$ occurred 14 times, odd min-2 unimodular lattices 5 times, and $\mathbb{Z}^{12}$ only once; at $2k = 16$, $\mathbb{Z}^{16}$ occurred 0/20 times. Only the block-diagonal family $V_X = \bigoplus_{b=1}^m V_X^{(b)}$ guarantees $L_V \cong \mathbb{Z}^{4m}$.
- **Cost invariance:** Crucially, the number $4$ never enters the frequency exponent: $N_f = (H_d+1)^g$ lives strictly in the inner digit table, and $k$ nested complete sums cost $D_*^{k-1} T$. Hence $\kappa = 2$ and $c = 2$ remain unchanged for every $E^{4m}$.

---

## 3. Concrete 256-Bit Costs: Why Kiltz's "$2^{87}$" Exceeds $2^{508}$–$2^{869}$ as Specified

Kiltz's Remark 1.3 notes that $\exp(2\sqrt{\ln\ell \ln\ln\ell}) \approx 2^{87}$ at 256 bits while warning that hidden constants are large. Because that number fueled immediate speculation that 256-bit ECC was nearly broken, we extract concrete operation counts for **Kiltz's explicitly specified algorithm** (using Theorem G.1's $J_0 = 2^r$ parity-class step) alongside an estimated upper-bound instantiation of $D_* = 2^{O(\sqrt{n})}$.

At $n = 259$ (256-bit $\ell$), Kiltz eq. (2.1) selects:
$$a = \lceil\sqrt{259}\rceil = 17,\quad d = \left\lceil\sqrt{\frac{4\cdot 259}{\lceil\log_2 259\rceil}}\right\rceil = 11,\quad g = \lceil 17/11\rceil = 2,\quad A_{\mathrm{rad}} = 256,\quad B = 65537,\quad Y = B^2 = 2^{32},$$
with $s = 2gd + d = 55$ original digit variables and $m = 2d = 22$ short-box variables ($d$ Fourier indices $j_i$ and $d$ reciprocal indices $k_i$ in App. D.4). Already before any hidden constants, integer rounding lifts the leading term from $87.47$ bits (asymptotic $L_q$) and $91.13$ bits ($2X_{259}$) to
$$E_{\mathrm{Kiltz}} = 2\log_2 Y + \frac{d}{2}\log_2 n = 64.00 + 44.09 = \mathbf{108.09\text{ bits}}$$
(leaving a $19.91$-bit budget below Pollard's rho; tuning $d = 9$ improves $E_{\mathrm{Kiltz}}$ to $100.08$ bits and the budget to $27.92$ bits; the continuous relaxation cannot exceed a $36.87$-bit budget).

### 3.1 Concrete Operation Counts for Kiltz's Written Algorithm

**Proposition 3.1 (Concrete Operation Counts for Kiltz's Written Algorithm at $n = 259$).** *Consider the algorithm explicitly specified by Kiltz (`2612.03048v1`, §2 & Appendices A–J), using Theorem G.1's $J_0 = 2^r$ parity-class averaging step. Independent of unspecified $O(\cdot)$ constants inside Appendices F–H (though not independent of replacing Theorem G.1 by a hypothetical sub-$2^r$ Gaussian routine), the algorithm at $n = 259$ has locked short-box depth $k \ge 8$, lattice rank $r \ge 429$, and satisfies:*
1. *(Frequency loop times Theorem G.1 parity classes, ignoring paths)* $N_f \cdot 2^r > \mathbf{2^{508}}$ operations ($2^{508.75}$, i.e., $\log_2 D_* \ge 400.6$ bits).
2. *(If all $2^m \cdot 3^{mk}$ endpoint/difference patterns are enumerated, without using $W_8$)* $2^m \cdot 3^{mk} \cdot 2^r > \mathbf{2^{729}}$ operations ($2^{729.95}$, i.e., $\log_2 D_* \ge 621.8$ bits).
3. *(If in addition the final cube uses the exact stalled App. E radius $W_8 \approx 81.5$)* $2^m \cdot 3^{mk} \cdot 82^m \cdot 2^r > \mathbf{2^{869}}$ operations ($2^{869.82}$, i.e., $\log_2 D_* \ge 761.7$ bits).

*Derivation (`B2`, `F7`).* Every quantity below follows directly from Kiltz Appendices A, B, D, E, G, and I:
1. **Precision floor locks $k \ge 8$.** In App. A, $H_d = \lfloor 11(4\cdot 65537)^2/12\rfloor = 6.299 \times 10^{10}$, giving $\log_2 B_* = s\log_2(1 + \lceil\sqrt{2(H_d+1)}\rceil) = 1{,}014.0$ bits. In App. I.1, the precision $P$ satisfies $P \ge 5 a_{\mathrm{tab}} P_f$ where $a_{\mathrm{tab}} \ge g + 1 = 3$ tables and $P_f = P_0 + \lceil\log_2 B_*\rceil + a_{\mathrm{tab}}\lceil\log_2 A_*\rceil + 12 \ge 3{,}856$, forcing $P \ge 57{,}840$ bits. Since $R \ge P$ and $B_0 = \max(J, A_1) \ge A_1 \ge 64J = 512 R^2$, we have $2B_0 \ge 1024 \cdot 57{,}840^2 > 2^{35}$, so $\lceil\log_2(2B_0)\rceil \ge 36$. Because $(3/5)^7 \cdot 36 > 1$ ($3^7 \cdot 36 > 5^7$), the stopping rule $(3/5)^k \lceil\log_2(2B_0)\rceil \le 1$ forces **$k \ge 8$**.
2. **Exact lattice rank.** By App. E, the unrestricted Gaussian lattice rank per frequency is
   $$r = s + m + 2mk \ge 55 + 22 + 2\cdot 22\cdot 8 = \mathbf{429},$$
   of which $352$ variables ($82.1\%$) come solely from the short-box reduction tower.
3. **Frequency and path counts.** App. B yields $N_f \ge (16(H_d+1))^2 = 2^{79.75}$ frequency tuples; multiplying by Theorem G.1's $J_0 = 2^r = 2^{429}$ parity classes gives (1). App. D.4 expands $2^m = 2^{22}$ endpoint choices and App. E expands $\prod_{i=1}^m H(y_i)$ into at most $3^m$ signed terms per level; if the written algorithm enumerates all $3^{mk} = 3^{176}$ patterns (rather than proving cancellations reduce the nonzero support), this gives $2^{22}\cdot 3^{176} = 2^{300.95}$ paths before any final ball enumeration, yielding (2). Finally, tightening Kiltz's loose bound $W' = \lceil 40 W^{3/5}\rceil$ (which is an upper bound on the next radius, so its iterated values $W_8 \le 2\cdot 41^{5/2} \approx 21{,}527$ cannot be used as lower bounds on the true ball radius) to the exact even-ceiling App. E recurrence (`F7` §3.1) stalls at $W_8 \approx 81.5$; the final ball $\|u\|^2 \le m W_8^2$ then contains $\{0, \dots, 81\}^m$ ($82^{22} = 2^{139.87}$ points), yielding (3). *(Caveats: the $3^{mk}$ factor assumes full pattern enumeration, and the $2^{429}$ factor is specific to Theorem G.1's written parity-class step—replacing Theorem G.1 by a $2^{cr}$ or polynomial-time Gaussian routine for structured $Q$ would replace $429$ by $429c$ or $0$.)* $\square$

### 3.2 Upper-Bound Anatomy and the 13-Term Non-Gaussian Wall

To identify which parts of $D_*$ dominate, `B2` instantiated every unspecified $O(\cdot)$ term in Kiltz Lemma 2.1 and Appendices A–J using explicit (generous) constants ($c_D = 8$, $c_F = 6 \implies c_G = 14$, $h' = 12$, $L_w^{10}$ arithmetic). Because these choices are modeling assumptions rather than theorem-grade extractions (`B2` §8), the resulting figure—$\log_2 D_* \le 16{,}991$ bits ($1056\sqrt{n}$; total $17{,}099$ bits at $n=259$, crossing rho only at $n \approx 4.55 \times 10^6$ bits; literal §15 grid over $p \approx 70{,}000$ parameters $\approx 4.0 \times 10^7$ bits)—is an *estimated instantiation*, not a sharp upper bound.

Crucially, however, breaking down the core bound exposes a structural wall (`F7` §7.2):

| Component of estimated $\log_2 D_*$ at $n = 259$ | Bits | Share / Budget ($\times 19.91$) |
|---|---:|---:|
| Gaussian evaluation $2^{14r}$ ($r=429$) + workspace scan | $12{,}012$ | $70.7\%$ ($603\times$) |
| Short-box path count $N_p$ | $718.5$ | $36.1\times$ |
| Generator period $b-1$, nodes, §23 calls, §15 markings, monomials (5 terms $\approx 557$–$564$ each) | $2{,}793.5$ | $140.3\times$ |
| Polynomial arithmetic $L_w^{10}$, chart tuples $4^{4s}=4^{220}$, algebra rank $(4!)^s = 24^{55}$ | $1{,}174.4$ | $59.0\times$ |
| Remaining 4 terms (freq. poly overhead $87.9$, $N_G$ $117.2$, aux primes $39.1$, extra balls $48.2$) | $292.4$ | $14.7\times$ |
| **Total core (13 non-Gaussian terms without $N_p$)** | **$16{,}991$ ($4{,}261$)** | **$853\times$ ($214\times$)** |

Even with a **completely free Gaussian sum** and **no short-box tower**, the remaining 12 algebraic-geometry residual terms total $4{,}261$ bits ($K \approx 265$), and *every single term* (smallest: $39.1$ bits) exceeds the entire continuous $36.9$-bit budget. Reaching $< 2^{128}$ at 256 bits therefore cannot come from constant-shaving or faster Gaussian evaluation alone: it requires rebuilding the complete-sum evaluation without the nodal-deformation / $\mathbb{P}^{255}$ / auxiliary-prime CRT machinery.

---

## 4. The Single Surviving Asymptotic Lever: Parameterized Complexity of Incomplete Box–Gauss Sums

With $\kappa = 2$ pinned on the frequency side (§2.2–2.3), the only remaining asymptotic lever inside the Zhang–Kiltz paradigm is the $n^{d/2}$ interval-expansion factor ($\beta = 1/2$, Kiltz Theorem C.1 / Zhang Theorem `windows`). Abstracting this step isolates a clean computational problem of independent complexity-theoretic interest:

> **Problem ($\mathrm{BoxGauss}(d, L, N, M)$).** Given a rational symmetric positive-definite $d\times d$ matrix $G$, a rational quadratic polynomial $Q : \mathbb{Z}^d \to \mathbb{Q}$ of period $N$ ($Q(x + v) \equiv Q(x) \pmod 1$ for $v \in N\mathbb{Z}^d$), an integer box $B = \prod_{i=1}^d [a_i, a_i + L_i)$ with $L_i \le L$, and precision parameter $M$, compute
> $$S = \sum_{x \in B \cap \mathbb{Z}^d} e^{-\pi x^\top G x}\, e(Q(x)), \qquad e(t) := e^{2\pi i t},$$
> to additive error $2^{-M}$.

Zhang's Theorem `windows` solves $\mathrm{BoxGauss}$ in time $2^{O(d\log\log(n+4))} U(L)^d \operatorname{poly}(\log L, \log N, M)$ where $U(L) := 1 + \log_2(2L) + \log_2(n+2)$—placing $\mathrm{BoxGauss}$ in **$\mathrm{XP}$** parameterized by $d$. At Kiltz's parameters ($\log_2 L \sim X_n/2$), $U(L)^d = n^{d/2} D_*$.

**Consequence for ECDLP.** If $\mathrm{BoxGauss} \in \mathbf{2^{O(d)}\operatorname{poly}(\log L, \log N, M)}$ (single-exponential **$\mathrm{FPT}$** in $d$), then $\beta \to 0$; choosing $d = a = \lceil\sqrt{n}\rceil$ and $g = 1$ collapses worst-case ECDLP from $L_q[1/2, 2]$ to **$2^{O(\sqrt{n})}$** (leading constant $c = 0$).

### 4.1 Completeness, Exact #ETH Exponent at $L = 2$, and the Compression Barrier

When $L_i$ is a multiple of $N$ in every coordinate (the *complete* periodic sum), $\mathrm{BoxGauss}$ is solvable in $\operatorname{poly}(d, \log L, \log N, M)$ time (Cai–Chen–Lipton–Lu; Bu–Koh Thm. 7), and any complete coordinate can be eliminated in polynomial time by completing the square. Likewise, diagonal/block-diagonal $(G, Q)$ factorize into 1-D sums solvable in $\operatorname{poly}(\log L, \log N, M)$ time (Hiary). Hardness therefore lives strictly in the **incomplete, coupled regime $1 < L < N$**.

**Theorem 4.1 (Unparameterized Completeness).** *$\mathrm{BoxGauss}$ (with $d$ part of the input) is $\mathrm{FP}^{\#\mathrm{P}}$-complete (hardness relative to Montanaro Prop. 6 and Bu–Koh Thm. 16).*

*Proof.* *(Upper bound)* Write $B \subseteq \{0, 1\}^m$ ($m = d\lceil\log_2 L\rceil$) via the binary expansion of the box coordinates, and set $K = M + m + 4$. Because $G(y) \ge 0$ and $Q(y)$ are rational of bit length $\operatorname{poly}(\text{input})$, standard range reduction and truncated Taylor series for $\exp$, $\cos$, and $\sin$ compute dyadic rationals $\tilde{r}(y), \tilde{\imath}(y) \in 2^{-K}\mathbb{Z} \cap [-1, 1]$ satisfying $|\tilde{r}(y) + i\,\tilde{\imath}(y) - w(y)| \le 2^{-K}$ in deterministic $\operatorname{poly}(m, K)$ time. Decomposing $\tilde{r}(y) = \tilde{r}^+(y) - \tilde{r}^-(y)$ (and similarly $\tilde{\imath}(y)$) into nonnegative parts in $[0, 1]$, each binary bit $\mathrm{bit}_j(\tilde{r}^\pm(y)) \in \{0, 1\}$ ($0 \le j \le K$) is a deterministic polynomial-time predicate of $(y, j)$. Hence $\sum_{y \in B} \tilde{r}^\pm(y) = \sum_{j=0}^K 2^{-j} \#\{y \in B : \mathrm{bit}_j(\tilde{r}^\pm(y)) = 1\}$ reduces to $K + 1$ queries to $\#\mathrm{P}$ (and similarly for $\tilde{\imath}^\pm$), approximating $S$ within $2^m \cdot 2^{-K} < 2^{-M}$ in $\mathrm{FP}^{\#\mathrm{P}}$.  
*(Hardness & Linear-Size Reduction)* Let $\Phi$ be a 3-CNF on $n$ variables with $m = O(n)$ clauses, computed by a classical circuit $C$ of $s = O(n)$ gates. By Montanaro (arXiv:1607.08473, Props. 1 & 6), reversible simulation of $C$ with Toffoli gates conjugated by Hadamards produces a degree-$3$ Boolean polynomial $f_C$ on $N_1 = O(n)$ variables with **$O(n)$ cubic monomials** whose gap $\mathrm{gap}(f_C) = \sum_{x \in \mathbb{F}_2^{N_1}} (-1)^{f_C(x)}$ determines $\#\Phi$. By Bu–Koh (CMP 390 (2022), Thm. 16), replacing each $CZ$ and $CCZ$ gate by an $O(1)$-size $\{H, CS\}$ IQP gadget produces an aperiodic quadratic form $f$ on $N_2 = O(n)$ variables such that $\mathrm{gap}(f_C)$ is a known scalar multiple of the pure half-Gauss sum $Z_{1/2}(2, f) = \sum_{x \in \{0,1\}^{N_2}} i^{f(x)}$. Finally, to introduce a positive-definite Gaussian weight without altering the integer-lattice value $Z_{1/2}(2, f) \in \mathbb{Z}[i]$ (note that $e^{-\pi\varepsilon |x|^2}$ is positive real and *cannot* be absorbed into a unit phase!), set $G = \varepsilon I_{N_2}$ with $\varepsilon = 2^{-(2N_2+4)}$ and $M = 2$: on $\{0,1\}^{N_2}$, $|e^{-\pi\varepsilon |x|^2} - 1| \le \pi\varepsilon N_2$, so
$$\big|S(\varepsilon I_{N_2}) - Z_{1/2}(2, f)\big| \le \pi \varepsilon N_2\, 2^{N_2} < \tfrac{1}{4},$$
and rounding recovers $Z_{1/2}(2, f)$ exactly. The resulting $\mathrm{BoxGauss}$ instance has $d = N_2 = O(n)$, $L = 2$, $N = 4$, $M = 2$, and bit length $O(n)$. $\square$

**Theorem 4.2 (Exact #ETH Complexity at $L = 2$).** *Assuming #ETH (that $\#\mathrm{3SAT}$ on $n$ variables and $O(n)$ clauses requires $2^{\Omega(n)}$ time), $\mathrm{BoxGauss}$ requires time $2^{\Omega(d)}$ even on instances with $L = 2, N = 4, M = O(1)$. Combined with brute force ($2^d$), the complexity at $L = 2$ is **$2^{\Theta(d)}$**.*

*(This tightens the naive $\Omega(d^{1/3})$ bound one obtains from charging Bu–Koh for a generic dense cubic with $O(n^3)$ monomials.)*

Crucially, Theorem 4.2 does **not** refute the FPT target $2^{O(d)}\operatorname{poly}(\log L, \log N, M)$, because $L = 2$ already has brute-force cost $2^d$. To refute $2^{O(d)}\operatorname{poly}(\log L)$ under #ETH, one must compress $n$-variable $\#\mathrm{3SAT}$ into $d = o(n)$ box coordinates of larger side $L$. Our next result pins down the exact limit of any such compression.

**Theorem 4.3 (The Compression Barrier).** *Let $\mathcal{R}$ be a polynomial-time reduction mapping $\mathrm{BoxGauss}(d, L=2, N=4, M=2)$ to $\mathrm{BoxGauss}(d', L', N', M')$ of bit length $n' = \operatorname{poly}(d)$. If*
$$d'\,\log_2\!\big(1 + \log_2(2L') + \log_2(n'+2)\big) = o(d),$$
*then #ETH fails. In particular, $d'\log\log L' = \Omega(d)$ is necessary.*

*Proof.* Running Zhang's Theorem `windows` on $\mathcal{R}$'s output runs in time $2^{O(d'\log\log(n'+4))} U(L')^{d'} (n')^{O(1)} = 2^{o(d)}$, which by Theorem 4.2 decides $\#\mathrm{3SAT}_n$ in $2^{o(n)}$ time, contradicting #ETH. $\square$

**Corollary 4.4 (Where Hardness Lives, and What Naive Compression Cannot Do).**
1. *Degrading hardness of digit-compressed half-Gauss sums:* For the family $L = N/2$, $N = 2^k$, $d = n/(k-1)$, Theorem `windows` runs in $2^{O(n\log(k + \log n)/(k-1))}$, which is $2^{o(n)}$ whenever $k = \omega(\log\log n)$. Under #ETH, these instances **cannot** be $2^{\Omega(n)}$-hard.
2. *Kronecker obstruction to tight digit packing:* Packing $n = dk$ bits into $d$ base-$2^k$ digits $y_a = \sum_{j<k} 2^j b_{aj}$ pulls a quadratic phase $Q(y)$ back to a bit-level coefficient matrix $M = A \otimes vv^\top$ ($v = (1, 2, \dots, 2^{k-1})$)—covering only an $N^{-\Theta(n^2)}$ fraction of quadratic phases and failing to represent even the single monomial $x_1 x_2$.
3. *The exact open target:* Brute force beats Zhang's algorithm whenever $L \lesssim \log_2 n + \log_2\log_2 n + 2$, whereas hardness is proved only at $L = 2$: **the two regimes never meet**. The sharpest possible refutation of $2^{O(d)}\operatorname{poly}(\log L)$ under #ETH is a reduction $\#\mathrm{3SAT}_n \to \mathrm{BoxGauss}$ with **$d = \Theta(n/\log\log L)$** (e.g., $d = \Theta(n/\log\log n)$ at $L = \operatorname{poly}(n)$), which would simultaneously prove $(\log L)^d$ optimal. Conversely, an unconditional $(\log L)^{\Omega(d)}$ lower bound implies $\mathrm{FP} \neq \#\mathrm{P}$ (by Theorem 4.1).

### 4.2 Quantitative Obstructions on the Algorithmic Side

On the constructive side, `F2` analyzed all five natural candidate routes to $2^{O(d)}\operatorname{poly}(\log L, \log N, M)$ and identified quantitative obstructions for each:

1. **Multivariate Hiary / Poisson summation:** For a smoothed box with $G = gI$, $L \asymp M$, and $B = A/N$ having eigenvalues $\mu_i M \gg 1$, the exact Fourier transform of $e^{-\pi u^\top G u} e(u^\top B u) = e^{-\pi u^\top (G - 2iB) u}$ is
   $$\int_{\mathbb R^d} e^{-\pi u^\top (G - 2iB) u}\, e(-\xi\cdot u)\,du \;=\; \big(\det(G - 2iB)\big)^{-1/2}\, e^{-\pi \xi^\top (G - 2iB)^{-1} \xi},$$
   whose dual Gaussian has covariance $\operatorname{Re}(G - 2iB)^{-1} = (G + 4B G^{-1} B)^{-1}$, giving an exact primal-to-dual point-count ratio
   $$\frac{N_{\mathrm{du}}}{N_{\mathrm{pr}}} \;\ge\; |\det(2B)| \qquad (\text{exact at balanced scaling}).$$
   In $d = 1$, reducing $b \bmod 1$ enforces $|b| \le 1/2$, i.e. $|\det(2B)| = 2|b| \le 1$ (contraction; Hiary's symmetry $b \in [0, 1/4]$ gives $2b \le 1/2$). In $d \ge 2$, $\det(B + S)$ is not invariant under integer symmetric shifts $S \in \mathrm{Sym}_d(\mathbb{Z})$, and for random dense symmetric $B \bmod 1$, $|\det(2B)| = 2^m |\det B|$ grows super-exponentially like $(m/12e)^{m/2}$ (measured medians across 100 trials mod $2^{19}$, sampling noise $\approx\times 1.5$, `scripts/W8_BGS1_q_structure/medians_2b.py`: $0.18$ at $m=8$, $64$ at $m=32$, **$1.9 \times 10^6$ at $m=48$**). Worse, even when $|\det(2B)| < 1$, the step is **not class-preserving**: the Fourier transform of a product of 1-D bumps times a coupled Gaussian is a convolution of 1-D transforms with a coupled Gaussian, destroying product structure after one step.
2. **Discrete integration by parts (Lasserre face recursion):** Continuous polynomial-times-Gaussian box integrals admit $2^{O(d)}$ face-lattice recursion (Zhang `2612.01628v2` Lemma `lem:moments`) because $\partial_i e(Q) = 2\pi i(\text{linear}) e(Q)$ closes on polynomial moments. In the discrete setting, $\Delta_i e(Q) = e(Q)(e(\Delta_i Q) - 1)$ multiplies by a period-$N$ trigonometric function; expanding it costs $N^d$ modes, and Euler–Maclaurin's remainder *is* the Poisson dual sum.
3. **Constant-depth shell recursions & rank doubling:** In Zhang's short-box Lemma (`lemma:short`), balancing $\|e\|^2 \lesssim m T^3$ against $\|w\|^2 \lesssim m W^2/T^2$ fixes $T \asymp W^{2/5}$ and $W' \asymp W^{3/5}$—so contraction exponent $3/5$ is optimal in this family ($\Omega(\log\log B_0)$ depth). A one-shot shell encoding of a box of side $B$ requires degree $H_{\min} \ge B/2$ (measured $H_{\min}/B \to 0.48$ at $A=40$), recovering brute force $B^m$. Finally, both rank doubling and Theorem `gaussian`'s single-recursive-child Gram trick rely on translation invariance of a subgroup ($\mathbb{Z}^s$ or $(\mathbb{Z}/N)^m$), which fails for a box (measured relative error $1.0$).

**What remains genuinely open:** (i) Kiltz's *actual* phase matrix $Q$ is structured (built from elliptic-net bilinearities along a base-$B$ digit chain), not a random dense symmetric matrix; its actual $|\det(B+S)|$ and symplectic reduction remain untested. (ii) Kiltz Prop. 17.1 needs only a *zero vs. non-zero* decision on $\mathbb{F}_r^4$, not $591{,}283$-bit exact evaluation—opening the door to randomized or low-precision zero-testing. *(v2.0: both sub-questions are now closed — BG-S1 shows the $|\det(2B)|$ blow-up persists on Kiltz's structured $Q$, and BG-S2 shows exact evaluation needs $M_{\min} = \Omega(\ell)$ bits; §8.3.)*

---

## 5. Independent Verification: Lean 4 `Sqrt12` Kernel Check and Empirical Audit of Kiltz

### 5.1 Rescuing and Kernel-Checking Zhang's Unannounced `Sqrt12` Lean Tree

Zhang's repository contains two distinct Lean 4 artifacts whose public status was inconsistent:

- The published 508-module `ec-dlog-lean` (re-checked by external kernels Nanoda and con-leche) proves `∃ c : ℝ, 0 < c ∧ SearchAt c` for a different algorithm, with an unconstrained existential compiler constant $c = 2\max(1, k)$.
- The published `ec-dlog-sqrt12` README (`README.md:33`) and preprint (`cost.tex:176–177`) explicitly state that the explicit $\sqrt{12}$ constant has *no* end-to-end formal verification. Yet sitting unannounced inside the repository was an 85-module, 134,645-line directory (`Sqrt12/`, 3,647 lemmas/theorems, zero `sorry`, zero custom `axiom`, zero `native_decide`/`unsafe`) claiming to discharge both the `Schedule` and `LocalTape` confinement hypotheses directly against the unmodified `ECSolve.Specification` (SHA-256 `6731d092…`), with no shipped `.olean`s or build logs.

**Build defect and repair (`B6`, `C1`).** As shipped, `build_sqrt12.sh` fails immediately: the closure of `Sqrt12.Theorem12` requires **12 `ECIdentity.*` modules absent from the v1 `ec-dlog-lean` tree**—10 located only in the older `ec-dlog/formal/ECIdentity/` (`Balanced`, `Cone`, `Doubling`, `Gram`, `LatticeBudget`, `Poisson`, `Residue`, `Sector`, `Shell`, `Window`) and 2 located only in `ec-dlog/research/` under non-matching module paths (`HalfGrid.lean`, `ShortWindow.lean`, imported as `ECIdentity.HalfGrid` and `ECIdentity.ShortWindow`).

Copying those exact 12 files (SHA-256 hashes recorded in Appendix A) into `formal/ECIdentity/` of a clean build copy and compiling under the pinned toolchain (`leanprover/lean4:v4.30.0-rc2`, Mathlib rev `5450b53e5ddc75d46418fabb605edbf36bd0beb6`, 547-module total closure) yields:

- **Clean build:** `lake build Sqrt12` with `-DwarningAsError=true` — **85/85 modules built, 0 warnings, exit 0** (32m45s wall time on 10-core Apple Silicon).
- **Fresh kernel replay:** `lake env leanchecker --verbose --fresh Sqrt12.Theorem12` — **exit 0** (10m42s clean replay of the full 547-module closure from an empty environment).
- **Axiom check (`Sqrt12/Audit.lean`):** All three closed top-level theorems—`theorem_1_2_order_and_search : OrderAndSearchAt √12`, `theorem_1_2_search : SearchAt √12`, and `theorem_1_2_all_fields : AllFieldsAt √12`—depend strictly on `[propext, Classical.choice, Quot.sound]`.

**Scope caveats (`B6`).** Kernel acceptance establishes mathematical validity of the formal statement, with four explicit limitations: (i) the overhead constant `C_pair` ($D_* = 2^{C_{\mathrm{pair}}\sqrt{n}}$) and 176 machine components are noncomputable `Classical.choose` terms—the proof yields no explicit numeral for $D_*$ and no written-down Turing machine; (ii) the `rate` predicate's convergence clause is met by padding the clock from below with $\lceil \exp(\sqrt{12}\,\mathrm{lScale}(q))\rceil$ (legitimate since `SearchAt` only requires halting within $t(q)$); (iii) specification fidelity—that `CurveInput`, `correct`, and `SearchAt` faithfully encode ECDLP—remains human-reviewed only; and (iv) **none** of this covers Kiltz's $c = 2$ preprint or Zhang's research supplement (`FourSevenths.lean` formalizes only 17 local finite-algebra lemmas).

### 5.2 Empirical Audit of Kiltz §16–§21 and Unaudited Surface

Using complex uniformization ($E = \mathbb{C}/(\mathbb{Z} + \tau\mathbb{Z})$, 50-digit `mpmath`), `F6` independently tested all 19 core algebraic claims in Kiltz §16–§21 (Lemma 16.1 via independent Hermite lattice enumeration without supplying $M$; uniqueness of the 8 norm-$\ell$ vectors; Prop. 17.1 zero criterion across 7,927 torsion grid points; Thm. 19.1 nested-sum composition; §21 hyperplane enumeration, CRT polynomial recovery, and gcd extraction of $X - x$, including the $h = 3$ degenerate branch). **All 19/19 checks passed.**

*Numerical conditioning finding (`F6` §3).* At $\tau = i$, nonzero values of $S_V(Z)$ scale as $q^{k_0}$ ($q = e^{-\pi} \approx 0.0432, k_0 \approx 0.9\ell$) while individual summands are $O(1)$: by $\ell = 37$, nonzero values drop to $8.6 \times 10^{-48}$, collapsing into 50-digit rounding noise and causing catastrophic misclassification. Switching to $\tau = 0.2i$ ($q = 0.533$) restores $>40$ orders of magnitude separation between zeros ($\le 6.2 \times 10^{-48}$) and nonzeros ($\ge 2.1 \times 10^{-8}$ at $\ell = 41$). This $\tau$-sensitivity is directly relevant to any low-precision zero-testing investigation.

*Unaudited surface in Kiltz.* `F6` set all small-point theta frames ($\varepsilon, \rho, \tau_t$) to $1$ and worked strictly in characteristic $0$. Consequently, **Kiltz §4–§15 (algebraic geometry & specialization grid), §18 (Lemma 18.1 frame coherence), reduction mod $p$ of Prop. 17.1, and §23 (Las Vegas order handling & CRT schedule) remained unaudited at the time of `F6`** (all audited in §8.1, v2.0: no surviving gap), and no Lean formalization of Kiltz exists.

---

## 6. Auditing Zhang's Smooth-Order Subfamily Supplement

Attached to Zhang's preprint is a collection of Chinese research notes (`supplement/research/`) claiming sub-$L[1/2]$—even sub-$L[1/3]$, $L_q[16/49, O(1)]$—bounds on large subfamilies of curves (`nested-blocks`, `dense-blocks`, `three-quarter`, `invariant-sampling`, `polynomial-blocks`). Because these notes are easily misread as establishing an "average-case" or "positive-density" sub-$L[1/3]$ break of ECDLP, we summarize our end-to-end audit (`G1`–`G10`, `H1`–`H5`):

1. **What the algorithm actually is (the classical pipeline).** Every density note executes the same three steps: (i) restrict to curves whose group order $N = \#E(\mathbb{F}_q)$ is **$2^b$-smooth**; (ii) split $N$ into blocks $\le 2^b$ via `pair-sampling`—a **derandomized Lenstra (1987) ECM** procedure using auxiliary curves modulo unknown prime factors $\ell \mid N$; (iii) apply **Pohlig–Hellman (1978)** block merging (`cyclotomic-blocks`) with Zhang's $L_\ell[1/2]$ subgroup solver on each leaf block.
2. **Comparison to the classical baseline.** Heuristically (under the Canfield–Erdős–Pomerance smoothness heuristic in Hasse intervals), for *any* $\alpha \in (0, 1)$, there are $q^{1-o(1)}$ curves with $L_q[\alpha, 1]$-smooth order on which 1978 Pohlig–Hellman + trial division + BSGS already runs in deterministic time $L_q[\alpha, O(1)]$ (even quasipolynomial $\exp((\log\log q)^2)$). For positive density, Harman (1999) unconditionally proves a positive proportion of Hasse-interval orders are $q^\beta$-smooth for every strict $\beta > \frac{1}{4\sqrt{e}} \approx 0.15163$; given a factorization of $N$ (e.g. via heuristic ECM/NFS), Pohlig–Hellman + Kiltz $L_\ell[1/2, 2]$ gives any fixed $c > e^{-1/4} \approx 0.7788$ (and $\rho(2) \approx 30.7\%$ of curves have $P^+(N) \le \sqrt{q}$, giving $c = \sqrt{2}$)—beating every **every-field** positive-density constant in the supplement ($c > 1.3489$ under `(Z)`), though **not** `invariant-sampling`'s almost-all-prime-field positive-density row (which achieves any fixed $c > 0$ under `(Z)`).
3. **What is genuinely new—and what is not.** The supplement's genuine contribution is narrower and purely theoretical: it makes the smooth-order route **unconditional (no RH/GRH or smoothness heuristic), deterministic, and polynomial-space**, by combining a new short-interval smooth-number proof (`four-sevenths`, audited in `G1` as sound modulo Ford 2002 Thms. 2–3 and Lemma 5.1) with two-layer derandomized ECM and Zhang's $L_\ell[1/2]$ subgroup solver. Because `four-sevenths` yields $L_q[4/7]$-smoothness (where classical PH + BSGS only gives $L_q[4/7] > L_q[1/2]$), Zhang's $L_\ell[1/2]$ solver drops the subgroup step to $L_q[2/7]$ while two-layer derandomized ECM sets the bottleneck at $L_q[(4/7)^2] = L_q[16/49]$. Crucially:
   - **Density is zero:** $q\exp(-O(L^{3/7}l^{11/7}))/(2q) \to 0$ (rigorously via Rankin-type upper bounds as in `smooth-part` §3). No claim in the corpus is both sub-$L[1/2]$ and positive-density—not even under RH. The positive-density claims (`invariant-sampling`, `hasse-products` A2, `three-quarter` B2) are all still $L[1/2, c]$, conditional on the fixed-width zero-free band `(Z)` (Quasi-RH) — an unrefereed hypothesis in v1.0, now a theorem (§8.4: the OpenAI quasi-Riemann-Hypothesis preprints, $\Re s > 7/8$) — and have Dickman-heuristic density at most $0.1007$ combined ($\le 9.2 \times 10^{-6}$ for $c < 1.35$).
   - **Thresholds are structural and galactic (`H3`):** Optimizing `four-sevenths` lowers its engine threshold from $L = \ln P \ge 10^{27.5}$ to $L \ge 10^{17.35}$ (a $10^{17.51}$-bit field) via the exact window $L_* = (6\cdot 10^{16})^{2/3} k_0^{7/3}\log L$ ($k_0 = 69$); the two-layer `nested-blocks` §2 claim ($L_q[16/49]$) requires $L \ge \mathbf{10^{29.86}}$ as written ($10^{27.24}$ sharpened).
   - **No cryptographic impact on standard curves (`H2`, `H5`):** P-256, P-384, and secp256k1 have prime order and Curve25519 has $N = 8\ell$ ($\ell$ prime); all four fail every non-vacuous check (passing `nested-blocks`/`dense-blocks`/`polynomial-blocks` at $n=259$ only vacuously because their bit thresholds exceed $259$). Because isogenies preserve $N$, no upgrade to worst case is known.
   - **Residual gaps & audit hygiene:** Even the unconditional claims depend on handwritten `orders.tex` Cor. row 2, a 4-line unproved $A = 1000$ amplification sketch (`G2` G4), assumed Granville–Soundararajan Prop. 2.2 (`G7`), and a repairable citation slip at `nested-blocks` line 105 (citing `hasse-products` §6 instead of `smooth-part` §6). Finally, an apparent counterexample reported by subagent `G10` in `large-pairings` §5 turned out on re-audit (`H4`) to be a false positive (`G10` counted raw directions of $V_\ell$ rather than directions satisfying $\tau_\ell(V_\ell, A_\ell) = 1$, under which $\le 2$ directions holds sharply across 933 tested cases)—illustrating the necessity of adversarial re-verification in AI-assisted audits.

---

## 7. Open Problems Toward a Genuine Cryptographic Breakthrough

Our analysis draws a sharp line between dead ends (Lemma A.1 support, Fourier table sparsity, $E^{2k}$ complete sums, smooth-order thresholds) and the five genuinely open questions that could yield either a worst-case asymptotic breakthrough ($c < 2$ or $\alpha < 1/2$) or a practical 256-bit attack:

1. **Parameterized complexity of $\mathrm{BoxGauss}(d, L, N, M)$ for $L \gg \log n$.** Settle whether $\mathrm{BoxGauss}$ admits a $2^{O(d)}\operatorname{poly}(\log L, \log N, M)$ algorithm (yielding $2^{O(\sqrt{n})}$ worst-case ECDLP) or admits a `#3SAT_n → BoxGauss` reduction with $d = \Theta(n/\log\log L)$ under #ETH (proving $(\log L)^d$ optimal). Independently, test whether **Kiltz's structured phase matrix $Q$** evades the random-matrix $|\det(2B)|$ blow-up of §4.2, and whether **randomized / low-precision zero-testing** for Prop. 17.1 (exploiting the $\tau = 0.2i$ separation of §5.2) can collapse the $M \approx 5.9\times 10^5$-bit precision floor and the $k = 8$ short-box tower. *(v2.0: the zero-testing and structured-$Q$ sub-questions are closed — $M_{\min} = \Omega(\ell)$ and the $|\det(2B)|$ blow-up stands (BG-S1/BG-S2, §8.3); the $2^{O(d)}$-versus-#ETH question at $L \gg \log n$ remains open.)*
2. **Complete audit and de-nodalization of Kiltz `2612.03048v1`.** Verify §4–§15, §18 non-trivial frame coherence, mod-$p$ reduction of Prop. 17.1, and §23; then test whether the verified §16–§21 skeleton ($E^4$ isotropic plane $V_X$, complete sum $S_V(Z)$, hyperplane recovery) can be evaluated directly over $\mathbb{F}_q$ or $\mathbb{Z}_p$ without nodal degeneration, $\mathbb{P}^{255}$ embeddings, or $2^{564}$-bit CRT primes. *(v2.0: the audit is complete — no surviving gap, §8.1. KS-2 blocks direct $\mathbb F_q$/$\mathbb Z_p$ evaluation: the operator $A$ needs a point $\tilde P \in E[\ell^2]$ with $[\ell]\tilde P = P$, whose field of definition has degree $\ell$ (up to $\ell^2$), and the displayed sum has $|V| = \ell^2$ terms. KS-SPINE reduces Call 1 to four factorwise 1-D Tate expansions inside the digit chain; only bypassing §4–§15 for Call 2's indecomposable 4-fold $A_1 = E^4/K_U$ remains open.)*
3. **Escaping the covering barrier via analytic box-sum relation harvesting for Semaev index calculus.** For fixed small $m = 3, 4, 5$, $\mathrm{BoxGauss}$ in dimension $m = O(1)$ is *already* polynomial time $(\log L)^m$ via Zhang's Theorem `windows`—it does not require solving large-$d$ BoxGauss! Moreover, for $m = 3$, Semaev's summation polynomial $S_3(x_1, x_2, x_R)$ is **strictly quadratic** in the elementary symmetric variables $(e_1, e_2) = (x_1 + x_2, x_1 x_2)$. Can analytic box-sum or character-sum machinery detect relations $P_1 + \dots + P_m = R$ inside an interval factor base $x(P_i) \in [0, B]$ ($B = p^{1/m}$)—specifically, encoding curve membership $\chi(x_i^3 + Ax_i + B_{\mathrm{crv}}) = +1$ and integer squareness $e_1^2 - 4e_2 = \square$—in $o(B)$ (or $o(B^{m-2})$) time? *(v2.0: closed — the $m=3$ bridge fails: rank-1 quadratic, squareness, $\Theta(B^2)$ zero-detection (IX-1, §8.3).)*
4. **Orthogonal prime-field architectures.** Test whether a separable endomorphism or Serre–Tate $p$-adic lift can replace the purely inseparable degree-$s \ge p$ Frobenius graph in Zhang's `frobenius-graphs` $(p+m)^{O(1)}$ algorithm over $\mathbb{F}_p$, and whether Kummer/Edwards **arithmetic** tensor networks improve upon Akshima et al.'s generic Boolean tensor-network contraction. *(v2.0: closed — separable endomorphisms cannot bypass $s \ge p$ (CP-2(a)) and the Schmidt rank is maximal (BG-TN), §8.3.)*
5. **Near-term deployed targets outside prime-order ECC.** Evaluate concrete crossovers for hybrid STNFS + theta-sum attacks on pairing-friendly curves (BN254, BLS12-381) and smooth-order attacks on unknown-order class groups (where group orders cannot be chosen prime). *(Note: Zhang's Dec 14 binary-field preprint `P2` concerns multiplicative-group DLP in $\mathbb{F}_{2^n}^\times$ with a large polynomial exponent $n^{9.66+o(1)}$—it does not target ordinary binary curves such as NIST B-283/K-283 and is not a near-term deployed benchmark.)* *(v2.0: closed — no impact on pairing curves, binary curves or class groups (NT-1, NT-2, NT-3, §8.3).)*

---

## 8. Post-Publication Audit (v2.0, December 21, 2026)

After the December 20 release, two further audit waves (waves 8–9 of the ledger; 66 subagent runs across the nine-wave campaign) re-examined Kiltz's proof, re-ran the cost accounting with the true triple-sum tensor, tested and closed the remaining worst-case speedup routes, and re-audited Zhang's smooth-order supplement after the OpenAI quasi-Riemann-Hypothesis preprints. This section records the outcome. All claims are backed by the ledger (`ledger/WAVE8-SYNTHESIS.md`, `ledger/WAVE9-SYNTHESIS.md`, `ledger/FINDINGS.md`, and the two `*-FINDINGS-FOR-REVIEW.md` files) and by the scripts in `scripts/W8_*`, `scripts/W9_*`, and `scripts/JW1_joint_windows/` — all in the companion repository `https://github.com/aimathpapers/ecdlp-l-half-barriers-2026` (also listed in Appendix A.3).

### 8.1 Kiltz's proof (§4–§23): no surviving mathematical gap

An independent audit of Kiltz's `2612.03048v1` — §4–§15 (nodal degeneration, HNF spine), §18 non-trivial frames, mod-$p$ reduction (Prop. 17.1), §23 descent/recovery — found the algebra passing 69/69 checks and no surviving mathematical gap, modulo standard cited AG/Siegel/Nullstellensatz theorems. Two reported "gaps" were resolved:

- **The "level mismatch" (G1) was a false positive.** Kiltz does not apply Theorem 3.2 to $N = ([\ell]^*L_E)^{\boxtimes 4}$: §19 pulls back along $[\ell]$ to the principal polarization $L_E^{\boxtimes 4}$ ($N = 4$, $b = 256$, $\delta = 6144$). Both calls to Theorem 3.2 have principal polarization and level 4. (The claim arose from a PDF text-extraction artifact: the calligraphic bundle $\mathcal L = L^N$ was read as $L$.)
- **The §9 monomial count (G2) is not an asymptotic gap but a large undercount of $D_*$** — see §8.2.

Given Kiltz's disclosure that most of the manuscript was drafted by an AI and unchecked by a human, this audit is offered as the first systematic section-by-section audit (modulo standard cited AG, Siegel-modular-form, and effective-Nullstellensatz theorems).

### 8.2 Where the cost actually is: the triple-sum tensor and §15 at runtime

`B2` (§3) instantiated Kiltz's unspecified $O(\cdot)$ terms at $D_* \approx 2^{16{,}991}$ bits. That estimate is an undercount: the §5.2–§5.3 triple-sum tensor contributes $|\mathcal B| \ge 7.14 \times 10^{64}$ entries (per-factor basis; $4.41\times10^{208}$ in the literal basis), so the literal interpolation system in $\mathbb Z[\mathcal B, \omega, \xi]$ has $\log_2(\#\text{unknowns}) \approx 10^{67}$–$10^{170}$ bits — still $2^{O(\sqrt n)}$ asymptotically, since $|\mathcal B| = O(1)$ — and §15's $p = 67{,}339$ grid is executed at runtime, not merely a proof artifact ($38{,}445{,}182$ bits, $99.9558\%$ of core$+$grid). At $a^* = 49$ the rank-4 tensor has target-space rank (dimension) $R_{\text{triple}} = 4^{12}\cdot 132500^4 = 5.1711\times10^{27}$, and the structural coefficient count is $|\mathcal B| = R_{\text{triple}}\,b^4 ((a^*)^4 b)^3 = 7.1387\times10^{64}$ (formalized: `triple_sum_B_49`); the unknowns of (15.1) are the $\binom{D_1 + M}{M}$ monomials in $\mathbb Z[\mathcal B,\omega,\xi]$ with $M = |\mathcal B|$ and $D_1 = 2^{557.36}$ — $2^{223.9}$ bits in the per-factor basis, $2^{564.5}$ bits literally.

Kiltz's §4–§15 spine cannot be bypassed globally: the first call to Theorem 3.2 on $(E^4, L_E^{\boxtimes 4})$ can be reduced to four factorwise 1-D Tate expansions inside the digit-chain Lemma 2.1 sum (which keep $K_0 \le D_* = 2^{O(\sqrt n)}$ and bypass the $b=256$ embedding, the $\delta = 6144$ projection, the $a^* = 49$ tensor and the §15 grid, with $|\mathcal B|$ dropping from $2^{215.4}$ to $2^{42.8}$ per factor), but the second call is on the genuinely indecomposable 4-fold $A_1 = E^4/K_U$: for $X \not\equiv 0 \pmod \ell$ the direction $u(X) = e_1 + X d_2$ has weight $\ge 3$ (formalized: `kiltz_plane_direction_weight`), and the non-orthogonality graph of short vectors in $\Lambda_U$ is connected for $\ell = 13,17,29$, so $A_1$ does not split.

### 8.3 Every natural worst-case speedup route is now closed

- **Zero-test precision (BG-S2).** At fixed $\tau$, $S_V(z/r)$ decays as $e^{-\pi t \ell}$, so exact evaluation needs $M_{\min} = \Omega(\ell)$ bits. Paired with KS-2 (0 of 169 abstract lifts are $\mathbb F_{157}$-rational), the Prop. 17.1 zero-test cannot be made cheap.
- **Frequency-loop fusion (BG-FUSE).** The fused phase $\Phi(z,b) = Q(z) + bJ(z)/L'$ has third difference $\Delta_b\Delta_v^2\Phi = 2/L' \ne 0$ — it is cubic, and its support is a non-lattice quadric; a linear invariant would fuse cleanly (control), so the failure is specific to the quadratic case (formalized: `fused_phase_third_difference`).
- **Tensor networks (BG-TN).** The Schmidt rank across the best balanced cut is maximal, $2^{n(1+o(1))}$; exact contraction costs $2^{2n(1+o(1))}$, worse than Kiltz's $2^{2X_n}$.
- **Multivariate Poisson/Hiary (BG-S1).** With the true $|\det(2B)|$ blow-up restored (median $0.179$ at $m=8$ $\to$ $63.6$ at $m=32$ $\to$ $1.87\times10^6$ at $m=48$; asymptotic constant $12e$), the Poisson route loses $|\det(2B)|$ per step.
- **The $m=3$ Semaev analytic bridge (IX-1).** Killed: the quadratic part is rank-1 (a 1-D Gauss sum with a linear phase); the squareness indicator $\mathbf 1_{e_1^2 - 4e_2 = \square}$ costs $\Theta(B^2)$ quadratic-phase Fourier frequencies (a flat DFT on $\mathbb Z/q$, $q > 8B^2$); the region (parabolic) has rectangle rank $2B$; and relation zero-detection ($S_3 = 0$) costs $\Theta(M) = \Theta(B^2)$ via the unbiased estimator (deterministically $K = M+1$ by Newton's identities) — all $\gg O(B)$.
- **Separable endomorphisms / Serre–Tate (CP-2(a)).** The residue bound needs each $g_i \circ \sigma$ to be an $s$-th power, forcing $\alpha$ to factor through relative Frobenius: $\deg \alpha = s\deg\beta$, so $s > 1$ forces $s \ge p$. No bypass.
- **The trace identity (BG-L).** $\mathrm{Tr}_{\mathbb Q(\zeta_N)/\mathbb Q}(S) = N\,\#\{x \in B : Q(x) \equiv 0 \pmod N\} - |B|$ gives only the trivial $d = n$ reduction from $\#\mathrm{SubsetSum}$; $d < n$ is blocked by a digit obstruction and #ETH.
- **Deployed targets (NT-1, NT-2, NT-3).** Pairing curves (BN254, BLS12-381): no improvement ($+964$ bits at BN254); binary curves (B-233, B-283, K-283): no impact; class groups: no impact (the class-group analogue needs the group order itself, $L_{|D|}[1/2,\sqrt2]$).

### 8.4 The supplement: (Z) is a theorem, and `transfer.md` passes

- **The fixed-width zero-free band (Z) is proved.** Two OpenAI preprints ("The Quasi-Riemann-Hypothesis", Sep 30 and Oct 5, 2026) prove that $\zeta$ and all Dirichlet $L$-functions are zero-free in $\Re s > 7/8$ ($\delta = 1/8$; the second gives $11/12$), uniformly in height; the $7/8$ theorem is Lean-verified in `openai/math` (2,924-module closure, 0 `sorry`/axiom tokens). Our own check is a static scan of that closure plus a definitional-fidelity inspection of the Mathlib comparator statements; the full $\approx 4$ h `lake build` and the two independent kernel replays are cited from independent rebuilds, not re-run locally (unlike our own `leanchecker --verbose --fresh` replays of `Sqrt12` and `ECDLPBarriers`). Since $1/8 > 1/12$ this discharges both (Z) and (Z12): `auxiliary-orders` (2), G6's counting layer, and G5's counting statements no longer rest on an external hypothesis. (Density remains $q^{-o(1)}$; thresholds remain galactic; the density statements do not upgrade.)
- **`transfer.md` §1–§8 passes.** The §3 bounded-degree check was a bug in the audit script `cp2_bounded.py` (the good-reduction Hecke recurrence was applied at the bad prime $p = 11$; truncation margin), not in `transfer.md`: after the fix the nullities are $(82,81)$ over $\mathbb F_{10^9+7}$ and $(129,131),(124,124),(118,117),(116,115)$ mod $2,3,5,7$ — the exact 8/8 match to §8. The deleted-point lemma is closed uniformly in genus (margin $49.63\times$). What remains is the vacuous-scale §5 enumeration (CP-1: $2^{934}$ candidates at a 5-bit input) and the deep cited theorems.
- **`joint-windows.md` audited PASS.** The theorem (2) proof holds (steps S1–S5 correct; 12/12 numeric checks), and G6's $L_0^4$ absorbs (7)'s $O(\cdot)$ constant (verified numerically in both G6 regimes). What remains of the conditional layer is the numerical implied constant of (7) (the contour argument itself is verified; the constant is not on the page). Because $L_0^4$ absorbs any absolute $O(\cdot)$ constant in (7) for sufficiently large $q$, the unextracted constant affects only explicit finite-$q$ thresholds, not the asymptotic theorem.

### 8.5 New Lean 4 theorems

`lean/ECDLPBarriers.lean` now has 18 theorems (from 13), adding `kiltz_plane_direction_weight` (the weight lemma above), `fused_phase_third_difference` (the cubic third difference), `triple_sum_B_49` / `triple_sum_B_49_gt` (the exact triple-sum count and $|\mathcal B| > 7\times10^{64}$), and `ccz_gadget_identity` — the exact one-quaternary-coordinate CCZ gadget (BG-E): with $\omega = e^{\pi i/4}$ and $q(y,x) = y^2 + y(3x_1+4x_2+4x_3) + 7x_1 + 4x_2 + 4x_3 + 6x_1x_2 + 6x_1x_3$,
$$\sum_{y=0}^{3} \omega^{q(y,x)} = 2\,\omega\,(-1)^{x_1x_2x_3}\quad\text{for all } x \in \{0,1\}^3,$$
replacing Bu–Koh's 7 Boolean segment variables per CCZ gate by one 4-valued coordinate ($d \approx 19n$ instead of $37n$). All proofs use only the standard axioms.

---

## Appendix A. Reproducibility and Lean 4 `Sqrt12` Verification Manifest

### A.1 The 12 Missing `ECIdentity` Modules Closing `Sqrt12.Theorem12`

Copying the 10 files from `math/lean/ec-dlog/formal/ECIdentity/` and the 2 files from `math/lean/ec-dlog/research/` into `ec-dlog-lean/formal/ECIdentity/` closes the 547-module import graph of `Sqrt12.Theorem12` (SHA-256 manifest):

```text
c6f0ff9762fb81ed3732f2789dbd1bcfba00de6dbf35fa020cefcbd79ae092b6  formal/ECIdentity/Balanced.lean
c10c25213299c8ead55e5b5946a7e1fba994aab650c011e0b2c85d295b508474  formal/ECIdentity/Cone.lean
6d60d006cf1b5fa0a6f3bb0248c01e9510d3652a49733cb90d264c0a25fe3c7f  formal/ECIdentity/Doubling.lean
c215b88bf94be6c97d15f600ee4b941e38c90c4b66982407c2ac2ccfdc2d2129  formal/ECIdentity/Gram.lean
452b64d1e89e7e1c08d9cfe5bc3b6540f3bc817fb1be2d955c99eb4a3e41f01d  formal/ECIdentity/LatticeBudget.lean
e71c0af3de82fe4e634f592b34010f2dfa20eff7a9c4af987de52dca5b1aeb45  formal/ECIdentity/Poisson.lean
6e83206c707e19155bb90da1219fed7d51442d3fc6a4026e9a721c28de396380  formal/ECIdentity/Residue.lean
834e63e18a2062deecacb953491e384cac91c01740db044d4a18852beb6bd35a  formal/ECIdentity/Sector.lean
c19484232564042db8c94bfdb1da88ef8e2a54b4056f56d79b1ee4785c1f33c2  formal/ECIdentity/Shell.lean
ceb0ec72f85dff29f2223eae6dd1ea7d5e44a97f411bf89a7968e3fac11fac53  formal/ECIdentity/Window.lean
2fa7745a34492394b58362fe143125f1090131ae416cd31c4089fdecab6fdd93  research/HalfGrid.lean
c32f8a3d96963d15757829f60241e46eddf9aa72918d1a01fb0dd41fab70bb19  research/ShortWindow.lean
```

Toolchain: `leanprover/lean4:v4.30.0-rc2` (commit `3dc1a088b6d2d8eafe25a7cd7ec7b58d731bd7cc`), Mathlib `5450b53e5ddc75d46418fabb605edbf36bd0beb6`, `ECSolve.Specification` SHA-256 `6731d0928a5ed700c5df440bfaff1f1f008a01215cc57805467d3dd3a90c0a59`. Reproduction script (`reproduce_sqrt12.sh`), patched `lakefile.toml`, and full logs (`10-audit-standalone.log`, `12-clean-build.log`, `13-leanchecker-clean.log`) are archived under `sqrt12-verification/` in the companion repository (`https://github.com/aimathpapers/ecdlp-l-half-barriers-2026`).

### A.2 Standalone Lean 4 Companion Proofs (`lean/ECDLPBarriers.lean`)

The companion repository (`lean/ECDLPBarriers.lean`) additionally provides standalone Lean 4 (`v4.30.0-rc2`, Mathlib `5450b53e`) formalizations of 18 theorems from this paper:

- **Theorem 2.1 (abstract inequalities):** `am_gm_floor`, `additive_splitting_floor`, `equal_split_degradation` (formalizing the AM–GM and subadditivity bounds; that Zhang–Kiltz queries satisfy the cost model is external prose).
- **Theorem 2.2 (normalized affine pencil):** `isotropic_pencil_requires_even_k`, `even_isotropic_pencil_exists` (formalizing the normalized pencil $P(X) = [I_k + XC \mid XD]$ over any field with $2 \neq 0$; the $O^+(2k, \ell)$ transitivity reduction is prose).
- **Proposition 3.1 (exact $n = 259$ integer arithmetic):** `kiltz_259_Hd`, `kiltz_259_k_ge_8`, `kiltz_259_rank`, `kiltz_259_freq_parity_gt_2_508`, `kiltz_259_work_no_W8_gt_2_729`, `kiltz_259_work_conservative_gt_2_869`.
- **Corollary 4.4(2) (Kronecker digit pullback):** `kronecker_digit_pullback`, `kronecker_misses_b00_b01` (proved over every nontrivial commutative ring $R$).
- **v2.0 additions (§8):** `kiltz_plane_direction_weight` (the Call-2 weight lemma: $u_2 = X/2 \neq 0$ and $u_3 = u_4 = 0$ would force $a_0^2 + b_0^2 = 0$), `fused_phase_third_difference` (the fused phase is cubic: $\Delta_b\Delta_v^2\Phi = 2/L' \neq 0$), `triple_sum_B_49` and `triple_sum_B_49_gt` (the exact triple-sum count: $R_{\text{triple}} = 4^{12}\cdot 132500^4 = 5.1711\times10^{27}$, $|\mathcal B| = 7.1387\times10^{64} > 7\times10^{64}$), `ccz_gadget_identity` (the one-quaternary-coordinate CCZ gadget).

Theorems 4.1–4.3 (BoxGauss) are not formalized in Lean. All 18 theorems compile with `-DwarningAsError=true` (0 warnings, 0 `sorry`), replay cleanly via `leanchecker --verbose --fresh ECDLPBarriers` (exit 0), and use only standard axioms `[propext, Classical.choice, Quot.sound]` (`lean/verification.log`).

### A.3 Computational Scripts Reproducing All Tables and Theorems

All scripts are self-contained Python 3 under `scripts/` in `https://github.com/aimathpapers/ecdlp-l-half-barriers-2026` (runnable via `scripts/run_all.sh`):

- `A4_rigidity/costs.py`, `rigidity_test.py` (Theorem 2.1 checks & shell span)
- `B1_lemma_a1/probe.py` ($H_{\min}(d, B)$ tables, $H_{\min}(1, 52901) = 53329$)
- `E1_nonradial/probe_q.py` (non-radial PD quadratic forms & covering radii)
- `F1_fourier/probe.py` (exact modular DFT support, envelopes, Kiltz full-rank budget)
- `F5_higher_sums/f5_experiments.py`, `f5_shortvec.py` (Theorem 2.2 & unimodular lattice census for $2k \le 16$)
- `B2_F7_dstar/bound_table.py`, `verify.py` (Proposition 3.1 lower bound & 13-term residual table)
- `F2_F3_boxgauss/probe.py`, `probe2.py`, `check.py` ($|\det B|$ medians of the F2 null model — the corrected $|\det(2B)|$ medians are in `W8_BGS1_q_structure/medians_2b.py` — one-shot shells, rank-doubling test, Theorems 4.1–4.3 & Kronecker digit-compression count)
- `F6_kiltz_audit/audit.py`, `tau_conditioning.py` (19/19 Kiltz §16–§21 checks & $\tau = i$ vs. $0.2i$)
- `H2_H3_H4_H5_supplement/` (`dickman.py`, `check_formulas.py`, `four_sevenths_thresholds.py`, `h4_tate_directions.py`, `check_standard_curves.py` — supplement audits)

**v2.0 additions (§8) — wave 8–9 and JW-1 scripts.** The directories below hold the standalone scripts that produce the numbers quoted in §8 (the fast subset is run by `scripts/run_all.sh` step [8]; the per-task reports and synthesis notes are in `ledger/`):

- `W8_KS0_toy_kiltz/` (`ec.py`, `phase.py`, `node_phase.py`, `run_instances.py`, `summary_phase.py`) — toy Kiltz instances
- `W8_KS1a_kiltz_frames/` (`check_frames.py`, `plane_check.py`, `sums_check.py`) — §18 frame coherence
- `W8_KS1b_kiltz_ag/` (`algebra.py`, `nodal.py`, `grid15.py`) — §4–§15 algebra, nodal degeneration, §15 grid
- `W8_KS2_skeleton/` (`ks2_numbers.py`, `ks2_cite_check.py`, `ks2_lift_obstruction.py`, `s1_fp_model.py`) — skeleton numbers and the lift obstruction
- `W8_BGS1_q_structure/` (`kiltz_phase.py`, `det_scan.py`, `baselines.py`, `medians_2b.py`, `matched_m.py`, `structure_tests.py`, `verify_model.py`) — Kiltz's phase matrix; $|\det B|$ and $|\det(2B)|$ medians
- `W8_BGS2_zero_testing/` (`grid_stats.py`, `c_scan.py`, `r_scan.py`, `padic_test.py`, `extrapolate.py`, `make_tables.py`) — zero-testing precision floor
- `W8_BGE_lower_bound/` (`ccz_gadget.py`, `bukoh_ccz.py`, `barrier.py`, `digit_map.py`, `gadget_count.py`, `gadget_search.py`) — CCZ gadget and lower bound
- `W8_CP1_transfer/` (`cp1_bases.py`, `cp1_enum.py`) — CP-1 enumeration
- `W8_IX1_s3_boxsum/` (`exp1_algebra.py` … `exp8_partial_detection.py`) — $m=3$ Semaev bridge
- `W8_NT1_pairing_curves/` (`costs.py`, `checks.py`) — pairing curves
- `W9_QR1_quasirh/` (`check_lean_closure.py`, `closure_scan.py`, `check_preprint_arithmetic.py`, `check_z_needs.py`) — (Z) and the `openai/math` closure scan
- `W9_KSS_spine/` (`kss_numbers.py`, `structure.py`) — triple-sum $|\mathcal B|$, the 1-D reduction, §15 runtime
- `W9_BGF_fusion/` (`obstruction.py`, `schedule.py`, `toy.py`) — cubic third difference
- `W9_BGTN_tensor/` (`eff.py`, `cutcount.py`, `rank_toy.py`, `qmatrix.py`, `fourier_bond.py`, `sketch_toy.py`) — Schmidt rank and tensor-network costs
- `W9_NT2_binary/` (`costs.py`) — binary curves
- `W9_NT3_classgroups/` (`checks.py`, `costs.py`, `thresholds.py`, `dickman.py`, `genus.py`, `smooth_attack.py`, `sutherland.py`) — class groups
- `W9_CP2_lift/` (`cp2_bounded_fix.py`, `cp2_bounded_fix_y.py`, `cp2_bounded_p_fix.py`, `cp2_bounded_p_fix_y.py`, `cp2_deleted.py`, `cp2_obstruction.py`, plus the `probe_*` series) — the transfer lift kernels (8/8) and the deleted-point lemma
- `W9_BGL_trace_lower/` (`trace_check.py`, `subset_sum_check.py`, `native_reduction_check.py`) — trace identity
- `JW1_joint_windows/` (`checks.py`, `check_absorb.py`) — `joint-windows.md` theorem checks and the G6 absorption

---

## Appendix B. References

1. K. Zhang, *Elliptic Curve Discrete Logarithms in $L[1/2]$ Time*, `hexagon:2612.02490v1`, Dec 16, 2026.
2. K. Zhang, *A machine-checked subexponential algorithm for elliptic curve discrete logarithms*, Dec 16, 2026 (Lean 4).
3. E. Kiltz, *Elliptic Curve Discrete Logarithms in $L[1/2, 2]$ Time*, `hexagon:2612.03048v1`, Dec 16, 2026.
4. K. Zhang, *Deterministic discrete logarithms in finite fields via lattice Gaussian sums* (Dec 13, 2026) and *A deterministic polynomial-time algorithm for discrete logarithms in binary fields* (Dec 14, 2026).
5. Akshima, R. Bacho, Y.-H. Huang, E. Kiltz, A. Nishaburi, S. Nooripoor, N. Tittelbach, E. Wiedijk, *A Subexponential Time Algorithm for Elliptic Curve Discrete Logarithm*, IACR ePrint 2026/3187.
6. Liu, Zhang, Ren, *A Deterministic Subexponential-Time Algorithm for the Discrete Logarithm Problem*, IACR ePrint 2026/3020; A. Saroha, IACR ePrint 2026/3145.
7. K. Bu and D. E. Koh, *Classical simulation of quantum circuits by half Gauss sums*, Comm. Math. Phys. 390 (2022), 471–500, `arXiv:1812.00224`.
8. A. Montanaro, *Quantum circuits cannot sample from the output distributions of all classical circuits*, `arXiv:1607.08473`.
9. J. Pollard, *Monte Carlo methods for index computation (mod $p$)*, Math. Comp. 32 (1978), 918–924.
10. V. Shoup, *Lower bounds for discrete logarithms and related problems*, EUROCRYPT 1997.
11. S. Pohlig and M. Hellman, *An improved algorithm for computing logarithms over $\mathrm{GF}(p)$ and its cryptographic significance*, IEEE Trans. Inform. Theory 24 (1978), 106–110.
12. H. W. Lenstra Jr., *Factoring integers with elliptic curves*, Ann. of Math. 126 (1987), 649–673.
13. K. Ford, *Vinogradov's integral and bounds for the Riemann zeta function*, Proc. London Math. Soc. 85 (2002), 565–633, `arXiv:1910.08209`.
14. G. Harman, *Integers without large prime factors in short intervals and arithmetic progressions*, Acta Arith. 91 (1999), 279–289.
15. E. R. Canfield, P. Erdős, C. Pomerance, *On a problem of Oppenheim concerning "factorisatio numerorum"*, J. Number Theory 17 (1983), 1–28.
16. C. Diem, *On the discrete logarithm problem in elliptic curves*, Compositio Math. 147 (2011) and *II*, Algebra & Number Theory 7 (2013).
17. S. Aaronson, *Kaiyi Zhang's (and GPT's) advance on elliptic curve discrete log*, Shtetl-Optimized, Dec 16, 2026.
18. OpenAI, *The Quasi-Riemann Hypothesis: A Zero-Free Half-Plane $\Re s > 7/8$*, 30 September 2026, 199 pp. (Lean 4 formalization in `github.com/openai/math`).
19. OpenAI, *The Quasi-Riemann Hypothesis*, 5 October 2026, 49 pp.
20. The v2.0 audit ledger (this work): `ledger/WAVE8-SYNTHESIS.md`, `ledger/WAVE9-SYNTHESIS.md`, `ledger/FINDINGS.md`, `ledger/WAVE8-FINDINGS-FOR-REVIEW.md`, `ledger/WAVE9-FINDINGS-FOR-REVIEW.md`, `ledger/JW1-joint-windows.md` — the wave 8–9 audit behind §8, with the scripts in `scripts/W8_*`, `scripts/W9_*`, `scripts/JW1_joint_windows/` (companion repository, `https://github.com/aimathpapers/ecdlp-l-half-barriers-2026`).
