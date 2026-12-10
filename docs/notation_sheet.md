# Notation sheet – Topic 9 (code sprint, Thu 10 Dec 2026) – final

Sources, in this order: *Kontext Teil B* (10 Dec), group plan "Restructuring after Pedro's feedback" v19, Pedro's lecture notes. The proposal is not used.
Marks: **TODO** = open, owner named.
Parts: A coarse strata (Asmita) · B very small strata and pairs (Lukas) · C unequal treatment probabilities across strata (Mayan).
Same objects, other names: group plan π, πₛ = our p, pₛ · Pedro's X (covariates), θ₀ (ATE), θ̂_DIM = our Z, β₁, DiM · Chernozhukov et al. (2025) p(Z) = our p.
Text vs code: the paper writes q and t; the code stores only `z1` … `z20` and uses `z1` for q and `z2` for t (comment `# q = z1, t = z2`). Every quantity is stored once.

## 1. Symbols

| Symbol | Meaning | Range / value | R name |
|---|---|---|---|
| Y | Revenue over 12 months, in units of €100. | real | `y` |
| D | Treatment indicator (retention campaign). | {0, 1} | `d` |
| Z1–Z20 | Baseline covariates, independent U(0, 1); Z3 predicts Y, Z4–Z20 are noise. | (0, 1) | `z1` … `z20` |
| q | Risk percentile = Z1; the firm's fixed risk score and the stratification variable. | (0, 1) | `z1` |
| t | Tenure percentile = Z2. | (0, 1) | `z2` |
| S | Proxy for τ: q (fixed score), the ML T-learner difference, or q plus noise whose variance we set (B2 check). | real | `proxy` |
| S̄ | Mean of S in the estimation sample (main half for ML). | real | `proxy_bar` |
| B | Baseline: predicted Y without treatment (ML control-arm fit); none with the fixed score. | real | `baseline` |
| τ | CATE τ(Z) = E[Y(1) − Y(0) \| Z]. | S0: 0.3; S1: 0.3 + λ(q − ½) (linear per group plan); S2: 0.3 + λ(t − ½) **TODO** (all: check `core/simulate.R` in the sprint) | `tau` |
| λ | Heterogeneity strength; sd(τ) = λ/√12 in S1, S2. | 0.75 | `lambda` |
| p | P(D = 1 \| Z), known from the design. | ½ in Parts A, B; 0.3 or 0.6 in Part C | `p` |
| s | Stratum (or pair) index. | 1, …, G | `stratum` |
| nₛ | Units per stratum. | SBR-fine: 4 full, 2 main half · SBR-q(-het): 500 full, 250 main half | `n_s` |
| G | Number of strata or pairs. | SBR-fine: 1,250 · SBR-q(-het): 10 | `n_strata` |
| N | Sample size. | 5,000; checks 2,000 and 20,000 | `n` (argument `N` in `simulate()`) |
| β₁ | ATE = E[τ(Z)]. | 0.3 | `beta1` |
| β₂ | BLP slope Cov(τ, S)/Var(S); H0: β₂ = 0, two-sided, 5 %. With the ML proxy: the slope for the proxy trained on the aux half (split-conditional, Chernozhukov et al. 2025). | Section 3 | `beta2` |

"Size" = sup of the rejection probability over all H0 distributions (Pedro, fn. 2); we report the **rejection rate under H0**.

## 2. Designs (`design =`)

| Design | Part | One sentence | R name |
|---|---|---|---|
| BE | A | Coin-toss: each unit treated independently with p = ½. | `"be"` |
| CR | A | Complete randomization: exactly N/2 treated; robustness row, should match BE. | `"cr"` |
| SBR-q | A | Coarse stratification: 10 decile strata of q, exactly half treated in each. | `"sbr_q"` |
| SBR-fine | B | Fine stratification: strata of 4 neighbours in q, 2 treated; main half = 1,250 pairs. | `"sbr_fine"` |
| SBR-q-het | C | Decile strata of q; deciles 1–5 pₛ = 0.3, deciles 6–10 pₛ = 0.6 (Pedro via Mayan, provisional). pₛ is a vector per stratum. | `"sbr_q_het"` |
| BE-het | C | Coin-toss with the same pₛ, no fixed count per stratum. | `"be_het"` |

Part C note: pₛ(1 − pₛ) = 0.21 vs 0.24, so the weighting channel of Proposition C nearly vanishes. **TODO** (Mayan): bias size in the pre-calculation; possible robustness design 0.1/0.5 after asking Pedro.

## 3. Scenarios (`scenario =`)

| Scenario | One sentence | True β₂ for q | Parts | R name |
|---|---|---|---|---|
| S0 | Same effect 0.3 for everyone; checks false alarms. | 0 | A, B, C | `"s0"` |
| S1 | Riskier customers respond more. | λ = 0.75 | A, B, C | `"s1"` |
| S2 | Effect moves with tenure t only. | 0 | A, B | `"s2"` |
| S3 | Only the riskiest 20 % respond more; fixed score only, optional. **TODO** (Mayan, week 51). | — | C | `"s3"` |

Proxies (`proxy =`): `"fixed"` (S = q) · `"ml"` (random forest T-learner, ranger) · `"noisy"` (S = q + e with Var(e) = `noise_var`, 4 levels from 0 to about the ML noise; Part B, S1; `noise_var = 0` must reproduce `"fixed"`). In the paper define it once as "q plus noise whose variance we set", since the ML proxy is noisy too. **TODO** (Lukas): the 4 values (final after the ML test run in week 51, before 20 Dec) and the distribution of e (normal?).

## 4. Procedures

**P1** = Strategy A (Chernozhukov et al. 2025, eq. 3.1): weighted OLS, weights 1/(pᵢ(1 − pᵢ)), HC1, no strata dummies; method `p1`.
$$Y_i = \alpha' X_{1i} + \beta_1 (D_i - p_i) + \beta_2 (D_i - p_i)(S_i - \bar S) + \varepsilon_i,\qquad X_{1i} = (1, B_i, p_i, p_i S_i).$$
With p = ½ the weights are constant and X₁ reduces to (1, B, S); fixed score: X₁ = (1, q). In Part C (pₛ ∈ {0.3, 0.6}) p and p·S stay in: ML X₁ = (1, B, p, p·S), fixed score X₁ = (1, q, p, p·q). P1 uses the design through p, not through dummies.
GenericML defaults to change: `setup_vcov(arguments = list(type = "HC1"))` (default homoskedastic); `setup_X1(funs_Z = c("B", "S"))`, fixed score `"S"`, Part C plus `"p"` and p·S (default B only); `propensity_scores` = design p (default mean of D); one split via `BLP()` / `GenericML_single()`.

**P0** = usual practice: OLS with strata dummies, D not centred; demeaned within strata in Part B (1,250 dummies), `lm` in Parts A and C (10 dummies).
$$Y_i = \textstyle\sum_{s=1}^{G} \gamma_s \mathbf 1\{i \in s\} + \alpha S_i + \delta D_i + \beta_2 D_i (S_i - \bar S) + \varepsilon_i.$$

| Variant | Variance of β̂₂ (dummy-regression version, Bugni et al. 2018, Remark 4.7) | method |
|---|---|---|
| HC0 | ûᵢ², no df correction; → (nₛ − 1)/nₛ × true variance (Proposition B). | `p0_hc0` |
| HC1 | HC0 × n/(n − k), k = G + regressors. | `p0_hc1` |
| HC2 | ûᵢ²/(1 − hᵢ), hᵢ = 1/nₛ + leverage in the demeaned regression. | `p0_hc2` |
| Cluster | By stratum, CR0 × G/(G − 1), dummies not counted. | `p0_cl` |
| HC3 | ûᵢ²/(1 − hᵢ)²; → nₛ/(nₛ − 1) × true variance, conservative; R default of `vcovHC`. Part B, appendix only. | `p0_hc3` |

HC1 and HC2 are consistent only under equal error variance within a stratum (otherwise approximately, nₛ > 2; Stock & Watson 2008); clustering is consistent as G → ∞ also with unequal variances.

**Other methods** (one name each):

| Part | Method | method |
|---|---|---|
| all | DiM: difference in means, reference for β₁. | `dim` |
| A | P1 without B · P1 without any controls. | `p1_no_b` · `p1_no_ctrl` |
| A | Median over 10 splits: p̄ = 2·min(median p⁺, median p⁻), median 95 % CI · GenericML package variant. | `p1_med` · `p1_med_pkg` |
| C | Stratum-weighted DiM Σₛ(nₛ/n)τ̂ₛ, SE of Bugni, Canay & Shaikh (2019). | `dim_w` |
| C | P0 with pₛ·S as control · P1 with constant p (controls B and S, not the GenericML default of B only) · Strategy A without weights · Strategy B (HT = TRUE). | `p0_ps` · `p1_const_p` · `p1_no_w` · `p1_ht` |

## 5. Interfaces

`simulate(design, scenario, N, seed)` · `estimate_P0(data, split)` · `estimate_P1(data, split)` · `estimate_DiM(data)` · `perf(results)`. ML is fitted once per replication; all methods of one replication use the same split (`estimate_DiM()` gets `data[split, ]` in ML runs). Same random numbers for all designs: with the same seed, `simulate()` draws Z and the errors first and the assignment last, so all designs get the same customers and differ only in who is treated (group plan v19, efficiency section); changing this later changes every number.
`split`: integer vector of the row numbers of the main half (the format of GenericML's `M_set`); the data carry no split column. Fixed score (no split): all rows (default `NULL`). The 10-split check of Part A runs inside `GenericML()` and does not use `split`.
Every `estimate_*()` returns
`tibble(method = chr, param = chr, estimate = dbl, se = dbl, ci_low = dbl, ci_high = dbl, reject = lgl, truth = dbl)`,
one row per method × parameter (`param` = `"beta1"` / `"beta2"`; needed because Part A predicts SE/SD and Part C bias for both). `truth` = true value of the parameter in this replication (β₁ = 0.3; β₂ fixed by the scenario with the fixed score (S3: from the DGP, Mayan), with the ML proxy Cov(τ, S)/Var(S) on the main half, computed from the true τ); `perf()` needs it for bias and coverage. `ci_low`, `ci_high` = 95 % Wald interval (estimate ± 1.96·se); `reject` = |estimate/se| > 1.96. Exception, methods with their own interval and test (group plan v19, Part A): `p1_med`: estimate and interval = medians over the splits, `reject` = p̄ ≤ 0.05; `p1_med_pkg`: GenericML's median p-value doubled (capped at 1), intervals at level 1 − 2α, `reject` = doubled p ≤ 0.05; for both `se` = NA. `estimate_P0()` returns 5 rows (all variants).
`perf(results)`: stacks all replications (the runner adds design, scenario, proxy, `noise_var` and replication number) and returns, per design × scenario × proxy × `noise_var` × method × param, bias, MC-SD, SE/SD, rejection rate, coverage and CI length, each with its MCSE.
Freeze test (13 Dec): demeaned P0 = `lm` with real dummies for all 5 variants, tolerance 10⁻⁶, HC type always set explicitly (`vcovHC` defaults to HC3; cluster via `vcovCL(type = "HC0")`).

## 6. Shared table format

Main text 6–8 rows, full tables in the appendix; needs `\usepackage{booktabs}`; β₁ and β₂ in separate panels; `p0_hc3` appendix only.
```latex
\begin{table}[htbp]\centering\small
\caption{TITLE. MCSE in brackets.}\label{tab:XXX}
\begin{tabular}{llllcccccc}
\toprule
Design & Scenario & Proxy & Method & Bias & MC-SD & SE/SD & Rej.\ rate & Coverage & CI length \\
\midrule
 & & & & $\cdot$ $(\cdot)$ & $\cdot$ $(\cdot)$ & $\cdot$ $(\cdot)$ & $\cdot$ $(\cdot)$ & $\cdot$ $(\cdot)$ & $\cdot$ $(\cdot)$ \\
\bottomrule
\end{tabular}
\end{table}
```
