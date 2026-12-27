# Differential transcript usage

## Knowledge sources

- Baldoni PL, Chen L, Li M, Chen Y, Smyth GK (2025). Nucleic Acids Research
  53(22), gkaf1305. <https://doi.org/10.1093/nar/gkaf1305>, and the help page of
  edgeR 5.0.1's `diffSplice` for `DGEGLM` objects: the nested models, the
  transcript tests, their approximation in large genes and the Simes and Bonferroni
  combinations.
- Love MI, Huber W, Anders S (2014): the likelihood and its ridge. Simes RJ (1986),
  Biometrika 73, 751.
- Own design: parametrization, solver, statistics from differences between fits.

The source code of edgeR and limma was not used.

## Models

A gene has transcripts `t = 1..n` with counts `y[t,s]`, normalization factors
`f[t,s]`, optional weights `w[t,s]` and fixed dispersions `a[t]`, the final ones of the
transcript-level fit. The tested effect is a contrast `c'b` of the design's
coefficients. With `j` the largest entry of `c`, `b[j]` is replaced by
`e = c'b`, which gives one column `x = X[j] / c[j]` for the effect and columns
`X[k] - X[j] c[k] / c[j]` for the rest:

```text
log mu[t,s] = log f[t,s] + x[s] e[t] + d[s]' g[t].
```

- Alternative: every transcript has its own `e[t]`.
- Null: all transcripts share one `e`. The gene statistic is twice the difference of
  the log likelihoods, on `n - 1` degrees of freedom.
- Transcript `k`: the null against the model where only `k` has its own effect, on
  one degree of freedom. The reported log2 fold change is `e[k]` minus the shared effect
  of the others.
- Above `exact_limit` transcripts (10 by default, as in edgeR), the shared
  effect of all stands in for that of the others. At the null solution, `k`'s part of
  the likelihood is already its maximum for that effect, so no fit is needed.
- For `n = 2` both transcript tests equal the gene test.

Transcripts without counts or without a dispersion are left out. Statistics are
referred to the chi-square distribution, as in DESeq2's likelihood-ratio test. edgeR uses
quasi-F distributions with moderated quasi-dispersions, so p-values differ.

The Bonferroni p-value multiplies the smallest p-value by `n`, or by 1 for a pair,
whose two tests are one. The black-box run shows a factor of `n - 1` in edgeR.

## Fit

With fixed dispersions and a log link, the log likelihood is concave in the
coefficients: the second derivative for one count is
`-mu (1 + a y) / (1 + a mu)^2`. A ridge of `1e-6` on each log2 coefficient, as in
DESeq2's fits, keeps estimates finite when a group has no counts. In the null
each transcript carries the ridge of the shared effect, so the models stay nested.

Newton's method uses the observed information. It couples transcripts only through
`e`. With `A[t]` the block of `g[t]`, `b[t]` its border, `h[t]` and `r[t]` the scores,

```text
de    = (r0 - sum b[t]' A[t]^-1 h[t]) / (a0 - sum b[t]' A[t]^-1 b[t])
dg[t] = A[t]^-1 h[t] - A[t]^-1 b[t] de.
```

A step costs time in proportion to `n`. Steps are halved while the objective
rises. A full step that changes no linear predictor by more than 1 is taken
without calculating the objective. The third derivative of a sample's loss in
its predictor never exceeds the second, so a change of at most `r` lets the
curvature grow by at most `exp(r)`, and the step with decrement `d` changes the
objective by at most `d ((exp(r) - r - 1) / r^2 - 1)`, negative up to `r = 1.79`.

Samples with the same design row have the same `x[s] e + d[s]' g`, so its
exponential is needed once for each distinct row, and the sums over samples
enter `A`, `b` and the scores row by row.

When the Newton decrement is below `1e-10`, one full step ends the fit;
its gain of half the decrement is added without another pass over the samples.
The fit fails after 100 steps, and the gene is then marked `notConverged`.

The alternative starts at the coefficients of the transcript-level fit. The null starts at
the mean of the effects weighted by their information. The fits without one
transcript start at the null solution. The first step there needs each
transcript's block once, whichever transcript is left out.

All statistics are sums of gains over the null solution. If the coefficients of a
transcript change, let `c` be the change of a sample's linear predictor, `m` its
mean at the null solution and `y` its count. The log likelihood gains

```text
y c - (y + 1/a) ln((1 + a m exp(c)) / (1 + a m)),
ln(u / v) = 2 artanh((u - v) / (u + v)),   u - v = a m (exp(c) - 1).
```

`c` comes from the differences of the coefficients and `exp(c) - 1` from its own
series. Rounding then scales with the change and not with the likelihood, so
small differences between fits of large counts keep their digits. The means
need no second calculation. The exponential and the logarithm are Taylor series in
plain arithmetic, the same on every platform.

## Checks

- `scripts/oracle/shared_effect.py` maximizes the same likelihood with 50 digits on
  the full stacked design. The Rust test compares eight genes, with a covariate, weights and
  empty groups among them: statistics to 1e-11, effects to 1e-8. The largest error of a
  statistic is 1.3e-12; it was 1.6e-11 in 0.13.0, which subtracted half deviances.
- edgeR's quasi-F statistic times its degrees of freedom and quasi-dispersion is a
  deviance difference. `scripts/validation/compare_usage_edger.R` compares it at equal
  dispersions. Results are in `observations/transcripts_edger_5.0.1/usage_statistics.tsv`.
- An R test fits the nested models with `glm()` and `MASS::negative.binomial()`.
