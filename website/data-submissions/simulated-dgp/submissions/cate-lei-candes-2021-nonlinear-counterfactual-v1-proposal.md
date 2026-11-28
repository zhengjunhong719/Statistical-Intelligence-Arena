# Nonlinear product-form CATE under observational treatment assignment (Lei–Candès Section 3.6)

## Research question

- **Question and intended use.** Can a method recover a conditional average treatment effect (CATE) function when treatment effects are a nonlinear product of two baseline covariates and treatment assignment depends nonlinearly on one of those covariates? This is a synthetic CATE benchmark candidate, not a real-data analysis or mediation example.
- **Behavior under test.** The design tests recovery of nonlinear, heterogeneous effects with an explicit interaction under observational treatment assignment. Linear/additive effect models may miss the product response surface; inadequate adjustment for treatment assignment may confound prognostic variation with treatment-effect variation. The implemented anchor is low-dimensional (\(d=2\)), not a high-dimensional stress test.

## Study design and data source

- **Motivation and references.** Primary source: Lihua Lei and Emmanuel J. Candès (2021), “Conformal inference of counterfactuals and individual treatment effects,” *Journal of the Royal Statistical Society: Series B (Statistical Methodology)*, 83(5), 911–938, DOI [10.1111/rssb.12445](https://doi.org/10.1111/rssb.12445), Version of Record, Section 3.6 (“Numerical experiments”). Section 3.6 describes a variant of Wager and Athey (2018). Lei–Candès supports the Gaussian-copula covariate construction, \(Y(0)\equiv0\), the treated-arm product-form conditional mean, Gaussian disturbance, and Beta-CDF propensity. Section 3.6 does not report numeric \(d\), numeric equicorrelation \(\rho\), or a fully specified \(\sigma(x)\). Thus \(d=2,\rho=0,\sigma(x)=1\) below are explicit runnable adaptations, not source-reported numerical settings. The treatment draw \(T\mid X\sim\mathrm{Bernoulli}(e(X))\) operationalizes the stated propensity. Referenced background: Stefan Wager and Susan Athey (2018), “Estimation and inference of heterogeneous treatment effects using random forests,” *JASA*, 113(523), 1228–1242, DOI [10.1080/01621459.2017.1319839](https://doi.org/10.1080/01621459.2017.1319839), Section 5.1. Its unit-variance Gaussian noise convention motivates, but does not make \(\sigma=1\) a Lei–Candès-reported value. No author-code commit or supplementary simulation-code archive was identified in the inspected article materials.
- **Population and sampling.** Independent, identically distributed individual units; one row per individual. No cluster, panel, network, repeated-measures, or interference structure is introduced. The implemented anchor is \(d=2,\rho=0,\sigma=1\). The local smoke test uses \(n=128\); this is not a recommended benchmark evaluation sample size. Evaluation sample sizes and replicate counts should be fixed by maintainers and shared across methods.

## DAG and identification

- **Variables and causal structure.** \(X_1,X_2\) are observed baseline covariates; \(T\) is binary treatment; \(Y\) is observed outcome. \(\epsilon\) is an unobserved outcome disturbance. In the implemented \(\rho=0\) anchor, \(X_1,X_2\) are independent. \(X_1\) affects treatment assignment and outcome; \(X_2\) affects outcome; treatment affects observed outcome. Estimators receive only \((X_1,X_2,T,Y)\), not \(\epsilon\), potential outcomes, propensity scores, or CATE truth.
- **DAG edges.** `X1 -> T, X1 -> Y, X2 -> Y, T -> Y`.
- **Assumptions.** Consistency and well-defined binary interventions; SUTVA/no interference; conditional exchangeability \((Y(0),Y(1))\perp T\mid X\); positivity; and iid individual sampling. The stated propensity is bounded by \(0.25\) and \(0.5\), so both arms have positive probability on the covariate support. No identifying assumption is deliberately violated.

## Variables and data-generating process

- **Variables and observed input.** Table grain: one individual. Observed columns: `X1`, `X2`, `T`, `Y`. \(X_1,X_2\in(0,1)\) almost surely; \(T\in\{0,1\}\); \(Y\) is continuous. Latent Gaussian coordinates, disturbance, potential outcomes, propensity and CATE are internal and are not exported.
- **Draw order and scenarios.** Draw \(X'=(X'_1,X'_2)\sim N_2(0,I_2)\), then \(X_j=\Phi(X'_j)\). Compute \(e(X)\) and draw \(T\mid X\sim\mathrm{Bernoulli}(e(X))\). Independently draw \(\epsilon\sim N(0,1)\). Set \(Y(0)=0\), \(Y(1)=f(X_1)f(X_2)+\epsilon\), and reveal \(Y=TY(1)+(1-T)Y(0)\). There is one declared scenario, `section36_minimal_anchor_adaptation`, fixing \(d=2,\rho=0,\sigma=1\), Beta shapes \(2,4\), logistic slope \(12\), and midpoint \(0.5\). These are implementation settings where the source omits numeric values or the implementation makes an explicit choice. No alternative noise, parameter grid, extra covariate, or interference scenario is added.

### Structural equations

- **Structural parents.** `X1 -> T, X1 -> Y, X2 -> Y, T -> Y`. \(X_1,X_2\) are independent in this runnable \(\rho=0\) scenario. A future positive-\(\rho\) setting would be a separately documented adaptation and is not included here.

For individuals \(i=1,\ldots,n\), in draw order:

\[
(X'_{i1},X'_{i2})^\top\sim N_2(0,I_2),\qquad X_{ij}=\Phi(X'_{ij}),\ j=1,2.
\]

\[
e(x)=P(T_i=1\mid X_i=x)=\frac14\{1+F_{\mathrm{Beta}(2,4)}(x_1)\},
\qquad T_i\mid X_i\sim\mathrm{Bernoulli}(e(X_i)).
\]

\[
f(u)=\frac{2}{1+\exp\{-12(u-0.5)\}},\qquad Y_i(0)=0,
\]

\[
Y_i(1)=f(X_{i1})f(X_{i2})+\epsilon_i,\qquad
\epsilon_i\sim N(0,1),\quad \epsilon_i\perp(X_i,T_i),
\]

\[
Y_i=T_iY_i(1)+(1-T_i)Y_i(0).
\]

The runnable noise scale is \(\sigma(x)=1\). This is an explicit adaptation: Section 3.6 gives \(\sigma(X)\epsilon\) but does not state a numeric scale in that paragraph.

| Symbol | Meaning | Definition or setting |
| --- | --- | --- |
| \(i,n\) | Individual index and table size | \(i=1,\ldots,n\); local check \(n=128\) |
| \(X'_{1},X'_{2}\) | Latent Gaussian coordinates | \(N_2(0,I_2)\) in the runnable anchor; not exported |
| \(d\) | Total covariate dimension | \(d=2\), explicit minimum-dimension adaptation; effective dimension \(2\) |
| \(\rho\) | Off-diagonal Gaussian correlation | \(\rho=0\), independent/uniform anchor; numeric value absent from Section 3.6 |
| \(\Phi\) | Standard normal CDF | \(X_j=\Phi(X'_j)\) |
| \(X_1,X_2\) | Observed baseline covariates | Continuous on \((0,1)\); both enter outcome response surface |
| \(F_{\mathrm{Beta}(2,4)}\) | Beta CDF | Beta shape parameters \(2,4\), evaluated at \(x_1\) |
| \(e(x)\) | Propensity score | \(\frac14\{1+F_{\mathrm{Beta}(2,4)}(x_1)\}\), range \([0.25,0.5]\) |
| \(T\) | Binary treatment | \(T\mid X\sim\mathrm{Bernoulli}(e(X))\); observed |
| \(f(u)\) | Nonlinear response function | \(2/[1+\exp\{-12(u-0.5)\}]\); slope \(12\), midpoint \(0.5\) |
| \(\epsilon\) | Outcome disturbance | \(N(0,1)\), independent of \(X,T\); latent |
| \(\sigma(x)\) | Treated-arm noise scale | \(1\) in runnable anchor; adaptation, not a numeric value printed in Section 3.6 |
| \(Y(0),Y(1)\) | Potential outcomes | \(Y(0)=0\); \(Y(1)=f(X_1)f(X_2)+\sigma(X)\epsilon\) |
| \(Y\) | Observed outcome | \(TY(1)+(1-T)Y(0)\); observed |
| \(\tau(x)\) | CATE function | \(E[Y(1)-Y(0)\mid X=x]=f(x_1)f(x_2)\) |
| \(x_{\mathrm{ref}}\) | Scalar truth-check point | \((0.5,0.5)\); \(\tau(x_{\mathrm{ref}})=1\) |

## Data-generating process and estimand

- **Estimand.** The target is the superpopulation CATE for intervention contrast \(T=1\) versus \(T=0\):
  \[
  \tau(x)=E[Y(1)-Y(0)\mid X=x]=f(x_1)f(x_2).
  \]
  It is measured in units of \(Y\), conditional on baseline covariates \(X=x\). It is a function-valued CATE, not an individual treatment effect or ATE. The collection interface's scalar truth field additionally reports the pointwise anchor \(x_{\mathrm{ref}}=(0.5,0.5)\), where \(f(0.5)=1\) and \(\tau(x_{\mathrm{ref}})=1\); this does not replace the functional target.
- **Truth check.** Since \(Y(0)=0\),
  \[
  \tau(x)=E[Y(1)-Y(0)\mid X=x]
  =f(x_1)f(x_2)+\sigma(x)E[\epsilon\mid X=x]
  =f(x_1)f(x_2),
  \]
  because \(\epsilon\) is mean-zero and independent of \(X\). The full truth is analytic, with no Monte Carlo approximation error. At \(x_{\mathrm{ref}}=(0.5,0.5)\), \(f(0.5)=1\), so the scalar truth is exactly \(1\). Verification evaluates the closed form on a fixed point grid and separately uses Gaussian quadrature for the conditional expectation; only floating-point rounding remains. Verification-only zero-noise and zero-effect checks are not benchmark scenarios.

## Benchmark comparison

- **Output and comparator.** Every method receives identical observed columns \((X_1,X_2,T,Y)\) for each replicate. The primary output is an estimated CATE function \(\widehat{\tau}(x)\) on a common prespecified test covariate set. A simple linear interaction model may serve as a baseline; the oracle CATE is available only to the scorer, never to estimators. Record nominal interval levels when methods return uncertainty intervals.
- **Scoring and replication.** For point estimates, report average/integrated squared error and RMSE over a common test covariate distribution, and bias where meaningful. For intervals, report empirical pointwise coverage and mean interval length against analytic CATE truth. Use the same generated replicate tables and scenario weights for all methods. A proposed evaluation plan is at least 500 attempted replicates, subject to maintainer approval. Count failed or missing fits as failures and report their rate; do not silently remove them from denominators. Only the \(n=128\), seed \(1729\) local interface check has been run; no benchmark replicate study, coverage experiment, or method comparison has been run.

## Materials and access

- **Public materials.** Primary article DOI: [https://doi.org/10.1111/rssb.12445](https://doi.org/10.1111/rssb.12445). Referenced article DOI: [https://doi.org/10.1080/01621459.2017.1319839](https://doi.org/10.1080/01621459.2017.1319839). The proposal distinguishes source-derived equations from implementation adaptations. No article PDF, author code, private data, credentials, model weights, or data bank is included. Article/code redistribution permissions have not been established; maintainer review is needed before public release.
- **Reproduction and protected materials.** The contribution ZIP contains the collection metadata, card, config, schema, generator, truth, verifier, requirements, check report, and this proposal. From a compatible collection repository root, reproduce the smoke test with `python collect.py check contributions/cate-lei-candes-2021-nonlinear-counterfactual-v1 --run --n 128 --seed 1729`. The runnable anchor settings are included and are not protected. No official evaluation tables, hidden seeds, or protected test configurations are claimed. Automated PASS is not scientific acceptance; scientific review and independent reproduction remain pending.
