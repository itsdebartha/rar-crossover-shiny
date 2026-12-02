# Response-adaptive allocation in crossover trials: an interactive simulator

[![engine-checks](https://github.com/itsdebartha/rar-crossover-shiny/actions/workflows/check.yml/badge.svg)](https://github.com/itsdebartha/rar-crossover-shiny/actions/workflows/check.yml)

An R Shiny dashboard for exploring a **probability-based response-adaptive allocation design** for clinical trials with time-to-first-success (geometric) responses. As patients' responses arrive, the design shifts allocation toward the treatment that appears to be performing better, so fewer patients receive the inferior treatment, while still supporting a formal test of whether one treatment is better.

**Live app:** Please click [here](https://itsdebartha.github.io/rar-crossover-shiny/) to access the live app.

The app is built on my MSc dissertation, *Probability-based Response-adaptive Allocation Design in Crossover Trials* (Presidency University, Kolkata, 2024; supervised by Dr. Saurav De). The original Julia code is in [Masters-Project](https://github.com/itsdebartha/Masters-Project).

---

## What the app does

**Single trial.** Set the true success probabilities $\theta_A$ and $\theta_B$, the number of patients and the burn-in size, then run one trial. The plot shows each patient's probability of being allocated to A, updating patient by patient and settling toward its theoretical limit.

**Operating characteristics.** Run many simulated trials at the same settings and see:

- **Allocation to A**: the average proportion of patients allocated to A, next to its theoretical limit $R_A$.
- **Type I error or power**: the rejection rate of the test at the nominal $5\%$ level, with its Monte Carlo standard error. It is labelled as type I error when $\theta_A = \theta_B$ and as power otherwise.
- **Patients on the inferior arm**: the expected number per trial receiving the worse treatment, compared with $50:50$ randomisation.

---

## The design

Each patient's response $X_k$ is the number of doses until first success on treatment $k$, with $X_k \sim \text{Geometric}(\theta_k)$.

**Allocation rule.** Treatment A is preferred if it produces a success sooner, with ties split evenly. The probability of this is

$$R_A = P(X_A < X_B) + \tfrac{1}{2}P(X_A = X_B) = \frac{2\theta_A - \theta_A\theta_B}{2(\theta_A + \theta_B - \theta_A\theta_B)},$$

which equals $1/2$ exactly when $\theta_A = \theta_B$ and exceeds $1/2$ exactly when $\theta_A > \theta_B$.

**Sequential implementation.**

1. Allocate the first $n_0$ patients to A and the next $n_0$ to B (burn-in).
2. Before each later patient, compute the maximum likelihood estimates $\hat\theta_k = 1 / \bar X_k$ from all responses observed so far.
3. Allocate the patient to A with probability $R_A(\hat\theta_A, \hat\theta_B)$.

Because the estimates are consistent, the proportion of patients on A converges to $R_A(\theta_A, \theta_B)$.

**Test.** For $H_0: \theta_A = \theta_B$ against $H_1: \theta_A > \theta_B$, the delta method gives

$$Z_1 = \frac{\sqrt{n}\,\left(1/\bar X_A - 1/\bar X_B\right)}{2\hat\theta_0\sqrt{1-\hat\theta_0}} \;\xrightarrow{d}\; N(0,1) \text{ under } H_0,$$

where $\hat\theta_0$ is the pooled MLE. $H_0$ is rejected when $Z_1 > 1.645$.

---

## Revisiting the dissertation

Rebuilding the simulations in R for this app was also a chance to check them against the theory, and three corrections came out of it.

- **Responses are generated from the true parameters.** In the original simulations, responses after the burn-in were drawn from the current *estimates* rather than the true $\theta$'s. That made the estimates self-reinforcing instead of convergent: allocation variability did not shrink with $n$, and the test's null distribution was far from $N(0, 1)$. Here, the true $\theta$'s generate every response, and the estimates are used only for allocation decisions.
- **The test is evaluated at its nominal critical value.** The original critical values were calibrated empirically, which fixes the type I error at $5\%$ by construction and hides miscalibration. Here, rejection uses $1.645$, so the simulated type I error is a genuine check of the asymptotic test.
- **A stage-2 formula is corrected** (for the upcoming second-period tab): the allocation probability in the second period is computed with its full denominator.

<!-- Optional: add a small table here comparing the dissertation's results with the corrected ones,
     using the report printed by dev/check_simulations.R (type I error at 1.645, power at theta_A = 0.5 and 0.6). -->

---

## Running it locally

Requires R (4.2 or later recommended).

```r
install.packages(c("shiny", "bslib"))
shiny::runApp()   # from the project folder
```

The simulation engine in `R/` uses base R only and can be used without the app:

```r
source("R/engine.R")
set.seed(1)
res <- run_simulations(theta_A = 0.6, theta_B = 0.4, n = 200, n0 = 6, M = 1000)
summarise_sims(res)
```

---

## Repository structure

```
├── app.R                      Shiny app: UI and server
├── R/
│   └── engine.R               simulation engine (loaded automatically by Shiny)
├── dev/
│   ├── check_stage1.R         checks for the single-trial design and the test statistic
│   └── check_simulations.R    checks for the Monte Carlo layer: type I error, power, allocation
└── .github/workflows/
    └── check.yml              runs both check scripts on every push
```

Engine functions:

| Function | Purpose |
|---|---|
| `R_A()` | limiting allocation probability for treatment A |
| `simulate_stage1()` | one adaptive trial, patient by patient |
| `z_stat_stage1()` | test statistic $Z_1$ for one trial |
| `run_simulations()` | many trials at fixed settings |
| `summarise_sims()` | mean allocation, rejection rate and Monte Carlo SE |
| `inferior_count()` | expected number of patients on the inferior arm |

---

## Testing

All calculations live in `R/engine.R` and are checked by the scripts in `dev/`. The checks compare formulas with hand-computed values, compare simulated quantities with their theoretical values (within standard-error-based tolerances), and confirm that bad inputs are rejected. GitHub Actions runs them on every push, on Linux, Windows and macOS.

---

## Roadmap

- [x] Stage-1 (first-period) adaptive allocation and single-trial view
- [x] Monte Carlo operating characteristics: allocation, type I error, power
- [ ] Stage-2 (second-period) allocation with response-dependent link functions (exponential and inverse-linear)
- [x] Public deployment

---

## Author

**Debartha Paul**, PhD student in Statistics, Iowa State University
[itsdebartha.github.io](https://itsdebartha.github.io)
