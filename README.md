# Coral Reef Recovery: Bayesian Growth Curve Modelling

How fast does a coral reef grow back, and where does it level off? This project fits three growth curves to hard coral cover data using Bayesian inference in **R** and **Stan**, then checks which curve really explains the data.

![All three models](figures/04_all_models.png)

## Questions

1. **Which curve fits best?** Logistic, Gompertz or Richards
2. **Which model actually explains the data?** Checked with leave-one-out cross-validation (LOO) and posterior predictive checks

## Models

All three are S-shaped (sigmoid) curves with normal observation noise:

| Model | Curve | What it assumes |
|---|---|---|
| Logistic | `C(t) = K / (1 + ((K − C0) / C0) · e^(−rt))` | Symmetric growth: slow → fast → slow |
| Gompertz | `C(t) = K · exp(log(C0 / K) · e^(−rt))` | Asymmetric growth, slower early phase |
| Richards | `C(t) = K / (1 + ((K / C0)^β − 1) · e^(−rβt))^(1/β)` | Flexible shape through β (β = 1 is logistic) |

- `r` = growth rate, `K` = carrying capacity (final coral cover), `C0` = starting coral cover
- Fitted with MCMC: 4 chains, 2,000 warm-up + 2,000 sampling draws each, `adapt_delta = 0.99`
- All models converged: R̂ = 1.00 for every parameter and no divergent transitions

## Results

| Model | r | K | C0 | β | Error (SSE) |
|---|---|---|---|---|---|
| Logistic | 0.0025 | 79.7 | 0.77 | – | 56.7 |
| Gompertz | 0.0013 | 87.8 | 0.07 | – | 84.7 |
| **Richards** | 0.0035 | 81.1 | 0.51 | 0.72 | **51.0** |

Posterior means. SSE = sum of squared errors between the fitted curve and the data.

**LOO comparison** (top row = best):

| Model | elpd_diff | se_diff |
|---|---|---|
| Richards | 0.0 | 0.0 |
| Logistic | 0.0 | 0.9 |
| Gompertz | −1.4 | 2.0 |

![Posterior predictive comparison](figures/08_posterior_predictive.png)

## Findings

- **Logistic and Richards fit almost equally well.** Richards has the lowest error, but on LOO it is level with Logistic (difference 0.0, se 0.9).
- **Gompertz fits worst.** It overshoots the plateau (about 83–85) when the data levels off around 80–82.
- **Coral cover levels off at about 80.** K is the most stable parameter in every model.
- **Growth is slightly asymmetric.** Richards gives β ≈ 0.72, below the symmetric logistic value of 1.
- **The starting value C0 is hard to pin down.** There is little early data, so C0 has wide uncertainty.
- A model with steadier parameters is not always the better predictor: Richards has more uncertainty in r but predicts best.

## Project structure

```
coral-reef-growth-bayesian/
├── data/coralreef.csv          11 observations: time (t) and hard coral cover
├── stan/
│   ├── logistic_growth.stan
│   ├── gompertz_growth.stan
│   └── richards_growth.stan
├── R/
│   ├── 01_fit_growth_models.R  fit all 3 models, summaries, curve plots, SSE
│   └── 02_validate_models.R    LOO comparison and posterior predictive check
└── figures/                    all charts (made by the scripts)
```

## How to run

1. Install R packages: `cmdstanr`, `posterior`, `bayesplot`, `loo`
2. Install CmdStan once: `cmdstanr::install_cmdstan()`
3. Open `coral-reef-growth-bayesian.Rproj` in RStudio
4. Run `R/01_fit_growth_models.R`, then `R/02_validate_models.R`

A fixed seed is used, so results repeat on the same computer. They may differ slightly on other systems.

## Limitations

- Only 11 data points, so uncertainty is high and LOO is less reliable (some Pareto k values are high)
- Little data at the start of recovery, so the starting value C0 is weakly identified
- Normal noise is assumed to be the same size at every time point

## Tools

R, Stan (via `cmdstanr`), `posterior`, `bayesplot`, `loo`

## Author

Uchechukwu U. Nnorom
