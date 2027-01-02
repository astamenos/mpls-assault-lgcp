# Minneapolis aggravated assault: a marked log-Gaussian Cox process

Where and when do aggravated assaults occur in Minneapolis (2020 to 2022), and which are domestic?

**Status:** the data is rebuilt. The production model fits are pending, so this repository reports no results yet.

## Data

| Source | Use |
| --- | --- |
| Minneapolis Open Data, crime | NIBRS aggravated assault cases; domestic flag from the city's domestic aggravated assault subset, matched on case number |
| ACS 2019 (`tidycensus`) | Population density, poverty, renter share, housing units |
| LEHD LODES 2019 | Job density, residential share |
| OpenStreetMap (ODbL) | Alcohol outlets, transit stops, police stations |
| TIGER/Line (`tigris`) | Water, roads |

5,948 cases, one row per case; 2,375 (40%) domestic.

## Model

Let $s \in D \subset \mathbb{R}^2$ (km, UTM 15N, water removed) and $t \in \{1,\dots,12\}$ index quarters. Events $(s_i,t_i)$ follow a log-Gaussian Cox process, each with a mark $Y_i \in \{0,1\}$ (1 = domestic).

### Intensity

```math
\log\lambda(s,t) = x(s)^\top\beta + \log\frac{\rho(s)}{\tilde\rho} + \sigma\,\tilde W(s) + \delta_{1t}
```

$\rho$ is resident population density and $\tilde\rho$ its geometric mean. $x(s)$ holds an intercept and standardized poverty, renter share, alcohol outlet density, job density, transit density, and distance to primary roads.

### Mark

```math
Y_i \mid s_i,t_i \sim \mathrm{Bernoulli}(\pi_i), \qquad \mathrm{logit}\,\pi_i = z_i^\top\gamma + \delta_{2t_i}
```

$z_i$ holds an intercept and standardized renter share, alcohol outlet density, residential share, hour (sine and cosine), weekend, and distance to water.

### Likelihood

The intensity is separable in space and time, so

```math
L = \prod_{i=1}^{n}\lambda(s_i,t_i)\,\pi_i^{Y_i}(1-\pi_i)^{1-Y_i}\;\exp\!\left(-\sum_{t=1}^{12}\int_D \lambda(s,t)\,ds\right)
```

with the integral approximated by $\sum_a |A_a|\,\lambda(s_a,t)$ over grid cells $A_a$.

### Spatial process

With knots $s^*_1,\dots,s^*_K$, correlation $C(d)=e^{-\phi d}$, knot matrix $C^*$, and $LL^\top = C^*$:

```math
w^* = Lz,\quad z\sim N(0,I_K), \qquad \tilde W(s) = c(s)^\top C^{*-1}\,(w^* - \bar w^*\mathbf{1})
```

where $c(s)_k = C(\lVert s-s^*_k\rVert)$. Knots are denser in high-event areas. $\phi$ is fixed from an empirical variogram of Poisson regression residuals.

### Temporal effects

```math
\delta_{lt} = \tau_l\,(u_{lt}-\bar u_l), \qquad u_{lt}\sim N(0,1), \quad l=1,2
```

### Priors

| Parameter | Prior |
| --- | --- |
| $\beta_k$ | $N(\hat\beta_k,\ v_\beta^2)$ |
| $\gamma_k$ | $N(0,\ v_\gamma^2)$ |
| $\log\sigma$ | $N(\log 1.5,\ 0.3^2)$ |
| $\log\tau_l$ | $N(\log\hat\tau_l,\ v_{\tau l}^2)$ |

Hats and $v$ come from preliminary GLMMs on the same data (empirical Bayes), which can understate posterior uncertainty.

## In progress: where are assaults disproportionately domestic?

A separate mark model adds a second spatial process and poverty rate:

```math
\mathrm{logit}\,\pi_i = z_i^\top\gamma + \sigma_2 W_2(s_i) + \delta_{2t_i}
```

Because the mark and intensity share no parameters, the mark model can be fit alone. Targets are $\exp\{\sigma_2 W_2(s)\}$ (odds ratio) and $\Pr\{W_2(s)>0 \mid \text{data}\}$.

## Usage

```r
Rscript scripts/refresh_data.R   # rebuild data (needs CENSUS_API_KEY in .Renviron)
source("master.R")               # fit the intensity and mark model (in R)
```

## Limitations

- Reported assaults only; reporting varies by place and relationship.
- "Domestic" is the police classification.
- ACS and job data predate the study period.
- Associations, not causal effects.

## Structure

```
master.R           # Entry point
R/                 # config, utils, dashboard helpers
analysis/          # data and model scripts
scripts/           # refresh_data.R
index.qmd, pages/  # Quarto site
themes/  tests/  data/  plots/  archive/
```

## How AI was used

<!-- Yours to write -->