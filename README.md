# DomesticAbuseLGCP

Bayesian spatiotemporal analysis of domestic assault point pattern data from Minneapolis (2020–2022) using a marked Log Gaussian Cox Process (LGCP) implemented in NIMBLE.

## Overview

The model jointly estimates:
- **Intensity** `λ(s, t)` — where and when aggravated assaults occur, as a function of spatial covariates (population density), a low-rank Gaussian Process spatial random effect, and year random effects
- **Mark** `P(domestic | s, t)` — the probability that an assault is domestic in nature, modeled as a logistic regression on call type features and year

Crime events are filtered to aggravated assault calls from the Minneapolis open crime dataset and classified as domestic or non-domestic based on offense type and initial call type.

## Data and attribution

This project utilizes several public datasets for its analysis:
- Minneapolis Open Data: Aggregated assault incidents from 2020–2022.
- US Census ACS (tidycensus): Population and poverty data by tract, sourced via the US Census Bureau.
- TIGER/Line (tigris): Geographic boundaries for water bodies and primary roads.
- OpenStreetMap (ODbL): Police station locations, contributing to spatial context.

The `Y` mark represents whether an incident was classified as domestic (1) or non-domestic (0). The `domestic_flag` is a call-type covariate derived from the initial call type text.

**Data Dictionary:**
| Variable | Description | Type | Notes |
| :--- | :--- | :--- | :--- |
| Offense | Primary offense code/description. | String | Categorical variable describing the nature of the assault. |
| Y | Mark variable (1=Domestic, 0=Non-domestic). | Binary | The primary outcome mark for LGCP analysis. |
| domestic_flag | Derived from initial call type text. | Binary | A covariate used in the logistic regression model. |
| other | Placeholder for future covariates. | String | To be populated with additional relevant features. |

**Data Counts (from `data/MPLS_crime.csv`):**
- Total rows: 20,892
- Y = 1 count: 2,742 rows
- domestic_flag = 1 count: 9,222 rows
- Offense "Non-Domestic" with `domestic_flag` = 1: 7,200 rows

## Usage

All scripts share globals set in `master.R` and must be run through it:

```r
source('master.R')
```

For a short diagnostic MCMC run (after data is loaded):

```r
result <- test_run(model_code, data_list, constants_list, cov_beta, cov_gamma, n_iter = 5000)
```

Production MCMC: 150,000 iterations, 50% burn-in, thinning by 10, 3 chains.

## Requirements

- R with packages: `nimble`, `spatstat`, `sf`, `tidyverse`, `tidycensus`, `tigris`, `osmdata`, `spdep`, `gstat`, `FNN`, `lme4`, `patchwork`, `cowplot`, `ggnewscale`, `scales`
- Census API key in `.Renviron` as `CENSUS_API_KEY` (required for ACS data)
- Internet access for live data pulls (crime API, OSM, TIGER)

## Structure

```
master.R         # Entry point; sets globals, sources all scripts in order
00_utils.R       # Helper functions, custom NIMBLE distributions
01_data.R        # Data ingestion, cleaning, spatial joins
02_model.R       # GP setup, NIMBLE model, MCMC
03_dashboard.R   # Helpers for the Quarto site
refresh_data.R   # Rebuilds data/MPLS_crime.csv (called by the render workflow)
R/config.R       # Shared constants
*.qmd, _quarto.yml, ouroboros-*.scss   # Quarto site
data/            # Raw inputs and processed CSV
plots/           # Output figures
```

## How AI was used

<!-- TODO(owner): tools used, tasks delegated, what you wrote, how output was verified. See issue #22. -->
