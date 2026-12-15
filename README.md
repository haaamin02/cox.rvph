
# cox.rvph

[![CRAN version](https://www.r-pkg.org/badges/version/cox.rvph)](https://CRAN.R-project.org/package=cox.rvph)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE.md)

**Remedy for Violations of the Proportional Hazards Assumption in Cox Proportional Hazards Models**

## Overview

`cox.rvph` is an open-source R package designed to address violations of the proportional hazards (PH) assumption in Cox regression models.

The package provides a unified interface for two complementary approaches to modeling non-proportional covariate effects:

- **Stepwise approach (`method = "step"`)**: Divides the follow-up period into discrete time intervals and estimates interval-specific hazard ratios.
- **Time-varying coefficient approach (`method = "timev"`)**: Models covariate effects as continuous functions of time.

By automating data transformation, split-point selection, and time-function selection, `cox.rvph` facilitates the application of these approaches in clinical, epidemiological, and other applied survival analyses.

## Key Features

- Automated data transformation for non-proportional hazards models.
- Automated selection of time split points.
- Estimation of interval-specific hazard ratios.
- AIC-based selection of time-transformation functions.
- Support for user-defined time-transformation functions.
- Adjustment for additional covariates.
- Dedicated `print()` and `summary()` methods.
- Integration with the R package `survival`.

## Installation

### From CRAN

```r
install.packages("cox.rvph")
```

### From GitHub

```r
# install.packages("remotes")
remotes::install_github("haaamin02/cox.rvph", ref = "v0.2.1")
```

## Dependencies

The package uses `survival` for Cox regression fitting and assessment of the proportional hazards assumption.

Suggested packages include:

- `KMsurv`: Example survival datasets.
- `knitr` and `rmarkdown`: Package documentation and vignette.
- `testthat`: Software testing.

## Quick Start

### 1. Stepwise Approach

The following example uses the `psych` dataset from the `KMsurv` package to model the non-proportional effect of age.

```r
library(survival)
library(KMsurv)
library(cox.rvph)

data("psych")

psych$sex <- as.factor(psych$sex)

# Fit a standard Cox proportional hazards model
fit <- coxph(
  Surv(time, death) ~ sex + age,
  data = psych
)

# Assess the proportional hazards assumption
cox.zph(fit)

# Apply the stepwise approach
fit_step <- cox.rvph(
  data = psych,
  time = "time",
  event = "death",
  covariate = "age",
  adjust_vars = "sex",
  method = "step"
)

print(fit_step)
summary(fit_step)
```

The stepwise approach provides interval-specific estimates of the covariate effect, allowing the hazard ratio to differ across follow-up periods.

### 2. Time-Varying Coefficient Approach

The following example uses the `pbc` dataset from the `survival` package to model the time-varying effect of serum bilirubin.

```r
data("pbc")

pbc$status2 <- ifelse(pbc$status == 2, 1, 0)
pbc$ascites <- factor(pbc$ascites)

# Fit a standard Cox proportional hazards model
fit <- coxph(
  Surv(time, status2) ~ bili + ascites + edema + protime,
  data = pbc
)

# Assess the proportional hazards assumption
cox.zph(fit)

# Apply the time-varying coefficient approach
fit_timev <- cox.rvph(
  data = pbc,
  time = "time",
  event = "status2",
  covariate = "bili",
  adjust_vars = c("ascites", "edema", "protime"),
  method = "timev"
)

print(fit_timev)
summary(fit_timev)
```

The time-varying coefficient approach compares the standard Cox model with models based on candidate time-transformation functions and selects the model with the smallest Akaike information criterion (AIC).

The default candidate functions are:

| Function | Transformation |
|---|---|
| Linear | `t` |
| Logarithmic | `log(t + 1)` |
| Square-root | `sqrt(t)` |
| Quadratic | `t^2` |
| Inverse | `1 / (t + 1)` |

### 3. Custom Time-Transformation Functions

Users can specify their own candidate functions through the `g_candidates` argument.

```r
g_candidates <- list(
  linear = function(t) t,
  exponential = function(t) exp(t / max(t))
)

fit_custom <- cox.rvph(
  data = pbc,
  time = "time",
  event = "status2",
  covariate = "bili",
  adjust_vars = c("ascites", "edema", "protime"),
  method = "timev",
  g_candidates = g_candidates
)

summary(fit_custom)
```

## Main Function

The main function of the package is `cox.rvph()`.

| Argument | Description |
|---|---|
| `data` | Input data frame |
| `time` | Name of the survival time variable |
| `event` | Name of the event indicator variable |
| `covariate` | Name of the continuous covariate for which the PH violation is addressed |
| `adjust_vars` | Names of additional adjustment covariates |
| `method` | Modeling approach: `"step"` or `"timev"` |
| `g_candidates` | List of candidate time-transformation functions |
| `max_K` | Maximum number of time segments considered |
| `p_threshold` | Significance threshold for the PH test in the stepwise approach |
| `verbose` | Whether to display progress messages |

The function returns an object of class `cox.rvph`, which can be inspected using `print()` and `summary()`.

## Scope and Limitations

- The package currently addresses non-proportional effects for one continuous covariate at a time.
- Observations with missing values in variables used for model fitting are excluded through complete-case analysis.
- Users are encouraged to assess the PH assumption before applying the package.
- Model selection results should be interpreted in the context of the research question and relevant statistical and clinical considerations.

## Documentation

Further documentation is available through:

- [CRAN package page](https://CRAN.R-project.org/package=cox.rvph)
- [Package vignette](vignettes/cox-rvph.Rmd)
- [Function documentation](man/)

Documentation can also be accessed directly in R:

```r
help(package = "cox.rvph")
?cox.rvph
vignette("cox-rvph", package = "cox.rvph")
```

## Reproducibility

Replication materials for the accompanying manuscript are provided in the `replication/` directory.

The replication script includes:

- Real-data analysis using the `psych` dataset.
- Real-data analysis using the `pbc` dataset.
- Simulation study for the stepwise approach.
- Simulation study for the time-varying coefficient approach.
- Generation of simulation result tables.

The simulation studies use fixed random seeds for individual replicates to facilitate reproducibility under parallel execution.

The analyses were conducted using `cox.rvph` version 0.2.1.

See the [replication instructions](replication/README.md) for details.

## Citation

If you use `cox.rvph` in your research, please cite the package.

```r
citation("cox.rvph")
```

Kim, H. (2026). *cox.rvph: Remedy for Violations of the Proportional Hazards Assumption in Cox Proportional Hazards Models*. R package version 0.2.1.

DOI: [10.32614/CRAN.package.cox.rvph](https://doi.org/10.32614/CRAN.package.cox.rvph)

## License

This package is distributed under the MIT License.

See [LICENSE.md](LICENSE.md) for details.

## Contact

**Hamin Kim**

Department of Statistics, Korea University

Email: haaamin@korea.ac.kr

For bug reports, questions, or suggestions, please use the [GitHub Issues](https://github.com/haaamin02/cox.rvph/issues) page.
