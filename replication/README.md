
# Replication Materials

This directory contains the R script for reproducing the real-data analyses and simulation studies presented in the accompanying manuscript.

## Requirements

The analyses were conducted using `cox.rvph` version 0.2.1.

The following R packages are required:

- survival
- KMsurv
- cox.rvph (version 0.2.1)

The simulation studies use the `parallel` package included with R.

## Installation

```r
install.packages(c("survival", "KMsurv", "remotes"))

remotes::install_github(
  "haaamin02/cox.rvph",
  ref = "v0.2.1"
)
```

## Instructions

Download or clone the repository and set the working directory to the `replication/` directory.

Run the following command in R:

```r
source("replication.R", echo = TRUE)
```

Alternatively, run the script from the command line:

```bash
Rscript replication.R
```

The script automatically creates a `results/` directory for the simulation outputs.

## Real-Data Analyses

The script reproduces the illustrative examples using two publicly available survival datasets:

- `psych` from the `KMsurv` package: stepwise approach.
- `pbc` from the `survival` package: stepwise and time-varying coefficient approaches.

The analyses include assessment of the proportional hazards assumption, model fitting, and summaries of the fitted models.

## Simulation Studies

| Setting | Stepwise approach | Time-varying coefficient approach |
|---|---:|---:|
| Sample size | 300 | 500 |
| Number of replicates | 300 | 300 |
| Maximum worker processes | 4 | 4 |

Each simulation replicate receives its own fixed random seed to facilitate reproducibility regardless of parallel execution order.

The total execution time depends on the available computational resources.

## Output Files

The following CSV files are generated in the `results/` directory.

| File | Description |
|---|---|
| `table3.csv` | Segment selection in the stepwise approach |
| `table4.csv` | Estimation performance of the stepwise approach |
| `table5.csv` | Time-function selection in the time-varying coefficient approach |
| `table6.csv` | Estimation performance of the time-varying coefficient approach |

The real-data analysis results and session information are displayed in the R console.

## Data Availability

The datasets used in the illustrative examples are publicly available through the R packages `KMsurv` (`psych`) and `survival` (`pbc`).

The simulation data are generated programmatically within the replication script. No external data files are required.
