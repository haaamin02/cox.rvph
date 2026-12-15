# --------------------------------------------------------------
# Replication materials for all results from the manuscript
# --------------------------------------------------------------

# --------------------------------------------------------------
# Required packages
# --------------------------------------------------------------

library("survival")
library("KMsurv")
library("cox.rvph") # Version 0.2.1

# --------------------------------------------------------------
# Create output directory
# --------------------------------------------------------------

dir.create("results", showWarnings = FALSE)

# --------------------------------------------------------------
# Section Examples - Real data analysis: "step" method example
# --------------------------------------------------------------

# Loading data
data("psych")

# Preprocessing
psych$sex <- as.factor(psych$sex)

# Assessing the PH assumption
fit <- coxph(
  Surv(time, death) ~ sex + age,
  data = psych
)
cox.zph(fit)

# Applying the "step" method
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

# Summarizing the standard Cox model
summary(fit)

# --------------------------------------------------------------
# Section Examples - Real data analysis: "timev" method example
# --------------------------------------------------------------

# Loading data
data("pbc")

# Preprocessing
pbc$status2 <- ifelse(pbc$status == 2, 1, 0)
pbc$ascites <- factor(pbc$ascites)

# Assessing the PH assumption
fit <- coxph(
  Surv(time, status2) ~ bili + ascites + edema + protime,
  data = pbc
)
cox.zph(fit)

# Applying the "step" method
fit_step_pbc <- cox.rvph(
  data = pbc,
  time = "time",
  event = "status2",
  covariate = "bili",
  adjust_vars = c("ascites", "edema", "protime"),
  method = "step",
  max_K = 6
)

print(fit_step_pbc)

# Applying the "timev" method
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

# --------------------------------------------------------------
# Section Examples - Simulation study: "step" method simulation
# Output: Table 2, Table 3
# --------------------------------------------------------------

# Simulation settings

n <- 300
B <- 300

tau_true <- 5
lambda0 <- 0.1

max_K_sim <- 4
p_threshold_sim <- 0.05

HR1_before_true <- 3
HR1_after_true  <- 0.7

beta1_before_true <- log(HR1_before_true)
beta1_after_true  <- log(HR1_after_true)

beta2_true <- 0.5
beta3_true <- -0.4

# One simulation replicate

run_one_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Covariates
  
  x1 <- rnorm(n, mean = 0, sd = 1)
  x2 <- rnorm(n, mean = 0, sd = 1)
  x3 <- rbinom(n, size = 1, prob = 0.4)
  
  # Linear predictors before and after the true split point
  
  lp_before <- beta1_before_true * x1 +
    beta2_true * x2 +
    beta3_true * x3
  
  lp_after <- beta1_after_true * x1 +
    beta2_true * x2 +
    beta3_true * x3
  
  # Piecewise exponential hazards
  
  rate_before <- lambda0 * exp(lp_before)
  rate_after  <- lambda0 * exp(lp_after)
  
  # Event times by inverse cumulative hazard
  
  u <- runif(n)
  e <- -log(u)
  
  event_before_tau <- e <= rate_before * tau_true
  
  T <- ifelse(
    event_before_tau,
    e / rate_before,
    tau_true +
      (e - rate_before * tau_true) / rate_after
  )
  
  # Independent right censoring
  
  C <- runif(n, min = 10, max = 20)
  
  time <- pmin(T, C)
  event <- as.integer(T <= C)
  
  sim_data <- data.frame(
    time = time,
    event = event,
    x1 = x1,
    x2 = x2,
    x3 = x3
  )
  
  # Apply the proposed step method
  
  result <- tryCatch(
    cox.rvph(
      data = sim_data,
      time = "time",
      event = "event",
      covariate = "x1",
      adjust_vars = c("x2", "x3"),
      method = "step",
      max_K = max_K_sim,
      p_threshold = p_threshold_sim,
      verbose = FALSE
    ),
    error = function(e) NULL
  )
  
  # Failed replicate
  
  if (is.null(result) ||
      is.null(result$fit) ||
      is.null(result$K)) {
    
    return(
      data.frame(
        K_hat = NA_integer_,
        tau_hat = NA_real_,
        HR_before_hat = NA_real_,
        HR_after_hat = NA_real_
      )
    )
  }
  
  # For estimation performance, retain split point and HRs only
  # when the true two-segment structure is selected
  
  if (result$K == 2) {
    
    coef_hat <- coef(result$fit)
    
    tau_hat <- as.numeric(result$tau[1])
    HR_before_hat <- exp(unname(coef_hat["x1_seg1"]))
    HR_after_hat  <- exp(unname(coef_hat["x1_seg2"]))
    
  } else {
    
    tau_hat <- NA_real_
    HR_before_hat <- NA_real_
    HR_after_hat <- NA_real_
  }
  
  data.frame(
    K_hat = result$K,
    tau_hat = tau_hat,
    HR_before_hat = HR_before_hat,
    HR_after_hat = HR_after_hat
  )
}


# Run 300 simulation replicates in parallel

# Use at most 4 worker processes to avoid excessive resource use.

n_cores <- min(4, max(1, parallel::detectCores() - 1))

cl <- parallel::makeCluster(n_cores)

# Load required packages in each worker process.

invisible(
  parallel::clusterEvalQ(
    cl,
    {
      library("survival")
      library("cox.rvph")
    }
  )
)

# Export objects required by run_one_simulation() to each worker.

parallel::clusterExport(
  cl,
  varlist = c(
    "run_one_simulation",
    "n",
    "tau_true",
    "lambda0",
    "max_K_sim",
    "p_threshold_sim",
    "beta1_before_true",
    "beta1_after_true",
    "beta2_true",
    "beta3_true"
  ),
  envir = environment()
)

# Each replicate receives its own fixed seed.
# Thus, the simulation is reproducible regardless of parallel execution order.

simulation_results <- do.call(
  rbind,
  parallel::parLapply(
    cl,
    seq_len(B),
    function(b) {
      run_one_simulation(seed = 611 + b)
    }
  )
)

parallel::stopCluster(cl)

# Table 2: Segment selection

K_frequency <- as.numeric(
  table(
    factor(
      simulation_results$K_hat,
      levels = 2:max_K_sim
    )
  )
)

table2 <- data.frame(
  `Number of segments` = as.character(2:max_K_sim),
  Frequency = K_frequency,
  Percent = sprintf("%.1f%%", 100 * K_frequency / B),
  check.names = FALSE
)

write.csv(table2, "results/table2.csv", row.names = FALSE)

# Table 3: Estimation performance among K = 2 replicates

correct_model <- simulation_results[
  simulation_results$K_hat == 2 &
    !is.na(simulation_results$K_hat),
  ,
  drop = FALSE
]

summarize_estimate <- function(x, true_value) {
  
  x <- x[!is.na(x)]
  
  mean_est <- mean(x)
  bias <- mean_est - true_value
  sd_est <- sd(x)
  rmse <- sqrt(mean((x - true_value)^2))
  
  c(
    True = true_value,
    Mean = mean_est,
    Bias = bias,
    SD = sd_est,
    RMSE = rmse
  )
}

table3 <- rbind(
  `Selected split point` =
    summarize_estimate(
      correct_model$tau_hat,
      tau_true
    ),
  
  `HR before split point` =
    summarize_estimate(
      correct_model$HR_before_hat,
      HR1_before_true
    ),
  
  `HR after split point` =
    summarize_estimate(
      correct_model$HR_after_hat,
      HR1_after_true
    )
)

table3 <- data.frame(
  Parameter = rownames(table3),
  round(table3, 3),
  row.names = NULL,
  check.names = FALSE
)

write.csv(table3, "results/table3.csv", row.names = FALSE)

# Paper outputs only

table2
table3

# --------------------------------------------------------------
# Section Examples - Simulation study: "timev" method simulation
# Output: Table 4, Table 5
# --------------------------------------------------------------


# Simulation settings

n <- 500
B <- 300

lambda0 <- 0.04

beta1_true <- log(2)
gamma_true <- -0.6

beta2_true <- 0.5
beta3_true <- -0.4

true_HR <- function(t) {
  exp(beta1_true + gamma_true * log(t + 1))
}

HR5_true  <- true_HR(5)
HR15_true <- true_HR(15)
HR30_true <- true_HR(30)


# One simulation replicate

run_one_timev_simulation <- function(seed = NULL) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Covariates
  x1 <- rnorm(n, mean = 0, sd = 1)
  x2 <- rnorm(n, mean = 0, sd = 1)
  x3 <- rbinom(n, size = 1, prob = 0.4)
  
  # Under
  # h_i(t) = lambda_i * (t + 1)^a_i
  #
  # where
  # lambda_i = lambda0 * exp(beta1*x1 + beta2*x2 + beta3*x3)
  # a_i      = gamma*x1
  
  lambda_i <- lambda0 * exp(
    beta1_true * x1 +
      beta2_true * x2 +
      beta3_true * x3
  )
  
  a_i <- gamma_true * x1
  p_i <- a_i + 1
  
  # Inverse cumulative hazard generation
  #
  # For p_i != 0,
  # H_i(t) = lambda_i * ((t + 1)^p_i - 1) / p_i
  #
  # When p_i < 0, H_i(infinity) is finite. If the exponential
  # draw exceeds this limit, the event time is infinite
  
  e <- rexp(n, rate = 1)
  
  T <- rep(Inf, n)
  
  near_zero <- abs(p_i) < 1e-10
  
  # p_i = 0: H_i(t) = lambda_i * log(t + 1)
  if (any(near_zero)) {
    T[near_zero] <- exp(e[near_zero] / lambda_i[near_zero]) - 1
  }
  
  # p_i != 0
  idx <- which(!near_zero)
  
  if (length(idx) > 0) {
    
    inside <- 1 + p_i[idx] * e[idx] / lambda_i[idx]
    
    finite_event <- inside > 0
    
    T[idx[finite_event]] <-
      inside[finite_event]^(1 / p_i[idx[finite_event]]) - 1
  }
  
  # Independent right censoring
  C <- runif(n, min = 30, max = 50)
  
  time <- pmin(T, C)
  event <- as.integer(T <= C)
  
  sim_data <- data.frame(
    time = time,
    event = event,
    x1 = x1,
    x2 = x2,
    x3 = x3
  )
  
  # Apply the proposed timev method
  result <- tryCatch(
    cox.rvph(
      data = sim_data,
      time = "time",
      event = "event",
      covariate = "x1",
      adjust_vars = c("x2", "x3"),
      method = "timev",
      verbose = FALSE
    ),
    error = function(e) NULL
  )
  
  # Failed replicate
  if (is.null(result) ||
      is.null(result$fit) ||
      is.null(result$selected_g)) {
    
    return(data.frame(
      success = FALSE,
      selected_g = NA_character_,
      beta1_hat = NA_real_,
      gamma_hat = NA_real_,
      HR5_hat = NA_real_,
      HR15_hat = NA_real_,
      HR30_hat = NA_real_
    ))
  }
  
  coef_hat <- coef(result$fit)
  
  beta1_hat <- if ("x1" %in% names(coef_hat)) {
    unname(coef_hat["x1"])
  } else {
    NA_real_
  }
  
  gamma_name <- grep(
    "^tt\\(x1\\)$",
    names(coef_hat),
    value = TRUE
  )
  
  gamma_hat <- if (length(gamma_name) == 1) {
    unname(coef_hat[gamma_name])
  } else {
    NA_real_
  }
  
  # The base model has no time interaction
  if (result$selected_g == "base") {
    gamma_hat <- 0
  }
  
  
  selected_g_fun <- switch(
    result$selected_g,
    base      = function(t) 0,
    linear    = function(t) t,
    log       = function(t) log(t + 1),
    sqrt      = function(t) sqrt(t),
    quadratic = function(t) t^2,
    inverse   = function(t) 1 / (t + 1)
  )
  
  # Time-specific HRs are evaluated using whichever function
  # was selected in that successful replicate
  HR_hat <- function(t) {
    exp(beta1_hat + gamma_hat * selected_g_fun(t))
  }
  
  data.frame(
    success = TRUE,
    selected_g = result$selected_g,
    beta1_hat = beta1_hat,
    gamma_hat = gamma_hat,
    HR5_hat = HR_hat(5),
    HR15_hat = HR_hat(15),
    HR30_hat = HR_hat(30)
  )
}


# Run 300 simulation replicates in parallel

# Use at most 4 worker processes to avoid excessive resource use.

n_cores <- min(4, max(1, parallel::detectCores() - 1))

cl <- parallel::makeCluster(n_cores)

# Load required packages in each worker process.

invisible(
  parallel::clusterEvalQ(
    cl,
    {
      library("survival")
      library("cox.rvph")
    }
  )
)

# Export objects required by run_one_timev_simulation().

parallel::clusterExport(
  cl,
  varlist = c(
    "run_one_timev_simulation",
    "n",
    "lambda0",
    "beta1_true",
    "gamma_true",
    "beta2_true",
    "beta3_true"
  ),
  envir = environment()
)

# Each replicate receives its own fixed seed.
# Thus, the simulation is reproducible regardless of parallel execution order.

timev_simulation_results <- do.call(
  rbind,
  parallel::parLapply(
    cl,
    seq_len(B),
    function(b) {
      run_one_timev_simulation(seed = 611 + b)
    }
  )
)

parallel::stopCluster(cl)


# Table 4: Function selection

candidate_names <- c(
  "base",
  "linear",
  "log",
  "sqrt",
  "quadratic",
  "inverse"
)

candidate_labels <- c(
  "base",
  "linear",
  "logarithmic",
  "square-root",
  "quadratic",
  "inverse"
)

function_frequency <- as.numeric(
  table(
    factor(
      timev_simulation_results$selected_g,
      levels = candidate_names
    )
  )
)

table4 <- data.frame(
  `Time function` = candidate_labels,
  Frequency = function_frequency,
  Percent = sprintf("%.1f%%", 100 * function_frequency / B),
  check.names = FALSE
)

write.csv(table4, "results/table4.csv", row.names = FALSE)

# Table 5: Estimation performance

# Evaluate beta1 and gamma only among replicates selecting the true log function
results_log <- subset(
  timev_simulation_results,
  success & selected_g == "log"
)

# Evaluate time-specific HRs across all successful replicates
successful_results <- subset(
  timev_simulation_results,
  success
)

summarize_estimate <- function(x, true_value) {
  
  x <- x[!is.na(x)]
  
  mean_est <- mean(x)
  bias <- mean_est - true_value
  sd_est <- sd(x)
  rmse <- sqrt(mean((x - true_value)^2))
  
  c(
    True = true_value,
    Mean = mean_est,
    Bias = bias,
    SD = sd_est,
    RMSE = rmse
  )
}

table5 <- rbind(
  `beta1` =
    summarize_estimate(
      results_log$beta1_hat,
      beta1_true
    ),
  
  `gamma` =
    summarize_estimate(
      results_log$gamma_hat,
      gamma_true
    ),
  
  `HR (t=5)` =
    summarize_estimate(
      successful_results$HR5_hat,
      HR5_true
    ),
  
  `HR (t=15)` =
    summarize_estimate(
      successful_results$HR15_hat,
      HR15_true
    ),
  
  `HR (t=30)` =
    summarize_estimate(
      successful_results$HR30_hat,
      HR30_true
    )
)

table5 <- data.frame(
  Parameter = rownames(table5),
  round(table5, 3),
  row.names = NULL,
  check.names = FALSE
)

write.csv(table5, "results/table5.csv", row.names = FALSE)

# Paper outputs only

table4
table5

# --------------------------------------------------------------
# Session information
# --------------------------------------------------------------

print(sessionInfo())
