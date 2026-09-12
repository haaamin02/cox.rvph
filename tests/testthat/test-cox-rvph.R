test_that("cox.rvph checks invalid arguments", {
  
  dat <- data.frame(
    time = c(1, 2, 3, 4, 5, 6),
    event = c(1, 0, 1, 0, 1, 1),
    x = c(0.2, 0.4, 0.1, 0.7, 0.5, 0.3)
  )
  
  expect_error(
    cox.rvph(
      data = dat,
      time = "time",
      event = "event",
      covariate = "x",
      p_threshold = 2
    ),
    "p_threshold must be a single numeric value between 0 and 1"
  )
  
  expect_error(
    cox.rvph(
      data = dat,
      time = "time",
      event = "event",
      covariate = "x",
      max_K = 1
    ),
    "max_K must be a single integer greater than or equal to 2"
  )
  
  expect_error(
    cox.rvph(
      data = dat,
      time = "wrong_time",
      event = "event",
      covariate = "x"
    ),
    "time/event/covariate not found in data"
  )
  
  dat_bad_event <- dat
  dat_bad_event$event <- c(1, 0, 2, 0, 1, 1)
  
  expect_error(
    cox.rvph(
      data = dat_bad_event,
      time = "time",
      event = "event",
      covariate = "x"
    ),
    "event"
  )
  
  dat_negative_time <- dat
  dat_negative_time$time[1] <- -1
  
  expect_error(
    cox.rvph(
      data = dat_negative_time,
      time = "time",
      event = "event",
      covariate = "x"
    ),
    "time"
  )
  
  dat_zero_time <- dat
  dat_zero_time$time[1] <- 0
  
  expect_error(
    cox.rvph(
      data = dat_zero_time,
      time = "time",
      event = "event",
      covariate = "x",
      method = "step"
    ),
    "time"
  )
  
  expect_error(
    cox.rvph(
      data = dat,
      time = "time",
      event = "event",
      covariate = "x",
      adjust_vars = "not_a_variable"
    ),
    "adjust"
  )
})

test_that("step method returns a cox.rvph object", {
  
  skip_if_not_installed("KMsurv")
  
  data("psych", package = "KMsurv")
  psych$sex <- factor(psych$sex)
  
  fit <- cox.rvph(
    data = psych,
    time = "time",
    event = "death",
    covariate = "age",
    adjust_vars = "sex",
    method = "step",
    verbose = FALSE
  )
  
  expect_s3_class(fit, "cox.rvph")
  expect_true(!is.null(fit$K))
  expect_true(!is.null(fit$tau))
  expect_true(!is.null(fit$fit))
})

test_that("timev method returns a cox.rvph object", {
  
  data("pbc", package = "survival")
  
  pbc$status2 <- ifelse(pbc$status == 2, 1, 0)
  pbc$ascites <- factor(pbc$ascites)
  
  fit <- cox.rvph(
    data = pbc,
    time = "time",
    event = "status2",
    covariate = "bili",
    adjust_vars = c("ascites", "edema", "protime"),
    method = "timev",
    verbose = FALSE
  )
  
  expect_s3_class(fit, "cox.rvph")
  expect_true(!is.null(fit$selected_g))
  expect_true(!is.null(fit$AIC))
  expect_true(!is.null(fit$fit))
})
