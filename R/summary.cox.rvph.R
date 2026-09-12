#' Summarize a cox.rvph Object
#'
#' @param object An object of class \code{"cox.rvph"}.
#' @param ... Additional arguments, currently unused.
#'
#' @return The input \code{"cox.rvph"} object, returned invisibly.
#'
#' @export
summary.cox.rvph <- function(object, ...) {
  
  if (!is.null(object$K)) {
    
    cat("Summary of cox.rvph fit\n")
    cat("Method: step\n")
    cat("Number of segments:", object$K, "\n")
    cat(
      "Split point(s):",
      paste(object$tau, collapse = ", "),
      "\n\n"
    )
    
    cat("Proportional hazards test:\n\n")
    print(object$zph)
    
    cat("\nCox proportional hazards model:\n\n")
    print(summary(object$fit))
  }
  
  if (!is.null(object$selected_g)) {
    
    cat("Summary of cox.rvph fit\n")
    cat("Method: time-varying coefficient\n")
    cat(
      "Selected time function:",
      object$selected_g,
      "\n\n"
    )
    
    cat("AIC values:\n")
    print(data.frame(
      Model = names(object$AIC),
      AIC = as.numeric(object$AIC),
      row.names = NULL
    ))
    
    cat("\nCox proportional hazards model:\n\n")
    print(summary(object$fit))
  }
  
  invisible(object)
}
