#' Print a cox.rvph Object
#'
#' @param x An object of class \code{"cox.rvph"}.
#' @param ... Additional arguments, currently unused.
#'
#' @export
print.cox.rvph <- function(x, ...) {
  
  if (!is.null(x$K)) {
    cat("cox.rvph fit\n")
    cat("Method: step\n")
    cat("Number of segments:", x$K, "\n")
    cat("Split point(s):", paste(x$tau, collapse = ", "), "\n")
    cat("Global PH test p-value:", x$p_value, "\n")
    
    if (x$p_value > x$p_threshold) {
      cat(
        paste0(
          "PH assumption satisfied (p > ",
          x$p_threshold,
          ")\n"
        )
      )
    } else {
      cat("PH assumption NOT satisfied up to max_K\n")
    }
    
    cat("\nCoefficients:\n")
    print(stats::coef(x$fit), digits = 4)
  }
  
  if (!is.null(x$selected_g)) {
    cat("cox.rvph fit\n")
    cat("Method: time-varying coefficient\n")
    cat("Selected time function:", x$selected_g, "\n")
    
    cat("\nCoefficients:\n")
    print(stats::coef(x$fit), digits = 4)
  }
  
  invisible(x)
}