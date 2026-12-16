

PairwiseEquivalence <- function(gpq, el, alpha = 0.05) {

  gpq_theta <- gpq$gpq.theta
  gpq_delta <- gpq$gpq.delta
  gpq_residual <- gpq$gpq.residual.var
  gpq_check <- gpq$gpq.check.var

  # 1. Point estimate and upper confidence limit on theta scale ----

  # theta_point <- median(gpq_theta)
  theta_point <- gpq$theta.point

  theta_upp <- gpq$theta.upp

  # 2. Map to Equivalence Limit Scaled Difference (ELSD) scale ----

  # Compute denominator GPQ(EL.theta)
  inside_sqrt <- (el$EL.theta * (2 * gpq_check + 2 * gpq_residual)) -
    gpq_check - 2 * gpq_residual
  gpq_EL.theta <- sqrt(pmax(1e-8, inside_sqrt)) #????

  gpq_ELSD <- gpq_delta / gpq_EL.theta

  # Median on ELSD scale (point estimate)
  elsd_point <- median(gpq_ELSD)

  # Difference test confidence interval (1 - alpha level)
  diff_ci_lower <- quantile(gpq_ELSD, probs = alpha / 2)
  diff_ci_upper <- quantile(gpq_ELSD, probs = 1 - alpha / 2)

  # Equivalence test interval [-L, +L] on ELSD scale
  # Equivalence is demonstrated if theta_upp / EL_theta < 1
  eq_ratio <- theta_upp / el$EL.theta

  # Combined Interval Construction
  if (elsd_point >= 0) {
    comb_lower <- diff_ci_lower
    comb_upper <- max(diff_ci_upper, 1.0 * sqrt(max(0, eq_ratio)))
  } else {
    comb_lower <- min(diff_ci_lower, -1.0 * sqrt(max(0, eq_ratio)))
    comb_upper <- diff_ci_upper
  }

  # 3. EFSA 4-Category Decision Logic ----
  # Equivalence Region on ELSD scale is [-1, +1]
  is_inside <- (comb_lower >= -1.0) && (comb_upper <= 1.0)
  point_inside <- (elsd_point >= -1.0) && (elsd_point <= 1.0)

  if (eq_ratio < 1.0 && is_inside) {
    cat_num <- "Category I"
    cat_label <- "Equivalent"
  } else if (point_inside) {
    cat_num <- "Category II"
    cat_label <- "Equivalent More Likely Than Not"
  } else if (!point_inside && ((comb_lower <= 1.0 && comb_upper >= -1.0))) {
    cat_num <- "Category III"
    cat_label <- "Non-Equivalent More Likely Than Not"
  } else {
    cat_num <- "Category IV"
    cat_label <- "Non-Equivalent"
  }

  return(list(theta.point = theta_point,
              theta.upp = theta_upp,
              EL.theta = el$EL.theta,
              eq.ratio = eq_ratio,
              elsd.point = elsd_point,
              comb.interval = c(lower = unname(comb_lower),
                                upper = unname(comb_upper)),
              efsa_category = c(category = cat_num,
                                outcome = cat_label),
              p_value = mean(gpq_theta >= el$EL.theta)))

}
