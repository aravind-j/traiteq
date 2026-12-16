
#' Desired Power Simulation to Estimate Equivalence Limits
#'
#' Estimate the equivalence limits (\mjseqn{\hat{EL}_{\theta}}) defined by the
#' desired power (\mjseqn{1 - \beta}) according to the \emph{DesPow} method of
#' \insertCite{engel_equivalence_2021;textual}{traiteq}. \loadmathjax
#'
#' The equivalence limits (\mjseqn{\hat{EL}_{\theta}}) are estimated using the
#' \emph{DesPow} simulation approach as follows.
#'
#' \enumerate{
#'   \item Simulate \mjseqn{M} datasets under the scenario where genotypes
#'   \mjseqn{i} and \mjseqn{j} are
#'   \describe{
#'     \item{a.}{just another pair drawn from the check population
#'     (Background-Informed Repeatability Model:
#'     \mjseqn{\Delta_{ij}^* \sim N(0, 2\hat{\sigma}_C^2)}) or}
#'     \item{b.}{are identical (Residual-Only Repeatability Model:
#'     \mjseqn{\Delta_{ij}^* = 0})}.
#'     }
#'   \item For each simulated dataset \mjseqn{m} in \mjseqn{M} calculate the
#'   upper confidence limit \mjseqn{\theta^*_{upp_{m}}}.
#'   \item Set the equivalence limits (\mjseqn{\hat{EL}_{\theta}}) as the
#'   \mjseqn{100(1-\beta)}th percentile of the empirical distribution
#'   \mjseqn{ \lbrace \theta_{upp_1}^*, \dots, \theta_{upp_M}^* \rbrace }.
#' }
#'
#' @inheritParams DrawGPQ residual.ms check.ms gxe.ms residual.df check.df
#' @inheritParams DrawGPQ gxe.df n.eff n.env delta.se check.df R alpha
#' @param target.power Desired power (\mjseqn{1 - \beta}). Default is 0.95.
#' @param M Number of simulated safe datasets. Default is 1000.
#'
#' @returns The equivalence limits value.
#' @export
#'
#' @references
#'
#' \insertAllCited{}
#'
#' @examples
DesPow <- function(residual.ms, check.ms = 0, gxe.ms = 0,
                   residual.df, check.df = 0, gxe.df = 0,
                   n.eff = 1, n.env = 1,  delta.se,
                   target.power = 0.95, alpha = 0.05,
                   M = 1000, R = 10000) {

  # Estimate variance components from observed ANOVA parameters
  # (Point estimates)
  residual.var <- residual.ms

  if (check.ms !=0 && check.df > 0) {
    if (gxe.ms != 0 && gxe.df > 0 && n.env > 1) {
      # With GxE
      gxe.var <- max(0, ((gxe.ms - residual.ms)/n.env))
      check.var <-  max(0, ((check.ms - gxe.ms)/(n.eff * n.env)))
    } else{
      # Without GxE
      gxe.var <- 0
      check.var <-  max(0, ((check.ms - residual.ms)/n.eff))
    }
  } else {
    check.var <- 0
    gxe.var <- 0 # ?????
    # gxe.var <- max(0, ((gxe.ms - residual.ms)/n.env))
  }

  # Vector to store upper confidence limits from M safe case datasets
  theta.upp_sim <- numeric(M)

  for (m in 1:M) {
    # Simulate true difference under the safe-case scenario

    if (check.df > 0 && check.ms > 0) {
      ## Background + Repeatability model
      ## Candidate pair is drawn from check distribution
      delta.sim <- rnorm(1, mean = 0,
                         sd = sqrt(2 * check.var))
    } else {
      ## Repeatability-only model
      ## Candidate pair is drawn from identical pairs
      delta.sim <- 0
    }

    # Compute theta.upp for the simulated safe dataset
    res_sim <- DrawGPQ(delta = delta.sim,
                       delta.se = delta.se,
                       residual.ms = residual.var,
                       check.ms = check.var,
                       gxe.ms = gxe.var,
                       residual.df = residual.df,
                       check.df = check.df,
                       gxe.df = gxe.df,
                       n.eff = n.eff, n.env = n.env,
                       R = R, alpha = alpha)
    theta.upp_sim[m] <- res_sim$theta.upp
  }

  # Fetch equivalence limit as the target.power percentile
  # of simulated theta.upp values
  EL.theta <- quantile(theta.upp_sim, probs = target.power, names = FALSE)

  return(list(theta.upp_sim = theta.upp_sim,
              EL.theta = EL.theta))

}
