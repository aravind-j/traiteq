
#' Generalized Pivotal Quantities (GPQ) Sampling
#'
#' Construct Weerahandi’s Generalized Pivotal Quantities (GPQs)
#' \insertCite{kang_statistical_2014,engel_equivalence_2021}{traiteq} to obtain
#' a distribution of the Distribution Wise Equivalence (DWE) Criterion
#' (\mjseqn{\theta_{DWE}}) for generalized inference and estimate the upper
#' confidence limit of DWE criterion as (\mjseqn{\theta_{upp}}) \loadmathjax.
#'
#' Because exact finite-sample sampling distributions for non-linear mixed model
#' functions do not exist, Weerahandi's Generalized Pivotal Quantities (GPQs)
#' are constructed from Henderson's Method III mean squares or REML variance
#' estimates for the parameters to calculate the Distribution Wise Equivalence
#' (DWE) Criterion (\mjseqn{\theta_{DWE}}) as follows.
#'
#' \describe{
#'   \item{\strong{Mean Difference GPQ}}{\mjsdeqn{GPQ_{\Delta_{ij}} =
#'   \hat{\Delta}_{ij} + Z \cdot SE(\hat{\Delta}_{ij})}
#'   Where \mjseqn{Z \sim N(0, 1)}}
#'   \item{\strong{Residual Error GPQ}}{\mjsdeqn{GPQ_{\sigma_E^2} =
#'   \frac{ms_E \cdot df_E}{U_E}}
#'   Where \mjseqn{U_E \sim \chi^2(df_E)}}
#'   \item{\strong{Check Variance GPQ}}{\mjsdeqn{GPQ_{\sigma_C^2} =
#'   \max\left(0, \frac{\frac{ms_C \cdot df_C}{U_C} -
#'   GPQ_{\sigma_E^2}}{n_{eff}}\right)}
#'   Where \mjseqn{U_C \sim \chi^2(df_C)}}
#'   \item{\strong{G \mjseqn{\times} E Variance GPQ}}{
#'   \mjsdeqn{GPQ_{\sigma_{GE}^2} = \max\left(0, \frac{\frac{ms_{GE}
#'   \cdot df_{GE}}{U_{GE}} - GPQ_{\sigma_E^2}}{n_{env}}\right)}
#'   Where \mjseqn{U_{GE} \sim \chi^2(df_{GE})}}
#' }
#'
#' Now \mjseqn{GPQ_{\theta}} can be estimated as follows.
#'
#' \mjsdeqn{GPQ_{\theta} = \frac{[GPQ_{\Delta_{ij}}]^2 + GPQ_{\sigma_C^2} +
#' 2GPQ_{\sigma_E^2}}{2(GPQ_{\sigma_C^2} + GPQ_{\sigma_E^2})}}
#'
#' If, from multi-environment experiment data, the genotype-by-environment
#' interaction variance \mjseqn{\sigma_{GE}^2} is also available, then
#' \mjseqn{GPQ_{\theta}} can be estimated as follows.
#'
#' \mjsdeqn{GPQ_{\theta}\ =\ \frac{\left [  GPQ_{\Delta_{ij}}\right ]^2 +
#' GPQ_{\sigma_C^2} + 2(GPQ_{\sigma_E^2} +
#' GPQ_{\sigma_{GE}^2})}{2(GPQ_{\sigma_C^2} +
#' GPQ_{\sigma_E^2} + GPQ_{\sigma_{GE}^2})}}
#'
#' For a general significance level \mjseqn{\alpha}, the upper confidence limit
#' of \mjseqn{\theta_{DWE}} is then taken as \mjseqn{(1 - \alpha)}th quantile or
#' \mjseqn{100(1-\alpha)}th percentile of this empirical \mjseqn{GPQ_{\theta}}
#' distribution. This can be then considered as an upper estimate of how
#' different two genotypes might be.
#'
#' @param delta Estimated difference between the means of the two accessions
#'   being tested for duplication (\mjseqn{\hat{\Delta}_{ij}^2}).
#' @param delta.se Standard error of the mean difference
#'   \mjseqn{\hat{\Delta}_{ij}^2} (\mjseqn{SE(\hat{\Delta}_{ij}^2})).
#' @param residual.ms Mean square for residual experimental error.
#' @param check.ms Mean square for check genotypes.
#' @param gxe.ms Mean square for genotype-by-environment interaction.
#' @param residual.df Degrees of freedom for error.
#' @param check.df Degrees of freedom for check genotypes.
#' @param gxe.df Degrees of freedom for genotype-by-environment interaction.
#' @param n.eff Effective replication number for check variance component.
#' @param n.env Number of environments (for genotype-by-environment
#'   interaction).
#' @param R Number of GPQ draws. Default is 10000.
#' @param alpha Significance level. Default is 0.05.
#'
#' @returns A list of GPQ values.
#' @export
#'
#' @references
#'
#' \insertAllCited{}
#'
#' @examples
DrawGPQ <- function(delta, delta.se,
                    residual.ms, check.ms = 0, gxe.ms = 0,
                    residual.df, check.df = 0, gxe.df = 0,
                    n.eff = 1, n.env = 1, R = 10000,
                    alpha = 0.05) {

  # Mean Difference ----

  ## Random standard normal draws
  Z <- rnorm(R, mean = 0, sd = 1)

  ## Construct GPQ for the mean difference
  gpq.delta <- delta + Z * delta.se
  gpq.delta.sq <- gpq.delta^2

  # Residual Error Variance  ----

  ## Random chi-square draws
  UE <- rchisq(R, df = residual.df)

  ## Construct GPQ for the errror variance
  gpq.residual.var <- (residual.ms * residual.df) / UE

  # Check Variance, if applicable   ----
  if (check.ms !=0 && check.df > 0) {

    ## Random chi-square draws
    UC <- rchisq(R, df = check.df)

    ## Construct GPQ for the check variance

    ### Backround + Repeatability

    gpq.check.ms <- (check.ms * check.df) / UC

    # GxE Variance, if applicable   ----
    if (gxe.ms != 0 && gxe.df > 0 && n.env > 1) {

      ## Random chi-square draws
      UGE <- rchisq(R, df = gxe.df)

      ## Construct GPQ for the GxE Variance
      gpq.gxe.ms <- (gxe.ms * gxe.df) / UGE
      gpq.gxe.var <- pmax(0, (gpq.gxe.ms - gpq.residual.var) / n.env)

      ### GPQ for the check Variance with GxE
      gpq.check.var <- pmax(0, (gpq.check.ms - gpq.gxe.ms) / (n.eff * n.env))

    } else {
      gpq.gxe.var <- rep(0, R)

      ### GPQ for the check Variance without GxE
      gpq.check.var <- pmax(0, (gpq.check.ms - gpq.residual.var) / n.eff)
    }

  } else {

    ### Only repetability
    gpq.check.var <- rep(0, R)
    gpq.gxe.var <- rep(0, R)
  }

  # GPQ for DWE Criterion ----
  gpq.theta <- dwe(delta.sq = gpq.delta.sq,
                   residual.var = gpq.residual.var,
                   check.var = gpq.check.var,
                   gxe.var = gpq.gxe.var)

  # Extract theta_upp (100(1-alpha)% confidence limit) ----
  theta.upp <- quantile(gpq.theta, probs = 1 - alpha, names = FALSE)

  # Point estimate of theta ----
  theta.point <- dwe(delta.sq = delta^2,
                     residual.var = residual.ms,
                     check.var = if (gxe.ms != 0 && gxe.df > 0 && n.env > 1) {
                       # With GxE
                       max(0, ((check.ms - gxe.ms)/(n.eff * n.env)))
                     } else{
                       # Without GxE
                       max(0, ((check.ms - residual.ms)/n.eff))
                     },
                     gxe.var = max(0, ((gxe.ms - residual.ms)/n.env)))

  return(list(theta.upp = theta.upp,
              gpq.theta = gpq.theta,
              theta.point = theta.point,
              gpq.delta = gpq.delta,
              gpq.residual.var = gpq.residual.var,
              gpq.check.var = gpq.check.var,
              gpq.gxe.var = gpq.gxe.var))

}
