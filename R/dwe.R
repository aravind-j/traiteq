
#' Calculate Distribution Wise Equivalence (DWE) Criterion
#' (\mjseqn{\theta_{DWE}})
#'
#' Distribution Wise Equivalence (DWE) is an equivalence criteria which measures
#' how different two genotypes are compared with the variation that can be
#' normally expected
#' \insertCite{kang_statistical_2014,engel_equivalence_2021}{traiteq}.
#' \loadmathjax
#'
#' This can be estimated by analysis of data from a single- or multi-environment
#' field experiments evaluating sets of replicated or unreplicated candidate
#' accessions alongside replicated standard checks in a standard experimental
#' design such as randomized complete block, alpha lattice, or augmented
#' randomized complete block design.
#'
#' \subsection{Background-Informed Repeatability Model}{
#'
#' When normally expected variance is considered to include the genetic
#' variance estimated across a set of check genotypes along with the residual
#' variance, DWE criterion (\mjseqn{\theta_{DWE}}) can be estimated as follows.
#'
#' \mjsdeqn{\theta_{DWE} = \frac{\Delta_{ij}^2 + \sigma_C^2 + 2\sigma_E^2}{
#' 2 (\sigma_C^2 + \sigma_E^2) }}
#'
#' Where \mjseqn{\Delta_{ij}^2} is the difference between the means of the two
#' accessions being tested for duplication, \mjseqn{\sigma_E^2} is the residual
#' experimental error variance and \mjseqn{\sigma_C^2} is the genetic variance
#' across a set of check genotypes which is considered as a proxy for the
#' background natural variation.
#'
#' If, from multi-environment experiment data, the genotype-by-environment
#' interaction variance \mjseqn{\sigma_{GE}^2} is also available, then
#' \mjseqn{\theta_{DWE}} can be estimated as follows.
#'
#' \mjsdeqn{\theta_{DWE} = \frac{\Delta_{ij}^2 + \sigma_C^2 + 2(\sigma_E^2 +
#' \sigma_{GE}^2)}{2 (\sigma_C^2 + \sigma_E^2 + \sigma_{GE}^2) }}
#'
#' }
#'
#' \subsection{Residual-Only Repeatability Model}{
#'
#' When normally expected variance is considered to include only the residual
#' variance, DWE criterion (\mjseqn{\theta_{DWE}}) can be estimated as follows.
#'
#' \mjsdeqn{\theta_{DWE} = 1 + \frac{\Delta_{ij}^2 }{2\sigma_E^2}}
#'
#' If, from multi-environment experiment data, the genotype-by-environment
#' interaction variance \mjseqn{\sigma_{GE}^2} is also available, then
#' \mjseqn{\theta_{DWE}} can be estimated as follows.
#'
#' \mjsdeqn{\theta_{DWE} = 1 + \frac{\Delta_{ij}^2 }{2 (\sigma_E^2 + \sigma_{GE}^2)}}
#'
#' }
#'
#' @param delta.sq The difference between the means of the two accessions being
#'   tested for duplication (\mjseqn{\Delta_{ij}^2}).
#' @param residual.var The residual experimental error variance
#'   (\mjseqn{\sigma_E^2}).
#' @param check.var The genetic variance across check genotypes
#'   (\mjseqn{\sigma_C^2}).
#' @param gxe.var The genotype-by-environment interaction variance
#'   (\mjseqn{\sigma_{GE}^2}).
#'
#' @returns The Distribution Wise Equivalence (DWE) criterion value.
#'
#' @importFrom Rdpack reprompt
#'
#' @export
#'
#' @references
#'
#' \insertAllCited{}
#'
#' @examples
#'
dwe <- function(delta.sq, residual.var, check.var = 0, gxe.var = 0) {

  num <- delta.sq + check.var + 2 * residual.var + 2 * gxe.var
  denom <- 2 * (check.var + residual.var + gxe.var)

  # Avoid division by zero
  if (any(denom <= 1e-12)) {
  denom[denom <= 1e-12] <- 1e-12
  }

  return(num / denom)

}
