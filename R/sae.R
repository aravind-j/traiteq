
#' Calculate Scaled Average Equivalence (SAE) Criterion (\mjseqn{\theta_{SAE}})
#'
#' Scaled Average Equivalence (SAE) or Reference-Scaled Average Bioequivalence
#' (RSABE) criterion is a measure that sets the acceptable equivalence limits
#' proportionally to the variability of the reference/check varieties to
#' assessing the equivalence of two genotypes
#' \insertCite{wellek_testing_2010,kang_statistical_2014}{traiteq}.
#' \loadmathjax
#'
#' This can be estimated by analysis of data from a single- or multi-environment
#' field experiments evaluating sets of replicated or unreplicated candidate
#' accessions alongside replicated standard checks in a standard experimental
#' design such as randomized complete block, alpha lattice, or augmented
#' randomized complete block design.
#'
#' \mjseqn{\theta_{SAE}} can be is estimated as follows.
#'
#' \mjsdeqn{\theta_{SAE} = \frac{\Delta_{ij}^{2}}{\sigma_C^{2}}}
#'
#' Where \mjseqn{\Delta_{ij}^2} is the difference between the means of the two
#' accessions being tested for duplication, and \mjseqn{\sigma_C^2} is the
#' genetic variance across a set of check genotypes which is considered as a
#' proxy for the background natural variation.
#'
#' If, from multi-environment experiment data, the genotype-by-environment
#' interaction variance \mjseqn{\sigma_{GE}^2} is also available, then
#' \mjseqn{\theta_{SAE}} can be estimated as follows.
#'
#' \mjsdeqn{\theta_{SAE} = \frac{\Delta_{ij}^{2}}{\sigma_C^{2} +
#' \sigma_{GE}^{2}}}
#'
#' @inheritParams dwe delta.sq check.var gxe.var
#'
#' @returns The Scaled Average Equivalence (SAE) criterion
#'   (\mjseqn{\theta_{SAE}}) value.
#' @export
#'
#' @references
#'
#' \insertAllCited{}
#'
#' @examples
sae <- function(delta.sq, check.var = 0, gxe.var = 0) {

  num <- delta_sq
  denom <- check.var + gxe.var

  # Avoid division by zero
  if (denom <= 1e-12) {
    denom <- 1e-12
  }
  return(num / denom)

}
