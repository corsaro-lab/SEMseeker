#' The model formula of one request row (internal)
#'
#' Every family reads its data through one formula, and which side the marker
#' sits on depends on the family: the tests and the correlations compare the
#' marker across the independent variable, the regressions and the mediation
#' models explain the marker with the variable and the covariates, and the
#' binomial and multinomial models explain the variable with the marker. One
#' builder keeps that choice in one place. Families dispatched before this
#' point (limma, voom, binomial_bulk) do not reach it.
#'
#' @param family_test the \code{family_test} of the request, with its
#'   parameters (for example \code{"quantreg_0.5"}).
#' @param burdenValue name of the column holding the marker value of each
#'   sample.
#' @param independent_variable name of the sample sheet column tested.
#' @param covariates character vector of covariate column names; \code{NULL}
#'   or empty when the request has none.
#' @return a formula. A family with no branch here leaves it unbuilt, which
#'   stops the caller.
#' @keywords internal
#' @noRd
assoc_apply_stat_model_sig_formula <- function (family_test, burdenValue, independent_variable, covariates)
{

  if(grepl("wilcoxon.paired",family_test) | grepl("t.test.paired",family_test))
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  #
  if(family_test=="wilcoxon" | family_test=="t.test" | family_test =="jsd" | family_test=="chisq.test" | family_test=="fisher.test" | family_test=="kruskal.test")
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  if(grepl("mean-permutation",family_test) | grepl("quantile-permutation",family_test) | grepl("spearman-permutation",family_test) )
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  if( family_test=="pearson" | family_test=="kendall" | family_test=="spearman")
  {
    predictors <- independent_variable
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  if ( family_test=="multinomial" | family_test=="binomial")
  {
    # inversion of roles for variable
    if(is.null(covariates) || length(covariates)==0)
    {
      predictors <- burdenValue
    } else
    {
      predictors <- paste0(paste0(c(burdenValue, covariates),collapse="+", sep=""))
    }
    sig.formula <- stats::as.formula(paste0(independent_variable,"~", predictors, sep=""))
  }

  if(family_test=="gaussian" | family_test=="poisson" | grepl("quantreg", family_test) | grepl("polynomial",family_test) | grepl("exp",family_test)
    | grepl("pow10",family_test) | grepl("log10",family_test) | grepl("log",family_test) | grepl("mediation-ridge",family_test)
    # mediation-linear reads the same "mediator ~ outcome + treatment +
    # covariates" formula as mediation-ridge and mediation-quantreg. It had no
    # branch here, so the formula was never built and every request with this
    # family stopped on "object 'sig.formula' not found".
    | grepl("mediation-linear",family_test) )
  {
    if(is.null(covariates) || length(covariates)==0)
      predictors <- independent_variable
    else
      predictors <- paste0(paste0(c(independent_variable, covariates),collapse="+", sep=""))
    sig.formula <- stats::as.formula(paste0(burdenValue,"~", predictors, sep=""))
  }

  return (sig.formula)
}
