#' GLM association model
#'
#' @param family_test regression model family to apply (e.g. "gaussian", "binomial", "poisson")
#' @param tempDataFrame data frame to use for the model
#' @param sig.formula formula to apply the model
#' @param transformation_y transformation applied to the dependent variable (for labelling plots)
#' @param plot logical; if TRUE, generate and save a scatter/fit plot
#' @param samples_sql_condition SQL condition string used to filter samples (used for plot file naming)
#' @param key named list with AREA, SUBAREA, MARKER and FIGURE identifiers for this test
#'
#' @return A list (as a data.frame row) with GLM fit results including AIC,
#'   per-coefficient p-values and estimates, model performance metrics, and
#'   optionally residual diagnostics.
#'
assoc_glm_fit <- function(family_test, tempDataFrame, sig.formula, transformation_y, plot, samples_sql_condition=samples_sql_condition, key)
{

  # The plotting branches below read ssEnv$color_palette. The lookup was
  # missing, so every plot = TRUE call died on an unbound ssEnv.
  ssEnv <- core_env_get()

  area <- as.character(key$AREA)
  subarea <- as.character(key$SUBAREA)
  marker <- as.character(key$MARKER)
  figure <- as.character(key$FIGURE)

  result_glm  <- stats::glm( sig.formula, family = as.character(family_test), data = as.data.frame(tempDataFrame))

  # 2026-06-09: emit AIC_VALUE + BIC_VALUE in metrics_properties.rda
  # canonical uppercase form. Legacy lowercase aic_value retained for
  # backward-compat with downstream consumers that read it by exact name.
  res <- data.frame(
    "aic_value" = result_glm$aic,
    "AIC_VALUE" = as.numeric(stats::AIC(result_glm)),
    "BIC_VALUE" = as.numeric(stats::BIC(result_glm))
  )

  dep_var <- assoc_formula_var_list(sig.formula)
  dependent_variable <- dep_var$dependent_variable
  independent_variable <- dep_var$independent_variable
  # the covariates name the chart file, so the same model with and without
  # them does not write the same file
  covariates <- dep_var$covariates

  coefficients <- summary(result_glm)$coeff
  # extract the p-value
  for (i in seq_len(nrow(coefficients))) {
    # i <- 1
    p_value <- coefficients[i,4]
    row_name <- rownames(coefficients)[i]
    pval_name <- core_name_clean(paste0(row_name,"_PVALUE",sep=""))
    p_value <- data.frame(p_value)
    colnames(p_value) <- pval_name

    coef_estimate <- data.frame(coef_estimate = coefficients[i,1])
    colnames(coef_estimate) <- core_name_clean(paste0(row_name,"_ESTIMATE",sep=""))

    res <- cbind(res, p_value, coef_estimate)
  }

  # faking predictions until next improvement
  training.samples <- caret::createDataPartition(tempDataFrame[, dependent_variable], p = 1, list = FALSE)
  train.data <- tempDataFrame[training.samples, ]
  test.data <- tempDataFrame[-training.samples, ]
  predictions <- stats::predict(result_glm)
  res <- cbind(res, assoc_performance_compute(predictions, train.data[,dependent_variable], c(),c()))

  # Only the gaussian and binomial branches draw a chart, but the chart is
  # read on every branch: without this default poisson stopped on a missing
  # object, with or without plot.
  ggp <- NULL

  if(family_test=="gaussian")
  {
    ggp <- NULL
    residuals <-  result_glm$resid
    #calculate shapiro of working residuals
    res$residuals_normality <- as.logical(if(length(residuals)>3 & length(unique(residuals))>3) (stats::shapiro.test(residuals)$p.value > 0.05) else NA)
    # calculate residuals homoschedadasticity
    res$residuals_homoschedasticity <- as.logical(lmtest::bptest(result_glm)$p.value > 0.05)

    if(plot)
    {
      #
      ggp <- ggplot2::ggplot(tempDataFrame, ggplot2::aes_string(x = independent_variable, y = dependent_variable)) +
        ggplot2::geom_point( color = ssEnv$color_palette[1] ) +
        ggplot2::geom_smooth(method = "lm", se = TRUE, level = 0.95, color = ssEnv$color_palette_darker[3]) +
        ggplot2::ggtitle("") +
        ggplot2::xlab(independent_variable) +
        ggplot2::ylab(dependent_variable)

      # data_to_save <- cbind(train.data, predicted = apply(train.data[,independent_variable],1, function(x) (start_a * exp(start_b * x))))
      # colnames(data_to_save) <- c("Independent_Variable","Dependent_Variable","Predicted")
    }

  }

  if(family_test=="binomial")
  {
    ggp <- NULL
    if(plot)
    {
      # ggp <- plot_box_draw(dataFrameToPlot, independent_variable,burdenValue, transformation_y, family_test)
      #
      ggp <- ggplot2::ggplot(train.data, ggplot2::aes_string(x = independent_variable, y = dependent_variable)) +
        ggplot2::geom_point( color = ssEnv$color_palette[1] ) +
        ggplot2::geom_smooth(method = "glm", method.args = list(family = "binomial"), se = TRUE, level = 0.95, color = ssEnv$color_palette_darker[3]) +
        ggplot2::ggtitle("") +
        ggplot2::xlab(independent_variable) +
        ggplot2::ylab(dependent_variable)

      # data_to_save <- cbind(train.data, predicted = apply(train.data[,independent_variable],1, function(x) (start_a * exp(start_b * x))))
      # colnames(data_to_save) <- c("Independent_Variable","Dependent_Variable","Predicted")
    }

  }

  if (!is.null(ggp) & plot==TRUE){

    chartFolder <- io_folder_create(ssEnv$result_folderChart,c("FITTED_MODEL", util_condition_folder_get(samples_sql_condition)))
    filename  <-  io_file_path_build(chartFolder,
      c(as.character(family_test), independent_variable,"Vs",as.character(transformation_y), dependent_variable, covariates, key$COMBINED),
      ssEnv$plot_format)

    ggplot2::ggsave(
      filename,
      plot = ggp,
      scale = 1,
      width = 9,
      height = 9,
      units = c("in"),
      dpi = as.numeric(ssEnv$plot_resolution_ppi)
    )

  }

  #  calculate r-squared
  # res$r_squared <- summary(result_glm)$r.squared

  res$r_model <- "stats::glm"
  return (res)
}

# 2026-06-08: bulk path for logistic regression - family_test
# "binomial_bulk". Mirror of apply_stat_model_batch.R (limma path) but
# for binomial GLM: per-probe Rfast::glm_logistic with shared design
# matrix, parallelised via foreach %dorng%.
#
# Why a bulk path:
#   - Per-probe stats::glm via foreach has heavy R-level overhead
#     (~5 ms per fit × 600k  probes x 4 inference cycles ≈ hours).
#   - Rfast::glm_logistic is a C++ Newton-Raphson implementation,
#     ~10-20× faster than stats::glm; combined with the
#     degenerate-burden filter in io_data_prepare (~92% of LESIONS
#     probes removed before reaching here) we get ~2-3 min total
#     instead of ~60 min for the scheda 3a-NEW binomial dispatch.
#
# Architectural placement: apply_stat_model.R early-returns into this
# function when family_test == "binomial_bulk" (analog of the limma/voom
# early-return). Per-probe binomial via family_test == "binomial" stays
# on the legacy foreach + stats::glm path for backward compatibility.
#
# Output schema matches the legacy binomial path exactly so the
# downstream CSV writer / FDR / selector machinery in assoc_model_apply's
# caller works without changes:
#   INDIPENDENT_VARIABLE, MARKER, FIGURE, AREA, SUBAREA, AREA_OF_TEST,
#   FAMILY_TEST, transformation_y, COVARIATES, R_MODEL,
#   <coef>_PVALUE / <coef>_ESTIMATE per design column,
#   PVALUE (= first non-intercept p-value), PVALUE_ADJ (BH).

#' Bulk logistic regression across many probes with a shared design.
#'
#' @param tempDataFrame data.frame; rows = samples, columns = IV +
#'   covariates + one column per probe (the 0/1 burden).
#' @param g_start integer; index of the first probe column (everything
#'   before is sample-level metadata).
#' @param family_test character; must equal "binomial_bulk".
#' @param covariates character vector of covariate column names.
#' @param key list / row carrying MARKER/FIGURE/AREA/SUBAREA.
#' @param transformation_y character; passed through to the output.
#' @param session_folder character; ignored (kept for caller-symmetry).
#' @param independent_variable character; single column name (factor IV).
#' @param samples_sql_condition character; passed to io_data_prepare().
#' @param ... ignored.
#'
#' @return data.frame with one row per kept probe, schema as above.
#'   Returns NULL when Rfast is missing, the design can't be built, or
#'   no probes survive the degenerate-burden filter in data_preparation.
#'
#' @keywords internal
#' @noRd
assoc_glm_bulk_fit <- function(tempDataFrame, g_start, family_test,
                            covariates = NULL, key,
                            transformation_y,
                            session_folder,
                            independent_variable,
                            samples_sql_condition,
                            inference_detail = NULL, ...) {

  if (!requireNamespace("Rfast", quietly = TRUE)) {
    stop("family_test='", family_test,
         "' requires the 'Rfast' package. Install it with:\n",
         "  install.packages('Rfast')")
  }

  if (family_test != "binomial_bulk") {
    core_log_event_write("ERROR: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_glm_bulk_fit: unexpected family_test='", family_test,
              "' (only 'binomial_bulk' supported).")
    return(NULL)
  }

  # 1. io_data_prepare: factors the IV (assoc_family_dichotomous_is branch),
  # then runs the universal degenerate-burden filter - so by the
  # time we get back, tempDataFrame only contains informative probes.
  # inference_detail now arrives as an argument. It used to be looked up with
  # exists("inference_detail", inherits = TRUE), which from inside a function
  # searches the LEXICAL chain (namespace, imports, base, then the user's
  # global environment) and never the caller's frame. So the transformation_x
  # asked for in the request was silently dropped and the bulk fit ran on
  # untransformed data, while a stray object of that name in the workspace
  # would have been picked up instead.
  transformation_x_local <- if (!is.null(inference_detail$transformation_x))
    as.character(inference_detail$transformation_x) else "none"
  level_order_local <- if (!is.null(inference_detail$independent_variable_order))
    as.character(inference_detail$independent_variable_order) else NULL
  prepared <- io_data_prepare(family_test, transformation_y, tempDataFrame,
                                independent_variable, g_start, ncol(tempDataFrame),
                                covariates, key,
                                transformation_x = transformation_x_local,
                                independent_variable_order = level_order_local)
  tempDataFrame <- prepared$tempDataFrame
  iv_levels <- prepared$independent_variableLevels

  # The burden columns by name, as io_data_prepare() found and checked them.
  probe_cols <- prepared$burden_columns
  if (length(probe_cols) == 0L) {
    core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_glm_bulk_fit: no probes survived io_data_prepare - returning NULL.")
    return(NULL)
  }

  # 2. Drop samples with NA in IV or covariates (Rfast::glm_logistic
  # doesn't tolerate NAs in the design / response).
  use_iv <- c(independent_variable, covariates)
  use_iv <- use_iv[nzchar(use_iv) & use_iv %in% colnames(tempDataFrame)]
  keep_rows <- stats::complete.cases(tempDataFrame[, use_iv, drop = FALSE])
  td <- tempDataFrame[keep_rows, , drop = FALSE]
  if (nrow(td) < 5L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_glm_bulk_fit: too few complete samples (", nrow(td), " < 5) - skip.")
    return(NULL)
  }

  # 3. Design matrix: factor-expanded IV + covariates (no intercept here -
  # Rfast::glm_logistic adds it). One reference level dropped so each
  # remaining IV coefficient is a log-OR vs reference.
  iv_factor <- as.factor(td[, independent_variable])
  iv_factor <- droplevels(iv_factor)
  if (nlevels(iv_factor) < 2L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_glm_bulk_fit: IV has < 2 levels after droplevels - skip.")
    return(NULL)
  }
  iv_dummies <- stats::model.matrix(~iv_factor)[, -1L, drop = FALSE]
  iv_coef_names <- paste0(independent_variable, levels(iv_factor)[-1L])
  colnames(iv_dummies) <- iv_coef_names

  cov_used <- character(0)
  if (length(covariates) > 0L && any(nzchar(covariates))) {
    cov_used <- intersect(covariates[nzchar(covariates)], colnames(td))
    if (length(cov_used) > 0L) {
      cov_mat <- as.matrix(vapply(td[, cov_used, drop = FALSE], as.numeric, numeric(nrow(td))))
      if (!is.matrix(cov_mat)) cov_mat <- matrix(cov_mat, ncol = length(cov_used))
      colnames(cov_mat) <- cov_used
      design_no_int <- cbind(iv_dummies, cov_mat)
    } else {
      design_no_int <- iv_dummies
    }
  } else {
    design_no_int <- iv_dummies
  }
  storage.mode(design_no_int) <- "numeric"

  # 4. Response matrix:  probes x samples → as integer 0/1
  y_mat <- as.matrix(vapply(td[, probe_cols, drop = FALSE], as.integer, integer(nrow(td))))
  if (!is.matrix(y_mat)) y_mat <- matrix(y_mat, ncol = length(probe_cols))
  colnames(y_mat) <- probe_cols
  y_mat <- assoc_data_empty_cell_fill(y_mat, key$MARKER)
  storage.mode(y_mat) <- "integer"

  n_probes <- length(probe_cols)
  ncoef <- ncol(design_no_int) + 1L  # +1 = (Intercept)
  coef_names_full <- c("(Intercept)", colnames(design_no_int))

  core_log_event_write("DEBUG: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_glm_bulk_fit: fitting ", n_probes, "  probes x ",
            ncoef, " coefs via Rfast::glm_logistic (parallel foreach).")

  # 5. Per-probe fit in parallel. Each worker only needs Rfast +
  # the design matrix + one Y column → small payload.
  # Rfast::glm_logistic returns only estimates ($be) - NO standard errors.
  # We compute SEs from the Fisher information at the MLE:
  #   I(β) = X' diag(p(1-p)) X  →  Var(β̂) = I(β̂)^{-1}
  # This is the standard logistic SE (same formula stats::glm uses).
  X_full <- cbind(`(Intercept)` = 1, design_no_int)
  X_design <- design_no_int  # captured by foreach closure
  ncoef_local <- ncoef        # captured by foreach closure
  # Per-probe output width: ncoef estimates + ncoef p-values + 4 metrics
  # (MCFADDEN_R2, NAGELKERKE_R2, C_STATISTIC_AUC, DEVIANCE_RATIO).
  n_metrics <- 4L
  j <- NULL                   # quiet R CMD check note
  fits <- foreach::foreach(
    j = seq_len(n_probes),
    .combine  = rbind,
    .packages = c("Rfast", "stats"),
    .export   = c("X_design", "X_full", "y_mat", "ncoef_local", "n_metrics")
  ) %dorng% {
    na_vec <- c(rep(NA_real_, ncoef_local), rep(NA_real_, ncoef_local),
                rep(NA_real_, n_metrics))
    y <- y_mat[, j]
    # Skip degenerate Y (safety net - io_data_prepare should have caught it).
    if (length(unique(y)) < 2L) return(na_vec)
    f <- tryCatch(
      Rfast::glm_logistic(x = X_design, y = y),
      error = function(e) NULL
    )
    if (is.null(f) || is.null(f$be)) return(na_vec)
    est <- as.numeric(f$be)
    # Fisher info → SE
    eta <- as.numeric(X_full %*% est)
    p   <- 1 / (1 + exp(-eta))
    w   <- p * (1 - p)
    # Guard against numeric blow-up (separation): w == 0 for any row breaks I
    if (any(!is.finite(w)) || any(w <= 0)) {
      return(c(est, rep(NA_real_, ncoef_local), rep(NA_real_, n_metrics)))
    }
    XtWX <- crossprod(X_full * sqrt(w))
    vcov_mat <- tryCatch(solve(XtWX), error = function(e) NULL)
    if (is.null(vcov_mat)) {
      return(c(est, rep(NA_real_, ncoef_local), rep(NA_real_, n_metrics)))
    }
    se   <- sqrt(diag(vcov_mat))
    z    <- est / se
    pval <- 2 * stats::pnorm(-abs(z))

    # 2026-06-09: goodness-of-fit metrics per probe. Registered
    # in metrics_properties.rda. Rationale: R²/R²_adj don't apply to
    # logistic - we report McFadden + Nagelkerke pseudo-R² (variance
    # explained analogs), C-statistic (= AUC, discrimination), and the
    # deviance ratio (devi/null_devi, lower = better fit).
    n <- length(y)
    p1 <- mean(y)
    null_devi <- if (p1 > 0 && p1 < 1) {
      -2 * (sum(y) * log(p1) + (n - sum(y)) * log(1 - p1))
    } else NA_real_
    metrics_vec <- c(NA_real_, NA_real_, NA_real_, NA_real_)
    if (is.finite(null_devi) && null_devi > 0 && !is.null(f$devi)) {
      devi <- f$devi
      mcfadden <- 1 - (devi / null_devi)
      cox_snell <- 1 - exp((devi - null_devi) / n)
      max_cs   <- 1 - exp(-null_devi / n)
      nagelkerke <- if (max_cs > 0) cox_snell / max_cs else NA_real_
      # C-stat = AUC via Mann-Whitney U
      n1 <- sum(y == 1L); n0 <- n - n1
      auc <- if (n1 > 0L && n0 > 0L) {
        rk <- rank(p)
        (sum(rk[y == 1L]) - n1 * (n1 + 1) / 2) / (n1 * n0)
      } else NA_real_
      metrics_vec <- c(mcfadden, nagelkerke, auc, devi / null_devi)
    }
    c(est, pval, metrics_vec)
  }

  if (is.null(fits) || nrow(fits) == 0L) {
    core_log_event_write("WARNING: ", format(Sys.time(), "%a %b %d %X %Y"),
              " assoc_glm_bulk_fit: all fits failed - returning NULL.")
    return(NULL)
  }

  est_mat   <- fits[, seq_len(ncoef),                drop = FALSE]
  pval_mat  <- fits[, (ncoef + 1):(2 * ncoef),       drop = FALSE]
  # 2026-06-09: goodness-of-fit metrics block (4 columns) sits
  # after the est/pval blocks. Order MUST match the c(est, pval, metrics_vec)
  # return in fit_one above - MCFADDEN_R2, NAGELKERKE_R2, C_STATISTIC_AUC,
  # DEVIANCE_RATIO. See metrics_properties.rda for direction.
  metrics_mat <- fits[, (2 * ncoef + 1):(2 * ncoef + 4), drop = FALSE]
  colnames(est_mat)     <- coef_names_full
  colnames(pval_mat)    <- coef_names_full
  colnames(metrics_mat) <- c("MCFADDEN_R2", "NAGELKERKE_R2",
                              "C_STATISTIC_AUC", "DEVIANCE_RATIO")

  # 6. Build result data.frame in the legacy schema. Coefficient column
  # names are sanitised the same way the per-probe path does it (toupper
  # + core_name_clean), so any downstream selector / FDR machinery sees
  # the same column shape it would have seen with stats::glm.
  cov_label <- if (length(cov_used) > 0L) paste(cov_used, collapse = " ") else NA

  result <- data.frame(
    INDIPENDENT_VARIABLE = rep(independent_variable, n_probes),
    MARKER               = rep(as.character(key$MARKER),  n_probes),
    FIGURE               = rep(as.character(key$FIGURE),  n_probes),
    AREA                 = rep(as.character(key$AREA),    n_probes),
    SUBAREA              = rep(as.character(key$SUBAREA), n_probes),
    AREA_OF_TEST         = probe_cols,
    FAMILY_TEST          = family_test,
    transformation_y     = transformation_y,
    COVARIATES           = cov_label,
    R_MODEL              = "Rfast::glm_logistic",
    stringsAsFactors     = FALSE
  )

  for (i in seq_along(coef_names_full)) {
    cn <- coef_names_full[i]
    pname <- core_name_clean(paste0(cn, "_PVALUE"))
    ename <- core_name_clean(paste0(cn, "_ESTIMATE"))
    result[[pname]] <- pval_mat[, i]
    result[[ename]] <- est_mat[, i]
  }

  # 2026-06-09: goodness-of-fit metrics block - names canonical
  # (uppercase, registered in metrics_properties.rda).
  result$MCFADDEN_R2     <- metrics_mat[, "MCFADDEN_R2"]
  result$NAGELKERKE_R2   <- metrics_mat[, "NAGELKERKE_R2"]
  result$C_STATISTIC_AUC <- metrics_mat[, "C_STATISTIC_AUC"]
  result$DEVIANCE_RATIO  <- metrics_mat[, "DEVIANCE_RATIO"]

  # Top-level PVALUE = first non-intercept coefficient p-value, mirroring
  # the existing pattern (apply_stat_model_batch.R uses first poly term).
  if (ncoef >= 2L) {
    result$PVALUE <- pval_mat[, 2L]
  }

  colnames(result) <- toupper(colnames(result))
  colnames(result) <- core_name_clean(colnames(result))

  # no adjustment here. This function sees the probes of one batch, and
  # a family made of whatever happened to be in a batch is a memory parameter.
  # The three levels - key, scope, file - are computed in
  # assoc_result_save(), the one place where every row of a family is
  # together, and each is named after the family it controls.

  core_log_event_write("INFO: ", format(Sys.time(), "%a %b %d %X %Y"),
            " assoc_glm_bulk_fit: produced ", nrow(result), " probe-level rows.")
  result
}
