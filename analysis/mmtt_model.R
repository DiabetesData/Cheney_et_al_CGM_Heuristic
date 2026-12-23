pooled_figure4_features <- function() c("g_baseline", "delta_2h", "g_peak", "delta_peak", "t_to_peak_min", "peak_to_half_min", "auc_pos_2h", "auc_pos_4h", "slope_up_mgdl_per_min", "slope_down_mgdl_per_min")

pooled_figure4_formula <- "PMM_GLUC ~ feature_z + dx + age4 + sex + smoking + GLUCOSE + mean_netcarbs"

pooled_figure4_join <- function(features, aux) {
  f <- as.data.frame(features); a <- as.data.frame(aux)
  req <- c("GlucoseID", "dx", "mean_netcarbs", "n_eligible_meals", pooled_figure4_features())
  cov <- c("GlucoseID", "dx", "age4", "sex", "smoking", "PMM_GLUC", "GLUCOSE")
  if (!all(req %in% names(f)) || !all(cov %in% names(a))) stop("Missing feature or covariate columns.")
  for (x in list(f, a)) if (anyNA(x$GlucoseID) || any(!nzchar(as.character(x$GlucoseID))) || anyDuplicated(x$GlucoseID)) stop("GlucoseID must be unique and nonmissing.")
  if (!all(f$GlucoseID %in% a$GlucoseID)) stop("Feature participant missing from covariates.")
  a <- a[match(f$GlucoseID, a$GlucoseID), cov, drop = FALSE]
  if (anyNA(f$dx) || anyNA(a$dx) || any(as.character(f$dx) != as.character(a$dx)) || any(!as.character(f$dx) %in% c("Normal", "Prediabetes"))) stop("Original status mismatch or invalid status.")
  f$dx <- factor(as.character(f$dx), levels = c("Normal", "Prediabetes"))
  for (col in setdiff(cov, c("GlucoseID", "dx"))) f[[col]] <- a[[col]]
  if (any(!is.na(f$smoking) & !as.character(f$smoking) %in% c("0", "1"))) stop("Invalid smoking value.")
  f$sex <- factor(as.character(f$sex)); f$smoking <- factor(as.character(f$smoking), levels = c("0", "1"))
  f
}

pooled_figure4_fit <- function(d, features = pooled_figure4_features()) {
  if (!identical(features, pooled_figure4_features())) stop("Exactly the ten ordered manuscript features are required.")
  numeric_cols <- c(features, "age4", "PMM_GLUC", "GLUCOSE", "mean_netcarbs")
  if (!all(c(numeric_cols, "dx", "sex", "smoking") %in% names(d))) stop("Missing model columns.")
  if (!all(vapply(d[numeric_cols], is.numeric, logical(1)))) stop("Model numeric columns must be numeric.")
  if (any(!is.na(d$smoking) & !as.character(d$smoking) %in% c("0", "1"))) stop("Invalid smoking value.")
  rows <- lapply(features, function(feature) {
    cols <- c(feature, "dx", "age4", "sex", "smoking", "PMM_GLUC", "GLUCOSE", "mean_netcarbs")
    x <- d[stats::complete.cases(d[, cols, drop = FALSE]), cols, drop = FALSE]
    nums <- c(feature, "age4", "PMM_GLUC", "GLUCOSE", "mean_netcarbs")
    if (any(!vapply(x[nums], function(v) all(is.finite(v)), logical(1)))) stop(feature, ": nonfinite model value.")
    if (nrow(x) < 10L) stop(feature, ": inadequate sample.")
    x$dx <- factor(as.character(x$dx), levels = c("Normal", "Prediabetes")); x$sex <- factor(as.character(x$sex)); x$smoking <- factor(as.character(x$smoking), levels = c("0", "1"))
    if (anyNA(x$dx) || anyNA(x$smoking) || any(table(x$dx) == 0)) stop(feature, ": invalid or missing model group.")
    m <- mean(x[[feature]]); s <- stats::sd(x[[feature]])
    if (!is.finite(m) || !is.finite(s) || s <= 0) stop(feature, ": invalid pooled feature SD.")
    x$feature_z <- (x[[feature]] - m) / s
    fit <- withCallingHandlers(stats::lm(stats::as.formula(pooled_figure4_formula), data = x, na.action = stats::na.fail), warning = function(w) stop(feature, ": fit warning: ", conditionMessage(w)))
    if (fit$df.residual <= 0 || fit$rank != ncol(stats::model.matrix(fit))) stop(feature, ": rank deficient or no residual degrees of freedom.")
    co <- withCallingHandlers(summary(fit)$coefficients, warning = function(w) stop(feature, ": summary warning: ", conditionMessage(w)))
    if (!"feature_z" %in% rownames(co)) stop(feature, ": coefficient missing.")
    b <- unname(co["feature_z", 1]); se <- unname(co["feature_z", 2]); t <- unname(co["feature_z", 3]); p <- unname(co["feature_z", 4])
    if (any(!is.finite(c(b, se, t, p))) || se <= 0 || p < 0 || p > 1) stop(feature, ": invalid coefficient.")
    data.frame(feature = feature, beta = b, se = se, t = t, df = fit$df.residual, p = p, p_fdr = NA_real_, ci_low = b - 1.96 * se, ci_high = b + 1.96 * se, feature_mean = m, feature_sd = s, n = nrow(x), n_normal = sum(x$dx == "Normal"), n_prediabetes = sum(x$dx == "Prediabetes"), n_excluded = nrow(d) - nrow(x), formula = pooled_figure4_formula, status_reference = "Normal", fit_status = "ok", stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); out$p_fdr <- stats::p.adjust(out$p, method = "BH")
  pooled_figure4_validate(out); out
}

pooled_figure4_validate <- function(x) {
  if (nrow(x) != 10L || !identical(as.character(x$feature), pooled_figure4_features()) || anyDuplicated(x$feature) || any(x$fit_status != "ok") || any(x$formula != pooled_figure4_formula) || any(x$status_reference != "Normal")) stop("Invalid feature family or fit status.")
  nums <- c("beta", "se", "t", "df", "p", "p_fdr", "ci_low", "ci_high", "feature_mean", "feature_sd", "n", "n_normal", "n_prediabetes", "n_excluded")
  if (!all(vapply(x[nums], function(v) all(is.finite(v)), logical(1))) || any(x$se <= 0 | x$feature_sd <= 0 | x$df <= 0 | x$p < 0 | x$p > 1 | x$n_normal + x$n_prediabetes != x$n | x$n_excluded < 0) || !isTRUE(all.equal(x$p_fdr, stats::p.adjust(x$p, "BH"), tolerance = 1e-10)) || !isTRUE(all.equal(x$ci_low, x$beta - 1.96*x$se, tolerance = 1e-10)) || !isTRUE(all.equal(x$ci_high, x$beta + 1.96*x$se, tolerance = 1e-10))) stop("Invalid pooled estimates, counts, intervals or BH family.")
  if (any(x$n != as.integer(x$n) | x$n_normal != as.integer(x$n_normal) | x$n_prediabetes != as.integer(x$n_prediabetes) | x$n_excluded != as.integer(x$n_excluded) | x$df != as.integer(x$df) | x$df >= x$n) || !isTRUE(all.equal(x$t, x$beta/x$se, tolerance = 1e-10)) || !isTRUE(all.equal(x$p, 2*stats::pt(-abs(x$t), x$df), tolerance = 1e-10))) stop("Invalid model degrees of freedom, counts, t statistic or p value.")
  invisible(TRUE)
}
