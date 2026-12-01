# Modelling functions used by analysis/02_main_analysis.Rmd and the scripts that
# depend on it. Requires helpers.R (auc_mw, parse_br_date).
#
# The positive class is primary lung adenocarcinoma (y_lung = 1).
# Model 1: sphericity only. Model 2: sphericity plus the clinical variables, with
# the same preprocessing and penalty as model 1. Model 3: XGBoost with the same
# variables as model 2. The lobe of the lesion enters models 2 and 3 only in the
# sensitivity analysis (option rcg.include_lobe = TRUE).

# ---------------------------------------------------------------------------
# Predictor matrix
# ---------------------------------------------------------------------------
model_matrix <- function(d, include_lobe = getOption("rcg.include_lobe", FALSE)) {
  # guards against encoding problems in the category labels
  stopifnot(all(c("Female", "Male") %in% levels(d$sex)),
            all(c("No", "Yes") %in% levels(d$smoking)),
            all(c("Solitary", "Multiple") %in% levels(d$nodules)))
  X <- data.frame(sphericity       = d$sphericity,
                  age              = d$age,
                  female           = as.integer(d$sex == "Female"),
                  smoking          = as.integer(d$smoking == "Yes"),
                  multiple_nodules = as.integer(d$nodules == "Multiple"))
  if (include_lobe) {
    stopifnot(all(c("Upper", "Middle/Lower") %in% levels(d$lobe)), !anyNA(d$lobe))
    X$lower_lobe <- as.integer(d$lobe == "Middle/Lower")
  }
  X
}
# One-row template with every category level, used only to read the column names
TEMPLATE_ROW <- data.frame(
  sphericity = 0.5, age = 60,
  sex = factor("Female", levels = c("Female", "Male")),
  smoking = factor("No", levels = c("No", "Yes")),
  nodules = factor("Solitary", levels = c("Solitary", "Multiple")),
  lobe = factor("Upper", levels = c("Upper", "Middle/Lower")))

# ---------------------------------------------------------------------------
# Yeo-Johnson transformation with lambda estimated by maximum likelihood
# (as in scikit-learn's PowerTransformer)
# ---------------------------------------------------------------------------
yj <- function(x, l) {
  out <- numeric(length(x)); pos <- x >= 0
  out[pos]  <- if (abs(l) < 1e-12) log1p(x[pos]) else ((x[pos] + 1)^l - 1) / l
  out[!pos] <- if (abs(l - 2) < 1e-12) -log1p(-x[!pos]) else -((1 - x[!pos])^(2 - l) - 1) / (2 - l)
  out
}
yj_fit <- function(x) {
  # profile log-likelihood of the normal model after the transformation
  # (variance with n in the denominator)
  llik <- function(l) {
    z <- yj(x, l)
    -length(x) / 2 * log(mean((z - mean(z))^2)) + (l - 1) * sum(sign(x) * log1p(abs(x)))
  }
  l <- optimize(llik, c(-10, 10), maximum = TRUE, tol = 1e-10)$maximum
  z <- yj(x, l)
  list(lambda = l, mean = mean(z), sd = sqrt(mean((z - mean(z))^2)))
}
yj_apply <- function(x, p) (yj(x, p$lambda) - p$mean) / p$sd

# Standardization with n in the denominator (as scikit-learn's StandardScaler)
std_fit <- function(x) list(mean = mean(x), sd = sqrt(mean((x - mean(x))^2)))
std_apply <- function(x, p) (x - p$mean) / p$sd

# ---------------------------------------------------------------------------
# L2-penalized logistic regression in the scikit-learn parametrization:
#   minimizes C * sum(log-loss) + ||beta||^2 / 2, with an unpenalized intercept
# ---------------------------------------------------------------------------
logit_l2 <- function(Z, y, C) {
  Z <- as.matrix(Z); X1 <- cbind(1, Z)
  obj <- function(b) {
    eta <- drop(X1 %*% b)
    C * sum(log1p(exp(-abs(eta))) + pmax(eta, 0) - y * eta) + sum(b[-1]^2) / 2
  }
  grad <- function(b) {
    p <- plogis(drop(X1 %*% b))
    g <- C * drop(crossprod(X1, p - y)); g[-1] <- g[-1] + b[-1]; g
  }
  fit <- optim(rep(0, ncol(X1)), obj, grad, method = "BFGS",
               control = list(maxit = 1000, reltol = 1e-14))
  stopifnot(fit$convergence == 0)
  list(intercept = fit$par[1], coef = setNames(fit$par[-1], colnames(Z)))
}

# Preprocessing of models 1 and 2: Yeo-Johnson and standardization for sphericity;
# standardization only for the other variables, so that the penalty treats all of
# them on the same scale
prep_fit <- function(X, vars) {
  p <- list(sphericity = yj_fit(X$sphericity))
  for (v in setdiff(vars, "sphericity")) p[[v]] <- std_fit(X[[v]])
  p
}
prep_apply <- function(X, p) {
  Z <- sapply(names(p), function(v)
    if (v == "sphericity") yj_apply(X[[v]], p[[v]]) else std_apply(X[[v]], p[[v]]))
  matrix(Z, nrow = nrow(X), dimnames = list(NULL, names(p)))
}

logit_fit <- function(X, y, vars, C) {
  p <- prep_fit(X, vars)
  m <- logit_l2(prep_apply(X, p), y, C)
  structure(c(m, list(prep = p, C = C, vars = vars)), class = "logit_pipe")
}
predict.logit_pipe <- function(object, X, ...) {
  plogis(object$intercept + drop(prep_apply(X, object$prep) %*% object$coef))
}

fit_model1 <- function(d) logit_fit(model_matrix(d), d$y_lung, "sphericity", C = 1)
fit_model2 <- function(d) {
  X <- model_matrix(d)
  logit_fit(X, d$y_lung, names(X), C = 1)
}

# ---------------------------------------------------------------------------
# Firth logistic regression (interpretation, and as a prediction model with the
# FLIC intercept correction in the comparison with model 2). Variables on the
# original scale: sphericity per 0.1 and age per 10 years.
# ---------------------------------------------------------------------------
firth_scale <- function(X) {
  Z <- data.frame(sph10 = X$sphericity * 10, age10 = X$age / 10,
                  female = X$female, smoking = X$smoking, multiple_nodules = X$multiple_nodules)
  if ("lower_lobe" %in% names(X)) Z$lower_lobe <- X$lower_lobe
  Z
}
firth_data <- function(d) cbind(firth_scale(model_matrix(d)), y = d$y_lung)
firth_formula <- function() {
  terms <- names(firth_scale(model_matrix(TEMPLATE_ROW)))
  as.formula(paste("y ~", paste(terms, collapse = " + ")))
}

fit_firth <- function(d, with_ci = FALSE) {
  m <- logistf::logistf(firth_formula(), data = firth_data(d), flic = TRUE, pl = with_ci)
  structure(list(model = m), class = "firth_pipe")
}
predict.firth_pipe <- function(object, X, ...) {
  Z <- firth_scale(X)
  b <- coef(object$model)
  plogis(b[1] + drop(as.matrix(Z[, names(b)[-1]]) %*% b[-1]))
}

# Odds ratios with 95% intervals from the penalized profile likelihood (Firth fit
# without FLIC: the slopes are the same, and FLIC only changes the intercept)
firth_or <- function(d) {
  m <- logistf::logistf(firth_formula(), data = firth_data(d), pl = TRUE)
  data.frame(term = names(coef(m))[-1], coef = coef(m)[-1], OR = exp(coef(m)[-1]),
             ci_low = exp(m$ci.lower[-1]), ci_high = exp(m$ci.upper[-1]),
             p = m$prob[-1], row.names = NULL)
}

# Joint test of the added variables: penalized likelihood ratio between the full
# Firth model and the nested model with sphericity only; repeated with ordinary
# logistic regression as a check.
joint_test <- function(d) {
  dd <- firth_data(d)
  f1 <- logistf::logistf(firth_formula(), data = dd, pl = FALSE)
  f0 <- logistf::logistf(y ~ sph10, data = dd, pl = FALSE)
  a <- anova(f1, f0)
  g1 <- glm(firth_formula(), family = binomial, data = dd)
  g0 <- glm(y ~ sph10, family = binomial, data = dd)
  ag <- anova(g0, g1, test = "LRT")
  tibble::tibble(fit = c("Firth (penalized likelihood)", "ordinary logistic regression"),
                 statistic = c(unname(a$chisq), ag$Deviance[2]), df = c(a$df, ag$Df[2]),
                 p = c(unname(a$pval), ag$`Pr(>Chi)`[2]))
}

# ---------------------------------------------------------------------------
# Model 3: XGBoost with a fixed configuration, without search or subsampling
#   maximum depth 2 (pairwise interactions), learning rate 0.05, 100 trees; no
#   row or column subsampling, so the fit is deterministic; other parameters at
#   their defaults.
# ---------------------------------------------------------------------------
XGB_CONFIG <- list(max_depth = 2, eta = 0.05, nrounds = 100)

fit_model3 <- function(d) {
  X <- as.matrix(model_matrix(d)); y <- d$y_lung
  dm <- xgboost::xgb.DMatrix(X, label = y)
  m <- xgboost::xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "logloss",
                  max_depth = XGB_CONFIG$max_depth, eta = XGB_CONFIG$eta,
                  subsample = 1, colsample_bytree = 1, tree_method = "exact",
                  base_score = mean(y), nthread = 1, seed = 42),
    data = dm, nrounds = XGB_CONFIG$nrounds, verbose = 0)
  structure(list(model = m), class = "xgb_fixed")
}
predict.xgb_fixed <- function(object, X, ...) predict(object$model, xgboost::xgb.DMatrix(as.matrix(X)))

# ---------------------------------------------------------------------------
# Stratified and grouped folds
#   Each group (patient) goes entirely to one fold. Groups are shuffled, ordered
#   from largest to smallest and assigned one at a time to the fold with the fewest
#   lesions in the group's stratum (ties: the fold with the fewest lesions overall).
# ---------------------------------------------------------------------------
grouped_folds <- function(stratum, group, k = 5, seed = 42) {
  # uses its own seed without changing the caller's random number generator
  if (exists(".Random.seed", envir = globalenv())) {
    state <- get(".Random.seed", envir = globalenv())
    on.exit(assign(".Random.seed", state, envir = globalenv()))
  } else on.exit(rm(".Random.seed", envir = globalenv()))
  set.seed(seed)
  g <- data.frame(group = unique(group))
  g$stratum <- as.character(stratum)[match(g$group, group)]
  g$n <- as.vector(table(group)[as.character(g$group)])
  g <- g[sample(nrow(g)), ]
  g <- g[order(-g$n), ]
  count <- matrix(0, k, length(unique(g$stratum)), dimnames = list(NULL, sort(unique(g$stratum))))
  fold_g <- integer(nrow(g))
  for (i in seq_len(nrow(g))) {
    s <- g$stratum[i]
    cand <- which(count[, s] == min(count[, s]))
    tot <- rowSums(count)[cand]
    cand <- cand[tot == min(tot)]
    f <- if (length(cand) > 1) sample(cand, 1) else cand
    fold_g[i] <- f; count[f, s] <- count[f, s] + g$n[i]
  }
  fold_g[match(group, g$group)]
}

# ---------------------------------------------------------------------------
# Metrics (lung = positive class, threshold 0.5)
# ---------------------------------------------------------------------------
metrics <- function(y, p, threshold = 0.5) {
  pred <- as.integer(p >= threshold)
  tp <- sum(pred == 1 & y == 1); fp <- sum(pred == 1 & y == 0)
  fn <- sum(pred == 0 & y == 1); tn <- sum(pred == 0 & y == 0)
  P <- sum(y == 1); N <- sum(y == 0)
  c(F1 = if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else 0,
    AUC = if (P > 0 && N > 0) auc_mw(p, y) else NA_real_,
    Brier = mean((p - y)^2),
    sensitivity = if (P > 0) tp / P else NA_real_,   # primary tumors classified as primary
    specificity = if (N > 0) tn / N else NA_real_,   # metastases classified as metastasis
    F1_all_lung = 2 * P / (2 * P + N))                # F1 of classifying every lesion as lung
}

# Calibration slope: logistic regression of y on the predicted logit
calibration_slope <- function(y, p) {
  lp <- qlogis(pmin(pmax(p, 1e-6), 1 - 1e-6))
  unname(coef(glm(y ~ lp, family = binomial))[2])
}

# Permutation importance: increase in the Brier score when each variable is shuffled
permutation_importance <- function(m, X, y, n_perm = 10) {
  b0 <- mean((predict(m, X) - y)^2)
  sapply(names(X), function(v) mean(replicate(n_perm, {
    Xp <- X; Xp[[v]] <- sample(Xp[[v]]); mean((predict(m, Xp) - y)^2)
  })) - b0)
}

# Corrected t test of Nadeau and Bengio for paired differences between evaluations:
#   SE = sqrt((1/J + n_test/n_train) * var(d)), t with J - 1 degrees of freedom
nadeau_bengio <- function(d, n_test, n_train) {
  J <- length(d); se <- sqrt((1 / J + mean(n_test) / mean(n_train)) * var(d))
  if (se == 0) return(1)
  2 * pt(-abs(mean(d) / se), J - 1)
}

# ---------------------------------------------------------------------------
# One lesion per patient: the first one operated on (earliest surgery date).
# The date comes from the raw clinical file, which uses two formats:
# "yyyy-mm-dd hh:mm:ss" and "dd/mm/yyyy".
# ---------------------------------------------------------------------------
read_surgery_dates <- function(file) {
  raw <- readr::read_csv(file, col_types = readr::cols(.default = "c"))
  x <- stringr::str_squish(raw$data_cirurgia)
  iso <- !is.na(x) & stringr::str_detect(x, "^\\d{4}-\\d{2}-\\d{2}")
  date <- rep(as.Date(NA), length(x))
  date[iso] <- as.Date(substr(x[iso], 1, 10))
  date[!iso] <- parse_br_date(x[!iso])
  tibble::tibble(id_table = raw$id_table, surgery_date = date)
}

first_lesion <- function(data, dates) {
  b <- dplyr::left_join(data, dates, by = "id_table")
  multi <- b$n_lesions_patient > 1
  stopifnot(!anyNA(b$surgery_date[multi]))
  b %>% dplyr::group_by(patient_id) %>%
    dplyr::arrange(surgery_date, .by_group = TRUE) %>% dplyr::slice(1) %>% dplyr::ungroup() %>%
    dplyr::arrange(id_table)
}
