#### CCI Alternatives and Extensions ####
# Loading Libraries
library(ranger)
library(weightedGCM)
library(CCI)
# Section 6.0.1 Quantile testing

CCI_Quantile <- function(formula,
                         data,
                         taus       = seq(0.1, 0.9, by = 0.1),
                         n_perm     = 100,
                         train_frac = 0.7,
                         n_splits   = 1,
                         num.trees  = 700,
                         nthread    = 1,
                         verbose    = TRUE,
                         seed = NULL,
                         ...) {
  
  if (!is.null(seed)) set.seed(seed)
  
  f_chr <- as.character(formula)
  if (length(f_chr) != 3) {
    stop("Formula must be of the form: Y ~ X | Z1 + Z2 + ...")
  }
  y_name <- f_chr[2]
  rhs    <- f_chr[3]
  
  parts <- strsplit(rhs, "\\|")[[1]]
  if (length(parts) != 2) {
    stop("Right-hand side must contain exactly one '|', e.g. Y ~ X | Z1 + Z2")
  }
  x_str <- trimws(parts[1])
  z_str <- trimws(parts[2])
  
  # X: single variable (for now)
  x_name <- all.vars(as.formula(paste("~", x_str)))
  if (length(x_name) != 1) {
    stop("Currently CCI_Quantile supports exactly ONE X variable on the left of '|'.")
  }
  
  # Z: conditioning set, can be empty or multiple
  z_names <- if (nchar(z_str) == 0) character(0) else all.vars(as.formula(paste("~", z_str)))
  
  # Sanity checks
  vars_needed <- c(y_name, x_name, z_names)
  if (!all(vars_needed %in% names(data))) {
    stop("Not all variables in formula are found in 'data'. Missing: ",
         paste(setdiff(vars_needed, names(data)), collapse = ", "))
  }
  
  n <- nrow(data)
  
  Y <- data[[y_name]]
  X <- data[[x_name]]
  Z <- if (length(z_names) > 0) data[, z_names, drop = FALSE] else NULL
  
  pinball_loss_vec <- function(y, q, tau) {
    # vectorised pinball loss
    diff <- y - q
    (tau * pmax(diff, 0)) + ((1 - tau) * pmax(-diff, 0))
  }
  
  compute_mean_pinball <- function(actual, pred_quantiles, taus) {
    # pred_quantiles: matrix n_test x K (K = length(taus))
    K <- length(taus)
    vapply(
      seq_len(K),
      FUN.VALUE = numeric(1),
      FUN = function(k) {
        tau_k <- taus[k]
        q_k   <- pred_quantiles[, k]
        mean(pinball_loss_vec(actual, q_k, tau_k))
      }
    )
  }
  
  n_train <- floor(train_frac * n)
  if (n_train <= 5 || n_train >= n - 5) {
    stop("train_frac leads to degenerate train/test split.")
  }
  
  splits <- vector("list", n_splits)
  for (s in seq_len(n_splits)) {
    train_idx <- sample.int(n, size = n_train, replace = FALSE)
    test_idx  <- setdiff(seq_len(n), train_idx)
    splits[[s]] <- list(train = train_idx, test = test_idx)
  }
  
  null_losses_tau_splits <- vector("list", n_splits)
  
  for (s in seq_len(n_splits)) {
    idx_tr <- splits[[s]]$train
    idx_te <- splits[[s]]$test
    
    if (length(z_names) == 0) {
      # No Z: we need at least one predictor for ranger.
      # Introduce a constant dummy variable.
      data_null <- data
      data_null$.__const <- 0
      f_null <- as.formula(paste(y_name, "~.__const"))
    } else {
      data_null <- data
      f_null <- as.formula(paste(y_name, "~", paste(z_names, collapse = " + ")))
    }
    
    m0 <- ranger::ranger(
      formula     = f_null,
      data        = data_null[idx_tr, , drop = FALSE],
      num.trees   = num.trees,
      quantreg    = TRUE,
      num.threads = nthread,
      keep.inbag  = FALSE,
      ...
    )
    
    pred0 <- predict(
      m0,
      data      = data_null[idx_te, , drop = FALSE],
      type      = "quantiles",
      quantiles = taus
    )
    
    pred_q0 <- as.matrix(pred0$predictions)
    y_te    <- data[idx_te, y_name]
    
    loss0_tau <- compute_mean_pinball(y_te, pred_q0, taus)
    null_losses_tau_splits[[s]] <- loss0_tau
  }
  
  K <- length(taus)
  delta_tau_splits <- matrix(NA_real_, nrow = n_splits, ncol = K)
  
  for (s in seq_len(n_splits)) {
    idx_tr <- splits[[s]]$train
    idx_te <- splits[[s]]$test
    
    data_alt <- data
    # Formula: Y ~ X + Z
    rhs_alt <- c(x_name, z_names)
    f_alt   <- as.formula(paste(y_name, "~", paste(rhs_alt, collapse = " + ")))
    
    m1 <- ranger::ranger(
      formula     = f_alt,
      data        = data_alt[idx_tr, , drop = FALSE],
      num.trees   = num.trees,
      quantreg    = TRUE,
      num.threads = nthread,
      keep.inbag  = FALSE,
      ...
    )
    
    pred1 <- predict(
      m1,
      data      = data_alt[idx_te, , drop = FALSE],
      type      = "quantiles",
      quantiles = taus
    )
    
    pred_q1 <- as.matrix(pred1$predictions)
    y_te    <- data[idx_te, y_name]
    
    loss1_tau <- compute_mean_pinball(y_te, pred_q1, taus)
    loss0_tau <- null_losses_tau_splits[[s]]
    
    delta_tau_splits[s, ] <- loss0_tau - loss1_tau  # improvement per tau
  }
  
  # Average across splits → observed per-tau statistic
  stat_tau_obs <- colMeans(delta_tau_splits)
  # Global statistic: average over taus 
  stat_global_obs <- mean(stat_tau_obs)
  
  perm_global <- numeric(n_perm)
  perm_tau    <- matrix(NA_real_, nrow = n_perm, ncol = K)
  
  for (b in seq_len(n_perm)) {
    if (verbose && (b %% max(1, floor(n_perm / 10)) == 0)) {
      message("Permutation ", b, " / ", n_perm)
    }
    
    # Permute X, keep Y and Z fixed
    X_perm <- sample(X)
    data_perm <- data
    data_perm[[x_name]] <- X_perm
    
    delta_tau_splits_perm <- matrix(NA_real_, nrow = n_splits, ncol = K)
    
    for (s in seq_len(n_splits)) {
      idx_tr <- splits[[s]]$train
      idx_te <- splits[[s]]$test
      
      # Formula: Y ~ X_perm + Z
      rhs_alt <- c(x_name, z_names)
      f_alt   <- as.formula(paste(y_name, "~", paste(rhs_alt, collapse = " + ")))
      
      m1p <- ranger::ranger(
        formula     = f_alt,
        data        = data_perm[idx_tr, , drop = FALSE],
        num.trees   = num.trees,
        quantreg    = TRUE,
        num.threads = nthread,
        keep.inbag  = FALSE,
        ...
      )
      
      pred1p <- predict(
        m1p,
        data      = data_perm[idx_te, , drop = FALSE],
        type      = "quantiles",
        quantiles = taus
      )
      
      pred_q1p <- as.matrix(pred1p$predictions)
      y_te     <- data_perm[idx_te, y_name]
      
      loss1p_tau <- compute_mean_pinball(y_te, pred_q1p, taus)
      loss0_tau  <- null_losses_tau_splits[[s]]
      
      delta_tau_splits_perm[s, ] <- loss0_tau - loss1p_tau
    }
    
    stat_tau_perm <- colMeans(delta_tau_splits_perm)
    stat_global_perm <- mean(stat_tau_perm)
    
    perm_tau[b, ]    <- stat_tau_perm
    perm_global[b]   <- stat_global_perm
  }
  
  p_global <- (1 + sum(perm_global >= stat_global_obs)) / (n_perm + 1)
  
  p_tau <- sapply(seq_len(K), function(k) {
    (1 + sum(perm_tau[, k] >= stat_tau_obs[k])) / (n_perm + 1)
  })
  names(p_tau) <- paste0("tau_", taus)
  
  
  list(
    method       = "CCI_Quantile (QRF + pinball loss)",
    formula      = formula,
    taus         = taus,
    p_global     = p_global,
    p_tau        = p_tau,
    stat_global  = stat_global_obs,
    stat_tau     = stat_tau_obs,
    perm_global  = perm_global,
    perm_tau     = perm_tau,
    n_perm       = n_perm,
    n_splits     = n_splits,
    train_frac   = train_frac
  )
}

# Simple toy data test
n  <- 500
Z1 <- rnorm(n)
Z2 <- rnorm(n)
X  <- 0.5 * Z1 + rnorm(n)
Y  <- 2 * Z1 + 3 * Z2 + 1.5 * X + rnorm(n)

dat <- data.frame(Y, X, Z1, Z2)

res <- CCI_Quantile(
  Y ~ X | Z1 + Z2,
  data      = dat,
  taus      = seq(0.1, 0.9, by = 0.2),
  n_perm    = 150,
  n_splits  = 1,
  train_frac = 0.7,
  num.trees = 300,
  seed = 1,
  verbose   = TRUE
)

res$p_global
res$p_tau
res$stat_tau

##########################################################
sim_quantile_tail <- function(n = 1500,
                              beta_tail = 2,   # strength of X effect in tail
                              p_base    = 0.7, # prob of base component
                              gap       = 5,   # vertical gap between base and tail
                              sd_base   = 1,
                              sd_tail   = 0.5,
                              seed      = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # Covariates
  Z <- rnorm(n)
  X <- rnorm(n)
  
  # Component indicator: 0 = base (no X), 1 = tail (X-dependent)
  comp <- rbinom(n, size = 1, prob = p_base)  
  
  # base: comp == 1, tail: comp == 0 
  base_idx <- comp == 1
  tail_idx <- !base_idx
  
  # Mean function of Z (just something nontrivial)
  mu <- 1.5 * Z
  
  Y <- numeric(n)
  
  # Base component: independent of X
  Y[base_idx] <- mu[base_idx] + rnorm(sum(base_idx), sd = sd_base)
  
  # Tail component: shifted up by 'gap' and depends on X
  # The 'gap' ensures these Y-values are typically above the bulk of the base distribution
  Y[tail_idx] <- mu[tail_idx] +
    gap +
    beta_tail * X[tail_idx] +
    rnorm(sum(tail_idx), sd = sd_tail)
  
  data.frame(Y = Y, X = X, Z = Z, comp = ifelse(base_idx, "base", "tail"))
}


data <- sim_quantile_tail(seed = 8)
data$C <- as.numeric(factor(data$comp, levels = c("base", "tail")))
# Testing with GCM 
wgcm.fix(X = data$X, Y = data$Y, Z = data.frame(data$Z), regr.meth = "gam", weight.num = 0)
# Testing with CCI
summary(CCI.test(formula = Y ~ X | Z, data = data, nrounds = 1500, seed = 1, parametric = T, subsample = "No"))
# summary(CCI.test(formula = X ~ Y | Z, data = data, nrounds = 1500, seed = 1, parametric = T, subsample = "No"))

# Test with quantile-based CCI (takes a few minutes)
res <- CCI_Quantile(
  Y ~ X | Z,
  data      = data,
  taus      = seq(0.1, 0.9, by = 0.1),
  n_perm    = 150,
  n_splits  = 5,
  train_frac = 0.5,
  num.trees = 600,
  verbose   = TRUE,
  seed = 1
)

res$p_global      
res$p_tau         
res$stat_tau      

resII <- CCI_Quantile(
  X ~ Y | Z,
  data      = data,
  taus      = seq(0.1, 0.9, by = 0.1),
  n_perm    = 150,
  n_splits  = 5,
  train_frac = 0.5,
  num.trees = 600,
  verbose   = TRUE,
  seed = 1
)

resII$p_global      
resII$p_tau         
resII$stat_tau      



sim_hetero_quantile <- function(n        = 1500,
                                beta_z   = 1.5,   # effect of Z on mean of Y
                                sigma_0  = 1.0,   # baseline noise level
                                sigma_1  = 1.5,   # strength of heteroskedasticity in |X|
                                seed     = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # Covariates
  Z <- rnorm(n)
  X <- rnorm(n)
  
  # Heteroskedastic noise scale
  sigma_x <- sigma_0 + sigma_1 * abs(X)
  
  # Independent noise
  eps <- rnorm(n)
  
  # Outcome: mean depends only on Z, variance depends on X
  Y <- beta_z * Z + sigma_x * eps
  
  data.frame(Y = Y, X = X, Z = Z, sigma_x = sigma_x)
}
set.seed(19)
data <- sim_hetero_quantile(n = 1500)
summary(CCI.test(formula = Y ~ X | Z, data = data, nrounds = 2000, seed = 1, parametric = T, subsample = "No"))
# summary(CCI.test(formula = X ~ Y | Z, data = data, nrounds = 2000, seed = 1, parametric = T, subsample = "No"))
wgcm.fix(X = data$X, Y = data$Y, Z = data.frame(data$Z), regr.meth = "gam", weight.num = 0)

res <- CCI_Quantile(
  Y ~ X | Z,
  data      = data,
  taus      = seq(0.1, 0.9, by = 0.1),
  n_perm    = 150,
  n_splits  = 1,
  train_frac = 0.5,
  num.trees = 2000,
  verbose   = TRUE
)
res$p_global
res$p_tau

# res <- CCI_Quantile(
#   X ~ Y | Z,
#   data      = data,
#   taus      = seq(0.1, 0.9, by = 0.1),
#   n_perm    = 150,
#   n_splits  = 1,
#   train_frac = 0.5,
#   num.trees = 2000,
#   verbose   = TRUE
# )
# res$p_global
# res$p_tau

# End of script

