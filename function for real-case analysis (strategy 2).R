kde2d_by_race_on_grid <- function(train_df, grid_df,
                                  race_var = "race_imp",
                                  xvars = c("long_s","lat_s"),
                                  mass_total,
                                  bw_floor = 1e-6) {
  # train_df: 用来训练 KDE 的样本（比如 R11 或 R01 等）
  # grid_df : 唯一格点（race,long,lat）
  # mass_total: 目标总质量 P(R=pattern,S=0) 之类
  
  out <- rep(NA_real_, nrow(grid_df))
  
  p1 <- mean(train_df[[race_var]] == 1, na.rm=TRUE)
  p0 <- 1 - p1
  
  for (rr in c(0,1)) {
    idxg <- which(grid_df[[race_var]] == rr)
    if (length(idxg)==0) next
    
    tr <- subset(train_df, train_df[[race_var]] == rr)
    if (nrow(tr) < 5) {
      # 太少就均匀铺
      out[idxg] <- (if(rr==1) p1 else p0) * mass_total / length(idxg)
      next
    }
    
    X_train <- as.matrix(tr[, xvars])
    X_eval  <- as.matrix(grid_df[idxg, xvars])
    
    H <- tryCatch(ks::Hscv(X_train), error=function(e) NULL)
    if (is.null(H)) {
      sds <- apply(X_train, 2, sd, na.rm=TRUE)
      sds[!is.finite(sds) | sds <= 0] <- bw_floor
      H <- diag(sds^2, nrow=length(sds))
    }
    
    dens <- ks::kde(X_train, H, eval.points = X_eval)$estimate
    dens <- pmax(dens, 0)
    
    target_mass_rr <- (if(rr==1) p1 else p0) * mass_total
    
    if (sum(dens) > 0) {
      dens <- dens / sum(dens) * target_mass_rr
    } else {
      dens <- rep(target_mass_rr / length(dens), length(dens))
    }
    
    out[idxg] <- dens
  }
  
  out
}


build_h_vec <- function(hosp, lat_s, long_s,
                        A_inv, M_mu, lambda) {
  
  ## 标准化（与 strategy 2 完全一致）
  M_std <- as.numeric(
    A_inv %*% (c(hosp, lat_s, long_s) - M_mu)
  )
  
  hosp_s  <- M_std[1]
  lat_ss  <- M_std[2]
  long_ss <- M_std[3]
  
  rho <- exp(-(hosp_s^2 + lat_ss^2 + long_ss^2))
  
  J <- nrow(lambda)
  h_vec <- numeric(J)
  
  for (j in 1:J) {
    h_vec[j] <- rho *
      (hosp_s  ^ lambda[j, 1]) *
      (lat_ss  ^ lambda[j, 2]) *
      (long_ss ^ lambda[j, 3])
  }
  
  h_vec
}

cosine_val <- function(hosp, row, beta,
                       A_inv, M_mu, lambda) {
  
  h_vec <- build_h_vec(
    hosp   = hosp,
    lat_s  = row$lat_s,
    long_s = row$long_s,
    A_inv  = A_inv,
    M_mu   = M_mu,
    lambda = lambda
  )
  
  # max(sum(h_vec * beta, na.rm = TRUE), 0)
  pmax(sum(h_vec * beta, na.rm = TRUE), 1e-8)
}


impute_hosp_s2 <- function(row, beta_hat, k,
                           fit_f1,
                           A_inv, M_mu, lambda) {
  
  if (!is.data.frame(row)) row <- as.data.frame(row)
  if (nrow(row) != 1) row <- row[1, , drop = FALSE]
  
  p1 <- predict_f1_with_current_phi(
    fit_obj = fit_f1,
    newdata = row
  )
  
  p1 <- as.numeric(p1)[1]
  p1 <- min(max(p1, 1e-8), 1 - 1e-8)
  
  p0 <- 1 - p1
  
  cos0 <- cosine_val(0, row, beta_hat, A_inv, M_mu, lambda)
  cos1 <- cosine_val(1, row, beta_hat, A_inv, M_mu, lambda)
  
  w0 <- p0 * cos0
  w1 <- p1 * cos1
  
  if (!is.finite(w0 + w1) || (w0 + w1) <= 0) {
    prob1 <- p1
  } else {
    prob1 <- w1 / (w0 + w1)
  }
  
  prob1 <- min(max(prob1, 1e-8), 1 - 1e-8)
  
  rbinom(k, size = 1, prob = prob1)
}


get_missing_diff <- function(dat, group_var, R_var) {
  
  tab <- dat %>%
    dplyr::count(.data[[group_var]], .data[[R_var]]) %>%
    tidyr::complete(
      !!rlang::sym(group_var) := c(0, 1),
      !!rlang::sym(R_var) := c(0, 1),
      fill = list(n = 0)
    ) %>%
    dplyr::group_by(.data[[group_var]]) %>%
    dplyr::mutate(
      percent = ifelse(sum(n) > 0, n / sum(n), NA_real_)
    ) %>%
    dplyr::ungroup()
  
  p1 <- tab$percent[tab[[group_var]] == 1 & tab[[R_var]] == 0]
  p0 <- tab$percent[tab[[group_var]] == 0 & tab[[R_var]] == 0]
  
  as.numeric(p1 - p0)
}



fit_carbayes_binomial <- function(data, formula, county_var, W,
                                  burnin = 500,
                                  n.sample = 2000,
                                  thin = 5,
                                  rho = NULL,
                                  verbose = FALSE) {
  data <- as.data.frame(data)
  
  if (!county_var %in% names(data)) {
    stop("county_var = '", county_var, "' is not in data.")
  }
  
  vars_needed <- unique(c(all.vars(formula), county_var))
  missing_vars <- setdiff(vars_needed, names(data))
  if (length(missing_vars) > 0) {
    stop("These variables are missing from data: ",
         paste(missing_vars, collapse = ", "))
  }
  
  dat <- data[, vars_needed, drop = FALSE]
  dat <- dat[complete.cases(dat), , drop = FALSE]
  rownames(dat) <- NULL
  
  if (nrow(dat) == 0) {
    stop("No complete cases remain after removing missing values.")
  }
  
  county <- as.integer(as.character(dat[[county_var]]))
  K <- nrow(W)
  
  if (any(is.na(county))) {
    stop("county contains NA after coercion to integer.")
  }
  if (any(county < 1 | county > K)) {
    stop("county index must be between 1 and nrow(W).")
  }
  
  yname <- all.vars(formula)[1]
  
  y <- dat[[yname]]
  if (is.factor(y) || is.character(y)) {
    y <- as.numeric(as.character(y))
  } else {
    y <- as.numeric(y)
  }
  
  if (!all(y %in% c(0, 1), na.rm = TRUE)) {
    stop(
      "The binomial response must be coded as 0/1. Found values: ",
      paste(sort(unique(y)), collapse = ", ")
    )
  }
  
  dat[[yname]] <- y
  
  mf <- model.frame(formula, data = dat)
  xlevels <- .getXlevels(terms(formula), mf)
  
  fit <- CARBayes::S.CARmultilevel(
    formula = formula,
    family = "binomial",
    trials = rep(1, nrow(dat)),
    data = dat,
    W = as.matrix(W),
    ind.area = county,
    burnin = burnin,
    n.sample = n.sample,
    thin = thin,
    rho = rho,
    verbose = verbose
  )
  
  X_tmp <- model.matrix(
    delete.response(terms(formula)),
    data = dat
  )
  
  beta_hat <- colMeans(fit$samples$beta)
  names(beta_hat) <- colnames(X_tmp)
  
  phi_hat <- colMeans(fit$samples$phi)
  
  rho_hat <- if ("rho" %in% names(fit$samples)) {
    mean(fit$samples$rho)
  } else {
    rho
  }
  
  tau2_hat <- if ("tau2" %in% names(fit$samples)) {
    mean(fit$samples$tau2)
  } else {
    NA_real_
  }
  
  list(
    fit = fit,
    beta = beta_hat,
    phi = phi_hat,
    rho = rho_hat,
    tau2 = tau2_hat,
    formula = formula,
    county_var = county_var,
    xlevels = xlevels,
    data_used = dat
  )
}


predict_f1_with_current_phi <- function(fit_obj, newdata) {
  
  newdata <- as.data.frame(newdata)
  
  for (v in names(fit_obj$xlevels)) {
    newdata[[v]] <- factor(newdata[[v]], levels = fit_obj$xlevels[[v]])
  }
  
  X_new <- model.matrix(
    delete.response(terms(fit_obj$formula)),
    data = newdata
  )
  
  beta <- fit_obj$beta
  
  missing_cols <- setdiff(names(beta), colnames(X_new))
  if (length(missing_cols) > 0) {
    for (cc in missing_cols) {
      X_new <- cbind(X_new, 0)
      colnames(X_new)[ncol(X_new)] <- cc
    }
  }
  
  X_new <- X_new[, names(beta), drop = FALSE]
  
  eta <- as.numeric(X_new %*% beta) + newdata$phi_hat
  
  plogis(eta)
}



county_levels <- c(
  "BARNSTABLE", "BERKSHIRE", "BRISTOL", "ESSEX", "FRANKLIN", "HAMPDEN",
  "HAMPSHIRE", "MIDDLESEX", "NORFOLK", "PLYMOUTH", "SUFFOLK", "WORCESTER"
)

W <- matrix(0, nrow = length(county_levels), ncol = length(county_levels))
rownames(W) <- colnames(W) <- county_levels

add_edge <- function(a, b) {
  W[a, b] <<- 1
  W[b, a] <<- 1
}

# Western / central MA
add_edge("BERKSHIRE", "FRANKLIN")
add_edge("BERKSHIRE", "HAMPSHIRE")
add_edge("BERKSHIRE", "HAMPDEN")

add_edge("FRANKLIN", "HAMPSHIRE")
add_edge("FRANKLIN", "WORCESTER")

add_edge("HAMPSHIRE", "HAMPDEN")
add_edge("HAMPSHIRE", "WORCESTER")

add_edge("HAMPDEN", "WORCESTER")

# Central / eastern MA
add_edge("WORCESTER", "MIDDLESEX")
add_edge("WORCESTER", "NORFOLK")

add_edge("MIDDLESEX", "ESSEX")
add_edge("MIDDLESEX", "SUFFOLK")
add_edge("MIDDLESEX", "NORFOLK")

# Boston / coastal counties
add_edge("ESSEX", "SUFFOLK")
add_edge("SUFFOLK", "NORFOLK")

add_edge("NORFOLK", "BRISTOL")
add_edge("NORFOLK", "PLYMOUTH")

add_edge("BRISTOL", "PLYMOUTH")

add_edge("PLYMOUTH", "BARNSTABLE")

# W
# rowSums(W)
