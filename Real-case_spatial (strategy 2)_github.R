library(mgcv)
library(ks)
library(calculus)
library(cubature)
library(tidyr)
library(dplyr)
library(lme4)
library(tibble)
library(optiSolve)
library(mice)
library(spdep)

miiii <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/miiii_realcase(MA)_final (1-500).csv")[1:100]

# coefff <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/coefff_realcase(MA)_spatial (strategy 1).csv")
# paraa <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/paraaa_realcase(MA)_spatial (strategy 1).csv")
# miiiii <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/miiiii_realcase(MA)_spatial (strategy 1).csv")

n1 <- 28444
n2 <- 19164
J <- 7
k <- 20


coefff <- list() #coeff from kt datasets at convergence (last iteration)
paraa <- list() #para for all iterations
miiiii <- list() #mi at convergence (last iteration)



###################################################################################################
start.time <- Sys.time()
for (b in 1:100){
  if ((b <100 & b %% 5 ==0) | b %% 20 ==0) {print(paste("sample", b, "is being processed"))}
  
  coefff[[b]] <- list()
  paraa[[b]] <- list()
  miiiii[[b]] <- list()
  
  #for each bootstrap data (indexed by b), we run 10 times (each corresponds to a different imputation of race)
  for (t in 1:10){
    #strategy 1 (separate cosine)
    
    # data_1 <- data_1[,1:(18+J)]
    data_1 <- miiii[[b]][[t]]
    data_1 <- data_1[,1:(14)]
    
    para <- data.frame(bootsample=1:100, data_t=t, 
                       mu=NA, sd=NA,
                       intercept=NA, long_s=NA, lat_s=NA, age2=NA, age3=NA, age4=NA, sex=NA,race_imp=NA,
                       diff=NA, diff2=NA, hosp_r03=NA, hosp_r13=NA)
    para$bootsample <- b
    
    
    ######################################################################
    ## Strategy 2: one-cosine spatial version
    ## Solve one xi(X,Y), then impute all R0=0 using the same beta_hat
    ######################################################################
    
    ######################################################################
    ## 1. Standardization objects: based on R0 == 1
    ######################################################################
    fit_M <- subset(data_1, R0 == 1)
    
    M_mu  <- colMeans(fit_M[, c("hosp", "lat_s", "long_s")], na.rm = TRUE)
    M_cov <- cov(fit_M[, c("hosp", "lat_s", "long_s")], use = "complete.obs")
    M_cov <- M_cov + diag(1e-8, nrow(M_cov))
    
    A_inv <- solve(expm::sqrtm(M_cov))
    
    
    ######################################################################
    ## 2. Basis specification
    ######################################################################
    lambda <- matrix(
      c(
        1,1,1,
        1,1,2,
        1,2,1,
        2,1,1,
        1,2,2,
        2,1,2,
        2,2,1
      ),
      ncol = 3, byrow = TRUE
    )
    
    J <- nrow(lambda)
    
    
    ######################################################################
    ## 3. Construct h_j(M)
    ######################################################################
    kernel_w <- exp(-1 * (data_1$hosp_s^2 + data_1$lat_ss^2 + data_1$long_ss^2))
    
    Hmat <- matrix(NA_real_, nrow(data_1), J)
    
    for (j in 1:J) {
      Hmat[, j] <- kernel_w *
        (data_1$hosp_s  ^ lambda[j, 1]) *
        (data_1$lat_ss  ^ lambda[j, 2]) *
        (data_1$long_ss ^ lambda[j, 3])
    }
    
    colnames(Hmat) <- paste0("h", 1:J)
    data_1[, paste0("h", 1:J)] <- Hmat
    
    
    ######################################################################
    ## 4. Fit f1 = P(hosp = 1 | X, Z, phi, R0 = 1)
    ## Strategy 2 uses all R0 == 1, not only R0 == 1 & R1 == 1
    ######################################################################
    data_1$age_f <- factor(data_1$age)
    data_1$sex_f <- factor(data_1$sex)
    data_1$race_imp_f <- factor(data_1$race_imp)
    
    data_1$county_name <- as.character(data_1$county)
    data_1$county_id <- match(data_1$county_name, county_levels)
    
    if (any(is.na(data_1$county_id))) {
      print(unique(data_1$county_name[is.na(data_1$county_id)]))
      stop("Some counties are not matched to county_levels.")
    }
    
    fit_f1 <- fit_carbayes_binomial(
      data = subset(data_1, R0 == 1),
      formula = hosp ~ long_s + lat_s + age_f + sex_f + race_imp_f,
      county_var = "county_id",
      W = W,
      burnin = 500,
      n.sample = 1500,
      thin = 5,
      rho = NULL,
      verbose = FALSE
    )
    
    
    ######################################################################
    ## 5. Initialize phi_hat from f1
    ######################################################################
    phi_init <- data.frame(
      county_id = 1:nrow(W),
      phi_hat = fit_f1$phi
    )
    
    data_1 <- data_1 %>%
      dplyr::select(-dplyr::any_of("phi_hat")) %>%
      dplyr::left_join(phi_init, by = "county_id") %>%
      dplyr::mutate(phi_hat = ifelse(is.na(phi_hat), 0, phi_hat))
    
    
    ######################################################################
    ## 6. Estimate H_j = E{h_j(M) | race_imp, long_s, lat_s, R0 = 1}
    ## Strategy 2 uses R0 == 1
    ######################################################################
    H_hat <- matrix(NA_real_, nrow(data_1), J)
    data_fit <- subset(data_1, R0 == 1)
    
    for (j in 1:J) {
      hname <- paste0("h", j)
      form <- as.formula(
        paste0(hname, " ~ long_s * lat_s + factor(race_imp)")
      )
      
      mod_j <- lm(form, data = data_fit)
      H_hat[, j] <- predict(mod_j, newdata = data_1)
      rm(mod_j)
    }
    
    colnames(H_hat) <- paste0("H", 1:J)
    data_1[, paste0("H", 1:J)] <- H_hat
    
    
    ######################################################################
    ## 7. kde1 = f(race_imp, long_s, lat_s, R0 = 1, S = 0)
    ######################################################################
    freq_grid <- data_1 %>%
      dplyr::count(race_imp, long_s, lat_s, name = "n_all") %>%
      dplyr::select(race_imp, long_s, lat_s)
    
    tem1 <- subset(data_1, R0 == 1)
    mass1 <- (nrow(tem1) / n1) * (n1 / (n1 + n2))
    
    freq_grid$kde1 <- kde2d_by_race_on_grid(
      train_df   = tem1,
      grid_df    = freq_grid,
      mass_total = mass1
    )
    
    data_1 <- merge(
      data_1,
      freq_grid[, c("race_imp", "long_s", "lat_s", "kde1")],
      by = c("race_imp", "long_s", "lat_s"),
      all.x = TRUE
    )
    
    data_1 <- data_1[order(data_1$county, data_1$age, data_1$sex, data_1$race), ]
    
    
    ######################################################################
    ## 8. T_j = H_j * kde1
    ######################################################################
    for (j in 1:J) {
      data_1[[paste0("T", j)]] <- data_1[[paste0("H", j)]] * data_1$kde1
    }
    
    
    ######################################################################
    ## 9. kde0 = f(race_imp, long_s, lat_s, R0 = 0, S = 0)
    ######################################################################
    tem0 <- subset(data_1, R0 == 0)
    mass0 <- (nrow(tem0) / n1) * (n1 / (n1 + n2))
    
    freq_grid$kde0 <- kde2d_by_race_on_grid(
      train_df   = tem0,
      grid_df    = freq_grid,
      mass_total = mass0
    )
    
    data_1 <- merge(
      data_1[, setdiff(names(data_1), "kde0")],
      freq_grid[, c("race_imp", "long_s", "lat_s", "kde0")],
      by = c("race_imp", "long_s", "lat_s"),
      all.x = TRUE
    )
    
    data_1 <- data_1[order(data_1$county, data_1$age, data_1$sex, data_1$race), ]
    
    
    ######################################################################
    ## 10. Solve one cosine beta_hat
    ######################################################################
    T_vars <- paste0("T", 1:J)
    
    formula_ls <- as.formula(
      paste("kde0 ~", paste(T_vars, collapse = "+"), "- 1")
    )
    
    ls <- lm(formula_ls, data = subset(data_1, R0 == 0))
    beta_hat <- ls$coefficients
    
    
    ######################################################################
    ## Iterative process
    ######################################################################
    para[1, 3] <- mean(subset(data_1, R0 == 1)$hosp, na.rm = TRUE)
    para[1, 4] <- sd(subset(data_1, R0 == 1)$hosp, na.rm = TRUE)
    para[1, 5:12] <- fit_f1$beta
    
    # kt_phi <- 3   # or 10
    kt_phi <- 5   # or 10
    max_iter <- 50
    
    for (s in 1:max_iter) {
      
      kt <- kt_phi
      
      idx_mis <- which(data_1$R0 == 0)
      hosp_imp_mat <- matrix(NA_integer_, nrow(data_1), kt)
      
      for (i in idx_mis) {
        
        hosp_imp_mat[i, ] <- impute_hosp_s2(
          row      = data_1[i, ],
          beta_hat = beta_hat,
          k        = kt,
          fit_f1   = fit_f1,
          A_inv    = A_inv,
          M_mu     = M_mu,
          lambda   = lambda
        )
      }
      
      colnames(hosp_imp_mat) <- paste0("hosp_imp_", 1:kt)
      
      baseline_vars <- c(
        "county", "county_id",
        "age", "sex", "race", "race2",
        "age_f", "sex_f", "race_imp_f",
        "hosp", "lat_s", "long_s",
        "hosp_s", "lat_ss", "long_ss",
        "race_imp", "R0", "R1", "phi_hat"
      )
      
      mi <- cbind(
        data_1[, baseline_vars, drop = FALSE],
        hosp_imp_mat
      )
      
      coeff <- data.frame(
        sample = 1:kt,
        mu = NA, sd = NA,
        intercept = NA, long_s = NA, lat_s = NA,
        age2 = NA, age3 = NA, age4 = NA, sex = NA, race_imp = NA,
        diff = NA, diff2 = NA, hosp_r03 = NA, hosp_r13 = NA
      )
      
      phi_list <- vector("list", kt)
      
      for (kk in 1:kt) {
        
        imp_col <- paste0("hosp_imp_", kk)
        
        mi$hosp_r <- ifelse(
          mi$R0 == 0,
          mi[[imp_col]],
          mi$hosp
        )
        mi$hosp_r <- as.numeric(as.character(mi$hosp_r))
        
        coeff$mu[kk] <- mean(mi$hosp_r, na.rm = TRUE)
        coeff$sd[kk] <- sd(mi$hosp_r, na.rm = TRUE)
        
        fit_phi <- fit_carbayes_binomial(
          data = mi,
          formula = hosp_r ~ long_s + lat_s + factor(age) + factor(sex) + factor(race_imp),
          county_var = "county_id",
          W = W,
          burnin = 500,
          n.sample = 1500,
          thin = 5,
          rho = NULL,
          verbose = FALSE
        )
        
        coeff[kk, 4:11] <- fit_phi$beta
        
        phi_list[[kk]] <- data.frame(
          county_id = 1:nrow(W),
          phi_hat = fit_phi$phi
        )
        
        coeff$diff[kk]  <- get_missing_diff(mi, "hosp_r", "R0")
        coeff$diff2[kk] <- get_missing_diff(mi, "race_imp", "R1")
        
        fit_R0 <- glm(
          R0 ~ long_s + lat_s + factor(hosp_r),
          family = binomial(link = "logit"),
          data = mi
        )
        coef_R0 <- coef(fit_R0)
        coeff$hosp_r03[kk] <- coef_R0[grep("^factor\\(hosp_r\\)", names(coef_R0))[1]]
        
        fit_R1 <- glm(
          R1 ~ long_s + lat_s + factor(hosp_r),
          family = binomial(link = "logit"),
          data = mi
        )
        coef_R1 <- coef(fit_R1)
        coeff$hosp_r13[kk] <- coef_R1[grep("^factor\\(hosp_r\\)", names(coef_R1))[1]]
      }
      
      para[s + 1, 3:16] <- apply(coeff[, 2:15], 2, mean, na.rm = TRUE)
      
      
      #update averaged phi from above kt datasets
      phi_new <- dplyr::bind_rows(phi_list, .id = "imp") %>%
        dplyr::group_by(county_id) %>%
        dplyr::summarise(
          phi_hat_new = mean(phi_hat, na.rm = TRUE),
          .groups = "drop"
        )
      
      data_1 <- data_1 %>%
        dplyr::select(-dplyr::any_of("phi_hat")) %>%
        dplyr::left_join(
          phi_new %>% dplyr::rename(phi_hat = phi_hat_new),
          by = "county_id"
        ) %>%
        dplyr::mutate(phi_hat = ifelse(is.na(phi_hat), 0, phi_hat))
      
      
      #convergence
      if (s>5) {
        if (sum((para[s+1,c(3:4,8:12)]-para[s,c(3:4,8:12)])^2) <10^(-3) |
            (s==20)) break   #sqrt(10^(-5)/9)=0.001
      }
      
      remove(hosp_imp_mat)
    }
    
    
    ######################################################################
    #one last imputation with k=50 at convergence
    kt_final <- k
    
    idx_mis <- which(data_1$R0 == 0)
    hosp_imp_mat <- matrix(NA_integer_, nrow(data_1), kt_final)
    
    for (i in idx_mis) {
      
      hosp_imp_mat[i, ] <- impute_hosp_s2(
        row      = data_1[i, ],
        beta_hat = beta_hat,
        k        = kt_final,
        fit_f1   = fit_f1,
        A_inv    = A_inv,
        M_mu     = M_mu,
        lambda   = lambda
      )
    }
    
    colnames(hosp_imp_mat) <- paste0("hosp_imp_", 1:kt_final)
    
    baseline_vars <- c(
      "county", "county_id",
      "age", "sex", "race", "race2",
      "age_f", "sex_f", "race_imp_f",
      "hosp", "lat_s", "long_s",
      "hosp_s", "lat_ss", "long_ss",
      "race_imp", "R0", "R1", "phi_hat"
    )
    
    mi_final <- cbind(
      data_1[, baseline_vars, drop = FALSE],
      hosp_imp_mat
    )
    
    
    coeff_final <- data.frame(
      sample = 1:kt_final,
      mu = NA, sd = NA,
      intercept = NA, long_s = NA, lat_s = NA,
      age2 = NA, age3 = NA, age4 = NA, sex = NA, race_imp = NA,
      diff = NA, diff2 = NA, hosp_r03 = NA, hosp_r13 = NA
    )
    
    for (kk in 1:kt_final) {
      
      imp_col <- paste0("hosp_imp_", kk)
      
      mi_final$hosp_r <- ifelse(
        mi_final$R0 == 0,
        mi_final[[imp_col]],
        mi_final$hosp
      )
      mi_final$hosp_r <- as.numeric(as.character(mi_final$hosp_r))
      
      coeff_final$mu[kk] <- mean(mi_final$hosp_r, na.rm = TRUE)
      coeff_final$sd[kk] <- sd(mi_final$hosp_r, na.rm = TRUE)
      
      fit_final <- fit_carbayes_binomial(
        data = mi_final,
        formula = hosp_r ~ long_s + lat_s + factor(age) + factor(sex) + factor(race_imp),
        county_var = "county_id",
        W = W,
        burnin = 500,
        n.sample = 1500,
        thin = 5,
        rho = NULL,
        verbose = FALSE
      )
      # lme4::glmer(hosp_r ~ long_s + lat_s + factor(age) + factor(sex) + factor(race_imp) + (1 | county),
      #             family = binomial(link = "logit"), data = mi_final)
      # glm(hosp_r ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=mi_final)$coefficients
      # aggregate(hosp_r ~ race_imp, data = mi_final, mean)
      
      coeff_final[kk, 4:11] <- fit_final$beta
      
      coeff_final$diff[kk]  <- get_missing_diff(mi_final, "hosp_r", "R0")
      coeff_final$diff2[kk] <- get_missing_diff(mi_final, "race_imp", "R1")
      
      fit_R0 <- glm(R0 ~ long_s + lat_s + factor(hosp_r), family = binomial(link = "logit"),data = mi_final)
      coef_R0 <- coef(fit_R0)
      coeff_final$hosp_r03[kk] <- coef_R0[grep("^factor\\(hosp_r\\)", names(coef_R0))[1]]
      
      fit_R1 <- glm(R1 ~ long_s + lat_s + factor(hosp_r), family = binomial(link = "logit"), data = mi_final)
      coef_R1 <- coef(fit_R1)
      coeff_final$hosp_r13[kk] <- coef_R1[grep("^factor\\(hosp_r\\)", names(coef_R1))[1]]

    }
    
    #save for (b,t) 
    coefff[[b]][[t]] <- coeff_final
    paraa[[b]][[t]] <- para
    miiiii[[b]][[t]] <- mi_final
    
    
    remove(Hmat)
    remove(H_hat)
    remove(ls)
    remove(mi)
    # remove(pseudo)
    remove(tem0)
    remove(tem1)
    remove(coeff)
    remove(data_1)
    
    
  }#done for one bootstrapped data (for 10 imputed sets of race, each also has a long iteration sequence)
  
  
}
end.time <- Sys.time()
time.taken <- end.time - start.time
time.taken

