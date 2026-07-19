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

# coefff <- list() #coeff from kt datasets at convergence (last iteration)
# paraa <- list() #para for all iterations 
# miiiii <- list() #mi at convergence (last iteration)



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
    ## 0. Basic indices
    ######################################################################
    # idx_11 <- with(data_1, R0 == 1 & R1 == 1)
    # idx_01 <- with(data_1, R0 == 0 & R1 == 1)
    # idx_00 <- with(data_1, R0 == 0 & R1 == 0)
    
    ######################################################################
    ## 1. Lambda & standardization objects (FROM R0==1)
    ######################################################################
    fit_M <- subset(data_1, R0 == 1)
    # fit_M <- subset(data_1, R0 == 1 & R1 ==1)
    
    M_mu  <- colMeans(fit_M[, c("hosp","lat_s","long_s")], na.rm = TRUE)
    M_cov <- cov(fit_M[, c("hosp","lat_s","long_s")], use = "complete.obs")
    A_inv <- solve(expm::sqrtm(M_cov))
    
    
    ######################################################################
    ## 2. Basis specification (ONLY hosp, lat_s, long_s)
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
    
    
    ######################################################################
    ## 3. Build Lambda matrix (same as your PSD construction)
    ######################################################################
    # order3 <- as.matrix(expand.grid(h = 0:2, u = 0:2, v = 0:2))
    # order3 <- order3[rowSums(order3) <= 2, , drop = FALSE]
    # r <- nrow(order3)
    # 
    # P_h1 <- mean(fit_M$hosp)
    # P_h0 <- 1 - P_h1
    # 
    # lat_min  <- min(fit_M$lat_s)
    # lat_max  <- max(fit_M$lat_s)
    # long_min <- min(fit_M$long_s)
    # long_max <- max(fit_M$long_s)
    # 
    # T1 <- paste0("(",A_inv[1,1],"*(h-",M_mu[1],")+",A_inv[1,2],"*(u-",M_mu[2],")+",A_inv[1,3],"*(v-",M_mu[3],"))")
    # T2 <- paste0("(",A_inv[2,1],"*(h-",M_mu[1],")+",A_inv[2,2],"*(u-",M_mu[2],")+",A_inv[2,3],"*(v-",M_mu[3],"))")
    # T3 <- paste0("(",A_inv[3,1],"*(h-",M_mu[1],")+",A_inv[3,2],"*(u-",M_mu[2],")+",A_inv[3,3],"*(v-",M_mu[3],"))")
    # 
    # K_expr <- paste0("exp(-1*(",T1,"^2+",T2,"^2+",T3,"^2))")
    # 
    # h_expr <- function(j){
    #   p <- lambda[j,]
    #   paste0(
    #     if(p[1]>0) paste0("(",T1,")^",p[1]) else "1","*",
    #     if(p[2]>0) paste0("(",T2,")^",p[2]) else "1","*",
    #     if(p[3]>0) paste0("(",T3,")^",p[3]) else "1","*",
    #     K_expr
    #   )
    # }
    # 
    # h_list <- sapply(1:J, h_expr)
    # 
    # calc_I <- function(expr){
    #   f0 <- function(x){
    #     u <- x[1]; v <- x[2]; h <- 0
    #     eval(parse(text=expr))
    #   }
    #   f1 <- function(x){
    #     u <- x[1]; v <- x[2]; h <- 1
    #     eval(parse(text=expr))
    #   }
    #   i0 <- cubature::adaptIntegrate(f0, c(lat_min,long_min), c(lat_max,long_max))$integral
    #   i1 <- cubature::adaptIntegrate(f1, c(lat_min,long_min), c(lat_max,long_max))$integral
    #   i0*P_h0 + i1*P_h1
    # }
    # 
    # lamtha <- matrix(0,J,J)
    # for(i in 1:r){
    #   for(p in 1:J){
    #     for(q in p:J){
    #       expr <- paste0("(",h_list[p],")*(",h_list[q],")")
    #       val <- calc_I(expr)
    #       lamtha[p,q] <- lamtha[q,p] <- lamtha[p,q] + val
    #     }
    #   }
    # }
    
    ######################################################################
    ## 3. h
    ######################################################################
    rho <- exp(-1 * (data_1$hosp_s^2 + data_1$lat_ss^2 + data_1$long_ss^2))
    Hmat <- matrix(NA, nrow(data_1), J)
    for (j in 1:J) {
      Hmat[, j] <- rho *
        (data_1$hosp_s^lambda[j,1]) *
        (data_1$lat_ss^lambda[j,2]) *
        (data_1$long_ss^lambda[j,3])
    }
    colnames(Hmat) <- paste0("h", 1:J)
    data_1[, paste0("h", 1:J)] <- Hmat
    
    
    ######################################################################
    ## 4. f(hosp | R=(1,1), S=0) 
    ######################################################################
    # fit_f11 <- glm(hosp ~ factor(age)+factor(sex)+factor(race_imp)+lat_s+long_s, family = binomial("logit"), 
    #                data = subset(data_1, idx_11))
    data_1$age_f <- factor(data_1$age)
    data_1$sex_f <- factor(data_1$sex)
    data_1$race_imp_f <- factor(data_1$race_imp)
    
    data_1$county_name <- as.character(data_1$county)
    data_1$county_id <- match(data_1$county_name, county_levels)
    
    fit_f11 <- fit_carbayes_binomial(
      data = subset(data_1, R0 == 1 & R1 == 1),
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
    #initialize random effect values
    ######################################################################
    phi_init <- data.frame(
      county_id = 1:nrow(W),
      phi_hat = fit_f11$phi
    )
    data_1 <- data_1 %>%
      dplyr::select(-any_of("phi_hat")) %>%
      dplyr::left_join(phi_init, by = "county_id") %>%
      dplyr::mutate(phi_hat = ifelse(is.na(phi_hat), 0, phi_hat))
    
    # phi_init <- data.frame(
    #   county_id = 1:nrow(W),
    #   county = county_levels,
    #   phi_hat = fit_f11$phi
    # )
    # phi_init
    
    
    ######################################################################
    ## 5. Build H-hat via parametric regression (ONCE) -since now based on R=(1,1) when computing E
    ######################################################################
    H_hat <- matrix(NA, nrow(data_1), J)
    data_fit <-  subset(data_1, R0 == 1 & R1 == 1)
    
    for (j in 1:J) {
      hname <- paste0("h", j)
      form  <- as.formula(
        # paste0(hname, " ~ long_s + lat_s + factor(race_imp)")
        paste0(hname, " ~ long_s * lat_s + factor(race_imp)")
      )
      mod_j <- lm(form, data = data_fit)
      H_hat[, j] <- predict(mod_j, newdata = data_1)
      rm(mod_j)
    }
    
    colnames(H_hat) <- paste0("H", 1:J)
    data_1[, paste0("H", 1:J)] <- H_hat
    
    ######################################################################
    ## 6. kde11 (now in R=(1,1))
    ######################################################################
    # 唯一格点：race,long,lat
    freq_grid <- data_1 %>%
      dplyr::count(race_imp, long_s, lat_s, name="n_all") %>%
      dplyr::select(race_imp, long_s, lat_s)
    
    tem11 <- subset(data_1, R0==1 & R1==1)
    mass11 <- (nrow(tem11) / n1) * (n1 / (n1 + n2))
    
    freq_grid$kde11 <- kde2d_by_race_on_grid(
      train_df   = tem11,
      grid_df    = freq_grid,
      mass_total = mass11
    )
    
    # merge 回 data_1（注意 key 顺序跟你一致）
    data_1 <- merge(data_1, freq_grid, by=c("race_imp","long_s","lat_s"), all.x=TRUE)
    data_1 <- data_1[order(data_1$county,data_1$age,data_1$sex,data_1$race), ]
    
    
    ######################################################################
    ## 7. T = H_hat * kde11
    ######################################################################
    # data_1[,(15+3+J+1+J+1):(15+3+J+1+J+J)] <- data_1[,(15+3+J+1):(15+3+J+1+J-1)]*(data_1$kde11) 
    # colnames(data_1)[(15+3+J+1+J+1):(15+3+J+1+J+J)] <- paste0("T", 1:J)
    for(j in 1:J){
      data_1[[paste0("T", j)]] <- data_1[[paste0("H", j)]] * data_1$kde11
    }
    
    
    ######################################################################
    ## 8. kde01 and kde00 (LHS)
    ######################################################################
    tem01 <- subset(data_1, R0 == 0 & R1 == 1)
    tem00 <- subset(data_1, R0 == 0 & R1 == 0)
    
    mass01 <- (nrow(tem01) / n1) * (n1 / (n1 + n2))
    mass00 <- (nrow(tem00) / n1) * (n1 / (n1 + n2))
    
    freq_grid$kde01 <- kde2d_by_race_on_grid(tem01, freq_grid, mass_total = mass01)
    freq_grid$kde00 <- kde2d_by_race_on_grid(tem00, freq_grid, mass_total = mass00)
    
    data_1 <- merge(data_1[, setdiff(names(data_1), c("kde01","kde00"))],
                    freq_grid[, c("race_imp","long_s","lat_s","kde01","kde00")],
                    by=c("race_imp","long_s","lat_s"), all.x=TRUE)
    
    data_1 <- data_1[order(data_1$county,data_1$age,data_1$sex,data_1$race), ]
    
    
    ######################################################################
    ## 9. solve for cosine
    ######################################################################
    T_vars <- paste0("T", 1:J)
    formula_ls <- as.formula(
      paste("kde00 ~", paste(T_vars, collapse = "+"), "- 1")
    )
    ls <- lm(formula_ls, data = subset(data_1, R0 == 0 & R1 == 0))
    beta_00 <- ls$coefficients
    
    formula_ls <- as.formula(
      paste("kde01 ~", paste(T_vars, collapse = "+"), "- 1")
    )
    ls <- lm(formula_ls, data = subset(data_1, R0 == 0 & R1 == 1))
    beta_01 <- ls$coefficients
    
    
    ######################################################################
    ## 7. Impute hosp
    ######################################################################
    
    #iterative loop starts here:
    #initial values
    para[1, 3] <- mean(subset(data_1,R0==1 & R1==1)$hosp)
    para[1, 4] <- sd(subset(data_1,R0==1 & R1==1)$hosp)
    para[1, 5:12] <- fit_f11$beta
    
    
    for (s in 1:100){
      
      kt <- ifelse(s<=50,5,k) 
      #impute hosp
      idx_mis <- which(data_1$R0 == 0)
      hosp_imp_mat <- matrix(NA_integer_, nrow(data_1), kt)
      
      for (i in idx_mis) {
        
        beta <- if (data_1$R1[i] == 1) beta_01 else beta_00
        
        hosp_imp_mat[i, ] <- impute_hosp(
          row      = data_1[i, ],
          beta    = beta,
          k       = kt,
          fit_f11 = fit_f11,
          A_inv   = A_inv,
          M_mu    = M_mu,
          lambda  = lambda
        )
      }
      colnames(hosp_imp_mat) <- paste0("hosp_imp_", 1:kt)
      
      
      ######################################################################
      #merge back
      ######################################################################
      colnames(hosp_imp_mat) <- paste0("hosp_imp_", 1:kt)
      
      baseline_vars <- c(
        "county", "county_id",
        "age", "sex", "race", "race2", "age_f", "sex_f", "race_imp_f",
        "hosp", "lat_s", "long_s", "hosp_s", "lat_ss", "long_ss",
        "race_imp", "R0", "R1", "phi_hat"
      )
      
      mi <- cbind(
        data_1[, baseline_vars, drop = FALSE],
        hosp_imp_mat
      )
      
      ######################################################################
      #summary
      coeff <- data.frame(sample=1:kt, 
                          mu=NA, sd=NA,
                          intercept=NA, long_s=NA, lat_s=NA, age2=NA, age3=NA, age4=NA, sex=NA,race_imp=NA,
                          diff=NA, diff2=NA, hosp_r03=NA, hosp_r13=NA)
      phi_list <- vector("list", kt)
      
      mi$hosp_r <- NA
      for (kk in 1:kt){
        imp_col <- paste0("hosp_imp_", kk)
        mi$hosp_r <- ifelse(
          mi$R0 == 0,
          mi[[imp_col]],
          mi$hosp
        )
        mi$hosp_r <- as.numeric(as.character(mi$hosp_r))

        coeff$mu[kk] <- mean(mi$hosp_r)
        coeff$sd[kk] <- sd(mi$hosp_r)
        
        #outcome model
        fit_phi <- fit_carbayes_binomial(
          data = mi,
          formula = hosp_r ~ long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),
          # formula = hosp_r ~ long_s+lat_s+age_f+sex_f+race_imp_f,
          county_var = "county_id",
          W = W,
          burnin = 500,
          n.sample = 1500,
          thin = 5,
          rho = NULL,
          verbose = FALSE
        )
        coeff[kk, 4:11] <- fit_phi$beta
        # coeff[kk, 4:11] <- glm(hosp_r ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=mi)$coefficients
        
        # aggregate(hosp_r ~ race_imp, data = mi, mean)
        # lme4::glmer(hosp_r ~ long_s + lat_s + factor(age) + factor(sex) + factor(race_imp) + (1 | county),
        #             family = binomial(link = "logit"), data = mi)
        # fit_carbayes_binomial(
        #   data = mi,
        #   # formula = hosp_r ~ long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),
        #   formula = hosp_r ~ factor(race_imp),
        #   county_var = "county_id",
        #   W = W,
        #   burnin = 500,
        #   n.sample = 2000,
        #   thin = 5,
        #   rho = NULL,
        #   verbose = FALSE
        # )$beta
        # glm(hosp_r ~long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),family=binomial(link='logit'), data=mi)$coefficients
        
        
        #missing% of hosp in true hosp=1 vs. true hosp=0
        prop <- mi %>% dplyr::count(hosp_r,R0)
        prop <- group_by(prop,hosp_r) %>% mutate(percent = n/sum(n))
        coeff$diff[kk] <- prop$percent[3] - prop$percent[1] #missing% of hosp in true hosp=1 vs. true hosp=0; positive means hosp=0的人越不容易missing（due to e.g., hosp=1 can cause more burden）
        
        phi_list[[kk]] <- data.frame(
          county_id = 1:nrow(W),
          phi_hat = fit_phi$phi
        )
        # mi_kk <- mi %>%
        #   dplyr::select(-dplyr::any_of("phi_hat")) %>%
        #   dplyr::left_join(phi_list[[kk]], by = "county_id") %>%
        #   dplyr::mutate(phi_hat = ifelse(is.na(phi_hat), 0, phi_hat))
        
        #missing% of hosp in true hosp=1 vs. true hosp=0
        prop <- mi %>% dplyr::count(race_imp,R1)
        prop <- group_by(prop,race_imp) %>% mutate(percent = n/sum(n))
        coeff$diff2[kk] <- prop$percent[3] - prop$percent[1] #missing% of race in true race=1 vs. true race=0; negative means race=0的 (non-white race) 人更容易missing
        
        #coefficient for hosp in R0 missing model (expect to see negative)
        coeff$hosp_r03[kk] <- glm(R0 ~long_s+lat_s+factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficients[4]
        coeff$hosp_r13[kk] <- glm(R1 ~long_s+lat_s+factor(hosp_r),family=binomial(link='logit'), data=mi)$coefficient[4]
        
      }
      # apply(coeff,2,mean)
      
      para[s+1, 3:16] <- apply(coeff,2,mean)[2:15]
      
      
      #update averaged phi from above kt datasets
      base_keep <- c(
        "county",
        "age", "sex", "race", "race2", "hosp",
        "lat_s", "long_s",
        "hosp_s", "lat_ss", "long_ss",
        "race_imp",
        "R0", "R1",
        "age_f", "sex_f", "race_imp_f",
        "county_name", "county_id"
      )
      data_1 <- data_1[, intersect(base_keep, names(data_1)), drop = FALSE]
      phi_new <- dplyr::bind_rows(phi_list, .id = "imp") %>%
        dplyr::group_by(county_id) %>%
        dplyr::summarise(
          phi_hat_new = mean(phi_hat, na.rm = TRUE),
          .groups = "drop"
        )
      
      data_1 <- data_1 %>%
        dplyr::select(-any_of("phi_hat")) %>%
        dplyr::left_join(
          phi_new %>% dplyr::rename(phi_hat = phi_hat_new),
          by = "county_id"
        ) %>%
        dplyr::mutate(phi_hat = ifelse(is.na(phi_hat), 0, phi_hat))
      
      
      
      #convergence
      #squared distance for all key parameters are <0.5*10^-6 from previous iteration (equivalent to say most para has a 0.0002 change)
      if (s>5) {
        if (sum((para[s+1,c(3:4,8:12)]-para[s,c(3:4,8:12)])^2) <10^(-3) |
            (s==20)) break   #sqrt(10^(-5)/9)=0.001
      }
      
      remove(hosp_imp_mat)
    }#one iterative loop ends.
    
    #################################################################################
    #one last imputation with k=50 at convergence
    kt_final <- k
    
    idx_mis <- which(data_1$R0 == 0)
    hosp_imp_mat <- matrix(NA_integer_, nrow(data_1), kt_final)
    
    for (i in idx_mis) {
      
      beta <- if (data_1$R1[i] == 1) beta_01 else beta_00
      
      hosp_imp_mat[i, ] <- impute_hosp(
        row      = data_1[i, ],
        beta    = beta,
        k       = kt_final,
        fit_f11 = fit_f11,
        A_inv   = A_inv,
        M_mu    = M_mu,
        lambda  = lambda
      )
    }
    colnames(hosp_imp_mat) <- paste0("hosp_imp_", 1:kt_final)
    
    
    #merge back
    colnames(hosp_imp_mat) <- paste0("hosp_imp_", 1:kt_final)
    
    baseline_vars <- c(
      "county", "county_id",
      "age", "sex", "race", "race2", "age_f", "sex_f", "race_imp_f",
      "hosp", "lat_s", "long_s", "hosp_s", "lat_ss", "long_ss",
      "race_imp", "R0", "R1", "phi_hat"
    )
    
    mi_final <- cbind(
      data_1[, baseline_vars, drop = FALSE],
      hosp_imp_mat
    )
    
    #summary
    coeff_final <- data.frame(sample=1:kt_final, 
                        mu=NA, sd=NA,
                        intercept=NA, long_s=NA, lat_s=NA, age2=NA, age3=NA, age4=NA, sex=NA,race_imp=NA,
                        diff=NA, diff2=NA, hosp_r03=NA, hosp_r13=NA)
    phi_list <- vector("list", kt_final)
    
    mi_final$hosp_r <- NA
    for (kk in 1:kt_final){
      imp_col <- paste0("hosp_imp_", kk)
      mi_final$hosp_r <- ifelse(
        mi_final$R0 == 0,
        mi_final[[imp_col]],
        mi_final$hosp
      )
      mi_final$hosp_r <- as.numeric(as.character(mi_final$hosp_r))
      
      coeff_final$mu[kk] <- mean(mi_final$hosp_r)
      coeff_final$sd[kk] <- sd(mi_final$hosp_r)
      
      #outcome model
      fit_phi <- fit_carbayes_binomial(
        data = mi_final,
        formula = hosp_r ~ long_s+lat_s+factor(age)+factor(sex)+factor(race_imp),
        # formula = hosp_r ~ long_s+lat_s+age_f+sex_f+race_imp_f,
        county_var = "county_id",
        W = W,
        burnin = 500,
        n.sample = 1500,
        thin = 5,
        rho = NULL,
        verbose = FALSE
      )
      coeff_final[kk, 4:11] <- fit_phi$beta

      #missing% of hosp in true hosp=1 vs. true hosp=0
      prop <- mi_final %>% dplyr::count(hosp_r,R0)
      prop <- group_by(prop,hosp_r) %>% mutate(percent = n/sum(n))
      coeff_final$diff[kk] <- prop$percent[3] - prop$percent[1] #missing% of hosp in true hosp=1 vs. true hosp=0; positive means hosp=0的人越不容易missing（due to e.g., hosp=1 can cause more burden）
      
      phi_list[[kk]] <- data.frame(
        county_id = 1:nrow(W),
        phi_hat = fit_phi$phi
      )

      prop <- mi_final %>% dplyr::count(race_imp,R1)
      prop <- group_by(prop,race_imp) %>% mutate(percent = n/sum(n))
      coeff_final$diff2[kk] <- prop$percent[3] - prop$percent[1] #missing% of race in true race=1 vs. true race=0; negative means race=0的 (non-white race) 人更容易missing
      
      coeff_final$hosp_r03[kk] <- glm(R0 ~long_s+lat_s+factor(hosp_r),family=binomial(link='logit'), data=mi_final)$coefficients[4]
      coeff_final$hosp_r13[kk] <-  glm(R1 ~long_s+lat_s+factor(hosp_r),family=binomial(link='logit'), data=mi_final)$coefficient[4]
      
    }
    # apply(coeff_final,2,mean)
    
    
    #save for (b,t) 
    coefff[[b]][[t]] <- coeff_final
    paraa[[b]][[t]] <- para
    miiiii[[b]][[t]] <- mi_final
    
    
    # 把之前的temporaty data都remove掉
    remove(Hmat)
    remove(H_hat)
    remove(ls)
    remove(mi)
    remove(prop)
    # remove(pseudo)
    remove(tem00)
    remove(tem01)
    remove(tem11)
    remove(coeff)
    remove(data_1)
    
  } #done for one bootstrapped data (for 10 imputed sets of race, each also has a long iteration sequence)
  
  
  
}
end.time <- Sys.time()
time.taken <- end.time - start.time
time.taken




