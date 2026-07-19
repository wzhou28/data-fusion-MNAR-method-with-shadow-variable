library(ks)
library(expm)
library(dplyr)
library(tidyr)
library(mgcv)
library(calculus)
library(cubature)
library(optiSolve)
library(stringi)
library(densratio)
library(weights)
library(matrixStats)
library(mice)
library(doParallel)


n <- 800
# n <- 1600
# n <- 200
prop <- 0.6

# J <- 3
J <- 5 #number of polynomial basis functions
B <- 50
# B <- 100
k <- 50 #number of imputations
k_int <- 1000 #number of imputed Y for extension 2 when computing expectation
delta0 <- 2
step <- 0.1 #for grid

data1 <- list()
data2 <- list()
data3 <- list()
mii <- list()
coefff <- list()
U_listf <- list()

# saveRDS(data1, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data1_scenario 1 - separate cosine (n=200).csv")
# saveRDS(data2, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data2_scenario 1 - separate cosine (n=200).csv")
# saveRDS(data3, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data3_scenario 1 - separate cosine (n=200).csv")
# saveRDS(mii, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/mii_scenario 1 - separate cosine (n=200).csv")
# saveRDS(coefff, file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/coefff_scenario 1 - separate cosine (n=200).csv")
# 
# 
# data1 <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data1_scenario 2 (new) - separate cosine (n=1600).csv")
# data2 <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data2_scenario 2 (new)- separate cosine (n=1600).csv")
# data3 <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/data3_scenario 2 (new)- separate cosine (n=1600).csv")
# mii <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/mii_scenario 2 (new)- separate cosine (n=1600).csv")
# coefff <- readRDS(file="/Users/riceball/Desktop/PhD/Paper/Paper 2 - Joint inference with MNAR via tilting model/coefff_scenario 2 (new)- separate cosine (n=1600).csv")

###############################################################################################################
set.seed(1234)

time.start <- Sys.time()
for (t in 1:1000){ #generate 2000 samples 
  if ((t <100 & t %% 5 ==0) | t %% 50 ==0) {print(paste("sample", t, "is being processed"))}
  
  test <- data.frame(ID=1:n, cluster=NA, Y_r=NA, X1=NA, X2=NA, Y=NA, R0=NA, X1_r=NA, R1=NA,
                     kde0=NA, kde1=NA, kde11=NA, kde111=NA, 
                     Y_s=NA, X2_s=NA)
  test$cluster <- rbinom(n,1,prop) #no need to specify a population shift model
  
  for (i in 1:n){
    if (test$cluster[i] == 1) { #Obs: MNAR
      #X0: X1+X2 
      test$X2[i] <- rbinom(1,1,0.5) #fully observed
      test$X1[i] <- rnorm(1, mean=2.5 - 1*test$X2[i], sd=1.5) #shadow var
      #Y
      if (test$X1[i]> 2.5 & test$X2[i] ==0) { #more missing：小X2，大X1，
        intercept <-  0.5
        beta_x1 <- 1
      } else {  #less missing
        intercept <- 2.5
        beta_x1 <- 1
      } #high miss
      test$Y[i] <- rnorm(1, mean=intercept + beta_x1*test$X1[i] - 1*test$X2[i], sd=0.1)
      
      #Y missing (R0)
      #original assumption: X1 ⊥ R0 | X2, Y, S=0 
      eta <- -4 + 1*(test$Y[i]-0) + 1.5*test$X2[i] #high miss
      # eta <- -3.5 + 1.5*(test$Y[i]-0) - 1.2*test$X2[i] #low miss
      
      p1 <- plogis(eta)
      test$R0[i] <-  rbinom(1, 1, p1)
      if (test$R0[i] == 1) {test$Y_r[i] <- test$Y[i]}
      
      #X1 missing (R1)
      #satisfy extra assumption: X1 ⊥ R1 | X2, Y, R0, S=0 
      test$R1[i] <- rbinom(1,1, 1/(1+exp(-(3.5 + 0.5*test$Y[i] - 1.5*test$X2[i] - 4.5*test$R0[i]))))  #high miss
      # test$R1[i] <- rbinom(1,1, 1/(1+exp(-(5 - 0.5*test$Y[i] + 0.5*test$X2[i] - 2.5*test$R0[i])))) #low miss
      
      if (test$R1[i] == 1) {test$X1_r[i] <- test$X1[i]} 
      
    }else if (test$cluster[i] == 0) { #RCT: MAR
      #X0: X1+X2 
      test$X2[i] <- rbinom(1,1,0.8) #fully observed
      test$X1[i] <- rnorm(1, mean=2.5  - 1*test$X2[i], sd=1) #shadow var
      #Y
      test$Y[i] <- rnorm(1, mean=0.5 + 1*test$X1[i]-1*test$X2[i],sd=0.1)
      
      #Y missing
      test$R0[i] <- rbinom(1,1, 1/(1+exp(-(4.5 - 0*test$Y[i] + 1.2*test$X2[i])))) 
      if (test$R0[i] == 1) {test$Y_r[i] <- test$Y[i]}
      
      #X1 missing: no longer 
      test$R1[i] <- rbinom(1,1, 1/(1+exp(-(1 - 0*test$Y[i] + 1.5*test$X2[i])))) 
      if (test$R1[i] == 1) {test$X1_r[i] <- test$X1[i]}
      
    }
  }
  test_0 <- subset(test, cluster==0)
  test_1 <- subset(test, cluster==1)
  # test_1 %>% dplyr::count(R0,R1)
  # test_0 %>% dplyr::count(R0,R1)
  # plot(density(subset(test_1, R0==1)$X1),type="l", col="green", xlim=c(-5,20), ylim=c(0,0.8), main='') #X1
  # par(new=TRUE)
  # plot(density(subset(test_1, R0==1)$Y),type="l", col="red", xlim=c(-5,20), ylim=c(0,0.8), main='') #Y
  
  
  #####################################################################################################
  # 
  test_11 <- test_1
  
  pseudo <- compute_pseudo_log_matched_v5(
    test_1, step, k_int, n,
    cp = 2.5,
    adjust_1d = 0.9,
    n_sim_P2 = 20000,            
    min_n_bw = 10,
    bw_floor = 0.05
  )
  
  #impute X1 in R=(0,0) and R=(1,0)
  #here we simply replace X1 by X1_imputed, although more rigorous method such as MI for X1, followed by MI for Y (so that a cartisian product is possible)
  H11 <- Hscv(subset(test_1, R0==1 & R1==1)[,c(4,5,6)])  #for kde of f(X1,X2,Y,R=(1,1),S=0)
  for (i in 1: length(test_11$ID)){
    #imputation for X1 in R=(1,0)
    if (test_11$R0[i]==1 & test_11$R1[i]==0) {
      list <- data.frame(ID=1:length(seq(floor(min(test_1$X1)),ceiling(max(test_1$X1)),by=0.01)),
                         X1=seq(floor(min(test_1$X1)),ceiling(max(test_1$X1)),by=0.01)) #grid for X1
      #impute method 1: based on f(X1|X2,Y, R=(1,0)) or f(X1|X2,Y, R=(1,1)) by assump c, not related to above long derivation
      #non-parametric of f(X1|X2,Y, R=(1,1)) -if assump c is volated, this approach will be baised
      # summary(glm(R1 ~Y+X2+R0+X1,family=binomial(link='logit'),data=test_1))
      list$X2 <- test_11$X2[i]
      list$Y <- test_11$Y[i]
      kde1 <- kde(subset(test_1, R0==1 & R1==1)[,c(4,5,6)], H11, eval.points = list[,c(2,3,4)])$estimate #f(X1=x1,X2,Y|R0=1,R1=1)
      # kde1 <- kde(subset(test_1, R0==1 & R1==0)[,c(4,5,6)], H10, eval.points = list[,c(2,3,4)])$estimate #f(X1=x1,X2,Y|R0=1,R1=0)
      list$density <- kde1
      list$density <- ifelse(list$density>=0, list$density,0)
      #random single impute
      test_11$X1[i] <- sample(list$X1, 1, replace=TRUE, list$density)
      
    }
    if (test_11$R0[i]==0 & test_11$R1[i]==0){
      # list <- data.frame(ID=1:length(seq(floor(min(test_1$X1)),ceiling(max(test_1$X1)),by=0.1)),
      #                    X1=seq(floor(min(test_1$X1)),ceiling(max(test_1$X1)),by=0.1)) #grid for X1
      # #imputation for X1 in R=(0,0) (based on above long derivation for LHS)
      if (test_11$X2[i] ==0) test_11$X1[i] <- sample(subset(pseudo, x2==0)$x1, 1, replace=TRUE, subset(pseudo, x2==0)$LHS) 
      if (test_11$X2[i] ==1) test_11$X1[i] <- sample(subset(pseudo, x2==1)$x1, 1, replace=TRUE, subset(pseudo, x2==1)$LHS) 
      # oracle estimator
      # if (test_11$X2[i] == 0) {
      #   test_11$X1[i] <- or0$rX1(1)
      # } else { # X2==1
      #   test_11$X1[i] <- or1$rX1(1)
      # }
      if (nrow(subset(test_1,R0==0 & R1==0)) <20) test_11$X1[i] <- test_1$X1[i]
    }
  }
  # summary(subset(test_1, R0==0 & R1==0)$X1)
  # summary(subset(test_11, R0==0 & R1==0)$X1)
  # summary(subset(test_1, R0==1 & R1==0)$X1)
  # summary(subset(test_11, R0==1 & R1==0)$X1)
  
  # test_11 <- test_1
  #######################################################################################################
  ## ============================================================
  ## 1) Basic set-up
  ## ============================================================
  idx_11 <- with(test_11, R0 == 1 & R1 == 1)
  idx_01 <- with(test_11, R0 == 0 & R1 == 1)
  idx_00 <- with(test_11, R0 == 0 & R1 == 0)
  
  lambda <- matrix(
    c(1,1,
      2,1,
      3,1,
      4,2,
      5,2),
    ncol = 2, byrow = TRUE
  )
  
  
  ## ============================================================
  ## 2) Shared standardization objects (from R0=1)
  ##    (match your current practice: use R0==1 to standardize Y,X2)
  ## ============================================================
  # data_R0_1 <- subset(test_11, R0 == 1 & R1 ==1)  # includes (1,1)
  data_R0_1 <- subset(test_11, R0 == 1)  # includes (1,1) and (1,0) if X1 in (1,0) imputed
  # data_R0_1 <- subset(test_1, R0 == 1)  # includes (1,1) and (1,0) if X1 in (1,0) imputed
  
  M_mu  <- colMeans(data_R0_1[, c("Y","X2")], na.rm = TRUE)
  M_cov <- cov(data_R0_1[, c("Y","X2")], use = "complete.obs")
  A_inv <- solve(expm::sqrtm(M_cov))
  
  a11 <- A_inv[1,1]; a12 <- A_inv[1,2]
  a21 <- A_inv[2,1]; a22 <- A_inv[2,2]
  muY  <- M_mu[1];   muX2 <- M_mu[2]
  
  P_X2_is_1 <- mean(test_11$X2)
  P_X2_is_0 <- 1 - P_X2_is_1
  
  Y_min <- min(test_1$Y, na.rm = TRUE)
  Y_max <- max(test_1$Y, na.rm = TRUE)
  
  
  ## ============================================================
  ## 3) Build Lambda ONCE (shared across patterns)
  ##    Your "first derivative then product" binary-X2 integration.
  ## ============================================================
  build_Lambda_PSD <- function(J, lambda, delta0, A_inv, M_mu, Y_min, Y_max,
                               P_X2_is_0, P_X2_is_1) {
    
    # orders (only y-derivatives; exactly like your corrected PSD version)
    r <- 6
    order <- matrix(c(
      0,0,
      0,1,
      0,2,
      1,0,
      1,1,
      2,0
    ), nrow = r, byrow = TRUE)
    
    T1_expr <- paste0("(", A_inv[1,1], "*(y-", M_mu[1], ") + ", A_inv[1,2], "*(x2-", M_mu[2], "))")
    T2_expr <- paste0("(", A_inv[2,1], "*(y-", M_mu[1], ") + ", A_inv[2,2], "*(x2-", M_mu[2], "))")
    K_expr  <- paste0("exp(-1*(", T1_expr, "^2 + ", T2_expr, "^2))")
    weight_expr <- paste0("(1 + ", T1_expr, "^2 + ", T2_expr, "^2)^", delta0)
    
    h_j_expr_str <- function(j) {
      p1 <- lambda[j, 1]; p2 <- lambda[j, 2]
      term1 <- if (p1 > 0) paste0("(", T1_expr, ")^", p1) else "1"
      term2 <- if (p2 > 0) paste0("(", T2_expr, ")^", p2) else "1"
      paste0(term1, "*", term2, "*", K_expr)
    }
    
    # binary-x2 integral helper
    calculate_I_g_BINARY <- function(g_expr_str) {
      
      expr_0 <- gsub("x2", "(0)", g_expr_str, fixed = TRUE)
      f0 <- function(y) eval(parse(text = expr_0))
      res0 <- adaptIntegrate(f0, lowerLimit = Y_min, upperLimit = Y_max)$integral
      
      expr_1 <- gsub("x2", "(1)", g_expr_str, fixed = TRUE)
      f1 <- function(y) eval(parse(text = expr_1))
      res1 <- adaptIntegrate(f1, lowerLimit = Y_min, upperLimit = Y_max)$integral
      
      res0 * P_X2_is_0 + res1 * P_X2_is_1
    }
    
    # precompute original h_j expressions
    h_exprs <- sapply(1:J, h_j_expr_str)
    
    Lambda <- matrix(0, J, J)
    
    for (i in 1:r) {
      o1 <- order[i, 1]  # only y-derivative order
      
      # precompute dh_j (or h_j if o1=0)
      dh_exprs <- character(J)
      for (j in 1:J) {
        if (o1 == 0) {
          dh_exprs[j] <- h_exprs[j]
        } else {
          dh_exprs[j] <- derivative(f = h_exprs[j], var = "y", order = o1)
        }
      }
      
      D <- matrix(NA, J, J)
      for (p in 1:J) {
        for (q in p:J) {
          g_pq_expr <- paste0("(", dh_exprs[p], ") * (", dh_exprs[q], ") * ", weight_expr)
          val <- calculate_I_g_BINARY(g_pq_expr)
          D[p,q] <- val
          D[q,p] <- val
        }
      }
      Lambda <- Lambda + D
    }
    
    Lambda
  }
  
  lamtha <- build_Lambda_PSD(J, lambda, delta0, A_inv, M_mu, Y_min, Y_max, P_X2_is_0, P_X2_is_1)
  
  ## ============================================================
  ## 4) Shared f1(Y|X) from R=(1,1) ONLY (your break/normal)
  ## ============================================================
  data_cc <- subset(test_11, idx_11)
  
  is_break_cc <- (data_cc$X2 == 0 & data_cc$X1 > 2.5)
  
  if (sum(is_break_cc) <= 10) {
    tempp <- data.frame(ID=1:2000, cluster=NA, Y_r=NA, X1=NA, X2=NA, Y=NA, R0=NA, X1_r=NA, R1=NA)
    for (m in 1:2000){
      tempp$X2[m] <- rbinom(1,1,0.5) #fully observed
      # tempp$X1[m] <- rnorm(1, mean=2.5 - 1*tempp$X2[m], sd=1) #shadow var
      tempp$X1[m] <- rnorm(1, mean=2.5 - 1*tempp$X2[m], sd=1.5) #shadow var
      #Y
      if (tempp$X1[m]> 2.5 & tempp$X2[m] ==0) { #more missing：小X2，大X1，
        intercept <-  0.5 -1
        beta_x1 <- 1
      } else {  #less missing
        intercept <- 2.5 -1
        beta_x1 <- 1
      } #high miss
      tempp$Y[m] <- rnorm(1, mean=intercept + beta_x1*tempp$X1[m] - 1.0*tempp$X2[m], sd=0.1)
      
      eta <- 4.5 - 1.5*(tempp$Y[m]-0) + 1.2*tempp$X2[m]   #high miss
      # eta <- 5 - 1.6*(tempp$Y[m]-0) + 1.2*tempp$X2[m]   #new high miss
      # eta <- -3.5 + 1.5*(tempp$Y[m]-0) - 1.2*tempp$X2[m]  #low miss
      p1 <- plogis(eta)
      tempp$R0[m] <-  rbinom(1, 1, p1)
      if (tempp$R0[m] == 1) {tempp$Y_r[m] <- tempp$Y[m]}
      
      tempp$R1[m] <- rbinom(1,1, 1/(1+exp(-(2.5 - 1*tempp$Y[m] - 0.5*tempp$X2[m] + 1.5*tempp$R0[m])))) #high miss
      # tempp$R1[m] <- rbinom(1,1, 1/(1+exp(-(5 + 0.2*tempp$Y[m] - 3*tempp$X2[m] - 4.5*tempp$R0[m])))) #new high miss
      # tempp$R1[m] <- rbinom(1,1, 1/(1+exp(-(5 - 0.5*tempp$Y[m] + 0.5*tempp$X2[m] - 2.5*tempp$R0[m])))) #low miss
      if (tempp$R1[m] == 1) {tempp$X1_r[m] <- tempp$X1[m]}
    }
    data_ccc <- subset(tempp, R0 == 1 & R1 == 1)
    is_break_ccc <- (data_ccc$X2 == 0 & data_ccc$X1 > 2.5)
    mod_g1 <- lm(Y ~ X1, data = data_ccc[is_break_ccc, ])
    sigma_g1 <- sigma(mod_g1)
  } else {
    mod_g1 <- lm(Y ~ X1, data = data_cc[is_break_cc, ])
    sigma_g1 <- sigma(mod_g1)
  }
  
  mod_g2 <- lm(Y ~ X1 + X2, data = data_cc[!is_break_cc, ])
  sigma_g2 <- sigma(mod_g2)
  
  predict_mu_sd_f1 <- function(x1, x2) {
    if (x2 == 0 & x1 > 2.5) {
      list(mu = as.numeric(predict(mod_g1, newdata = data.frame(X1 = x1))),
           sd = sigma_g1)
    } else {
      list(mu = as.numeric(predict(mod_g2, newdata = data.frame(X1 = x1, X2 = x2))),
           sd = sigma_g2)
    }
  }
  
  ## ============================================================
  ## 5) Constrained cosine solver for ONE R0=0 subgroup
  ##    - data_R0 : subgroup (either R=(0,1) or R=(0,0))
  ##    - Uses R0==1 for GAM training and weights (as your current code)
  ## ============================================================
  # full R0=0 block (optional, for later usage)
  data_R0_all <- subset(test_11, R0 == 0)
  
  # --- precompute once: joint inference kde11 object (R=(1,1) anchor) ---
  kde11_obj <- estimate_kde11_joint_11(
    test_11 = test_11,
    test_0  = test_0,
    n       = n
  )
  
  ## ---- PRE-FIT GAMs ONCE (R=(1,1)) ----
  # fit_gam_basis <- function(test_11, J, lambda, A_inv, M_mu) {
  #   
  #   dat_fit <- subset(test_11, R0 == 1 & R1 == 1)
  #   
  #   # standardize Y,X2
  #   M_std_fit <- t(A_inv %*% t(
  #     as.matrix(dat_fit[, c("Y","X2")] -
  #                 matrix(M_mu, nrow(dat_fit), 2, byrow = TRUE))
  #   ))
  #   Y_s_fit  <- M_std_fit[,1]
  #   X2_s_fit <- M_std_fit[,2]
  #   rho_fit  <- exp(-(Y_s_fit^2 + X2_s_fit^2))
  #   
  #   Hfit <- matrix(NA, nrow(dat_fit), J)
  #   for (j in 1:J) {
  #     Hfit[,j] <- rho_fit *
  #       (Y_s_fit^lambda[j,1]) *
  #       (X2_s_fit^lambda[j,2])
  #   }
  #   colnames(Hfit) <- paste0("h",1:J)
  #   dat_fit2 <- cbind(dat_fit, Hfit)
  #   
  #   gam_list <- vector("list", J)
  #   for (j in 1:J) {
  #     hname <- paste0("h", j)
  #     form  <- as.formula(paste0(hname, " ~ s(X1, X2, k=40)"))
  #     # form  <- as.formula(paste0(hname, " ~ s(X1)+X2"))
  #     gam_list[[j]] <- gam(form, data = dat_fit2,
  #                          method = "REML", family = scat)
  #   }
  #   
  #   gam_list
  # }
  
  #main function
  estimate_cosine_constrained <- function(
    test_11, data_LHS,
    J, lambda, lamtha, B, n,
    A_inv, M_mu,
    kde11_obj,
    # gam_list
    lm_list
  ) {
    
    ## sanity: data_LHS must be one pattern with R0=0 and fixed R1
    stopifnot(all(data_LHS$R0 == 0))
    r_val <- unique(data_LHS$R1)
    stopifnot(length(r_val) == 1)
    
    ## ---- 5.1 kde11: f(X1,X2,R=(1,1),S=0) that are evaluated at data_LHS points
    #nonparametric without joint inference
    # data_R0_1 <- subset(test_11, R0 == 1 & R1==1)
    # 
    # bw1 <- Hscv(data_R0_1[, c("X1","X2")])
    # kde1_eval <- kde(data_R0_1[, c("X1","X2")], bw1,
    #                  eval.points = data_LHS[, c("X1","X2")])$estimate
    # pr0r <- mean(with(test_11, R0 == 1 & R1 == 1))  # P(R=(1,1)|S=0)
    # pS0  <- nrow(test_11) / n                           # P(S=0) (your sim convention)
    # kde11 <- kde1_eval * pr0r * pS0
    #nonparametric with joint inference
    kde11 <- kde11_obj$kde11_fun(data_LHS[, c("X1","X2")])
    # parametric
    # p_x2_1 <- mean(subset(test_11,R0==1 & R1==1)$X2 == 1)
    # p_x2_0 <- 1 - p_x2_1
    # mod_x1 <- lm(X1 ~ X2, data = subset(test_11,R0==1 & R1==1))
    # sigma_x1 <- max(sigma(mod_x1), 1e-6)
    # mu_x1 <- as.numeric(predict(mod_x1, newdata = data_LHS))
    # dens_x1 <- dnorm(data_LHS$X1, mean = mu_x1,sd   = sigma_x1)
    # dens_x2 <- ifelse(data_LHS$X2 == 1, p_x2_1, p_x2_0)
    # kde0_cond <- dens_x1 * dens_x2
    # 
    # pr0r <- mean(with(test_11, R0 == 1 & R1 == 1))  # P(R=(1,1)|S=0)
    # pS0  <- nrow(test_11) / n                           # P(S=0) (your sim convention)
    # 
    # kde11 <- kde0_cond * pr0r * pS0
    
    # ## ---- 5.2 build h_j on R=(1,1) rows (only need for GAM fitting)
    # dat_fit <- subset(test_11, R0 == 1 & R1 == 1)
    # 
    # # standardize (Y,X2) using provided A_inv and M_mu
    # M_std_fit <- t(A_inv %*% t(
    #   as.matrix(dat_fit[, c("Y","X2")] - matrix(M_mu, nrow(dat_fit), 2, byrow = TRUE))
    # ))
    # Y_s_fit  <- M_std_fit[, 1]
    # X2_s_fit <- M_std_fit[, 2]
    # rho_fit  <- exp(-(Y_s_fit^2 + X2_s_fit^2))
    # 
    # Hfit <- matrix(NA, nrow = nrow(dat_fit), ncol = J)
    # for (j in 1:J) {
    #   Hfit[, j] <- rho_fit * (Y_s_fit^lambda[j, 1]) * (X2_s_fit^lambda[j, 2])
    # }
    # colnames(Hfit) <- paste0("h", 1:J)
    # dat_fit2 <- cbind(dat_fit, Hfit)
    # 
    # ## ---- 5.3 predict H_hat on data_LHS via GAM: h_j ~ s(X1,X2)
    # H_hat <- matrix(NA, nrow = nrow(data_LHS), ncol = J)
    # for (j in 1:J) {
    #   hname <- paste0("h", j)
    #   form  <- as.formula(paste0(hname, " ~ s(X1, X2, k=40)"))
    #   mod_j <- gam(form, data = dat_fit2, method = "REML", family = scat)
    #   H_hat[, j] <- predict(mod_j, newdata = data_LHS[, c("X1","X2")])
    #   rm(mod_j)
    # }
    # colnames(H_hat) <- paste0("H", 1:J)
    #5.2 + 5.3 now combined
    #nonparamtric
    # H_hat <- matrix(NA, nrow(data_LHS), J)
    # for (j in 1:J) {
    #   H_hat[,j] <- predict(
    #     gam_list[[j]],
    #     newdata = data_LHS[, c("X1","X2")]
    #   )
    # }
    #parametric
    H_hat <- matrix(NA, nrow(data_LHS), J)
    for (j in 1:J) {
      H_hat[,j] <- predict(lm_list[[j]], newdata = data_LHS[, c("X1","X2")])
    }
    #oracle H：
    # H_hat <- matrix(NA, nrow(data_LHS), J)
    # H_hat <- oracle_Hhat_on_data(
    #   df_x   = data_LHS[, c("X1", "X2")],
    #   lambda = lambda,
    #   A_inv  = A_inv,
    #   M_mu   = M_mu,
    #   cp     = 2.5,
    #   sd_y   = 0.1,
    #   K      = 5,
    #   grid_n = 4001
    # )
    
    ## ---- 5.4 T_j = H_hat * f(X1,X2,R=(1,1),S=0)
    Tmat <- H_hat * kde11
    colnames(Tmat) <- paste0("T", 1:J)
    
    ## ---- 5.5 LHS: f(X1,X2,R=(0,r),S=0)
    #nonparametric:
    # KDE gives conditional f(X|R=(0,r),S=0), then multiply back the mass
    # bw0 <- Hscv(data_LHS[, c("X1","X2")])
    # kde0_cond <- kde(
    #   data_LHS[, c("X1","X2")],
    #   bw0,
    #   # bw1_s,
    #   eval.points = data_LHS[, c("X1","X2")]
    # )$estimate
    # pr0r <- mean(with(test_11, R0 == 0 & R1 == r_val))  # P(R=(0,r)|S=0)
    # pS0  <- nrow(test_11) / n                           # P(S=0) (your sim convention)
    # 
    # kde0_joint <- kde0_cond * pr0r * pS0
    #parametric:
    p_x2_1 <- mean(data_LHS$X2 == 1)
    p_x2_0 <- 1 - p_x2_1
    mod_x1 <- lm(X1 ~ X2, data = data_LHS)
    sigma_x1 <- max(sigma(mod_x1), 1e-6)
    if (is.na(sigma_x1)==TRUE) sigma_x1 <- 1
    mu_x1 <- as.numeric(predict(mod_x1, newdata = data_LHS))
    dens_x1 <- dnorm(data_LHS$X1, mean = mu_x1,sd   = sigma_x1)
    dens_x2 <- ifelse(data_LHS$X2 == 1, p_x2_1, p_x2_0)
    kde0_cond <- dens_x1 * dens_x2
    
    pr0r <- mean(with(test_11, R0 == 0 & R1 == r_val))  # P(R=(0,r)|S=0)
    pS0  <- nrow(test_11) / n                           # P(S=0) (your sim convention)
    
    kde0_joint <- kde0_cond * pr0r * pS0
    # kde0_joint <- kde0_joint/sum(kde0_joint)* pr0r * pS0
    
    ## ---- 5.6 weights measure kde_w: use anchor R=(1,1) density at LHS points
    # IMPORTANT: weights are a measure for WLS/QP; use the SAME bandwidth as joint inference
    # bw1 <- kde11_obj$bw1_s
    # data_CC11 <- subset(test_11, R0 == 1 & R1 == 1)
    # 
    # kde_w <- kde(
    #   data_CC11[, c("X1","X2")],
    #   bw1,
    #   eval.points = data_LHS[, c("X1","X2")]
    # )$estimate
    # kde_w <- ifelse(kde_w > 0, kde_w, 1e-6)
    #derive weight
    data_R0_1 <- subset(test_11, R0 == 1)
    bw_w <- Hscv(data_R0_1[, c("X1","X2")])
    kde_w <- kde(data_R0_1[, c("X1","X2")],
                 bw_w,
                 eval.points = data_LHS[, c("X1","X2")]
    )$estimate
    kde_w <- ifelse(kde_w > 0, kde_w, 0.0001)
    #constant weight
    # n_LHS <- nrow(data_LHS)
    # kde_w <- rep(1, n_LHS)
    
    ## ---- 5.7 Solve constrained QP (WLS objective)
    X_mat <- as.matrix(Tmat)
    Y_vec <- as.matrix(kde0_joint)
    Wmat  <- diag(as.numeric(kde_w))
    
    Q_w <- t(X_mat) %*% Wmat %*% X_mat
    a_w <- -2 * t(X_mat) %*% Wmat %*% Y_vec
    d_w <- t(Y_vec) %*% Wmat %*% Y_vec
    
    f  <- quadfun(Q = Q_w, a = a_w, d = d_w, id = colnames(X_mat))
    qc <- quadcon(Q = lamtha, dir = "<=", val = B, id = colnames(X_mat), use = TRUE)
    
    mycop <- cop(f = f, qc = qc)
    # mycop <- cop(f = f)
    res   <- solvecop(mycop)
    beta_hat <- as.numeric(res$x)
    
    
    list(
      beta = beta_hat,
      r = r_val,
      kde_w = kde_w,
      kde0_joint = kde0_joint
    )
  }
  
  ## ============================================================
  ## 6) Estimate two constrained cosines
  ## ============================================================
  # gam_list <- fit_gam_basis(
  #   test_11 = test_11,
  #   J = J,
  #   lambda = lambda,
  #   A_inv = A_inv,
  #   M_mu = M_mu
  # )
  lm_list <- fit_param_basis_lm(
    test_11 = test_11,
    J = J,
    lambda = lambda,
    A_inv = A_inv,
    M_mu = M_mu
  )
  
  cat("Estimating cosine for R=(0,1) ...\n")
  out_01 <- estimate_cosine_constrained(
    test_11 = test_11,
    data_LHS = subset(test_11, idx_01),
    J = J, lambda = lambda, lamtha = lamtha, B = B, n = n,
    A_inv = A_inv, M_mu = M_mu,
    kde11_obj = kde11_obj, 
    # gam_list = gam_list
    lm_list = lm_list
  )
  beta_01 <- out_01$beta
  
  cat("Estimating cosine for R=(0,0) ...\n")
  if (nrow(subset(test_1,R0==0 & R1==0)) >20){
    out_00 <- estimate_cosine_constrained(
      test_11 = test_11,
      data_LHS = subset(test_11, idx_00),
      J = J, lambda = lambda, lamtha = lamtha, B = B, n = n,
      A_inv = A_inv, M_mu = M_mu,
      kde11_obj = kde11_obj, 
      # gam_list = gam_list
      lm_list = lm_list
    )
    beta_00 <- out_00$beta
  }else {
    beta_00 <- beta_01
  }
  
  ## ============================================================
  ## 7) Impute Y twice (pattern-specific cosine, shared f1)
  ## ============================================================
  y_grid <- seq(floor(min(test_1$Y, na.rm=TRUE)),
                ceiling(max(test_1$Y, na.rm=TRUE)), by = 0.01)
  
  test_misY <- subset(test_11, R0 == 0, select = c(ID, Y, X1, X2, R0, R1))
  Y_imp_mat <- matrix(NA, nrow(test_misY), k)
  flag <- integer(nrow(test_misY))
  
  for (i in 1:nrow(test_misY)) {
    
    x1 <- test_misY$X1[i]
    x2 <- test_misY$X2[i]
    
    # standardized grid (Y_s, X2_s) for given x2
    Y_s_vec  <- a11 * (y_grid - muY) + a12 * (x2 - muX2)
    X2_s_vec <- a21 * (y_grid - muY) + a22 * (x2 - muX2)
    rho_vec  <- exp(-(Y_s_vec^2 + X2_s_vec^2))
    
    # basis on grid
    H_y <- matrix(NA, length(y_grid), J)
    for (j in 1:J) {
      H_y[, j] <- rho_vec * (Y_s_vec^lambda[j,1]) * (X2_s_vec^lambda[j,2])
    }
    
    # choose pattern beta
    beta <- if (test_misY$R1[i] == 1) beta_01 else beta_00
    cos_y <- drop(H_y %*% beta)
    cos_y[cos_y < 0] <- 0
    #true cosine
    # eta <- 3.5 - 1.5*(y_grid-0) + 1.2*x2
    # eta <- -4 + 1*(y_grid-0) + 1.5*x2
    # p1 <- plogis(eta)
    # cos_y <- (1 - p1) / p1
    # cos_y[cos_y < 0] <- 0
    
    # shared f1 from R=(1,1)  (your helper)
    ms <- predict_mu_sd_f1(x1, x2)
    f1_y <- dnorm(y_grid, mean = ms$mu, sd = ms$sd)
    
    w <- f1_y * cos_y
    w[w < 0] <- 0
    
    if (sum(w) == 0) {
      Y_imp_mat[i, ] <- ms$mu
      flag[i] <- 1
    } else {
      w <- w / sum(w)
      Y_imp_mat[i, ] <- sample(y_grid, size = k, replace = TRUE, prob = w)
      flag[i] <- 0
    }
    
    if (nrow(subset(test_1,R0==0 & R1==0)) <20 & test_misY$R0[i] ==0 & test_misY$R1[i] ==0) {
      Y_imp_mat[i, ] <- rep(test_misY$Y[i],k)
    }
  }
  
  test_misY$flag <- flag
  colnames(Y_imp_mat) <- paste0("V", 1:k)
  test_misY <- cbind(test_misY, Y_imp_mat)
  
  ## ============================================================
  ## 8) Merge back & MI inference (your loop style)
  ## ============================================================
  mi <- merge(
    subset(test_11, select = c(ID, cluster, Y_r, Y, X1, X2, R0, R1)),
    subset(test_misY, select = c(ID, V1:V50)),
    by = "ID", all.x = TRUE
  )
  
  U_list <- vector("list", k) 
  coeff <- data.frame(data = 1:k, 
                      b0 = NA, b1 = NA, b2 = NA,
                      mu = NA,
                      sd = NA)
  
  for (kk in 1:k) {
    mi$Y_r <- ifelse(mi$R0 == 0, mi[[paste0("V", kk)]], mi$Y_r)
    
    fit <- glm(Y_r ~ X1 + X2, data = mi)
    cc <- coef(fit)
    coeff[kk, c("b0","b1","b2")] <- as.numeric(cc)
    
    U_list[[kk]] <- vcov(fit)   # ★ 关键
    # U_list[[kk]] <- sandwich::vcovHC(fit, type="HC0")
    
    coeff$mu[kk] <- mean(mi$Y_r)
    coeff$sd[kk] <- sd(mi$Y_r)
  }
  
  
  data1[[t]] <- test_1
  data2[[t]] <- test_0
  data3[[t]] <- test_11
  
  mii[[t]] <- mi
  coefff[[t]] <- coeff
  U_listf[[t]] <- U_list
  
  
}
time.stop<- Sys.time()
time.stop-time.start



