# run.R

run <- function() {
  # -- params ----
  outcome_num <- "state14_num"
  n_replicates <- 100
  k <- 4
  n_p2 <- 400
  prob_p2ods <- c(0.213, 0.133, 0.444, 1)
  prob_p2csods <- matrix(c(
    0.0385, 0.2000, 0.8333, 1,
    0.1304, 0.1111, 0.5000, 1,
    0.2143, 0.1282, 0.5000, 1,
    0.7613, 0.1220, 0.2632, 1
  ), nrow = 4, ncol = 4, byrow = TRUE)
  colnames(prob_p2csods) <- c(1:4)
  rownames(prob_p2csods) <- paste0("Q", c(1:4))
  formula <- as.formula(
    "state14_num ~ rcs(lIL6_1, parms = parms_list$lIL6_1) + rand_trt + 
     rcs(age10, parms = parms_list$age10) + dmg_sex + race_ethnicity + 
     rcs(sofa12, parms = parms_list$sofa12) + kidney + hf"
  )
  formula_exposure <- formula(
    "lIL6_1 ~
    rand_trt + rcs(age10, parms = parms_list$age10) + dmg_sex + race_ethnicity +
    rcs(sofa12, parms = parms_list$sofa12) + kidney + hf"
  )
  C <- 100
  M <- 100
  bs_df <- 2
  bs_degree <- 8
  se_calc_TF <- TRUE
  verbose_TF <- TRUE
  
  load("data/data_p1.RData")
  sofa_quartile <- quantile(data_p1$sofa, seq(0, 1, 0.25))
  data_p1$sofa_cat <- cut(data_p1$sofa, breaks = sofa_quartile, include.lowest = TRUE, labels = paste0("Q", 1:4))
  Z1_var <- "sofa_cat"
  
  # -- Phase 1 ----
  fit_p1 <- orm(formula, data_p1)
  coef_p1_ml <- -coef(fit_p1)
  vcov_p1_ml <- vcov(fit_p1, intercepts="all")
  
  B <- bs(data_p1$sofa12, df = bs_df, degree = bs_degree, intercept = TRUE)
  B_addhf <- matrix(0, nrow = nrow(B), ncol = ncol(B) * 2)
  hf_yes_idx <- data_p1$hf == "Yes"
  hf_no_idx <- data_p1$hf == "No"
  B_addhf[hf_yes_idx, 1:ncol(B)] <- B[hf_yes_idx, ]
  B_addhf[hf_no_idx, (ncol(B) + 1):(2 * ncol(B))] <- B[hf_no_idx, ]
  
  # -- SRS ----
  list_SRS <- list()
  for (seed in seq_len(n_replicates)) {
    set.seed(seed)
    ix <- which(rbinom(n = n_p1, size = 1, prob = n_p2/n_p1) == 1)
    data_p1$ipw_weights <- 1 / (n_p2 / n_p1)
    df_R1 <- data_p1[ix, ]
    df_R0 <- data_p1[-ix, ]
    ## -- ML ----
    fit_ml <- orm(formula, df_R1)
    coef_p2random_ml <- -coef(fit_ml)
    vcov_p2random_ml <- vcov(fit_ml, intercepts="all")
    list_SRS[["ML"]][[seed]] <- list(coef_p2random_ml, vcov_p2random_ml)
    ## -- MI ----
    df_R0 <- data_s$p2random$data_R0
    fit_mi <- mi_po(formula, formula_exposure, data_R1 = df_R1, data_R0 = df_R0,
                    n_candidates = C, n_impute = M, srs_TF = TRUE)
    coef_p2random_mi <- fit_mi$coef
    vcov_p2random_mi <- fit_mi$vcov
    list_SRS[["MI"]][[seed]] <- list(coef_p2random_mi, vcov_p2random_mi)
    ## -- SMLE ----
    B_R1 <- B_addhf[match(df_R1$ReferenceID, data_p1$ReferenceID), ]
    B_R0 <- B_addhf[match(df_R0$ReferenceID, data_p1$ReferenceID), ]
    
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "lIL6_1",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2random_smle <- fit_smle$coef
    vcov_p2random_smle <- fit_smle$vcov
    list_SRS[["SMLE"]][[seed]] <- list(coef_p2random_smle, vcov_p2random_smle)
  }
  
  # -- ODS ----
  list_ODS <- list()
  for (seed in seq_len(n_replicates)) {
    set.seed(seed)
    ix <- c()
    for (y in seq_len(k)) {
      ix_cands <- which(data_p1[[outcome_num]] == y)
      data_p1$ipw_weights[ix_cands] <- 1 / prob_p2ods[y]
      ix <- c(ix, ix_cands[rbinom(n = length(ix_cands), size = 1, prob = prob_p2ods[y]) == 1])
    }
    df_R1 <- data_p1[ix, ]
    df_R0 <- data_p1[-ix, ]
    ## -- ACML ----
    fit_acml <- acml_po(formula, data = df_R1, ac = TRUE, ods_pi = prob_p2ods)
    coef_p2ods_acml <- fit_acml$coef
    vcov_p2ods_acml <- fit_acml$vcov
    list_ODS[["ACML"]][[seed]] <- list(coef_p2ods_acml, vcov_p2ods_acml)
    ## -- MI ----
    fit_mi <- mi_po(formula, formula_exposure, data_R1 = df_R1, data_R0 = df_R0, ods_pi = prob_p2ods,
                    n_candidates = C, n_impute = M, srs_TF = FALSE)
    coef_p2ods_mi <- fit_mi$coef
    vcov_p2ods_mi <- fit_mi$vcov
    list_ODS[["MI"]][[seed]] <- list(coef_p2ods_mi, vcov_p2ods_mi)
    ## -- SMLE ----
    B_R1 <- B_addhf[match(df_R1$ReferenceID, data_p1$ReferenceID), ]
    B_R0 <- B_addhf[match(df_R0$ReferenceID, data_p1$ReferenceID), ]
    
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "lIL6_1",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2ods_smle <- fit_smle$coef
    vcov_p2ods_smle <- fit_smle$vcov
    list_ODS[["SMLE"]][[seed]] <- list(coef_p2ods_smle, vcov_p2ods_smle)
  }
  
  # -- CSODS ----
  list_CSODS <- list()
  for (seed in seq_len(n_replicates)) {
    set.seed(seed)
    ix <- c()
    for (y in seq_len(k)) {
      for (z in seq_len(nrow(prob_p2csods))) {
        ix_cands <- which(data_p1[[outcome_num]] == y & data_p1[[Z1_var]] == paste0("Q", z))
        data_p1$ipw_weights[ix_cands] <- 1 / prob_p2csods[paste0("Q", z), y]
        ix <- c(ix, ix_cands[rbinom(n = length(ix_cands), size = 1, prob = prob_p2csods[paste0("Q", z), y]) == 1])
      }
    }
    df_R1 <- data_p1[ix, ]
    df_R0 <- data_p1[-ix, ]
    ods_pi_mat <- t(sapply(df_R1[[Z1_var]], function(z) prob_p2csods[as.character(z), ]))
    ## -- ACML ----
    fit_acml <- acml_po(formula, data = df_R1, ac = TRUE, ods_pi = ods_pi_mat)
    coef_p2csods_acml <- fit_acml$coef
    vcov_p2csods_acml <- fit_acml$vcov
    list_CSODS[["ACML"]][[seed]] <- list(coef_p2csods_acml, vcov_p2csods_acml)
    ## -- MI ----
    fit_mi <- mi_po(formula, formula_exposure, data_R1 = df_R1, data_R0 = df_R0, ods_pi = ods_pi_mat,
                    n_candidates = C, n_impute = M, srs_TF = FALSE)
    coef_p2csods_mi <- fit_mi$coef
    vcov_p2csods_mi <- fit_mi$vcov
    list_CSODS[["MI"]][[seed]] <- list(coef_p2csods_mi, vcov_p2csods_mi)
    ## -- SMLE ----
    B_R1 <- B_addhf[match(df_R1$ReferenceID, data_p1$ReferenceID), ]
    B_R0 <- B_addhf[match(df_R0$ReferenceID, data_p1$ReferenceID), ]
    
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "lIL6_1",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2csods_smle <- fit_smle$coef
    vcov_p2csods_smle <- fit_smle$vcov
    list_CSODS[["SMLE"]][[seed]] <- list(coef_p2csods_smle, vcov_p2csods_smle)
  }
  
  # -- RDS ----
  formula <- as.formula(
    paste(outcome_num, "~ rcs(lIL6_1, parms = parms_list$lIL6_1) + rand_trt +",
          "rcs(age10, parms = parms_list$age10) + dmg_sex + race_ethnicity +",
          "rcs(sofa12, parms = parms_list$sofa12) + kidney + hf")
  )
  formula_psr <- reformulate(attr(terms(formula), "term.labels")[-1], response = "as.factor(state14_num)")
  cpm_logit <- MASS::polr(formula_psr, data = data_p1)
  prob_resid <- PResiduals::presid(cpm_logit)
  ord <- order(prob_resid, seq_along(prob_resid), decreasing = TRUE)
  ix <- c(ord[1:(n_p2/2)], rev(ord)[1:(n_p2/2)])
  df_R1 <- data_p1[ix, ]
  df_R0 <- data_p1[-ix, ]
  ## -- SMLE ----
  B_R1 <- B_addhf[match(df_R1$ReferenceID, data_p1$ReferenceID), ]
  B_R0 <- B_addhf[match(df_R0$ReferenceID, data_p1$ReferenceID), ]
  
  fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                      Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "lIL6_1",
                      se_calc = se_calc_TF, verbose = verbose_TF)
  coef_p2rds_smle <- fit_smle$coef
  vcov_p2rds_smle <- fit_smle$vcov
  
  list(p1 = list(coef_p1_ml, vcov_p1_ml), 
       SRS = list_SRS, ODS = list_ODS, CSODS = list_CSODS, RDS = list(coef_p2rds_smle, vcov_p2rds_smle))
}
