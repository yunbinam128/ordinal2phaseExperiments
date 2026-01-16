# run.R

# Load
library(ordinal2phase)
source("setup.R")
source("generate_data.R")

run <- function(seed, scenario = c("sce1", "sce2", "sce3")) {
  scenario <- match.arg(scenario)
  # -- params: list of parameters ----
  params <- get_params(scenario)
  data_s <- generate_data(seed, params)
  with(params, {
    # -- Phase 1 ----
    df_p1 <- data_s$p1
    fit_p1 <- orm(formula, df_p1)
    coef_p1_ml <- -coef(fit_p1)
    vcov_p1_ml <- vcov(fit_p1, intercepts="all")
    
    # -- Random ----
    ## -- ML ----
    df_R1 <- data_s$p2random$data_R1
    fit_ml <- orm(formula, df_R1)
    coef_p2random_ml <- -coef(fit_ml)
    vcov_p2random_ml <- vcov(fit_ml, intercepts="all")
    ## -- MI ----
    df_R0 <- data_s$p2random$data_R0
    fit_mi <- mi_po(formula, formula_exposure, data_R1 = df_R1, data_R0 = df_R0,
                    n_candidates = C, n_impute = M, srs_TF = TRUE)
    coef_p2random_mi <- fit_mi$coef
    vcov_p2random_mi <- fit_mi$vcov
    ## -- SMLE ----
    B <- bs(c(df_R1$Z1, df_R0$Z1), df = bs_df, degree = bs_degree, intercept = TRUE)
    B_R1 <- B[1:nrow(df_R1), ]
    B_R0 <- B[(nrow(df_R1) + 1):n_p1, ]
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "X",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2random_smle <- fit_smle$coef
    vcov_p2random_smle <- fit_smle$vcov
    
    # -- ODS ----
    ## -- ACML ----
    df_R1 <- data_s$p2ods$data_R1
    fit_acml <- suppressWarnings(  # Suppress warnings from non-increasing alpha params
      acml_po(formula, data = df_R1, ac = TRUE, ods_pi = prob_p2ods))
    coef_p2ods_acml <- fit_acml$coef
    vcov_p2ods_acml <- fit_acml$vcov
    ## -- MI ----
    df_R0 <- data_s$p2ods$data_R0
    fit_mi <- mi_po(formula, formula_exposure, data_R1 = df_R1, data_R0 = df_R0, ods_pi = prob_p2ods,
                    n_candidates = C, n_impute = M, srs_TF = FALSE)
    coef_p2ods_mi <- fit_mi$coef
    vcov_p2ods_mi <- fit_mi$vcov
    ## -- SMLE ----
    B <- bs(c(df_R1$Z1, df_R0$Z1), df = bs_df, degree = bs_degree, intercept = TRUE)
    B_R1 <- B[1:nrow(df_R1), ]
    B_R0 <- B[(nrow(df_R1) + 1):n_p1, ]
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "X",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2ods_smle <- fit_smle$coef
    vcov_p2ods_smle <- fit_smle$vcov
    
    # -- CSODS ----
    ## -- ACML ----
    df_R1 <- data_s$p2csods$data_R1
    ods_pi_mat <- data_s$p2csods$ods_pi_mat
    fit_acml <- suppressWarnings(  # Suppress warnings from non-increasing alpha params
      acml_po(formula, data = df_R1, ac = TRUE, ods_pi = ods_pi_mat))
    coef_p2csods_acml <- fit_acml$coef
    vcov_p2csods_acml <- fit_acml$vcov
    ## -- MI ----
    df_R0 <- data_s$p2csods$data_R0
    fit_mi <- mi_po(formula, formula_exposure, data_R1 = df_R1, data_R0 = df_R0, ods_pi = ods_pi_mat,
                    n_candidates = C, n_impute = M, srs_TF = FALSE)
    coef_p2csods_mi <- fit_mi$coef
    vcov_p2csods_mi <- fit_mi$vcov
    ## -- SMLE ----
    B <- bs(c(df_R1$Z1, df_R0$Z1), df = bs_df, degree = bs_degree, intercept = TRUE)
    B_R1 <- B[1:nrow(df_R1), ]
    B_R0 <- B[(nrow(df_R1) + 1):n_p1, ]
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "X",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2csods_smle <- fit_smle$coef
    vcov_p2csods_smle <- fit_smle$vcov
    
    # -- RDS ----
    ## -- SMLE ----
    df_R1 <- data_s$p2rds$data_R1
    df_R0 <- data_s$p2rds$data_R0
    B <- bs(c(df_R1$Z1, df_R0$Z1), df = bs_df, degree = bs_degree, intercept = TRUE)
    B_R1 <- B[1:nrow(df_R1), ]
    B_R0 <- B[(nrow(df_R1) + 1):n_p1, ]
    fit_smle <- smle_po(formula, data_R1 = df_R1, data_R0 = df_R0, 
                        Bspline_R1 = B_R1, Bspline_R0 = B_R0, Xterm = "X",
                        se_calc = se_calc_TF, verbose = verbose_TF)
    coef_p2rds_smle <- fit_smle$coef
    vcov_p2rds_smle <- fit_smle$vcov
    
    # -- Output: list of results ----
    list(
      coef_df = data.frame(rbind(
        coef_p1, coef_p2random_ml, coef_p2random_mi, coef_p2random_smle,
        coef_p2ods_acml, coef_p2ods_mi, coef_p2ods_smle,
        coef_p2csods_acml, coef_p2csods_mi, coef_p2csods_smle,
        coef_p2rds_smle
      )),
      vcov_list = list(
        vcov_p1, vcov_p2random_ml, vcov_p2random_mi, vcov_p2random_smle,
        vcov_p2ods_acml, vcov_p2ods_mi, vcov_p2ods_smle,
        vcov_p2csods_acml, vcov_p2csods_mi, vcov_p2csods_smle,
        vcov_p2rds_smle
      )
    )
  })
}
