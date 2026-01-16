# setup.R

get_params <- function(scenario = c("sce1", "sce2", "sce3")) {
  scenario <- match.arg(scenario)
  
  # -- Data generation parameters ----
  # Parameters same across scenarios
  common <- list(
    n_p1 = 1500,
    n_p2 = 400,
    r = 0.2,
    k = 4,
    m_ods = 20,
    m_csods = 5,
    prob_p2ods = c(210/1125, 20/150, 20/75, 150/150)
  )
  
  # Configuration parameters different in each scenario
  config <- list(
    sce1 = list(
      betas = c(0.5, -0.1, -0.1),
      alphas = c(1.159, 1.819, 2.294),
      prob_p2csods = rbind(
        Q1 = c(53/281, 5/37, 5/19, 1),
        Q2 = c(52/281, 5/38, 5/19, 1),
        Q3 = c(52/281, 5/37, 5/19, 1),
        Q4 = c(52/281, 5/37, 5/19, 1)
      )
    ),
    sce2 = list(
      betas = c(0.5, -1.5, -0.1),
      alphas = c(1.525, 2.363, 2.941),
      prob_p2csods = rbind(
        Q1 = c(8/358, 5/10, 1, 1),
        Q2 = c(16/325, 5/26, 5/10, 1),
        Q3 = c(38/274, 5/48, 5/21, 1),
        Q4 = c(151/169, 5/67, 5/40, 1)
      )
    ),
    sce3 = list(
      betas = c(0.5, -1.5, -1.5),
      alphas = c(1.841, 2.841, 3.525),
      prob_p2csods = rbind(
        Q1 = c(8/348, 5/15, 1, 1),
        Q2 = c(17/313, 5/31, 5/13, 1),
        Q3 = c(53/271, 5/45, 5/22, 1),
        Q4 = c(132/192, 5/60, 5/35, 1)
      ))
  )
  
  # -- Model fitting parameters ----
  mdl_params <- list(
    formula = formula("Y ~ X + Z1 + Z2"),
    # MI
    formula_exposure = formula("X ~ Z1 + Z2"),
    C = 100,
    M = 100,
    # SMLE settings
    se_calc_TF = TRUE,
    verbose_TF = TRUE,
    bs_df = 20,
    bs_degree = 1
  )
  
  params <- c(common, config[[scenario]], mdl_params)
  params$scenario <- scenario
  
  params
}
