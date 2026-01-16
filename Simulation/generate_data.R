# generate_data.R

generate_data <- function(seed, params) {
  # -- params: list of parameters ----
  with(params, {
    # -- Phase 1 ----
    set.seed(seed)
    Sigma_X <- diag(1, nrow = 3, ncol = 3)
    Sigma_X[1, 2] <- Sigma_X[2, 1] <- r
    Xmat <- MASS::mvrnorm(n_p1, mu = c(0, 0, 0), Sigma = Sigma_X)  # (n_p1, length(betas))
    colnames(Xmat) <- c("X", "Z1", "Z2")
    # Generate Y
    cumY <- rlogis(n_p1) - c(Xmat %*% betas)  # latent variable
    Y <- findInterval(cumY, c(-Inf, alphas, Inf))
    data_p1 <- data.frame(id = 1:n_p1, Y = Y, Xmat)
    quartile_cutoff <- quantile(data_p1$Z1, c(0, 0.25, 0.5, 0.75, 1))
    data_p1$Z1_cat <- cut(data_p1$Z1, breaks = quartile_cutoff, include.lowest = TRUE, labels = paste0("Q", 1:4))
    
    # -- Phase 2 ----
    ## -- Random ----
    set.seed(seed)
    prob_p2random <- rep(n_p2/n_p1, k)
    ix_p2random <- which(rbinom(n = n_p1, size = 1, prob = n_p2/n_p1) == 1)
    data_p2random <- cbind(data_p1, ipw_weights = 1 / (n_p2 / n_p1))
    data_p2random_R1 <- data_p2random[ix_p2random, ]
    data_p2random_R0 <- data_p2random[-ix_p2random, ]
    
    ## -- ODS ----
    set.seed(seed)
    ix_p2ods <- c()
    data_p2ods <- cbind(data_p1, ipw_weights = NA)
    for (y in seq_len(k)) {
      ix_Yi <- which(data_p1$Y == y)
      if (length(ix_Yi) > 0) {
        data_p2ods$ipw_weights[ix_Yi] <- ifelse(prob_p2ods[y] == 0, 0, 1 / prob_p2ods[y])
        selected_tmp <- ix_Yi[rbinom(n = length(ix_Yi), size = 1, prob = prob_p2ods[y]) == 1]
        if (length(selected_tmp) == 0) {
          if (length(ix_Yi) == 1) {  # if only one exists, then select
            selected_tmp <- ix_Yi
          } else {
            selected_tmp <- sample(ix_Yi, 1)
          }
        }
        ix_p2ods <- c(ix_p2ods, selected_tmp)
      }
    }
    data_p2ods_R1 <- data_p2ods[ix_p2ods, ]
    data_p2ods_R0 <- data_p2ods[-ix_p2ods, ]
    
    ## -- CSODS ----
    set.seed(seed)
    prob_p2csods <- params$prob_p2csods
    ix_p2csods <- c()
    data_p2csods <- cbind(data_p1, ipw_weights = NA)
    for (y in seq_len(k)) {
      for (z in seq_len(nrow(prob_p2csods))) {
        ix_YiZ1i <- which(data_p1$Y == y & data_p1$Z1_cat == paste0("Q", z))
        if (length(ix_YiZ1i) > 0) {
          data_p2csods$ipw_weights[ix_YiZ1i] <- ifelse(prob_p2csods[paste0("Q", z), y] == 0, 0, 1 / prob_p2csods[paste0("Q", z), y])
          selected_tmp <- ix_YiZ1i[rbinom(n = length(ix_YiZ1i), size = 1, prob = prob_p2csods[paste0("Q", z), y]) == 1]
          if (length(selected_tmp) == 0) {
            if (length(ix_YiZ1i) == 1) {
              selected_tmp <- ix_YiZ1i
            } else {
              selected_tmp <- sample(ix_YiZ1i, 1)
            }
          }
          ix_p2csods <- c(ix_p2csods, selected_tmp)
        }
      }
    }
    data_p2csods_R1 <- data_p2csods[ix_p2csods,]
    data_p2csods_R0 <- data_p2csods[-ix_p2csods,]
    ods_pi_mat_p2csods <- t(sapply(data_p2csods_R1$Z1_cat, function(z) prob_p2csods[as.character(z), ]))
    
    ## -- RDS ----
    cpm_logit <- MASS::polr(as.factor(Y) ~ Z1 + Z2, data = data_p1)
    psr <- PResiduals::presid(cpm_logit)
    names(psr) <- seq_len(n_p1)
    # RDS + pre-allocation (stratified by Y)
    set.seed(seed)
    ix_prealloc <- c()
    for (y in seq_len(k)) {
      ix_Yi <- which(data_p1$Y == y)
      freqYi_m <- pmin(length(ix_Yi), m_ods)
      if (length(ix_Yi) > 0) {
        if (length(ix_Yi) == 1) {
          ix_tmp <- ix_Yi
        } else {
          ix_tmp <- sample(ix_Yi, freqYi_m)
        }
        ix_prealloc <- c(ix_prealloc, ix_tmp)
      }
    }
    remaining_n_p2 <- n_p2 - length(ix_prealloc)
    data_tmp <- data_p1 %>%
      mutate(psr = psr)
    data_remaining_desc <- data_tmp %>%
      filter(!(id %in% ix_prealloc)) %>%
      arrange(desc(psr))
    ix_p2rds <- c()
    if (remaining_n_p2 %% 2 == 0) {
      data_p2rds_pos <- data_remaining_desc %>%
        slice_head(n = remaining_n_p2 / 2)
      data_p2rds_neg <- data_remaining_desc %>%
        slice_tail(n = remaining_n_p2 / 2)
      ix_p2rds <- c(data_p2rds_pos$id, data_p2rds_neg$id)
    }
    ix_p2rds <- c(ix_prealloc, ix_p2rds)
    ix_p2rds <- ix_p2rds[order(ix_p2rds)]
    
    data_p2rds_R1 <- data_p1[ix_p2rds, ]
    data_p2rds_R0 <- data_p1[-ix_p2rds, ]
    
    # -- Output: list of data ----
    list(
      p1 = data_p1,
      p2random = list(data_R1 = data_p2random_R1, data_R0 = data_p2random_R0),
      p2ods = list(data_R1 = data_p2ods_R1, data_R0 = data_p2ods_R0, prob = prob_p2ods),
      p2csods = list(data_R1 = data_p2csods_R1, data_R0 = data_p2csods_R0, prob = prob_p2csods, ods_pi_mat = ods_pi_mat_p2csods),
      p2rds = list(
        data_R1 = data_p2rds_R1, data_R0 = data_p2rds_R0, psr = psr
      )
    )
  })
}
