#' Return list of trial parameters
#'
#' @return A \code{list} giving trial parameters.
#' @export
get_trial_params <- function() {
  trial_params <- list(
    n_arms = 13,
    n_messages = 4,
    n_timings = 3,
    # Not that thresholds are a function of current sample size, n
    # See SAP section on thresholds
    superior_threshold = function(n) {
      0.95 - 0.25 * (n / 1e4)^0.5
    },
    effective_threshold = function(n) {
      0.99^((n / 1e4)^0.5)
    },
    harmful_threshold = function(n) {
      0.01 * ((n / 1e4)^0.5)
    },
    fix_ctrl_alloc = 1 / 5,
    init_allocations = c(1 / 5, rep(1 / 12 * 4 / 5, 12))
  )
  return(trial_params)
}

#' Return intervention mapping data.frame
#' Should permute the arms for blinding.
#'
#' @return A \code{data.frame} giving the intervention to arm mapping.
#' @export
get_intervention_map <- function() {
  intervention_map <- data.frame(
    randomisation_outcome = as.character(1:13),
    control = c(1, rep(0, 12)),
    framing = c(0, rep(1:4, times = 3)),
    timing = c(0, rep(1:3, each = 4)),
    arm = 0:12,
    arm_lab = sprintf("%02d", 0:12)
  )
  return(intervention_map)
}

#' Return a \code{data.frame} giving the interim schedule and seeds.
#'
#' @return A \code{data.frame} giving the interim schedule and seeds.
#' @export
get_interim_schedule <- function() {
  interim_schedule <- data.frame(
    interim_num = 0:18,
    interim_n = c(0, 1500, seq(2000, 10000, 500)),
    interim_new = c(NA, 1500, rep(500, 17)),
    alloc_seed = c(
      11781,
      62871, 63579, 65231, 23841, 72859, 62859, 63511, 65213, 23897,
      62873, 63577, 65233, 23843, 72857, 62857, 63513, 65217, 23899
    ),
    stan_seed_log = c(
      11342,
      61871, 64579, 66231, 21841, 71859, 64511, 66211, 67213, 21897,
      61873, 64577, 66233, 21843, 71857, 64513, 66213, 67217, 21899
    ),
    stan_seed_tte = c(
      11342,
      30159, 59501, 35910, 31450, 98571, 78105, 89144, 12495, 13455,
      39105, 13578, 69501, 41506, 54115, 76156, 15555, 96086, 78573
    )
  )
  return(interim_schedule)
}

#' Return a numeric vector giving the seeds for an interim.
#'
#' @param interim The interim number for which seeds are required.
#' @return A numeric vector giving the allocation seed then the Stan seed.
#' @export
get_interim_seeds <- function(interim) {
  get_interim_schedule()[interim, c("alloc_seed", "stan_seed_log", "stan_seed_tte")]
}


#' Return the trial model design matrices which will be used for modelling
#' and summarising posterior parameters.
#'
#' @return A list of design parameters
#' @export
get_design <- function(nknots = 2 * 14) {
  # Design matrices
  t <- 3
  f <- 4
  tf <- t * f
  Xt <- kronecker(diag(1, t), rep(1, f))
  Xf <- kronecker(rep(1, t), diag(1, f))
  Xtf <- kronecker(unique(Xt), unique(Xf))
  X <- cbind(1, c(0, rep(1, tf)), rbind(0, Xt), rbind(0, Xf), rbind(0, Xtf))
  colnames(X) <- c(
    "ctr", "trt",
    paste0("t", 1:t), paste0("f", 1:f),
    paste0(
      rep(paste0("t", 1:t), each = f),
      rep(paste0("f", 1:f), times = t)
    )
  )
  rownames(X) <- 0:12

  # Main effect contrasts in terms of X
  Xmain <- rbind(
    c(0, 1, rep(0, 19)),
    cbind(0, 0, diag(1 + 1 / 2, 3) - matrix(1 / 2, 3, 3), matrix(0, 3, ncol(X) - 5)),
    cbind(0, 0, 0, 0, 0, diag(1 + 1 / 3, 4) - matrix(1 / 3, 4, 4), matrix(0, 4, ncol(X) - 9)),
    c(0, 1, 1, rep(0, 18)),
    c(0, 1, 0, 1, rep(0, 17)),
    c(0, 1, 0, 0, 1, rep(0, 16)),
    c(0, 1, 0, 0, 0, 1, rep(0, 15)),
    c(0, 1, 0, 0, 0, 0, 1, rep(0, 14)),
    c(0, 1, 0, 0, 0, 0, 0, 1, rep(0, 13)),
    c(0, 1, 0, 0, 0, 0, 0, 0, 1, rep(0, 12))
  )
  colnames(Xmain) <- colnames(X)
  rownames(Xmain) <- c(
    "b_trt", colnames(X)[3:9],
    "t1_v_ctr", "t2_v_ctr", "t3_v_ctr",
    "f1_v_ctr", "f2_v_ctr", "f3_v_ctr", "f4_v_ctr"
  )

  # Constraint matrices and constrained design matrix
  St <- diag(1, t) - 1 / t
  Sf <- diag(1, f) - 1 / f
  Qt <- eigen(St)$vector[, -t]
  Qf <- eigen(Sf)$vector[, -f]
  Qtf <- kronecker(Qt, Qf)
  Q <- as.matrix(Matrix::bdiag(1, 1, Qt, Qf, Qtf))
  rownames(Q) <- colnames(X)
  X_con <- X %*% Q

  # Alternative constrained design for time to event outcome
  Qalt <- as.matrix(Matrix::bdiag(1, 0, 1, 1, 1, 0, 0, 0, 0, kronecker(diag(1, 3), Qf)))[, -c(2, 6, 7, 8, 9)]
  rownames(Qalt) <- colnames(X)
  X_con_tte <- X %*% Qalt

  # Current eligible vaccination design matrix
  # Note that there are 6 possible age groups (2, 4, 6, 12, 18, 48 months of age)
  a <- 6
  I_a <- diag(a)
  J_a <- matrix(1, nrow = a, ncol = a)
  Sigma_a <- I_a - J_a / a
  W <- eigen(Sigma_a)$vectors[, seq_len(a - 1), drop = FALSE]

  # Design Matrices time - splines
  # Note there are 57 time points (from -14 days to +42 days, including day 0)
  time <- (1:57) / 57
  int_time <- (c(1, 15, 22)) / 57
  intKnots <- quantile(unique(time), seq(0, 1, length = (nknots + 2))[-c(1, (nknots + 2))])
  # intKnots <- seq(-13, 41, 2)
  # nknots <- length(intKnots)
  Zdes <- ZOSull(time, range(time), intKnots)
  timings <- get_intervention_map()$timing
  timings[1] <- 1
  XtvtrtL <- lapply(1:13, function(i) cbind(1, kronecker(time >= int_time[timings[i]], X_con[i, -1, drop = F]), time))
  Xtvtrt <- do.call(rbind, XtvtrtL)

  # TTE Sensitivity 1
  XtvtrtfullL <- lapply(1:13, function(i) {
    cbind(
      1, kronecker(time >= int_time[timings[i]], X_con_tte[i, -1, drop = F]),
      cbind(time, time * kronecker(time >= int_time[timings[i]], X_con_tte[i, -1, drop = F]))
    )
  })
  Xtvtrtfull <- do.call(rbind, XtvtrtfullL)
  ZdesfullL <- lapply(1:13, function(i) colwise_mult2(XtvtrtfullL[[i]][, 1:13], Zdes))
  Zdesfull <- do.call(rbind, ZdesfullL)

  # XtvtrtfullL <- lapply(1:13, function(i) cbind(1, kronecker(time >= int_time[timings[i]], X_con[i, -1, drop = F]),
  #                                               cbind(time, time * kronecker(time >= int_time[timings[i]], X_con[i, -1, drop = F]))))
  # Xtvtrtfull <- do.call(rbind, XtvtrtfullL)
  # ZdesfullL <- lapply(1:13, function(i) colwise_mult2(XtvtrtL[[i]][, 1:13], Zdes))
  # Zdesfull <- do.call(rbind, ZdesfullL)

  # TTE Sensitivity 2 - timing specific baseline-hazard
  Xtt <- unique(X[, c(1, 3:5)])
  timings <- c(1, 1, 2, 3)
  XtimL <- lapply(1:4, function(i) {
    cbind(
      1,
      kronecker(time >= int_time[timings[i]], Xtt[i, 2:4, drop = F]),
      cbind(time, time * kronecker(time >= int_time[timings[i]], Xtt[i, 2:4, drop = F]))
    )
  })
  ZtimL <- lapply(1:4, function(i) colwise_mult2(XtimL[[i]][, 1:4], Zdes))

  # TTE Sensitivity 3 - age-group specific baseline-hazard
  Wage <- rbind(0, diag(1, 5))
  WtvageL <- lapply(1:6, function(i) cbind(kronecker(rep(1, 57), Wage[i, , drop = F]), time, kronecker(time, Wage[i, , drop = F])))
  Wtvage <- do.call(rbind, WtvageL)
  ZtvagefullL <- lapply(1:6, function(i) scale(colwise_mult2(WtvageL[[i]][, 1:5], Zdes), scale = FALSE))
  Ztvagefull <- do.call(rbind, ZtvagefullL)

  # Hyper-parameters
  sd_trt <- c(2.5, rep(1, 12))
  sd_age <- 2.5
  sd_clinic <- 1
  sd_epoch <- 1
  sd_time <- 10

  trial_design <- list(
    X = X_con,
    Xfull = X,
    Xmain = Xmain,
    Q = Q,
    W = W,
    Z = Zdes,
    Xdtte = Xtvtrt,
    XdtteL = XtvtrtL,
    XtvtrtfullL = XtvtrtfullL,
    ZdesfullL = ZdesfullL,
    XtimL = XtimL,
    ZtimL = ZtimL,
    WtvageL = WtvageL,
    ZtvagefullL = ZtvagefullL,
    sd_trt = sd_trt,
    sd_age = sd_age,
    sd_clinic = sd_clinic,
    sd_epoch = sd_epoch,
    sd_time = sd_time
  )
  return(trial_design)
}
