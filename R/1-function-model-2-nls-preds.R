function_nls_preds <- function(fit, new_data, level = 0.95, sigmoid_formula) {
  params <- stats::coef(fit)
  cov_mat <- stats::vcov(fit)

  # capture RHS of formula once
  sigmoid_rhs <- rlang::f_rhs(sigmoid_formula)

  pred_fun <- function(par) {
    # data mask: new_data columns + parameters
    data_mask <- c(as.list(new_data), as.list(par))
    rlang::eval_tidy(sigmoid_rhs, data = data_mask)
  }

  # compute predictions at parameter estimates
  preds <- pred_fun(params)

  # compute Jacobian matrix (partial derivatives wrt parameters)
  jac <- numDeriv::jacobian(pred_fun, params)

  # compute standard errors using delta method
  se <- sqrt(rowSums((jac %*% cov_mat) * jac))

  # compute confidence intervals
  crit_val <- stats::qt((1 + level) / 2, df = stats::df.residual(fit))
  lower <- preds - crit_val * se
  upper <- preds + crit_val * se

  tibble::tibble(
    model = "Sigmoid",
    pretiter_log2 = new_data$pretiter_log2,
    fit = preds,
    lwr = lower,
    upr = upper,
    std_error = se
  )
}
