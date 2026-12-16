context("ddhazard family modules")

fit_family <- function(model) {
  ddhazard(
    formula = survival::Surv(time = start, time2 = stop, event = event) ~ group,
    data = head_neck_cancer, id = head_neck_cancer$id, model = model,
    by = 1, max_T = 30, a_0 = c(0, 0),
    Q_0 = diag(x = 1e4, nrow = 2), Q = diag(x = 1e-3, nrow = 2))$family
}

eta <- c(-1, 0, 1)
expected <- list(
  logit = plogis(q = eta),
  exponential = exp(x = eta),
  cloglog = -expm1(x = -exp(x = eta)))

for (model in names(x = expected)) {
  test_that(desc = paste("Repeated fits reuse the correct family module for", model), code = {
    first <- fit_family(model = model)
    second <- fit_family(model = model)

    # Reinitializing the module on each fit leaks Rcpp function registrations.
    expect_true(object = identical(x = first, y = second))
    expect_equal(object = second$linkinv(eta = eta, at_risk_length = 1),
                 expected = expected[[model]])
  })
}
