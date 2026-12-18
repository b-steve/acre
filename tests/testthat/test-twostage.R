## Two-stage models with growth rates between sessions.

twostage.first.stage <- function(){
  secr::secr.fit(secr::ovenCH, buffer = 300, CL = TRUE, trace = FALSE)
}

## Estimates from predict(), on the link scale.
link.est <- function(object, pars = "D", ...){
  predict(object, pars = pars, type = "link", ...)[[pars]]$Estimate
}

test_that("saturated growth-rate model matches the saturated density model", {
  skip_on_cran()
  fit <- twostage.first.stage()
  for (engine in c("mgcv", "glmmTMB")){
    g1 <- fit.twostage(fit, ~ factor(session), growth = TRUE, engine = engine)
    g0 <- fit.twostage(fit, ~ factor(session), engine = engine)
    expect_equal(link.est(g1), link.est(g0), tolerance = 1e-4)
    expect_equal(link.est(g1, "lambda"), diff(link.est(g0)), tolerance = 1e-4)
  }
})

test_that("predictions take the same form as predict.acre()", {
  skip_on_cran()
  fit <- twostage.first.stage()
  g <- fit.twostage(fit, ~ 1, growth = TRUE, engine = "mgcv")
  p <- predict(g)
  expect_s3_class(p, "predict.acre")
  expect_named(p, c("D", "lambda"))
  expect_named(p$D, c("Estimate", "StdError", "Lower", "Upper"))
  expect_equal(nrow(p$D), 5)
  expect_equal(nrow(p$lambda), 4)
  ## Response scale: back-transformed estimates and intervals, and
  ## delta-method standard errors.
  pl <- predict(g, pars = "D", type = "link", level = 0.9)$D
  expect_equal(p$D$Estimate, exp(pl$Estimate))
  expect_equal(p$D$StdError, exp(pl$Estimate)*pl$StdError)
  expect_equal(pl$Upper - pl$Estimate, qnorm(0.95)*pl$StdError)
  expect_equal(predict(g, pars = "D", level = 0.9)$D$Lower, exp(pl$Lower))
  expect_named(predict(g, pars = "D", se.fit = FALSE, confidence = FALSE)$D, "Estimate")
  expect_error(predict(g, pars = "sigma"), "only accepts")
  expect_error(predict(fit.twostage(fit, ~ 1, engine = "mgcv"), pars = "lambda"),
               "growth = TRUE")
})

test_that("growth-rate predictions between and beyond sessions", {
  skip_on_cran()
  fit <- twostage.first.stage()
  gc <- fit.twostage(fit, ~ 1, growth = TRUE, engine = "mgcv")
  ## Constant growth rate, so log density is linear in session.
  p <- link.est(gc, newdata = data.frame(session = 1:7))
  expect_equal(diff(diff(p)), rep(0, 5), tolerance = 1e-8)
  expect_error(predict(gc, newdata = data.frame(session = 7)), "each of sessions 6 to 7")
  expect_error(predict(gc, pars = "D", newdata = data.frame(session = 2.5)), "only defined at sessions")
  ## Without 'pars', density is replaced by a message between sessions.
  p.between <- predict(gc, newdata = data.frame(session = c(2.5, 3)))
  expect_type(p.between$D, "character")
  expect_equal(nrow(p.between$lambda), 2)
  gs <- fit.twostage(fit, ~ s(session, k = 3), growth = TRUE, engine = "mgcv")
  tt <- seq(2, 5, by = 0.25)
  pl <- predict(gs, newdata = data.frame(session = tt), pars = "lambda")$lambda
  expect_equal(nrow(pl), length(tt))
  expect_true(all(pl$StdError > 0))
  ## Density is the first-session density times the cumulative growth.
  pd <- link.est(gs)
  expect_equal(pd[-1] - pd[1], cumsum(link.est(gs, "lambda")), tolerance = 1e-8)
  expect_error(fit.twostage(fit, ~ s(session, k = 3), growth = TRUE, engine = "glmmTMB"),
               "Penalised smooths")
})

test_that("predictions from both engines agree", {
  skip_on_cran()
  fit <- twostage.first.stage()
  g.mgcv <- fit.twostage(fit, ~ session, growth = TRUE, engine = "mgcv")
  g.tmb <- fit.twostage(fit, ~ session, growth = TRUE, engine = "glmmTMB")
  p.mgcv <- predict(g.mgcv)
  p.tmb <- predict(g.tmb)
  expect_equal(p.mgcv$D, p.tmb$D, tolerance = 1e-4)
  expect_equal(p.mgcv$lambda, p.tmb$lambda, tolerance = 1e-4)
})
