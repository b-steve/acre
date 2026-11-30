## Tests for the effects of terms in the model for D, plotted by plot(fit, type = "effect").

## The ihd demo data on a coarse mask, and a fit to it with a halfnormal detection function.
ihd.effect.fit <- function(model){
  dat <- read.acre(captures = ihd$capt, traps = ihd$traps, loc.cov = ihd$loc.cov,
                   control.mask = list(buffer = ihd$control.mask$buffer, nx = 16))
  fit.quietly(dat, list(model = list(D = model), detfn = 'hn', optim.opts = list(fix = list(g0 = 1))))
}

## Plots to a null device, returning what the plot returns.
quiet.plot <- function(...){
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  plot(...)
}

test_that("smooth effects are centred, match predictions, and have standard errors", {
  x <- seq(-20, 20, length.out = 15)
  for(model in list(~ y + s(x, k = 6), ~ y + s(x, k = 5, fx = TRUE))){
    fit <- ihd.effect.fit(model)
    eff <- term.effect(fit, "x", x)
    expect_equal(term.effect(fit, "s(x)", x), eff)
    ## The effect differs from the linear predictor only by a constant when y is held fixed.
    p <- predict(fit, newdata = data.frame(x = x, y = 3), type = "link", realnames = "D")$D$Estimate
    expect_equal(eff$est - p, rep(mean(eff$est - p), length(x)), tolerance = 1e-8)
    expect_true(sd(eff$est) > 0.01)
    ## Like mgcv's, the effect sums to zero over the data used to set up the model.
    mask <- get.mask(fit)[[1]]
    expect_equal(mean(term.effect(fit, "x", mask[, "x"])$est), 0, tolerance = 1e-8)
    ## Standard errors from the covariance of the smooth's coefficients only, following mgcv's
    ## recipe for smooth2random() predictions.
    s <- get.gam(fit, 'D')$gam_mask$smooth_info$smooths[[1]]
    if(is.null(s$re)){
      X <- mgcv::PredictMat(s$sm, data.frame(x = x))
    } else {
      r <- smooth2random.predict(s$sm, s$re, data.frame(x = x))
      X <- cbind(r$Xf, r$rand[[1]])
    }
    V <- vcov(fit, types = 'linked', pars = 'D', re = TRUE)
    keep <- grepl("^D\\.s\\(x\\)\\.", rownames(V))
    expect_equal(sum(keep), ncol(X))
    expect_equal(eff$se, sqrt(diag(X %*% V[keep, keep] %*% t(X))), tolerance = 1e-8)
    expect_true(all(eff$se > 0))
  }
})

test_that("linear effects are centred, and their standard errors are from their coefficients", {
  fit <- ihd.effect.fit(~ y + noise)
  mask_noise <- get.par.extend.data(fit)$mask$noise
  noise <- seq(5, 12, length.out = 10)
  eff <- term.effect(fit, "noise", noise)
  b <- coef(fit)[["D.noise_link"]]
  expect_equal(eff$est, b*(noise - mean(mask_noise)), tolerance = 1e-8)
  expect_equal(eff$se, abs(noise - mean(mask_noise))*stdEr(fit)[["D.noise_link"]], tolerance = 1e-8)
  ## A quadratic: both terms are included, with the covariance of their coefficients.
  fit <- ihd.effect.fit(~ y + noise + I(noise^2))
  eff <- term.effect(fit, "noise", noise)
  p <- predict(fit, newdata = data.frame(noise = noise, y = 3), type = "link", realnames = "D")$D$Estimate
  expect_equal(eff$est - p, rep(mean(eff$est - p), length(noise)), tolerance = 1e-8)
  expect_equal(mean(term.effect(fit, "noise", mask_noise)$est), 0, tolerance = 1e-8)
  X <- cbind(noise - mean(mask_noise), noise^2 - mean(mask_noise^2))
  pars <- c("D.noise_link", "D.I(noise^2)_link")
  V <- vcov(fit, types = 'linked', pars = 'D')[pars, pars]
  expect_equal(eff$se, sqrt(diag(X %*% V %*% t(X))), tolerance = 1e-8)
  expect_error(term.effect(fit, "forest_volumn", 1), "not a term or covariate")
  expect_error(term.effect(ihd.effect.fit(~ forest_volumn + noise:y), "noise", 1), "interactions")
})

test_that("effects of two covariates are surfaces", {
  fit <- ihd.effect.fit(~ noise + s(x, y, k = 8))
  mask <- get.mask(fit)[[1]]
  points <- data.frame(x = mask[c(1, 40, 90), "x"], y = mask[c(1, 40, 90), "y"])
  eff <- term.effect(fit, "s(x,y)", points)
  expect_equal(term.effect(fit, "x", points), eff)
  ## Spaces in labels are ignored.
  expect_equal(term.effect(fit, "s(x, y)", points), eff)
  p <- predict(fit, newdata = cbind(points, noise = 8), type = "link", realnames = "D")$D$Estimate
  expect_equal(eff$est - p, rep(mean(eff$est - p), nrow(points)), tolerance = 1e-8)
  ## By default, on a grid of pixels within the mask's buffer of the detectors.
  out <- quiet.plot(fit, type = "effect", term = "s(x,y)", x.pixels = 10, y.pixels = 12, se = TRUE, ask = FALSE)
  grid <- out[["s(x,y)"]]
  expect_equal(grid$est, term.effect(fit, "s(x,y)", grid[, c("x", "y")])$est)
  traps <- as.matrix(ihd$traps)
  buffer <- attr(mask, "buffer")
  near <- function(p) apply(outer(p$x, traps[, 1], "-")^2 + outer(p$y, traps[, 2], "-")^2, 1, min) <= buffer^2
  all_pixels <- expand.grid(x = seq(min(traps[, 1]) - buffer, max(traps[, 1]) + buffer, length.out = 10),
                            y = seq(min(traps[, 2]) - buffer, max(traps[, 2]) + buffer, length.out = 12))
  expect_equal(grid[, c("x", "y")], all_pixels[near(all_pixels), ], ignore_attr = TRUE)
  expect_true(sum(near(all_pixels)) < 120)
  ## Including unsuitable habitat, which is not in the mask.
  dat <- read.acre(captures = ihd$capt, traps = ihd$traps, loc.cov = ihd$loc.cov,
                   control.mask = list(buffer = ihd$control.mask$buffer, nx = 16),
                   unsuitable = forest_volumn == "low")
  fit_u <- fit.quietly(dat, list(model = list(D = ~ s(x, y, k = 8)), detfn = 'hn',
                                 optim.opts = list(fix = list(g0 = 1))))
  grid_u <- quiet.plot(fit_u, type = "effect", term = "s(x,y)", x.pixels = 10, y.pixels = 12)[[1]]
  expect_equal(grid_u[, c("x", "y")], grid[, c("x", "y")])
  low <- location.cov.to.mask(list(as.matrix(grid_u[, c("x", "y")])), ihd$loc.cov)$forest_volumn == "low"
  expect_true(any(low))
  ## At points provided.
  out <- quiet.plot(fit, type = "effect", term = "s(x,y)", newdata = points)
  expect_equal(out[["s(x,y)"]], eff)
})

test_that("effect plots show what they return, over the mask points or detectable ones", {
  fit <- ihd.effect.fit(~ y + s(x, k = 6))
  mask <- get.mask(fit)[[1]]
  out <- quiet.plot(fit, type = "effect", term = "s(x)")
  expect_equal(names(out), "s(x)")
  expect_equal(out[[1]]$est, term.effect(fit, "x", out[[1]]$x)$est)
  expect_equal(range(out[[1]]$x), range(mask[, "x"]))
  ## Only the detectable mask points.
  detectable <- p.dot(fit)[[1]] > 0.1
  expect_true(any(detectable) && !all(detectable))
  out <- quiet.plot(fit, type = "effect", term = "s(x)", p.dot.min = 0.1)
  expect_equal(range(out[[1]]$x), range(mask[detectable, "x"]))
  out <- quiet.plot(fit, type = "effect", term = "s(x)", xlim = c(-5, 5))
  expect_equal(range(out[[1]]$x), c(-5, 5))
  ## Adding to an existing plot, e.g., a linear effect and a smooth one.
  fit_lin <- ihd.effect.fit(~ y + x)
  grDevices::pdf(NULL)
  plot(fit_lin, type = "effect", term = "x")
  out <- plot(fit, type = "effect", term = "x", add = TRUE, col = "red")
  grDevices::dev.off()
  expect_equal(out[[1]]$est, term.effect(fit, "x", out[[1]]$x)$est)
  ## Without 'term', the only effect in the model is shown, whether or not it is a smooth.
  expect_error(quiet.plot(fit, type = "effect"), "more than one effect \\(s\\(x\\), y\\)")
  expect_equal(names(quiet.plot(ihd.effect.fit(~ y + I(y^2)), type = "effect")), "y")
})

test_that("effects are available for factors, for parameters other than D, and for detector-level covariates", {
  mask <- create.mask(simple_hhn$traps, buffer = simple_hhn$control.mask$buffer, nx = 10)
  mask$hab <- factor(ifelse(mask$x > 0, "open", "forest"))
  dat <- read.acre(captures = simple_hhn$capt, traps = simple_hhn$traps, mask = mask,
                   trap.cov = data.frame(trap = 1:6, height = c(1, 3, 2, 5, 4, 2)))
  fit <- fit.quietly(dat, list(model = list(D = ~ hab, sigma = ~ hab + x,
                                            lambda0 = ~ s(height, k = 3, fx = TRUE)), detfn = "hhn"))
  ## A factor's effect is the difference from the baseline level.
  eff <- term.effect(fit, "hab")
  expect_equal(as.character(eff$hab), c("forest", "open"))
  expect_equal(eff$est, c(0, coef(fit)[["D.habopen_link"]]))
  expect_equal(eff$se, c(0, stdEr(fit)[["D.habopen_link"]]))
  expect_equal(term.effect(fit, "hab", par = "sigma")$est, c(0, coef(fit)[["sigma.habopen_link"]]))
  expect_equal(diff(term.effect(fit, "x", c(0, 1), par = "sigma")$est), coef(fit)[["sigma.x_link"]])
  ## A smooth of a detector-level covariate, which predictions agree with, including for a single
  ## value.
  eff <- term.effect(fit, "s(height)", c(1, 5), par = "lambda0")
  p <- sapply(c(1, 5), function(h) predict(fit, newdata = data.frame(height = h), type = "link",
                                           realnames = "lambda0")$lambda0$Estimate)
  expect_equal(diff(eff$est), diff(p), tolerance = 1e-8)
  expect_true(any(grepl("^lambda0\\.s\\(height\\)\\.1", names(coef(fit)))))
  expect_type(quiet.plot(fit, type = "effect", term = "hab", par = "sigma"), "list")
  expect_type(quiet.plot(fit, type = "effect", par = "lambda0"), "list")
  expect_error(term.effect(fit, "hab", par = "g0"), "no covariates")
  expect_error(quiet.plot(fit, type = "effect", par = "sigma"), "more than one effect")
  expect_error(quiet.plot(fit, type = "effect", par = "g0"), "has no covariates")
})

test_that("effects of mask-level covariates can be mapped", {
  fit <- ihd.effect.fit(~ noise + forest_volumn)
  mask <- get.mask(fit)[[1]]
  mask_data <- get.par.extend.data(fit)$mask
  for(term in c("noise", "forest_volumn")){
    ## By default, over the mask, with the covariates at the mask points. With pixels on the
    ## mask's grid, there is one for each mask point.
    out <- quiet.plot(fit, type = "effect", term = term, map = TRUE, se = TRUE, ask = FALSE,
                      x.pixels = length(unique(mask[, "x"])), y.pixels = length(unique(mask[, "y"])))[[1]]
    expect_equal(nrow(out), nrow(mask))
    at <- match(paste(round(out$x, 6), round(out$y, 6)), paste(round(mask[, "x"], 6), round(mask[, "y"], 6)))
    expect_false(anyNA(at))
    expect_equal(out[[term]], mask_data[[term]][at], ignore_attr = TRUE)
    expect_equal(out$est, term.effect(fit, term, out[term])$est)
    ## At points provided, e.g., in a new region.
    new <- data.frame(x = mask[, "x"] + 1000, y = mask[, "y"], mask_data[term])
    out <- quiet.plot(fit, type = "effect", term = term, map = TRUE, newdata = new)[[1]]
    expect_equal(out[c("x", "y")], new[c("x", "y")], ignore_attr = TRUE)
    expect_equal(out$est, term.effect(fit, term, new[term])$est)
    expect_error(quiet.plot(fit, type = "effect", term = term, map = TRUE, newdata = new[c("x", "y")]),
                 "must include")
  }
  ## Detectors are shown by default, can be styled, or left off.
  expect_no_error(quiet.plot(fit, type = "effect", term = "noise", map = TRUE, trap.plot = list(col = "red", pch = 16)))
  expect_no_error(quiet.plot(fit, type = "effect", term = "noise", map = TRUE, trap.plot = FALSE))
  expect_error(quiet.plot(fit, type = "effect", term = "noise", map = TRUE, trap.plot = "red"), "trap.plot")
  expect_no_error(quiet.plot(fit, type = "Dsurf", trap.plot = list(col = "red")))
  ## Points in unsuitable habitat defined by the covariate the effect depends on are left out, as
  ## its values there might not be in the fitted masks: here, the level "low".
  dat <- read.acre(captures = ihd$capt, traps = ihd$traps, loc.cov = ihd$loc.cov,
                   control.mask = list(buffer = ihd$control.mask$buffer, nx = 16),
                   unsuitable = forest_volumn == "low")
  fit_u <- fit.quietly(dat, list(model = list(D = ~ forest_volumn + noise), detfn = 'hn',
                                 optim.opts = list(fix = list(g0 = 1))))
  new <- data.frame(x = 1:3, y = 0, forest_volumn = c("high", "low", "median"), noise = c(6, 8, 10))
  for(include in c(TRUE, FALSE)){
    out <- quiet.plot(fit_u, type = "effect", term = "forest_volumn", map = TRUE, newdata = new,
                      include.unsuitable = include)[[1]]
    expect_equal(out$x, c(1, 3))
  }
  ## Or shown in their own colour.
  out_col <- quiet.plot(fit_u, type = "effect", term = "forest_volumn", map = TRUE, newdata = new,
                        unsuitable.col = "grey")[[1]]
  expect_equal(out_col, out)
  expect_error(quiet.plot(fit_u, type = "effect", term = "forest_volumn", map = TRUE, newdata = new[2, ]),
               "unsuitable habitat")
  ## For other effects, they are included by default, or left out, which needs the covariates
  ## that define unsuitable habitat.
  out <- quiet.plot(fit_u, type = "effect", term = "noise", map = TRUE, newdata = new)[[1]]
  expect_equal(out$est, term.effect(fit_u, "noise", new$noise)$est)
  out <- quiet.plot(fit_u, type = "effect", term = "noise", map = TRUE, newdata = new,
                    include.unsuitable = FALSE)[[1]]
  expect_equal(out$x, c(1, 3))
  expect_error(quiet.plot(fit_u, type = "effect", term = "noise", map = TRUE, newdata = new[c("x", "y", "noise")],
                          include.unsuitable = FALSE), "Cannot evaluate 'unsuitable'")
})
