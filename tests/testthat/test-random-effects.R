## Tests for random effects: smooth terms with bs = "re".

## The mul_ses demo data, with its two sessions repeated to make 8 sessions at 8 sites, keeping
## different proportions of the animals at each site so that density varies between them; and
## a factor mask-level covariate, patch, for the quadrants of each mask.
re.data <- function(nx = 7){
  ns <- 8
  keep <- c(1, 0.3, 1, 0.5, 0.2, 1, 0.6, 0.4)
  set.seed(3)
  capt <- do.call(rbind, lapply(1:ns, function(s){
    cs <- mul_ses$capt[mul_ses$capt$session == (s - 1) %% 2 + 1, c("session", "ID", "occasion", "trap")]
    ids <- unique(cs$ID)
    ids <- ids[stats::runif(length(ids)) < keep[s]]
    transform(cs[cs$ID %in% ids, ], session = s)
  }))
  traps <- rep(mul_ses$traps, length.out = ns)
  session.cov <- data.frame(session = 1:ns, site = factor(LETTERS[1:ns]))
  dat <- read.acre(captures = capt, traps = traps, session.cov = session.cov,
                   control.mask = list(buffer = mul_ses$control.mask$buffer, nx = nx))
  masks <- lapply(dat$mask, function(m){
    out <- data.frame(x = m[, 1], y = m[, 2],
                      patch = factor((m[, 1] > stats::median(m[, 1])) + 2*(m[, 2] > stats::median(m[, 2]))))
    attr(out, "area") <- attr(m, "area")
    attr(out, "buffer") <- attr(m, "buffer")
    out
  })
  dat.patch <- read.acre(captures = capt, traps = traps, session.cov = session.cov, mask = masks)
  list(dat = dat, dat.patch = dat.patch)
}

test_that("random effects have a column of mgcv's design matrix each, named by level", {
  set.seed(1)
  d <- data.frame(f = factor(sample(c("a", "b", "c"), 50, TRUE)), z = stats::runif(50))
  d$gam.resp <- 1
  G <- mgcv::gam(gam.resp ~ s(f, bs = "re") + s(f, z, bs = "re"), data = d, fit = FALSE)
  info <- smooth.info(G, d, penalise = TRUE)
  des <- smooth.design(info, d)
  ## No fixed columns other than the intercept; the random effects' columns are mgcv's, unrotated
  ## and unscaled, rather than reversed as smooth2random() leaves them.
  expect_equal(ncol(des$X), 1)
  expect_equal(unname(des$Z), unname(G$X[, -1]), ignore_attr = TRUE)
  expect_equal(colnames(des$Z), c(paste0("s(f).", c("a", "b", "c")), paste0("s(f,z).", c("a", "b", "c"))))
  expect_equal(des$re_fac, rep(1:2, each = 3))
  ## New data can have character values or a subset of the levels, which mgcv cannot handle.
  new <- data.frame(f = c("c", "a"), z = c(0.5, 2))
  expect_equal(unname(smooth.design(info, new)$Z),
               rbind(c(0, 0, 1, 0, 0, 0.5), c(1, 0, 0, 2, 0, 0)))
  ## Levels that were not in the data have no random effect.
  new <- data.frame(f = c("b", "zz"), z = c(1, 1))
  expect_equal(unname(smooth.design(info, new)$Z), rbind(c(0, 1, 0, 0, 1, 0), rep(0, 6)))
})

test_that("new levels are an error for smooths that are not random effects", {
  set.seed(1)
  d <- data.frame(f = factor(sample(c("a", "b"), 50, TRUE)), z = stats::runif(50))
  d$gam.resp <- 1
  G <- mgcv::gam(gam.resp ~ s(z, by = f, k = 4), data = d, fit = FALSE)
  info <- smooth.info(G, d, penalise = TRUE)
  expect_error(smooth.design(info, data.frame(f = "c", z = 0.5)), "levels of f that were not in the data")
})

test_that("a random effect of a numeric covariate gives a warning", {
  set.seed(1)
  d <- data.frame(session = rep(1:5, 4))
  d$gam.resp <- 1
  G <- mgcv::gam(gam.resp ~ s(session, bs = "re"), data = d, fit = FALSE)
  expect_warning(smooth.info(G, d, penalise = TRUE), "single random slope.*session.cov")
})

test_that("random effects for sites are estimated, predicted and plotted", {
  dat <- re.data()$dat
  fit <- fit.quietly(dat, list(model = list(D = ~ s(site, bs = "re")), detfn = "hn"))
  expect_s3_class(fit, "acre")
  expect_equal(fit$smooth$term, "s(site)")
  expect_equal(fit$smooth$n.re, 8)
  ## The standard deviation reflects the different densities at the sites.
  expect_gt(fit$smooth$sd, 0.3)
  expect_equal(fit$re$name, paste0("s(site).", LETTERS[1:8]))
  ## Sites with all of the animals (A, C and F) have the highest density, and the one with the
  ## fewest (E) has the lowest.
  u <- stats::setNames(fit$re$est, LETTERS[1:8])
  expect_setequal(names(sort(u, decreasing = TRUE))[1:2], c("A", "C"))
  expect_equal(names(which.min(u)), "E")
  ## Predictions include a site's random effect; an unseen site has none.
  b0 <- coef(fit, types = "linked")[["D.(Intercept)_link"]]
  p <- predict(fit, newdata = data.frame(session = 1:2, site = c("C", "unseen")))$D$Estimate
  expect_equal(p, exp(b0 + c(u[["C"]], 0)), tolerance = 1e-6)
  ## Effects are the random effects, with their standard errors.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  eff <- plot(fit, type = "effect", term = "site")$site
  expect_equal(as.character(eff$site), LETTERS[1:8])
  expect_equal(eff$est, fit$re$est, tolerance = 1e-8)
  expect_equal(eff$se, fit$re$se, tolerance = 1e-6)
})

test_that("models with only random effects in the mask-level design can be fitted", {
  dat <- re.data()$dat.patch
  fit <- fit.quietly(dat, list(model = list(D = ~ s(patch, bs = "re")), detfn = "hn"))
  expect_s3_class(fit, "acre")
  expect_equal(fit$re$name, paste0("s(patch).", 0:3))
  ## Density at each mask point is from the random effect of its patch.
  pred <- D.predict.for.plot(fit)
  expect_equal(pred$est, unname(fit$D.mask[[1]]), tolerance = 1e-8)
  b0 <- coef(fit, types = "linked")[["D.(Intercept)_link"]]
  patch <- as.character(dat$par.extend$data$mask$patch[dat$par.extend$data$mask$session == 1])
  expect_equal(unname(fit$D.mask[[1]]), exp(b0 + stats::setNames(fit$re$est, 0:3)[patch]),
               tolerance = 1e-6, ignore_attr = TRUE)
})
