## Smooth terms in the linear predictor of an extended parameter.
##
## The design matrix of a smooth term depends on the data it was built from (e.g., the basis of a
## thin plate regression spline), so design matrices for new data must be built from the smooth
## objects created when the model was fitted, using mgcv::PredictMat(), rather than by setting up
## the model formula again on the new data.
##
## A penalised smooth is represented as a mixed model (Wood, 2017, Section 5.8; Seaton et al., in
## submission): mgcv::smooth2random() reparameterises its basis so that it splits into columns for
## the unpenalised null space of the penalty, whose coefficients are fixed effects, and columns
## for the penalised range space, whose coefficients are independent normal random effects with
## a common standard deviation. TMB integrates the random effects out of the likelihood using the
## Laplace approximation, and the standard deviation controls how wiggly the smooth is.

## Information required to build the design matrix for a mask-level linear predictor from any
## data, with the columns for fixed coefficients first, then the columns for the random effects.
##
## G:        A gam() setup object (from mgcv::gam(fit = FALSE)) for the mask-level formula.
## data:     The data used to set up G.
## penalise: Whether or not the smooth terms are penalised. Smooths with fx = TRUE are never
##           penalised.
smooth.info <- function(G, data, penalise){
  ## The parametric part of the model, which includes the intercept.
  pf <- mgcv::interpret.gam(G$formula)$pf
  G_param <- mgcv::gam(pf, data = data, fit = FALSE)
  smooths <- vector('list', length(G$smooth))
  for(j in seq_along(G$smooth)){
    sm <- G$smooth[[j]]
    re <- NULL
    ## A random effect of one numeric covariate is a single random slope, not one random effect
    ## for each of its values, which is what is usually meant (e.g., by s(session, bs = "re")).
    if(inherits(sm, "random.effect") && length(sm$term) == 1 && !is.factor(G$var.summary[[sm$term]])){
      warning("The random effect ", sm$label, " is of a numeric covariate, so it is a single random slope. ",
              "For a random effect for each value of ", sm$term, ", use a factor",
              if(sm$term == "session") ", e.g., a column of 'session.cov' with factor(session)", ".",
              call. = FALSE)
    }
    if(penalise && !sm$fixed){
      sm$X <- G$X[, sm$first.para:sm$last.para, drop = FALSE]
      re <- tryCatch(mgcv::smooth2random(sm, "", type = 2),
                     error = function(e) stop("The smooth term ", sm$label, " cannot be penalised: ",
                                              conditionMessage(e), call. = FALSE))
      sm$X <- NULL
      re <- simple.random.effect(sm, re)
    }
    smooths[[j]] <- list(sm = sm, re = re, levels = smooth.factor.levels(sm, G$var.summary))
  }
  list(G_param = G_param, smooths = smooths, var.summary = G$var.summary)
}

## The design matrix for a mask-level linear predictor, built from a smooth.info() object.
##
## info:    An object returned by smooth.info().
## newdata: A data frame of covariates.
## X.param: The design matrix for the parametric part of the model, if it is already available
##          (i.e., if newdata are the data used to set up the model).
##
## Returns a list with components X, the columns for fixed coefficients (including the intercept),
## Z, the columns for random effects, and re_fac, which gives, for each column of Z, the index of
## the standard deviation of its random effect. The standard deviations are labelled by sd_labels.
smooth.design <- function(info, newdata, X.param = NULL){
  X <- if(is.null(X.param)) param.design.new(info$G_param, newdata) else X.param
  colnames(X) <- colnames(info$G_param$X)
  Z <- matrix(0, nrow = nrow(X), ncol = 0)
  re_fac <- integer(0)
  sd_labels <- character(0)
  for(s in info$smooths){
    cols <- smooth.columns(s, newdata)
    X <- cbind(X, cols$X)
    Z <- cbind(Z, cols$Z)
    re_fac <- c(re_fac, length(sd_labels) + cols$re_fac)
    sd_labels <- c(sd_labels, cols$sd_labels)
  }
  list(X = X, Z = Z, re_fac = re_fac, sd_labels = sd_labels)
}

## The random effects in a design from smooth.design(): for each, the index of its standard
## deviation, labels for the standard deviations, and the names of the random effects' columns.
## NULL if there are none.
smooth.re.info <- function(design){
  if(ncol(design$Z) == 0) return(NULL)
  list(re_fac = design$re_fac, sd_labels = design$sd_labels, z_names = colnames(design$Z))
}

## The random effects for one parameter, from smooth.re.info() for its session- and trap-level
## design and for its mask-level design (either of which can be NULL), in that order, which is
## the order of their columns in the parameter's coefficients.
combine.smooth.re <- function(re.full, re.mask){
  n_sd_full <- length(re.full$sd_labels)
  list(re_fac = c(re.full$re_fac, n_sd_full + re.mask$re_fac),
       sd_labels = c(re.full$sd_labels, re.mask$sd_labels),
       z_names = c(re.full$z_names, re.mask$z_names))
}

## The random effects for all parameters, from a list of combine.smooth.re() objects named by
## parameter, in the order of pars, which is the order of the random effects in the TMB
## template. Returns NULL if there are none, or a list with, for each random effect, the index
## of its standard deviation (re_fac), the parameter (u_par), and its coefficient's name
## (z_names, e.g., "D.s(x,y).r1"); and, for each standard deviation, the parameter (sd_par) and
## the smooth's label (sd_labels).
collect.smooth.re <- function(smooth.re, pars){
  out <- list(re_fac = integer(0), u_par = character(0), z_names = character(0),
              sd_par = character(0), sd_labels = character(0))
  for(p in intersect(pars, names(smooth.re))){
    r <- smooth.re[[p]]
    out$re_fac <- c(out$re_fac, length(out$sd_labels) + r$re_fac)
    out$u_par <- c(out$u_par, rep(p, length(r$z_names)))
    out$z_names <- c(out$z_names, paste0(p, ".", r$z_names))
    out$sd_par <- c(out$sd_par, rep(p, length(r$sd_labels)))
    out$sd_labels <- c(out$sd_labels, r$sd_labels)
  }
  if(length(out$re_fac) == 0) NULL else out
}

## The positions of the fixed coefficients among all of a parameter's coefficients, which are
## those for its session- and trap-level design followed by those for its mask-level design,
## each with the columns for random effects last.
##
## n: A row of the data.par data frame, with n_col_full, n_col_mask, n_col_rand_full and
##    n_col_rand_mask.
fixed.coef.index <- function(n){
  c(seq_len(n$n_col_full - n$n_col_rand_full),
    n$n_col_full + seq_len(n$n_col_mask - n$n_col_rand_mask))
}

## Fits a model with penalised smooths. TMB's Laplace approximation (MakeADFun(random = "u"))
## tapes derivatives of the gradient and Hessian of the whole likelihood, which takes a lot of
## time and memory when the random effects affect every mask point and detector, as they do for
## a smooth in the model for a detection function parameter. Instead, following mgcv, for given
## standard deviations of the random effects, the coefficients and random effects maximise the
## penalised likelihood, which only needs the tape of the likelihood used for fits without random
## effects. The standard deviations maximise a Laplace approximation to the restricted likelihood,
## in which all coefficients and random effects are integrated out, which only needs the Hessian
## of the penalised likelihood:
##
## V(rho) = f(b(rho); rho) + log|H(rho)|/2,
##
## where rho holds the log standard deviations, f is the negative penalised log-likelihood (with
## the normal densities of the random effects), b(rho) minimises it, and H is its Hessian. V is
## minimised by quasi-Newton (BFGS) steps with a backtracking line search. The gradient of V is
## exact, apart from finite differences: it includes the change in the Hessian of the negative
## log-likelihood as b(rho) changes, from Hessians at nearby values of b, one for each smooth.
## Leaving that out, as mgcv's Fellner-Schall updates do (Wood and Fasiolo, 2017, Biometrics),
## can give gradients with the wrong sign for smooths in the models for detection function
## parameters. The BFGS updates start from an approximate Hessian of V that does leave it out.
## The standard errors of rho are from the Hessian of V, from differences of its gradient.
##
## obj:       A TMB object from MakeADFun(), without random effects, with parameters including
##            the random effects, u, and their log standard deviations, log_sigma_u.
## smooth.re: Information about the random effects, from collect.smooth.re().
## trace:     NULL, or for printing progress, a list with cols, the names of the columns to print
##            for the parameters, and values, a function of the parameters other than
##            log_sigma_u and of log_sigma_u, returning the values for those columns.
##
## Returns a list with the following:
##
## par:       The estimates of all parameters in obj$par, including log_sigma_u.
## objective: The negative log of the Laplace approximation to the marginal likelihood, in which
##            only the random effects are integrated out, as TMB would report.
## H:         The Hessian of the negative penalised log-likelihood with respect to all parameters
##            but log_sigma_u.
## gradient:  Its gradient there.
## log.sd.cov: The approximate covariance matrix of the estimates of log_sigma_u, from the
##            inverse of the Hessian of V.
## iterations, convergence, message: As for nlminb().
fit.penalised <- function(obj, smooth.re, trace = NULL, max.iter = 100, tol = 1e-3,
                          step.tol = 1e-2, rho.range = c(-15, 15)){
  i_sd <- names(obj$par) == "log_sigma_u"
  i_u <- which(names(obj$par)[!i_sd] == "u")
  n_sd <- sum(i_sd)
  fac <- factor(smooth.re$re_fac, levels = seq_len(n_sd))
  n_re <- as.vector(table(fac))
  full <- obj$par
  rho_now <- full[i_sd]
  f <- function(b){
    full[!i_sd] <- b
    full[i_sd] <- rho_now
    obj$fn(full)
  }
  g <- function(b){
    full[!i_sd] <- b
    full[i_sd] <- rho_now
    obj$gr(full)[!i_sd]
  }
  ## Versions of f and g that print progress, for the fits but not for the Hessians.
  f_tr <- f
  g_tr <- g
  if(!is.null(trace)){
    tap <- make.buffer.printer(trace.cols = trace$cols, step = "none", show.mgc = TRUE)
    f_tr <- function(b){
      v <- f(b)
      tap$on_fn_evaluation(trace$values(b, rho_now), v, trace$cols)
      v
    }
    g_tr <- function(b){
      v <- g(b)
      tap$on_gr_evaluation(trace$values(b, rho_now), v, trace$cols)
      v
    }
    sd_labels <- paste0(smooth.re$sd_par, ": ", smooth.re$sd_labels)
    ## Summarises the fit printed above, for the given smoothing SDs.
    note <- function(status, rho, V){
      cat("-- Fit with smoothing SDs ", paste0(sd_labels, " = ", vapply(exp(rho), format, character(1), digits = 4),
                                                collapse = ", "),
          ": criterion ", format(V, digits = 8), ", ", status, " --\n", sep = "")
      utils::flush.console()
    }
    cat("Penalised smooths: fval is the negative penalised log-likelihood for the current smoothing SDs,",
        "which are updated between fits to minimise the restricted likelihood criterion.\n")
  }
  ## The fit for given log standard deviations, rho, from starting values b, using H.inv from a
  ## nearby fit if available, with the Hessian there and the criterion V.
  eval.at <- function(rho, b, H.inv = NULL){
    rho_now <<- rho
    if(!is.null(trace)) tap$reset()
    ## From a nearby fit, Newton steps with its Hessian usually converge to a tight tolerance;
    ## if not, the fit is finished by polishing steps below, with the Hessian here.
    opt <- if(is.null(H.inv)) NULL else newton.fixed.hessian(b, f_tr, g_tr, H.inv)
    if(is.null(opt)) opt <- stats::nlminb(b, f_tr, g_tr)
    polish <- !isTRUE(opt$converged)
    b <- opt$par
    objective <- f_tr(b)
    g_b <- g_tr(b)
    H <- fd.hessian(b, g, g_b)
    H_inv <- tryCatch(solve(H), error = function(e) NULL)
    if(is.null(H_inv)){
      stop("The Hessian of the penalised log-likelihood is singular; the model may not be identifiable.",
           call. = FALSE)
    }
    if(polish){
      ## Polish with Newton steps, as nlminb()'s tolerance can leave the random effects slightly
      ## away from the optimum when they are small, and recompute the Hessian there, as
      ## differences of log|H| in derivs() need it where the fit ends.
      b_start <- b
      for(i in 1:5){
        b_new <- b - drop(H_inv %*% g_b)
        f_new <- f_tr(b_new)
        if(!is.finite(f_new) || f_new > objective) break
        done <- objective - f_new < 1e-12
        b <- b_new
        objective <- f_new
        if(done) break
        g_b <- g_tr(b)
      }
      if(any(b != b_start)){
        H <- fd.hessian(b, g)
        H_inv <- solve(H)
      }
    }
    log_det <- as.numeric(determinant(H, logarithm = TRUE)$modulus)
    list(rho = rho, b = b, objective = objective, H = H, H_inv = H_inv, log_det = log_det,
         V = objective + log_det/2)
  }
  ## The derivatives of the coefficients and random effects with respect to rho, one column for
  ## each smooth: H^{-1} times 2 sd^{-2} u for that smooth's random effects.
  db.drho <- function(cur){
    s2 <- exp(-2*cur$rho)
    u <- cur$b[i_u]
    vapply(seq_len(n_sd), function(k){
      kk <- fac == k
      2*s2[k]*drop(cur$H_inv[, i_u[kk], drop = FALSE] %*% u[kk])
    }, numeric(length(cur$b)))
  }
  ## The gradient of V with respect to rho, and an approximation to its Hessian. The gradient is
  ## the derivative of f, n - sum(u^2)/sd^2 for each smooth, plus half that of log|H|. The
  ## latter has a part from the penalty, -tr(H^{-1} for the smooth's random effects)/sd^2, and a
  ## part from the change in the Hessian of the negative log-likelihood as the coefficients and
  ## random effects change with rho, which is found from the Hessian at nearby values of them.
  ## The approximate Hessian of V leaves that part out, as do mgcv's Fellner-Schall updates.
  derivs <- function(cur){
    rho_now <<- cur$rho
    rho <- cur$rho
    u <- cur$b[i_u]
    B <- cur$H_inv[i_u, i_u, drop = FALSE]
    s2 <- exp(-2*rho)
    ss <- as.vector(tapply(u^2, fac, sum))
    tr <- as.vector(tapply(diag(B), fac, sum))
    D <- db.drho(cur)
    grad <- n_re - s2*(ss + tr)
    for(k in seq_len(n_sd)){
      v <- D[, k]
      if(max(abs(v)) == 0) next
      eps <- 1e-3/max(abs(v))
      log_det_k <- as.numeric(determinant(fd.hessian(cur$b + eps*v, g), logarithm = TRUE)$modulus)
      grad[k] <- grad[k] + (log_det_k - cur$log_det)/(2*eps)
    }
    hess <- matrix(0, n_sd, n_sd)
    for(j in seq_len(n_sd)){
      for(k in seq_len(n_sd)){
        jj <- fac == j
        kk <- fac == k
        B_jk <- B[jj, kk, drop = FALSE]
        hess[j, k] <- 2*(j == k)*s2[j]*(ss[j] + tr[j]) -
          s2[j]*s2[k]*(4*sum(u[jj]*(B_jk %*% u[kk])) + 2*sum(B_jk^2))
      }
    }
    list(grad = grad, hess = (hess + t(hess))/2, D = D)
  }
  ## The starting matrix for BFGS updates: the approximate Hessian if it is positive definite,
  ## or else a multiple of the identity, so that the first step is along the gradient. Making an
  ## indefinite approximation positive definite instead, by changing the signs of eigenvalues,
  ## can give steps that move some standard deviations the wrong way, as for the gibbon model in
  ## scr-lgcp-public, where the standard deviation for one smooth was sent towards zero, where V
  ## is flat.
  start.B <- function(h){
    vals <- eigen(h, symmetric = TRUE, only.values = TRUE)$values
    if(min(vals) > 1e-3*max(abs(vals))) return(h)
    diag(max(abs(vals), 1e-3), nrow = nrow(h))
  }
  cur <- eval.at(rho_now, full[!i_sd])
  if(!is.null(trace)) note("initial", cur$rho, cur$V)
  d <- derivs(cur)
  ## Quasi-Newton (BFGS) steps, starting from the approximate Hessian, with a backtracking line
  ## search on V.
  B_k <- start.B(d$hess)
  converged <- FALSE
  for(iter in seq_len(max.iter)){
    rho <- cur$rho
    grad <- d$grad
    ## Standard deviations at the bounds that would move further out are left there.
    at_bound <- (rho <= rho.range[1] & grad > 0) | (rho >= rho.range[2] & grad < 0)
    free <- !at_bound
    if(all(abs(grad[free]) < tol*n_re[free])){
      converged <- TRUE
      break
    }
    step <- numeric(n_sd)
    step[free] <- -solve(B_k[free, free, drop = FALSE], grad[free])
    ## Steps of less than step.tol on the log scale make too little difference to be worth a fit.
    if(max(abs(step)) < step.tol){
      converged <- TRUE
      break
    }
    if(max(abs(step)) > 2) step <- step*2/max(abs(step))
    slope <- sum(grad*step)
    t <- 1
    accepted <- FALSE
    for(h in 1:8){
      rho_new <- pmin(pmax(rho + t*step, rho.range[1]), rho.range[2])
      ## Start from a prediction of where the coefficients and random effects will be.
      new <- eval.at(rho_new, cur$b + drop(d$D %*% (rho_new - rho)), cur$H_inv)
      if(new$V <= cur$V + 1e-4*t*slope + 1e-8){
        accepted <- TRUE
        if(!is.null(trace)) note("accepted", new$rho, new$V)
        break
      }
      if(!is.null(trace)) note("rejected as the criterion increased; shortening the step", new$rho, new$V)
      ## The minimum of the quadratic through V at the start, with the slope there, and V here.
      t_q <- -slope*t^2/(2*(new$V - cur$V - slope*t))
      t <- min(max(t_q, 0.1*t), 0.5*t)
    }
    if(!accepted){
      ## No decrease in V along a descent direction, as happens at the minimum, where V is flat
      ## to within the accuracy of its evaluation.
      converged <- max(abs(t*step)) < 10*tol
      break
    }
    d_new <- derivs(new)
    s_k <- new$rho - cur$rho
    y_k <- d_new$grad - d$grad
    if(sum(s_k*y_k) > 1e-10){
      Bs <- drop(B_k %*% s_k)
      B_k <- B_k - outer(Bs, Bs)/sum(s_k*Bs) + outer(y_k, y_k)/sum(s_k*y_k)
    }
    cur <- new
    d <- d_new
    if(max(abs(s_k)) < tol){
      converged <- TRUE
      break
    }
  }
  if(!is.null(trace)){
    cat(if(converged) "-- Converged" else "-- Stopped without converging", "; using the last accepted fit --\n", sep = "")
    cat("-- Fitting at nearby smoothing SDs, for their standard errors --\n")
    utils::flush.console()
  }
  ## The Hessian of V, for standard errors of rho, from differences of its gradient.
  delta <- 1e-2
  hess_V <- vapply(seq_len(n_sd), function(k){
    rho_k <- cur$rho
    rho_k[k] <- rho_k[k] + delta
    near <- eval.at(rho_k, cur$b + d$D[, k]*delta, cur$H_inv)
    (derivs(near)$grad - d$grad)/delta
  }, numeric(n_sd))
  hess_V <- (matrix(hess_V, n_sd, n_sd) + t(matrix(hess_V, n_sd, n_sd)))/2
  rho_now <- cur$rho
  full[!i_sd] <- cur$b
  full[i_sd] <- cur$rho
  H <- cur$H
  ## The Laplace approximation to the marginal likelihood, with the random effects integrated out,
  ## from the Hessian with respect to the random effects only.
  log_det_u <- as.numeric(determinant(H[i_u, i_u, drop = FALSE], logarithm = TRUE)$modulus)
  objective <- cur$objective + log_det_u/2 - length(i_u)*log(2*pi)/2
  log_sd_cov <- tryCatch({
    if(min(eigen(hess_V, symmetric = TRUE, only.values = TRUE)$values) <= 0) stop()
    solve(hess_V)
  }, error = function(e) matrix(NA_real_, n_sd, n_sd))
  list(par = full, objective = objective, H = H, gradient = g(cur$b), log.sd.cov = log_sd_cov,
       iterations = iter, convergence = if(converged) 0L else 1L,
       message = if(converged) "converged" else "smoothing parameter iterations did not converge")
}

## The Hessian of a function from forward differences of its gradient, g, at b, where its value
## is g.b. The gradient is from automatic differentiation, so it is accurate, and forward
## differences need half as many evaluations of it as the central differences of optimHess().
fd.hessian <- function(b, g, g.b = g(b)){
  h <- 1e-5*pmax(1, abs(b))
  H <- vapply(seq_along(b), function(i){
    b_h <- b
    b_h[i] <- b_h[i] + h[i]
    (g(b_h) - g.b)/h[i]
  }, numeric(length(b)))
  (H + t(H))/2
}

## Minimises f by Newton steps using a fixed approximation to the inverse of its Hessian, from
## nearby, with step halving. Returns the best point found, with converged = TRUE if the decrease
## in f that a further step would give is less than tol, or NULL if no step decreased f.
##
## b:     Starting values.
## f, g:  The function and its gradient.
## H.inv: An approximation to the inverse of the Hessian of f at its minimum.
newton.fixed.hessian <- function(b, f, g, H.inv, max.iter = 12, tol = 1e-10){
  f_b <- f(b)
  for(i in seq_len(max.iter)){
    gr <- g(b)
    step <- -drop(H.inv %*% gr)
    ## The decrease in f that the step would give for a quadratic f.
    if(-sum(gr*step)/2 < tol) return(list(par = b, objective = f_b, iterations = i, converged = TRUE))
    for(h in 0:5){
      b_new <- b + step/2^h
      f_new <- f(b_new)
      if(is.finite(f_new) && f_new <= f_b) break
    }
    if(!is.finite(f_new) || f_new > f_b) break
    b <- b_new
    f_b <- f_new
  }
  if(i == 1) return(NULL)
  list(par = b, objective = f_b, iterations = i, converged = FALSE)
}

## The design matrix columns for one smooth, for new data, as in smooth.design(), but with re_fac
## indexing this smooth's standard deviations only.
##
## s:       A component of the smooths element of a smooth.info() object.
## newdata: A data frame of covariates.
smooth.columns <- function(s, newdata){
  sm <- s$sm
  nd <- smooth.newdata(s, newdata)
  newdata <- nd$data
  if(is.null(s$re)){
    X <- mgcv::PredictMat(sm, newdata)
    colnames(X) <- paste(sm$label, seq_len(ncol(X)), sep = ".")
    return(list(X = X, Z = matrix(0, nrow = nrow(X), ncol = 0), re_fac = integer(0),
                sd_labels = character(0)))
  }
  r <- smooth2random.predict(sm, s$re, newdata)
  ## Rows with levels of a random effect's factor that were not in the data used to fit the
  ## model have no random effect: their random effects are zero, their expected value.
  if(any(nd$unseen)){
    r$rand <- lapply(r$rand, function(Z_b){
      Z_b[nd$unseen, ] <- 0
      Z_b
    })
  }
  X <- r$Xf
  if(ncol(X) > 0) colnames(X) <- paste0(sm$label, ".f", seq_len(ncol(X)))
  Z <- matrix(0, nrow = nrow(X), ncol = 0)
  re_fac <- integer(0)
  sd_labels <- character(0)
  n_rand <- length(r$rand)
  for(b in seq_len(n_rand)){
    Z_b <- r$rand[[b]]
    sd_label <- if(n_rand == 1) sm$label else paste(sm$label, b, sep = ".")
    ## The random effects of a factor are named by its levels (e.g., "s(site).A").
    z_names <- random.effect.names(s, ncol(Z_b))
    colnames(Z_b) <- if(is.null(z_names)) paste0(sd_label, ".r", seq_len(ncol(Z_b))) else paste0(sd_label, ".", z_names)
    Z <- cbind(Z, Z_b)
    sd_labels <- c(sd_labels, sd_label)
    re_fac <- c(re_fac, rep(length(sd_labels), ncol(Z_b)))
  }
  list(X = X, Z = Z, re_fac = re_fac, sd_labels = sd_labels)
}

## Simple random effects (bs = "re", e.g., s(site, bs = "re") for a random intercept for each
## level of site, or s(site, z, bs = "re") for random slopes) have a penalty proportional to the
## identity, so each coefficient is already an independent normal random effect. smooth2random()
## still rotates the columns, by eigenvectors of the penalty, which for the identity are arbitrary
## (in practice, the columns are reversed), and rescales them, so a random effect is not that of
## one level. This undoes both: each random effect is the coefficient of one column of mgcv's
## design matrix, e.g., the effect of one level, and its standard deviation is on that scale.
## Other smooths are returned unchanged.
##
## sm: A smooth object.
## re: The result of mgcv::smooth2random(sm, ..., type = 2).
simple.random.effect <- function(sm, re){
  if(!inherits(sm, "random.effect") || length(sm$S) != 1 || sm$null.space.dim != 0) return(re)
  S <- sm$S[[1]]
  p <- ncol(S)
  if(max(abs(S - diag(S[1, 1], p))) > 1e-8*S[1, 1]) return(re)
  re$trans.U <- NULL
  re$trans.D <- rep(1, p)
  re$pen.ind <- rep(1, p)
  re$rind <- seq_len(p)
  re
}

## Names for the random effects of a simple random effect (see simple.random.effect()) of one
## factor: the factor's levels, which label its design matrix's columns. NULL otherwise.
random.effect.names <- function(s, n){
  levs <- s$levels[intersect(s$sm$term, names(s$levels))]
  ## Fits from earlier versions of the package have the columns rotated by smooth2random().
  if(!is.null(s$re$trans.U)) return(NULL)
  if(!inherits(s$sm, "random.effect") || length(levs) != 1 || length(levs[[1]]) != n) return(NULL)
  levs[[1]]
}

## Converts character covariates in the smooth terms of a formula (their covariates and any 'by'
## variables) to factors, as mgcv needs for some smooths, e.g., random effects (bs = "re").
## Categorical covariates are stored as character vectors (e.g., mask-level covariates, which are
## characters when interpolated), and parametric terms are left to treat them as they do.
smooth.factors <- function(formula, data){
  specs <- mgcv::interpret.gam(formula)$smooth.spec
  vars <- unique(unlist(lapply(specs, function(sp) c(sp$term, sp$by))))
  for(v in intersect(vars, names(data))){
    if(is.character(data[[v]])) data[[v]] <- factor(data[[v]])
  }
  data
}

## The levels of the factors that a smooth depends on (its covariates and any 'by' variable), from
## the summary of the data used to set up the model, as a named list; empty if there are none.
smooth.factor.levels <- function(sm, var.summary){
  vars <- intersect(c(sm$term, sm$by), names(var.summary))
  vars <- vars[vapply(var.summary[vars], is.factor, logical(1))]
  stats::setNames(lapply(var.summary[vars], levels), vars)
}

## New data for a smooth's design matrix. mgcv::PredictMat() needs each factor to have the levels
## it had in the data used to fit the model (for random effects, bs = "re", it fails otherwise),
## so factors and character vectors are converted to factors with those levels.
##
## Levels that were not in the data used to fit the model are only allowed for the factors of
## penalised random effects (bs = "re"), whose random effects for those levels are zero: rows
## with them are flagged as unseen, and set to the first level so the design matrix can be built.
##
## s:       A component of the smooths element of a smooth.info() object.
## newdata: A data frame of covariates.
##
## Returns a list with the data, and unseen, a logical vector with an element for each row.
smooth.newdata <- function(s, newdata){
  unseen <- rep(FALSE, nrow(newdata))
  ## Fits from earlier versions of the package do not record the levels.
  levs <- s$levels
  if(is.null(levs)) return(list(data = newdata, unseen = unseen))
  random <- inherits(s$sm, "random.effect") && !is.null(s$re)
  for(v in names(levs)){
    if(!(v %in% names(newdata))) next
    x <- as.character(newdata[[v]])
    new <- !is.na(x) & !(x %in% levs[[v]])
    if(any(new)){
      if(!random){
        stop("The smooth term ", s$sm$label, " cannot be evaluated at levels of ", v,
             " that were not in the data used to fit the model (",
             paste(unique(x[new]), collapse = ", "), ").", call. = FALSE)
      }
      unseen <- unseen | new
      x[new] <- levs[[v]][1]
    }
    newdata[[v]] <- factor(x, levels = levs[[v]])
  }
  list(data = newdata, unseen = unseen)
}

## The terms in the model for a parameter whose effect is plotted by plot(fit, type = "effect").
##
## fit:  A fitted model object.
## term: A smooth's label (e.g., "s(VILLAGE)"), for that smooth alone, a parametric term's label
##       (e.g., "factor(session)"), for that term alone, or the name of a covariate (e.g.,
##       "VILLAGE"), for all the terms that involve it: smooths, and parametric terms such as
##       VILLAGE and I(VILLAGE^2). Spaces are ignored, so "s(x, y)" selects s(x,y).
## par:  The parameter.
##
## Returns a list with the level of the covariates ("mask", or "non_mask" for session- and
## trap-level covariates), the selected smooths (components of a smooth.info() object), the
## columns of the parametric design matrix for the selected parametric terms, the covariates the
## effect depends on, a label, the levels of a categorical covariate (NULL otherwise), and the
## summary of the covariates used to fit the model.
effect.terms <- function(fit, term, par = "D"){
  if(!(par %in% get.par.extend.name(fit))){
    stop("The model for ", par, " has no covariates.", call. = FALSE)
  }
  gams <- get.gam(fit, par)
  parts <- Filter(Negate(is.null), list(mask = gams$gam_mask$smooth_info,
                                        non_mask = gams$gam_non_mask$smooth_info))
  for(level in names(parts)){
    et <- select.effect.terms(parts[[level]], term, par)
    if(!is.null(et)){
      et$level <- level
      return(et)
    }
  }
  stop("'", term, "' is not a term or covariate in the model for ", par, ".", call. = FALSE)
}

## The effects in the model for a parameter that plot(fit, type = "effect") can show by default:
## the labels of smooths, and the covariates in parametric terms that are not in a smooth.
effect.candidates <- function(fit, par){
  gams <- get.gam(fit, par)
  out <- character(0)
  for(info in list(gams$gam_mask$smooth_info, gams$gam_non_mask$smooth_info)){
    if(is.null(info)) next
    s_labels <- vapply(info$smooths, function(s) s$sm$label, character(1))
    s_vars <- unlist(lapply(info$smooths, function(s) s$sm$term))
    p_labels <- attr(info$G_param$pterms, "term.labels")
    p_vars <- unique(unlist(lapply(p_labels, function(l) all.vars(str2lang(l)))))
    out <- c(out, s_labels, setdiff(p_vars, s_vars))
  }
  out
}

## The terms selected by effect.terms() from one part of a model (a smooth.info() object), or NULL
## if there are none.
select.effect.terms <- function(info, term, par){
  smooths <- info$smooths
  names(smooths) <- vapply(smooths, function(s) s$sm$label, character(1))
  G <- info$G_param
  p_labels <- attr(G$pterms, "term.labels")
  p_vars <- lapply(p_labels, function(l) all.vars(str2lang(l)))
  ## A covariate's name selects all the terms that involve it, so a term's label is only used to
  ## select it if it is not also a covariate's name.
  s_vars <- unlist(lapply(smooths, function(s) s$sm$term))
  ## Labels are compared without spaces, so, e.g., "s(x, y)" selects s(x,y).
  strip <- function(l) gsub("[[:space:]]", "", l)
  term <- strip(term)
  if(term %in% strip(names(smooths))){
    sel_s <- smooths[strip(names(smooths)) == term]
    sel_p <- integer(0)
  } else if(term %in% c(unlist(p_vars), s_vars)){
    sel_s <- Filter(function(s) term %in% s$sm$term, smooths)
    sel_p <- which(vapply(p_vars, function(v) term %in% v, logical(1)))
  } else {
    sel_s <- list()
    sel_p <- which(strip(p_labels) == term)
  }
  if(length(sel_s) + length(sel_p) == 0) return(NULL)
  if(any(lengths(p_vars[sel_p]) > 1)){
    stop("Effects of covariates in interactions (", paste(p_labels[sel_p][lengths(p_vars[sel_p]) > 1], collapse = ", "),
         ") are not available.", call. = FALSE)
  }
  if(any(!vapply(sel_s, function(s) identical(s$sm$by, "NA"), logical(1)))){
    stop("Effects of smooths with a 'by' variable are not available.", call. = FALSE)
  }
  vars <- unique(c(unlist(p_vars[sel_p]), unlist(lapply(sel_s, function(s) s$sm$term))))
  if(length(vars) > 2){
    stop("Effects of more than two covariates are not available.", call. = FALSE)
  }
  ## A categorical covariate: a factor, or a numeric covariate made into one in the formula, as
  ## with factor(session).
  levels <- NULL
  categorical <- vapply(sel_p, function(k){
    v <- p_vars[[k]]
    is.factor(G$var.summary[[v]]) || !is.null(numeric.factor.levels(G, v))
  }, logical(1))
  if(any(categorical)){
    if(length(sel_p) + length(sel_s) > 1){
      stop("The effect of the categorical term ", p_labels[sel_p][categorical][1], " in the model for ", par,
           " must be shown on its own; select it with 'term'.", call. = FALSE)
    }
    levels <- if(is.factor(G$var.summary[[vars]])) levels(G$var.summary[[vars]]) else numeric.factor.levels(G, vars)
  }
  ## A random effect of a factor (e.g., s(site, bs = "re")) is shown like a categorical covariate,
  ## but its effect at each level is that level's random effect, not a difference from a baseline.
  factor_smooth <- vapply(sel_s, function(s) any(s$sm$term %in% names(s$levels)), logical(1))
  if(any(factor_smooth)){
    if(length(sel_p) + length(sel_s) > 1 || length(vars) > 1){
      stop("The effect of the smooth term ", names(sel_s)[factor_smooth][1], " of a factor in the model for ", par,
           " must be shown on its own; select it with 'term'.", call. = FALSE)
    }
    levels <- sel_s[[1]]$levels[[vars]]
  }
  list(smooths = sel_s, cols = colnames(G$X)[G$assign %in% sel_p], vars = vars,
       label = paste(c(p_labels[sel_p], names(sel_s)), collapse = " + "), G_param = G,
       levels = levels, var.summary = info$var.summary)
}

## The covariates at the mask points used to fit the model, for all sessions, including the mask
## coordinates, in the order of the masks.
effect.mask.data <- function(fit){
  masks <- get.mask(fit)
  if(!is.list(masks)) masks <- list(masks)
  mask_data <- get.par.extend.data(fit)$mask
  ## Without covariates, only the coordinates are needed.
  if(is.null(mask_data)){
    mask_data <- data.frame(session = rep(seq_along(masks), sapply(masks, nrow)),
                            mask = unlist(lapply(masks, function(m) seq_len(nrow(m)))))
  }
  mask_data <- mask_data[order(mask_data$session, mask_data$mask), , drop = FALSE]
  coords <- do.call(rbind, lapply(masks, function(m) m[, 1:2, drop = FALSE]))
  for(i in setdiff(c("x", "y"), colnames(mask_data))) mask_data[[i]] <- coords[, i]
  mask_data
}

## The estimated effect of terms in the model for a parameter, on the scale of its linear
## predictor, with standard errors from the covariance of their coefficients (including random
## effects) only. Smooths are centred by their identifiability constraints, like mgcv's
## plot.gam() shows them, so they average zero over the data used to fit the model, and
## parametric terms in numeric covariates are centred to do the same, like termplot(). The effect
## of a categorical covariate is the difference from its baseline (first) level, so that level's
## effect is zero, without a standard error.
##
## fit:     A fitted model object.
## term:    As for effect.terms().
## newdata: A data frame with the covariates the effect depends on, or, if it depends on one
##          covariate, a vector of its values. By default, the levels of a categorical covariate.
## par:     The parameter.
##
## Returns a data frame with those covariates, and columns est and se.
term.effect <- function(fit, term, newdata = NULL, par = "D"){
  et <- effect.terms(fit, term, par)
  if(is.null(newdata)){
    if(is.null(et$levels)) stop("'newdata' must be provided.", call. = FALSE)
    newdata <- et$levels
  }
  if(!is.data.frame(newdata)){
    if(length(et$vars) > 1) stop("'newdata' must be a data frame with ", paste(et$vars, collapse = " and "), ".")
    newdata <- stats::setNames(data.frame(newdata), et$vars)
  }
  if(!all(et$vars %in% names(newdata))){
    stop("'newdata' must include ", paste(setdiff(et$vars, names(newdata)), collapse = " and "), ".", call. = FALSE)
  }
  X <- matrix(0, nrow = nrow(newdata), ncol = 0)
  if(length(et$cols) > 0){
    ## The other parametric covariates are held at values used to fit the model, which do not
    ## affect the selected columns.
    nd <- effect.typical.data(et$G_param, nrow(newdata) + 1)
    nd[et$vars] <- rbind(newdata[et$vars], if(is.null(et$levels)) newdata[1, et$vars, drop = FALSE] else
                                             stats::setNames(data.frame(et$levels[1]), et$vars))
    X_p <- param.design.new(et$G_param, nd)
    colnames(X_p) <- colnames(et$G_param$X)
    X_p <- X_p[, et$cols, drop = FALSE]
    centre <- if(is.null(et$levels)) colMeans(et$G_param$X[, et$cols, drop = FALSE]) else X_p[nrow(X_p), ]
    X <- cbind(X, sweep(X_p[-nrow(X_p), , drop = FALSE], 2, centre))
  }
  for(s in et$smooths){
    cols <- smooth.columns(s, newdata)
    X <- cbind(X, cols$X, cols$Z)
  }
  coef_names <- paste0(par, ".", colnames(X), "_link")
  b <- coef(fit, types = "linked", pars = par, re = TRUE)
  b <- stats::setNames(as.vector(b), if(is.null(dim(b))) names(b) else rownames(b))
  V <- vcov(fit, types = "linked", pars = par, re = TRUE)
  if(is.list(V)) V <- V[[1]]
  V <- V[coef_names, coef_names, drop = FALSE]
  out <- newdata[, et$vars, drop = FALSE]
  rownames(out) <- NULL
  out$est <- drop(X %*% b[coef_names])
  out$se <- sqrt(pmax(rowSums((X %*% V) * X), 0))
  out
}

## A data frame with n rows of covariate values used to fit a model, for the covariates of the
## parametric part of the model, G_param: each numeric covariate's minimum, and each factor's
## first level.
effect.typical.data <- function(G_param, n){
  vs <- G_param$var.summary
  out <- lapply(vs, function(v) if(is.factor(v)) rep(as.character(levels(v)[1]), n) else rep(v[1], n))
  as.data.frame(out, stringsAsFactors = FALSE, optional = TRUE)[seq_len(n), , drop = FALSE]
}

## Plots the estimated effects of terms in the model for a parameter, on the scale of its linear
## predictor, from term.effect(). An effect of one numeric covariate is a curve, with a shaded
## band (or dashed lines) for a confidence interval. An effect of a categorical covariate is a
## point for each level, with error bars for confidence intervals for its difference from the
## baseline level. An effect of two covariates (e.g., s(x, y)), or, with map = TRUE, of one
## mask-level covariate, is a surface over space (a map), optionally followed by a surface of its
## standard errors. Returns the plotted effects invisibly,
## as a list of data frames from term.effect(), named by term.
##
## term:      Smooth labels, parametric terms' labels, or covariate names, as for effect.terms();
##            by default, the only effect in the model, from effect.candidates().
## par:       The parameter.
## newdata:  For a surface, a data frame of points at which to show it, with x, y, and the
##            covariates, e.g., for a new region. By default, if the covariates are x and y, the
##            pixels of an x.pixels by y.pixels grid that are within the masks' buffers of the
##            detectors, including unsuitable habitat; otherwise (or with p.dot.min), the pixels
##            that contain (detectable) mask points, with the covariates at those points.
## map:       Whether to show an effect of one mask-level covariate as a surface over space,
##            rather than against the covariate. Effects of two covariates are always surfaces.
## n:         The number of covariate values at which to estimate an effect of one covariate.
## se:        Whether to show a confidence interval for an effect of one covariate (TRUE by
##            default), or a surface of standard errors for a surface (FALSE by default).
## shade:     Whether to show a confidence interval as a shaded band, rather than dashed lines.
## level:     The confidence level.
## p.dot.min: If provided, only mask points with a detection probability above this, from p.dot(),
##            set the range of a covariate, or the grid for a surface.
## include.unsuitable: Whether to include points in newdata that are in the fit's unsuitable
##            habitat in surfaces. Points in unsuitable habitat defined by the covariates the
##            effect depends on are always left out, as their covariate values might not be in
##            the fitted masks, e.g., a level of a factor that only occurs in unsuitable
##            habitat. Without newdata, surfaces cover only the masks (or, for effects of x and
##            y, the pixels near the detectors), so unsuitable habitat is not identified.
## unsuitable.col: If provided, the colour for points left out as unsuitable habitat, which are
##            otherwise blank.
## trap.plot: For surfaces, TRUE to show the detectors of all sessions, FALSE not to, or a list
##            of arguments for points(), as for draw.traps().
## add:       Whether to add a curve, or contours of a surface, to an existing plot.
## ask:       Whether to ask before showing each plot after the first.
## ...:       Other arguments for plot() or fields::imagePlot(), e.g., xlim, ylim, main, and for
##            curves, col, lty and lwd.
show.effect <- function(fit, term = NULL, par = "D", newdata = NULL, n = 100, se = NULL, shade = TRUE,
                        level = 0.95, p.dot.min = NULL, map = FALSE, include.unsuitable = TRUE,
                        unsuitable.col = NULL, trap.plot = TRUE, add = FALSE, x.pixels = 100,
                        y.pixels = 100, ask = TRUE, ...){
  if(!(par %in% get.par.extend.name(fit))){
    others <- get.par.extend.name(fit)
    stop("The model for ", par, " has no covariates",
         if(length(others) > 0) paste0("; those for ", paste(others, collapse = " and "),
                                       " do, so use 'par' to choose one"), ".", call. = FALSE)
  }
  if(is.null(term)){
    ## The effects that could be shown: one for each smooth, and one for each covariate in the
    ## parametric terms that is not in a smooth.
    term <- effect.candidates(fit, par)
    if(length(term) > 1){
      stop("The model for ", par, " has more than one effect (", paste(term, collapse = ", "),
           "); use 'term' to choose one.", call. = FALSE)
    }
  }
  ## The mask points that set the ranges of covariates.
  mask_data <- effect.mask.data(fit)
  if(!is.null(p.dot.min)){
    detectable <- unlist(p.dot(fit)) > p.dot.min
    if(!any(detectable)){
      stop("No mask points have a detection probability above p.dot.min = ", p.dot.min, ".", call. = FALSE)
    }
    mask_data <- mask_data[detectable, , drop = FALSE]
  }
  z_mult <- stats::qnorm(1 - (1 - level)/2)
  output <- list()
  n_plots <- 0
  for(j in seq_along(term)){
    et <- effect.terms(fit, term[j], par)
    label <- paste0(par, ": ", et$label)
    plot.args <- list(...)
    surface <- length(et$vars) > 1 || map
    if(!surface && !is.null(et$levels)){
      ## Points with error bars.
      covariate <- et$vars
      eff <- term.effect(fit, term[j], et$levels, par = par)
      x <- seq_len(nrow(eff))
      show.se <- if(is.null(se)) TRUE else se
      lower <- eff$est - z_mult*eff$se
      upper <- eff$est + z_mult*eff$se
      col <- if(is.null(plot.args$col)) 1 else plot.args$col
      lwd <- if(is.null(plot.args$lwd)) 1 else plot.args$lwd
      pch <- if(is.null(plot.args$pch)) 16 else plot.args$pch
      plot.args[c("col", "lty", "lwd", "pch")] <- NULL
      if(!add){
        if(ask && n_plots > 0) ask.user.for.next.plot()
        n_plots <- n_plots + 1
        if(is.null(plot.args$xlab)) plot.args$xlab <- covariate
        if(is.null(plot.args$ylab)) plot.args$ylab <- label
        if(is.null(plot.args$ylim)) plot.args$ylim <- range(if(show.se) c(lower, upper) else eff$est)
        if(is.null(plot.args$xlim)) plot.args$xlim <- c(0.5, length(x) + 0.5)
        do.call(graphics::plot, c(list(x = x, y = eff$est, type = "n", xaxt = "n"), plot.args))
        graphics::axis(1, at = x, labels = as.character(eff[[covariate]]))
        graphics::abline(h = 0, lty = 3, col = "grey50")
      }
      if(show.se){
        bars <- eff$se > 0
        graphics::arrows(x[bars], lower[bars], x[bars], upper[bars], angle = 90, code = 3,
                         length = 0.05, col = col, lwd = lwd)
      }
      graphics::points(x, eff$est, pch = pch, col = col)
    } else if(!surface){
      ## A curve.
      covariate <- et$vars
      if(!is.null(plot.args$xlim)){
        xlim <- plot.args$xlim
      } else if(et$level == "mask"){
        xlim <- range(mask_data[[covariate]])
      } else {
        xlim <- range(et$var.summary[[covariate]])
      }
      eff <- term.effect(fit, term[j], seq(xlim[1], xlim[2], length.out = n), par = par)
      x <- eff[[covariate]]
      show.se <- if(is.null(se)) TRUE else se
      lower <- eff$est - z_mult*eff$se
      upper <- eff$est + z_mult*eff$se
      col <- if(is.null(plot.args$col)) 1 else plot.args$col
      lty <- if(is.null(plot.args$lty)) 1 else plot.args$lty
      lwd <- if(is.null(plot.args$lwd)) 1 else plot.args$lwd
      plot.args[c("col", "lty", "lwd")] <- NULL
      if(!add){
        if(ask && n_plots > 0) ask.user.for.next.plot()
        n_plots <- n_plots + 1
        if(is.null(plot.args$xlab)) plot.args$xlab <- covariate
        if(is.null(plot.args$ylab)) plot.args$ylab <- label
        if(is.null(plot.args$ylim)) plot.args$ylim <- range(if(show.se) c(lower, upper) else eff$est)
        do.call(graphics::plot, c(list(x = x, y = eff$est, type = "n"), plot.args))
      }
      if(show.se){
        if(shade){
          graphics::polygon(c(x, rev(x)), c(upper, rev(lower)), border = NA,
                            col = grDevices::adjustcolor(col, alpha.f = 0.25))
        } else {
          graphics::lines(x, upper, lty = 2, col = col, lwd = lwd)
          graphics::lines(x, lower, lty = 2, col = col, lwd = lwd)
        }
      }
      graphics::lines(x, eff$est, col = col, lty = lty, lwd = lwd)
    } else {
      ## A surface over space.
      if(et$level != "mask"){
        stop("Maps of effects of session- or trap-level covariates are not available.", call. = FALSE)
      }
      ## Points left out as unsuitable habitat, for unsuitable.col.
      bad_points <- NULL
      if(!is.null(newdata)){
        points <- as.data.frame(newdata)
        if(!all(c("x", "y") %in% names(points))) stop("'newdata' must include x and y.", call. = FALSE)
        ## Points in unsuitable habitat are left out as described for include.unsuitable: for
        ## all of the fit's definitions of unsuitable habitat, or only those that involve the
        ## covariates the effect depends on. Evaluating these needs their covariates in newdata.
        unsuitable <- fit$unsuitable
        if(include.unsuitable){
          unsuitable <- Filter(function(f) any(all.vars(f[[2]]) %in% et$vars), unsuitable)
        }
        if(length(unsuitable) > 0){
          bad <- unsuitable.points(unsuitable, points)
          bad_points <- points[bad, c("x", "y"), drop = FALSE]
          points <- points[!bad, , drop = FALSE]
          if(nrow(points) == 0) stop("All points in 'newdata' are in unsuitable habitat.", call. = FALSE)
        }
      } else {
        traps <- lapply(get.trap(fit), as.matrix)
        buffers <- lapply(get.mask(fit), attr, "buffer")
        if(all(et$vars %in% c("x", "y")) && is.null(p.dot.min) &&
           !any(vapply(buffers, is.null, logical(1)))){
          ## Pixels within the masks' buffers of the detectors. These include unsuitable
          ## habitat, which is not in the masks, but where the effect is still defined.
          xlim <- range(unlist(mapply(function(tr, b) range(tr[, 1]) + c(-b, b), traps, buffers)))
          ylim <- range(unlist(mapply(function(tr, b) range(tr[, 2]) + c(-b, b), traps, buffers)))
          grid <- expand.grid(x = seq(xlim[1], xlim[2], length.out = x.pixels),
                              y = seq(ylim[1], ylim[2], length.out = y.pixels))
          keep <- rep(FALSE, nrow(grid))
          for(s in seq_along(traps)){
            d2 <- outer(grid$x, traps[[s]][, 1], "-")^2 + outer(grid$y, traps[[s]][, 2], "-")^2
            keep <- keep | apply(d2, 1, min) <= buffers[[s]]^2
          }
          points <- grid[keep, , drop = FALSE]
        } else {
          ## Pixels that contain (detectable) mask points, with the covariates at the first such
          ## point in each, as covariates are only known at mask points.
          gx <- seq(min(mask_data$x), max(mask_data$x), length.out = x.pixels)
          gy <- seq(min(mask_data$y), max(mask_data$y), length.out = y.pixels)
          ix <- findInterval(mask_data$x, c(-Inf, (gx[-1] + gx[-x.pixels])/2, Inf))
          iy <- findInterval(mask_data$y, c(-Inf, (gy[-1] + gy[-y.pixels])/2, Inf))
          first <- !duplicated(cbind(ix, iy))
          points <- data.frame(x = gx[ix[first]], y = gy[iy[first]])
          for(v in setdiff(et$vars, c("x", "y"))) points[[v]] <- mask_data[[v]][first]
        }
      }
      eff <- term.effect(fit, term[j], points, par = par)
      xy <- setdiff(c("x", "y"), names(eff))
      if(length(xy) > 0) eff <- cbind(points[, xy, drop = FALSE], eff)
      if(is.null(unsuitable.col)) bad_points <- NULL
      ux <- sort(unique(c(eff$x, bad_points$x)))
      uy <- sort(unique(c(eff$y, bad_points$y)))
      show.se <- if(is.null(se)) FALSE else se
      surfaces <- if(show.se && !add) c("est", "se") else "est"
      for(k in surfaces){
        z <- matrix(NA, nrow = length(ux), ncol = length(uy))
        z[cbind(match(eff$x, ux), match(eff$y, uy))] <- eff[[k]]
        if(add){
          graphics::contour(ux, uy, z, add = TRUE, ...)
          next
        }
        if(ask && n_plots > 0) ask.user.for.next.plot()
        n_plots <- n_plots + 1
        args <- plot.args
        if(k == "est"){
          zmax <- max(abs(eff$est))
          if(is.null(args$zlim)) args$zlim <- c(-zmax, zmax)
          if(is.null(args$col)) args$col <- grDevices::hcl.colors(100, "Blue-Red 3")
          if(is.null(args$main)) args$main <- label
        } else {
          args$zlim <- NULL
          args$col <- grDevices::hcl.colors(100, "viridis")
          args$main <- paste("Standard error:", label)
        }
        if(is.null(args$xlab)) args$xlab <- "x"
        if(is.null(args$ylab)) args$ylab <- "y"
        if(is.null(args$asp)) args$asp <- 1
        do.call(fields::imagePlot, c(list(x = ux, y = uy, z = z), args))
        if(NROW(bad_points) > 0){
          z_bad <- matrix(NA, nrow = length(ux), ncol = length(uy))
          z_bad[cbind(match(bad_points$x, ux), match(bad_points$y, uy))] <- 1
          ## Drawn the same way as the surface, e.g., with useRaster.
          graphics::image(ux, uy, z_bad, col = unsuitable.col, add = TRUE, useRaster = isTRUE(args$useRaster))
        }
        draw.traps(do.call(rbind, lapply(get.trap(fit), as.matrix)), trap.plot)
      }
    }
    output[[term[j]]] <- eff
  }
  invisible(output)
}

## The design matrix for the parametric part of a model, for new data. Parametric terms do not
## depend on the data used to set up the model, except for the levels of factors, which
## get.DX.new.gam() handles.
param.design.new <- function(G_param, newdata){
  if(length(G_param$var.summary) == 0){
    matrix(1, nrow = nrow(newdata), ncol = 1)
  } else {
    get.DX.new.gam(G_param, newdata)
  }
}

## Design matrices for new data under the random-effects reparameterisation of a smooth, from
## mgcv's documentation for smooth2random().
##
## sm:   A smooth object.
## re:   The result of mgcv::smooth2random(sm, ..., type = 2).
## data: A data frame of covariates.
smooth2random.predict <- function(sm, re, data){
  X <- mgcv::PredictMat(sm, data)
  ## Transform to the random-effects parameterisation.
  if(!is.null(re$trans.U)) X <- X %*% re$trans.U
  X <- t(t(X) * re$trans.D)
  ## Reorder the columns according to the random-effects reordering.
  X[, re$rind] <- X[, re$pen.ind != 0]
  ## Reorder the penalty index in the same way.
  pen.ind <- re$pen.ind
  pen.ind[re$rind] <- pen.ind[pen.ind > 0]
  r <- list(rand = list(), Xf = X[, which(re$pen.ind == 0), drop = FALSE])
  for(i in seq_along(re$rand)){
    r$rand[[i]] <- X[, which(pen.ind == i), drop = FALSE]
  }
  r
}

## The design matrix for the mask-level part of an extended parameter's linear predictor, for new
## data: the columns of smooth.design() without the intercept, in the order used to fit the model.
mask.design.new <- function(gam.mask, newdata){
  if(is.null(gam.mask$smooth_info)){
    ## Fits from earlier versions of the package.
    return(get.DX.new.gam(gam.mask, newdata)[, -1, drop = FALSE])
  }
  d <- smooth.design(gam.mask$smooth_info, newdata)
  cbind(d$X[, -1, drop = FALSE], d$Z)
}

## The design matrix for the session- and trap-level part of an extended parameter's linear
## predictor, for new data, including the intercept, in the order used to fit the model.
non.mask.design.new <- function(gam.non.mask, newdata){
  if(is.null(gam.non.mask$smooth_info)){
    ## Fits from earlier versions of the package.
    return(get.DX.new.gam(gam.non.mask, newdata))
  }
  d <- smooth.design(gam.non.mask$smooth_info, newdata)
  cbind(d$X, d$Z)
}

## Removes the predicted random effects for penalised smooths from the output of coef(), vcov(),
## stdEr() or confint(). They are not parameters, so they are reported in the fit's re component
## instead. Internal callers that need them alongside the coefficients (e.g., to predict density,
## or to record bootstrap estimates) pass re = TRUE, which reaches this function through "...".
drop.re <- function(x, object, re = FALSE, ...){
  if(isTRUE(re) || is.null(object$smooth)) return(x)
  re_names <- object$output.tmb$re_names
  re_names <- c(re_names, paste0(re_names, "_link"))
  cl <- oldClass(x)
  if(is.list(x)){
    x[] <- lapply(x, drop.re, object = object)
  } else if(is.matrix(x)){
    keep <- !rownames(x) %in% re_names
    ## Covariance matrices lose columns as well as rows.
    if(identical(rownames(x), colnames(x))){
      x <- x[keep, keep, drop = FALSE]
    } else {
      x <- x[keep, , drop = FALSE]
    }
  } else {
    x <- x[!names(x) %in% re_names]
  }
  oldClass(x) <- cl
  x
}
