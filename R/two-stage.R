#' Fit a second-stage spatiotemporal density model
#'
#' Fits a model to estimate variation in density over space and time,
#' based on an initial conditional-likelihood SCR model fit.
#'
#' @param fit A conditional-likelihood SCR model fitted with either
#'   [`acre::fit.acre()`] or [`secr::secr.fit()`].
#' @param formula A formula for the density model using variables in
#'   `session.df`. The variable `session` is reserved for the session
#'   index (an integer), so `~ session` gives a linear trend across
#'   sessions and `~ factor(session)` gives each session its own
#'   level. See 'Details' for allowable terms.
#' @param session.df An optional data frame with a row for each
#'   session, containing session-level covariate data, over and above
#'   that provided to [`acre::fit.acre()`] or [`secr::secr.fit()`]
#'   when creating `fit`. If it contains a column `session`, it must
#'   be the session index, taking values 1, 2, and so on.
#' @param growth Logical. If `TRUE`, then `formula` models the log of
#'   the population growth rate between consecutive sessions, rather
#'   than log density. See 'Details'.
#' @param family Passed to the `family` argument of the model-fitting
#'   function, either [`glmmTMB::glmmTMB()`] or [`mgcv::gam()`].
#' @param REML Logical. If `TRUE`, then restricted maximum likelihood
#'   is used to fit the model. If `FALSE` then maximum likelihood is
#'   used when `engine = "glmmTMB"`, or `method = "GCV.Cp"` is used
#'   when `engine = "mgcv"` (generalised crossvalidation, or UBRE for
#'   families with known scale, such as Poisson). When `engine =
#'   "mgcv"`, a `method` argument passed through `...` takes
#'   precedence over `REML`.
#' @param engine The package used to fit the model, either `"glmmTMB"`
#'   or `"mgcv"`.
#' @param ... Further arguments to be passed to [`glmmTMB::glmmTMB()`]
#'   or [`mgcv::gam()`]. For example, `method` can be passed to
#'   [`mgcv::gam()`] to choose the smoothing parameter estimation
#'   method.
#'
#' @details
#'
#' If `growth = TRUE`, then density changes over time through growth
#' rates, using the parameterisation that [`secr::secr.fit()`] uses
#' with `details = list(Dlambda = TRUE)`. Density in the first session,
#' \eqn{D_1}, is a free parameter, and density in session \eqn{s > 1}
#' is \eqn{D_s = D_1 \lambda_2 \cdots \lambda_s}, where
#' \eqn{\lambda_t = D_t / D_{t - 1}} is the growth rate from session
#' \eqn{t - 1} to session \eqn{t}. The model for \eqn{\log(\lambda_t)}
#' is given by `formula`, using the covariates of session \eqn{t}, so
#' that, for example, `~ 1` gives a constant growth rate, `~
#' factor(session)` gives each growth rate its own parameter, and `~
#' s(session, k = 5)` gives a smooth growth rate over time. As in
#' secr, the basis functions of smooths (and the levels of factors) are
#' set up from the covariates of all sessions, including the first,
#' but the growth rate into the first session is not part of the
#' model. Any coefficients that this leaves redundant, such as the
#' intercept or one session's level for `~ factor(session)`, are
#' dropped. Penalised smooths are only
#' available with `engine = "mgcv"`, and further random effects are not
#' available with `growth = TRUE`. See [`predict.acre.twostage()`] for
#' predictions of density and growth rates.
#'
#' With `growth = TRUE`, the sessions must form a single time series
#' of the same population, in time order: session \eqn{t} must be the
#' next survey after session \eqn{t - 1}. This is not checked. For
#' example, sessions from several sites surveyed at the same time
#' cannot be used, because growth rates would be estimated between one
#' site and the next. The sessions do not need to be evenly spaced in
#' time, but each growth rate is for the whole interval from one
#' session to the next, however long it is, so with unequal intervals
#' it may be sensible to include the interval length as a covariate in
#' `formula`.
#'
#' @export
fit.twostage <- function(fit, formula, session.df = NULL, growth = FALSE, family = "poisson", REML = TRUE, engine = c("glmmTMB", "mgcv"), ...){
  engine <- match.arg(engine)
  ## Extracting required objects from an acre model fit.
  if(class(fit) %in% c("acre_tmb", "acre")){
    ## Number of sessions.
    n.sessions <- fit$n.sessions
    ## Getting session-level covariate data held in fit.
    orig.session.df <- fit$arg_input$session.cov
    ## Number of detected animals.
    n <- fit$output.tmb$dims$n.IDs
    ## Partial derivatives of log(ESA) with respect to model parameters.
    Z <- fit$esa_partial_derivatives
    ## Estimated ESAs.
    esa <- acre::esa(fit)$value
    ## Estimated variace-covariance matrix.
    v.theta <- vcov(fit, type = "linked")
    ## Number of parameters in the first-stage model.
    n.pars <- ncol(Z)
    ## Survey length.
    survey.length <- fit$args$survey.length
  }
  ## Extracting required objects from an secr model fit.
  if(class(fit) == "secr"){
    ## Number of sessions.
    n.sessions <- length(fit$capthist)
    ## Getting session-level covariate data held in fit.
    orig.session.df <- fit$sessioncov
    ## Number of detected animals.
    n <- sapply(fit$capthist, function(x) dim(x)[1])
    ## Partial derivatives of log(ESA) with respect to model
    ## parameters, approximated numerically.
    f <- function(pars, sessnum){
      log(secr::esa(fit, sessnum = sessnum, beta = pars)[1])
    }
    Z <- t(sapply(seq_len(n.sessions), function(s){
      grad(f, coef(fit)[, 1], sessnum = s)
    }))
    ## Estiamted ESAs.
    esa <- numeric(n.sessions)
    for(j in 1:n.sessions){
      esa[j] <- secr::esa(fit, sessnum = j)[1]
    }
    ## Estimated variace-covariance matrix.
    v.theta <- vcov(fit)
    ## Number of parameters inthe first-stage model.
    n.pars <- length(coef(fit)[, 1])
    ## Setting survey length to 1, because secr does not have this
    ## setting.
    survey.length <- rep(1, n.sessions)
  }
  ## Adding new session covariate data to the old one.
  if (is.null(orig.session.df)){
    if (is.null(session.df)){
      full.session.df <- data.frame(session = 1:n.sessions)
    } else {
      ## If no covariate data was provided to first-stage model, then
      ## we only have the data provided at the second stage.
      full.session.df <- session.df
    }
  } else {
    if (is.null(session.df)){
      ## If no covariate data was provided to the second-stage model,
      ## then we only have the data provided at the first stage.
      full.session.df <- orig.session.df
    } else {
      ## Identifying covariates with the same name in both data sets.
      same.cov.names <- names(orig.session.df) %in% names(session.df)
      ## Throw a warning and overwrite if there is a clash.
      for (i in names(orig.session.df)[same.cov.names]){
        if (any(!(orig.session.df[i] == session.df[i]))){
          warning(paste0("The covariate '", i, "' was provided to both first- and second-stage models, but they do not match. The covariate provided to the second-stage model, 'fit.twostage()', is being used."))
          orig.session.df[i] <- session.df[i]
        }
      }
      ## Covariates provided at the second stage, but not the first.
      new.covs <- session.df[!(names(session.df) %in% names(orig.session.df))]
      ## Putting together the original data frame, plus the new covariates.
      full.session.df <- data.frame(orig.session.df, new.covs)
    }
  }
  ## After all that, we make sure the reserved variable 'session' is
  ## the numeric session index, as in fit.acre(). Use
  ## factor(session) in the formula for a separate level per session.
  if (any(names(full.session.df) == "session")){
    if (!is.numeric(full.session.df$session) ||
        !isTRUE(all(full.session.df$session == 1:n.sessions))){
      stop("The variable 'session' is reserved for the session index, and must take the values 1, 2, ..., up to the number of sessions, in order.")
    }
  } else {
    full.session.df$session <- 1:n.sessions
  }
  ## Log ESAs.
  log.esa <- log(esa)
  ## Log survey lengths.
  log.sl <- log(survey.length)
  ## Offset.
  full.offset <- log.esa + log.sl
  ## Setting up the design matrix for the growth-rate model.
  if (growth){
    growth.info <- growth.setup(formula, full.session.df, engine)
  }
  ## Second-stage model via glmmTMB.
  if(engine == "glmmTMB"){
    ## Sorting out variance-covariance matrix for the random effects.
    v.log.sd <- log(sqrt(diag(v.theta)))
    v.cor <- cov2cor(v.theta)[lower.tri(v.theta)]
    v.pars <- c(v.log.sd, put_cor(v.cor, input_val = "vec"))
    z.terms <- paste0("us(0 + ",
                      paste0("X", 1:n.pars, collapse = " + "),
                      " | dummy)")
    if (growth){
      ## The linear predictor is log(D_1), plus the cumulative sums of
      ## the log growth rates, each with its own column.
      LX <- growth.info$LX
      colnames(LX) <- paste0(".g", seq_len(ncol(LX)))
      full.formula <- stats::as.formula(paste("n ~ 0 + .D1 +",
                                              paste(colnames(LX), collapse = " + "),
                                              "+", z.terms))
      Z.growth <- Z
      colnames(Z.growth) <- paste0("X", 1:n.pars)
      df <- data.frame(n = n, .D1 = 1, LX, Z.growth, dummy = factor(1), check.names = FALSE)
      has.random <- FALSE
    } else {
      ## Updating formula to include the variance-propagation terms.
      full.formula <- update(formula,
                             paste("n ~ . +", z.terms))
      ## Data frame including n, covariates, and variance-propagation
      ## variables.
      df <- data.frame(n = n, full.session.df, Z, dummy = factor(1))
      ## Sorting out fixed variance-covariance parameters and the map
      ## object, which varies depending on whether or not we have
      ## further random effects.
      has.random <- grepl("\\|", deparse(formula))
    }
    if(has.random){
      v.pars.start <- c(0, v.pars)  
      map.theta <- factor(c(1, rep(NA, length(v.pars))))  
    } else {
      v.pars.start <- v.pars
      map.theta <- factor(rep(NA, length(v.pars)))
    }
    ## Fitting the second-stage model with variance propagation.
    fit.varprop <- glmmTMB(
      formula = full.formula,
      offset = full.offset,
      start = list(theta = v.pars.start),
      map = list(theta = map.theta),
      family = family,
      data = df, 
      REML = REML,
      ...
    )
  }
  ## Second-stage model via mgcv.
  if(engine == "mgcv"){
    ## Data frame including n, covariates, and variance-propagation
    ## variables.
    df <- data.frame(n = n, full.session.df, full.offset = full.offset)
    df$XX <- Z
    ## Converting variance-covariance matrix to Hessian.
    hess.theta <- solve(v.theta)
    ## Penalties on the variance-propagation terms.
    para.pen <- list(XX = list(hess.theta, sp = 1))
    if (growth){
      ## The linear predictor is log(D_1), plus the cumulative sums of
      ## the log growth rates, which enter as a single matrix
      ## covariate, '.growth', penalised in the same way as the
      ## smooths in 'formula'.
      df <- data.frame(n = n, .D1 = rep(1, n.sessions), full.offset = full.offset,
                       check.names = FALSE)
      df$XX <- Z
      df$.growth <- growth.info$LX
      full.formula <- n ~ 0 + .D1 + .growth + offset(full.offset) + XX
      if (length(growth.info$S) > 0){
        para.pen$.growth <- c(growth.info$S, list(sp = rep(-1, length(growth.info$S))))
      }
    } else {
      ## Updating formula to include the variance-propagation terms.
      full.formula <- update(formula, n ~ . + offset(full.offset) + XX)
    }
    ## Wrapper so that a 'method' argument in '...' is passed to
    ## gam(), with the default set by 'REML'.
    fit.gam <- function(..., method = if (REML) "REML" else "GCV.Cp"){
      gam(..., method = method)
    }
    ## Fitting the second-stage model with variance propagation. The
    ## smoothing parameter for the variance-propagation penalty is
    ## fixed at 1, so that the penalty is exactly the inverse of the
    ## first-stage variance-covariance matrix; otherwise gam()
    ## estimates it.
    fit.varprop <- fit.gam(
      formula = full.formula,
      paraPen = para.pen,
      family  = family,
      data    = df,
      ...)
  }
  ## Keeping the session-level covariate data, for predictions at the
  ## sessions used to fit the model.
  fit.varprop$session.df <- full.session.df
  ## Number of variance-propagation terms, for predictions.
  fit.varprop$n.varprop <- n.pars
  ## Information for predictions from the growth-rate model.
  if (growth){
    fit.varprop$growth <- list(template = growth.info$template,
                               n.sessions = n.sessions)
  }
  class(fit.varprop) <- c("acre.twostage", class(fit.varprop))
  fit.varprop
}

#' Predict population density from covariates
#'
#' Predicts population density values based on covariates, including
#' for new sessions not present in the initial data set. For a model
#' fitted with `growth = TRUE`, also predicts growth rates between
#' sessions. The output takes the same form as that of
#' [`predict.acre()`].
#'
#' For a model fitted with `growth = TRUE`, density is only defined at
#' sessions, so to predict density the variable `session` in `newdata`
#' must be a whole number. The density of session \eqn{s} depends on
#' the growth rates of all sessions up to \eqn{s}: those for sessions
#' used to fit the model use the covariates used to fit the model, and
#' those for later sessions use the covariates in `newdata`, which
#' must then have a row for every session up to the last one
#' requested. The covariates in each row of `newdata` are used for the
#' growth rate into that row's session. The growth rate \eqn{\lambda_t
#' = D_t / D_{t - 1}} is a function of the covariates, so it can be
#' predicted at any value of `session` allowed by `formula`. For
#' example, for `formula = ~ s(session)`, predictions at non-integer
#' values of `session` trace out the fitted smooth. If `pars` is not
#' given and density cannot be predicted for `newdata` for this reason,
#' then only growth rates are returned, along with a message in place
#' of the density estimates.
#'
#' Standard errors on the response scale are calculated using the
#' delta method. Confidence intervals are calculated on the link
#' scale, and then back-transformed for the response scale.
#'
#' @param object An object of class `acre.twostage`, returned by
#'   [`fit.twostage()`].
#' @param newdata An optional data frame with covariate values of
#'   sessions to predict for. If `NULL`, predictions will be returned
#'   for the sessions used to fit the model (excluding the first, for
#'   growth rates).
#' @param pars A character vector containing any of `"D"`, for
#'   density, and `"lambda"`, for growth rates from the previous
#'   session. Growth rates are only available for models fitted with
#'   `growth = TRUE`. If `NULL`, all available parameters are returned.
#' @param type Either `"response"`, for density (or growth rates), or
#'   `"link"`, for log density (or log growth rates).
#' @param se.fit Logical. If `TRUE`, standard errors are returned.
#' @param confidence Logical. If `TRUE`, confidence intervals are
#'   returned.
#' @param level The confidence level for confidence intervals.
#' @param ... For S3 compatibility.
#'
#' @return A list of class `predict.acre`, with a component for each
#'   parameter in `pars`. Each is a data frame with a row for each row
#'   of `newdata`, and columns `Estimate`, then `StdError` if `se.fit =
#'   TRUE`, then `Lower` and `Upper` if `confidence = TRUE`.
#'
#' @export
predict.acre.twostage <- function(object, newdata = NULL, pars = NULL, type = "response",
                                  se.fit = TRUE, confidence = TRUE, level = 0.95, ...){
  stopifnot(length(type) == 1, type %in% c("link", "response"))
  growth <- object$growth
  available <- if (is.null(growth)) "D" else c("D", "lambda")
  pars.given <- !is.null(pars)
  if (!pars.given){
    pars <- available
  }
  if ("lambda" %in% pars && is.null(growth)){
    stop("Growth rates can only be predicted for models fitted with 'growth = TRUE'.")
  }
  if (!all(pars %in% available)){
    stop("Argument 'pars' only accepts ", paste0("'", available, "'", collapse = " and "),
         " for this model.")
  }
  ## The link function, for back-transformation.
  fit.noclass <- object
  class(fit.noclass) <- class(fit.noclass)[-1]
  link <- stats::make.link(stats::family(fit.noclass)$link)
  z <- stats::qnorm(1 - (1 - level)/2)
  output <- vector("list", length(pars))
  names(output) <- pars
  for (i in pars){
    ## By default, predicting for the sessions used to fit the model.
    nd <- newdata
    if (is.null(nd)){
      nd <- object$session.df
      if (i == "lambda"){
        nd <- nd[-1, , drop = FALSE]
      }
    }
    ## Density can't be predicted between sessions under growth-rate
    ## models, but growth rates can be, so a message is returned
    ## instead unless density has been asked for explicitly.
    if (!pars.given && i == "D" && !is.null(growth) &&
        (is.null(nd$session) || !is.numeric(nd$session) || any(nd$session != round(nd$session)))){
      output[[i]] <- paste0("Estimates not provided, because density is only defined at sessions for ",
                            "models fitted with 'growth = TRUE', and 'session' in 'newdata' ",
                            "does not only take whole-number values.")
      next
    }
    lp <- twostage.link.predict(object, nd, i)
    out <- data.frame(Estimate = if (type == "link") lp$fit else link$linkinv(lp$fit))
    if (se.fit){
      out$StdError <- if (type == "link") lp$se else abs(link$mu.eta(lp$fit)) * lp$se
    }
    if (confidence){
      lower <- lp$fit - z*lp$se
      upper <- lp$fit + z*lp$se
      if (type == "response"){
        lower <- link$linkinv(lower)
        upper <- link$linkinv(upper)
      }
      out$Lower <- lower
      out$Upper <- upper
    }
    output[[i]] <- out
  }
  class(output) <- "predict.acre"
  output
}

## Predictions on the link scale, and their standard errors, from a
## two-stage model.
##
## object:  An object of class acre.twostage.
## newdata: A data frame of covariates.
## par:     Either "D" or "lambda".
##
## Returns a list with components 'fit' and 'se', both vectors.
twostage.link.predict <- function(object, newdata, par){
  ## Stripping off the acre.twostage class to access the prediction
  ## method from the package used to fit the model.
  fit.noclass <- object
  class(fit.noclass) <- class(fit.noclass)[-1]
  if (!inherits(fit.noclass, c("glmmTMB", "gam"))){
    stop("Prediction is not implemented for models of class '", class(fit.noclass)[1], "'.")
  }
  growth <- object$growth
  n.new <- nrow(newdata)
  ## For growth-rate models, the data frame holds the columns for
  ## log(D_1) and the (cumulative sums of) log growth rates.
  if (!is.null(growth)){
    if (par == "D"){
      LX <- growth.design.D(object, newdata)
      D1 <- rep(1, n.new)
    } else {
      LX <- growth.design(growth$template, newdata)
      D1 <- rep(0, n.new)
    }
  }
  ## Adding the variance propagation terms into the data frame. These
  ## are set to zero, along with the offset, so that predictions are
  ## of density, rather than expected numbers of detections.
  n.Xcols <- object$n.varprop
  if (inherits(fit.noclass, "glmmTMB")){
    if (is.null(n.Xcols)){
      ## Fits from earlier versions of the package.
      n.Xcols <- sum(startsWith(colnames(fit.noclass$frame), "X"))
    }
    X.df <- data.frame(matrix(0, nrow = n.new, ncol = n.Xcols))
    if (is.null(growth)){
      full.newdata <- cbind(newdata, X.df)
    } else {
      colnames(LX) <- paste0(".g", seq_len(ncol(LX)))
      full.newdata <- data.frame(.D1 = D1, LX, X.df, check.names = FALSE)
    }
    full.newdata$dummy <- rep(1, n.new)
    full.newdata$full.offset <- rep(0, n.new)
  } else {
    ## The variance propagation terms enter the gam() model as a
    ## single matrix covariate, 'XX'.
    if (is.null(n.Xcols)){
      n.Xcols <- ncol(fit.noclass$model$XX)
    }
    if (is.null(growth)){
      full.newdata <- newdata
    } else {
      full.newdata <- data.frame(.D1 = D1, check.names = FALSE)
      full.newdata$.growth <- LX
    }
    full.newdata$XX <- matrix(0, nrow = n.new, ncol = n.Xcols)
    full.newdata$full.offset <- rep(0, n.new)
  }
  pred <- predict(fit.noclass, newdata = full.newdata, type = "link", se.fit = TRUE)
  list(fit = as.vector(pred$fit), se = as.vector(pred$se.fit))
}

## Sets up the growth-rate model for fit.twostage().
##
## formula:    The formula for the log growth rates.
## session.df: Session-level covariates, with a row for each session.
## engine:     The package used to fit the model.
##
## Returns a list with the template model (see growth.template()), the
## matrix LX, which multiplies the growth-rate coefficients to give
## log(D_s) - log(D_1) for each session s, and a list of penalty
## matrices for these coefficients.
growth.setup <- function(formula, session.df, engine){
  n.sessions <- nrow(session.df)
  if (n.sessions < 2){
    stop("Growth rates can only be modelled with two or more sessions.")
  }
  if (any(grepl("|", deparse(formula), fixed = TRUE))){
    stop("Random effects of the form (... | ...) are not available with 'growth = TRUE'. For random effects on growth rates, use engine = \"mgcv\" with a smooth such as s(x, bs = \"re\").")
  }
  ## As in secr, the basis functions and factor levels are set up from
  ## the covariates of all sessions, but growth rates are into
  ## sessions 2, 3, ..., so only the rows for these sessions are used.
  template <- growth.template(formula, session.df)
  X <- growth.design(template, session.df[-1, , drop = FALSE])
  ## Without the first session, some columns may be redundant (e.g.,
  ## for factor(session), the intercept is the sum of the indicators
  ## for sessions 2, 3, ...), so only a set of linearly independent
  ## columns is kept.
  X.qr <- qr(X)
  keep <- sort(X.qr$pivot[seq_len(X.qr$rank)])
  template$growth.keep <- keep
  X <- X[, keep, drop = FALSE]
  ## Penalty matrices for the penalised smooths, padded out to cover
  ## all coefficients, before dropping the redundant ones.
  n.coef <- length(coef(template))
  S <- list()
  for (sm in template$smooth){
    if (!isTRUE(sm$fixed)){
      if (engine == "glmmTMB"){
        stop("Penalised smooths are not available with 'growth = TRUE' and engine = \"glmmTMB\". Use engine = \"mgcv\", or fix the degrees of freedom of the smooth with 'fx = TRUE'.")
      }
      ind <- sm$first.para:sm$last.para
      for (Sj in sm$S){
        S.full <- matrix(0, n.coef, n.coef)
        S.full[ind, ind] <- Sj
        S.full <- S.full[keep, keep, drop = FALSE]
        if (any(S.full != 0)){
          S[[length(S) + 1]] <- S.full
        }
      }
    }
  }
  list(template = template, LX = growth.cumsum(session.df$session) %*% X, S = S)
}

## A gam() model of the growth-rate formula, set up from the
## covariates used to fit the model, so that the design matrix for any
## covariate values can be obtained with predict(..., type =
## "lpmatrix"), with the same basis functions and factor levels. The
## response and coefficients are meaningless.
growth.template <- function(formula, data){
  data$.y <- seq_len(nrow(data))
  formula <- update(formula, .y ~ .)
  G <- mgcv::gam(formula, data = data, fit = FALSE)
  sp <- if (length(G$sp) > 0) rep(1, length(G$sp)) else NULL
  suppressWarnings(mgcv::gam(formula, data = data, sp = sp))
}

## The design matrix for the log growth rates, for new data.
growth.design <- function(template, newdata){
  X <- predict(template, newdata = newdata, type = "lpmatrix")
  attr(X, "model.offset") <- NULL
  X <- unname(X)
  ## Keeping only the linearly independent columns; see growth.setup().
  if (!is.null(template$growth.keep)){
    X <- X[, template$growth.keep, drop = FALSE]
  }
  X
}

## A matrix with a row for each session in 'session', and a column for
## each of sessions 2, 3, ..., max(session), with an element of 1 if
## the growth rate into the column's session contributes to the row's
## session's density, and 0 otherwise.
growth.cumsum <- function(session){
  n.cols <- max(c(session, 1)) - 1
  outer(session, seq_len(n.cols) + 1, ">=") * 1
}

## The design matrix for log(D_s) - log(D_1), for new data. See
## predict.acre.twostage() for how covariates are chosen.
growth.design.D <- function(object, newdata){
  template <- object$growth$template
  n.sessions <- object$growth$n.sessions
  s <- newdata$session
  if (is.null(s)){
    stop("The variable 'session' must be in 'newdata' to predict density from a model fitted with 'growth = TRUE'.")
  }
  if (!is.numeric(s) || any(s < 1) || any(s != round(s))){
    stop("Density is only defined at sessions for models fitted with 'growth = TRUE', so 'session' in 'newdata' must take values 1, 2, ..., and so on. To predict growth rates between sessions, use pars = \"lambda\".")
  }
  max.s <- max(s)
  ## Covariates for the growth rate into each of sessions 2, 3, ...,
  ## max.s: from the data used to fit the model, and then from
  ## 'newdata' beyond the last session used to fit the model.
  path <- object$session.df[-1, , drop = FALSE]
  path <- path[path$session <= max.s, , drop = FALSE]
  if (max.s > n.sessions){
    vars <- unique(c("session", names(template$var.summary)))
    missing.vars <- setdiff(vars, names(newdata))
    if (length(missing.vars) > 0){
      stop("The covariate(s) ", paste(missing.vars, collapse = ", "), " must be in 'newdata'.")
    }
    future <- unique(newdata[s > n.sessions, vars, drop = FALSE])
    needed <- (n.sessions + 1):max.s
    if (!setequal(future$session, needed) || anyDuplicated(future$session)){
      stop("To predict density beyond the sessions used to fit the model, 'newdata' must have one set of covariate values for each of sessions ", n.sessions + 1, " to ", max.s, ".")
    }
    path <- rbind(path[, vars, drop = FALSE], future[order(future$session), , drop = FALSE])
  }
  X.path <- if (nrow(path) > 0) growth.design(template, path) else NULL
  ## Growth rates up to, but not including, each row's session.
  LX <- matrix(0, nrow = length(s), ncol = length(template$growth.keep))
  if (max.s > 2){
    LX <- growth.cumsum(s - 1) %*% X.path[seq_len(max.s - 2), , drop = FALSE]
  }
  ## The growth rate into each row's session, using that row's
  ## covariates.
  later <- s > 1
  if (any(later)){
    LX[later, ] <- LX[later, , drop = FALSE] + growth.design(template, newdata[later, , drop = FALSE])
  }
  LX
}

#' @importFrom glmmTMB glmmTMB put_cor
#' @importFrom numDeriv grad
#' @importFrom mgcv gam
#' @importFrom stats coef cov2cor predict update vcov
NULL
