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
#' @export
fit.twostage <- function(fit, formula, session.df = NULL, family = "poisson", REML = TRUE, engine = c("glmmTMB", "mgcv"), ...){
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
  ## Second-stage model via glmmTMB.
  if(engine == "glmmTMB"){
    ## Sorting out variance-covariance matrix for the random effects.
    v.log.sd <- log(sqrt(diag(v.theta)))
    v.cor <- cov2cor(v.theta)[lower.tri(v.theta)]
    v.pars <- c(v.log.sd, put_cor(v.cor, input_val = "vec"))
    z.terms <- paste0("us(0 + ",
                      paste0("X", 1:n.pars, collapse = " + "),
                      " | dummy)")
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
    ## Updating formula to include the variance-propagation terms.
    full.formula <- update(formula, n ~ . + offset(full.offset) + XX)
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
      paraPen = list(XX = list(hess.theta, sp = 1)),
      family  = family,
      data    = df,
      ...)
  }
  ## Keeping the session-level covariate data, for predictions at the
  ## sessions used to fit the model.
  fit.varprop$session.df <- full.session.df
  class(fit.varprop) <- c("acre.twostage", class(fit.varprop))
  fit.varprop
}

#' Predict population density from covariates
#'
#' Predicts population density values based on covariates, including
#' for new sessions not present in the initial data set.
#'
#' @param object An object of class `acre.twostage`, returned by
#'   [`fit.twostage()`].
#' @param newdata An optional data frame with covariate values of
#'   sessions to predict for. If `NULL`, predictions will be returned
#'   for the sessions used to fit the model.
#' @param ... Further arguments passed to the prediction method of the
#'   package used to fit the model: [`mgcv::predict.gam()`] if
#'   `engine = "mgcv"`, or [`glmmTMB::predict.glmmTMB()`] if `engine =
#'   "glmmTMB"`. For example, `type = "response"` returns predicted
#'   density rather than log density, and `se.fit = TRUE` also returns
#'   standard errors.
#'
#' @export
predict.acre.twostage <- function(object, newdata = NULL, ...){
  ## Stripping off the acre.twostage class to access the prediction
  ## method from the package used to fit the model.
  fit.noclass <- object
  class(fit.noclass) <- class(fit.noclass)[-1]
  ## By default, predicting for the sessions used to fit the model.
  if (is.null(newdata)){
    newdata <- object$session.df
  }
  n.new <- nrow(newdata)
  ## Adding the variance propagation terms into the data frame. These
  ## are set to zero, along with the offset, so that predictions are
  ## of density, rather than expected numbers of detections.
  if (inherits(fit.noclass, "glmmTMB")){
    orig.frame <- fit.noclass$frame
    n.Xcols <- sum(startsWith(colnames(orig.frame), "X"))
    X.df <- data.frame(matrix(0, nrow = n.new, ncol = n.Xcols))
    full.newdata <- cbind(newdata, X.df, dummy = rep(1, n.new),
                          full.offset = rep(0, n.new))
  } else if (inherits(fit.noclass, "gam")){
    ## The variance propagation terms enter the gam() model as a
    ## single matrix covariate, 'XX'.
    n.Xcols <- ncol(fit.noclass$model$XX)
    full.newdata <- newdata
    full.newdata$XX <- matrix(0, nrow = n.new, ncol = n.Xcols)
    full.newdata$full.offset <- rep(0, n.new)
  } else {
    stop("Prediction is not implemented for models of class '", class(fit.noclass)[1], "'.")
  }
  pred <- predict(fit.noclass, newdata = full.newdata, ...)
  pred
}

#' @importFrom glmmTMB glmmTMB put_cor
#' @importFrom numDeriv grad
#' @importFrom mgcv gam
#' @importFrom stats coef cov2cor predict update vcov
NULL
