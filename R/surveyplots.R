#' Plot the detection function
#'
#' @param fit an object generated from the model fitting function [fit.acre] or
#'            the bootstrap process [boot.acre].
#' @param newdata data.frame; contains any covariates that will be used for all extended parameters (if not be skipped)
#' @param skip.extend.param character; skip extended parameter, for skipped extended parameters,
#'                          use its intercept as the value for this parameter
#' @param xlim a numeric vector with two elements as the range of x-axis.
#' @param ylim a numeric vector with two elements as the range of y-axis.
#' @param main a string as the main title of the plot.
#' @param xlab a string as the sub-title of x-axis.
#' @param ylab a string as the sub-title of y-axis.
#' @param col a string or a numeric vector indicates the color of the plotted line.
#' @param add a logical value indicates whether to add the lines into the existing plot.
#' @param ... otlp
#' @keywords internal
show.detfn <- function(fit, newdata = NULL, skip.extend.param = NULL, xlim = NULL, ylim = NULL,
                       main = NULL, xlab = NULL, ylab = NULL, col = NULL, add = FALSE, ...){

  det_fn <- get.detfn(fit)
  
  if(is.null(xlab)) xlab <- "Distance"
  if(is.null(ylab)) {
    if(det_fn == 'ss') ylab <- "E(ss)"
    if(det_fn != 'ss') ylab <- "Detection probability"
  }
  
  ## Get some essential components from the output.
  param_name <- get.param.og(fit)
  param_name <- param_name[-which(param_name == 'D')]
  data_param <- get.data.param(fit)
  par_extend_name <- get.par.extend.name(fit)
  param_values <- get.coef(fit)
  ss_link <- get.ss.link(fit)
  
  ## Deal with xlim; the values will be used as the x-axis (distances).
  if (is.null(xlim)){
    buffer <- get.buffer(fit)
    ## The function get.buffer() returns a vector of length n.sessions,
    ## and if the buffer for a session is not provided, the corresponding element is zero.
    if (!any(buffer == 0)){
      x.max <- max(buffer)
    } else {
      x.max <- max(get.dist.theta(fit)$dx)
    }
    xlim <- c(0, x.max)
  }
  dists <- seq(xlim[1], xlim[2], length.out = 1000)
  
  ## Deal with skipped extended parameters and newdata.
  
  if(is.null(newdata) & !is.null(skip.extend.param)){
    if(!all(skip.extend.param == par_extend_name[-which(par_extend_name == 'D')])){
      warning('No new data of covariates provided, all extended parameters will be skipped.')
    }
  }
  
  ## If no newdata are assigned, skip all extended parameters.
  if(is.null(newdata) & is.null(skip.extend.param)){
    if(length(par_extend_name) > 0){
      message('No new data of covariates provided, only the intercept will be used for all extended parameters.')
      skip.extend.param <- par_extend_name
    }
  }
  
  
  ## Set the values of all the detection function parameters.
  det_param_input <- vector('list', length(param_name))
  names(det_param_input) <- param_name
  
  for(i in param_name){
    ## Get the basic information for this parameter.
    tem <- data_param[which(data_param$par == i),]
    link <- tem$link
    n_col_full <- tem$n_col_full
    n_col_mask <- tem$n_col_mask
    
    values <- param_values[[i]]
    
    if((i %in% par_extend_name) & (!i %in% skip.extend.param)){
      gam <- get.gam(fit, i)
      det_param_input[[i]] <- get.extended.par.value(gam, n_col_full, n_col_mask, values, newdata)
    } else {
      det_param_input[[i]] <- values[1]
    }
    
    ## Use 'link' to back-transform the parameter's value.
    
    det_param_input[[i]] <- unlink.fun(link = link, value = det_param_input[[i]])
    
    names(det_param_input[[i]]) <- NULL
  }
  
  ## Be careful: each component of det_param_input may have a different length,
  ## but as.data.frame() will automatically resolve this.
  tem <- as.data.frame(det_param_input)
  n_lines <- nrow(tem)
  for(i in param_name) det_param_input[[i]] <- tem[, i]
  
  probs <- vector('list', n_lines)
  tem_det_par <- vector('list', length(param_name))
  names(tem_det_par) <- param_name
  
  for(i in 1:n_lines){
    ## Extract the i'th value of each parameter from det_param_input.
    for(j in param_name) tem_det_par[[j]] <- det_param_input[[j]][i]
    probs[[i]] <- det.prob(det_fn, tem_det_par, dists, ss_link)
  }
  
  ## Determine ylim based on all the probability values.
  if(is.null(ylim)){
    if(det_fn != 'ss'){
      ylim <- c(0, 1)
    } else {
      tem <- do.call('c', probs)
      ylim <- range(tem)
    }
  }
  
  if(is.null(col)){
    col <- 1:n_lines
  } else {
    col <- rep(col, length = n_lines)
  }
  
  if (!add){
    plot.new()
    plot.window(xlim = xlim, ylim = ylim, xaxs = 'i', yaxs = "r")
    title(main = "Detection function")
    axis(1)
    axis(2)
    box()
    if(det_fn != 'ss') abline(h = c(0, 1), col = "lightgrey")
    title(main = main, xlab = xlab, ylab = ylab)
  }
  
  for(i in 1:n_lines){
    lines(dists, probs[[i]], col = col[i], ...)
  }
  
}





#' Plotting an estimated density surface
#' 
#' Plots density surface estimated by a model fitted with the function [fit.acre]
#'
#' @param fit an object generated from the model fitting function
#'   "fit.acre()" or the bootstrap process "boot.acre()".
#' @param session The session with the detector array and invidual(s)
#'   to be plotted. Ignored if the `newdata` argument is provided.
#' @param newdata A data frame including new mask points and
#'   covariate values, from which to estimate and plot density
#'   estimates for. This allows, for example, estimates to be provided
#'   for new regions not included in the mask used to fit the
#'   model. Two columns, named `x` and `y`, must be included,
#'   providing the x- and y-coordinates of the new mask
#'   points. Additional columns must provide the covariates used to
#'   fit the model.
#' @param show.cv Logical. If true, the CV of the density estimate is
#'   plotted rather than the estimate itself. At present, this will
#'   only work if `newdata` is also provided.
#' @param D.cov (Still to write)
#' @param x.pixels (Still to write)
#' @param y.pixels (Still to write)
#' @param zlim A numeric vector of length 2, giving the range of the
#'   density contours
#' @param scale By default, density is in animals per hectare. The
#'   plotted values are multiplied by this argument, allowing for
#'   user-specified units. For example, setting `scale = 100` results
#'   in densities plotted as animals per square kilometre.
#' @param plot.contours Logical, if `TRUE`, contours are plotted.
#' @param add a logical value indicates whether to add the lines into
#'   the existing plot
#' @param arg.col A numeric value, indicating the number of levels to
#'   stretch the color over
#' @param trap.plot (Still to write)
#' @param ... (Still to write)
#' @inheritParams show.detfn
#' @inheritParams read.acre
#' @keywords internal
show.Dsurf <- function(fit, session = NULL, show.cv = FALSE, newdata = NULL, D.cov = NULL, xlim = NULL, ylim = NULL,
                        x.pixels = 50, y.pixels = 50, zlim = NULL, scale = 1, plot.contours = FALSE,
                        add = FALSE, convert.loc2mask= NULL, arg.col = 100, trap.plot = TRUE, ...){
  
  if (isTRUE(fit$CL)) {
    stop("Density surfaces are not available for conditional-likelihood fits.")
  }
  
  pred <- D.predict.for.plot(fit, session.select = ifelse(is.null(session), 1, session), 
                            newdata = newdata, D.cov = D.cov, xlim = xlim, ylim = ylim,
                            x.pixels = x.pixels, y.pixels = y.pixels, se.fit = show.cv,
                            convert.loc2mask= convert.loc2mask)

  mask <- as.matrix(pred[, c('x', 'y')])
  if(!show.cv){
    D.mask <- pred[,'est']
  } else {
    D.mask <- pred[,'std'] / pred[,'est']
  }
  
  if (is.null(xlim)){
    xlim <- range(mask[, 'x'])
  }
  if (is.null(ylim)){
    ylim <- range(mask[, 'y'])
  }
  

  unique.x <- sort(unique(mask[, 1]))
  unique.y <- sort(unique(mask[, 2]))
  z <- squarify(mask, D.mask)
  

  if(!show.cv){
    z <- scale*z
  }
  
  if (is.null(zlim)){
    zlim <- c(0, max(z, na.rm = TRUE))
  }
  z[z > zlim[2]] <- zlim[2]
  levels <- pretty(zlim, 10)

  ## pal <- colorRampPalette(c("lightblue", "orange"))

  if (!add){
    fields::imagePlot(x = unique.x, y = unique.y, z = z, zlim = zlim, 
                      col = faded.virdis(arg.col, min.alpha = 1),
                       asp = 1, xlim = xlim, ylim = ylim, xlab = "x", ylab = "y", legend.width = 2,
                       main = "Density surface", legend.shrink = 1)
  } else {
    image(x = unique.x, y = unique.y, z = z, zlim = zlim, 
                       col = faded.virdis(arg.col, min.alpha = 0.65), add = TRUE, legend.width = 2.5)
  }
  
  if (plot.contours){
    suppressWarnings(contour(x = unique.x, y = unique.y, z = z, levels = levels,
            drawlabels = TRUE, add = TRUE, asp = 1))
  }

  ## The detectors for the session shown, on top of the surface and contours.
  draw.traps(get.trap(fit)[[ifelse(is.null(session), 1, session)]], trap.plot)

  invisible(pred)
}


## Draws detectors on a plot.
##
## traps:     A matrix or data frame of the detectors' coordinates, x and y.
## trap.plot: TRUE to draw them with crosses, FALSE not to draw them, or a list of arguments for
##            points(), e.g., list(col = "red", pch = 16), which replace the defaults.
draw.traps <- function(traps, trap.plot = TRUE){
  if(isFALSE(trap.plot)) return(invisible(NULL))
  if(!isTRUE(trap.plot) && !is.list(trap.plot)){
    stop("'trap.plot' must be TRUE, FALSE, or a list of arguments for points().", call. = FALSE)
  }
  args <- utils::modifyList(list(col = 1, pch = 4, lwd = 2), if(is.list(trap.plot)) trap.plot else list())
  traps <- as.matrix(traps)
  do.call(graphics::points, c(list(x = traps[, 1], y = traps[, 2]), args))
  invisible(NULL)
}


#' @rdname plot.acre
#' @export
plot.acre.data <- function(x, type = NULL, call.id = NULL, animal.id = NULL,
                           session = NULL, ...){
  
  extra_args <- list(...)
  ask <- extra_args$ask
  if(is.null(ask)) ask <- TRUE
  xlim <- extra_args$xlim
  ylim <- extra_args$ylim
  
  if(is.null(type)) stop('argument "type" is needed, which should be either "survey", "capt" or "covariates".')
  n.sessions <- length(x$traps)
  if(!(type %in% c('survey', 'capt', 'covariates'))) stop('invalid input for "type", which should be either "survey", "capt" or "covariates".')
  ################################################################################################
  if(type == 'survey'){
    session_supplied <- !is.null(session)
    if(is.null(session)){
      session <- 1
    }
    
    stopifnot(session <= n.sessions)
    
    masks <- get.mask.from.data(x)[[session]]
    
    if(is.null(extra_args$pch_mask)) pch_mask <- "." else pch_mask <- extra_args$pch_mask
    if(is.null(extra_args$pch_trap)) pch_trap <- 16 else pch_trap <- extra_args$pch_trap
    if(is.null(extra_args$col_mask)) col_mask <- 8 else col_mask <- extra_args$col_mask
    if(is.null(extra_args$col_trap)) col_trap <- "red" else col_trap <- extra_args$col_trap
    if(is.null(extra_args$cex_mask)) cex_mask <- 2 else cex_mask <- extra_args$cex_mask
    if(is.null(extra_args$cex_trap)) cex_trap <- 1 else cex_trap <- extra_args$cex_trap
    
    plot(masks, pch = pch_mask, cex = cex_mask, asp = 1, col = col_mask)
    points(get.trap.from.data(x)[[session]], pch = pch_trap, col = col_trap, cex = cex_trap)
    title(main = paste0("session: ", session))
  }
  ################################################################################################
  if(type == 'capt'){
    ## When session is not assigned, plot all capture histories by default.
    if(is.null(session)) session <- 0
    stopifnot(session <= n.sessions)
    
    ## For this "type", the argument cex (cex_det) is used to control the traps' symbol,
    ## and the cex of the circle used to show the activated traps (cex_capt) should always be cex_det + 2,
    ## in order to cover the symbol of detectors.
    if(is.null(extra_args$cex)){
      cex_det <- 3
      cex_capt <- 5
    } else {
      cex_det <- extra_args$cex
      if(cex_det > 7){
        warning("The size of symbol of traps might be too big to show other information properly.")
      }
      cex_capt <- extra_args$cex + 2
    } 
    
    ## Get the capture history from the data.
    ## Be careful: in this function, animal_ID and ID will be
    ## converted to successive natural numbers.
    capt <- get.capt.for.plot(x)
    c_names <- colnames(capt)
    if("bearing" %in% c_names) is.bearing <- TRUE else is.bearing <- FALSE
    if("dist" %in% c_names) is.dist <- TRUE else is.dist <- FALSE
    if("ss" %in% c_names) is.ss <- TRUE else is.ss <- FALSE
    if("toa" %in% c_names) is.toa <- TRUE else is.toa <- FALSE
    if("animal_ID" %in% c_names) animal.model <- TRUE else animal.model <- FALSE

    ## When the animal ID or call ID equals zero, it means all detections.
    if(any(!is.null(animal.id), !is.null(call.id)) & session == 0){
      session <- 1
    }
    
    if(animal.model){
      if(is.null(animal.id)){
        a_id <- 0
        ## We cannot plot with a call ID but without animal_ID.
        if(!is.null(call.id)) stop("Please provide information about animal_ID.")
      } else {
        a_id <- animal.id
        stopifnot(length(a_id) == 1)
      }
    }
    
    if(is.null(call.id)){
      c_id <- 0
    } else {
      c_id <- call.id
    } 

    t_list <- get.trap.from.data(x)
    m_list <- get.mask.from.data(x)
    ##################################################################################
    ## If session is 0, plot all sessions: create a vector of sessions to plot.
    if(session == 0) session <- seq(n.sessions)
    
    for(s in session){
      traps <- as.data.frame(t_list[[s]])
      masks <- m_list[[s]]
      buffer <- attr(masks, 'buffer')
      masks <- as.data.frame(masks)
      capt_session <- subset(capt, capt$session == s)
      
      if(animal.model){
        if(a_id != 0){
          capt_session <- subset(capt_session, capt_session$animal_ID %in% a_id)
          if(all(c_id != 0)){
            capt_session <- subset(capt_session, capt_session$ID %in% c_id)
          }
        }
        keys <- paste(capt_session$animal_ID, capt_session$ID)
      } else {
        if(all(c_id != 0)){
          capt_session <- subset(capt_session, capt_session$ID %in% c_id)
        }
        keys <- capt_session$ID
      }
      
      if(length(keys) > 0){
      
      u_keys <- unique(keys)
      
      ## Because the xlim and ylim arguments should work for each session, we cannot override "xlim" or "ylim",
      ## so we create 2 temporary variables, xlim_plot and ylim_plot, for each session.
      if(is.null(xlim)){
        xlim_plot <- range(masks$x)
      } else {
        xlim_plot <- xlim
      }
      
      if(is.null(ylim)){
        ylim_plot <- range(masks$y)
      } else {
        ylim_plot <- ylim
      }
      
      ## Plot calls one by one.
      for(k in u_keys){
        i_k <- which(keys == k)
        one_call <- capt_session[i_k,,drop = FALSE]
        
        ## Base plot (mask).
        plot(NA, xlim = xlim_plot, ylim = ylim_plot, asp = 1, 
             xlab = "x", ylab = "y")
        
        ## Add title.
        if(animal.model){
          plot_title <- paste0("session: ",s, ", animal ID: ", one_call$animal_ID[1],
                              ", call ID: ", one_call$ID[1])
        } else {
          plot_title <- paste0("session: ",s, ", call ID: ", one_call$ID[1])
        }
        
        title(main = plot_title)
        
        ## Add traps.
        points(x = traps[,1], y = traps[,2], cex = 1.2, col = "red", 
               lwd = 1.5, pch = 4)
        
        ## Circle active traps.
        activated_traps <- traps[one_call$trap,]
        points(x = activated_traps[,1], y = activated_traps[,2], 
               cex = 2, col = "red", lwd = 1.5, pch = 1)
        
        if(is.bearing){
          if(is.dist){
            arrow_len <- one_call$dist
          } else {
            if(is.null(extra_args$arrow_len)) arrow_len <- 0.382 * buffer else arrow_len <- extra_args$arrow_len
          }
          sinb <- sin(one_call$bearing)*arrow_len
          cosb <- cos(one_call$bearing)*arrow_len
          
          arrows.df <- data.frame(
            x = activated_traps[, 1],
            y = activated_traps[, 2],
            xend = activated_traps[, 1] + sinb,
            yend = activated_traps[, 2] + cosb
          )
          
          ## Remove any NA bearing captures.
          arrows.df <- arrows.df[complete.cases(arrows.df), ]
          
          arrows(arrows.df$x, arrows.df$y, arrows.df$xend, arrows.df$yend, col="red", lwd = 1.5, length = 0.07)
          ## plot_one_call = plot_one_call +
          ##   geom_segment(data = activated_traps, mapping = aes(x = activated_traps$x, y = activated_traps$y,
          ##                                                    xend = activated_traps$x + sin(one_call$bearing) * arrow_len,
          ##                                                    yend = activated_traps$y + cos(one_call$bearing) * arrow_len),
          ##                arrow = arrow(length = unit(0.02, "npc")), colour = "blue")
          
        } else if(is.dist){
          if(is.null(extra_args$circle_acc)) npoints <- 50 else npoints <- extra_args$circle_acc
          ## Generate circle points.
          data_cir <- circle.fun(centre = activated_traps, r = one_call$dist, npoints = npoints)
          
          ## Plot distance circle around each trap.
          for (i in unique(data_cir$cir_index)) {
            cir <- subset(data_cir, data$cir$cir_index == i)
            polygon(cir$x, cir$y,
                    border = "red",
                    col = NA,
                    lwd = 0.5,
                    lty = "dashed")
          }
        } 
        
        if (is.toa) {
          toa_order <- rank(one_call$toa, ties.method = "min")
          ## Annotate traps.
          text(activated_traps[, "x"] + 1, activated_traps[, "y"] - 1, labels = toa_order,
               col = "black", cex = 0.6, adj = c(0, 1))
        }
        
        if (ask) {
          ## Make sure we only ask if we are plotting more than one plot
          ## and it is not the last plot in the list.
          if (length(u_keys) > 1 && !(k == u_keys[[length(u_keys)]] & s == session[length(session)])) {
            ask.user.for.next.plot()
          }
        }
      }
      }
      ## End of session s.
    }
  ## End of type "capt".
  }
  

  ################################################################################################

  if(type == 'covariates'){
    if(is.null(session)){
      session <- 1
    }
    
    masks <- as.data.frame(get.mask.from.data(x)[[session]])
    masks$mask <- seq(nrow(masks))
    
    if(is.null(xlim)) xlim <- range(masks[, 'x'])
    if(is.null(ylim)) ylim <- range(masks[, 'y'])
    
    masks <- subset(masks, masks$x <= xlim[2] & masks$x >= xlim[1] & masks$y <= ylim[2] & masks$y >= ylim[1])
    
    masks_mat <- as.matrix(masks[, c('x', 'y'), drop = FALSE])
    D_cov_for_model <- x$par.extend$data$mask

    
    if(is.null(D_cov_for_model)){
      stop('There is no location related covariates, nothing to plot.')
    }
    
    
    D_cov_for_model <- D_cov_for_model[D_cov_for_model$session == session,
                                      -which(colnames(D_cov_for_model) == 'session')]
    
    if (!is.null(extra_args$select_cov)) {
      D_cov_for_model <- D_cov_for_model[,which(colnames(D_cov_for_model) %in% c(extra_args$select_cov, "mask"))]
    }
    
    D_cov_for_model <- merge(D_cov_for_model, masks, by = 'mask', all = FALSE)
    D_cov_for_model <- D_cov_for_model[order(D_cov_for_model$mask),]
    D_cov_for_model <- D_cov_for_model[, -which(colnames(D_cov_for_model) == 'mask')]

    cov_list <- colnames(D_cov_for_model)
    cov_list <- cov_list[-which(cov_list == 'x' | cov_list == 'y')]

    if (!is.null(extra_args$cov_names)){
        cov_list <- cov_list[which(cov_list %in% extra_args$cov_names)]
    }
    
    unique.x <- sort(unique(masks[, 'x']))
    unique.y <- sort(unique(masks[, 'y']))
    
    if(is.null(extra_args$arg.col)) arg.col <- 100 else arg.col <- extra_args$arg.col
    
    if(is.null(extra_args$plot.contours)){
        plot.contours <- FALSE
    } else {
        plot.contours <- extra_args$plot.contours
    }
    
    for(i in cov_list){
      if(is(D_cov_for_model[[i]], 'numeric')){
        
        z <- squarify(masks_mat, D_cov_for_model[[i]])
        zlim <- range(z, na.rm = TRUE)
        
        fields::imagePlot(x = unique.x, y = unique.y, z = z, zlim = zlim, col = faded.virdis(arg.col, min.alpha = 1),
                           asp = 1, xlim = xlim, ylim = ylim, xlab = "x", ylab = "y",
                           main = paste0("Plot of covariate ", i, ", for session ", session),
                           legend.width = 2, legend.shrink = 1, legend.mar = 7)
        
        if(plot.contours){
          levels <- pretty(zlim, 10)
          contour(x = unique.x, y = unique.y, z = z, levels = levels, drawlabels = TRUE, add = TRUE)
        }
      } else {
        
        v <- D_cov_for_model[[i]]
        v_num <- as.numeric(as.factor(v))
        
        match_table <- data.frame(code = v_num, name = v)
        match_table <- match_table[!duplicated(match_table),,drop = FALSE]
        
        z <- squarify(masks_mat, v_num)
        zlim <- range(match_table$code)
        
        col <- faded.virdis(arg.col, min.alpha = 1)
        idx <- round(convert.scale(match_table$code, seq(arg.col)),0)
        
        col_leng <- col[idx]
        
        image(x = unique.x, y = unique.y, z = z, zlim = zlim, col = col, 
              asp = 1, xlim = xlim, ylim = ylim, xlab = "x", ylab = "y",
              main = paste0("Plot of covariate ", i, ", for session ", session))
        legend(x = "topright", legend = match_table$name, fill = col_leng)
        
      }
      
      if (ask) {
        ## Make sure we only ask if we are plotting more than one plot
        ## and it is not the last plot in the list.
        if (length(cov_list) > 1 && i != cov_list[[length(cov_list)]]) {
          ask.user.for.next.plot()
        }
      }
    }
    ## End of type == 'covariates'.
  }
  
    
}


#' Plotting `acre` data and model objects
#'
#' Creates plots from either a data object returned by [read.acre()]
#' or a fitted model object returned by [fit.acre()]. From a data
#' object, possibilities include the detector array and mask, capture
#' histories, or spatial covariates. These options are also possible
#' from a fitted model object, in addition to plotting of estimated
#' detection functions, density surfaces, and call locations. The plot
#' produced is selected with the `type` argument.
#'
#' @param x A data object returned by [read.acre()], or a fitted model
#'   object returned by [fit.acre()].
#' @param type A character string specifying the plot to produce. From
#'   a data object, the available options are `"survey"` (mask and
#'   detectors), `"capt"` (capture histories), and `"covariates"`
#'   (spatial covariates). From a model object, additional options are
#'   `"detfn"` (estimated detection functions), `"Dsurf"` (estimated
#'   density surface), `"locations"` (estimated call locations), and
#'   `"effect"` (estimated effects of covariates). See Details below.
#' @param call.id For `type = "capt"` or `type = "locations"`, a
#'   numeric vector containing the ID or IDs of the calls to plot. The
#'   default, `NULL`, plots all calls. A value of 0 also selects all
#'   calls. If supplied without `session`, session 1 is used.
#' @param animal.id For `type = "capt"` or `type = "locations"` with
#'   capture histories that contain an `animal_ID` column, a single
#'   animal ID to plot. This argument must be supplied when `call.id`
#'   is used with such data. Ignored for capture histories without
#'   animal IDs and for other plot types.
#' @param session A numeric value specifying the capture session to
#'   plot when the survey contains multiple sessions. For `type =
#'   "survey"` and `type = "covariates"`, the default is `1`. For
#'   `type = "capt"` and `type = "locations"`, the default is to plot
#'   calls from all sessions, unless `call.id` or `animal.id` is
#'   supplied, in which case session 1 is used.
#' @param ... Additional plotting options, including `xlim`, `ylim`,
#'   `ask`, `newdata`, and `add`.  See Details for options specific to
#'   each plot type.
#'
#' @details
#'
#' For plot types that can produce multiple plots, `ask = TRUE` (the
#' default) prompts before advancing to the next plot. Set `ask =
#' FALSE` for non-interactive use.
#'
#' @section Type "survey":
#'
#' When `type = "survey"`, the mask and detector locations for one
#' session are plotted, and `session` defaults to 1. When `session` is
#' explicitly supplied, the plot is titled with the session label. The
#' appearance of the mask can be controlled with `pch_mask`,
#' `col_mask`, and `cex_mask`; the corresponding detector options are
#' `pch_trap`, `col_trap`, and `cex_trap`.
#'
#' @section Types "capt" and "locations":
#'
#' When `type = "capt"`, detector-level capture data are plotted, with
#' one plot per detected call. When `type = "locations"`, the same
#' plots are created, but with estimated call locations. By default,
#' calls from all sessions are plotted. Use `session` to restrict the
#' plot to a particular session and `call.id` to select the ID or IDs
#' of the calls whose capture histories are to be plotted. For
#' example, `plot(x, type = "capt", session = 1, call.id = 3)` plots
#' call 3 from the first session. If `call.id` is supplied without
#' `session`, the first session is used. A `call.id` value of 0, or
#' omitting `call.id`, selects all calls.  For capture histories
#' containing an `animal_ID` column, `animal.id` selects an individual
#' and must be supplied when selecting a `call.id`; within such data,
#' call IDs are interpreted within the selected animal.
#'
#' Capture plots display any auxiliary bearing, distance, or
#' time-of-arrival data present in the capture history. Arrows are
#' plotted for estimated bearings, and the arrow length corresponds to
#' the estimated bearing, if those are also provided. Circles indicate
#' estimated distances if bearings are not available. When
#' time-of-arrival data are available, numbers are plotted next to
#' each detector indicating the order in which the signal arrived,
#' with a 1 indicating the detector that received the signal first, a
#' 2 indicating the detector that received the signal second, and so
#' on. Additional plotting options include `arrow_len`, controlling
#' bearing-arrow length when distances are unavailable, and
#' `circle_acc`, controlling the number of points used to draw
#' distance circles.
#'
#' @section Type "covariates":
#'
#' When `type = "covariates"`, spatial covariates for one session are
#' plotted, the first session by default. Additional plotting options
#' include `select_cov` or `cov_names` to restrict the covariates,
#' `arg.col` to set the number of colours, and `plot.contours = TRUE`
#' to add contours to numeric covariates.
#'
#' @section Type "detfn":
#'
#' When `type = "detfn"`, estimated detection functions are plotted. If
#' covariates have been used to model detection function parameters,
#' then, by default, only the estimated of the intercept of the linear
#' predictor is used, so the plotted detection function is the
#' estimate when categorical predictors are set to their baseline
#' levels and numeric predictors are set to zero. The additional
#' argument `newdata`, a data frame, can be used to provide new
#' covariate data. An estimated detection function is plotted for each
#' row. If the additional argument `add` is set to `TRUE`, then the
#' estimated detection functions will be added to an existing plot.
#'
#' @section Type "Dsurf":
#'
#' (Still to write)
#'
#' Additional arguments:
#'
#' * `show.cv`: (Still to write)
#' * `newdata`: (Still to write)
#' * `D.cov`: (Still to write)
#' * `xlim`: (Still to write)
#' * `ylim`: (Still to write)
#' * `x.pixels`: (Still to write)
#' * `y.pixels`: (Still to write)
#' * `zlim`: (Still to write)
#' * `scale`: (Still to write)
#' * `plot.contours`: (Still to write)
#' * `add`: (Still to write)
#' * `convert.loc2mask`: (Still to write)
#' * `arg.col`: (Still to write)
#' * `trap.plot`: (Still to write)
#'
#' @section Type "effect":
#'
#' (Still to write)
#'
#' Additional arguments:
#'
#' * `term`: (Still to write)
#' * `par`: (Still to write)
#' * `newdata`: (Still to write)
#' * `n`: (Still to write)
#' * `se`: (Still to write)
#' * `shade`: (Still to write)
#' * `level`: (Still to write)
#' * `p.dot.min`: (Still to write)
#' * `map`: (Still to write)
#' * `include.unsuitable`: (Still to write)
#' * `unsuitable.col`: (Still to write)
#' * `trap.plot`: (Still to write)
#' * `add`: (Still to write)
#' * `x.pixels`: (Still to write)
#' * `y.pixels`: (Still to write)
#'
#' @return `NULL`, invisibly. The function is called for its plotting side
#'   effects.
#' 
#' @export
#'
#' @examples
#' data("bearing_dist_hn")
#'
#' acre_dat <- read.acre(
#'   captures = bearing_dist_hn$capt,
#'   traps = bearing_dist_hn$traps,
#'   control.mask = bearing_dist_hn$control.mask
#' )
#'
#' # Plot the survey mask and detector locations for session 1.
#' plot(acre_dat, type = "survey", session = 1)
#'
#' # Plot the capture history for the first call in session 1.
#' plot(acre_dat, type = "capt", session = 1, call.id = 1, ask = FALSE)
plot.acre <- function(x, type = NULL, call.id = NULL, animal.id = NULL, session = NULL, ...){
  extra_args <- list(...)
  
  if(is.null(type)){
    stop('argument "type" is needed, which should be either "survey", "capt", 
         "covariates", "detfn", "locations", "Dsurf" or "effect".')
  }
  
  if(type %in% c('survey', 'capt', 'covariates')){
    plot.acre.data(x = x$args, type = type, call.id = call.id,
                   animal.id = animal.id, session = session, ...)
  } else if(type == 'detfn'){
    args_pass <- list(fit = x, ...)
    args_pass$type <- NULL
    args_pass <- args_pass[sapply(args_pass, function(x) !is.null(x))]
    do.call('show.detfn', args_pass)
    
  } else if(type == 'Dsurf'){
    args_pass <- list(fit = x, session = session, ...)
    args_pass$type <- NULL
    args_pass <- args_pass[sapply(args_pass, function(x) !is.null(x))]
    do.call('show.Dsurf', args_pass)

  } else if(type == 'effect'){
    show.effect(x, ...)

  } else if(type == 'locations'){
    args_pass <- list(fit = x, call.id = call.id, animal.id = animal.id,
                     session = session, ...)
    args_pass$type <- NULL
    args_pass <- args_pass[sapply(args_pass, function(x) !is.null(x))]
    do.call('locations.plot', args_pass)
    
  } else if(type == 'dev') {
    args_pass <- list(fit = x, ...)
    args_pass$type <- NULL
    args_pass <- args_pass[sapply(args_pass, function(x) !is.null(x))]
    do.call('dev.plot', args_pass)
    
  } else {
    stop('invalid input for "type", which should be either "survey", "capt", 
         "covariates", "detfn", "locations", "Dsurf" or "effect".')
  }
}


ask.user.for.next.plot <- function() {
  if (isRStudio <- Sys.getenv("RSTUDIO") == "1") {
    input <- readline(prompt = "Hit <Return> to see next plot or <Esc> to cancel:")
  } else {
    input <- readline(prompt = "Hit <Return> to see next plot or <Ctrl-c> to cancel:")
  }
}

## Empty plot with mask limits and traps.
## Call with traps = NULL explicitly to plot without traps.
dev.plot <- function(fit, session = 1, 
                     mask = get.mask(fit)[[session]], 
                     traps = get.trap(fit)[[session]],
                     call.id = NULL, ...) {
  plot(NA, 
       xlim = range(mask[,1]), 
       ylim = range(mask[,1]),
       xlab = "x", ylab = "y",
       ...
       )
  grid(col = "grey85", lty = 1, lwd = 0.7)
  
  if (!is.null(traps)) {
    traps.plot(fit, call.id = call.id)
  }
}

traps.plot <- function(fit, call.id=NULL, animal.id=NULL, session=1) {
  traps <- get.trap(fit)[[session]]
  
  ## Plot the trap array.
  points(x = traps[,1], y = traps[,2], cex = 1.2, col = "red", 
         lwd = 1.5, pch = 4)
  
  if (!is.null(call.id)) {
    if (length(call.id) > 1 | !is.numeric(call.id)) {
      stop(paste("'call.id' must be a single numeric value.", 
                 "Plotting traps is only supported for single calls."))
    }
    
    ## Grab appropriate capture data.
    bincapt <- get.capt.by.id(fit, call.id, animal.id, session, 
                              return.bincapt = T)[,-1]
    
    active_traps <- subset(traps, bincapt == 1)
    ## Circle the activated traps.
    points(x = active_traps[,1], y = active_traps[,2], 
           cex = 2, col = "red", lwd = 1.5, pch = 1)
  }
}

bearing.arrows.plot <- function(fit, call.id, animal.id=NULL, session=1) {
  ## Make sure call.id is a single number.
  if (length(call.id) > 1 | !is.numeric(call.id)) {
    stop(paste("'call.id' must be a single numeric value.", 
               "Plotting bearing arrows is only supported for single calls."))
  }
  
  if (!("bearing" %in% fit$infotypes)) {
    stop("'fit' does not contain bearing information.")
  }
  
  ## Grab appropriate capture data.
  capt <- get.capt.by.id(fit, call.id, animal.id, session)
  bincapt <- get.capt.by.id(fit, call.id, animal.id, session, return.bincapt=T)[,-1]
  
  is.dist <- "dist" %in% fit$infotypes
  traps <- get.trap(fit)[[session]]
  activated_traps <- subset(traps, bincapt == 1)
  bearing <- capt$bearing
  dist <- capt$dist
  
  ## Set the appropriate arrow length. The default is 1/3 of the buffer radius.
  arrow_len <- rep(0.333 * get.buffer(fit)[session], length(capt$bearing))
  if (is.dist) {
    ## Account for the possibility that dist may be NA for some captures.
    arrow_len[!is.na(capt$dist)] <- capt$dist[!is.na(capt$dist)]
  }
  
  sinb <- sin(bearing)*arrow_len
  cosb <- cos(bearing)*arrow_len
  
  arrows.df <- data.frame(
    x = activated_traps[, 1],
    y = activated_traps[, 2],
    xend = activated_traps[, 1] + sinb,
    yend = activated_traps[, 2] + cosb
  )
  
  ## Remove any NA bearing captures.
  arrows.df <- arrows.df[complete.cases(arrows.df), ]
  
  arrows(arrows.df$x, arrows.df$y, arrows.df$xend, arrows.df$yend, col="red", lwd = 1.5, length = 0.07)
}

distance.circles.plot <- function(fit, call.id, animal.id=NULL, session=1) {
  ## Make sure call.id is a single number.
  if (length(call.id) > 1 | !is.numeric(call.id)) {
    stop(paste("'call.id' must be a single numeric value.", 
               "Plotting distance circles is only supported for single calls."))
  }
  
  if (!("dist" %in% fit$infotypes)) {
    stop("'fit' does not contain distance information.")
  }
  
  ## Grab appropriate capture data.
  capt <- get.capt.by.id(fit, call.id, animal.id, session)
  bincapt <- get.capt.by.id(fit, call.id, animal.id, session, return.bincapt=T)[,-1]
  dist <- capt$dist
  traps <- get.trap(fit)[[session]]
  activated_traps <- subset(traps, bincapt == 1)
  
  ## Remove NA distances.
  keep <- !is.na(capt$dist)
  ## Note that drop = FALSE keeps the data structure, which makes it easier to loop over.
  activated_traps <- activated_traps[keep, ,drop = FALSE]
  dists <- capt$dist[keep]
  
  for (i in seq_len(nrow(activated_traps))) {
    
    coords <- circle.fun(centre = activated_traps[i, ,drop = FALSE],
                         r = dists[i])
    
    polygon(coords$x, coords$y,
            border = "red",
            col = NA,
            lwd = 0.5,
            lty = "dashed")
  }
}

toa.order.plot <- function(fit, call.id, animal.id=NULL, session=1) {
  if (length(call.id) != 1L || !is.numeric(call.id)) {
    stop("'call.id' must be a single numeric value; ",
         "plotting TOA order is only supported for a single call.")
  }
  
  if (!("toa" %in% fit$infotypes)) {
    stop("'fit' does not contain time-of-arrival information.")
  }
  
  ## Grab appropriate capture data.
  capt <- get.capt.by.id(fit, call.id, animal.id, session)
  
  ## Remove NA distances.
  capt <- capt[complete.cases(capt), ]
  
  toa <- capt$toa
  
  ## Figure out the order of arrival.
  traps <- get.trap(fit)[[session]][capt$trap, ,drop = FALSE]
  toa_order <- rank(toa, ties.method = "min")

  ## Annotate traps.
  text(traps[, 1] + 1, traps[, 2] - 1, labels = toa_order,
       col = "black", cex = 0.6, adj = c(0, 1))
}



