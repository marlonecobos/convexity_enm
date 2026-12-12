# functions to build a minimal dummy glmnet_mx and glm objects
minimal_mx <- function(betas,
                       varmin = c(bio1 = -3, bio12 = -3),
                       varmax = c(bio1 = 3, bio12 = 3),
                       all_feats = names(betas)) {
  # dummy sparse/dense beta matrix with rownames
  all_feats <- union(all_feats, names(betas))
  
  beta_mat <- matrix(0, nrow = length(all_feats), ncol = 1,
                     dimnames = list(all_feats, "s0"))
  if (length(betas) > 0L) {
    beta_mat[names(betas), 1] <- betas
  }
  
  structure(
    list(betas = betas, beta = beta_mat, varmin = varmin, varmax = varmax),
    class = c("glmnet_mx", "lognet", "glmnet")
  )
}


minimal_glm <- function(coefs, xlevels = list(),
                        varmin = c(bio1 = -3, bio2 = -3),
                        varmax = c(bio1 = 3, bio2 = 3),
                        model_frame = NULL) {
  structure(
    list(coefficients = coefs, xlevels = xlevels, varmin = varmin,
         varmax = varmax, model = model_frame, df.null = NA_integer_,
         df.residual = NA_integer_, null.deviance = NA_real_,
         deviance = NA_real_, aic = NA_real_),
    class = c("glm", "lm")
  )
}


# helper to run test cases
run_convex_tests <- function(cases, tol = 1e-8) {
  res <- lapply(names(cases), function(nm) {
    got <- is_convex(cases[[nm]]$model, tol = tol)
    exp <- cases[[nm]]$expected
    data.frame(case = nm, expected = exp, got = got, pass = identical(got, exp),
      stringsAsFactors = FALSE)
  })
  do.call(rbind, res)
}


# helper to predict on a 2D grid from the minimal model objects
# (Uses our hingeval, thresholdval, and categoricalval functions)
hingeval <- function(x, min, max) {
  pmin(1, pmax(0, (x - min) / (max - min)))
}

thresholdval <- function(x, knot) {
  +(x >= knot)
}

categoricalval <- function(x, category) {
  +(x == category)
}


# helper to predict minimal models
predict_minimal <- function(model, newdata) {
  betas <- if (inherits(model, "glmnet_mx")) model$betas else stats::coef(model)
  
  betas <- betas[!is.na(betas)]
  
  intercept <- 0
  if ("(Intercept)" %in% names(betas)) {
    intercept <- unname(betas["(Intercept)"])
    betas <- betas[names(betas) != "(Intercept)"]
  }
  
  if (length(betas) == 0L) {
    return(rep(stats::plogis(intercept), nrow(newdata)))
  }
  
  terms <- names(betas)
  terms <- sub("^hinge\\((.*)\\):(.*):(.*)$", "hingeval(\\1,\\2,\\3)", terms)
  terms <- sub("^categorical\\((.*)\\):(.*)$", "categoricalval(\\1,\"\\2\")", terms)
  terms <- sub("^thresholds\\((.*)\\):(.*)$", "thresholdval(\\1,\\2)", terms)
  
  if (inherits(model, "glm") && length(model$xlevels) > 0L) {
    for (f_var in names(model$xlevels)) {
      for (lvl in model$xlevels[[f_var]]) {
        dummy_nm <- paste0(f_var, lvl)
        terms[terms == dummy_nm] <- paste0("categoricalval(", f_var, ",\"", lvl, "\")")
      }
    }
  }
  
  mm <- sapply(terms, function(trm) {
    f <- stats::as.formula(paste("~", trm, "- 1"))
    as.numeric(stats::model.matrix(f, data = newdata))
  })
  if (is.null(dim(mm))) {
    mm <- matrix(mm, nrow = nrow(newdata))
  }
  eta <- intercept + as.numeric(mm %*% betas)
  
  stats::plogis(eta)
}



# helper to plot 2D surfaces to show behaviour of model predictions
plot_convex_2d <- function(model,
                           vars = NULL,
                           fixed = list(),
                           n = 200,
                           thres = 0.05,
                           palette = grDevices::hcl.colors(25, "Blues 3"),
                           predict_fun = predict_minimal,
                           title = NULL,
                           ...) {
  # 1. Determine variable ranges
  vmin <- model$varmin
  vmax <- model$varmax
  if (is.null(vmin) || is.null(vmax)) {
    stop("Model must contain 'varmin' and 'varmax' to build the 2D grid.")
  }
  
  # Pick the two variables to plot (default: first two in varmin)
  all_cont <- names(vmin)
  if (is.null(vars)) {
    if (length(all_cont) < 2L) {
      stop("Need at least 2 continuous variables for a 2D plot.")
    }
    vars <- all_cont[1:2]
  }
  
  # 2. Build the 2D grid
  x_seq <- seq(vmin[vars[1]], vmax[vars[1]], length.out = n)
  y_seq <- seq(vmin[vars[2]], vmax[vars[2]], length.out = n)
  grid_list <- list(x_seq, y_seq)
  names(grid_list) <- vars
  
  # Hold any extra continuous variables fixed at their midpoint (unless specified)
  extra_cont <- setdiff(all_cont, vars)
  for (v in extra_cont) {
    grid_list[[v]] <- if (v %in% names(fixed)) fixed[[v]] else (vmin[v] + vmax[v]) / 2
  }
  
  # Hold any factor variables fixed at their first level (unless specified)
  if (!is.null(model$xlevels) && length(model$xlevels) > 0L) {
    for (f_var in names(model$xlevels)) {
      lvls <- model$xlevels[[f_var]]
      val  <- if (f_var %in% names(fixed)) fixed[[f_var]] else lvls[1]
      grid_list[[f_var]] <- factor(val, levels = lvls)
    }
  }
  
  # Include any additional fixed variables (e.g., categorical() in minimal_mx)
  for (nm in setdiff(names(fixed), names(grid_list))) {
    grid_list[[nm]] <- fixed[[nm]]
  }
  
  newdata <- expand.grid(grid_list, KEEP.OUT.ATTRS = FALSE)
  
  # 3. Predict surface, mask values below threshold, and evaluate convexity
  preds  <- as.numeric(predict_fun(model, newdata = newdata, ...))
  z_mat  <- matrix(preds, nrow = n, ncol = n)
  z_plot <- z_mat
  z_plot[z_plot < thres] <- NA
  cvx    <- is_convex(model)
  
  # 4. Plot heatmap + contour lines
  main_lab <- if (is.null(title)) {
    paste0("is_convex: ", cvx)
  } else {
    paste0(title, "\n[is_convex: ", cvx, "]")
  }
  
  graphics::image(
    x = x_seq, y = y_seq, z = z_plot,
    zlim = c(thres, 1),
    col = palette,
    xlab = vars[1], ylab = vars[2],
    main = main_lab
  )
  
  if (any(!is.na(z_plot))) {
    graphics::contour(x = x_seq, y = y_seq, z = z_mat, add = TRUE,
                      levels = c(thres, 0.5, 0.75), col = "orange", 
                      drawlabels = TRUE)
  }
  
  invisible(list(x = x_seq, y = y_seq, z = z_mat, is_convex = cvx))
}



plot_convex <- function(model, vars = NULL, fixed = list(), n = 200,
                           thres = 0.05,
                           palette = grDevices::hcl.colors(25, "Blues 3",
                                                           rev = TRUE),
                           predict_fun = predict_minimal, title = NULL, ...) {
  vmin <- model$varmin
  vmax <- model$varmax
  if (is.null(vmin) || is.null(vmax)) {
    stop("Model must contain 'varmin' and 'varmax' to build the grid.")
  }
  
  all_cont <- names(vmin)
  if (length(all_cont) == 0L) {
    stop("Need at least 1 continuous variable to plot.")
  }
  if (is.null(vars)) {
    vars <- all_cont[seq_len(min(2L, length(all_cont)))]
  }
  
  # Build 1D or 2D grid
  x_seq <- seq(vmin[vars[1]], vmax[vars[1]], length.out = n)
  if (length(vars) == 1L) {
    grid_list <- list(x_seq)
    names(grid_list) <- vars[1]
  } else {
    y_seq <- seq(vmin[vars[2]], vmax[vars[2]], length.out = n)
    grid_list <- list(x_seq, y_seq)
    names(grid_list) <- vars[1:2]
  }
  
  # Hold extra continuous variables fixed at their midpoint
  extra_cont <- setdiff(all_cont, vars)
  for (v in extra_cont) {
    grid_list[[v]] <- if (v %in% names(fixed)) {
      fixed[[v]]
    } else {
      (vmin[v] + vmax[v]) / 2
    }
  }
  
  # Hold factor variables fixed at their first level (unless specified)
  if (!is.null(model$xlevels) && length(model$xlevels) > 0L) {
    for (f_var in names(model$xlevels)) {
      lvls <- model$xlevels[[f_var]]
      val <- if (f_var %in% names(fixed)) fixed[[f_var]] else lvls[1]
      grid_list[[f_var]] <- factor(val, levels = lvls)
    }
  }
  
  for (nm in setdiff(names(fixed), names(grid_list))) {
    grid_list[[nm]] <- fixed[[nm]]
  }
  
  newdata <- expand.grid(grid_list, KEEP.OUT.ATTRS = FALSE)
  preds <- as.numeric(predict_fun(model, newdata = newdata, ...))
  cvx <- is_convex(model)
  
  main_lab <- if (is.null(title)) {
    paste0("is_convex: ", cvx)
  } else {
    paste0(title, "\n[is_convex: ", cvx, "]")
  }
  
  # 1D curve
  if (length(vars) == 1L) {
    graphics::plot(x_seq, preds, type = "l", lwd = 2, col = "steelblue4",
                   ylim = c(0, 1), xlab = vars[1], ylab = "Suitability", main = main_lab)
    graphics::abline(h = c(thres, 0.5, 0.75), lty = 2, col = "orange")
    return(invisible(list(x = x_seq, y = preds, is_convex = cvx)))
  }
  
  # 2D surface
  z_mat <- matrix(preds, nrow = n, ncol = n)
  z_plot <- z_mat
  z_plot[z_plot < thres] <- NA
  
  graphics::image(x = x_seq, y = y_seq, z = z_plot, zlim = c(thres, 1),
                  col = palette, xlab = vars[1], ylab = vars[2], main = main_lab)
  
  if (any(!is.na(z_plot))) {
    graphics::contour(x = x_seq, y = y_seq, z = z_mat, add = TRUE,
                      levels = c(thres, 0.5, 0.75), col = "orange", 
                      drawlabels = TRUE)
  }
  
  invisible(list(x = x_seq, y = y_seq, z = z_mat, is_convex = cvx))
}
