# Ecological caveat with hinges: Extrapolation
#
# Outside the training range ([-3, 3]):
# - Quadratics keep curving downward when projected into hotter or drier
#   conditions than what is inside the calibration area.
# - Hinges are built with pmin(1, pmax(0, ...)), so they flatten out past min
#   and max. Something like clamping:
#      If a hinge model still has medium-high suitability at the edge of the
#      calibration area, it will hold that medium-high probability as a flat
#      plateau. Inside calibration environments  it remains convex, but not
#      necessarily  if projected into novel climates.



is_convex <- function(model, tol = 1e-8) {
  if (missing(model)) {
    stop("Argument 'model' must be defined.")
  }
  
  is_glmnet <- inherits(model, "glmnet_mx")
  is_glm    <- inherits(model, "glm")
  
  if (!is_glmnet && !is_glm) {
    stop("Input 'model' must be a 'glmnet_mx' or 'glm' object.")
  }
  
  # 1. Extract active (non-NA, non-zero) coefficients and full feature names
  if (is_glmnet) {
    betas     <- model$betas
    all_feats <- rownames(model$beta)
  } else {
    raw_coefs <- stats::coef(model)
    all_feats <- names(raw_coefs)
    keep      <- !is.na(raw_coefs) &
      !(names(raw_coefs) %in% c("(Intercept)", "0")) &
      abs(raw_coefs) > 0
    betas     <- raw_coefs[keep]
  }
  
  if (length(betas) == 0L) {
    return(NA)
  }
  
  active_feats <- names(betas)
  
  # Identify standard R factor dummy names in glm objects (if any)
  factor_feats <- character(0)
  if (is_glm && length(model$xlevels) > 0L) {
    for (f_var in names(model$xlevels)) {
      lvls <- model$xlevels[[f_var]]
      factor_feats <- c(factor_feats, paste0(f_var, lvls))
    }
  }
  
  # 2. Detect active (non-zero) feature classes
  has_thr   <- any(grepl("^thresholds\\(", active_feats))
  has_quad  <- any(grepl("^I\\(.*\\^2\\)$", active_feats))
  has_prod  <- any(grepl(":", active_feats, fixed = TRUE) &
                     !grepl("(", active_feats, fixed = TRUE))
  has_hinge <- any(grepl("^hinge\\(", active_feats))
  
  # Any active threshold feature -> cannot evaluate
  if (has_thr) {
    return(NA)
  }
  
  # Only active linear (and/or categorical) features -> cannot evaluate
  if (!has_quad && !has_prod && !has_hinge) {
    return(NA)
  }
  
  # 3. Extract active continuous variables from non-zero betas
  cont_feats <- active_feats[!grepl("^categorical\\(", active_feats) &
                               !(active_feats %in% c("(Intercept)", "0", factor_feats))]
  v_quad  <- sub("^I\\((.*)\\^2\\)$", "\\1",
                 cont_feats[grepl("^I\\(.*\\^2\\)$", cont_feats)])
  v_hinge <- sub("^hinge\\((.*)\\):.*:.*$", "\\1",
                 cont_feats[grepl("^hinge\\(", cont_feats)])
  v_prod  <- unlist(strsplit(
    cont_feats[grepl(":", cont_feats, fixed = TRUE) &
                 !grepl("(", cont_feats, fixed = TRUE)],
    ":", fixed = TRUE
  ))
  v_lin   <- cont_feats[!grepl("[:\\(]", cont_feats)]
  vars <- unique(c(v_lin, v_quad, v_prod, v_hinge))
  
  p <- length(vars)
  if (p == 0L) {
    return(NA)
  }
  
  # 4. Resolve variable ranges (varmin / varmax) for scaling and hinges
  v_min_vec <- stats::setNames(rep(NA_real_, p), vars)
  v_max_vec <- stats::setNames(rep(NA_real_, p), vars)
  
  for (v in vars) {
    if (!is.null(model$varmin) && v %in% names(model$varmin) &&
        !is.null(model$varmax) && v %in% names(model$varmax)) {
      v_min_vec[v] <- model$varmin[v]
      v_max_vec[v] <- model$varmax[v]
    } else if (is_glm && !is.null(model$model) && v %in% names(model$model)) {
      rng <- range(model$model[[v]], na.rm = TRUE)
      v_min_vec[v] <- rng[1]
      v_max_vec[v] <- rng[2]
    } else if (is_glmnet && length(all_feats) > 0L) {
      pat <- paste0("^hinge\\(", v, "\\):([^:]+):([^:]+)$")
      h_all <- all_feats[grepl(pat, all_feats)]
      if (length(h_all) > 0L) {
        lo_all <- as.numeric(sub(pat, "\\1", h_all))
        hi_all <- as.numeric(sub(pat, "\\2", h_all))
        v_min_vec[v] <- min(lo_all)
        v_max_vec[v] <- max(hi_all)
      }
    }
  }
  
  # 5. Quadratic + product matrix A from active betas
  A <- matrix(0, nrow = p, ncol = p, dimnames = list(vars, vars))
  
  for (v in vars) {
    q_nm <- paste0("I(", v, "^2)")
    if (q_nm %in% active_feats) {
      A[v, v] <- betas[q_nm]
    }
  }
  
  if (p > 1L) {
    for (i in seq_len(p - 1L)) {
      for (j in (i + 1L):p) {
        nm1 <- paste0(vars[i], ":", vars[j])
        nm2 <- paste0(vars[j], ":", vars[i])
        val <- 0
        if (nm1 %in% active_feats) val <- betas[nm1]
        if (nm2 %in% active_feats) val <- betas[nm2]
        A[vars[i], vars[j]] <- val / 2
        A[vars[j], vars[i]] <- val / 2
      }
    }
  }
  
  # Scale A internally via D %*% A %*% D (Sylvester's Law of Inertia)
  s <- (v_max_vec - v_min_vec) / 2
  s[is.na(s) | !is.finite(s) | s <= 0] <- 1
  D <- diag(s, nrow = p, ncol = p)
  ev <- eigen(D %*% A %*% D, symmetric = TRUE, only.values = TRUE)$values
  
  # Quadratic or quadratic + product test (all standard glm_mx models exit here)
  if (!has_hinge) {
    return(all(ev < -tol))
  }
  
  # 6. Active hinges (glmnet_mx: alone or combined with linear/quad/product)
  if (!all(ev <= tol)) {
    return(FALSE)
  }
  
  strictly_nd <- all(ev < -tol)
  hinge_names <- active_feats[grepl("^hinge\\(", active_feats)]
  
  for (v in vars) {
    pat <- paste0("^hinge\\(", v, "\\):([^:]+):([^:]+)$")
    v_hinges <- hinge_names[grepl(pat, hinge_names)]
    
    v_min   <- v_min_vec[v]
    v_max   <- v_max_vec[v]
    v_range <- if (!is.na(v_min) && !is.na(v_max) && (v_max > v_min)) {
      v_max - v_min
    } else {
      1
    }
    
    slope_left  <- if (v %in% active_feats) betas[v] else 0
    slope_right <- slope_left
    
    if (length(v_hinges) > 0L) {
      lo <- as.numeric(sub(pat, "\\1", v_hinges))
      hi <- as.numeric(sub(pat, "\\2", v_hinges))
      b_h <- betas[v_hinges]
      
      knots <- numeric(0)
      jumps <- numeric(0)
      
      for (k in seq_along(v_hinges)) {
        slope_k <- b_h[k] / (hi[k] - lo[k])
        
        if (lo[k] > v_min + tol) {
          knots <- c(knots, lo[k])
          jumps <- c(jumps, slope_k)
        } else {
          slope_left <- slope_left + slope_k
        }
        
        if (hi[k] < v_max - tol) {
          knots <- c(knots, hi[k])
          jumps <- c(jumps, -slope_k)
        } else {
          slope_right <- slope_right + slope_k
        }
      }
      
      if (length(knots) > 0L) {
        net_jumps <- tapply(jumps, round(knots, 10), sum)
        if (any(net_jumps * v_range > tol)) {
          return(FALSE)
        }
      }
    }
    
    if (!strictly_nd) {
      if (is.na(v_min) || is.na(v_max)) {
        return(FALSE)
      }
      slope_left  <- slope_left  + 2 * A[v, v] * v_min
      slope_right <- slope_right + 2 * A[v, v] * v_max
      
      if (!(slope_left * v_range > tol && slope_right * v_range < -tol)) {
        return(FALSE)
      }
    }
  }
  
  return(TRUE)
}
