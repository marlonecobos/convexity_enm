# function to build a minimal dummy glmnet_mx object
minimal_mx <- function(betas,
                       varmin = c(bio1 = -3, bio12 = -3),
                       varmax = c(bio1 = 3, bio12 = 3),
                       all_feats = names(betas)) {
  # dummy sparse/dense beta matrix with rownames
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


# helper to predict on a 2D grid from the dummy glmnet_mx objects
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


predict_minimal <- function(model, newdata) {
  betas <- model$betas
  if (length(betas) == 0L) {
    return(rep(0.5, nrow(newdata))) # constant intercept-only surface
  }
  
  terms <- sub("hinge\\((.*)\\):(.*):(.*)$", "hingeval(\\1,\\2,\\3)", names(betas))
  terms <- sub("categorical\\((.*)\\):(.*)$", "categoricalval(\\1,\"\\2\")", terms)
  terms <- sub("thresholds\\((.*)\\):(.*)$", "thresholdval(\\1,\\2)", terms)
  f <- stats::as.formula(paste("~", paste(terms, collapse = " + "), "- 1"))
  
  mm <- stats::model.matrix(f, data = newdata)
  eta <- as.numeric(mm %*% betas)
  stats::plogis(eta)
}