
source("scripts/helper_functions.R")
source("scripts/is_convex.R")

vmin <- c(var1 = -3, var2 = -3)
vmax <- c(var1 = 3, var2 = 3)

# test cases fro glmnet_mx (maxnet) models ----
mx_cases <- list(
  # --- NA cases (cannot evaluate convexity) ---
  mx_empty = list(
    model = minimal_mx(numeric(0), varmin = vmin, varmax = vmax),
    expected = NA
  ),
  mx_lin = list(
    model = minimal_mx(c(var1 = 0.5, var2 = -0.3), varmin = vmin,
                       varmax = vmax),
    expected = NA
  ),
  mx_cat = list(
    model = minimal_mx(c("categorical(land_cover):forest" = 1.2,
                         "categorical(land_cover):urban" = -2.0), varmin = vmin, varmax = vmax),
    expected = NA
  ),
  mx_lin_cat = list(
    model = minimal_mx(c(var1 = 0.4, var2 = 0.2,
                         "categorical(land_cover):forest" = 1.0), varmin = vmin, varmax = vmax),
    expected = NA
  ),
  mx_thr = list(
    model = minimal_mx(c("thresholds(var1):0" = 1.5,
                         "thresholds(var2):0" = -1.0), varmin = vmin, varmax = vmax),
    expected = NA
  ),
  mx_hinge_thr = list(
    model = minimal_mx(c("hinge(var1):-3:0" = 2, "hinge(var1):0:3" = -2,
                         "thresholds(var2):0" = 0.5), varmin = vmin, varmax = vmax),
    expected = NA
  ),
  
  # --- TRUE cases (closed concave / convex niche) ---
  mx_1d_lq_convex = list(
    model = minimal_mx(c("(Intercept)" = 1.0, var1 = 0.5, "I(var1^2)" = -0.8),
                       varmin = c(var1 = -3), varmax = c(var1 = 3)),
    expected = TRUE
  ),
  mx_quad_dome = list(
    model = minimal_mx(c("I(var1^2)" = -0.8, "I(var2^2)" = -0.6),
                       varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_lq_dome = list(
    model = minimal_mx(c(var1 = 0.6, var2 = -0.4, "I(var1^2)" = -0.8,
                         "I(var2^2)" = -0.6), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_lqc_dome = list(
    model = minimal_mx(c(var1 = 0.4, var2 = -0.3, "I(var1^2)" = -0.7,
                         "I(var2^2)" = -0.5, "categorical(land_cover):forest" = 1.2),
                       varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_lqp_ellipse = list(
    model = minimal_mx(c(var1 = 0.3, var2 = -0.2, "I(var1^2)" = -1.0,
                         "I(var2^2)" = -0.8, "var1:var2" = 0.9), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_lqpc_ellipse = list(
    model = minimal_mx(c(var1 = 0.3, var2 = -0.2, "I(var1^2)" = -1.0,
                         "I(var2^2)" = -0.8, "var1:var2" = 0.9,
                         "categorical(land_cover):forest" = 1.0), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_hinge_tent = list(
    model = minimal_mx(c("(Intercept)" = -10.0, "hinge(var1):-3:0" = 6.0,
                         "hinge(var1):0:3" = -6.0, "hinge(var2):-3:0" = 6.0,
                         "hinge(var2):0:3" = -6.0), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_lh_tent = list(
    model = minimal_mx(c("(Intercept)" = 2.0, var1 = 2.0,
                         "hinge(var1):0:3" = -10.0, var2 = 2.0, "hinge(var2):0:3" = -10.0),
                       varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_qh_concave = list(
    model = minimal_mx(c("I(var1^2)" = -0.5, "I(var2^2)" = -0.5,
                         "hinge(var1):0:3" = -1.2), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  mx_lqphc_concave = list(
    model = minimal_mx(c(var1 = 0.2, var2 = -0.2, "I(var1^2)" = -0.8,
                         "I(var2^2)" = -0.8, "var1:var2" = 0.5, "hinge(var1):0:3" = -1.0,
                         "categorical(land_cover):forest" = 0.8), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  
  # --- FALSE cases (non-concave / open / saddle / bimodal) ---
  mx_1d_lq_concave = list(
    model = minimal_mx(c("(Intercept)" = -3.0, var1 = 0.3, "I(var1^2)" = 0.6),
                       varmin = c(var1 = -3), varmax = c(var1 = 3)),
    expected = FALSE
  ),
  mx_quad_bowl = list(
    model = minimal_mx(c("I(var1^2)" = 0.8, "I(var2^2)" = 0.6),
                       varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  mx_quad_saddle = list(
    model = minimal_mx(c("I(var1^2)" = -0.8, "I(var2^2)" = 0.6),
                       varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  mx_quad_ridge = list(
    model = minimal_mx(c("I(var1^2)" = -0.8, var2 = 0.5), varmin = vmin,
                       varmax = vmax),
    expected = FALSE
  ),
  mx_prod_only = list(
    model = minimal_mx(c("var1:var2" = 0.8), varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  mx_qp_saddle = list(
    model = minimal_mx(c("(Intercept)" = -2.0, "I(var1^2)" = -0.5,
                         "I(var2^2)" = -0.5, "var1:var2" = 1.5), varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  mx_hinge_u = list(
    model = minimal_mx(c("hinge(var1):-3:0" = -2.0, "hinge(var1):0:3" = 2.0,
                         "hinge(var2):-3:0" = 2.0, "hinge(var2):0:3" = -2.0), varmin = vmin,
                       varmax = vmax),
    expected = FALSE
  ),
  mx_hinge_monotone = list(
    model = minimal_mx(c("(Intercept)" = -5.0, "hinge(var1):-3:0" = 4.0,
                         "hinge(var2):-3:0" = 4.0), varmin = vmin, varmax = vmax),
    expected = FALSE
  )
)
# ----


# test cases for GLMs ----
xl <- list(land_cover = c("forest", "grass", "urban"))

glm_cases <- list(
  # --- NA cases ---
  glm_intercept = list(
    model = minimal_glm(c("(Intercept)" = -0.5), varmin = vmin, varmax = vmax),
    expected = NA
  ),
  glm_lin = list(
    model = minimal_glm(c("(Intercept)" = 0, var1 = 0.5, var2 = -0.3),
                        varmin = vmin, varmax = vmax),
    expected = NA
  ),
  glm_factor = list(
    model = minimal_glm(c("(Intercept)" = 0, land_covergrass = -0.5,
                          land_coverurban = -3.0), xlevels = xl, varmin = vmin, varmax = vmax),
    expected = NA
  ),
  glm_lin_factor = list(
    model = minimal_glm(c("(Intercept)" = 0, var1 = 0.4, var2 = 0.2,
                          land_covergrass = -0.5, land_coverurban = -3.0), xlevels = xl,
                        varmin = vmin, varmax = vmax),
    expected = NA
  ),
  
  # --- TRUE cases ---
  glm_1d_lq = list(
    model = minimal_glm(c("(Intercept)" = 1.0, var1 = 0.5, "I(var1^2)" = -0.8),
                        varmin = c(var1 = -3), varmax = c(var1 = 3)),
    expected = TRUE
  ),
  glm_quad_dome = list(
    model = minimal_glm(c("(Intercept)" = 1.0, "I(var1^2)" = -0.8,
                          "I(var2^2)" = -0.6), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  glm_lq_dome = list(
    model = minimal_glm(c("(Intercept)" = 1.0, var1 = 0.6, var2 = -0.4,
                          "I(var1^2)" = -0.8, "I(var2^2)" = -0.6), varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  glm_lqf_dome = list(
    model = minimal_glm(c("(Intercept)" = 1.0, var1 = 0.4, var2 = -0.3,
                          "I(var1^2)" = -0.7, "I(var2^2)" = -0.5, land_covergrass = -0.8,
                          land_coverurban = -4.0), xlevels = xl, varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  glm_lqp_ellipse = list(
    model = minimal_glm(c("(Intercept)" = 1.0, var1 = 0.3, var2 = -0.2,
                          "I(var1^2)" = -1.0, "I(var2^2)" = -0.8, "var1:var2" = 0.9),
                        varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  glm_lqpf_ellipse = list(
    model = minimal_glm(c("(Intercept)" = 1.0, var1 = 0.3, var2 = -0.2,
                          "I(var1^2)" = -1.0, "I(var2^2)" = -0.8, "var1:var2" = 0.9,
                          land_covergrass = -0.8, land_coverurban = -4.0), xlevels = xl,
                        varmin = vmin, varmax = vmax),
    expected = TRUE
  ),
  
  # --- FALSE cases ---
  glm_1d_lq_concave = list(
    model = minimal_glm(c("(Intercept)" = -3.0, var1 = 0.3, "I(var1^2)" = 0.6),
                        varmin = c(var1 = -3), varmax = c(var1 = 3)),
    expected = FALSE
  ),
  glm_quad_bowl = list(
    model = minimal_glm(c("(Intercept)" = -1.0, "I(var1^2)" = 0.8,
                          "I(var2^2)" = 0.6), varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  glm_quad_saddle = list(
    model = minimal_glm(c("(Intercept)" = 0, "I(var1^2)" = -0.8,
                          "I(var2^2)" = 0.6), varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  glm_quad_ridge = list(
    model = minimal_glm(c("(Intercept)" = 0.5, "I(var1^2)" = -0.8, var2 = 0.5),
                        varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  glm_prod_only = list(
    model = minimal_glm(c("(Intercept)" = 0, "var1:var2" = 0.8),
                        varmin = vmin, varmax = vmax),
    expected = FALSE
  ),
  glm_qp_saddle = list(
    model = minimal_glm(c("(Intercept)" = 0.5, "I(var1^2)" = -0.5,
                          "I(var2^2)" = -0.5, "var1:var2" = 1.5), varmin = vmin, varmax = vmax),
    expected = FALSE
  )
)
# ----



# test special cases of glmnet_mx (maxnet) ----
special_mx_cases <- list(
  mx_quad_thr = list(
    model = minimal_mx(c("(Intercept)" = -1.0, "I(var1^2)" = -0.8,
                         "I(var2^2)" = -0.6, "thresholds(var1):0" = 1.5), varmin = vmin,
                       varmax = vmax),
    expected = NA
  ),
  mx_qh_convex_jump = list(
    model = minimal_mx(c("(Intercept)" = -0.5, "I(var1^2)" = -0.7,
                         "I(var2^2)" = -0.6, "hinge(var1):0:0.8" = 2), varmin = vmin,
                       varmax = vmax),
    expected = FALSE
  ),
  mx_qh_bimodal = list(
    model = minimal_mx(c("(Intercept)" = -1.3, var1 = -4.2,
                         "I(var1^2)" = -1.6, "I(var2^2)" = -0.8, "hinge(var1):0:1.3" = 11.0),
                       varmin = vmin, varmax = vmax),
    expected = FALSE
  )
)
# ----

res_mx <- run_convex_tests(mx_cases)
res_glm <- run_convex_tests(glm_cases)
res_smx <- run_convex_tests(special_mx_cases)

all(res_mx$pass)
all(res_glm$pass)
all(res_smx$pass)

# Quick visual check GLM cases
x11()
par(mfrow = c(4, 4), mar = c(3, 3, 2.5, 1))
for (nm in names(glm_cases)) {
  plot_convex(glm_cases[[nm]]$model, fixed = list(land_cover = "forest"),
              title = nm)
}

# Quick visual check glmnet_mx cases
x11()
par(mfrow = c(6, 4), mar = c(2.5, 2.5, 2.5, 0.8))
for (nm in names(mx_cases)) {
  plot_convex(mx_cases[[nm]]$model, fixed = list(land_cover = "forest"),
              title = nm)
}


x11()
old_par <- par(mfrow = c(1, 3), mar = c(3, 3, 2.5, 1))
for (nm in names(special_mx_cases)) {
  plot_convex(special_mx_cases[[nm]]$model, title = nm)
}
