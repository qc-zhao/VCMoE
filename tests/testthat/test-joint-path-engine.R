test_that("joint-path Gaussian fits preserve the public vcmoe ABI for k = 2:10", {
  for (k in 2L:10L) {
    sim <- simulate_vcmoe_gaussian(
      n = max(70L, 12L * k),
      k = k,
      seed = 8100L + k,
      separation = 1.7
    )
    fit <- suppressWarnings(vcmoe_fit(
      y ~ 1 | 1,
      data = sim$data,
      u = "u",
      k = k,
      bandwidth = 0.55,
      u_grid = 0.5,
      engine = "joint_path_em",
      control = list(
        maxit = 2L,
        n_starts = 1L,
        seed = 8200L + k,
        warn_ambiguous = FALSE
      )
    ))
    expect_s3_class(fit, "vcmoe")
    expect_identical(fit$engine_id, "joint_path_em")
    expect_identical(fit$diagnostics$engine, "joint_path_em")
    expect_equal(dim(coef(fit, "expert")), c(1L, k, 1L))
    expect_equal(dim(predict(fit, type = "posterior")), c(nrow(sim$data), k))
    expect_equal(
      rowSums(predict(fit, type = "posterior")),
      rep(1, nrow(sim$data)),
      tolerance = 1e-8
    )
    expect_true(all(is.finite(predict(fit, type = "mean"))))
  }
})

test_that("joint-path Binomial and NB offset fits return finite family outputs", {
  grouped <- simulate_vcmoe_binomial(
    n = 90, k = 2, seed = 8301, separation = 1.5, trials = 8
  )
  grouped_fit <- suppressWarnings(vcmoe_fit(
    cbind(success, failure) ~ z1 | x1,
    data = grouped$data,
    u = "u",
    family = "binomial",
    bandwidth = 0.45,
    u_grid = c(0.3, 0.7),
    engine = "joint_path_em",
    control = list(maxit = 6L, n_starts = 1L, seed = 8302, warn_ambiguous = FALSE)
  ))
  expect_identical(grouped_fit$engine_id, "joint_path_em")
  expect_true(all(predict(grouped_fit, type = "mean") >= 0))
  expect_true(all(predict(grouped_fit, type = "mean") <= 1))

  nb <- simulate_vcmoe_negbin(n = 90, k = 2, seed = 8401, separation = 1.5)
  nb_fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 + offset(log_size_factor) | x1,
    data = nb$data,
    u = "u",
    family = "negative-binomial",
    bandwidth = 0.45,
    u_grid = c(0.3, 0.7),
    engine = "joint_path_em",
    control = list(maxit = 6L, n_starts = 1L, seed = 8402, warn_ambiguous = FALSE)
  ))
  expect_identical(nb_fit$engine_id, "joint_path_em")
  expect_true(all(is.finite(coef(nb_fit, "theta"))))
  expect_true(all(coef(nb_fit, "theta") > 0))
  expect_true(all(is.finite(predict(nb_fit, type = "mean"))))

  for (fit in list(grouped_fit, nb_fit)) {
    grouped_case <- identical(fit$family, "binomial")
    block <- if (grouped_case) "gating" else "expert"
    data <- if (grouped_case) grouped$data else nb$data
    result <- suppressWarnings(vcmoe_glrt(
      fit, data, test = "constant_block", coefficient_set = block, control = list(maxit = 2L)
    ))
    constraint <- VCMoE:::.vcmoe_glrt_constraint(fit, "constant_block", block, NULL, NULL)
    full <- lapply(seq_along(fit$u_grid), function(i) VCMoE:::.vcmoe_dev_parameter_vector(fit, i))
    null <- lapply(seq_along(fit$u_grid), function(i) {
      VCMoE:::.vcmoe_dev_parameter_vector(result$null_fit, i)
    })
    for (parameter in constraint$shared_parameters) {
      path <- vapply(full, `[[`, numeric(1), parameter)
      level <- mean(stats::approx(fit$u_grid, path, fit$fitted$u, rule = 2)$y)
      expect_equal(vapply(null, `[[`, numeric(1), parameter), rep(level, length(path)), tolerance = 1e-9)
    }
    for (parameter in constraint$fixed_zero_parameters) {
      expect_equal(vapply(null, `[[`, numeric(1), parameter), rep(0, length(null)))
    }
  }
})

test_that("joint-path dense-grid and progress guardrails are active", {
  sim <- simulate_vcmoe_gaussian(n = 30, k = 2, seed = 8501)
  expect_error(
    vcmoe_fit(
      y ~ z1 | x1,
      data = sim$data,
      u = "u",
      bandwidth = 0.4,
      u_grid = sort(unique(sim$data$u)),
      engine = "joint_path_em",
      control = list(maxit = 1L, n_starts = 1L, seed = 8502)
    ),
    "dense-grid guard"
  )

  progress <- tempfile(fileext = ".csv")
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.4,
    u_grid = c(0.3, 0.7),
    engine = "joint_path_em",
    progress = progress,
    control = list(maxit = 2L, n_starts = 1L, seed = 8503, warn_ambiguous = FALSE)
  ))
  expect_true(file.exists(progress))
  progress_rows <- utils::read.csv(progress)
  expect_true(all(c("fit_started", "joint_path_iteration", "fit_finished") %in%
    progress_rows$event))
  expect_equal(sum(fit$diagnostics$joint_path_assignment$n_assigned), nrow(sim$data))
})

test_that("joint-path reports a maxit hit explicitly", {
  sim <- simulate_vcmoe_gaussian(n = 45, k = 2, seed = 8551)
  warnings <- character(0L)
  fit <- withCallingHandlers(
    vcmoe_fit(
      y ~ z1 | x1,
      data = sim$data,
      u = "u",
      bandwidth = 0.45,
      u_grid = c(0.3, 0.7),
      engine = "joint_path_em",
      control = list(
        maxit = 1L,
        n_starts = 1L,
        seed = 8552,
        warn_ambiguous = FALSE
      )
    ),
    warning = function(condition) {
      warnings <<- c(warnings, conditionMessage(condition))
      invokeRestart("muffleWarning")
    }
  )
  expect_false(fit$diagnostics$joint_path_converged)
  expect_true(any(grepl("did not converge", warnings, fixed = TRUE)))
})

test_that("joint-path analytic and bootstrap inference preserve the engine", {
  sim <- simulate_vcmoe_gaussian(n = 75, k = 2, seed = 8601, separation = 1.7)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.45,
    u_grid = c(0.3, 0.7),
    engine = "joint_path_em",
    control = list(maxit = 8L, n_starts = 1L, seed = 8602, warn_ambiguous = FALSE)
  ))
  band <- NULL
  expect_warning(
    band <- vcmoe_confband(
      fit,
      level = 0.90,
      coefficient_set = c("expert", "gating", "sigma"),
      strict = FALSE
    ),
    "cross-grid responsibility uncertainty"
  )
  expect_s3_class(band, "vcmoe_confband")
  expect_identical(band$settings$engine_id, "joint_path_em")
  expect_identical(
    band$settings$covariance_target,
    "observed_local_marginal_likelihood"
  )
  expect_identical(
    band$settings$estimator_covariance_match,
    "asymptotic_plugin_not_exact_finite_grid_match"
  )
  expect_false(band$settings$shared_path_uncertainty_accounted)
  expect_false(band$settings$label_uncertainty_accounted)
  expect_identical(
    band$settings$coverage_theory,
    "local_likelihood_asymptotic_plugin_not_finite_grid_joint_path_theory"
  )
  expect_true(all(c(
    "covariance_target",
    "estimator_covariance_match",
    "shared_path_uncertainty_accounted",
    "label_uncertainty_accounted",
    "coverage_theory"
  ) %in% names(band$intervals)))
  expect_identical(
    band$settings$estimating_equation,
    "joint_path_observed_local_likelihood_plugin"
  )
  expect_identical(
    band$settings$covariance_scope,
    "local_asymptotic_plugin_excludes_finite_grid_cross_grid_coupling"
  )
  expect_true(all(c("score_sum_max", "score_imbalance_max") %in%
    names(band$diagnostics)))
  expect_true(all(band$intervals$status %in% c("ok", "warning", "blocked")))
  expect_gt(nrow(band$intervals), 0L)

  boot <- suppressWarnings(vcmoe_bootstrap(
    fit,
    sim$data,
    B = 2L,
    seed = 8603,
    min_successful = 2L,
    keep_fits = TRUE,
    control = list(maxit = 3L, n_starts = 1L, warn_ambiguous = FALSE)
  ))
  expect_identical(boot$settings$engine_id, "joint_path_em")
  expect_true(all(vapply(
    boot$fits,
    function(x) identical(x$engine_id, "joint_path_em"),
    logical(1L)
  )))
})

test_that("joint-path reduced fits and GLRTs share the selected null method", {
  sim <- simulate_vcmoe_gaussian(n = 80, k = 2, seed = 8701, separation = 1.7)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.45,
    u_grid = c(0.25, 0.5, 0.75),
    engine = "joint_path_em",
    control = list(maxit = 8L, n_starts = 1L, seed = 8702, warn_ambiguous = FALSE)
  ))
  reduce <- function(constrain, ...) suppressWarnings(vcmoe_fit_reduced(
    fit, constrain = constrain, control = list(maxit = 2L, ...)
  ))
  cases <- list(gating_constant = c("constant_block", "gating"),
                expert_constant = c("constant_block", "expert"),
                all_constant = c("constant_all", "expert"))
  for (constrain in names(cases)) {
    case <- cases[[constrain]]
    reduced <- reduce(constrain)
    glrt_null <- suppressWarnings(vcmoe_glrt(
      fit, sim$data, test = case[[1L]], coefficient_set = case[[2L]], control = list(maxit = 2L)
    ))$null_fit
    expect_identical(reduced$reduced_model$null_method, "plugin")
    expect_identical(reduced$reduced_model$null_engine, "joint_path_em_constrained_null")
    expect_identical(reduced$reduced_model$null_averaging_measure, "full_path_observation_mean")
    expect_equal(reduced$coefficients, glrt_null$coefficients)
    expect_equal(reduced$posterior, glrt_null$posterior)
    expect_identical(reduced$reduced_model$null_convergence, glrt_null$diagnostics$glrt_null_optim_convergence)
    expect_true(all(is.finite(predict(reduced, type = "mean"))))
  }
  plugin <- reduce("gating_constant", null_method = "plugin")
  expect_equal(plugin$coefficients, reduce("gating_constant")$coefficients)
  expect_true(all(apply(plugin$coefficients$gating, c(2L, 3L), stats::sd) < 1e-10))

  for (weight in c("uniform", "sample_weighted")) {
    legacy <- reduce("gating_constant", null_projection = weight)
    projection <- reduce("gating_constant", null_method = "projection", null_projection = weight)
    expect_identical(legacy$reduced_model$null_method, "projection")
    measure <- if (weight == "uniform") "uniform_grid" else "nearest_grid_assignment_frequency"
    expect_identical(legacy$reduced_model$null_averaging_measure, measure)
    expect_equal(legacy$coefficients, projection$coefficients)
    expect_error(reduce("gating_constant", null_method = "plugin", null_projection = weight), "null_projection")
  }
  expect_equal(reduce("gating_constant", null_method = "projection")$coefficients,
               reduce("gating_constant", null_projection = "uniform")$coefficients)

  run <- function(..., source_fit = fit) suppressWarnings(vcmoe_glrt(
    source_fit, sim$data, test = "coefficient", coefficient_set = "expert", component = 1,
    term = "z1", control = list(maxit = 4L, ...)
  ))
  glrt <- run()
  expect_identical(
    glrt$null_fit$diagnostics$glrt_null_engine,
    "joint_path_em_constrained_null"
  )
  expect_identical(
    glrt$null_fit$diagnostics$glrt_statistic_criterion,
    "nearest_grid_sample_loglik"
  )
  expect_identical(glrt$settings$null_method, "plugin")
  expect_identical(glrt$settings$null_averaging_measure, "full_path_observation_mean")
  path <- fit$coefficients$expert[, 1L, "z1"]
  level <- mean(stats::approx(fit$u_grid, path, xout = fit$fitted$u, rule = 2)$y)
  expect_equal(as.numeric(glrt$null_fit$coefficients$expert[, 1L, "z1"]),
               rep(level, length(path)), tolerance = 1e-10)
  expect_equal(as.numeric(glrt$null_fit$coefficients$expert_slope[, 1L, "z1"]),
               rep(0, length(path)))
  expect_equal(glrt$lambda, run(null_method = "plugin")$lambda)

  projection <- run(null_method = "projection")
  expect_identical(projection$settings$null_averaging_measure, "uniform_grid")
  expect_identical(projection$settings$null_method, "projection")
  expect_equal(projection$null_fit$coefficients, run(null_projection = "uniform")$null_fit$coefficients)
  expect_null(run(source_fit = projection$null_fit)$null_fit$diagnostics$glrt_null_projection)
  expect_null(run(null_method = "projection", source_fit = glrt$null_fit)$null_fit$diagnostics$glrt_null_fixed_values)
  weighted <- run(null_projection = "sample_weighted")
  expect_identical(weighted$settings$null_method, "projection")
  expect_identical(weighted$settings$null_averaging_measure, "nearest_grid_assignment_frequency")
  expect_equal(weighted$lambda, run(null_method = "projection", null_projection = "sample_weighted")$lambda)
  expect_error(run(null_projection = "median"), "should be one of")
  expect_error(run(null_method = "bogus"), "null_method|should be one of")
  for (weight in c("uniform", "sample_weighted")) {
    expect_error(run(null_method = "plugin", null_projection = weight), "null_projection")
  }
  expect_false(glrt$settings$constrained_mle)
  expect_identical(glrt$settings$theory_status, "analytic_calibration_approximate")
  expect_identical(glrt$lambda_type, "observation")
  expect_equal(glrt$full_loglik, VCMoE:::.vcmoe_glrt_observation_loglik(fit), tolerance = 1e-8)
  expect_equal(
    glrt$lambda_fit_objective,
    VCMoE:::.vcmoe_glrt_global_pseudologlik(fit) -
      VCMoE:::.vcmoe_glrt_global_pseudologlik(glrt$null_fit),
    tolerance = 1e-8
  )
  expect_equal(
    utils::tail(fit$diagnostics$joint_path_trace$objective, 1L),
    VCMoE:::.vcmoe_glrt_global_pseudologlik(fit),
    tolerance = 1e-8
  )
  expect_true(is.data.frame(glrt$null_fit$diagnostics$joint_path_trace))
  expect_gt(nrow(glrt$null_fit$diagnostics$joint_path_trace), 0L)
})

test_that("joint-path projected null uses observation-assignment weights", {
  grid_parameters <- list(
    c(shared = 1, fixed = 7),
    c(shared = 4, fixed = 8),
    c(shared = 10, fixed = 9)
  )
  constraint <- list(
    shared_parameters = "shared",
    fixed_zero_parameters = "fixed"
  )
  projected <- VCMoE:::.vcmoe_glrt_project_grid_parameters(
    grid_parameters,
    constraint,
    projection_weights = c(8, 2, 0)
  )
  expect_equal(
    vapply(projected$parameters, `[[`, numeric(1L), "shared"),
    rep(1.6, 3L)
  )
  expect_equal(
    vapply(projected$parameters, `[[`, numeric(1L), "fixed"),
    rep(0, 3L)
  )
  expect_identical(
    projected$projection$averaging_measure,
    "nearest_grid_assignment_frequency"
  )
  expect_equal(projected$projection$weight_sum, 10)
  expect_equal(projected$projection$nonzero_grid_points, 2L)
  expect_error(
    VCMoE:::.vcmoe_glrt_project_grid_parameters(
      grid_parameters,
      constraint,
      projection_weights = c(0, 0, 0)
    ),
    "positive sum"
  )
})

test_that("joint-path null failures propagate and nonconvergence blocks GLRT", {
  sim <- simulate_vcmoe_gaussian(n = 80, k = 2, seed = 8721, separation = 1.7)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.45,
    u_grid = c(0.25, 0.5, 0.75),
    engine = "joint_path_em",
    control = list(maxit = 8L, n_starts = 1L, seed = 8722, warn_ambiguous = FALSE)
  ))
  constraint <- VCMoE:::.vcmoe_glrt_constraint(
    fit,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1"
  )
  broken <- fit
  broken$fitted <- NULL
  expect_error(
    VCMoE:::.vcmoe_glrt_null_fit(broken, constraint),
    "fit\\$fitted"
  )

  glrt <- suppressWarnings(vcmoe_glrt(
    fit,
    sim$data,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1",
    calibration = "none",
    control = list(maxit = 1L)
  ))
  # A null fit stopped at its iteration limit warns by default and blocks
  # under `strict = TRUE`.
  expect_identical(glrt$status, "warning")
  expect_false(glrt$null_converged)
  expect_true("null_optimizer_not_fully_converged" %in% glrt$warnings)
  expect_identical(glrt$settings$null_method, "plugin")
  strict <- suppressWarnings(vcmoe_glrt(
    fit,
    sim$data,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1",
    calibration = "none",
    control = list(maxit = 1L, strict = TRUE)
  ))
  expect_identical(strict$status, "blocked")
  expect_match(strict$block_reason, "null_optimizer_not_fully_converged")
  expect_warning(
    reduced <- vcmoe_fit_reduced(fit, "expert_constant", control = list(maxit = 1L)),
    "did not converge"
  )
  expect_identical(reduced$reduced_model$null_method, "plugin")
  expect_identical(reduced$reduced_model$null_convergence, 1L)
  expect_error(
    vcmoe_fit_reduced(
      fit,
      constrain = "expert_constant",
      control = list(maxit = 1L, strict = TRUE)
    ),
    "did not converge"
  )
})

test_that("local-grid GLRT retains the constrained BFGS null engine", {
  sim <- simulate_vcmoe_gaussian(n = 55, k = 2, seed = 8751, separation = 1.5)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.45,
    u_grid = c(0.35, 0.65),
    control = list(maxit = 5L, n_starts = 1L, seed = 8752, warn_ambiguous = FALSE)
  ))
  glrt <- suppressWarnings(vcmoe_glrt(
    fit,
    sim$data,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1",
    calibration = "none",
    control = list(maxit = 3L, strict = FALSE)
  ))
  expect_identical(
    glrt$null_fit$diagnostics$glrt_null_engine,
    "local_grid_bfgs_constrained_null"
  )
  expect_identical(
    glrt$settings$statistic_criterion,
    "observation_level_mixture_loglik_interpolated_paths"
  )
  expect_identical(glrt$settings$theory_status, "analytic_calibration_not_validated_for_local_grid_fits")
  expect_identical(glrt$settings$null_method, "bfgs")
  reduced <- suppressWarnings(vcmoe_fit_reduced(fit, "gating_constant", control = list(maxit = 2L)))
  expect_identical(reduced$reduced_model$null_method, "bfgs")
  expect_identical(reduced$reduced_model$null_engine, "local_grid_bfgs_constrained_null")
  expect_error(vcmoe_fit_reduced(fit, control = list(null_method = "plugin")), "joint-path")
  expect_error(vcmoe_glrt(fit, sim$data, term = "z1", control = list(null_method = "plugin")),
               "joint-path")
  expect_true(glrt$settings$constrained_mle)
  legacy <- suppressWarnings(vcmoe_glrt(
    fit, sim$data, test = "coefficient", coefficient_set = "expert", component = 1, term = "z1",
    calibration = "none", control = list(maxit = 3L, lambda_type = "fit_objective")
  ))
  expect_identical(legacy$settings$statistic_criterion, "summed_grid_local_loglik")
  expect_equal(legacy$lambda, legacy$lambda_grid_sum)
  expect_equal(legacy$lambda_observation, glrt$lambda)
})

test_that("GLRT defaults to an uncalibrated statistic", {
  sim <- simulate_vcmoe_gaussian(n = 55, k = 2, seed = 8761, separation = 1.5)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.45,
    u_grid = c(0.35, 0.65),
    control = list(maxit = 20L, n_starts = 1L, seed = 8762, warn_ambiguous = FALSE)
  ))
  glrt <- suppressWarnings(vcmoe_glrt(
    fit,
    sim$data,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1",
    control = list(maxit = 100L, strict = FALSE)
  ))
  expect_identical(glrt$settings$calibration, "none")
  expect_identical(
    glrt$settings$calibration_status,
    if (identical(glrt$status, "blocked")) "blocked" else "not_requested"
  )
  expect_true(is.na(glrt$p_value))
})

test_that("joint-path GLRT bootstrap recomputes the plug-in level from each full refit", {
  sim <- simulate_vcmoe_gaussian(n = 60, k = 2, seed = 8771, separation = 2.0)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth = 0.60,
    u_grid = 0.50,
    engine = "joint_path_em",
    control = list(maxit = 60L, n_starts = 1L, seed = 8772, warn_ambiguous = FALSE)
  ))
  # A single-grid path has one level. Capture the selected component after
  # label matching so that each null is compared with its own full fit.
  fit_null <- VCMoE:::.vcmoe_glrt_null_fit
  levels <- list()
  record_null <- function(fit, constraint, ...) {
    null <- fit_null(fit, constraint, ...)
    component <- constraint$component
    levels[[length(levels) + 1L]] <<- c(
      full = unname(fit$coefficients$expert[1L, component, "z1"]),
      null = unname(null$coefficients$expert[1L, component, "z1"])
    )
    null
  }
  testthat::local_mocked_bindings(.vcmoe_glrt_null_fit = record_null, .package = "VCMoE")
  glrt <- suppressWarnings(vcmoe_glrt(
    fit,
    sim$data,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1",
    calibration = "bootstrap",
    B = 2L,
    seed = 8773,
    control = list(maxit = 200L, reltol = 1e-5, strict = FALSE),
    refit_control = list(
      maxit = 60L,
      n_starts = 1L,
      warn_ambiguous = FALSE
    )
  ))
  expect_false(identical(glrt$status, "blocked"))
  expect_identical(glrt$settings$calibration_status, "parametric_bootstrap")
  expect_equal(nrow(glrt$replicate_summary), 2L)
  expect_identical(glrt$replicate_summary$null_method, rep("plugin", 2L))
  expect_length(levels, 3L)
  levels <- do.call(rbind, levels)
  expect_equal(levels[, "full"], levels[, "null"], tolerance = 1e-10)
  expect_true(all(abs(levels[-1L, "full"] - levels[1L, "full"]) > 1e-6))
  draws <- glrt$replicate_summary
  expect_true(any(draws$status == "ok"))
  expect_equal(draws$status == "ok", is.na(draws$block_reason))
  expect_true(all(draws$lambda_fit_objective[draws$status == "ok"] >= -1e-7))
  expect_true(all(glrt$replicate_summary$engine_id == "joint_path_em"))
  expect_true(all(
    glrt$replicate_summary$null_engine_id == "joint_path_em_constrained_null"
  ))
  expect_true(all(glrt$replicate_summary$null_convergence == 0L))
})

test_that("bandwidth selection uses one engine consistently", {
  sim <- simulate_vcmoe_gaussian(n = 60, k = 2, seed = 8801, separation = 1.5)
  selection <- suppressWarnings(vcmoe_select_bandwidth(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    bandwidth_grid = 0.45,
    folds = 2L,
    u_grid = c(0.35, 0.65),
    engine = "joint_path_em",
    control = list(maxit = 3L, n_starts = 1L, seed = 8802, warn_ambiguous = FALSE),
    seed = 8803
  ))
  expect_identical(selection$settings$engine, "joint_path_em")
  expect_true(all(selection$cv_details$engine_id == "joint_path_em"))
  expect_identical(selection$fit$engine_id, "joint_path_em")
})

test_that("Binomial and NB bootstrap refits preserve joint-path EM", {
  grouped <- simulate_vcmoe_binomial(
    n = 80, k = 2, seed = 8901, separation = 1.8, trials = 8
  )
  grouped_fit <- suppressWarnings(vcmoe_fit(
    cbind(success, failure) ~ z1 | x1,
    data = grouped$data,
    u = "u",
    family = "binomial",
    bandwidth = 0.50,
    u_grid = 0.50,
    engine = "joint_path_em",
    control = list(maxit = 6L, n_starts = 1L, seed = 8902, warn_ambiguous = FALSE)
  ))
  grouped_boot <- suppressWarnings(vcmoe_bootstrap(
    grouped_fit,
    grouped$data,
    B = 2L,
    seed = 8903,
    min_successful = 2L,
    keep_fits = TRUE,
    control = list(maxit = 3L, n_starts = 1L, warn_ambiguous = FALSE)
  ))
  expect_length(grouped_boot$fits, 2L)
  expect_true(all(vapply(
    grouped_boot$fits,
    function(x) identical(x$engine_id, "joint_path_em"),
    logical(1L)
  )))

  nb <- simulate_vcmoe_negbin(
    n = 90, k = 2, seed = 8911, separation = 1.8, mean_count = 8
  )
  nb_fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 + offset(log_size_factor) | x1,
    data = nb$data,
    u = "u",
    family = "negative-binomial",
    bandwidth = 0.55,
    u_grid = 0.50,
    engine = "joint_path_em",
    control = list(maxit = 6L, n_starts = 1L, seed = 8912, warn_ambiguous = FALSE)
  ))
  nb_band <- suppressWarnings(vcmoe_confband(
    nb_fit,
    level = 0.90,
    coefficient_set = c("expert", "gating", "theta"),
    strict = FALSE
  ))
  expect_identical(nb_band$settings$engine_id, "joint_path_em")
  expect_true(any(
    nb_band$intervals$coefficient_set == "nuisance" &
      nb_band$intervals$term == "log_theta"
  ))

  nb_boot <- suppressWarnings(vcmoe_bootstrap(
    nb_fit,
    nb$data,
    B = 2L,
    seed = 8913,
    min_successful = 2L,
    keep_fits = TRUE,
    control = list(maxit = 3L, n_starts = 1L, warn_ambiguous = FALSE)
  ))
  expect_length(nb_boot$fits, 2L)
  expect_true(all(vapply(
    nb_boot$fits,
    function(x) identical(x$engine_id, "joint_path_em"),
    logical(1L)
  )))
})

test_that("K=3 joint-path inference uses the common fitted-object ABI", {
  sim <- simulate_vcmoe_gaussian(n = 100, k = 3, seed = 8921, separation = 1.8)
  fit <- suppressWarnings(vcmoe_fit(
    y ~ z1 | x1,
    data = sim$data,
    u = "u",
    k = 3,
    bandwidth = 0.50,
    u_grid = c(0.30, 0.70),
    engine = "joint_path_em",
    control = list(maxit = 6L, n_starts = 1L, seed = 8922, warn_ambiguous = FALSE)
  ))
  band <- suppressWarnings(vcmoe_confband(
    fit,
    coefficient_set = c("expert", "gating", "sigma"),
    strict = FALSE
  ))
  expect_s3_class(band, "vcmoe_confband")
  expect_identical(band$settings$engine_id, "joint_path_em")

  reduced <- suppressWarnings(vcmoe_fit_reduced(
    fit,
    constrain = "gating_constant",
    control = list(maxit = 3L, strict = FALSE)
  ))
  expect_identical(
    reduced$diagnostics$glrt_null_engine,
    "joint_path_em_constrained_null"
  )
  expect_true(all(is.finite(predict(reduced, type = "mean"))))

  glrt <- suppressWarnings(vcmoe_glrt(
    fit,
    sim$data,
    test = "coefficient",
    coefficient_set = "expert",
    component = 1,
    term = "z1",
    calibration = "none",
    control = list(maxit = 3L, strict = FALSE)
  ))
  expect_identical(
    glrt$null_fit$diagnostics$glrt_null_engine,
    "joint_path_em_constrained_null"
  )

  boot <- suppressWarnings(vcmoe_bootstrap(
    fit,
    sim$data,
    B = 2L,
    seed = 8923,
    min_successful = 2L,
    keep_fits = TRUE,
    control = list(maxit = 3L, n_starts = 1L, warn_ambiguous = FALSE)
  ))
  expect_length(boot$fits, 2L)
  expect_true(all(vapply(
    boot$fits,
    function(x) identical(x$engine_id, "joint_path_em"),
    logical(1L)
  )))
})
