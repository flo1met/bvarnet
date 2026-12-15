test_that("joint and single-node packed ordinal densities and gradients match R", {
  skip_if_no_stan_compile("model_ordinal")
  skip_if_not_installed("Rcpp")
  for (prior_family in c("normal", "student_t", "cauchy")) {
    priors <- set_priors(kappa = prior(prior_family, loc = .7, scale = 1.3, df = 5))
    for (empty_x in c(FALSE, TRUE)) {
      sd <- category_standata(re = !empty_x, empty_x = empty_x, K = 2L)
      for (field in c("family_int", "loc", "scale", "df")) {
        name <- if (field == "family_int") "prior_kappa_fam" else paste0("kappa_", field)
        sd[[name]] <- priors$kappa[[field]]
      }
      d <- category_data()
      spec <- .resolve_ordinal_categories(d, c("ordinal", "ordinal", "gaussian"),
                                          c("a", "b", "g"), list(a = 0:1, b = c(1, 2, 4)))
      shared <- .to_stan_data_shared(d, "id", "t", c("a", "b", "g"),
        if (empty_x) character() else "x", K = 2,
        re_cols = if (empty_x) character() else "Intercept", category_spec = spec)
      node <- .to_stan_data_node(shared, 1L, "ordinal", priors)
      for (data in list(sd, node)) {
        pars <- category_parameters(data)
        fit <- centered_fixed_fit(data, pars, "ordinal")
        init <- .bvarnet_centered_init(pars, data, "ordinal", 1)[[1]]
        uv <- fit$unconstrain_variables(init)
        reference <- reference_density(pars, data, "ordinal")
        expect_equal(fit$log_prob(uv, jacobian = FALSE), unname(reference["total"]), tolerance = 1e-9)
        expect_equal(fit$log_prob(uv, jacobian = FALSE) - reference[["likelihood"]], reference[["prior"]], tolerance = 1e-9)
        public <- fit$constrain_variables(uv)
        expect_equal(as.numeric(public$kappa_packed), unlist(pars$kappa, use.names = FALSE), tolerance = 1e-12)
        target <- function(v) reference_density(reference_from_sampled(
          fit$constrain_variables(v, transformed_parameters = FALSE, generated_quantities = FALSE),
          data, "ordinal"), data, "ordinal")[["total"]]
        numerical <- vapply(seq_along(uv), function(i) {
          step <- 1e-5 * max(1, abs(uv[i])); plus <- minus <- uv
          plus[i] <- plus[i] + step; minus[i] <- minus[i] - step
          (target(plus) - target(minus)) / (2 * step)
        }, numeric(1))
        expect_equal(as.numeric(fit$grad_log_prob(uv, jacobian = FALSE)), numerical, tolerance = 2e-5)
        names_out <- dimnames(.bvarnet_public_draws(fit$draws(format = "array"), data))[[3]]
        expect_setequal(grep("^kappa\\[", names_out, value = TRUE), .ordinal_threshold_names(data$C))
      }
    }
  }
})

test_that("equal-count distinct values have the intended compiled likelihood", {
  skip_if_no_stan_compile("model_ordinal")
  skip_if_not_installed("Rcpp")
  d <- category_data(); d$a <- rep(0:3, 6); d$b <- rep(1:4, 6)
  sd <- to_stan_data(d, "ordinal", "id", "t", c("a", "b"), "x", K = 1,
                     categories = list(a = 0:3, b = 1:4))
  pars <- category_parameters(sd)
  fit <- centered_fixed_fit(sd, pars, "ordinal")
  uv <- fit$unconstrain_variables(.bvarnet_centered_init(pars, sd, "ordinal", 1)[[1]])
  expect_equal(fit$log_prob(uv, jacobian = FALSE), reference_density(pars, sd, "ordinal")[["total"]], tolerance = 1e-9)
  bad <- .bvarnet_sampling_data(sd); bad$Y[1, 1] <- 5L
  expect_warning(invalid_fit <- compile_stan_source("model_ordinal")$sample(data = bad, chains = 1,
    iter_warmup = 0, iter_sampling = 1, fixed_param = TRUE, init = 0,
    refresh = 0, show_messages = FALSE), "No chains finished")
  expect_true(any(invalid_fit$return_codes() != 0))
})

test_that("singleton arrays and named ragged initializers survive CmdStan JSON", {
  skip_if_no_stan_compile("model_ordinal")
  skip_if_not_installed("Rcpp")
  for (support in list(0:1, 1:2)) for (K in 1:2) {
    d <- category_data(); d$a <- d$a + min(support)
    sd <- to_stan_data(d, "ordinal", "id", "t", "a", character(), K = K, categories = support)
    pars <- category_parameters(sd); names(pars$kappa) <- "a"
    mapped <- .bvarnet_centered_init(pars, sd, "ordinal", 1)[[1]]
    expect_identical(dim(sd$C), 1L)
    expect_identical(dim(sd$threshold_offset), 1L)
    expect_identical(dim(mapped$kappa_centered_packed), 1L)
    data_file <- tempfile(fileext = ".json"); init_file <- tempfile(fileext = ".json")
    cmdstanr::write_stan_json(.bvarnet_sampling_data(sd), data_file)
    cmdstanr::write_stan_json(mapped, init_file)
    data_json <- jsonlite::fromJSON(data_file, simplifyVector = FALSE)
    init_json <- jsonlite::fromJSON(init_file, simplifyVector = FALSE)
    expect_type(data_json$C, "list"); expect_type(data_json$threshold_offset, "list")
    expect_type(init_json$kappa_centered_packed, "list")
    fit <- centered_fixed_fit(sd, pars, "ordinal")
    expect_true(all(fit$return_codes() == 0))
  }
  sd <- category_standata(); pars <- category_parameters(sd)
  # Reorder correctly by name, independently of list position.
  pars$kappa <- setNames(category_parameters(sd)$kappa, names(sd$categories))[rev(names(sd$categories))]
  mapped <- .bvarnet_centered_init(pars, sd, "ordinal", 1)[[1]]
  expected <- category_parameters(sd)
  expect_equal(mapped, .bvarnet_centered_init(expected, sd, "ordinal", 1)[[1]])
  path <- tempfile(fileext = ".json")
  jsonlite::write_json(pars, path, auto_unbox = TRUE)
  expect_equal(mapped, .bvarnet_centered_init(path, sd, "ordinal", 1)[[1]])
  bad <- pars; bad$kappa[[1]] <- numeric()
  expect_error(.bvarnet_centered_init(bad, sd, "ordinal", 1), "length C")
  bad <- pars; names(bad$kappa)[1] <- "unknown"
  expect_error(.bvarnet_centered_init(bad, sd, "ordinal", 1), "names must match")
  bad <- pars; bad$kappa_centered_packed <- 0
  expect_error(.bvarnet_centered_init(bad, sd, "ordinal", 1), "use public")
})

test_that("public joint and mixed fits expose ragged thresholds with declared categories", {
  skip_if_no_stan_compile("model_ordinal")
  skip_if_no_stan_compile("model_gaussian")
  d <- category_data()
  d$positive <- d$a + 1L
  cases <- list(
    list(cols = c("a", "b", "c"), family = "ordinal", categories = list(a = 0:1, b = c(1, 2, 4), c = 0:4)),
    list(cols = c("a", "g", "b"), family = c("ordinal", "gaussian", "ordinal"), categories = list(b = c(1, 2, 4), a = 0:1)),
    list(cols = "a", family = "ordinal", categories = 0:1),
    list(cols = c("a", "b"), family = c("ordinal", "ordinal"), categories = list(a = 0:3, b = 1:4)),
    list(cols = c("positive", "b"), family = c("ordinal", "ordinal"), categories = NULL))
  for (case in cases) {
    args <- list(id_col = "id", time_col = "t", data = d, y_cols = case$cols,
      x_cols = "x", family = case$family, categories = case$categories,
      K = 1, chains = 1, cores = 1, iter = 60, warmup = 60, seed = 124,
      refresh = 0, init = function(node_id = NULL) {
        ordinal <- is.null(node_id) || case$family[node_id] == "ordinal"
        p <- if (is.null(node_id)) length(case$cols) else 1L
        if (ordinal) {
          names <- if (is.null(node_id)) case$cols else case$cols[node_id]
          spec <- .resolve_ordinal_categories(d, case$family, case$cols, case$categories)[names]
          list(beta = matrix(0, 1, p), phi = matrix(0, length(case$cols), p),
               kappa = lapply(spec, function(x) rep(0, length(x) - 1L)))
        } else list(beta = matrix(0, 2, 1), phi = matrix(0, length(case$cols), 1))
      })
    # Joint initializers do not take node_id; mixed ones do.
    if (length(unique(case$family)) == 1L) args$init <- args$init()
    fit <- suppressWarnings(do.call(bvar, args))
    removed <- suppressWarnings(do.call(bvar, c(args, list(save_data = FALSE))))
    expect_true(all(fit$return_codes == 0))
    expect_identical(fit$draws, removed$draws)
    expect_null(removed$standata)
    expect_identical(fit$model_info, removed$model_info)
    spec <- .resolve_ordinal_categories(d, case$family, case$cols, case$categories)
    ids <- match(names(spec), case$cols)
    expect_setequal(colnames(extract_draws(fit, "kappa")), .ordinal_threshold_names(lengths(spec), ids))
    expect_identical(fit$model_info$categories, spec)
    rows <- fit$standata$row_map
    for (name in names(spec)) {
      expect_equal(fit$standata$Y[, name], match(d[[name]][rows], spec[[name]]))
      expect_equal(fit$standata$B[, paste0("lag1_", name)], d[[name]][rows - 1L])
    }
    expect_false(any(grepl("packed|centered", dimnames(fit$draws)[[3]])))
    expect_equal(summary(fit), summary(removed))
    expect_equal(extract_temporal(fit), extract_temporal(removed))
    expect_equal(extract_network_matrix(fit), extract_network_matrix(removed))
    expect_output(print(removed), "ordinal")
  }
})

test_that("compare_to_truth requires the simulation outcome order and ordinal scale", {
  skip_if_no_stan_compile("model_ordinal")
  sim <- sim_var(N = 4, T_obs = 8, p = 2, family = "ordinal", C = 5, seed = 7)
  outcomes <- names(sim$truth$family)
  scale <- seq_len(sim$truth$C)
  fit_sim <- function(data = sim$data, y_cols = outcomes, categories = scale) {
    suppressWarnings(bvar("id", "t", y_cols = y_cols, data = data, family = "ordinal",
      categories = categories, chains = 1, iter = 60, warmup = 100, init = 0,
      seed = 49, refresh = 0, show_messages = FALSE, show_exceptions = FALSE,
      save_data = FALSE))
  }

  matched <- compare_to_truth(fit_sim(), sim$truth)
  expect_equal(matched$true_value[matched$parameter == "kappa"],
               unlist(sim$truth$kappa, use.names = FALSE))
  expect_error(compare_to_truth(fit_sim(y_cols = rev(outcomes)), sim$truth),
               "same names in the same order")

  recoded <- transform(sim$data, y_1 = y_1 - 1L)
  recoded_fit <- fit_sim(data = recoded, categories = list(y_1 = scale - 1L, y_2 = scale))
  expect_error(compare_to_truth(recoded_fit, sim$truth), "category values.* for y_1")

  inferred_fit <- fit_sim(categories = NULL)
  expect_equal(unname(inferred_fit$model_info$C_per_node), c(5L, 4L))
  expect_error(compare_to_truth(inferred_fit, sim$truth), "threshold lengths")
})
