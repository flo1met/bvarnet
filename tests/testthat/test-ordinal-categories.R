test_that("category specifications validate values without numeric coercion traps", {
  d <- category_data()
  resolve <- function(categories, data = d, family = "ordinal", cols = "b")
    .resolve_ordinal_categories(data, family, cols, categories)
  expect_identical(resolve(1:4), resolve(c(1, 2, 3, 4)))
  expect_identical(resolve(c(1, 2, 4)), list(b = c(1, 2, 4)))
  codes <- c(-2000000000L, 2000000000L)
  expect_identical(resolve(codes, data.frame(b = codes)), list(b = as.numeric(codes)))
  for (bad in list(5, numeric(), "1", TRUE, c(1.5, 4), c(1, NA), c(1, NaN),
                   c(1, Inf), c(1, 1), c(2, 1), matrix(1:4, 2), c(1+0i, 2+0i)))
    expect_error(resolve(bad), "category vector")
  for (bad in list(list(), list(a = 1:4), list(b = 1:4, b = 1:4), list(b = 1:4, g = 1:4)))
    expect_error(resolve(bad), "Names of 'categories'")
  for (bad in list(as.character(d$b), factor(d$b), d$b > 1)) {
    other <- d; other$b <- bad
    expect_error(resolve(1:4, other), "must be numeric")
  }
  for (bad in c(Inf, -Inf, 1.5)) {
    other <- d; other$b[1] <- bad
    expect_error(resolve(1:4, other), "finite integer")
  }
  other <- d; other$b <- NA_real_
  expect_error(resolve(1:4, other), "no observed")
  expect_error(resolve(1:3), "outside")
  expect_error(resolve(NULL, cols = "a"), "start at 1")
  other$b <- 1
  expect_error(resolve(NULL, other), "maximum of at least 2")
  expect_error(resolve(1:5, family = "gaussian"), "requires ordinal")
  expect_error(resolve(NULL, cols = "absent"), "must exist")
  expect_error(bvar("id", "t", y_cols = "b", data = transform(d, b = as.character(b)),
                    family = "ordinal", categories = 1:4), "must be numeric")
})

test_that("response mapping always uses values while lag designs retain raw scores", {
  d <- category_data()
  specs <- list(list(a = 0:1, b = c(1, 2, 4), c = 0:4),
                list(a = 0:3, b = 1:4), list(c = 0:4))
  for (spec in specs) for (cols in list(names(spec), rev(names(spec)))) {
    for (K in 1:2) {
      sd <- to_stan_data(d, "ordinal", "id", "t", cols, "x", K = K,
                         categories = spec, fe_interactions = list(c("lag", "x")))
      rows <- which(d$t > K)
      expected_Y <- vapply(cols, function(nm) match(d[[nm]][rows], spec[[nm]]), integer(length(rows)))
      expected_B <- do.call(cbind, lapply(1:K, function(k) as.matrix(d[rows - k, cols, drop = FALSE])))
      expect_identical(unname(sd$Y), unname(matrix(expected_Y, ncol = length(cols))))
      expect_equal(unname(sd$B), unname(expected_B))
      for (j in seq_along(cols)) for (k in 1:K)
        expect_equal(sd$X[, paste0("lag", k, "_", cols[j], ":x")],
                     unname(expected_B[, (k - 1) * length(cols) + j] * d$x[rows]))
      shared <- .to_stan_data_shared(d, "id", "t", cols, "x", K = K,
        category_spec = .resolve_ordinal_categories(d, "ordinal", cols, spec))
      for (j in seq_along(cols)) {
        node <- .to_stan_data_node(shared, j, "ordinal", set_priors())
        expect_equal(node$Y[, 1], sd$Y[, j])
        expect_identical(node$B, shared$B)
        expect_identical(as.integer(node$C), length(spec[[cols[j]]]))
      }
    }
  }
  shared_vector <- to_stan_data(d, "ordinal", "id", "t", c("a", "c"), character(), K = 1, categories = 0:4)
  expect_identical(shared_vector$Y[, 1], as.integer(d$a[shared_vector$row_map] + 1))
  expect_identical(shared_vector$categories, list(a = as.numeric(0:4), c = as.numeric(0:4)))
})

test_that("default scales are per outcome and inferred before row filtering", {
  d <- data.frame(id = 1L, t = 1:10, a = rep(1:3, length.out = 10),
                  b = rep(1:5, 2), x = 1)
  d$a[1] <- 6L # only a lag predictor
  d$b[5] <- 7L; d$x[5] <- NA_real_ # excluded occasion
  sd <- to_stan_data(d, "ordinal", "id", "t", c("a", "b"), "x", K = 1)
  expect_identical(as.integer(sd$C), c(6L, 7L))
  expect_identical(sd$categories, list(a = as.numeric(1:6), b = as.numeric(1:7)))
  expect_error(to_stan_data(d, "ordinal", "id", "t", c("a", "b"), "x", K = 1,
                            categories = list(a = 1:3, b = 1:7)), "outside")
  d$a <- rep(c(1L, 2L, 4L, 5L), length.out = 10)
  expect_identical(.resolve_ordinal_categories(d, "ordinal", "a")$a, as.numeric(1:5))
  plain <- transform(d, a = rep(1:3, length.out = 10), b = rep(1:5, 2))
  expect_identical(as.integer(to_stan_data(plain, "ordinal", "id", "t", c("a", "b"), character(), K = 1)$C), c(3L, 5L))
})

test_that("packed names are mapped exactly once without collisions or padding", {
  sd <- .ordinal_layout(list(0:1, 1:3, 0:12))
  nms <- c(paste0("kappa_packed[", 1:15, "]"), "kappa_centered_packed[1]", "kappa_c[1]", "kappa_other[1]")
  values <- array(seq_len(20 * 2 * length(nms)), c(20, 2, length(nms)), dimnames = list(NULL, NULL, nms))
  values <- posterior::as_draws_array(values[, , rev(seq_along(nms)), drop = FALSE])
  public <- .bvarnet_public_draws(values, sd, c(2L, 5L, 9L))
  expected <- .ordinal_threshold_names(sd$C, c(2L, 5L, 9L))
  expect_setequal(grep("^kappa\\[", dimnames(public)[[3]], value = TRUE), expected)
  for (i in 1:15) expect_equal(as.numeric(public[, , expected[i]]), as.numeric(values[, , paste0("kappa_packed[", i, "]")]))
  expect_true(all(c("kappa_c[1]", "kappa_other[1]") %in% dimnames(public)[[3]]))
  expect_false(any(grepl("centered", dimnames(public)[[3]])))
  expect_error(.bvarnet_public_draws(values[, , -length(nms), drop = FALSE], sd), "match ordinal")
  clash <- values; dimnames(clash)[[3]][1] <- expected[1]
  expect_error(.bvarnet_public_draws(clash, sd, c(2L, 5L, 9L)), "Duplicate")
})

test_that("ragged public methods and priors use only existing threshold columns", {
  obj <- category_mock()
  expected <- .ordinal_threshold_names(obj$standata$C)
  for (stripped in c(FALSE, TRUE)) {
    fit <- obj
    if (stripped) fit$standata <- NULL
    fit <- unserialize(serialize(fit, NULL))
    expect_identical(colnames(extract_draws(fit, "kappa")), expected)
    for (convert in list(posterior::as_draws_array, posterior::as_draws_matrix, posterior::as_draws_df)) {
      result <- convert(posterior::as_draws_array(fit$draws))
      expect_setequal(posterior::variables(result), dimnames(fit$draws)[[3]])
      expect_false(anyNA(posterior::as_draws_matrix(result)))
    }
    tab <- extract_param(fit)
    expect_equal(sum(tab$type == "Threshold"), 7L)
    expect_equal(extract_temporal(fit), extract_temporal(obj))
    expect_equal(extract_network_matrix(fit), extract_network_matrix(obj))
    for (what in c("sd", "mean_u", "draws_u"))
      expect_equal(extract_random_effects(fit, what), extract_random_effects(obj, what))
    expect_equal(summary(fit), summary(obj))
    expect_output(print(fit), "ordinal")
    expect_output(print(summary(fit)), "Threshold")
    expect_s3_class(suppressWarnings(bf_table(fit, type = "ar")), "data.frame")
    for (family in c("normal", "student_t", "cauchy")) {
      prior <- prior(family, loc = .7, scale = 1.3, df = 5)
      fit$priors_effective <- rep(list(set_priors(kappa = prior)), 3)
      for (nm in expected) expect_identical(.prior_for_param(fit, nm), prior)
      bf <- suppressWarnings(savage_dickey(fit, expected[c(1, 2, 7)], null_value = .2, method = "mvn"))
      expect_equal(bf$prior_density, eval_prior_density(prior, .2)^3)
    }
  }
})

test_that("compare_to_truth aligns unequal threshold lists without a shared C", {
  fit <- category_mock()
  truth <- list(p = 3L, K = 1L, family = rep("ordinal", 3), alpha = rep(0, 3),
    gamma = matrix(c(.1, .2, .3), 1), Phi = matrix(.05, 3, 3),
    sd_u = matrix(.4, 3, 1), kappa = list(.7, c(.2, -.1), c(-.2, .4, .1, .3)))
  result <- compare_to_truth(fit, truth)
  thresholds <- result[result$parameter == "kappa", ]
  expect_equal(nrow(thresholds), 7L)
  expect_equal(thresholds$true_value, unlist(truth$kappa, use.names = FALSE))
  expect_equal(sum(result$parameter == "gamma_1"), 3L)
  truth$kappa[[1]] <- c(.7, .8)
  expect_error(compare_to_truth(fit, truth), "threshold lengths")
})

test_that("compare_to_truth also accepts current simulator output", {
  for (families in list("ordinal", c("gaussian", "ordinal"))) {
    sim <- sim_var(N = 3, T_obs = 10, p = 2, q = 1, C = 3,
                   family = families, seed = 151, burnin = 0)
    fit <- make_mock_bvarnet(families)
    result <- compare_to_truth(fit, sim$truth)
    expect_equal(sum(result$parameter == "kappa"), sum(rep_len(families, 2) == "ordinal") * 2)
    expect_equal(sum(result$parameter == "gamma_1"), 2L)
    expect_false(anyNA(result$true_value))
  }
})
