category_data <- function() {
  d <- expand.grid(t = 1:12, id = 1:2)
  d$a <- rep(0:1, 12)
  d$b <- rep(c(1, 2, 4), 8)
  d$c <- rep(0:3, length.out = nrow(d)) # category 4 is declared but unobserved
  d$g <- sin(seq_len(nrow(d)))
  d$x <- seq_len(nrow(d)) / 20
  d
}

category_standata <- function(cols = c("a", "b", "c"),
                              categories = list(a = 0:1, b = c(1, 2, 4), c = 0:4),
                              K = 1L, re = FALSE, empty_x = FALSE) {
  to_stan_data(category_data(), "ordinal", "id", "t", cols,
               if (empty_x) character() else "x", K = K, categories = categories,
               re_cols = if (re) "Intercept" else character())
}

category_parameters <- function(sd) {
  list(beta = matrix(.12, sd$n_fe, sd$p),
       phi = matrix(.06, sd$p * sd$K, sd$p),
       kappa = lapply(as.integer(sd$C), function(C) rep(c(.9, -.4, .2, .7), length.out = C - 1L)),
       sd_u = matrix(.4, sd$p, sd$n_re),
       z_u = array(.1, c(sd$p, sd$J, sd$n_re)))
}

category_mock <- function() {
  sd <- category_standata(re = TRUE)
  nms <- c(sprintf("beta[1,%d]", 1:3),
           unlist(lapply(1:3, function(j) sprintf("phi[%d,%d]", 1:3, j))),
           .ordinal_threshold_names(sd$C),
           sprintf("sd_u[%d,1]", 1:3),
           unlist(lapply(1:3, function(j) sprintf("u[%d,%d,1]", j, 1:2))))
  set.seed(214)
  draws <- array(rnorm(400 * 2 * length(nms)), c(400, 2, length(nms)),
                 dimnames = list(NULL, NULL, nms))
  draws[, , grep("^sd_u", nms)] <- abs(draws[, , grep("^sd_u", nms)]) + .1
  structure(list(draws = draws, standata = sd, model_info = .bvarnet_model_info(sd),
    family = c(a = "ordinal", b = "ordinal", c = "ordinal"),
    priors = set_priors(), priors_effective = rep(list(set_priors()), 3),
    priors_needed = c("beta", "phi", "sd_u", "kappa"),
    convergence = data.frame(variable = nms, rhat = 1, ess_bulk = 400, ess_tail = 400),
    diagnostics = data.frame(num_divergent = c(0L, 0L), num_max_treedepth = c(0L, 0L), ebfmi = c(1, 1)),
    timing = list(total = 1), return_codes = c(0L, 0L)), class = "bvarnet")
}
