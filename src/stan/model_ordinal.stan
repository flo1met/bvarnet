functions {
    real set_prior(vector x, int fam, real loc, real scale, real df) {
        if (fam == 1) return normal_lpdf(x | loc, scale);
        if (fam == 2) return student_t_lpdf(x | df, loc, scale);
        if (fam == 3) return cauchy_lpdf(x | loc, scale);
        reject("Unknown prior family code:", fam);
    }

    real set_half_prior(vector x, int fam, real loc, real scale, real df) {
        if (fam == 1) return normal_lpdf(x | loc, scale) - rows(x) * normal_lccdf(0 | loc, scale);
        if (fam == 2) return student_t_lpdf(x | df, loc, scale) - rows(x) * student_t_lccdf(0 | df, loc, scale);
        if (fam == 3) return cauchy_lpdf(x | loc, scale) - rows(x) * cauchy_lccdf(0 | loc, scale);
        reject("Unknown prior family code:", fam);
   }
}

data {
    int<lower=1> p; // nb outcome parameters

    int<lower=1> J; // nb persons/groups
    int<lower=1> K; // AR(K)

    int<lower=1> n_obs; // number of modeled observations
    int<lower=0> n_fe; // number of fixed effects (columns of X, NO intercept for ordinal)
    int<lower=0> n_re; // number of random effects (columns of Z)

    array[n_obs] int<lower=1, upper=J> id; // person identifier

    // --- ordinal-specific ---
    array[p] int<lower=2> C;
    array[p] int<lower=1> threshold_offset;
    int<lower=1> sum_Cm1;
    array[n_obs, p] int<lower=1> Y; // per-column upper bounds checked below

    matrix[n_obs, p*K] B; // design matrix lagged parameters
    matrix[n_obs, n_fe] X; // design matrix fixed effects (NO intercept — absorbed by kappa)
    matrix[n_obs, n_re] Z; // design matrix random effects

    /// PRIORS: 1=normal, 2=t, 3=cauchy
    // beta
    int<lower=1> prior_beta_fam;
    real beta_loc;
    real<lower=0> beta_scale;
    real<lower=0> beta_df;

    // phi
    int<lower=1> prior_phi_fam;
    real phi_loc;
    real<lower=0> phi_scale;
    real<lower=0> phi_df;

    // sd_u
    int<lower=1> prior_sd_fam;
    real sd_loc;
    real<lower=0> sd_scale;
    real<lower=0> sd_df;

    // kappa (adjacent-category thresholds)
    int<lower=1> prior_kappa_fam;
    real kappa_loc;
    real<lower=0> kappa_scale;
    real<lower=0> kappa_df;
}
transformed data {
   matrix[n_obs, n_fe + p*K] X_fixed = append_col(X, B);
   row_vector[n_fe + p*K] fixed_means;
   if (sum_Cm1 != sum(C) - p) reject("Inconsistent threshold count");
   for (node in 1:p) {
       if (threshold_offset[node] != 1 + sum(C[1:node]) - C[node] - (node - 1))
           reject("Inconsistent threshold threshold_offset");
       for (n in 1:n_obs)
           if (Y[n, node] > C[node]) reject("Ordinal response exceeds its category count");
   }
   // No intercept column, including when n_fe = 0. Z is not centered.
   for (k in 1:(n_fe + p*K)) {
       fixed_means[k] = mean(X_fixed[,k]);
       X_fixed[,k] -= rep_vector(fixed_means[k], n_obs);
   }

   // Fixed 1×C coefficient matrix encoding the adjacent-category constraint:
   // beta_adj[1, c] = c - 1  so that  alpha[c] + eta[n] * (c-1) = lambda[n,c]
   // Passed as the `beta` argument to categorical_logit_glm_lpmf.
   matrix[1, max(C)] beta_adj;
   for (c in 1:max(C))
       beta_adj[1, c] = c - 1;
}
parameters {
   matrix[p*K, p] phi; // lag coefficient matrix
   matrix[n_fe, p] beta; // fixed effects (no intercept row)

   array[p] matrix[J, n_re] z_u; // non-centered parametrisation, latent parameter
   matrix<lower=0>[p, n_re] sd_u; // RE scales

   // --- ordinal-specific ---
   // Packed adjacent-category thresholds, without ordering constraints.
   vector[sum_Cm1] kappa_centered_packed;
}
transformed parameters {
   vector[sum_Cm1] kappa_packed;
   // random effects precomputation (non-centered)
   array[p] matrix[J, n_re] u;
   // Restore public thresholds before evaluating their original priors.
   // Slopes are unchanged, so this shear has log absolute Jacobian zero.
   {
       row_vector[p] shift = fixed_means * append_row(beta, phi);
       for (node in 1:p)
           kappa_packed[threshold_offset[node]:(threshold_offset[node] + C[node] - 2)] =
               segment(kappa_centered_packed, threshold_offset[node], C[node] - 1) + shift[node];
   }
   for (node in 1:p)
        u[node] = diag_post_multiply(z_u[node], sd_u[node,]');
}
model {
    /// priors
    target += set_prior(to_vector(beta), prior_beta_fam, beta_loc, beta_scale, beta_df);
    target += set_prior(to_vector(phi), prior_phi_fam, phi_loc, phi_scale, phi_df);

    if (n_re > 0)
        target += set_half_prior(to_vector(sd_u), prior_sd_fam, sd_loc, sd_scale, sd_df);

    /// std_normal prior for latent mean (non-centered RE)
    for (node in 1:p)
        target += std_normal_lpdf(to_vector(z_u[node]));

    /// threshold priors
    target += set_prior(kappa_packed, prior_kappa_fam, kappa_loc, kappa_scale, kappa_df);

    // Likelihood
    for (node in 1:p) {
        vector[n_obs] eta_re;
        vector[n_fe + p*K] b_fixed;

        // calculate threshold_offset: eta_re[n] = Z[n,] * u[node][id[n], ]'
        eta_re = (n_re > 0)
            ? rows_dot_product(Z, u[node][id,])
            : rep_vector(0.0, n_obs);

        // get combined FE vector
        if (n_fe > 0)
            b_fixed[1:n_fe] = beta[,node];
        b_fixed[(n_fe + 1):(n_fe + p*K)] = phi[,node];

        // linear predictor (no intercept — absorbed into kappa)
        vector[n_obs] eta = X_fixed * b_fixed + eta_re;

        // adjacent-category likelihood via categorical_logit_glm_lpmf
        // (same approach as MaartenMarsman/mixedGM inst/stan/mixed_mrf_conditional.stan)
        //
        // categorical_logit_glm_lpmf(y | X, alpha, beta) computes:
        //   log-prob for obs n, category c  =  alpha[c] + X[n,1] * beta[1,c]
        //
        // With:
        //   X[n, 1]    = eta[n]          (N×1 predictor matrix)
        //   alpha[c]   = -kappa_cumsum[c]
        //   beta[1, c] = c - 1           (fixed in transformed data)
        //
        // => alpha[c] + eta[n]*(c-1) = (c-1)*eta[n] - kappa_cumsum[c] = lambda[n,c]  ✓
        //
        // Pre-compute cumulative kappa
        vector[C[node]] kappa_cumsum;
        kappa_cumsum[1] = 0;
        for (c in 2:C[node])
            kappa_cumsum[c] = kappa_cumsum[c - 1] + kappa_centered_packed[threshold_offset[node] + c - 2];

        vector[C[node]] alpha_cat = -kappa_cumsum;
        alpha_cat[1] = 0; // kappa_cumsum[1] = 0 so this is a no-op, but explicit

        target += categorical_logit_glm_lpmf(Y[, node] | to_matrix(eta), alpha_cat, beta_adj[, 1:C[node]]);
    }
}
