# Resolve against raw columns before row filtering or type-coercing match().
.resolve_ordinal_categories <- function(data, family, y_cols, categories = NULL) {
  ordinal <- y_cols[rep_len(unname(family), length(y_cols)) == "ordinal"]
  if (!length(ordinal)) {
    if (!is.null(categories)) stop("'categories' requires ordinal outcomes.", call. = FALSE)
    return(NULL)
  }
  validate <- function(x) {
    if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)) || length(x) < 2L ||
        any(!is.finite(x)) || any(x != trunc(x)) || any(x[-1L] <= x[-length(x)]))
      stop("Each category vector must have at least two finite, strictly increasing integers.", call. = FALSE)
    as.numeric(x)
  }
  if (!is.data.frame(data) || !all(ordinal %in% names(data)))
    stop("Ordinal outcome columns must exist in 'data'.", call. = FALSE)
  for (name in ordinal) {
    x <- data[[name]]
    if (!is.numeric(x) || is.complex(x) || !is.null(dim(x)))
      stop("Ordinal column '", name, "' must be numeric, not character, factor or logical.", call. = FALSE)
    x <- x[!is.na(x)]
    if (!length(x)) stop("Ordinal column '", name, "' has no observed values.", call. = FALSE)
    if (any(!is.finite(x)) || any(x != trunc(x)))
      stop("Ordinal column '", name, "' must contain finite integer values.", call. = FALSE)
  }
  if (is.null(categories)) {
    categories <- stats::setNames(lapply(ordinal, function(name) {
      x <- data[[name]][!is.na(data[[name]])]
      if (min(x) < 1 || max(x) < 2 || max(x) > .Machine$integer.max)
        stop("With categories = NULL, ordinal values must start at 1 and have a maximum of at least 2; supply explicit categories otherwise.", call. = FALSE)
      as.numeric(seq_len(max(x)))
    }), ordinal)
  } else if (is.list(categories)) {
    if (is.null(names(categories)) || anyNA(names(categories)) ||
        anyDuplicated(names(categories)) || length(categories) != length(ordinal) ||
        !setequal(names(categories), ordinal))
      stop("Names of 'categories' must match exactly the ordinal outcomes, without duplicates.", call. = FALSE)
    categories <- lapply(categories[ordinal], validate)
  } else {
    categories <- stats::setNames(rep(list(validate(categories)), length(ordinal)), ordinal)
  }
  for (name in ordinal) {
    x <- data[[name]][!is.na(data[[name]])]
    if (anyNA(match(x, categories[[name]])))
      stop("Ordinal column '", name, "' contains values outside its declared categories.", call. = FALSE)
  }
  categories
}

.ordinal_layout <- function(categories) {
  counts <- lengths(categories)
  if (!length(counts) || any(counts < 2L) || sum(counts - 1) > .Machine$integer.max)
    stop("Invalid ordinal category counts.", call. = FALSE)
  list(C = as.array(as.integer(counts)),
       threshold_offset = as.array(as.integer(c(1, utils::head(cumsum(counts - 1), -1) + 1))),
       sum_Cm1 = as.integer(sum(counts - 1)))
}

.ordinal_threshold_names <- function(C, node_ids = seq_along(C)) {
  counts <- as.integer(C) - 1L
  sprintf("kappa[%d,%d]", rep(node_ids, counts), sequence(counts))
}

# Keep descriptive metadata out of CmdStan's data JSON in both fitting paths.
.bvarnet_sampling_data <- function(standata) {
  metadata <- c("fe_interaction_terms", "fe_interaction_colnames", "id_levels",
                "x_center_means", "time_obs", "index_obs", "row_map",
                "n_rows_data", "design_spec", "categories", "C_per_node")
  standata[setdiff(names(standata), metadata)]
}
