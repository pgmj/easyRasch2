# Tests for RMdifTree()
#
# Covers:
#   - Input validation (covariates, model, min_n_per_level)
#   - Auto model + effect-size selection (RM/MH vs PCM/pgamma)
#   - Output structures: kable (default), dataframe, tree, plot
#   - Flagged + Rescaled columns
#   - on_rescale modes (message / warning / stop)
#   - Stability assessment via stablelearner
#   - Covariate-name propagation (bare symbol, dif$age, dif[["age"]])
#   - membership in the list output (2026-12-09): one row per input row,
#     NA for dropped rows, rules match the covariate values, usable as
#     dif_var in RMdifAnchor()
#   - (2026-12-10) rows with a missing item response, character covariates,
#     rules across covariates incl. ordered factors, stability cutpoints
#     per original cutpoint
#
# All tests use small data so each fit completes in well under 1s.

# ---------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------
need_tree_pkgs <- function() {
  skip_if_not_installed("psychotree")
  skip_if_not_installed("partykit")
  skip_if_not_installed("difR")
  skip_if_not_installed("iarm")
}

# Dichotomous data with strong gender DIF: items 1-2 favour F, items 3-4
# favour M. Guarantees the tree splits on gender at small minsize.
make_dif_dichotomous <- function(n = 400, seed = 1L) {
  set.seed(seed)
  gender <- factor(rep(c("F", "M"), length.out = n))
  age    <- runif(n, 18, 80)
  theta  <- stats::rnorm(n)
  dif_item <- function(easy_for) {
    b <- ifelse(gender == easy_for, -1, 1)
    stats::rbinom(n, 1, plogis(theta - b))
  }
  items <- data.frame(
    I1 = dif_item("F"),
    I2 = dif_item("F"),
    I3 = dif_item("M"),
    I4 = dif_item("M"),
    I5 = stats::rbinom(n, 1, plogis(theta)),
    I6 = stats::rbinom(n, 1, plogis(theta + 0.3))
  )
  list(items = items,
       covs  = data.frame(age = age, gender = gender))
}

# Polytomous data with a forced rescaling case: item I1 has no category-0
# responses when age > 50, so any age-based split rescales I1 in the old
# subgroup.
make_polytomous_with_rescale <- function(n = 300, seed = 7L) {
  set.seed(seed)
  age   <- runif(n, 18, 80)
  theta <- stats::rnorm(n)
  bake  <- function(theta, b) {
    pmax(0L, pmin(2L, as.integer(round(
      theta - b + stats::rnorm(length(theta), 0, 0.5) + 1
    ))))
  }
  items <- data.frame(
    I1 = bake(theta + (age - 50) * 0.05, 0),
    I2 = bake(theta, 0),
    I3 = bake(theta, 0.3),
    I4 = bake(theta, -0.3)
  )
  # Force no zeros for I1 in the older subgroup → guaranteed rescale.
  items$I1[age > 50 & items$I1 == 0L] <- 1L
  list(items = items,
       covs  = data.frame(age = age))
}

# ---------------------------------------------------------------------
# Input validation
# ---------------------------------------------------------------------
test_that("RMdifTree errors when covariates is missing", {
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  expect_error(RMdifTree(d$items), regexp = "covariates")
})

test_that("RMdifTree errors when covariates row count mismatches data", {
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  expect_error(
    RMdifTree(d$items, covariates = d$covs[seq_len(nrow(d$items) - 1L), ]),
    regexp = "same number of rows"
  )
})

test_that("RMdifTree errors when factor covariate has tiny levels", {
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  d$covs$tiny <- factor(c(rep("a", nrow(d$items) - 2L),
                          rep("b", 2L)))
  expect_error(
    RMdifTree(d$items, covariates = d$covs, min_n_per_level = 20),
    regexp = "fewer than 20"
  )
})

test_that("RMdifTree errors when model = 'RM' on polytomous data", {
  need_tree_pkgs()
  d <- make_polytomous_with_rescale()
  expect_error(
    suppressMessages(
      RMdifTree(d$items, covariates = d$covs, model = "RM",
                minsize = 50)
    ),
    regexp = "dichotomous"
  )
})

# ---------------------------------------------------------------------
# Output structures
# ---------------------------------------------------------------------
test_that("RMdifTree default output is a knitr_kable", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  out <- RMdifTree(d$items, covariates = d$covs, minsize = 50)
  expect_s3_class(out, "knitr_kable")
  expect_equal(attr(out, "model"),       "RM")
  expect_equal(attr(out, "effect_size"), "MH")
})

test_that("RMdifTree output = 'dataframe' on dichotomous data picks RM/MH", {
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  df <- RMdifTree(d$items, covariates = d$covs,
                  minsize = 50, output = "dataframe")
  expect_s3_class(df, "data.frame")
  expect_true(all(c("NodeID", "Split", "Variable", "Direction",
                    "Item", "EffectSize", "SE", "Class",
                    "Flagged", "Rescaled",
                    "n_left", "n_right") %in% names(df)))
  expect_true(nrow(df) > 0L,
              info = "tree should have at least one split given strong DIF")
  expect_equal(attr(df, "model"),       "RM")
  expect_equal(attr(df, "effect_size"), "MH")
})

test_that("RMdifTree output = 'dataframe' on polytomous data picks PCM/pgamma", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_polytomous_with_rescale()
  set.seed(1)
  df <- suppressMessages(
    RMdifTree(d$items, covariates = d$covs,
              minsize = 50, output = "dataframe")
  )
  expect_s3_class(df, "data.frame")
  expect_equal(attr(df, "model"),       "PCM")
  expect_equal(attr(df, "effect_size"), "pgamma")
})

test_that("RMdifTree output = 'tree' returns an RMdifTree-classed partykit tree", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  tree <- RMdifTree(d$items, covariates = d$covs,
                    minsize = 50, output = "tree")
  expect_s3_class(tree, "RMdifTree")
  expect_s3_class(tree, "party")
  expect_true(!is.null(tree$info$effectsize))
  expect_true(is.list(tree$info$effectsize$nodes))
})

# ---------------------------------------------------------------------
# Flagged + Rescaled columns
# ---------------------------------------------------------------------
test_that("Flagged is logical and TRUE only for Class B/C", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  df <- suppressWarnings(
    RMdifTree(d$items, covariates = d$covs,
              minsize = 50, output = "dataframe")
  )
  expect_type(df$Flagged, "logical")
  # Class is one of A/B/C; rare NA permitted on sparse / unstable cells.
  expect_true(all(df$Class %in% c("A", "B", "C", NA)))
  # `Flagged` mirrors B/C (NA in Class → FALSE in Flagged).
  expected_flag <- !is.na(df$Class) & df$Class %in% c("B", "C")
  expect_equal(df$Flagged, expected_flag)
})

test_that("Rescaled column flags item × split cells affected by terminal-node rescaling", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_polytomous_with_rescale()
  set.seed(1)
  df <- suppressMessages(
    RMdifTree(d$items, covariates = d$covs,
              minsize = 50, output = "dataframe")
  )
  expect_type(df$Rescaled, "logical")
  rt <- attr(df, "rescaled_terminal_items")
  expect_s3_class(rt, "data.frame")
  expect_true("I1" %in% rt$Item)
  expect_true(any(df$Rescaled[df$Item == "I1"]))
})

# ---------------------------------------------------------------------
# on_rescale modes
# ---------------------------------------------------------------------
test_that("on_rescale = 'message' (default) emits message but does not error", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_polytomous_with_rescale()
  set.seed(1)
  expect_message(
    df <- RMdifTree(d$items, covariates = d$covs,
                    minsize = 50, output = "dataframe"),
    regexp = "no responses in their lowest category"
  )
  expect_s3_class(df, "data.frame")
})

test_that("on_rescale = 'warning' raises a warning instead", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_polytomous_with_rescale()
  set.seed(1)
  expect_warning(
    suppressMessages(
      RMdifTree(d$items, covariates = d$covs,
                minsize = 50, on_rescale = "warning",
                output = "dataframe")
    ),
    regexp = "no responses in their lowest category"
  )
})

test_that("on_rescale = 'stop' raises an error instead", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_polytomous_with_rescale()
  set.seed(1)
  expect_error(
    suppressMessages(
      RMdifTree(d$items, covariates = d$covs,
                minsize = 50, on_rescale = "stop",
                output = "dataframe")
    ),
    regexp = "no responses in their lowest category"
  )
})

# ---------------------------------------------------------------------
# Stability assessment
# ---------------------------------------------------------------------
test_that("stability = TRUE attaches a stability summary attribute", {
  skip_on_cran()
  need_tree_pkgs()
  skip_if_not_installed("stablelearner")
  d <- make_dif_dichotomous()
  set.seed(1)
  df <- RMdifTree(d$items, covariates = d$covs,
                  minsize = 50,
                  stability = TRUE, stability_B = 5L,
                  output = "dataframe")
  stab <- attr(df, "stability")
  expect_s3_class(stab, "data.frame")
  expect_true(all(c("Variable", "Type", "Selected_orig",
                    "Selection_freq_pct") %in% names(stab)))
  expect_setequal(stab$Variable, names(d$covs))
  # Pre-rendered kable also attached
  expect_s3_class(attr(df, "stability_kable"), "knitr_kable")
})

test_that("stability = TRUE does not clobber a pre-existing message sink", {
  skip_on_cran()
  need_tree_pkgs()
  skip_if_not_installed("stablelearner")
  d <- make_dif_dichotomous()
  # Mimic a front-end (e.g. RStudio) that has redirected the message
  # stream before the call. The function must leave that sink in place;
  # resetting it to the default (connection 2) silences console output.
  con <- file(tempfile(), open = "wt")
  withr::defer({
    if (sink.number(type = "message") != 2L) sink(NULL, type = "message")
    close(con)
  })
  sink(con, type = "message")
  before <- sink.number(type = "message")
  set.seed(1)
  invisible(RMdifTree(d$items, covariates = d$covs, minsize = 50,
                      stability = TRUE, stability_B = 5L,
                      output = "dataframe"))
  expect_equal(sink.number(type = "message"), before)
})

test_that("stability = TRUE captures try() text printed during resample fits", {
  skip_on_cran()
  need_tree_pkgs()
  skip_if_not_installed("stablelearner")
  d <- make_dif_dichotomous()
  # knitr points `try.outFile` at the document; a resample fit that fails
  # inside partykit's try() must not print there.
  real <- stablelearner::stabletree
  local_mocked_bindings(
    stabletree = function(...) {
      try(stop("the leading minor of order 11 is not positive"))
      real(...)
    },
    .package = "stablelearner"
  )
  user_file <- tempfile()
  user_con <- file(user_file, open = "wt")
  withr::defer(close(user_con))
  withr::local_options(try.outFile = user_con)
  set.seed(1)
  expect_message(
    RMdifTree(d$items, covariates = d$covs, minsize = 50,
              stability = TRUE, stability_B = 5L, output = "dataframe"),
    "1 resample fit\\(s\\) errored out"
  )
  flush(user_con)
  expect_identical(readLines(user_file), character())
  expect_identical(getOption("try.outFile"), user_con)
})

# ---------------------------------------------------------------------
# Covariate-name propagation
# ---------------------------------------------------------------------
test_that("Variable column reflects user's expression when covariates is passed as dif$col", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  df <- RMdifTree(d$items, d$covs$gender,
                  minsize = 50, output = "dataframe")
  expect_true("gender" %in% df$Variable)
})

test_that("Variable column reflects user's expression when covariates is a bare symbol", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  my_gender <- d$covs$gender
  set.seed(1)
  df <- RMdifTree(d$items, my_gender,
                  minsize = 50, output = "dataframe")
  expect_true("my_gender" %in% df$Variable)
})

test_that("Existing data.frame column names are preserved", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  df <- RMdifTree(d$items, covariates = d$covs,
                  minsize = 50, output = "dataframe")
  expect_true(all(df$Variable %in% names(d$covs)))
})

test_that("single covariate passed by numeric index (non-syntactic name) works", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  # d$covs[, 2] drops to a vector whose derived name is the non-syntactic
  # deparse "d$covs[, 2]"; the formula term must be matched as a literal
  # column name, not re-evaluated as an expression.
  df <- RMdifTree(d$items, covariates = d$covs[, 2],
                  minsize = 50, output = "dataframe")
  expect_s3_class(df, "data.frame")
  expect_true("d$covs[, 2]" %in% df$Variable)
})

# ---------------------------------------------------------------------
# Iterative purification, kable/plot output, pruning
# ---------------------------------------------------------------------

# Polytomous data with strong group DIF on I1/I2 so pctree() splits on the
# group and the partial-gamma effect sizes flag those items (exercising the
# purification loop).
make_dif_poly <- function(n = 400, seed = 11L) {
  set.seed(seed)
  grp   <- factor(rep(c("A", "B"), length.out = n))
  theta <- stats::rnorm(n)
  mk <- function(shift) {
    lin <- theta + ifelse(grp == "B", shift, 0)
    pmax(0L, pmin(2L, as.integer(round(lin + stats::rnorm(n, 0, 0.4) + 1))))
  }
  list(
    items = data.frame(I1 = mk(1.6), I2 = mk(1.6), I3 = mk(0),
                       I4 = mk(0), I5 = mk(0), I6 = mk(0)),
    covs  = data.frame(grp = grp)
  )
}

test_that("purification = 'iterative' (MH) runs on dichotomous DIF data", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  df <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                  purification = "iterative", output = "dataframe")
  expect_s3_class(df, "data.frame")
  expect_equal(attr(df, "effect_size"), "MH")
  expect_true(all(df$Class %in% c("A", "B", "C")))
  expect_true(any(df$Flagged))
})

test_that("purification = 'iterative' (partial gamma) with p_adj on polytomous data", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_poly()
  set.seed(1)
  df <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                  purification = "iterative", p_adj = "fdr",
                  output = "dataframe")
  expect_s3_class(df, "data.frame")
  expect_equal(attr(df, "effect_size"), "pgamma")
  expect_true(all(df$Class %in% c("A", "B", "C")))
})

test_that("default kable output renders per-split effect sizes", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  kbl <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                   p_adj = "bonferroni")
  expect_s3_class(kbl, "knitr_kable")
})

test_that("output = 'plot' draws the tree without error", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(
    RMdifTree(d$items, covariates = d$covs, minsize = 50, output = "plot")
  )
})

test_that("prune_negligible = TRUE runs and returns a tree", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  set.seed(1)
  tr <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                  prune_negligible = TRUE, output = "tree")
  expect_s3_class(tr, "RMdifTree")
})

test_that("effect_size = 'MH' errors on polytomous data", {
  need_tree_pkgs()
  d <- make_dif_poly()
  expect_error(
    RMdifTree(d$items, covariates = d$covs, effect_size = "MH", minsize = 50),
    regexp = "dichotomous"
  )
})

test_that("invalid thresholds, alpha, and stability_B are rejected", {
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  expect_error(
    RMdifTree(d$items, covariates = d$covs, thresholds = 0.5),
    regexp = "thresholds"
  )
  expect_error(
    RMdifTree(d$items, covariates = d$covs, alpha = 1.5),
    regexp = "alpha"
  )
  expect_error(
    RMdifTree(d$items, covariates = d$covs, stability_B = 0),
    regexp = "stability_B"
  )
})

# ---------------------------------------------------------------------
# output = "list"
# ---------------------------------------------------------------------
test_that("output = 'list' returns table + tree from one fit, matching the other outputs", {
  need_tree_pkgs()
  dd <- make_dif_dichotomous()

  res <- suppressMessages(RMdifTree(dd$items, dd$covs, output = "list"))
  expect_identical(names(res)[1:2], c("table", "tree"))
  expect_s3_class(res$table, "data.frame")
  expect_s3_class(res$tree, "RMdifTree")

  df <- suppressMessages(RMdifTree(dd$items, dd$covs, output = "dataframe"))
  expect_identical(res$table, df)
  expect_identical(attr(res$table, "effect_size"), "MH")
})

test_that("output = 'list' carries what the attributes carry", {
  skip_on_cran()
  need_tree_pkgs()
  skip_if_not_installed("stablelearner")
  d <- make_dif_dichotomous()
  set.seed(1)
  res <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                   stability = TRUE, stability_B = 5L, output = "list")
  expect_named(res, c("table", "tree", "model", "effect_size", "stability",
                      "rescaled_terminal_items", "membership"))
  expect_equal(res$model, attr(res$table, "model"))
  expect_equal(res$effect_size, attr(res$table, "effect_size"))
  expect_equal(res$stability, attr(res$table, "stability"))
  expect_null(res$rescaled_terminal_items)

  res2 <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                    output = "list")
  expect_null(res2$stability)
})

test_that("membership gives each input row its terminal node and rule", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  covs <- d$covs
  covs$gender[c(3, 8)] <- NA
  res <- suppressMessages(RMdifTree(d$items, covariates = covs, minsize = 50,
                                    output = "list"))
  m <- res$membership
  expect_named(m, c("Row", "Node", "Rule"))
  expect_equal(m$Row, seq_len(nrow(d$items)))
  expect_true(all(is.na(m$Node[c(3, 8)])))
  expect_true(all(is.na(m$Rule[c(3, 8)])))
  # Nodes are the terminal nodes, and each node has one rule.
  term <- partykit::nodeids(res$tree, terminal = TRUE)
  expect_true(all(m$Node[!is.na(m$Node)] %in% term))
  expect_equal(nrow(unique(m[!is.na(m$Node), c("Node", "Rule")])),
               length(unique(stats::na.omit(m$Node))))
  # The rules agree with the covariate values: the data split on gender.
  expect_true(all(grepl("gender = ", stats::na.omit(m$Rule))))
  g <- as.character(covs$gender)
  ok <- !is.na(m$Rule)
  expect_true(all(mapply(grepl, paste0("gender = ", g[ok]), m$Rule[ok],
                         MoreArgs = list(fixed = TRUE))))
  # Terminal node per row agrees with partykit's prediction.
  nd <- predict(res$tree, newdata = covs[ok, , drop = FALSE], type = "node")
  expect_equal(unname(nd), m$Node[ok])
})

test_that("membership rules combine splits on a numeric covariate", {
  skip_on_cran()
  need_tree_pkgs()
  set.seed(3)
  n <- 900
  age <- sample(18:80, n, replace = TRUE)
  theta <- stats::rnorm(n)
  b <- matrix(0, n, 6)
  b[age > 55, 1] <- 1.2
  b[age <= 30, 2] <- -1.2
  items <- as.data.frame(
    matrix(stats::rbinom(n * 6, 1, plogis(theta - b)), n, 6)
  )
  res <- suppressMessages(RMdifTree(items, covariates = data.frame(age = age),
                                    output = "list"))
  m <- res$membership
  rules <- unique(m$Rule)
  skip_if(length(rules) < 3L, "the tree did not make two splits")
  # One interval per node, no repeated conditions.
  expect_false(any(grepl("&", rules, fixed = TRUE)))
  expect_true(any(grepl(" < age <= ", rules, fixed = TRUE)))
  # Each rule contains the ages of its respondents, and no other ages.
  bounds <- function(r) {
    lo <- if (grepl("^age <= ", r)) -Inf else
      as.numeric(sub("^([0-9.]+) < age.*|^age > ([0-9.]+)$", "\\1\\2", r))
    hi <- if (grepl("^age > ", r)) Inf else as.numeric(sub(".*<= ", "", r))
    c(lo, hi)
  }
  for (r in rules) {
    bd <- bounds(r)
    expect_identical(m$Rule == r, age > bd[1] & age <= bd[2])
  }
  # Two nodes as dif_var in RMdifAnchor(): the others set to NA.
  big <- names(sort(table(m$Rule), decreasing = TRUE))[1:2]
  two <- ifelse(m$Rule %in% big, m$Rule, NA)
  out <- suppressMessages(RMdifAnchor(items, dif_var = two,
                                      output = "dataframe"))
  expect_equal(nrow(out), 6L)
})

# Dichotomous data with DIF on two covariates: item 1 harder above age 55
# in group "y" (character), item 2 harder at age 30 or younger.
make_interaction_dif <- function(n = 1200, seed = 11L) {
  set.seed(seed)
  age <- sample(18:80, n, replace = TRUE)
  grp <- sample(c("x", "y"), n, replace = TRUE)
  theta <- stats::rnorm(n)
  b <- matrix(0, n, 6)
  b[age > 55 & grp == "y", 1] <- 1.5
  b[age <= 30, 2] <- 1.5
  items <- as.data.frame(
    matrix(stats::rbinom(n * 6, 1, plogis(theta - b)), n, 6)
  )
  list(items = items, covs = data.frame(age = age, grp = grp))
}

test_that("rows with a missing item response are dropped and kept in membership", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_dif_dichotomous()
  d$items$I3[c(5, 17)] <- NA
  d$covs$age[9] <- NA
  expect_message(
    res <- RMdifTree(d$items, covariates = d$covs, minsize = 50,
                     output = "list"),
    "2 row\\(s\\) with a missing item response dropped"
  )
  m <- res$membership
  expect_equal(nrow(m), nrow(d$items))
  expect_true(all(is.na(m$Node[c(5, 9, 17)])))
  expect_equal(sum(is.na(m$Node)), 3L)
  expect_equal(nrow(partykit::data_party(res$tree)), nrow(d$items) - 3L)
})

test_that("a character covariate is split on as a factor", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_interaction_dif()
  expect_type(d$covs$grp, "character")
  df <- suppressMessages(RMdifTree(d$items, covariates = d$covs,
                                   output = "dataframe"))
  expect_true("grp" %in% df$Variable)
})

test_that("membership rules combine splits on different covariates", {
  skip_on_cran()
  need_tree_pkgs()
  d <- make_interaction_dif()
  d$covs$grp <- factor(d$covs$grp)
  res <- suppressMessages(RMdifTree(d$items, covariates = d$covs,
                                    output = "list"))
  m <- res$membership
  skip_if(!any(grepl("grp", m$Rule)), "the tree did not split on grp")
  expect_true(any(grepl("age .* & grp = ", m$Rule)))
  # Each rule, read as an R condition, selects its respondents and no
  # others.
  as_cond <- function(r) {
    r <- gsub("([0-9.]+) < (\\w+) <= ", "\\2 > \\1 & \\2 <= ", r)
    gsub("(\\w+) = (\\w+)", "\\1 == '\\2'", r)
  }
  for (r in unique(m$Rule)) {
    sel <- eval(parse(text = as_cond(r)), envir = d$covs)
    expect_identical(m$Rule == r, sel, label = r)
  }
})

test_that("an ordered factor split is shown with level labels", {
  skip_on_cran()
  need_tree_pkgs()
  set.seed(5)
  n <- 900
  edu <- factor(sample(c("low", "mid", "high"), n, replace = TRUE),
                levels = c("low", "mid", "high"), ordered = TRUE)
  theta <- stats::rnorm(n)
  b <- matrix(0, n, 6)
  b[edu == "high", 1] <- 1.5
  items <- as.data.frame(
    matrix(stats::rbinom(n * 6, 1, plogis(theta - b)), n, 6)
  )
  res <- suppressMessages(RMdifTree(items, covariates = data.frame(edu = edu),
                                    output = "list"))
  skip_if(nrow(res$table) == 0L, "the tree did not split")
  expect_setequal(unique(res$membership$Rule), c("edu <= mid", "edu > mid"))
  expect_identical(res$membership$Rule == "edu > mid", edu == "high")
  expect_equal(unique(res$table$Split), "edu <= mid")
})

test_that("stability cutpoints are summarised per original cutpoint", {
  skip_on_cran()
  need_tree_pkgs()
  skip_if_not_installed("stablelearner")
  # Resample cutpoints are assigned to the nearest original cutpoint.
  stb <- list(
    vs = cbind(age = c(1, 1, 1), g = c(0, 0, 1)),
    vs0 = c(age = 1, g = 0),
    br = list(age = c(29, 56, 31, 54, 30), g = NULL),
    br0 = list(age = list(nodeids = c(1, 3), levels = c(1, 2),
                          breaks = c(55, 30)), g = NULL)
  )
  covs <- data.frame(age = 1:10, g = factor(rep(c("a", "b"), 5)))
  out <- stabletree_summary_df(stb, covs)
  age <- out[out$Variable == "age", ]
  expect_equal(age$Cutpoint_orig, c(30, 55))
  expect_equal(age$Cutpoint_mean, c(30, 55))
  expect_equal(age$Cutpoint_sd, c(1, sqrt(2)))
  expect_true(is.na(out$Cutpoint_orig[out$Variable == "g"]))
  # A covariate not split on in the original tree: all cutpoints pooled.
  stb$vs0 <- c(age = 0, g = 0)
  stb$br0 <- list(age = NULL, g = NULL)
  out <- stabletree_summary_df(stb, covs)
  expect_true(is.na(out$Cutpoint_orig[out$Variable == "age"]))
  expect_equal(out$Cutpoint_mean[out$Variable == "age"], 40)
})
