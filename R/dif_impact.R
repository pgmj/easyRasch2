#' Practical impact of DIF on group comparisons and person scores
#'
#' Estimates how much uniform DIF in the given items biases a comparison of
#' two groups and the scores of persons, so that DIF flagged by
#' \code{\link{RMdifAnchor}} or \code{\link{RMdifTree}} can be judged by its
#' size. The items are given a focal-group shift in a split model, and the
#' estimates when the items are kept (scored with pooled parameters) are
#' compared with the split model's. Everything is reported on several
#' scales, without a threshold or a verdict. The groups compared are the
#' DIF groups, or with \code{compare_var} two other groups (for example
#' DIF by gender in a comparison of two clinics).
#'
#' @param data A data.frame or matrix of item responses (non-negative
#'   integers, 0-based). One column per item, one row per person. Pass the
#'   grouping variable separately via \code{dif_var}.
#' @param dif_var Vector of length \code{nrow(data)} (factor, character or
#'   numeric) with exactly two groups. Rows where it is \code{NA} are dropped
#'   with a message.
#' @param items The items with DIF, by column name or position, usually
#'   those flagged by \code{\link{RMdifAnchor}}. At least one item must stay
#'   common to both groups, to link them.
#' @param reference The reference group, one of the two levels of
#'   \code{dif_var}. Default \code{NULL}, the first level. The other group
#'   is the focal group, and differences are focal minus reference.
#' @param compare_var Optional vector of length \code{nrow(data)} with
#'   exactly two groups to compare instead of the DIF groups, for example
#'   two clinics when the DIF is by gender. Each person is still scored with
#'   their DIF group's parameters. Rows where it is \code{NA} are dropped
#'   with a message. Default \code{NULL}: the DIF groups are compared. See
#'   Details.
#' @param compare_reference The reference group of \code{compare_var}.
#'   Default \code{NULL}, the first level. Differences between the compared
#'   groups are focal minus reference.
#' @param estimators The estimators of the group difference to report in
#'   the impact, per-item and projection tables: one or more of
#'   \code{"sum"} (raw sum score), \code{"wle"} (mean WLE) and
#'   \code{"latent"} (latent mean). Default \code{c("sum", "wle")}. Rows
#'   are always in that order. The latent distributions are estimated in
#'   any case, since the local-bias range, the rates, the projection and
#'   the SEs of the impact rest on them; the function stops if one cannot
#'   be estimated.
#' @param cut Optional cut-off for the classification rates and the local
#'   bias at the cut. On the logit scale (\code{cut_scale = "theta"}) or a
#'   raw sum score (\code{cut_scale = "sum"}, a whole number from 1 to the
#'   maximum score). A person is classified at or above the cut when their
#'   WLE (or raw score) is at or above it. Default \code{NULL}, no rates.
#' @param cut_scale \code{"theta"} (default) or \code{"sum"}.
#' @param target Optional target population for a projection: a list with
#'   \code{n} (group sizes, reference then focal) and optionally
#'   \code{mean} and \code{sd} (the latent mean and SD of each group, on the
#'   scale described in Details; default the estimates from the data; an SD
#'   of at least 0.1, and the mean plus or minus 4 SD within -10 to 10).
#'   With \code{compare_var}, \code{n} gives the sizes of the compared
#'   groups and the optional \code{share} the share of the DIF focal group
#'   in each (default the shares in the data). \code{mean} and \code{sd}
#'   are then not used: the latent distribution of each combination of a
#'   DIF group and a compared group is the one estimated from the data.
#'   Elements may also be named by the group labels. Default \code{NULL},
#'   no projection.
#' @param conf Confidence level of the intervals. Default \code{0.95}.
#' @param table With \code{output = "kable"} or \code{"dataframe"}, the
#'   table to return: \code{"impact"} (default, the group comparison),
#'   \code{"dif"} (the estimated shifts), \code{"items"} (the impact of
#'   each item, with two or more items), \code{"local"} (the local bias),
#'   \code{"rates"} (needs \code{cut}) or \code{"projection"} (needs
#'   \code{target}).
#' @param output \code{"kable"} (default), \code{"dataframe"},
#'   \code{"ggplot"} (the local bias curve) or \code{"list"} (all tables
#'   and the kable of the one chosen by \code{table}, see Value).
#'
#' @return A data.frame, a \code{knitr_kable}, a \code{ggplot} or a list,
#'   depending on \code{output}. Nothing is attached as attributes. With
#'   \code{output = "dataframe"} or \code{"kable"}, the table chosen by
#'   \code{table}, which is the list element of the same name described
#'   below (formatted for display in the kable). With
#'   \code{output = "ggplot"}, a plot of the local bias curve.
#'
#'   With \code{output = "list"}: a list with
#'   \describe{
#'     \item{\code{impact}}{one row per estimator in \code{estimators}
#'       (\code{Estimator}: sum score, WLE mean, latent mean;
#'       \code{Units}) with \code{Delta_keep} and \code{Delta_split} (the
#'       group difference, focal minus reference, of the DIF groups or of
#'       \code{compare_var}, when the items are kept and when they are
#'       split), \code{SE_Delta} (the sampling SE of \code{Delta_split} in
#'       these data), \code{Impact} (\code{Delta_keep - Delta_split}, the
#'       bias in the group difference from keeping the items), \code{SE},
#'       \code{lower} and \code{upper}, \code{Pct_of_Delta}
#'       (\code{100 * Impact / abs(Delta_split)}), \code{SMD}
#'       (\code{Impact} divided by the estimator's SD under split, the
#'       square root of the average of the two group variances) and
#'       \code{Impact_in_SE}
#'       (\code{Impact / SE_Delta}).}
#'     \item{\code{dif}}{one row per item in \code{items} with \code{Item},
#'       \code{DIF} (the focal shift in logits, positive when the item is
#'       harder for the focal group), \code{SE}, \code{lower} and
#'       \code{upper}.}
#'     \item{\code{items}}{with two or more items, the impact of each:
#'       one row per item and estimator with \code{Item},
#'       \code{Estimator}, \code{Units}, \code{Impact} (the change in the
#'       group difference when this item is kept and the others stay
#'       split), \code{SE}, \code{lower} and \code{upper}. \code{NULL}
#'       with one item.}
#'     \item{\code{local}}{the local bias: one row per summary with
#'       \code{Quantity}, \code{Estimate}, \code{SE}, \code{lower},
#'       \code{upper} and \code{Theta} (where it occurs). The rows are the
#'       local bias where its absolute value is largest, in logits and in
#'       SEM units, and, with a \code{cut}, the local bias at the cut in
#'       logits and in SEM units. All four are signed.}
#'     \item{\code{rates}}{with a \code{cut}: one row per population
#'       (\code{"sample"}, and \code{"target"} with a \code{target}),
#'       grouping (\code{By}: \code{"dif_var"}, and with
#'       \code{compare_var} also \code{"compare_var"}), group, strategy (\code{"keep"}, \code{"split"},
#'       \code{"keep - split"}) and rate, with \code{Estimate}, \code{SE},
#'       \code{lower} and \code{upper}. The rates are shares of the group:
#'       \code{"at or above"} (classified at or above the cut),
#'       \code{"false negative"} (latent value at or above the cut,
#'       classified below) and \code{"false positive"}. With
#'       \code{compare_var} and a \code{target}, the target rates are given
#'       for the compared groups only. \code{NULL} without a cut.}
#'     \item{\code{rule}}{with a \code{cut}: the classification rule, one
#'       row per DIF group and strategy with \code{Lowest_raw_score} (the
#'       lowest raw score classified at or above the cut; the maximum
#'       score plus 1 when none is) and, for a cut on the logit scale,
#'       \code{WLE} (that score's WLE).}
#'     \item{\code{projection}}{with a \code{target}: one row per
#'       estimator in \code{estimators} with \code{Impact}, \code{SE}, \code{lower},
#'       \code{upper}, \code{SE_Delta} (the SE of the group difference in
#'       a study of the target's size) and \code{Impact_in_SE}.}
#'     \item{\code{curve}}{the local bias over the central 95% of the
#'       latent distribution: \code{Theta}, \code{b}, \code{SE},
#'       \code{lower}, \code{upper} and \code{SEM} (the reference group's
#'       standard error of measurement at \code{Theta}).}
#'     \item{\code{settings}}{a one-row data.frame with \code{Reference},
#'       \code{Focal} (the DIF groups), \code{Comparison} (the groups whose
#'       difference the impact refers to), \code{Compare_reference},
#'       \code{Compare_focal}, \code{Share_focal_in_compare_ref} and
#'       \code{Share_focal_in_compare_focal} (the share of the DIF focal
#'       group in each compared group; all four \code{NA} without
#'       \code{compare_var}), \code{Estimators}, \code{Items_split},
#'       \code{Common_items}, \code{Cut}, \code{Cut_scale}, \code{Conf},
#'       the latent means and SDs (\code{Mean_ref}, \code{SD_ref},
#'       \code{Mean_focal}, \code{SD_focal}), \code{Range_lo} and
#'       \code{Range_hi} (the central 95% of the latent distribution),
#'       \code{Theta_to_pooled} (see Details), the target (\code{Target_n_ref},
#'       \code{Target_n_focal}, \code{Target_mean_ref},
#'       \code{Target_sd_ref}, \code{Target_mean_focal},
#'       \code{Target_sd_focal}, \code{Target_share_ref},
#'       \code{Target_share_focal}, \code{NA} without one or when not
#'       used; with \code{compare_var} the sizes are those of the compared
#'       groups), \code{Items}, \code{N} (respondents used),
#'       \code{N_excluded} (rows dropped for a missing \code{dif_var} or
#'       \code{compare_var}, no responses or incomplete responses),
#'       \code{N_incomplete} (of these, rows dropped for incomplete
#'       responses), one \code{n_<group>} column per DIF group and, with
#'       \code{compare_var}, one \code{n_compare_<group>} column per
#'       compared group.}
#'     \item{\code{kable}}{the table chosen by \code{table}, as
#'       \code{output = "kable"} gives it.}
#'   }
#'
#' @details
#' \strong{Models.} Under \emph{keep}, everyone is scored with one set of
#' item parameters, a CML partial credit (or Rasch) fit to both groups.
#' Under \emph{split}, each item in \code{items} has its thresholds shifted
#' by the same amount in the focal group (uniform DIF), the other items are
#' common to both groups and link them, and the model is fitted by CML.
#' Three estimators of the group difference are available: the raw sum
#' score (under split, the focal group's sum score is equated to the
#' reference group's items by true-score equating), the mean WLE (Warm,
#' 1989), which is what a WLE lookup table gives, and the latent mean
#' (normal latent distribution per group, fitted by marginal ML with the
#' item parameters fixed). The first two are reported by default, since
#' they are what is usually compared. The latent mean is for analyses in a
#' latent-variable model. Removing the items gives about
#' the same group difference as splitting them, so it is not reported.
#'
#' \strong{Comparing other groups.} With \code{compare_var}, the DIF is
#' still estimated between the groups of \code{dif_var}, and every person
#' is scored with their DIF group's parameters, but the group difference is
#' between the groups of \code{compare_var}. Each compared group is then a
#' mixture of the DIF groups: its latent mean is fitted with one normal
#' distribution, each person's likelihood from their DIF group's parameters.
#' Keeping the items biases this difference in proportion to how much the
#' two compared groups differ in their share of the DIF focal group. With
#' equal shares the bias in the group difference nearly cancels, but the
#' local bias and the classification rates do not change: a person in one
#' DIF group is still shifted relative to a person with the same latent
#' value in the other, whatever group they are compared in. The local bias
#' and the rule are therefore reported between the DIF groups. The rates
#' are reported for the DIF groups and for the compared groups, the latter
#' from the latent distribution of each combination of a DIF group and a
#' compared group (fitted by marginal ML under the split model), weighted by
#' the shares. Every combination needs at least 2 respondents, or none.
#' With a \code{cut}, and with a \code{target} for the combinations it
#' gives weight, each combination's latent distribution is fitted on its
#' own, so its respondents must also differ in raw score; otherwise the
#' function stops and names the combination.
#'
#' \strong{Size of the impact.} A DIF test that is significant says that
#' DIF exists, not that it matters (Meade, 2010). The impact is the bias in
#' the group difference from keeping the items, reported in the
#' estimator's own units, as a percentage of the group difference, as a
#' standardised mean difference (the SD is the square root of the average
#' of the two group variances, so it does not depend on the ratio of the
#' group sizes), and in units of the SE of the group difference in these
#' data. The last one grows with the sample size for the same DIF. It
#' shows whether a confidence interval for the group difference can be
#' trusted, not whether the DIF matters. When the items
#' were flagged in the same data, an impact interval that excludes zero
#' adds nothing to the DIF test. Its size is what to judge.
#'
#' \strong{Local bias.} For a person at latent value \eqn{\theta}, the
#' local bias \eqn{b(\theta)} is how far a focal person lands from a
#' reference person with the same \eqn{\theta} when both are scored with
#' the reference group's parameters (the horizontal distance between the
#' two test characteristic curves). It is negative when the DIF makes the
#' items harder for the focal group. It is reported where its absolute
#' value is largest over the central 95% of the latent distribution of
#' both groups together, with its sign, in logits and in units of the
#' reference group's standard error of measurement (SEM). With DIF items in
#' opposite directions the group-mean bias can cancel while persons in
#' parts of the scale are still shifted.
#'
#' \strong{Rates at a cut.} With a \code{cut}, persons are classified by
#' their WLE (or raw score). Under split, the focal group's WLE comes from
#' its own item parameters, and its raw score is equated. The rule (which
#' raw scores are classified at or above the cut, per group and strategy)
#' is taken from the fit and held fixed. An equated focal score counts as
#' at or above a sum-score cut when it is at or above \code{cut - 0.5}.
#' The rates of the rule are computed from the split model and each
#' group's estimated latent distribution. They therefore describe the rule
#' these data give, which can differ from the rule of the population by
#' one raw score, so the rule is reported with them (\code{rule}). The difference keep - split is zero whenever the
#' two strategies classify the same raw scores. On the sum-score scale,
#' the true status is a latent value at or above the point where the
#' reference group's expected score is \code{cut - 0.5}.
#'
#' \strong{Projection.} A study that uses the scale in another population,
#' or with other group sizes, gets the same item parameters and DIF but a
#' different bias in the group difference, a different SE, and different
#' rates. With \code{target}, these are computed for the target
#' population from the estimated split model (population CML for the keep
#' parameters). Their uncertainty comes from the present data and does
#' not shrink with the target size. For the rates it includes the
#' uncertainty of the estimated latent means and SDs when \code{target}
#' leaves them at their defaults. The rates in the target population are
#' those of the rule fitted to these data, as when a scoring table from one
#' study is used in another population, while the projected impact refits
#' the pooled model in the target population. With a sum-score cut the keep
#' rule is the cut itself, so only a \code{theta} cut is affected. The
#' projection assumes that the item parameters and the DIF are the same in
#' the target population.
#'
#' \strong{Scale.} Latent values (\code{cut}, the latent means and SDs, the
#' range and location of the local bias, the \code{target} means) are on the
#' logit scale of the split model with the reference group's thresholds
#' centred to mean zero. \code{\link{RMpersonParameters}} and
#' \code{\link{RMitemParameters}} centre all thresholds of the pooled
#' model instead. Linked through the common items, a value on this
#' function's scale plus \code{Theta_to_pooled} (in the settings) is the
#' same latent value on that scale.
#'
#' \strong{Intervals.} The SE of the impact comes from each person's
#' contribution to its error: through the pooled (keep) parameters, the
#' split parameters, and the raw-score distributions of the groups. Keep
#' and split are estimated from the same persons, so much of their error
#' cancels in the impact. The impact of each item has its SE from the same
#' influence values, with the model that keeps that item common in place
#' of the pooled one. The per-item impacts need not add up to the joint
#' impact (in the simulations their sum was somewhat larger). The local
#' bias has delta-method intervals on the estimated shifts. The rates and
#' the projected impact have delta-method intervals on all parameters of
#' the split model and on the latent means and SDs that come from the data
#' (those \code{target} leaves at their defaults, or with
#' \code{compare_var} those of each combination of groups). In
#' simulations with the true DIF items split, these intervals covered
#' close to 95%. With 5 and 10 four-category items, one or two DIF items
#' of 0.5 or 0.8 logits (two in the same or in opposite directions) and
#' 250 to 800 persons per group, they covered .92 to .97 for the impact,
#' the per-item impacts and the impact projected to a target population
#' with other means and SDs, and .92 to .98 for the rates. The interval
#' for keep - split rates was the least accurate, down to .84 in a few
#' cells with a theta cut when the two rules differed. With
#' \code{compare_var} and two DIF items (1 and 0.6 logits), 5 and 10
#' four-category or 10 and 20 dichotomous items and 200 or 500 persons per
#' compared group, where the compared groups had shares of the focal group
#' of .5 and .5, .3 and .7, or 0 and 1 (the last is the comparison without
#' \code{compare_var}), they covered .93 to .98 for the impact and the
#' projected impact, .89 to .98 for the per-item impacts (lowest with
#' equal shares and 200 persons), and .92 to .97 for the rates. With equal
#' shares the impact is small, and an interval from the shifts alone,
#' without the sampling of persons, covered as little as .31 there.
#' The results hold for the items given: an item with DIF
#' that is not in \code{items} biases every estimate, and with few items a
#' falsely flagged item can cancel part of a real impact. The studies are
#' reported in full at
#' \url{https://pgmj.github.io/rasch_book/chapters/dif-impact.html}.
#'
#' \strong{Data.} Respondents with missing responses are dropped (with a
#' message), since the latent means are fitted to the raw-score
#' distribution. Every category an item uses must be used in the data,
#' and not only by respondents with a zero or perfect score, or the
#' function stops and names the items. Unlike \code{\link{RMdifAnchor}}, a
#' category need not be used in both groups, since the shift model shares
#' an item's thresholds across groups.
#'
#' @references
#' Meade, A. W. (2010). A taxonomy of effect size measures for the
#' differential functioning of items and scales. *Journal of Applied
#' Psychology, 95*(4), 728-743. \doi{10.1037/a0018966}
#'
#' Warm, T. A. (1989). Weighted likelihood estimation of ability in item
#' response theory. *Psychometrika, 54*(3), 427-450.
#' \doi{10.1007/BF02294627}
#'
#' @seealso \code{\link{RMdifAnchor}} to find the items with DIF,
#'   \code{\link{RMdifLR}} and \code{\link{RMdifTree}}.
#'
#' @examples
#' \donttest{
#' data(phq9)
#' items <- phq9[, 1:9]
#'
#' # q9 is the item RMdifAnchor() flags for gender. Impact of keeping it on
#' # the comparison of men and women (rows with missing gender are dropped)
#' RMdifImpact(items, dif_var = phq9$gender, items = "q9")
#'
#' # Local bias, and rates at a sum score of 10
#' RMdifImpact(items, dif_var = phq9$gender, items = "q9", table = "local")
#' RMdifImpact(items, dif_var = phq9$gender, items = "q9", cut = 10,
#'             cut_scale = "sum", table = "rates")
#'
#' # Two items, with the impact of each
#' RMdifImpact(items, dif_var = phq9$gender, items = c("q2", "q9"),
#'             table = "items")
#'
#' # DIF by gender, comparing respondents with and without a university
#' # degree, all three estimators
#' uni <- ifelse(phq9$edu == "University", "university", "other")
#' RMdifImpact(items, dif_var = phq9$gender, items = "q9", compare_var = uni,
#'             estimators = c("sum", "wle", "latent"))
#'
#' # Projection to a survey of 2 000 women and 2 000 men
#' RMdifImpact(items, dif_var = phq9$gender, items = "q9",
#'             target = list(n = c(2000, 2000)), table = "projection")
#' }
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' \donttest{
#' # Local bias curve
#' RMdifImpact(items, dif_var = phq9$gender, items = "q9",
#'             output = "ggplot")
#' }
#'
#' @importFrom rlang .data
#' @export
RMdifImpact <- function(
  data,
  dif_var,
  items,
  reference = NULL,
  compare_var = NULL,
  compare_reference = NULL,
  estimators = c("sum", "wle"),
  cut = NULL,
  cut_scale = c("theta", "sum"),
  target = NULL,
  conf = 0.95,
  table = c("impact", "dif", "items", "local", "rates", "projection"),
  output = c("kable", "dataframe", "ggplot", "list")
) {
  cut_scale <- match.arg(cut_scale)
  table <- match.arg(table)
  output <- match.arg(output)
  .check_prob_arg(conf, "conf")
  if (missing(items) || is.null(items) || length(items) == 0L) {
    stop("`items` must name at least one item with DIF.", call. = FALSE)
  }
  if (output == "ggplot" && !requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for output = \"ggplot\".",
         call. = FALSE)
  }
  if (output == "kable" && !requireNamespace("knitr", quietly = TRUE)) {
    stop("Package 'knitr' is required for output = \"kable\".", call. = FALSE)
  }

  estimators <- .dimp_check_estimators(estimators)

  # --- Data ----------------------------------------------------------------
  validate_response_data(data)
  data <- as.data.frame(data)
  rownames(data) <- NULL  # row names track the rows that compare_var keeps
  if (!is.null(compare_var) && length(compare_var) != nrow(data)) {
    stop("`compare_var` must have the same length as nrow(data) (",
         nrow(data), "). Got ", length(compare_var), ".", call. = FALSE)
  }
  prep <- .prepare_dif_data(data, dif_var)
  data <- prep$data
  dif_factor <- prep$dif_factor
  n_total <- prep$n_total
  cmp_factor <- NULL
  if (!is.null(compare_var)) {
    cmp_factor <- droplevels(as.factor(compare_var)[as.integer(rownames(data))])
    na_c <- is.na(cmp_factor)
    if (any(na_c)) {
      message(sum(na_c), " row(s) with NA in `compare_var` dropped.")
      data <- data[!na_c, , drop = FALSE]
      dif_factor <- droplevels(dif_factor[!na_c])
      cmp_factor <- droplevels(cmp_factor[!na_c])
    }
  }
  groups <- levels(dif_factor)
  if (length(groups) != 2L) {
    stop(
      "`dif_var` must have exactly 2 non-missing groups; it has ",
      length(groups), ".",
      call. = FALSE
    )
  }
  if (is.null(reference)) {
    reference <- groups[1L]
  } else if (
    length(reference) != 1L || is.na(reference) ||
      !as.character(reference) %in% groups
  ) {
    stop(
      "`reference` must be one of the groups in `dif_var`: ",
      paste0("'", groups, "'", collapse = ", "), ".",
      call. = FALSE
    )
  }
  reference <- as.character(reference)
  focal_lab <- setdiff(groups, reference)
  cmp_ref <- cmp_foc <- NULL
  if (!is.null(cmp_factor)) {
    cgroups <- levels(cmp_factor)
    if (length(cgroups) != 2L) {
      stop("`compare_var` must have exactly 2 non-missing groups; it has ",
           length(cgroups), ".", call. = FALSE)
    }
    if (is.null(compare_reference)) {
      cmp_ref <- cgroups[1L]
    } else if (length(compare_reference) != 1L || is.na(compare_reference) ||
                 !as.character(compare_reference) %in% cgroups) {
      stop("`compare_reference` must be one of the groups in `compare_var`: ",
           paste0("'", cgroups, "'", collapse = ", "), ".", call. = FALSE)
    } else {
      cmp_ref <- as.character(compare_reference)
    }
    cmp_foc <- setdiff(cgroups, cmp_ref)
  } else if (!is.null(compare_reference)) {
    stop("`compare_reference` needs `compare_var`.", call. = FALSE)
  }

  # Categories in the full data, then in the complete cases used here.
  .check_complete_case_categories(data, who = "RMdifImpact()")
  complete <- stats::complete.cases(data)
  n_incomplete <- sum(!complete)
  if (!all(complete)) {
    message(sum(!complete), " respondent(s) with missing responses dropped ",
            "(RMdifImpact() uses complete cases).")
    data <- data[complete, , drop = FALSE]
    dif_factor <- dif_factor[complete]
    if (!is.null(cmp_factor)) cmp_factor <- cmp_factor[complete]
  }
  item_names <- names(data)
  items <- .dimp_resolve_items(items, item_names)
  if (length(items) >= length(item_names)) {
    stop(
      "At least one item must stay common to both groups, to link them. ",
      "`items` names all ", length(item_names), " items.",
      call. = FALSE
    )
  }
  X <- as.matrix(data)
  storage.mode(X) <- "integer"
  ec <- .extreme_only_categories(X)
  if (nrow(ec) > 0L) {
    stop(.category_error(
      paste0(.extreme_only_message(ec),
             if (n_incomplete > 0L) {
               paste0(" (In the ", nrow(X), " respondents with complete ",
                      "responses, which RMdifImpact() uses.)")
             },
             " RMdifImpact() stops here."),
      unique(ec$Item)
    ))
  }
  focal <- dif_factor == focal_lab
  n <- c(sum(!focal), sum(focal))
  if (any(n < 2L)) {
    stop("Each group needs at least 2 respondents with complete responses.",
         call. = FALSE)
  }
  .dimp_check_shifts(X, focal, items, c(reference, focal_lab))
  R <- sum(apply(X, 2L, max))
  cmp <- NULL
  if (!is.null(cmp_factor)) {
    cfocal <- cmp_factor == cmp_foc
    # Rows: compared groups (reference, focal); columns: DIF groups.
    cell_n <- rbind(c(sum(!cfocal & !focal), sum(!cfocal & focal)),
                    c(sum(cfocal & !focal), sum(cfocal & focal)))
    if (any(rowSums(cell_n) < 2L)) {
      stop("Each group in `compare_var` needs at least 2 respondents with ",
           "complete responses.", call. = FALSE)
    }
    if (any(cell_n == 1L)) {
      stop("Each combination of a `dif_var` group and a `compare_var` group ",
           "needs at least 2 respondents with complete responses, or none.",
           call. = FALSE)
    }
    cmp <- list(cfocal = cfocal, cell_n = cell_n,
                labels = list(cmp = c(cmp_ref, cmp_foc),
                              dif = c(reference, focal_lab)))
  }

  # --- Cut and target --------------------------------------------------------
  if (!is.null(cut)) {
    if (!is.numeric(cut) || length(cut) != 1L || !is.finite(cut)) {
      stop("`cut` must be a single finite number, or NULL.", call. = FALSE)
    }
    if (cut_scale == "sum" && (cut != round(cut) || cut < 1 || cut > R)) {
      stop("With cut_scale = \"sum\", `cut` must be a whole number from 1 ",
           "to the maximum score (", R, ").", call. = FALSE)
    }
  }
  target <- .dimp_check_target(target, reference, focal_lab, cmp_ref, cmp_foc,
                               cmp)
  if (!is.null(cmp)) .dimp_check_cells(rowSums(X), focal, cmp, cut, target)
  shows_table <- output %in% c("kable", "dataframe", "list")
  if (shows_table && table == "rates" && is.null(cut)) {
    stop("table = \"rates\" needs a `cut`.", call. = FALSE)
  }
  if (shows_table && table == "projection" && is.null(target)) {
    stop("table = \"projection\" needs a `target`.", call. = FALSE)
  }
  if (shows_table && table == "items" && length(items) < 2L) {
    stop("table = \"items\" needs two or more items in `items`.",
         call. = FALSE)
  }

  # --- Estimation ------------------------------------------------------------
  est <- .dimp_estimate(X, focal, items, cut, cut_scale, target, cmp = cmp)
  z <- stats::qnorm(1 - (1 - conf) / 2)
  res <- .dimp_tables(est, z, item_names, reference, focal_lab, cut,
                      cut_scale, estimators, cmp_ref, cmp_foc)
  na_n <- function(v, i) if (is.null(v)) NA_real_ else v[i]

  settings <- data.frame(
    Reference = reference,
    Focal = focal_lab,
    Comparison = if (is.null(cmp)) paste0(focal_lab, " minus ", reference) else
      paste0(cmp_foc, " minus ", cmp_ref),
    Compare_reference = if (is.null(cmp)) NA_character_ else cmp_ref,
    Compare_focal = if (is.null(cmp)) NA_character_ else cmp_foc,
    Share_focal_in_compare_ref = if (is.null(cmp)) NA_real_ else
      cmp$cell_n[1L, 2L] / sum(cmp$cell_n[1L, ]),
    Share_focal_in_compare_focal = if (is.null(cmp)) NA_real_ else
      cmp$cell_n[2L, 2L] / sum(cmp$cell_n[2L, ]),
    Estimators = paste(estimators, collapse = ", "),
    Items_split = paste(item_names[est$items], collapse = ", "),
    Common_items = length(item_names) - length(est$items),
    Cut = if (is.null(cut)) NA_real_ else cut,
    Cut_scale = if (is.null(cut)) NA_character_ else cut_scale,
    Conf = conf,
    Mean_ref = est$lat_mu[1L], SD_ref = est$lat_sd[1L],
    Mean_focal = est$lat_mu[2L], SD_focal = est$lat_sd[2L],
    Range_lo = est$range[1L], Range_hi = est$range[2L],
    Theta_to_pooled = est$theta_to_pooled,
    Target_n_ref = if (is.null(est$target)) NA_real_ else est$target$n[1L],
    Target_n_focal = if (is.null(est$target)) NA_real_ else est$target$n[2L],
    Target_mean_ref = na_n(est$target$mean, 1L),
    Target_sd_ref = na_n(est$target$sd, 1L),
    Target_mean_focal = na_n(est$target$mean, 2L),
    Target_sd_focal = na_n(est$target$sd, 2L),
    Target_share_ref = na_n(est$target$share, 1L),
    Target_share_focal = na_n(est$target$share, 2L),
    Items = length(item_names),
    N = nrow(X),
    N_excluded = n_total - nrow(X),
    N_incomplete = n_incomplete,
    stringsAsFactors = FALSE
  )
  settings[[paste0("n_", reference)]] <- n[1L]
  settings[[paste0("n_", focal_lab)]] <- n[2L]
  if (!is.null(cmp)) {
    settings[[paste0("n_compare_", cmp_ref)]] <- sum(cmp$cell_n[1L, ])
    settings[[paste0("n_compare_", cmp_foc)]] <- sum(cmp$cell_n[2L, ])
  }

  if (output == "list") {
    kbl <- render_dif_impact_kable(res[[table]], table, settings, conf, cut,
                                   cut_scale, n_total)
    return(c(res, list(settings = settings, kable = kbl)))
  }
  if (output == "ggplot") {
    return(render_dif_impact_ggplot(res$curve, est, settings, conf,
                                    n_total))
  }
  df <- res[[table]]
  if (output == "dataframe") {
    return(df)
  }
  render_dif_impact_kable(df, table, settings, conf, cut, cut_scale, n_total)
}

# =====================================================================
# Argument helpers
# =====================================================================

#' Item names or positions to sorted column indices
#' @keywords internal
#' @noRd
.dimp_resolve_items <- function(items, item_names) {
  if (is.character(items)) {
    bad <- setdiff(items, item_names)
    if (length(bad)) {
      stop("`items` not found in `data`: ", paste(bad, collapse = ", "), ".",
           call. = FALSE)
    }
    idx <- match(items, item_names)
  } else if (is.numeric(items) && all(is.finite(items)) &&
               all(items == round(items))) {
    idx <- as.integer(items)
    if (any(idx < 1L | idx > length(item_names))) {
      stop("`items` positions must be between 1 and ", length(item_names),
           ".", call. = FALSE)
    }
  } else {
    stop("`items` must be item names or column positions.", call. = FALSE)
  }
  if (anyDuplicated(idx)) {
    stop("`items` lists an item more than once.", call. = FALSE)
  }
  sort(idx)
}

#' Check the estimators to report, in the fixed order sum, wle, latent
#' @keywords internal
#' @noRd
.dimp_check_estimators <- function(estimators) {
  ok <- c("sum", "wle", "latent")
  if (!is.character(estimators) || !length(estimators) ||
        anyNA(estimators) || !all(estimators %in% ok)) {
    stop("`estimators` must be one or more of \"sum\", \"wle\" and ",
         "\"latent\".", call. = FALSE)
  }
  intersect(ok, estimators)
}

#' Check and order the target population (reference first)
#'
#' Without `compare_var`, the groups are the DIF groups and `target` takes
#' `n`, `mean` and `sd`. With it, the groups are the compared groups and
#' `target` takes `n` and `share` (the share of the DIF focal group in each,
#' default the shares in the data). The latent distributions are then those
#' estimated per cell.
#' @keywords internal
#' @noRd
.dimp_check_target <- function(target, reference, focal_lab, cmp_ref = NULL,
                               cmp_foc = NULL, cmp = NULL) {
  if (is.null(target)) return(NULL)
  if (!is.list(target) || is.null(target$n)) {
    stop("`target` must be a list with at least `n` (group sizes).",
         call. = FALSE)
  }
  allowed <- if (is.null(cmp)) c("n", "mean", "sd") else c("n", "share")
  bad <- setdiff(names(target), allowed)
  if (length(bad)) {
    stop("Unknown element(s) in `target`: ", paste(bad, collapse = ", "),
         ". Use ", paste0("`", allowed, "`", collapse = ", "),
         if (!is.null(cmp)) paste0(" (with `compare_var`, the latent ",
                                   "distributions are those estimated per ",
                                   "group combination)"), ".", call. = FALSE)
  }
  if (!is.null(cmp)) {
    reference <- cmp_ref
    focal_lab <- cmp_foc
  }
  ord <- function(v, what) {
    if (is.null(v)) return(NULL)
    if (!is.numeric(v) || length(v) != 2L || any(!is.finite(v))) {
      stop("`target$", what, "` must be two finite numbers (reference, ",
           "focal).", call. = FALSE)
    }
    if (!is.null(names(v)) && any(nzchar(names(v))) &&
          !all(nzchar(names(v)))) {
      stop("`target$", what, "` must name both groups or neither.",
           call. = FALSE)
    }
    if (!is.null(names(v)) && all(nzchar(names(v)))) {
      if (!setequal(names(v), c(reference, focal_lab))) {
        stop("The names of `target$", what, "` must be the groups: '",
             reference, "' and '", focal_lab, "'.", call. = FALSE)
      }
      v <- v[c(reference, focal_lab)]
    }
    unname(v)
  }
  out <- list(n = ord(target$n, "n"), mean = ord(target$mean, "mean"),
              sd = ord(target$sd, "sd"))
  if (any(out$n < 2)) {
    stop("`target$n` must be at least 2 in each group.", call. = FALSE)
  }
  if (!is.null(cmp)) {
    sh <- ord(target$share, "share")
    if (is.null(sh)) sh <- cmp$cell_n[, 2L] / rowSums(cmp$cell_n)
    if (any(sh < 0 | sh > 1)) {
      stop("`target$share` must be between 0 and 1.", call. = FALSE)
    }
    # A cell the target uses must have respondents in the data, for its
    # latent distribution.
    need <- cbind(sh < 1, sh > 0) & cmp$cell_n == 0L
    if (any(need)) {
      stop("`target$share` uses a combination of `dif_var` and ",
           "`compare_var` groups that has no respondents in the data, so its ",
           "latent distribution cannot be estimated.", call. = FALSE)
    }
    out$share <- sh
  }
  # The rates integrate over a latent grid of at least -10 to 10 logits in
  # steps of 0.02.
  if (!is.null(out$sd) && any(out$sd < 0.1)) {
    stop("`target$sd` must be at least 0.1.", call. = FALSE)
  }
  if (!is.null(out$mean) &&
        any(abs(out$mean) + 4 * (if (is.null(out$sd)) 0 else out$sd) > 10)) {
    stop("`target$mean` plus or minus 4 `target$sd` must lie within -10 ",
         "and 10 logits.", call. = FALSE)
  }
  out
}

#' Check the cells whose latent distributions are fitted on their own
#'
#' With `cut` every non-empty cell (compared group by DIF group) gets its own
#' latent N(mu, sd); with `target` the cells the target uses do. A cell whose
#' respondents all have the same raw score has no information on the SD, so
#' its fit runs to SD 0. Stop before estimation and name the cell.
#' @param r Raw scores of the complete respondents.
#' @keywords internal
#' @noRd
.dimp_check_cells <- function(r, focal, cmp, cut, target) {
  if (is.null(cut) && is.null(target)) return(invisible(NULL))
  used <- cmp$cell_n > 0L
  if (is.null(cut)) used <- used & cbind(target$share < 1, target$share > 0)
  bad <- character()
  for (ci in 1:2) for (g in 1:2) {
    if (!used[ci, g]) next
    rows <- (cmp$cfocal == (ci == 2L)) & (focal == (g == 2L))
    if (length(unique(r[rows])) < 2L) {
      bad <- c(bad, paste0(.dimp_cell_label(cmp, ci, g), " (",
                           sum(rows), " respondents, all with raw score ",
                           r[rows][1L], ")"))
    }
  }
  if (length(bad)) {
    stop("With ", if (!is.null(cut)) "a `cut`" else "a `target`", ", ",
         "the latent distribution of each combination of `dif_var` and ",
         "`compare_var` groups it uses is estimated on its own, which needs ",
         "respondents with different raw scores. These have one raw score: ",
         paste(bad, collapse = "; "), ". Merge groups or remove these ",
         "respondents.", call. = FALSE)
  }
  invisible(NULL)
}

#' Label of a cell: compared group ci, DIF group g
#' @keywords internal
#' @noRd
.dimp_cell_label <- function(cmp, ci, g) {
  paste0("`dif_var` = ", cmp$labels$dif[g], " with `compare_var` = ",
         cmp$labels$cmp[ci])
}

#' Stop when a cell fit has no usable estimate
#' @param fit A `.dimp_mml_fit()` result fitted with `hessian = TRUE`.
#' @keywords internal
#' @noRd
.dimp_stop_cell_fit <- function(fit, cmp, ci, g) {
  if (fit$convergence == 0L && !is.null(fit$vcov1)) return(invisible(NULL))
  stop("The latent distribution of ", .dimp_cell_label(cmp, ci, g), " (",
       cmp$cell_n[ci, g], " respondents) could not be estimated: its fit ",
       "did not converge or its information matrix is not positive ",
       "definite. Too few respondents, or raw scores that vary too little, ",
       "are the usual cause. Merge groups or remove these respondents.",
       call. = FALSE)
}

# =====================================================================
# Estimation
# =====================================================================

#' All estimates and their gradients-based SEs
#'
#' @param X Complete integer response matrix (items from 0).
#' @param focal Logical, focal group membership.
#' @param items Sorted column indices of the split items.
#' @param target Checked target list or `NULL`.
#' @param cmp `NULL`, or a list with `cfocal` (logical, focal group of
#'   `compare_var`) and `cell_n` (2 x 2 counts, compared groups by DIF
#'   groups). The group difference is then between the compared groups.
#' @return A list of raw results for `.dimp_tables()`.
#' @keywords internal
#' @noRd
.dimp_estimate <- function(X, focal, items, cut, cut_scale, target,
                           cmp = NULL, h = 1e-3) {
  nm <- colnames(X)
  n <- c(sum(!focal), sum(focal))
  m <- apply(X, 2L, max)
  R <- sum(m)
  r <- rowSums(X)
  pr <- list(tabulate(r[!focal] + 1L, R + 1L) / n[1L],
             tabulate(r[focal] + 1L, R + 1L) / n[2L])
  common <- setdiff(seq_along(nm), items)

  # The group comparison: the DIF groups, or the groups of compare_var.
  if (is.null(cmp)) {
    cfun <- function(th, equate, lat_start = NULL, hessian = TRUE) {
      .dimp_compare(th, pr, n, equate, lat_start, hessian = hessian)
    }
  } else {
    prc <- lapply(list(!cmp$cfocal, cmp$cfocal), function(cr) {
      lapply(list(!focal, focal), function(gr) {
        rows <- cr & gr
        if (any(rows)) tabulate(r[rows] + 1L, R + 1L) / sum(rows) else
          numeric(R + 1L)
      })
    })
    nc <- rowSums(cmp$cell_n)
    wc <- cmp$cell_n[, 2L] / nc
    cfun <- function(th, equate, lat_start = NULL, hessian = TRUE) {
      .dimp_compare_mix(th, prc, wc, nc, equate, lat_start, hessian = hessian)
    }
  }

  # Keep: pooled CML (the data were checked by the caller).
  pooled <- .cml_fit(X, model = "pcm", hessian = FALSE, check = FALSE)
  thr_keep <- .center_thresholds(
    .cml_threshold_summary(pooled, X, se = FALSE)$thr_list
  )
  keep <- cfun(list(ref = thr_keep, focal = thr_keep), equate = FALSE)

  # Split: shift CML, started from the pooled fit with zero shifts.
  stats <- .dimp_data_stats(X, focal, m)
  prep <- .dimp_prep(m, items, stats)
  nd <- length(items)
  start <- c(unname(stats::coef(pooled)), rep(0, nd))
  if (length(start) != prep$P - 1L + nd) start <- NULL
  fit <- .dimp_fit(prep, start = start, hessian = TRUE)
  if (fit$convergence != 0L) {
    warning("The split model did not converge (optim code ",
            fit$convergence, "). Results may be unreliable.", call. = FALSE)
  }
  P <- prep$P
  idx <- P - 1L + seq_len(nd)
  par_hat <- fit$par
  np <- length(par_hat)
  d_hat <- par_hat[idx]
  # A shift that runs off has no finite estimate. .dimp_check_shifts()
  # catches the known causes before the fit; this catches the rest. The
  # check runs before the covariance test: a runaway shift leaves the
  # Hessian singular, and whether solve() still returns a (huge) inverse
  # depends on the BLAS, so without the order the user would see the
  # generic covariance error on some platforms.
  se_d <- if (is.null(fit$vcov)) rep(NA_real_, nd) else
    sqrt(diag(fit$vcov[idx, idx, drop = FALSE]))
  runaway <- abs(d_hat) > 10 | (!is.na(se_d) & se_d > 5)
  if (any(runaway)) {
    stop(.category_error(paste0(
      "The DIF of ", paste0(nm[items[runaway]], " (shift ",
                            round(d_hat[runaway], 1), ", SE ",
                            ifelse(is.na(se_d[runaway]), "not computable",
                                   round(se_d[runaway], 1)),
                            ")", collapse = ", "),
      if (sum(runaway) == 1L) " has" else " have",
      " no usable estimate: a shift beyond 10 logits or an SE above 5 ",
      "means the estimate diverges. Most often the respondents of a group ",
      "are at the edge of what their raw scores allow on these items. ",
      "Combine groups, merge categories, or leave the item out of `items`."
    ), nm[items[runaway]]))
  }
  if (is.null(fit$vcov)) {
    stop("The covariance matrix of the split model could not be computed. ",
         "Small or sparse groups are the usual cause.", call. = FALSE)
  }
  V <- fit$vcov
  Vd <- V[idx, idx, drop = FALSE]
  thr <- .dimp_par_to_thr(par_hat, prep, nm)
  sp <- .dimp_compare(thr, pr, n, equate = TRUE)
  spc <- if (is.null(cmp)) sp else cfun(thr, equate = TRUE)
  # Needed whatever `estimators` says: the latent fits set the local-bias
  # range, enter the rates and the projection, and their covariance enters
  # the impact SE of every estimator.
  if (anyNA(c(keep$group[, "se"], sp$group[, "se"], spc$group[, "se"]))) {
    stop("The latent distribution of a group could not be estimated ",
         "(its information matrix is not positive definite). It is needed ",
         "even when \"latent\" is not in `estimators`: it sets the range of ",
         "the local bias, enters the rates and the projection, and enters ",
         "the SE of the impact for every estimator. Raw scores that vary ",
         "too little within a group are the usual cause. Merge groups or ",
         "remove these respondents.", call. = FALSE)
  }
  not_conv <- character()
  if (any(vapply(c(keep$lat, sp$lat, spc$lat), `[[`, integer(1L),
                 "convergence") != 0L)) {
    not_conv <- c(not_conv, "the latent mean fits")
  }
  lat_par <- lapply(sp$lat, `[[`, "par")
  lat_par_c <- lapply(spc$lat, `[[`, "par")
  lat_mu <- unname(vapply(sp$lat, `[[`, numeric(1L), "mu"))
  lat_sd <- unname(vapply(sp$lat, `[[`, numeric(1L), "sd"))
  unit <- function(q) h * (seq_len(nd) == q)
  shifted <- function(q, sgn) .dimp_with_shifts(thr, items, d_hat + sgn * unit(q))

  # Group comparison and the impact. SE from per-person influence values
  # (keep and split parameters and the cells' raw-score distributions; see
  # .dimp_impact_se_if()).
  impact <- keep$group[, "delta"] - spc$group[, "delta"]
  if (is.null(cmp)) {
    W <- diag(2L)
    ncell <- diag(n)
    ci_of <- focal + 1L
  } else {
    W <- cbind(1 - wc, wc)
    ncell <- cmp$cell_n
    ci_of <- cmp$cfocal + 1L
  }
  cell_of <- ci_of + 2L * focal
  prep_k <- .dimp_prep(m, integer(0), stats)
  par_k <- unname(stats::coef(pooled))
  if (length(par_k) != prep_k$P - 1L) {
    par_k <- .dimp_fit(prep_k, hessian = FALSE)$par
  }
  thk <- function(p) {
    tk <- .dimp_par_to_thr(p, prep_k, nm)$ref
    list(ref = tk, focal = tk)
  }
  Vk <- tryCatch(solve(stats::optimHess(par_k, .dimp_negll, .dimp_grad,
                                        prep = prep_k)),
                 error = function(e) NULL)
  if (is.null(Vk)) {
    stop("The covariance matrix of the pooled model could not be computed.",
         call. = FALSE)
  }
  zero <- numeric(R + 1L)
  pc <- if (is.null(cmp)) list(list(pr[[1L]], zero), list(zero, pr[[2L]])) else
    prc
  lin_k <- .dimp_delta_lin_setup(thk(par_k), FALSE, keep$lat, pc, W)
  lin_s <- .dimp_delta_lin_setup(thr, TRUE, spc$lat, pc, W)
  dkeep <- function(p) .dimp_delta_lin(lin_k, thk(p))[rownames(keep$group)]
  dsplit <- function(p) {
    .dimp_delta_lin(lin_s, .dimp_par_to_thr(p, prep, nm))[rownames(keep$group)]
  }
  Jk <- vapply(seq_along(par_k), function(q) {
    e <- h * (seq_along(par_k) == q)
    (dkeep(par_k + e) - dkeep(par_k - e)) / (2 * h)
  }, numeric(3L))
  Js <- vapply(seq_len(np), function(q) {
    e <- h * (seq_len(np) == q)
    -(dsplit(par_hat + e) - dsplit(par_hat - e)) / (2 * h)
  }, numeric(3L))
  rownames(Jk) <- rownames(Js) <- rownames(keep$group)
  IFs <- -.dimp_cml_scores(par_hat, prep, X, focal) %*% V
  ds <- .dimp_ddelta_dp(thr, TRUE, spc$lat, W, R)
  se_impact <- .dimp_impact_se_if(
    r, cell_of, ncell,
    IFk = -.dimp_cml_scores(par_k, prep_k, X, focal) %*% Vk,
    IFs = IFs, Jk = Jk, Js = Js,
    dk = .dimp_ddelta_dp(thk(par_k), FALSE, keep$lat, W, R),
    ds = ds
  )[rownames(keep$group)]

  # Per-item impacts: keep item q common, the other DIF items split. The SE
  # from influence values as for the joint impact, with the keep-q refit in
  # place of the pooled fit (the split side is the same).
  item_rows <- NULL
  item_se_na <- character()
  if (nd >= 2L) {
    item_rows <- lapply(seq_len(nd), function(q) {
      prep_q <- .dimp_prep(m, items[-q], stats)
      fq <- .dimp_fit(prep_q, start = c(par_hat[seq_len(P - 1L)], d_hat[-q]),
                      hessian = TRUE)
      if (fq$convergence != 0L) {
        not_conv <<- union(not_conv, "the per-item refits")
      }
      thq <- function(p) .dimp_par_to_thr(p, prep_q, nm)
      cq <- cfun(thq(fq$par), TRUE, lat_par_c)
      imp_q <- cq$group[, "delta"] - spc$group[, "delta"]
      se_q <- stats::setNames(rep(NA_real_, 3L), rownames(keep$group))
      if (is.null(fq$vcov) ||
            any(vapply(cq$lat, function(f) is.null(f$vcov1), logical(1L)))) {
        item_se_na <<- c(item_se_na, nm[items[q]])
      } else {
        lin_q <- .dimp_delta_lin_setup(thq(fq$par), TRUE, cq$lat, pc, W)
        dq <- function(p) .dimp_delta_lin(lin_q, thq(p))[rownames(keep$group)]
        Jq <- vapply(seq_along(fq$par), function(k) {
          e <- h * (seq_along(fq$par) == k)
          (dq(fq$par + e) - dq(fq$par - e)) / (2 * h)
        }, numeric(3L))
        rownames(Jq) <- rownames(keep$group)
        se_q <- .dimp_impact_se_if(
          r, cell_of, ncell,
          IFk = -.dimp_cml_scores(fq$par, prep_q, X, focal) %*% fq$vcov,
          IFs = IFs, Jk = Jq, Js = Js,
          dk = .dimp_ddelta_dp(thq(fq$par), TRUE, cq$lat, W, R),
          ds = ds
        )[rownames(keep$group)]
      }
      list(impact = imp_q, se = se_q)
    })
  }
  if (length(item_se_na)) {
    warning("The SE of the per-item impact of ",
            paste(item_se_na, collapse = ", "), " could not be computed ",
            "(information matrix not positive definite), so it is NA.",
            call. = FALSE)
  }

  # Classification parts (needed for b at a sum-score cut too).
  pt_hat <- NULL
  theta_cut <- NULL
  if (!is.null(cut)) {
    pt_hat <- .dimp_rate_parts(thr, items,
                               if (cut_scale == "sum") cut else NULL)
    theta_cut <- if (cut_scale == "theta") cut else pt_hat$theta_c_sum
  }

  # Local bias over the central 95% of the latent mixture. The curve and
  # the table use the same grid, so the plotted maximum is the tabled one.
  rng <- .dimp_range(lat_mu, lat_sd, n[2L] / sum(n))
  grid <- seq(rng[1L], rng[2L], length.out = 401L)
  bc <- .dimp_b_at(thr, grid)
  where <- .dimp_local_where(bc, grid)
  lb <- .dimp_local_at(thr, where, theta_cut)
  Gl <- matrix(0, length(lb), nd)
  Gc <- matrix(0, length(grid), nd)
  for (q in seq_len(nd)) {
    Gl[, q] <- (.dimp_local_at(shifted(q, 1), where, theta_cut) -
                  .dimp_local_at(shifted(q, -1), where, theta_cut)) / (2 * h)
    Gc[, q] <- (.dimp_b_at(shifted(q, 1), grid)$b -
                  .dimp_b_at(shifted(q, -1), grid)$b) / (2 * h)
  }
  se_lb <- sqrt(pmax(rowSums((Gl %*% Vd) * Gl), 0))
  names(se_lb) <- names(lb)
  se_curve <- sqrt(pmax(rowSums((Gc %*% Vd) * Gc), 0))

  # Scale offset to the pooled model (through the common items).
  loc <- function(tl) vapply(tl, mean, numeric(1L))
  link <- mean(loc(thr$ref)[common]) - mean(loc(thr_keep)[common])

  # Target population: means and SDs default to the estimates.
  target_default <- c(mean = FALSE, sd = FALSE)
  if (!is.null(target) && is.null(cmp)) {
    target_default <- c(mean = is.null(target$mean), sd = is.null(target$sd))
    if (is.null(target$mean)) target$mean <- lat_mu
    if (is.null(target$sd)) target$sd <- lat_sd
  }

  # Rates of the fitted rule, delta method on all split-model parameters.
  # Latent (mu, log sd) of the DIF groups under the split model, their
  # sampling covariance, and how they follow the item parameters (forward
  # differences). For the rates, and for the projection when its target
  # moments default to the estimates.
  ms_hat <- c(lat_par[[1L]], lat_par[[2L]])  # mu, log sd per group
  Vms <- Jms <- NULL
  if (!is.null(cut) ||
        (!is.null(target) && is.null(cmp) && any(target_default))) {
    Vms <- matrix(0, 4L, 4L)
    Vms[1:2, 1:2] <- sp$lat[[1L]]$vcov1 / n[1L]
    Vms[3:4, 3:4] <- sp$lat[[2L]]$vcov1 / n[2L]
    Jms <- matrix(0, 4L, np)
    for (p in seq_len(np)) {
      tp <- .dimp_par_to_thr(par_hat + h * (seq_len(np) == p), prep, nm)
      Jms[, p] <- (c(.dimp_mml_fit(tp$ref, pr[[1L]], lat_par[[1L]],
                                   hessian = FALSE)$par,
                     .dimp_mml_fit(tp$focal, pr[[2L]], lat_par[[2L]],
                                   hessian = FALSE)$par) - ms_hat) / h
    }
  }
  vq <- function(G, Vx) rowSums((G %*% Vx) * G)

  rates <- NULL
  if (!is.null(cut)) {
    wk <- .dimp_wle_by_score(thr_keep) + link
    rule <- .dimp_rule(pt_hat, wk, cut_scale, cut)
    th_c <- function(pt) if (cut_scale == "theta") cut else pt$theta_c_sum
    rs <- function(pt, ms) {
      .dimp_fixed_rates(pt, rule, ms[c(1L, 3L)], exp(ms[c(2L, 4L)]), th_c(pt))
    }
    # Target means and SDs left at their defaults are the estimates, and
    # carry their uncertainty as in the sample rates.
    rp <- function(pt, ms) {
      mu <- if (target_default[["mean"]]) ms[c(1L, 3L)] else target$mean
      sd <- if (target_default[["sd"]]) exp(ms[c(2L, 4L)]) else target$sd
      .dimp_fixed_rates(pt, rule, mu, sd, th_c(pt))
    }
    tgt_dif <- !is.null(target) && is.null(cmp)
    est_s <- rs(pt_hat, ms_hat)
    est_p <- if (tgt_dif) rp(pt_hat, ms_hat)
    cut_raw <- if (cut_scale == "sum") cut else NULL
    # The compared groups' rates share the rate parts of this loop.
    rc <- if (!is.null(cmp)) {
      .dimp_rates_compare_setup(thr, prep, par_hat, nm, prc, cmp, rule,
                                pt_hat, th_c, target, h)
    }
    Gs <- matrix(0, length(est_s), np)
    Gp <- if (tgt_dif) matrix(0, length(est_p), np)
    for (p in seq_len(np)) {
      e <- h * (seq_len(np) == p)
      pt_u <- .dimp_rate_parts(.dimp_par_to_thr(par_hat + e, prep, nm), items,
                               cut_raw, rule = FALSE, grid = pt_hat$grid)
      pt_l <- .dimp_rate_parts(.dimp_par_to_thr(par_hat - e, prep, nm), items,
                               cut_raw, rule = FALSE, grid = pt_hat$grid)
      Gs[, p] <- (rs(pt_u, ms_hat + h * Jms[, p]) -
                    rs(pt_l, ms_hat - h * Jms[, p])) / (2 * h)
      if (tgt_dif) {
        Gp[, p] <- (rp(pt_u, ms_hat + h * Jms[, p]) -
                      rp(pt_l, ms_hat - h * Jms[, p])) / (2 * h)
      }
      if (!is.null(rc)) rc <- .dimp_rates_compare_grad(rc, p, pt_u, pt_l, h)
    }
    Gm <- matrix(0, length(est_s), 4L)
    Gmp <- if (tgt_dif) matrix(0, length(est_p), 4L)
    for (k in 1:4) {
      e <- h * (1:4 == k)
      Gm[, k] <- (rs(pt_hat, ms_hat + e) - rs(pt_hat, ms_hat - e)) / (2 * h)
      if (tgt_dif) {
        Gmp[, k] <- (rp(pt_hat, ms_hat + e) - rp(pt_hat, ms_hat - e)) / (2 * h)
      }
    }
    se_s <- sqrt(pmax(vq(Gs, V) + vq(Gm, Vms), 0))
    rates <- list(sample = list(est = est_s, se = se_s))
    if (tgt_dif) {
      rates$target <- list(est = est_p,
                           se = sqrt(pmax(vq(Gp, V) + vq(Gmp, Vms), 0)))
    }
    rates$rule <- .dimp_rule_cuts(rule)
    if (!is.null(cmp)) {
      rcs <- .dimp_rates_compare_se(rc, V, pt_hat, h)
      rates$sample_cmp <- rcs$sample
      rates$target_cmp <- rcs$target
    }
    rates$wle <- list(keep = wk, ref = pt_hat$wle_ref,
                      focal = pt_hat$wle_focal)
  }

  # Projection of the impact. Delta method on all split-model parameters
  # and on the latent moments the target takes from the data: the DIF
  # groups' (mu, log sd) left at their defaults, or with compare_var the
  # cells' (mu, log sd). The moments also follow the item parameters (Jm).
  projection <- NULL
  if (!is.null(target)) {
    if (is.null(cmp)) {
      mm_hat <- if (any(target_default)) ms_hat else numeric(0)
      Vm <- if (any(target_default)) Vms
      Jm <- if (any(target_default)) Jms
      pimp_at <- function(th, mm, start = NULL, se = FALSE) {
        tg <- target
        if (target_default[["mean"]]) tg$mean <- mm[c(1L, 3L)]
        if (target_default[["sd"]]) tg$sd <- exp(mm[c(2L, 4L)])
        .dimp_project(th, tg, start = start, se = se)
      }
    } else {
      # A cell the target uses must have a usable fit; one it does not use
      # only gets the convergence warning.
      used <- cbind(target$share < 1, target$share > 0)
      cell_fit <- lapply(1:2, function(ci) lapply(1:2, function(g) {
        if (cmp$cell_n[ci, g] == 0L) return(NULL)
        f <- .dimp_mml_fit(thr[[g]], prc[[ci]][[g]], hessian = used[ci, g])
        if (used[ci, g]) {
          .dimp_stop_cell_fit(f, cmp, ci, g)
        } else if (f$convergence != 0L) {
          not_conv <<- union(not_conv, "the cell fits")
        }
        f
      }))
      uc <- which(used & cmp$cell_n > 0L, arr.ind = TRUE)  # compared, DIF
      ucell <- function(k) cell_fit[[uc[k, 1L]]][[uc[k, 2L]]]
      mm_hat <- unlist(lapply(seq_len(nrow(uc)), function(k) ucell(k)$par))
      Vm <- matrix(0, length(mm_hat), length(mm_hat))
      for (k in seq_len(nrow(uc))) {
        ix <- 2L * k - 1L:0L
        Vm[ix, ix] <- ucell(k)$vcov1 / cmp$cell_n[uc[k, 1L], uc[k, 2L]]
      }
      Jm <- matrix(0, length(mm_hat), np)
      for (p in seq_len(np)) {
        tp <- .dimp_par_to_thr(par_hat + h * (seq_len(np) == p), prep, nm)
        Jm[, p] <- (unlist(lapply(seq_len(nrow(uc)), function(k) {
          .dimp_mml_fit(tp[[uc[k, 2L]]], prc[[uc[k, 1L]]][[uc[k, 2L]]],
                        ucell(k)$par, hessian = FALSE)$par
        })) - mm_hat) / h
      }
      pimp_at <- function(th, mm, start = NULL, se = FALSE) {
        cm <- lapply(1:2, function(ci) lapply(1:2, function(g) {
          f <- cell_fit[[ci]][[g]]
          if (!is.null(f)) c(f$mu, f$sd)
        }))
        for (k in seq_len(nrow(uc))) {
          cm[[uc[k, 1L]]][[uc[k, 2L]]] <- c(mm[2L * k - 1L], exp(mm[2L * k]))
        }
        .dimp_project_mix(th, target, cm, start = start, se = se)
      }
    }
    pj <- pimp_at(thr, mm_hat, se = TRUE)
    if (!pj$convergence) not_conv <- c(not_conv, "the projection")
    if (anyNA(pj$se_target)) {
      warning("The SE of the latent mean difference in the target ",
              "population could not be computed (information matrix not ",
              "positive definite), so its SE_Delta and Impact_in_SE are NA.",
              call. = FALSE)
    }
    pimp <- function(p, mm) {
      pimp_at(.dimp_par_to_thr(p, prep, nm), mm, start = pj$start)$impact
    }
    nm_m <- length(mm_hat)
    Gpj <- matrix(0, 3L, np)
    for (p in seq_len(np)) {
      e <- h * (seq_len(np) == p)
      dm <- if (nm_m) h * Jm[, p] else numeric(0)
      Gpj[, p] <- (pimp(par_hat + e, mm_hat + dm) -
                     pimp(par_hat - e, mm_hat - dm)) / (2 * h)
    }
    v_pj <- vq(Gpj, V)
    if (nm_m) {
      Gm <- matrix(0, 3L, nm_m)
      for (k in seq_len(nm_m)) {
        e <- h * (seq_len(nm_m) == k)
        Gm[, k] <- (pimp(par_hat, mm_hat + e) -
                      pimp(par_hat, mm_hat - e)) / (2 * h)
      }
      v_pj <- v_pj + vq(Gm, Vm)
    }
    se_pj <- sqrt(pmax(v_pj, 0))
    names(se_pj) <- names(pj$impact)
    projection <- list(impact = pj$impact, se_target = pj$se_target,
                       se = se_pj)
  }

  if (length(not_conv)) {
    warning("Some fits did not converge (", paste(not_conv, collapse = ", "),
            "). Results may be unreliable.", call. = FALSE)
  }

  list(items = items, d_hat = d_hat, se_d = se_d,
       keep = keep$group, split = spc$group, impact = impact,
       se_impact = se_impact, item_rows = item_rows,
       local = lb, se_local = se_lb, where = where, theta_cut = theta_cut,
       curve = data.frame(Theta = grid, b = bc$b, SE = se_curve,
                          SEM = bc$sem),
       rates = rates, projection = projection, target = target,
       lat_mu = lat_mu, lat_sd = lat_sd, range = rng,
       theta_to_pooled = -link, R = R)
}

# =====================================================================
# Tables
# =====================================================================

.dimp_est_labels <- c(latent = "Latent mean", wle = "WLE mean",
                      sum = "Sum score")
.dimp_units <- c(latent = "logits", wle = "logits", sum = "raw points")

#' Build the output tables from `.dimp_estimate()`
#' @keywords internal
#' @noRd
.dimp_tables <- function(est, z, item_names, reference, focal_lab, cut,
                         cut_scale, estimators = c("sum", "wle", "latent"),
                         cmp_ref = NULL, cmp_foc = NULL) {
  e3 <- estimators
  ci <- function(x, se) list(lower = x - z * se, upper = x + z * se)

  ci_i <- ci(est$impact[e3], est$se_impact[e3])
  impact <- data.frame(
    Estimator = unname(.dimp_est_labels[e3]),
    Units = unname(.dimp_units[e3]),
    Delta_keep = unname(est$keep[e3, "delta"]),
    Delta_split = unname(est$split[e3, "delta"]),
    SE_Delta = unname(est$split[e3, "se"]),
    Impact = unname(est$impact[e3]),
    SE = unname(est$se_impact[e3]),
    lower = unname(ci_i$lower),
    upper = unname(ci_i$upper),
    Pct_of_Delta = unname(100 * est$impact[e3] / abs(est$split[e3, "delta"])),
    SMD = unname(est$impact[e3] / est$split[e3, "sd_pooled"]),
    Impact_in_SE = unname(est$impact[e3] / est$split[e3, "se"]),
    stringsAsFactors = FALSE
  )

  ci_d <- ci(est$d_hat, est$se_d)
  dif <- data.frame(Item = item_names[est$items], DIF = unname(est$d_hat),
                    SE = unname(est$se_d), lower = unname(ci_d$lower),
                    upper = unname(ci_d$upper), stringsAsFactors = FALSE)

  items_tab <- NULL
  if (!is.null(est$item_rows)) {
    items_tab <- do.call(rbind, lapply(seq_along(est$item_rows), function(q) {
      x <- est$item_rows[[q]]
      cq <- ci(x$impact[e3], x$se[e3])
      data.frame(Item = item_names[est$items[q]],
                 Estimator = unname(.dimp_est_labels[e3]),
                 Units = unname(.dimp_units[e3]),
                 Impact = unname(x$impact[e3]), SE = unname(x$se[e3]),
                 lower = unname(cq$lower), upper = unname(cq$upper),
                 stringsAsFactors = FALSE)
    }))
  }

  lq <- c(b_max = "b where absolute b is largest (logits)",
          b_sem_max = "b / SEM where its absolute value is largest",
          b_cut = "b at the cut (logits)",
          b_sem_cut = "b / SEM at the cut")
  th <- c(b_max = est$where[["theta_b"]],
          b_sem_max = est$where[["theta_b_sem"]],
          b_cut = if (is.null(est$theta_cut)) NA_real_ else est$theta_cut,
          b_sem_cut = if (is.null(est$theta_cut)) NA_real_ else est$theta_cut)
  keep_q <- intersect(names(lq), names(est$local))
  ci_l <- ci(est$local[keep_q], est$se_local[keep_q])
  local <- data.frame(Quantity = unname(lq[keep_q]),
                      Estimate = unname(est$local[keep_q]),
                      SE = unname(est$se_local[keep_q]),
                      lower = unname(ci_l$lower), upper = unname(ci_l$upper),
                      Theta = unname(th[keep_q]), stringsAsFactors = FALSE)

  rates <- NULL
  rule <- NULL
  if (!is.null(est$rates)) {
    grp_lab <- c(ref = reference, focal = focal_lab)
    cmp_lab <- c(ref = cmp_ref, focal = cmp_foc)
    st_lab <- c(keep = "keep", split = "split", diff = "keep - split")
    rate_lab <- c(prev = "at or above", fn = "false negative",
                  fp = "false positive")
    # Element of est$rates, population, grouping variable, group labels.
    parts <- list(list("sample", "sample", "dif_var", grp_lab),
                  list("target", "target", "dif_var", grp_lab),
                  list("sample_cmp", "sample", "compare_var", cmp_lab),
                  list("target_cmp", "target", "compare_var", cmp_lab))
    parts <- Filter(function(pp) !is.null(est$rates[[pp[[1L]]]]), parts)
    rates <- do.call(rbind, lapply(parts, function(pp) {
      x <- est$rates[[pp[[1L]]]]
      key <- do.call(rbind, strsplit(names(x$est), ".", fixed = TRUE))
      cr <- ci(x$est, x$se)
      data.frame(Population = pp[[2L]], By = pp[[3L]],
                 Group = unname(pp[[4L]][key[, 2L]]),
                 .side = match(key[, 2L], c("ref", "focal")),
                 Strategy = unname(st_lab[key[, 1L]]),
                 Rate = unname(rate_lab[key[, 3L]]),
                 Estimate = unname(x$est), SE = unname(x$se),
                 lower = unname(cr$lower), upper = unname(cr$upper),
                 stringsAsFactors = FALSE)
    }))
    o <- order(match(rates$Population, c("sample", "target")),
               match(rates$By, c("dif_var", "compare_var")),
               # Reference first within each grouping variable; matching the
               # labels would fail when the two variables share labels.
               rates$.side,
               match(rates$Strategy, st_lab),
               match(rates$Rate, rate_lab))
    rates <- rates[o, names(rates) != ".side", drop = FALSE]
    rownames(rates) <- NULL
    key <- do.call(rbind, strsplit(names(est$rates$rule), ".", fixed = TRUE))
    rule <- data.frame(Group = unname(grp_lab[key[, 2L]]),
                       Strategy = key[, 1L],
                       Lowest_raw_score = unname(est$rates$rule),
                       stringsAsFactors = FALSE)
    if (cut_scale == "theta") {
      tabs <- list(keep.ref = est$rates$wle$keep,
                   keep.focal = est$rates$wle$keep,
                   split.ref = est$rates$wle$ref,
                   split.focal = est$rates$wle$focal)
      rule$WLE <- vapply(seq_len(nrow(rule)), function(i) {
        s <- est$rates$rule[[i]]
        tb <- tabs[[names(est$rates$rule)[i]]]
        if (s + 1L <= length(tb)) tb[s + 1L] else NA_real_
      }, numeric(1L))
    }
  }

  projection <- NULL
  if (!is.null(est$projection)) {
    pj <- est$projection
    cp <- ci(pj$impact[e3], pj$se[e3])
    projection <- data.frame(
      Estimator = unname(.dimp_est_labels[e3]),
      Units = unname(.dimp_units[e3]),
      Impact = unname(pj$impact[e3]), SE = unname(pj$se[e3]),
      lower = unname(cp$lower), upper = unname(cp$upper),
      SE_Delta = unname(pj$se_target[e3]),
      Impact_in_SE = unname(pj$impact[e3] / pj$se_target[e3]),
      stringsAsFactors = FALSE
    )
  }

  curve <- est$curve
  curve$lower <- curve$b - z * curve$SE
  curve$upper <- curve$b + z * curve$SE
  curve <- curve[c("Theta", "b", "SE", "lower", "upper", "SEM")]

  list(impact = impact, dif = dif, items = items_tab, local = local,
       rates = rates, rule = rule, projection = projection, curve = curve)
}

# =====================================================================
# Rendering
# =====================================================================

#' Caption clause for the sample
#' @keywords internal
#' @noRd
.dimp_n_clause <- function(settings, n_total) {
  .n_caption(
    settings$N, n_total,
    c(if (settings$N_incomplete > 0L) "complete cases",
      paste0(settings$Reference, ": ", settings[[paste0("n_", settings$Reference)]],
             ", ", settings$Focal, ": ",
             settings[[paste0("n_", settings$Focal)]],
             if (!is.na(settings$Compare_reference)) {
               paste0("; ", settings$Compare_reference, ": ",
                      settings[[paste0("n_compare_", settings$Compare_reference)]],
                      ", ", settings$Compare_focal, ": ",
                      settings[[paste0("n_compare_", settings$Compare_focal)]])
             }))
  )
}

#' Render one RMdifImpact table as a kable
#' @keywords internal
#' @noRd
render_dif_impact_kable <- function(df, table, settings, conf, cut, cut_scale,
                                    n_total) {
  display <- .round_display(df, list(
    Delta_keep = 3L, Delta_split = 3L, SE_Delta = 3L, Impact = 3L, SE = 3L,
    lower = 3L, upper = 3L, Pct_of_Delta = 1L, SMD = 3L, Impact_in_SE = 2L,
    DIF = 3L, Estimate = 3L, Theta = 2L
  ))
  pct <- paste0(round(conf * 100), "%")
  f2 <- function(x) formatC(x, format = "f", digits = 2)
  dif_comp <- paste0("'", settings$Focal, "' minus '", settings$Reference,
                     "'")
  has_cmp <- !is.na(settings$Compare_reference)
  comp <- if (has_cmp) {
    paste0("'", settings$Compare_focal, "' minus '",
           settings$Compare_reference, "', the groups of compare_var")
  } else {
    dif_comp
  }
  f2s <- function(x) sub("^0\\.", ".", formatC(x, format = "f", digits = 2))
  cmp_clause <- if (has_cmp) {
    paste0("DIF is between '", settings$Focal, "' and '", settings$Reference,
           "' (dif_var), and the share of '", settings$Focal, "' is ",
           f2s(settings$Share_focal_in_compare_ref), " in '",
           settings$Compare_reference, "' and ",
           f2s(settings$Share_focal_in_compare_focal), " in '",
           settings$Compare_focal, "'. ")
  } else {
    ""
  }
  n_clause <- .dimp_n_clause(settings, n_total)
  items_clause <- paste0("Split: ", settings$Items_split, " (",
                         settings$Common_items, " common items). ")
  cut_text <- if (!is.null(cut)) {
    if (cut_scale == "theta") paste0("theta = ", cut) else
      paste0("a raw score of ", cut)
  }
  caption <- switch(
    table,
    impact = paste0(
      "Impact of keeping the DIF items on the group difference (", comp,
      "). Impact = Delta_keep - Delta_split, ", pct, " CI from per-person ",
      "influence values (Intervals in ?RMdifImpact). Pct_of_Delta: impact as ",
      "a percentage of |Delta_split|. SMD: ",
      "impact / SD (square root of the average of the two group ",
      "variances). Impact_in_SE: impact / SE of ",
      "Delta_split in these data. No threshold is implied. ", cmp_clause,
      if (has_cmp) paste0(
        "The impact grows with the difference between these shares. With ",
        "equal shares it nearly cancels, but persons in the two DIF groups ",
        "are still shifted relative to each other (table = \"local\"). "),
      items_clause, n_clause, "."
    ),
    dif = paste0(
      "Estimated DIF (uniform focal shift in logits, ", dif_comp, "), with ", pct,
      " CI. Positive: the item is harder for '", settings$Focal, "'. ",
      items_clause, n_clause, "."
    ),
    items = paste0(
      "Impact of each item: change in the group difference (", comp,
      ") when this item is kept and the other DIF items stay split, ", pct,
      " CI. ", cmp_clause, items_clause, n_clause, "."
    ),
    local = paste0(
      "Local bias b(theta): the shift of a focal person relative to a ",
      "reference person with the same latent value, when both are scored ",
      "with the reference parameters. Signed values where the absolute ",
      "value is largest over the central 95% ",
      "of the latent distribution (theta ", f2(settings$Range_lo),
      " to ", f2(settings$Range_hi), "), ", pct, " CI. SEM: the ",
      "reference group's standard error of measurement.",
      if (!is.null(cut)) paste0(" Cut at ", cut_text, "."), " ",
      items_clause, n_clause, "."
    ),
    rates = paste0(
      "Classification at ", cut_text, ", as shares of each group, for the ",
      "rule these data give (lowest raw score classified at or above the ",
      "cut, per group and strategy, in the list output). ", pct, " CI by ",
      "the delta method.",
      if (has_cmp) paste0(
        " By: the groups of dif_var, or of compare_var (each a mixture of ",
        "the DIF groups, classified by their DIF group's rule)."),
      if (any(df$Population == "target")) {
        paste0(" Target: n = ", settings$Target_n_ref, " + ",
               settings$Target_n_focal,
               if (has_cmp) paste0(" (", settings$Compare_reference, " + ",
                                   settings$Compare_focal, ", share of '",
                                   settings$Focal, "' ",
                                   f2s(settings$Target_share_ref), " and ",
                                   f2s(settings$Target_share_focal), ")"),
               ".")
      }, " ", items_clause, n_clause, "."
    ),
    projection = paste0(
      "Projected impact on the group difference (", comp, ") in a target ",
      "population of n = ", settings$Target_n_ref,
      if (has_cmp) {
        paste0(" ('", settings$Compare_reference, "', share of '",
               settings$Focal, "' ", f2s(settings$Target_share_ref), ") and ",
               settings$Target_n_focal, " ('", settings$Compare_focal,
               "', share ", f2s(settings$Target_share_focal), "), with the ",
               "latent distributions estimated per group combination")
      } else {
        paste0(" ('", settings$Reference, "', latent mean ",
               f2(settings$Target_mean_ref), ", SD ",
               f2(settings$Target_sd_ref), ") and ", settings$Target_n_focal,
               " ('", settings$Focal, "', latent mean ",
               f2(settings$Target_mean_focal), ", SD ",
               f2(settings$Target_sd_focal), ")")
      },
      ". SE_Delta: SE of the ",
      "group difference at that size. ", pct, " CI from the present data. ",
      items_clause, n_clause, "."
    )
  )
  align <- ifelse(vapply(display, is.numeric, logical(1L)), "r", "l")
  knitr::kable(display, format = "pipe", row.names = FALSE, caption = caption,
               align = align)
}

#' Local bias curve
#' @keywords internal
#' @noRd
render_dif_impact_ggplot <- function(curve, est, settings, conf, n_total) {
  sem <- rbind(
    data.frame(Theta = curve$Theta, y = curve$SEM),
    data.frame(Theta = curve$Theta, y = -curve$SEM)
  )
  sem$side <- rep(c("upper", "lower"), each = nrow(curve))
  imax <- which.min(abs(curve$Theta - est$where[["theta_b"]]))
  caption <- er2_caption(paste0(
    "b(theta): the shift of a '", settings$Focal, "' person relative to a '",
    settings$Reference, "' person with the same latent value, when both are ",
    "scored with the reference parameters. Band: ", round(conf * 100),
    "% pointwise CI (delta method). Dashed lines: plus and minus the ",
    "reference group's SEM. Range: central 95% of the latent distribution. ",
    "Split: ", settings$Items_split, ". ",
    .dimp_n_clause(settings, n_total), "."
  ))
  p <- ggplot2::ggplot(curve, ggplot2::aes(x = .data$Theta)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
    ggplot2::geom_line(data = sem,
                       ggplot2::aes(y = .data$y, group = .data$side),
                       linetype = "dashed", colour = "grey45") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lower, ymax = .data$upper),
                         fill = "#0072B2", alpha = 0.2) +
    ggplot2::geom_line(ggplot2::aes(y = .data$b), colour = "#0072B2",
                       linewidth = 0.8) +
    ggplot2::geom_point(data = curve[imax, , drop = FALSE],
                        ggplot2::aes(y = .data$b), colour = "#0072B2",
                        size = 2.4)
  if (!is.null(est$theta_cut) && is.finite(est$theta_cut)) {
    p <- p + ggplot2::geom_vline(xintercept = est$theta_cut,
                                 linetype = "dotted", colour = "grey20")
  }
  p +
    ggplot2::labs(
      title = "Local bias from keeping the DIF items",
      x = "Latent value (logits)", y = "b (logits)", caption = caption
    ) +
    # The bias is often a small fraction of the SEM band, so finer breaks.
    ggplot2::scale_y_continuous(n.breaks = 10) +
    ggplot2::theme_bw() +
    er2_axis_margins() +
    er2_plot_caption()
}
