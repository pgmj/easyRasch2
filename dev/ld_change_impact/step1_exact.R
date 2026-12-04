## LD and the measurement of change, step 1: exact expected-score calculations
##
## Plan and findings: dev/ld_change_impact/PLAN.md.
##
## Question. If a 10-item scale has strongly dependent item pairs, how does
## that change the logit scale, the reported and the true reliability, and the
## treatment effect in a two-arm trial, compared with the same scale without
## local dependence and with a 5-item scale without local dependence?
##
## Method. Everything conditional on theta is exact: the distribution of the
## sum score given theta is built by convolving item and pair distributions on
## a fine theta grid, then integrated over a normal person distribution. The
## only simulation is one large data set per scenario (N_FIT respondents from
## the control population), used to fit the partial credit model by CML the way
## an analyst would, ignoring the dependence. The fitted thresholds give a WLE
## for each sum score, so theta-hat is a lookup on the sum score.
##
## Mechanisms, each acting on pairs (1,2), (3,4), ... :
##   none      local independence
##   response  item j drawn at theta + d * z, z = (2 x_i - m) / m
##             (same form as paper_writing/rasch_q3fwer/R/byscore_generator.R)
##   corner    first threshold of item j shifted by +d if x_i = 0, by -d if
##             x_i > 0, so the dependence sits in the 0 vs 1 step only
##   testlet   both items drawn at theta + u, u ~ N(mu_u, sigma_u)
## Strength: each mechanism is calibrated, separately for each pair, so that the residual correlation
## given TRUE theta, averaged over the population, equals RHO_TARGET. This is
## an exact quantity, comparable across mechanisms, and is not the observed Q3
## (which also carries the -1/(k-1) shift and estimation noise).
##
## Runs in about a minute on 1 core. Output: results/step1_exact.rds (+ dated
## copy) and results/step1_exact_tables.md.

suppressMessages(library(psychotools))
set.seed(20261130)

out_dir <- "R_packages/easyRasch2/dev/ld_change_impact/results"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

## ---- design ---------------------------------------------------------------
N_ITEMS    <- 10L
M          <- 3L                                   # categories 0..3
LOC        <- seq(-1.5, 1.5, length.out = N_ITEMS) # item locations
THR        <- lapply(LOC, function(l) l + c(-1, 0, 1))
PAIRS_ALL  <- list(c(1, 2), c(3, 4), c(5, 6), c(7, 8), c(9, 10))
RHO_TARGET <- c(.15, .30)
K_PAIRS    <- c(1L, 3L, 5L)
DELTA      <- 0.5                                  # true effect, logits (theta SD = 1)
N_FIT      <- 100000L

GRID <- seq(-7, 7.5, by = 0.01)                    # theta grid
dens <- function(mu) { w <- dnorm(GRID, mu, 1); w / sum(w) }
GH   <- local({                                    # Gauss-Hermite for the testlet
  n <- 41L; i <- seq_len(n - 1L); b <- sqrt(i / 2)
  e <- eigen(diag(0, n) + `[<-`(matrix(0, n, n), cbind(c(i, i + 1L), c(i + 1L, i)), c(b, b)),
             symmetric = TRUE)
  list(x = e$values * sqrt(2), w = e$vectors[1, ]^2)
})

## ---- PCM pieces --------------------------------------------------------------
pcm_p <- function(theta, thr) {
  m <- length(thr); cs <- cumsum(thr)
  num <- cbind(0, outer(theta, seq_len(m)) - matrix(cs, length(theta), m, byrow = TRUE))
  num <- exp(num - apply(num, 1L, max))
  num / rowSums(num)
}
rpcm <- function(theta, thr) {
  P <- pcm_p(theta, thr); cp <- t(apply(P, 1L, cumsum))
  rowSums(runif(length(theta)) > cp[, -ncol(cp), drop = FALSE])
}

## joint pmf of (x_i, x_j) on the grid: array G x 4 x 4
joint_pair <- function(theta, mech, par, ti, tj, mu_u = 0) {
  G <- length(theta); J <- array(0, c(G, M + 1L, M + 1L))
  if (mech == "testlet") {
    for (k in seq_along(GH$x)) {
      u  <- mu_u + par * GH$x[k]
      Pi <- pcm_p(theta + u, ti); Pj <- pcm_p(theta + u, tj)
      for (a in 0:M) J[, a + 1L, ] <- J[, a + 1L, ] + GH$w[k] * Pi[, a + 1L] * Pj
    }
    return(J)
  }
  Pi <- pcm_p(theta, ti)
  for (a in 0:M) {
    Pj <- switch(mech,
      none     = pcm_p(theta, tj),
      response = pcm_p(theta + par * (2 * a - M) / M, tj),
      corner   = pcm_p(theta, tj + c(if (a == 0) par else -par, rep(0, M - 1L))))
    J[, a + 1L, ] <- Pi[, a + 1L] * Pj
  }
  J
}
pair_sum <- function(J) {
  G <- dim(J)[1]; S <- matrix(0, G, 2L * M + 1L)
  for (a in 0:M) for (b in 0:M) S[, a + b + 1L] <- S[, a + b + 1L] + J[, a + 1L, b + 1L]
  S
}
conv <- function(A, B) {
  out <- matrix(0, nrow(A), ncol(A) + ncol(B) - 1L)
  for (b in seq_len(ncol(B))) {
    idx <- b:(b + ncol(A) - 1L)
    out[, idx] <- out[, idx] + A * B[, b]
  }
  out
}

## residual correlation given true theta, population-averaged
true_q3 <- function(mech, par, ti, tj) {
  J <- joint_pair(GRID, mech, par, ti, tj); w <- dens(0); v <- 0:M
  Ei  <- apply(J, 1L, function(x) sum(rowSums(x) * v))
  Ej  <- apply(J, 1L, function(x) sum(colSums(x) * v))
  Eii <- apply(J, 1L, function(x) sum(rowSums(x) * v^2))
  Ejj <- apply(J, 1L, function(x) sum(colSums(x) * v^2))
  Eij <- apply(J, 1L, function(x) sum(outer(v, v) * x))
  sum(w * (Eij - Ei * Ej)) / sqrt(sum(w * (Eii - Ei^2)) * sum(w * (Ejj - Ej^2)))
}
calibrate <- function(mech, rho, ti, tj) {
  hi <- if (mech == "testlet") 4 else 6
  f  <- function(p) true_q3(mech, p, ti, tj) - rho
  if (f(hi) < 0) return(NA_real_)
  uniroot(f, c(1e-6, hi), tol = 1e-6)$root
}

## sum-score distribution given theta, G x (max+1)
sum_dist <- function(items, pairs, mech, par, mu_u = 0) {
  S <- matrix(1, length(GRID), 1L)
  paired <- unlist(pairs)
  for (q in seq_along(pairs)) { p <- pairs[[q]]
    S <- conv(S, pair_sum(joint_pair(GRID, mech, par[q], THR[[p[1]]], THR[[p[2]]], mu_u))) }
  for (i in setdiff(items, paired)) S <- conv(S, pcm_p(GRID, THR[[i]]))
  S
}

## ---- simulate a fitting sample and fit the PCM -------------------------------
simulate <- function(items, pairs, mech, par, n = N_FIT) {
  th <- rnorm(n); X <- matrix(NA_integer_, n, N_ITEMS)
  for (q in seq_along(pairs)) {
    p <- pairs[[q]]; i <- p[1]; j <- p[2]; pr <- par[q]
    if (mech == "testlet") {
      u <- rnorm(n, 0, pr); X[, i] <- rpcm(th + u, THR[[i]]); X[, j] <- rpcm(th + u, THR[[j]])
    } else {
      X[, i] <- rpcm(th, THR[[i]])
      X[, j] <- switch(mech,
        none     = rpcm(th, THR[[j]]),
        response = rpcm(th + pr * (2 * X[, i] - M) / M, THR[[j]]),
        corner   = { x <- integer(n); z <- X[, i] == 0
                     x[z]  <- rpcm(th[z],  THR[[j]] + c(pr, 0, 0))
                     x[!z] <- rpcm(th[!z], THR[[j]] + c(-pr, 0, 0)); x })
    }
  }
  for (i in setdiff(items, unlist(pairs))) X[, i] <- rpcm(th, THR[[i]])
  X <- X[, items, drop = FALSE]; colnames(X) <- paste0("q", items); X
}
fit_thr <- function(X) {
  tp <- unclass(threshpar(pcmodel(X), type = "mode"))
  tp <- lapply(tp, as.numeric)
  ctr <- mean(unlist(tp)); lapply(tp, function(t) t - ctr)  # mean threshold 0
}
superize <- function(X, pairs, items) {
  paired <- unlist(pairs); cols <- list()
  for (p in pairs) cols[[paste0("s", p[1], p[2])]] <- X[, paste0("q", p[1])] + X[, paste0("q", p[2])]
  for (i in setdiff(items, paired)) cols[[paste0("q", i)]] <- X[, paste0("q", i)]
  do.call(cbind, cols)
}

## WLE and SE for each raw sum score under a fitted threshold list
wle_table <- function(thr_list) {
  smax <- sum(lengths(thr_list))
  mom <- function(th) {
    E <- I <- J3 <- 0
    for (t in thr_list) {
      P <- pcm_p(th, t)[1, ]; v <- seq_along(P) - 1
      mu <- sum(v * P); E <- E + mu
      I <- I + sum((v - mu)^2 * P); J3 <- J3 + sum((v - mu)^3 * P)
    }
    c(E = E, I = I, J = J3)
  }
  est <- vapply(0:smax, function(s) uniroot(function(th) { m <- mom(th); s - m[["E"]] + m[["J"]] / (2 * m[["I"]]) },
                                            c(-20, 20), tol = 1e-8)$root, numeric(1))
  se <- vapply(est, function(th) 1 / sqrt(mom(th)[["I"]]), numeric(1))
  list(est = est, se = se)
}

## ---- population summaries ----------------------------------------------------
pop_stats <- function(Sd, lut, mu_c = 0, Sd_t = Sd, mu_t = DELTA) {
  wc <- dens(mu_c); wt <- dens(mu_t)
  pc <- colSums(Sd * wc); pt <- colSums(Sd_t * wt)
  s  <- seq_along(pc) - 1; th <- lut$est
  mv <- function(p, x) { m <- sum(p * x); c(m, sum(p * x^2) - m^2) }
  Sc <- mv(pc, s);  St <- mv(pt, s)
  Tc <- mv(pc, th); Tt <- mv(pt, th)
  ## reliability in the control population
  Eth_g  <- as.vector(Sd %*% th)                       # E[theta-hat | theta]
  cov_tt <- sum(wc * GRID * Eth_g) - sum(wc * GRID) * Tc[1]
  var_t  <- sum(wc * GRID^2) - sum(wc * GRID)^2
  rel_true <- cov_tt^2 / (var_t * Tc[2])
  rel_nom  <- 1 - sum(pc * lut$se^2) / Tc[2]           # PSI-type, as software reports
  data.frame(
    d_sum    = (St[1] - Sc[1]) / sqrt((Sc[2] + St[2]) / 2),
    d_theta  = (Tt[1] - Tc[1]) / sqrt((Tc[2] + Tt[2]) / 2),
    diff_logit = Tt[1] - Tc[1],
    diff_sum   = St[1] - Sc[1],
    slope    = cov_tt / var_t,                         # logit stretch
    rel_true = rel_true, rel_nom = rel_nom)
}
local_effect <- function(Sd, lut, at = c(-2, -1, 0, 1, 2)) {
  Eth <- as.vector(Sd %*% lut$est)
  vapply(at, function(t0) approx(GRID, Eth, t0 + DELTA)$y - approx(GRID, Eth, t0)$y, numeric(1))
}

## ---- run -----------------------------------------------------------------------
t0 <- Sys.time()
mechs <- c("response", "corner", "testlet")
calib <- expand.grid(mech = mechs, rho = RHO_TARGET, stringsAsFactors = FALSE)
## calibrated separately for each pair, since the pairs differ in location
PAR <- lapply(seq_len(nrow(calib)), function(r)
  vapply(PAIRS_ALL, function(q) calibrate(calib$mech[r], calib$rho[r], THR[[q[1]]], THR[[q[2]]]), 1))
calib$par_by_pair <- vapply(PAR, function(v) paste(sprintf("%.3f", v), collapse = " "), "")
print(calib)

scen <- rbind(
  data.frame(mech = "none", rho = 0, k = 0L, items = "1-10", par = 0),
  data.frame(mech = "none", rho = 0, k = 0L, items = "odd 5", par = 0),
  do.call(rbind, lapply(seq_len(nrow(calib)), function(r)
    data.frame(mech = calib$mech[r], rho = calib$rho[r], k = K_PAIRS,
               items = "1-10", par = r))))
PARS <- c(list(rep(0, 5), rep(0, 5)), PAR)   # scen$par indexes this list (offset 2)
scen$par[scen$mech != "none"] <- scen$par[scen$mech != "none"] + 2
scen$par[scen$mech == "none"] <- 1:2
## drop a scenario if any pair it uses could not reach the target
scen <- scen[mapply(function(pi, k) !anyNA(PARS[[pi]][seq_len(max(k, 1))]), scen$par, scen$k), ]

res <- list(); loc <- list(); nuis <- list()
for (r in seq_len(nrow(scen))) {
  sc <- scen[r, ]; par <- PARS[[sc$par]]
  items <- if (sc$items == "odd 5") c(1, 3, 5, 7, 9) else 1:10
  pairs <- if (sc$k > 0) PAIRS_ALL[seq_len(sc$k)] else list()
  Sd  <- sum_dist(items, pairs, sc$mech, par)
  X   <- simulate(items, pairs, sc$mech, par)
  lut <- wle_table(fit_thr(X))
  st  <- pop_stats(Sd, lut)
  ## super-item scoring: same sum score, different theta-hat lookup
  if (length(pairs)) {
    lut_s <- wle_table(fit_thr(superize(X, pairs, items)))
    st_s  <- pop_stats(Sd, lut_s)
    st$d_theta_super <- st_s$d_theta; st$diff_logit_super <- st_s$diff_logit
    st$rel_nom_super <- st_s$rel_nom;  st$rel_true_super <- st_s$rel_true
  } else st[c("d_theta_super", "diff_logit_super", "rel_nom_super", "rel_true_super")] <- NA
  res[[r]] <- cbind(sc[setdiff(names(sc), "par")], st, row.names = NULL)
  loc[[r]] <- cbind(sc[setdiff(names(sc), "par")], t(setNames(local_effect(Sd, lut), paste0("at_", c(-2, -1, 0, 1, 2)))))
  ## testlet: the intervention also moves the nuisance factor of every pair
  if (sc$mech == "testlet") {
    for (mu_u in c(DELTA)) {
      Sd_t  <- sum_dist(items, pairs, "testlet", par, mu_u = mu_u)
      both  <- pop_stats(Sd, lut, Sd_t = Sd_t, mu_t = DELTA)
      only  <- pop_stats(Sd, lut, Sd_t = Sd_t, mu_t = 0)
      nuis[[length(nuis) + 1L]] <- cbind(sc[setdiff(names(sc), "par")], case = c("theta + nuisance", "nuisance only"),
                                         rbind(both, only)[, c("d_sum", "diff_logit")])
    }
  }
  message(sprintf("%-8s rho=%.2f k=%d %-5s  d_sum=%.3f d_theta=%.3f slope=%.3f rel_true=%.3f rel_nom=%.3f",
                  sc$mech, sc$rho, sc$k, sc$items, st$d_sum, st$d_theta, st$slope,
                  st$rel_true, st$rel_nom))
}
res  <- do.call(rbind, res)
loc  <- do.call(rbind, loc)
nuis <- do.call(rbind, nuis)
res$n_per_arm_80 <- ceiling(2 * (qnorm(.975) + qnorm(.8))^2 / res$d_sum^2)

out <- list(calibration = calib, results = res, local_effect = loc, nuisance = nuis,
            design = list(LOC = LOC, THR = THR, DELTA = DELTA, N_FIT = N_FIT,
                          RHO_TARGET = RHO_TARGET, seed = 20261130),
            session = sessionInfo(), date = Sys.Date())
saveRDS(out, file.path(out_dir, "step1_exact.rds"))
saveRDS(out, file.path(out_dir, sprintf("step1_exact_%s.rds", format(Sys.Date()))))

## markdown tables for the plan file
fmt <- function(df) {
  num <- vapply(df, is.numeric, logical(1))
  df[num] <- lapply(df[num], function(x) ifelse(is.na(x), "", formatC(x, format = "f", digits = 3)))
  c(paste("|", paste(names(df), collapse = " | "), "|"),
    paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|"),
    apply(df, 1L, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
writeLines(c("## Calibration", fmt(calib), "",
             "## Results", fmt(res[, c("mech", "rho", "k", "items", "d_sum", "d_theta", "diff_logit",
                                       "slope", "rel_true", "rel_nom", "rel_nom_super",
                                       "diff_logit_super", "n_per_arm_80")]), "",
             "## Local effect in logits, true effect 0.5", fmt(loc[, c("mech", "rho", "k", "items",
                                                                        grep("^at_", names(loc), value = TRUE))]), "",
             "## Testlet with the intervention on the nuisance", fmt(nuis)),
           file.path(out_dir, "step1_exact_tables.md"))
message("done in ", format(round(Sys.time() - t0, 1)))
