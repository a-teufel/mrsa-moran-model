## =============================================================================
##  Moran-process figures  —  N = 1000, 10% starting frequency
##
##  WHAT THIS SCRIPT IS
##  -------------------
##  A self-contained figure factory for a manuscript about MRSA (the resistant
##  "M" type) competing against a sensitive "S" type inside a host. The core
##  engine is a Moran process: a fixed-size population of N individuals where,
##  each time step, exactly one individual dies and exactly one is born, so the
##  total stays pinned at N. We track i = the number of M individuals.
##
##  Three model layers are used:
##    * TWO-TYPE  (M vs S)            -> sim_two() / det_two()       : most figs
##    * EXTINCTION (neutral decay)    -> sim_extinction()            : survival/KM
##    * THREE-TYPE (H, W, M strains)  -> sim_three() / det_three()   : niche figs
##  Each stochastic simulator has a matching deterministic "mean-field" version
##  so figures can overlay the average trajectory against the analytic drift.
##
##  Output PDF filenames match the \includegraphics names in the manuscript.
##  N is a single knob; all stochastic timescales scale with N, so time windows
##  are set in SWEEPS (1 sweep = N steps) and initial counts at fixed FREQUENCY.
##  That means you can re-tune the whole paper by changing N alone.
##
##  RUNTIME NOTE: at N = 1000 the survival figure (survival_curves_MRSA_by_mu)
##  and the ridgelines reuse 500 trajectories x 6 mu out to 200000 steps and are
##  the slow part (several minutes). For a quick draft, lower N or REPS.
##
##  ORDER MATTERS: the blocks are NOT independent. Several later figures read
##  variables stashed in the global environment by earlier blocks (see the
##  assign()/_global notes below). Run the script top-to-bottom; don't cherry-pick.
##
##  CLAUDE: While inital code was written by a human, claude was used to clean
##  up multiple different .R scripts, add comments, and condense craft a single
##  readable and reproducible document. This is that document. 
##
##
##  Packages:
##    install.packages(c("ggplot2","cowplot","ggridges","survival",
##                       "dplyr","tidyr","scales","viridisLite"))
## =============================================================================

# ggplot2  : plotting;            cowplot   : multi-panel layout + theme_minimal_grid
# ggridges : density ridgelines;  survival  : Kaplan-Meier (survfit/Surv)
# dplyr    : data wrangling;      tidyr     : pivot_longer / reshape
# scales   : axis label helpers;  viridisLite: colour-blind-safe palettes
library(ggplot2); library(cowplot); library(ggridges); library(survival)
library(dplyr);   library(tidyr);   library(scales);   library(viridisLite)

## ---- CONFIG -----------------------------------------------------------------
N         <- 1000           # population size (the one master knob)
SEED      <- 666            # fixed RNG seed for reproducibility...
set.seed(SEED)              # ...note: ALL blocks share one RNG stream, so the
# numbers are only reproducible if you run in order.

X0_DECAY  <- 0.10          # i0 = 100  (neutral / decay / single-pulse figures)
X0_RESCUE <- 0.05          # i0 = 50   (rare-pulse rescue figures: start lower so
#            the "rescue" effect of pulses is visible)

REPS      <- 500           # matches "500 trajectories" in the captions
REPS_THREE<- 300           # matches "300 simulations" in the captions
N_REC     <- 220           # how many time points to record per run (for speed:
# we don't store every step, just ~220 snapshots)

MU_SET    <- c(0, 0.001, 0.005, 0.01, 0.02, 0.05)   # immigration/turnover rates
# swept across figures; mu = 0 is the neutral baseline
OUTDIR    <- "figures_new_model"           # write next to the .tex; set to "figures" + \graphicspath if preferred
dir.create(OUTDIR, showWarnings = FALSE)   # make the output folder (quietly)
sweeps_to_steps <- function(sw) round(sw * N)   # convert "sweeps" -> raw steps

## ---- AESTHETICS (Okabe-Ito; legend right-CENTER; no plot titles) ------------
# Okabe-Ito is a colour-blind-safe palette. Named vectors map model categories
# to fixed colours so the same strain/scenario looks identical across figures.
strain_cols   <- c("Hyperhemolytic (H)" = "#E69F00",
                   "Wild-type (W)"       = "#0072B2",
                   "agr mutant (M)"      = "#009E73")
scenario_cols <- c("No pulses" = "#D55E00", "Rare pulses" = "#0072B2")
region_cols   <- c("MRSA cleared" = "#E0E0E0", "MRSA persists" = "#0072B2")

# A shared house theme so every figure has matching fonts, grid and legend
# placement (legend on the right, vertically centred, no titles on plots).
theme_wilke <- function(base_size = 13)
  theme_minimal_grid(font_size = base_size) +
  theme(legend.position = "right", legend.justification = "center",
        legend.title = element_text(size = base_size - 1),
        axis.title = element_text(size = base_size),
        panel.grid.major = element_line(colour = "grey92", linewidth = 0.4),
        strip.text = element_text(face = "bold"))
theme_set(theme_wilke())   # apply it globally

# Helper that writes BOTH a vector PDF (for the manuscript) and a 300-dpi PNG
# (for quick preview), using identical dimensions.
save_fig <- function(plot, name, w = 7, h = 4.4) {
  ggsave(file.path(OUTDIR, paste0(name, ".pdf")), plot, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(OUTDIR, paste0(name, ".png")), plot, width = w, height = h, dpi = 300, bg = "white")
  message("saved ", name)
}
# Turn a numeric mu into an ordered factor with clean labels for legends.
mu_factor <- function(x) factor(x, levels = MU_SET, labels = format(MU_SET, trim = TRUE))
# Greys for the inner/outer uncertainty bands used on several fan charts.
band_fill_scale <- scale_fill_manual(name = NULL,
                                     values = c("Central 90% of runs" = "grey80", "Central 50% of runs" = "grey55"))

# Pull just the legend grob out of a plot so it can be placed as its own panel
# in a multi-panel layout. NOTE: this digs into ggplot's internal grob names
# ("guide-box"), which have changed across ggplot2 versions — if a legend ever
# comes back blank, this helper is the first place to look.
extract_legend <- function(p) {
  g <- ggplotGrob(p + theme(legend.position = "right", legend.justification = "center"))
  idx <- which(grepl("guide-box", vapply(g$grobs, function(x) x$name, "")))
  for (i in idx) if (!inherits(g$grobs[[i]], "zeroGrob")) return(g$grobs[[i]])
  ggplot2::zeroGrob()
}

## ---- SIMULATION -------------------------------------------------------------
# Build a logical vector marking which time steps the antibiotic is "on".
# Each pulse is c(centre, width): we switch on for [centre - width/2, centre + width/2].
on_vector <- function(tmax, pulses = NULL) {
  on <- logical(tmax)
  if (!is.null(pulses)) for (p in pulses) {
    a <- max(1, round(p[1] - p[2] / 2)); b <- min(tmax, round(p[1] + p[2] / 2)); on[a:b] <- TRUE
  }
  on
}
# Choose ~n evenly spaced time points to record (always including 0 and tmax).
# Recording at a subset of steps keeps memory/CPU down on long runs.
rec_steps <- function(tmax, n = N_REC) sort(unique(c(0, round(seq(0, tmax, length.out = n)), tmax)))

## Two-type Moran with immigration. rho = resistant fraction of immigrants
## (rho = 0 recovers the absorbing model; i = 0 is then naturally absorbing).
##
## Per step the rule is: pick who DIES uniformly at random (so an M dies with
## prob x = i/N), then pick who is BORN — either an immigrant (prob mu) or a
## fitness-weighted clone of a current individual. i goes +1 if a non-M died and
## an M was born, -1 if an M died and a non-M was born, else unchanged.
## Fitness (fM/fS) can differ between antibiotic-OFF and antibiotic-ON windows.
sim_two <- function(i0, mu, reps, tmax, rho = 0,
                    fM_off = 1, fS_off = 1, fM_on = 1, fS_on = 1,
                    pulses = NULL, keep_paths = 0) {
  on  <- on_vector(tmax, pulses)                                   # antibiotic schedule
  rec <- rec_steps(tmax); is_rec <- rep(FALSE, tmax + 1); is_rec[rec + 1] <- TRUE   # which steps to log
  i   <- rep(i0, reps); recs <- list(); k <- 0                     # i = M-count for each of `reps` runs
  paths <- if (keep_paths > 0) matrix(NA_real_, tmax + 1, keep_paths) else NULL     # optional full paths
  if (keep_paths > 0) paths[1, ] <- i0
  for (t in 0:tmax) {
    if (is_rec[t + 1]) {                                           # snapshot: summarise the ensemble
      k <- k + 1; qs <- quantile(i, c(.05, .25, .5, .75, .95), names = FALSE)
      recs[[k]] <- c(t = t, mean = mean(i), q05 = qs[1], q25 = qs[2], q50 = qs[3],
                     q75 = qs[4], q95 = qs[5], present = mean(i > 0))   # present = frac of runs with M still alive
    }
    if (t == tmax) break                                          # no update after the final snapshot
    fM <- if (on[t + 1]) fM_on else fM_off                        # pick fitness for this step (on/off)
    fS <- if (on[t + 1]) fS_on else fS_off                        # on[t+1] governs the transition t -> t+1
    x <- i / N                                                    # current M frequency, per run
    die_M   <- runif(reps) < x                                    # the individual that dies is M w.p. x
    immig   <- runif(reps) < mu                                   # this birth is an immigrant w.p. mu
    immig_M <- immig & (runif(reps) < rho)                        # ...and that immigrant is M w.p. rho
    denom   <- fM * x + fS * (1 - x)                              # mean fitness (selection denominator)
    pM      <- ifelse(denom > 0, fM * x / denom, 0)               # P(clonal birth is M) under selection
    clonal_M<- (!immig) & (runif(reps) < pM)                      # non-immigrant birth that is M
    new_M   <- immig_M | clonal_M                                 # the newborn is M (either route)
    up <- (!die_M) & new_M; down <- (die_M) & (!new_M)            # i goes +1 / -1 / 0
    i  <- pmin(pmax(i + ifelse(up, 1L, ifelse(down, -1L, 0L)), 0L), N)   # apply, clamp to [0, N]
    if (keep_paths > 0) paths[t + 2, ] <- i[1:keep_paths]         # store first `keep_paths` full paths
  }
  list(traj = as.data.frame(do.call(rbind, recs)), paths = paths) # traj = summary table; paths = raw runs
}

# Stripped-down NEUTRAL model used only to measure time-to-extinction of M.
# No selection (pM = x), immigrants are always sensitive (no rho), so mu acts
# as a pure decay/turnover pressure that erodes M toward 0. i = 0 is absorbing.
sim_extinction <- function(i0, mu, reps, tmax) {
  i <- rep(i0, reps); ext <- rep(NA_real_, reps); done <- logical(reps)   # ext = extinction step (NA if survives)
  for (t in 1:tmax) {
    x <- i / N
    die_M <- runif(reps) < x; immig <- runif(reps) < mu          # death is M w.p. x; immigrant (=> S) w.p. mu
    clonal_M <- (!immig) & (runif(reps) < x)                     # neutral clonal birth is M w.p. x
    up <- (!die_M) & clonal_M; down <- die_M & (!clonal_M)       # +1 / -1 bookkeeping
    i  <- pmin(pmax(i + ifelse(up, 1L, ifelse(down, -1L, 0L)), 0L), N)
    just <- (i == 0) & (!done); ext[just] <- t; done[just] <- TRUE   # record first time each run hits 0
    if (all(done)) break                                         # everyone extinct -> stop early
  }
  ext   # vector of extinction times; NA means M survived to tmax (right-censored)
}

# Three-type Moran (H = hyperhemolytic, W = wild-type, M = agr mutant).
# Death is frequency-proportional, birth is fitness-proportional. Two extra
# moves: immigration (mu) injects a W, and mutation (um) converts a born-W into
# an M. Supports a fitness switch at switch_t (used for the niche-switch figure).
sim_three <- function(init, fit, fit2 = NULL, switch_t = NULL, mu = 0.01, um = 0.002, reps, tmax) {
  rec <- rec_steps(tmax); is_rec <- rep(FALSE, tmax + 1); is_rec[rec + 1] <- TRUE
  H <- rep(init[1], reps); W <- rep(init[2], reps); M <- rep(init[3], reps)   # counts; H+W+M = N
  f <- fit; out <- list(); k <- 0
  for (t in 0:tmax) {
    if (is_rec[t + 1]) {                                          # snapshot frequencies + IQR per strain
      k <- k + 1; qf <- function(v) quantile(v / N, c(.25, .75), names = FALSE)
      out[[k]] <- c(t = t, H = mean(H)/N, Hlo = qf(H)[1], Hhi = qf(H)[2],
                    W = mean(W)/N, Wlo = qf(W)[1], Whi = qf(W)[2],
                    M = mean(M)/N, Mlo = qf(M)[1], Mhi = qf(M)[2])
    }
    if (t == tmax) break
    if (!is.null(switch_t) && t + 1 == switch_t) f <- fit2        # swap fitness regime at the switch step
    fH <- f[1]; fW <- f[2]; fM <- f[3]
    xH <- H/N; xW <- W/N; xM <- M/N; r <- runif(reps)
    dH <- r < xH; dW <- (r >= xH) & (r < xH + xW); dM <- !(dH | dW)   # who dies (partition by frequency)
    immig <- runif(reps) < mu; fbar <- fH*xH + fW*xW + fM*xM      # mean fitness for the birth draw
    rr <- runif(reps) * fbar; pH <- fH*xH; pW <- fH*xH + fW*xW    # fitness-weighted birth selection
    bH <- (!immig) & (rr < pH); bW <- (!immig) & (rr >= pH) & (rr < pW); bM <- (!immig) & (rr >= pW)
    mut <- runif(reps) < um                                      # born-W mutates to M w.p. um
    nM <- bM | (bW & mut); nW <- immig | (bW & !mut); nH <- bH    # who is actually born (immig => W)
    H <- H - dH + nH; W <- W - dW + nW; M <- M - dM + nM          # apply one death + one birth
  }
  as.data.frame(do.call(rbind, out))
}

# Mean-field (deterministic) expected change in M frequency per step for the
# two-type model: selection term pulling toward the fitter type, minus a mu*x
# decay term from immigration. Divided by N because one step moves at most 1/N.
drift_x <- function(x, mu, fM, fS)
  (1 / N) * ((1 - mu) * x * (1 - x) * (fM - fS) / (fM * x + fS * (1 - x)) - mu * x)
# Iterate drift_x forward to get the deterministic x(t) curve. Honours the same
# antibiotic on/off schedule as sim_two so the two can be overlaid step-for-step.
det_two <- function(x0, mu, tmax, fM_off, fS_off, fM_on = NULL, fS_on = NULL, pulses = NULL) {
  on <- on_vector(tmax, pulses); x <- x0; xs <- numeric(tmax + 1); xs[1] <- x0
  for (t in 1:tmax) {
    fM <- if (!is.null(pulses) && on[t]) fM_on else fM_off
    fS <- if (!is.null(pulses) && on[t]) fS_on else fS_off
    x <- x + drift_x(x, mu, fM, fS); xs[t + 1] <- x
  }
  xs
}
# Mean-field version of the three-type model. xH and xM are advanced by their
# replicator updates (with mutation feeding W -> M), and xW is whatever is left
# over so the three frequencies always sum to 1.
det_three <- function(init, fit, fit2 = NULL, switch_t = NULL, mu = 0.01, um = 0.002, tmax) {
  xH <- init[1]/N; xW <- init[2]/N; xM <- init[3]/N; f <- fit
  out <- matrix(0, tmax + 1, 3); out[1, ] <- c(xH, xW, xM)
  for (t in 1:tmax) {
    if (!is.null(switch_t) && t == switch_t) f <- fit2
    fH <- f[1]; fW <- f[2]; fM <- f[3]; fbar <- fH*xH + fW*xW + fM*xM
    xH <- xH + ((1 - mu) * fH * xH / fbar - xH) / N
    xM <- xM + ((1 - mu) * (fM * xM + um * fW * xW) / fbar - xM) / N
    xW <- 1 - xH - xM; out[t + 1, ] <- c(xH, xW, xM)
  }
  out
}

## ============================================================================
##  MAIN FIGURES  (filenames match the manuscript)
## ============================================================================

## simulated_vs_analytic_MRSA_neutral : neutral mean (solid) vs analytic (dashed)
##   Sanity-check figure. For the pure decay model the expectation is exactly
##   E[i_t] = i0 * (1 - mu/N)^t. We confirm the simulated ensemble mean tracks it
##   across all mu (curves should sit on top of each other).
{
  i0 <- round(X0_DECAY * N); tmax <- sweeps_to_steps(50); rows <- list()
  for (mu in MU_SET) {
    tr <- sim_two(i0, mu, REPS, tmax)$traj                       # simulate; default fitness => neutral
    rows[[length(rows) + 1]] <- rbind(
      data.frame(t = tr$t, value = tr$mean,                 mu = mu, kind = "Simulation"),
      data.frame(t = tr$t, value = i0 * (1 - mu / N) ^ tr$t, mu = mu, kind = "Analytic"))   # closed form
  }
  d <- bind_rows(rows); d$mu <- mu_factor(d$mu)
  p <- ggplot(d, aes(t, value, colour = mu, linetype = kind, group = interaction(mu, kind))) +
    geom_line(linewidth = 0.7) +
    scale_colour_viridis_d(name = expression(mu), end = 0.95) +
    scale_linetype_manual(name = NULL, values = c(Simulation = "solid", Analytic = "22")) +   # "22" = dashed
    labs(x = "Time step", y = "MRSA count") +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2))
  save_fig(p, "simulated_vs_analytic_MRSA_neutral")
}

## survival_curves_MRSA_by_mu : Kaplan-Meier + 95% CI bands
##   How long does M persist before extinction, as a function of mu? Runs the
##   neutral extinction model, treats survival-to-tmax as right-censored, and
##   plots Kaplan-Meier curves with confidence ribbons.
##   SIDE EFFECT: stashes the raw event table as surv_df_global for the
##   ridgeline supplementary figure to reuse.
{
  i0 <- round(X0_DECAY * N); tmax <- sweeps_to_steps(200); el <- list()
  for (mu in MU_SET) {
    e <- sim_extinction(i0, mu, REPS, tmax)
    el[[as.character(mu)]] <- data.frame(time = ifelse(is.na(e), tmax, e),   # censor survivors at tmax
                                         event = as.integer(!is.na(e)), mu = mu)   # event=1 if it went extinct
  }
  surv_df <- bind_rows(el); assign("surv_df_global", surv_df, envir = .GlobalEnv)   # <- reused later
  fit <- survfit(Surv(time, event) ~ mu, data = surv_df, conf.int = 0.95)
  strata <- rep(names(fit$strata), fit$strata)
  km <- bind_rows(data.frame(time = 0, surv = 1, lo = 1, hi = 1, mu = MU_SET),     # add the (t=0, S=1) anchor
                  data.frame(time = fit$time, surv = fit$surv, lo = fit$lower, hi = fit$upper,
                             mu = as.numeric(sub("mu=", "", strata))))
  km$mu <- mu_factor(km$mu)
  p <- ggplot(km, aes(time, surv, colour = mu, fill = mu)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +          # 95% CI band
    geom_step(linewidth = 0.7) +                                                 # KM step curve
    scale_colour_viridis_d(name = expression(mu), end = 0.95) +
    scale_fill_viridis_d(name = expression(mu), end = 0.95) +
    scale_y_continuous(limits = c(0, 1), labels = label_number(accuracy = 0.01)) +
    labs(x = "Time step", y = "Probability MRSA still present")
  save_fig(p, "survival_curves_MRSA_by_mu")
}

## MRSA_phase_diagram_phi_vs_s_analytic
##   Analytic persist/clear boundary in the (phi, s) plane, where phi = fraction
##   of time on antibiotics and s = cost of resistance when off antibiotics.
##   lo = per-step loss rate of M off drugs; ln = per-step gain on drugs.
##   M persists when the time-weighted gain beats the loss:
##   phi*ln > (1-phi)*lo, i.e. above the curve phi = lo / (ln + lo).
{
  mu <- 0.01; a <- 0.15
  g <- expand.grid(phi = seq(0, .3, length = 240), s = seq(0, .125, length = 240))
  lo <- (1 - mu) * g$s + mu; ln <- (1 - mu) * a / (1 - a) - mu     # loss-off / gain-on rates
  g$region <- ifelse(g$phi * ln - (1 - g$phi) * lo > 0, "MRSA persists", "MRSA cleared")
  ss <- seq(0, .125, length = 400); los <- (1 - mu) * ss + mu      # boundary curve, finer resolution
  bd <- data.frame(s = ss, phi = los / (ln + los))
  p <- ggplot(g, aes(phi, s)) + geom_raster(aes(fill = region)) +  # filled regions
    geom_line(data = bd, aes(phi, s), colour = "black", linewidth = 0.7) +   # analytic boundary
    scale_fill_manual(name = NULL, values = region_cols) +
    coord_cartesian(xlim = c(0, .3), ylim = c(0, .125), expand = FALSE) +
    labs(x = "Fraction of time on antibiotics", y = "Cost of MRSA off antibiotics")
  save_fig(p, "MRSA_phase_diagram_phi_vs_s_analytic")
}

## MRSA_prob_present_at_tmax_with_vs_without_pulses
##   Does rare antibiotic dosing "rescue" a declining M population? Compares the
##   probability M is still present at tmax with no pulses vs three brief pulses.
##   Off drugs M is unfit (fM_off < fS_off); during a pulse M wins (fM_on > fS_on).
##   SIDE EFFECT: stores np_global / rp_global / pulses_global for the next two figs.
{
  i0 <- round(X0_RESCUE * N); tmax <- sweeps_to_steps(100); L <- sweeps_to_steps(4)   # L = pulse width
  pulses <- list(c(sweeps_to_steps(20), L), c(sweeps_to_steps(50), L), c(sweeps_to_steps(80), L))
  np <- sim_two(i0, 0.01, REPS, tmax, fM_off = 0.95, fS_off = 1.0)   # no pulses: M just decays
  rp <- sim_two(i0, 0.01, REPS, tmax, fM_off = 0.95, fS_off = 1.0,
                fM_on = 1.0, fS_on = 0.85, pulses = pulses)          # rare pulses: M gets rescue windows
  assign("np_global", np, envir = .GlobalEnv); assign("rp_global", rp, envir = .GlobalEnv)
  assign("pulses_global", pulses, envir = .GlobalEnv)
  pp <- c(tail(np$traj$present, 1), tail(rp$traj$present, 1)); se <- sqrt(pp * (1 - pp) / REPS)   # Wald SE
  bar <- data.frame(scenario = factor(c("No pulses", "Rare pulses"),
                                      levels = c("No pulses", "Rare pulses")),
                    p = pp, lo = pmax(0, pp - 1.96 * se), hi = pmin(1, pp + 1.96 * se))   # clamped 95% CI
  p <- ggplot(bar, aes(scenario, p, fill = scenario)) +
    geom_col(width = 0.6) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.15) +
    scale_fill_manual(values = scenario_cols, guide = "none") +
    scale_y_continuous(limits = c(0, 1), labels = label_number(accuracy = 0.01)) +
    labs(x = NULL, y = expression("P(MRSA present at " * t[max] * ")"))
  save_fig(p, "MRSA_prob_present_at_tmax_with_vs_without_pulses", w = 5, h = 4.4)
}

## MRSA_mean_frequency_over_time_with_vs_without_pulses : fans + deterministic
##   Same two scenarios over time: 5-95% and 25-75% quantile fans, the simulated
##   mean (solid), and the deterministic mean-field curve (dashed). Reuses the
##   trajectories computed in the previous block via the *_global variables.
{
  i0 <- round(X0_RESCUE * N); tmax <- sweeps_to_steps(100)
  d_np <- det_two(i0 / N, 0.01, tmax, fM_off = 0.95, fS_off = 1.0)
  d_rp <- det_two(i0 / N, 0.01, tmax, fM_off = 0.95, fS_off = 1.0,
                  fM_on = 1.0, fS_on = 0.85, pulses = pulses_global)
  mk <- function(sim, det, lab) { d <- sim$traj                       # rescale counts -> frequencies
  transform(d, scenario = lab, q05 = q05/N, q25 = q25/N, q75 = q75/N, q95 = q95/N,
            mean = mean/N, det = det[d$t + 1]) }
  d5 <- rbind(mk(np_global, d_np, "No pulses"), mk(rp_global, d_rp, "Rare pulses"))
  d5$scenario <- factor(d5$scenario, levels = c("No pulses", "Rare pulses"))
  p <- ggplot(d5, aes(t, group = scenario)) +
    geom_ribbon(aes(ymin = q05, ymax = q95, fill = scenario), alpha = 0.16) +    # outer 90% fan
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = scenario), alpha = 0.30) +    # inner 50% fan
    geom_line(aes(y = mean, colour = scenario, linetype = "Simulation"), linewidth = 0.7) +
    geom_line(aes(y = det,  colour = scenario, linetype = "Deterministic"), linewidth = 0.6) +
    scale_colour_manual(name = "Scenario", values = scenario_cols) +
    scale_fill_manual(name = "Scenario", values = scenario_cols) +
    scale_linetype_manual(name = NULL, values = c(Simulation = "solid", Deterministic = "22")) +
    labs(x = "Time step", y = "MRSA frequency")
  save_fig(p, "MRSA_mean_frequency_over_time_with_vs_without_pulses", w = 7.4)
}

## MRSA_example_trajectories_with_vs_without_pulses : A) B) panels
##   Shows a handful of individual realizations (not averages) for each scenario,
##   to convey how noisy single hosts are. Re-runs with keep_paths so full paths
##   are retained, then plots the first 6.
{
  i0 <- round(X0_RESCUE * N); tmax <- sweeps_to_steps(100)
  npK <- sim_two(i0, 0.01, 40, tmax, fM_off = 0.95, fS_off = 1.0, keep_paths = 40)
  rpK <- sim_two(i0, 0.01, 40, tmax, fM_off = 0.95, fS_off = 1.0,
                 fM_on = 1.0, fS_on = 0.85, pulses = pulses_global, keep_paths = 40)
  to_long <- function(P, kmax = 6) do.call(rbind, lapply(seq_len(min(kmax, ncol(P))), function(j)
    data.frame(t = 0:(nrow(P) - 1), freq = P[, j] / N, run = j)))   # tidy first kmax paths
  mk_panel <- function(P, col) ggplot(to_long(P), aes(t, freq, group = run)) +
    geom_line(linewidth = 0.4, alpha = 0.7, colour = col) +
    scale_y_continuous(limits = c(0, 1)) + labs(x = "Time step", y = "MRSA frequency")
  p <- plot_grid(mk_panel(npK$paths, scenario_cols[["No pulses"]]),
                 mk_panel(rpK$paths, scenario_cols[["Rare pulses"]]),
                 labels = c("A)", "B)"), nrow = 1, label_size = 14)
  save_fig(p, "MRSA_example_trajectories_with_vs_without_pulses", w = 8.5)
}

## fig1_niche_comparison : A) B) panels, simulated mean + IQR band + deterministic
##   Three-strain dynamics under two ecological niches. Panel A "abscess":
##   fitness c(.88, 1, 1.12) favours M. Panel B "systemic": c(1.12, 1, .85)
##   favours H. Each panel overlays simulated mean + IQR band vs mean-field.
{
  init <- round(c(.35, .40, .25) * N); tmax <- sweeps_to_steps(80)   # starting H/W/M split
  reshape_three <- function(sim, det) {                              # join sim mean, IQR band, det curve
    dd <- data.frame(t = sim$t, `Hyperhemolytic (H)` = det[sim$t + 1, 1],
                     `Wild-type (W)` = det[sim$t + 1, 2], `agr mutant (M)` = det[sim$t + 1, 3],
                     check.names = FALSE)
    mm <- data.frame(t = sim$t, `Hyperhemolytic (H)` = sim$H, `Wild-type (W)` = sim$W,
                     `agr mutant (M)` = sim$M, check.names = FALSE)
    bd <- data.frame(t = rep(sim$t, 3), Strain = rep(names(strain_cols), each = nrow(sim)),
                     lo = c(sim$Hlo, sim$Wlo, sim$Mlo), hi = c(sim$Hhi, sim$Whi, sim$Mhi))
    o <- left_join(left_join(pivot_longer(mm, -t, names_to = "Strain", values_to = "freq"),
                             bd, by = c("t", "Strain")),
                   pivot_longer(dd, -t, names_to = "Strain", values_to = "det"),
                   by = c("t", "Strain"))
    o$Strain <- factor(o$Strain, levels = names(strain_cols)); o
  }
  mk_niche <- function(dd) ggplot(dd, aes(t, colour = Strain, fill = Strain)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +          # IQR band
    geom_line(aes(y = freq, linetype = "Simulation"), linewidth = 0.7) +
    geom_line(aes(y = det,  linetype = "Mean-field"), linewidth = 0.6) +
    scale_colour_manual(values = strain_cols) +
    scale_fill_manual(values = strain_cols, guide = "none") +
    scale_linetype_manual(name = NULL, values = c(Simulation = "solid", `Mean-field` = "22")) +
    scale_y_continuous(labels = label_percent(accuracy = 1)) +
    labs(x = "Time step", y = "Mean strain frequency")
  d_abs <- reshape_three(sim_three(init, c(.88, 1, 1.12), reps = REPS_THREE, tmax = tmax),
                         det_three(init, c(.88, 1, 1.12), tmax = tmax))           # abscess niche
  d_sys <- reshape_three(sim_three(init, c(1.12, 1, .85), reps = REPS_THREE, tmax = tmax),
                         det_three(init, c(1.12, 1, .85), tmax = tmax))           # systemic niche
  pa <- mk_niche(d_abs); ps <- mk_niche(d_sys); leg <- extract_legend(pa)         # shared legend
  grid <- plot_grid(pa + theme(legend.position = "none"),
                    ps + theme(legend.position = "none"),
                    labels = c("A)", "B)"), nrow = 1, label_size = 14)
  p <- plot_grid(grid, leg, nrow = 1, rel_widths = c(1, 0.22))                    # panels + legend column
  save_fig(p, "fig1_niche_comparison", w = 9, h = 4.4)
}

## fig2_niche_switch : simulated mean + deterministic, shaded phases
##   One run where the niche flips at sw (abscess -> systemic): fitness switches
##   from c(.88,1,1.12) to c(1.12,1,.85). Background shading marks the two phases.
{
  init <- round(c(.35, .40, .25) * N); tmax <- sweeps_to_steps(80); sw <- sweeps_to_steps(20)   # switch time
  s8 <- sim_three(init, c(.88, 1, 1.12), fit2 = c(1.12, 1, .85), switch_t = sw,
                  reps = REPS_THREE, tmax = tmax)                                 # stochastic
  d8 <- det_three(init, c(.88, 1, 1.12), fit2 = c(1.12, 1, .85), switch_t = sw, tmax = tmax)   # mean-field
  mL <- s8 %>% transmute(t, `Hyperhemolytic (H)` = H, `Wild-type (W)` = W, `agr mutant (M)` = M) %>%
    pivot_longer(-t, names_to = "Strain", values_to = "freq")
  dL <- data.frame(t = 0:tmax, `Hyperhemolytic (H)` = d8[, 1], `Wild-type (W)` = d8[, 2],
                   `agr mutant (M)` = d8[, 3], check.names = FALSE) %>%
    pivot_longer(-t, names_to = "Strain", values_to = "det")
  dd <- left_join(mL, dL, by = c("t", "Strain")); dd$Strain <- factor(dd$Strain, levels = names(strain_cols))
  shade <- data.frame(xmin = c(0, sw), xmax = c(sw, tmax),                        # the two phase rectangles
                      phase = c("Abscess phase", "Systemic dissemination"))
  p <- ggplot() +
    geom_rect(data = shade, aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = phase), alpha = .12) +
    geom_vline(xintercept = sw, linetype = "22", colour = "grey40") +            # marks the switch
    geom_line(data = dd, aes(t, freq, colour = Strain, linetype = "Simulation"), linewidth = 0.7) +
    geom_line(data = dd, aes(t, det,  colour = Strain, linetype = "Mean-field"), linewidth = 0.6) +
    scale_colour_manual(values = strain_cols) +
    scale_fill_manual(name = NULL, values = c("Abscess phase" = "#56B4E9",
                                              "Systemic dissemination" = "#E69F00")) +
    scale_linetype_manual(name = NULL, values = c(Simulation = "solid", `Mean-field` = "22")) +
    scale_y_continuous(labels = label_percent(accuracy = 1)) +
    labs(x = "Time step", y = "Mean strain frequency")
  save_fig(p, "fig2_niche_switch", w = 8.5, h = 4.6)
}

## MRSA_resistant_immigration_equilibrium : NEW figure for the new section
##   When a fraction rho of immigrants are themselves resistant, M no longer
##   decays to zero — it relaxes to a non-zero plateau at i* = N*rho. The closed
##   form E[i_t] = N*rho + (i0 - N*rho)*(1 - mu/N)^t is overlaid (dashed) on the
##   simulated mean (solid), with the predicted plateau N*rho as a dotted line.
{
  i0 <- round(X0_DECAY * N); mu <- 0.05; tmax <- sweeps_to_steps(100)
  rhos <- c(0, 0.01, 0.03, 0.05); rows <- list()
  for (rho in rhos) {
    tr <- sim_two(i0, mu, REPS, tmax, rho = rho)$traj
    rows[[length(rows) + 1]] <- rbind(
      data.frame(t = tr$t, value = tr$mean, rho = rho, kind = "Simulation"),
      data.frame(t = tr$t, value = N * rho + (i0 - N * rho) * (1 - mu / N) ^ tr$t,   # analytic w/ plateau
                 rho = rho, kind = "Analytic"))
  }
  d <- bind_rows(rows); d$rho <- factor(d$rho, levels = rhos, labels = format(rhos, trim = TRUE))
  plat <- data.frame(rho = factor(rhos, levels = rhos, labels = format(rhos, trim = TRUE)), y = N * rhos)
  p <- ggplot(d, aes(t, value, colour = rho)) +
    geom_hline(data = plat, aes(yintercept = y, colour = rho), linetype = "dotted", linewidth = 0.4) +
    geom_line(aes(linetype = kind), linewidth = 0.7) +
    scale_colour_viridis_d(name = expression(rho), end = 0.92) +
    scale_linetype_manual(name = NULL, values = c(Simulation = "solid", Analytic = "22")) +
    labs(x = "Time step", y = "MRSA count") +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 2))
  save_fig(p, "MRSA_resistant_immigration_equilibrium")
}

## ============================================================================
##  SUPPLEMENTARY FIGURES
## ============================================================================

## single_MRSA_trajectory : one realization
##   A single noisy path (one host) to motivate why we average over many runs.
{
  i0 <- round(X0_DECAY * N); tmax <- sweeps_to_steps(50)
  one <- sim_two(i0, 0.02, 1, tmax, keep_paths = 1)               # exactly one realization
  p <- ggplot(data.frame(t = 0:tmax, i = one$paths[, 1]), aes(t, i)) +
    geom_line(linewidth = 0.5, colour = "#0072B2") +
    labs(x = "Time step", y = "Number of MRSA (i)")
  save_fig(p, "single_MRSA_trajectory")
}

## analytic_MRSA_expectation_neutral
##   Pure plot of the closed-form decay E[i_t] = i0*(1 - mu/N)^t across mu
##   (no simulation involved).
{
  i0 <- round(X0_DECAY * N); tmax <- sweeps_to_steps(50)
  d <- do.call(rbind, lapply(MU_SET, function(mu)
    data.frame(t = 0:tmax, Eit = i0 * (1 - mu / N) ^ (0:tmax), mu = mu)))
  d$mu <- mu_factor(d$mu)
  p <- ggplot(d, aes(t, Eit, colour = mu)) + geom_line(linewidth = 0.7) +
    scale_colour_viridis_d(name = expression(mu), end = 0.95) +
    labs(x = "Time step", y = expression(E(i[t])))
  save_fig(p, "analytic_MRSA_expectation_neutral")
}

## extinction_time_analytic
##   Characteristic extinction timescale T_char = (N/mu)*log(i0): the time for
##   the expected count to decay from i0 down to ~1. Plotted vs mu (mu>0 only).
{
  i0 <- round(X0_DECAY * N); mus <- MU_SET[MU_SET > 0]             # mu=0 excluded (no decay => infinite)
  d <- data.frame(mu = mus, Tchar = (N / mus) * log(i0))
  p <- ggplot(d, aes(mu, Tchar)) + geom_line(colour = "grey55") +
    geom_point(size = 2.4, colour = "#0072B2") +
    scale_y_continuous(labels = label_number(big.mark = ",")) +
    labs(x = expression(mu), y = expression(T[char] %~~% (N / mu) * log(i[0])))
  save_fig(p, "extinction_time_analytic")
}

## extinction_time_ridgelines_by_mu
##   Distribution (not just the mean) of extinction times per mu, as stacked
##   density ridgelines. REUSES surv_df_global from the survival block, so that
##   block MUST have run first; only runs that actually went extinct are kept.
{
  ev <- surv_df_global %>% filter(event == 1)                     # drop right-censored (surviving) runs
  ev$mu <- factor(ev$mu, levels = rev(MU_SET), labels = rev(format(MU_SET, trim = TRUE)))
  p <- ggplot(ev, aes(x = time, y = mu, fill = mu)) +
    geom_density_ridges(scale = 2.2, colour = "white", linewidth = 0.2, alpha = 0.9) +
    scale_fill_viridis_d(name = expression(mu), end = 0.95, direction = -1, guide = "none") +
    labs(x = "Time to extinction", y = expression(mu))
  save_fig(p, "extinction_time_ridgelines_by_mu")
}

## MRSA_phase_diagram_phi_vs_mu_analytic
##   Same persist/clear boundary as the phi-vs-s diagram, but now s is fixed at
##   0.05 and the immigration rate mu varies on the y-axis.
{
  s <- 0.05; a <- 0.15
  g <- expand.grid(phi = seq(0, .3, length = 240), mu = seq(0, .05, length = 240))
  lo <- (1 - g$mu) * s + g$mu; ln <- (1 - g$mu) * a / (1 - a) - g$mu
  g$region <- ifelse(g$phi * ln - (1 - g$phi) * lo > 0, "MRSA persists", "MRSA cleared")
  ms <- seq(0, .05, length = 400); los <- (1 - ms) * s + ms; lns <- (1 - ms) * a / (1 - a) - ms
  bd <- data.frame(mu = ms, phi = los / (lns + los))              # boundary curve
  p <- ggplot(g, aes(phi, mu)) + geom_raster(aes(fill = region)) +
    geom_line(data = bd, aes(phi, mu), colour = "black", linewidth = 0.7) +
    scale_fill_manual(name = NULL, values = c("MRSA cleared" = "#E0E0E0", "MRSA persists" = "#D55E00")) +
    coord_cartesian(xlim = c(0, .3), ylim = c(0, .05), expand = FALSE) +
    labs(x = "Fraction of time on antibiotics", y = "Immigration rate of S")
  save_fig(p, "MRSA_phase_diagram_phi_vs_mu_analytic")
}

## MRSA_extinction_time_analytic_mu_vs_s : heatmap
##   log10 of the characteristic extinction time across the (mu, s) plane, where
##   the effective decay rate is (1-mu)*s + mu. Brighter = M persists longer.
{
  i0 <- round(X0_DECAY * N)
  g <- expand.grid(mu = seq(1e-4, .05, length = 200), s = seq(1e-4, .125, length = 200))
  g$logT <- log10((N / ((1 - g$mu) * g$s + g$mu)) * log(i0))
  p <- ggplot(g, aes(mu, s, fill = logT)) + geom_raster() +
    scale_fill_viridis_c(name = expression(log[10] * T[char])) +
    coord_cartesian(expand = FALSE) +
    labs(x = expression(mu), y = "Cost of MRSA off antibiotics")
  save_fig(p, "MRSA_extinction_time_analytic_mu_vs_s")
}

## MRSA_extinction_time_analytic_mu_vs_s_contour
##   Identical data to the heatmap above, drawn as filled contour bands instead.
##   (Heads-up: y-axis label here reads "Cost of resistance off antibiotics"
##   while the heatmap version says "Cost of MRSA off antibiotics" — same
##   quantity, slightly different wording. See note to you below.)
{
  i0 <- round(X0_DECAY * N)
  g <- expand.grid(mu = seq(1e-4, .05, length = 200), s = seq(1e-4, .125, length = 200))
  g$logT <- log10((N / ((1 - g$mu) * g$s + g$mu)) * log(i0))
  p <- ggplot(g, aes(mu, s, z = logT)) + geom_contour_filled(bins = 10) +
    scale_fill_viridis_d(name = expression(log[10] * T[char])) +
    coord_cartesian(expand = FALSE) +
    labs(x = expression(mu), y = "Cost of resistance off antibiotics")
  save_fig(p, "MRSA_extinction_time_analytic_mu_vs_s_contour")
}

## expected_MRSA_frequency_antibiotic_pulse : deterministic single pulse
##   Mean-field x(t) through one antibiotic pulse. M is mildly unfit off drugs
##   (0.98 vs 1.0) and strongly favoured during the pulse (1.0 vs 0.80); the grey
##   band marks the dosing window.
{
  tmax <- sweeps_to_steps(40); pulse <- list(c(sweeps_to_steps(12.5), sweeps_to_steps(5)))
  xs <- det_two(0.10, 0.01, tmax, fM_off = 0.98, fS_off = 1.0, fM_on = 1.0, fS_on = 0.80, pulses = pulse)
  on <- on_vector(tmax, pulse); rng_on <- range(which(on))        # extent of the shaded pulse window
  p <- ggplot(data.frame(t = 0:tmax, x = xs), aes(t, x)) +
    annotate("rect", xmin = rng_on[1], xmax = rng_on[2], ymin = -Inf, ymax = Inf, fill = "grey85", alpha = .6) +
    geom_line(linewidth = 0.7, colour = "#0072B2") +
    labs(x = "Time step", y = "MRSA frequency (expected x)")
  save_fig(p, "expected_MRSA_frequency_antibiotic_pulse")
}

## MRSA_stochastic_vs_deterministic_antibiotic_pulse : fan + mean + deterministic
##   The stochastic counterpart of the figure above: simulated quantile fans and
##   mean overlaid on the deterministic curve, through the same single pulse.
{
  i0 <- round(X0_DECAY * N); tmax <- sweeps_to_steps(40)
  pulse <- list(c(sweeps_to_steps(12.5), sweeps_to_steps(5)))
  sim <- sim_two(i0, 0.01, REPS, tmax, fM_off = 0.98, fS_off = 1.0, fM_on = 1.0, fS_on = 0.80, pulses = pulse)
  det <- det_two(i0 / N, 0.01, tmax, fM_off = 0.98, fS_off = 1.0, fM_on = 1.0, fS_on = 0.80, pulses = pulse)
  d <- sim$traj
  dd <- data.frame(t = d$t, mean = d$mean/N, q05 = d$q05/N, q25 = d$q25/N, q75 = d$q75/N,
                   q95 = d$q95/N, det = det[d$t + 1])
  on <- on_vector(tmax, pulse); rng_on <- range(which(on))
  p <- ggplot(dd, aes(t)) +
    annotate("rect", xmin = rng_on[1], xmax = rng_on[2], ymin = -Inf, ymax = Inf, fill = "grey90", alpha = .7) +
    geom_ribbon(aes(ymin = q05, ymax = q95, fill = "Central 90% of runs")) +    # outer fan
    geom_ribbon(aes(ymin = q25, ymax = q75, fill = "Central 50% of runs")) +    # inner fan
    geom_line(aes(y = mean, linetype = "Simulation"), colour = "#0072B2", linewidth = 0.7) +
    geom_line(aes(y = det,  linetype = "Deterministic"), colour = "#D55E00", linewidth = 0.6) +
    band_fill_scale +
    scale_linetype_manual(name = NULL, values = c(Simulation = "solid", Deterministic = "22")) +
    labs(x = "Time step", y = "MRSA frequency")
  save_fig(p, "MRSA_stochastic_vs_deterministic_antibiotic_pulse", w = 7.4)
}

# Final console summary: echoes N, the two initial counts, and where files landed.
message("\nDone. N = ", N, ", i0(decay) = ", round(X0_DECAY * N),
        ", i0(rescue) = ", round(X0_RESCUE * N), ". Files written to '", normalizePath(OUTDIR), "'.")