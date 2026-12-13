## =============================================================================
## C3G QSP v2 (independent second build) — virtual populations and virtual trials
## Source after c3g_mrgsolve_model.R. Time in days.
## =============================================================================

## ---- population ------------------------------------------------------------
## Population-level settings (DM is fitted, C1; the rest are [ASSUMED] unless noted)
popset <- list(
  DM    = 1.5,   # median fluid-phase AP dysregulation, C3NeF-positive [FIT C6; c3g_fit.csv overrides]
  SD_D  = 0.6,   # its log-SD [ASSUMED]
  DMG   = 0.05, SD_G = 0.8,  # C3NeF-negative (genetic/other): median, log-SD
  P_NEF = 0.49,  # C3NeF-positive [LIT Servais 2012: 65/134]
  F_AUT = 0.80,  # share of D carried by C3NeF in C3NeF+ patients
  IC_C3G = 0.10, IC_MPGN = 1.0,  # classical/lectin-pathway C3 cleavage
  D_MPGN = 0.5,  # IC-MPGN dysregulation relative to C3G
  SM    = 0.5, SD_S = 0.6,  # glomerular-surface dysregulation: median, log-SD
  P_IS  = 0.45,  # on stable background MMF/steroid at enrolment [ASSUMED; APPEAR stratified]
  BGB   = 0.50, BGI = 0.20,   # effect sizes of stable background immunosuppression
  SIG_U = 0.30,  # within-patient log-SD of a 24-h UPCR measurement (gives 5 % placebo >=50 % responders)
  CV_C3 = 0.08, CV_GFR = 0.08
)
local({   # fitted population median (C1) from c3g_fit.csv
  f <- file.path(c3g_dir, "c3g_fit.csv")
  if (file.exists(f)) { fit <- read.csv(f); if ("DM" %in% fit$param) popset$DM <<- fit$value[fit$param == "DM"] }
})

gen_pop <- function(n, seed, type = "C3G", ps = popset, bg_is = TRUE) {
  set.seed(seed)
  mpgn <- if (type == "VALIANT") runif(n) < 0.23 else rep(type == "MPGN", n)
  nef  <- runif(n) < ps$P_NEF
  D    <- ifelse(nef, ps$DM * exp(rnorm(n, 0, ps$SD_D)), ps$DMG * exp(rnorm(n, 0, ps$SD_G))) *
          ifelse(mpgn, ps$D_MPGN, 1)
  icv  <- ifelse(mpgn, ps$IC_MPGN, ps$IC_C3G) * exp(rnorm(n, 0, 0.5))
  w3m  <- 0.65; k <- 12
  neph <- pmin(0.97, pmax(0.15, plogis(rnorm(n, qlogis(0.62), 0.7))))
  is   <- bg_is & (runif(n) < ps$P_IS)
  data.frame(
    ID = seq_len(n), MPGN = as.integer(mpgn), NEFPOS = as.integer(nef),
    DAUT = ifelse(nef, ps$F_AUT * D, 0), DGEN = ifelse(nef, (1 - ps$F_AUT) * D, D),
    SURF = ps$SM * exp(rnorm(n, 0, ps$SD_S)) * ifelse(mpgn, ps$D_MPGN, 1),
    IC = icv, W3 = rbeta(n, w3m * k, (1 - w3m) * k),
    UKM = exp(rnorm(n, 0, 0.45)),
    KNM = exp(rnorm(n, 0, 0.5)), C5N = exp(rnorm(n, 0, 0.5)),
    GFRM = pmax(80, rnorm(n, 112, 12)),
    NEPH0 = neph, FIB0 = pmin(0.8, 0.5 * (1 - neph) * exp(rnorm(n, 0, 0.3))),
    BG_B = ifelse(is, ps$BGB, 0), BG_I = ifelse(is, ps$BGI, 0), ONIS = as.integer(is),
    WT = pmin(130, pmax(45, rnorm(n, 76, 15)))
  )
}

## ---- simulation of a population on a regimen -----------------------------------
## reg: regimen name, or a function(id_row) returning an event data frame
sim_pop <- function(pop, reg, days, times = NULL, m = mod, t0 = 0, t1 = days, extra = NULL) {
  if (is.null(times)) times <- seq(0, days, by = 7)
  times <- sort(unique(c(0, times)))   # integration must start at t = 0 (initial state is defined there)
  ev <- NULL
  if (!is.null(reg) && reg != "Supportive care (RAASi)") {
    if (reg %in% c("Ravulizumab (weight-based q8w)", "MMF 1 g BID + prednisone taper",
                   "Iptacopan + MMF/prednisone")) {
      ev <- do.call(rbind, lapply(seq_len(nrow(pop)), function(i)
        cbind(ID = pop$ID[i], regimen_events(reg, t0, t1, wt = pop$WT[i]))))
    } else {
      e1 <- regimen_events(reg, t0, t1)
      ev <- cbind(ID = rep(pop$ID, each = nrow(e1)), e1[rep(seq_len(nrow(e1)), nrow(pop)), ])
    }
  }
  if (!is.null(extra)) ev <- rbind(ev, extra)
  pk <- intersect(names(pop), names(param(m)))
  if (is.null(ev)) {
    out <- mrgsim(m, idata = pop[, c("ID", pk)], end = -1, add = times)
  } else {
    ev <- ev[order(ev$ID, ev$time), ]
    out <- mrgsim(m, data = ev, idata = pop[, c("ID", pk)], end = -1, add = times, obsonly = TRUE)
  }
  as.data.frame(out)
}

baseline <- function(pop, m = mod) {
  b <- sim_pop(pop, NULL, 0, times = 0, m = m)
  b[!duplicated(b$ID), ]
}

## noisy measurements
meas_u   <- function(x, ps = popset) x * exp(rnorm(length(x), 0, ps$SIG_U))
meas_c3  <- function(x, ps = popset) x * exp(rnorm(length(x), 0, ps$CV_C3))
meas_gfr <- function(x, ps = popset) x * exp(rnorm(length(x), 0, ps$CV_GFR))

## enrol n per arm from an oversampled population, applying noisy screening
enrol <- function(n, seed, type = "C3G", c3_max = Inf, upcr_min = 1.0, gfr_min = 30,
                  ps = popset, m = mod, over = 6) {
  pop <- gen_pop(n * over, seed, type, ps)
  b <- baseline(pop, m)
  set.seed(seed + 1)
  ok <- meas_u(b$UP, ps) >= upcr_min & meas_u(b$UP, ps) >= upcr_min &
        meas_c3(b$C3, ps) < c3_max & meas_gfr(b$EGFR, ps) >= gfr_min
  sel <- pop[ok, ][seq_len(min(sum(ok), n)), ]
  if (nrow(sel) < n) warning("enrolled only ", nrow(sel))
  sel$ID <- seq_len(nrow(sel))
  sel
}

## geometric-mean ratio and responder summaries for a two-arm UPCR trial
upcr_summary <- function(o, tday, seed, ps = popset) {
  set.seed(seed)
  b <- o[o$time == 0, ]; e <- o[o$time == tday, ]
  e <- e[match(b$ID, e$ID), ]
  ub <- meas_u(b$UP, ps); ue <- meas_u(e$UP, ps)
  r  <- ue / ub
  list(gmr = exp(mean(log(r))), resp50 = mean(r <= 0.5), gm_base = exp(mean(log(ub))),
       dgfr = mean(meas_gfr(e$EGFR, ps) - meas_gfr(b$EGFR, ps)),
       c3_gmr = exp(mean(log(e$C3 / b$C3))), dsc5b9 = mean(e$SC5B9 / b$SC5B9) - 1,
       dscore = median(e$SCORE - b$SCORE), dinf = mean(e$INF / b$INF) - 1,
       c3_base = exp(mean(log(b$C3))))
}

## ---- virtual trials --------------------------------------------------------------
## APPEAR-C3G (Kavanagh 2025): adults, C3 < 77 mg/dL, UPCR >= 1 g/g, eGFR >= 30;
## iptacopan 200 mg BID vs placebo x 6 months, then open-label iptacopan to 12 months.
trial_appear <- function(n = 300, seed = 1, m = mod) {
  pop <- enrol(n, seed, "C3G", c3_max = 77, m = m)
  ip <- sim_pop(pop, "Iptacopan 200 mg BID", 365, times = c(0, 84, 182, 365), m = m)
  pl <- sim_pop(pop, "Iptacopan 200 mg BID", 365, times = c(0, 182, 365), m = m, t0 = 182)
  s_ip <- upcr_summary(ip, 182, seed + 10); s_pl <- upcr_summary(pl, 182, seed + 11)
  s_ip12 <- upcr_summary(ip, 365, seed + 12)
  pl26 <- pl[pl$time == 182, ]; pl52 <- pl[pl$time == 365, ]
  list(ipta = s_ip, plac = s_pl, ipta12 = s_ip12, rel = s_ip$gmr / s_pl$gmr,
       pl_switch = exp(mean(log(pl52$UP / pl26$UP))), n = nrow(pop))
}

## VALIANT (Fakhouri 2025): >= 12 y, C3G 77 % / IC-MPGN 23 %, UPCR >= 1 g/g,
## eGFR >= 30; pegcetacoplan 1080 mg twice weekly vs placebo x 26 weeks, then
## open-label pegcetacoplan to week 52.
trial_valiant <- function(n = 300, seed = 2, m = mod) {
  pop <- enrol(n, seed, "VALIANT", m = m)
  pg <- sim_pop(pop, "Pegcetacoplan 1080 mg twice weekly", 364, times = c(0, 182, 364), m = m)
  pl <- sim_pop(pop, "Pegcetacoplan 1080 mg twice weekly", 364, times = c(0, 182, 364), m = m, t0 = 182)
  s_pg <- upcr_summary(pg, 182, seed + 10); s_pl <- upcr_summary(pl, 182, seed + 11)
  s_pg52 <- upcr_summary(pg, 364, seed + 12)
  pl26 <- pl[pl$time == 182, ]; pl52 <- pl[pl$time == 364, ]
  list(peg = s_pg, plac = s_pl, peg52 = s_pg52, rel = s_pg$gmr / s_pl$gmr,
       pl_switch = exp(mean(log(pl52$UP / pl26$UP))), n = nrow(pop),
       nephrotic = mean(meas_u(pg$UP[pg$time == 0]) >= 3))
}

## Iptacopan phase 2 (Wong 2023 native cohort; Nester 2024 extension):
## titration 10/25/50/100 mg BID over days 1-21, 200 mg BID from day 22.
trial_ipt_ph2 <- function(n = 300, seed = 3, m = mod) {
  pop <- enrol(n, seed, "C3G", c3_max = 77, m = m)
  tt <- seq(0, 364.5, by = 0.5)
  dose <- ifelse(tt < 5, 10, ifelse(tt < 10, 25, ifelse(tt < 15, 50, ifelse(tt < 21, 100, 200))))
  e1 <- data.frame(time = tt, amt = dose, cmt = "IPT_GUT", evid = 1)
  ev <- cbind(ID = rep(pop$ID, each = nrow(e1)), e1[rep(seq_len(nrow(e1)), nrow(pop)), ])
  o <- sim_pop(pop, NULL, 365, times = c(0, 84, 365), m = m, extra = ev)
  list(wk12 = upcr_summary(o, 84, seed + 10), m12 = upcr_summary(o, 365, seed + 11))
}

## ACCOLADE (Bomback 2025): avacopan 30 mg BID vs placebo, 26 weeks, eGFR >= 30
trial_accolade <- function(n = 300, seed = 4, m = mod) {
  pop <- enrol(n, seed, "C3G", upcr_min = 0, m = m)
  av <- sim_pop(pop, "Avacopan 30 mg BID", 182, times = c(0, 182), m = m)
  pl <- sim_pop(pop, "Supportive care (RAASi)", 182, times = c(0, 182), m = m)
  s_av <- upcr_summary(av, 182, seed + 10); s_pl <- upcr_summary(pl, 182, seed + 11)
  list(av = s_av, pl = s_pl, rel = s_av$gmr / s_pl$gmr, dinf = s_av$dinf - s_pl$dinf)
}

## Eculizumab case series (Le Quintrec 2018): 26 patients, median 14 months.
## Response = UPCR fall >= 50 % or eGFR rise >= 20 % (global + partial).
trial_ecu <- function(n = 300, seed = 5, m = mod) {
  pop <- enrol(n, seed, "C3G", upcr_min = 0.5, gfr_min = 0, m = m)
  o <- sim_pop(pop, "Eculizumab (900 mg qw x4, 1200 mg q2w)", 420, times = c(0, 420), m = m)
  set.seed(seed + 10)
  b <- o[o$time == 0, ]; e <- o[o$time == 420, ]
  r <- meas_u(e$UP) / meas_u(b$UP); g <- meas_gfr(e$EGFR) / meas_gfr(b$EGFR)
  list(resp = mean(r <= 0.5 | g >= 1.2), proteinuria_resp = mean(r <= 0.5))
}

## MMF + steroids vs conservative (Caravaca-Fontan 2020), native C3G at diagnosis,
## no background immunosuppression. Remission at 12 months:
## complete UPCR < 0.5 g/g; partial >= 50 % fall and < 3.5 g/g. Kidney failure at 5 y.
trial_mmf <- function(n = 300, seed = 6, m = mod) {
  pop <- gen_pop(n, seed, "C3G", bg_is = FALSE)
  mm <- sim_pop(pop, "MMF 1 g BID + prednisone taper", 1825, times = c(0, 365, 1825), m = m)
  co <- sim_pop(pop, "Supportive care (RAASi)", 1825, times = c(0, 365, 1825), m = m)
  f <- function(o, sd) {
    set.seed(sd); b <- o[o$time == 0, ]; e <- o[o$time == 365, ]; z <- o[o$time == 1825, ]
    ub <- meas_u(b$UP); ue <- meas_u(e$UP)
    rem <- ue < 0.5 | (ue <= 0.5 * ub & ue < 3.5)
    c(remission = mean(rem), kf5 = mean(z$EGFR < 15),
      rem_nef = mean(rem[pop$NEFPOS == 1]), rem_gen = mean(rem[pop$NEFPOS == 0]),
      cr_nef = mean((ue < 0.5)[pop$NEFPOS == 1]), cr_gen = mean((ue < 0.5)[pop$NEFPOS == 0]))
  }
  list(mmf = f(mm, seed + 10), cons = f(co, seed + 11))
}

## Natural history (Bomback 2018; Medjeral-Thomas 2014): native C3G at diagnosis,
## supportive care with immunosuppression in ~45 %, followed 10 years.
trial_nathist <- function(n = 600, seed = 7, m = mod) {
  pop <- gen_pop(n, seed, "C3G")
  o <- sim_pop(pop, "Supportive care (RAASi)", 3650, times = seq(0, 3650, by = 30), m = m)
  first <- function(cond) tapply(ifelse(cond, o$time, Inf), o$ID, min)
  t30 <- first(o$EGFR < 30); t15 <- first(o$EGFR < 15)
  b <- o[o$time == 0, ]
  list(late6 = mean(t30 <= 2190), eskd28m = mean(t15 <= 852), eskd10 = mean(t15 <= 3650),
       eskd6 = mean(t15 <= 2190), lowc3 = mean(b$C3 < 90), c3nef = mean(pop$NEFPOS),
       sc5b9_high = mean(b$SC5B9 > 244), pop = pop, t15 = t15, base = b,
       rho_score_gfr = suppressWarnings(cor(b$SCORE, b$EGFR, method = "spearman")))
}

## Transplant recurrence (Zand 2014; Regunathan-Shenk 2019): patients from the
## natural-history run who reached ESKD receive a kidney (GFRM ~ 70) with
## maintenance immunosuppression. Recurrence = C3 deposit score >= 3 (C3 2+).
trial_tx <- function(nh, seed = 8, m = mod, years = 7) {
  ids <- which(is.finite(nh$t15))
  pop <- nh$pop[ids, ]; pop$ID <- seq_len(nrow(pop))
  set.seed(seed)
  pop$TX <- 1; pop$GFRM <- pmax(40, rnorm(nrow(pop), 70, 12)); pop$BG_B <- 0; pop$BG_I <- 0
  pop$KNM <- pop$KNM
  o <- sim_pop(pop, "Supportive care (RAASi)", 365 * years, times = seq(0, 365 * years, by = 30), m = m)
  trec <- tapply(ifelse(o$SCORE >= 3, o$time, Inf), o$ID, min)
  tgf  <- tapply(ifelse(o$EGFR < 15, o$time, Inf), o$ID, min)
  rec <- is.finite(trec)
  ## iptacopan in established recurrence (phase 2 KT cohort): recurrent by year 4,
  ## treated for 84 days from year 5
  pop2 <- pop[which(rec & trec <= 1460 & tgf > 1825), ]
  dsc <- NA
  if (nrow(pop2) > 5) {
    pop2$ID <- seq_len(nrow(pop2))
    oi <- sim_pop(pop2, "Iptacopan 200 mg BID", 1909, times = c(1825, 1909), m = m, t0 = 1825, t1 = 1909)
    dsc <- median(oi$SCORE[oi$time == 1909] - oi$SCORE[oi$time == 1825])
  }
  list(n = nrow(pop), recur = mean(rec), t_rec_med = median(trec[rec]) / 30.4,
       gf_rec = mean(tgf[rec] <= 365 * years), dscore_ipt = dsc)
}
