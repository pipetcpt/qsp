## =============================================================================
## C3 glomerulopathy v2 — virtual trials and cohorts
## Each function simulates a trial's population and arms and returns the
## endpoints the publication reports. Arms run on the same virtual patients.
## =============================================================================
if (!exists("c3g_code")) source(file.path(
  if (file.exists("c3g_mrgsolve_model.R")) "." else "c3-glomerulopathy", "c3g_mrgsolve_model.R"))

PCOLS <- c("NEF0", "GGEN", "KW", "TOFF", "FCP", "WTRM", "C5NEF", "BS", "GFRMAX", "NEPH00", "FIB00", "WTKG",
           "RAAS", "RAAS0", "TX")
OUTS  <- c("C3", "SC5", "GDEP", "GINF", "UPCR", "EGFR", "NEPH", "FIB", "NEF", "APINH", "C5BLK",
           "IPT", "DAN")
NCORES <- max(1L, min(4L, parallel::detectCores()))

## fn(row) returns an ev object (or NULL); times = observation days
sim_pop1 <- function(pop, fn, times, m) {
  par <- pop[, intersect(PCOLS, names(pop)), drop = FALSE]
  l <- lapply(seq_len(nrow(pop)), function(i) {
    e <- if (is.null(fn)) NULL else fn(pop[i, ])
    obs <- data.frame(time = times, cmt = 0, amt = 0, evid = 0, ii = 0, addl = 0)
    d <- if (is.null(e)) obs else {
      x <- as.data.frame(e)
      x <- x[, intersect(c("time", "cmt", "amt", "evid", "ii", "addl"), names(x))]
      if (is.character(x$cmt)) x$cmt <- match(x$cmt, names(init(m)))
      for (k in c("evid", "ii", "addl")) if (!k %in% names(x)) x[[k]] <- if (k == "evid") 1 else 0
      x$evid[is.na(x$evid)] <- 1
      rbind(x[, names(obs)], obs)
    }
    d$ID <- pop$ID[i]
    cbind(d, par[rep(i, nrow(d)), , drop = FALSE])
  })
  d <- do.call(rbind, l)
  d <- d[order(d$ID, d$time, -d$evid), ]
  out <- mrgsim_df(m, data = d, obsonly = TRUE, carry_out = character(0))
  out[, c("ID", "time", intersect(OUTS, names(out)))]
}
sim_pop <- function(pop, fn, times, m = mod) {
  if (NCORES > 1 && nrow(pop) >= 40 && .Platform$OS.type == "unix") {
    ch <- split(seq_len(nrow(pop)), cut(seq_len(nrow(pop)), NCORES, labels = FALSE))
    l <- parallel::mclapply(ch, function(ix) sim_pop1(pop[ix, , drop = FALSE], fn, times, m),
                            mc.cores = NCORES)
    return(do.call(rbind, l))
  }
  sim_pop1(pop, fn, times, m)
}
at <- function(out, t, var) { o <- out[out$time == t, ]; o[[var]][order(o$ID)] }
gm <- function(x) exp(mean(log(x)))
## first time eGFR < 15 (Inf if never)
eskd_time <- function(out) {
  o <- out[order(out$ID, out$time), ]
  sapply(split(o, o$ID), function(d) { k <- which(d$EGFR < 15); if (length(k)) d$time[k[1]] else Inf })
}
## remission (Caravaca-Fontan 2020 / Rabasco 2015 definitions):
## complete: UPCR < 0.5 g/g and eGFR >= 85 % of baseline; partial: UPCR fall >= 50 % to < 3.5
remission <- function(u0, u1, e0, e1) {
  cr <- u1 < 0.5 & e1 >= 0.85*e0
  pr <- !cr & u1 <= 0.5*u0 & u1 < 3.5
  list(cr = cr, pr = pr, any = cr | pr)
}

## remission at any monthly visit within `upto` days (cohorts report best response)
remission_any <- function(o, upto) {
  o <- o[order(o$ID, o$time), ]
  u0 <- at(o, 0, "UPCR"); e0 <- at(o, 0, "EGFR")
  ids <- sort(unique(o$ID))
  cr <- pr <- logical(length(ids))
  for (j in seq_along(ids)) {
    d <- o[o$ID == ids[j] & o$time > 0 & o$time <= upto, ]
    r <- remission(u0[j], d$UPCR, e0[j], d$EGFR)
    cr[j] <- any(r$cr); pr[j] <- !cr[j] & any(r$pr)
  }
  list(cr = cr, pr = pr, any = cr | pr)
}

## ---- run-in: patients reach trial baseline after RUNIN days of usual care -----
## background: share on MMF 1 g bid + prednisone (taper to 5 mg)
with_bg <- function(fn, runin, bg) function(r) {
  b <- if (r$BG == 1) mmf_cs_ev(runin + 3000, 0, r$WTKG) else NULL
  e <- if (is.null(fn)) NULL else fn(r)
  if (is.null(b)) e else if (is.null(e)) b else c(b, e)
}
trial_pop <- function(n, seed, runin, bg_share, type = "C3G", incl = function(b) TRUE, ...) {
  pop <- c3g_population(n, seed, type = type, ...)
  pop$RAAS <- 1; pop$TX <- 0
  pop$BG <- as.integer(runif(n) < bg_share)
  base <- sim_pop(pop, with_bg(NULL, runin, NA), runin)
  keep <- incl(base[order(base$ID), ])
  pop <- pop[keep, ]; pop$ID <- seq_len(nrow(pop))
  pop
}

## ============================================================================
## Natural history / immunosuppression cohorts
## ============================================================================
## Rabasco 2015 (C3GN; untreated vs MMF + steroid): 5-y renal survival, remission
cohort_is <- function(n = 400, seed = 11, years = 5) {   # remission: any visit within 4 y
  pop <- c3g_population(n, seed, egfr_mean = 70, egfr_sd = 30, age = c(15, 70))
  pop$RAAS <- 1; pop$RAAS0 <- 0; pop$TX <- 0
  tt <- c(0, 365, seq(30, 365*years, 30)) |> unique() |> sort()
  sup <- sim_pop(pop, NULL, tt)
  mmf <- sim_pop(pop, function(r) mmf_cs_ev(365*years, 0, r$WTKG), tt)
  res <- function(o) {
    tE <- eskd_time(o)
    rm <- remission_any(o, 1460)
    list(surv5 = mean(tE > 365*years), rem = mean(rm$any), cr = mean(rm$cr), rm = rm, tE = tE)
  }
  list(sup = res(sup), mmf = res(mmf), pop = pop, mmf_out = mmf, sup_out = sup)
}

## Caravaca-Fontan 2020: relapse after stopping MMF + steroid in remitters
cohort_relapse <- function(n = 400, seed = 12, treat = 730, follow = 730) {
  pop <- c3g_population(n, seed, egfr_mean = 70, egfr_sd = 30, age = c(15, 70))
  pop$RAAS <- 1; pop$RAAS0 <- 0; pop$TX <- 0
  tt <- sort(unique(c(0, treat, seq(treat + 30, treat + follow, 30))))
  o <- sim_pop(pop, function(r) mmf_cs_ev(treat, 0, r$WTKG), tt)
  u0 <- at(o, 0, "UPCR"); ut <- at(o, treat, "UPCR")
  rm <- remission(u0, ut, at(o, 0, "EGFR"), at(o, treat, "EGFR"))
  umax <- sapply(split(o[o$time > treat, ], o$ID[o$time > treat]), function(d) max(d$UPCR))
  rel <- umax >= pmax(1, 2*ut)     # back above 1 g/g and doubled from the off-treatment value
  list(relapse = mean(rel[rm$any]), n_rem = sum(rm$any))
}

## Bomback 2018: progression to eGFR < 30 or ESKD over 72 months (mixed care); DDD vs C3GN
cohort_columbia <- function(n = 500, seed = 13, months = 72) {
  pop <- c3g_population(n, seed, egfr_mean = 70, egfr_sd = 30, age = c(10, 70))
  pop$RAAS <- 1; pop$RAAS0 <- 0; pop$TX <- 0
  pop$BG <- as.integer(runif(n) < 0.5)
  T <- round(months*30.44)
  o <- sim_pop(pop, function(r) if (r$BG == 1) mmf_cs_ev(T, 0, r$WTKG) else NULL, c(0, T))
  prog <- at(o, T, "EGFR") < 30 & at(o, 0, "EGFR") >= 30
  elig <- at(o, 0, "EGFR") >= 30
  ddd <- pop$NEFPOS == 1 & pop$NEF0 > quantile(pop$NEF0[pop$NEFPOS == 1], 0.6)
  list(prog = mean(prog[elig]), ddd = mean(prog[elig & ddd]), c3gn = mean(prog[elig & !ddd]),
       lowC3 = mean(at(o, 0, "C3") < 90))
}

## ============================================================================
## Randomised / single-arm trials of complement inhibitors
## ============================================================================
appear_incl <- function(b) b$C3 < 77 & b$UPCR >= 1 & b$EGFR >= 30

## APPEAR-C3G (Kavanagh 2025): iptacopan vs placebo on RAASi +/- IS, 6 months
trial_appear <- function(n = 900, seed = 21, runin = 730, nmax = 400) {
  pop <- trial_pop(n, seed, runin, 0.45, incl = appear_incl)
  pop <- head(pop, nmax)
  tt <- runin + c(0, 84, 182, 365)
  pla <- sim_pop(pop, with_bg(NULL, runin, NA), tt)
  ipt <- sim_pop(pop, with_bg(function(r) ipt_ev(365, runin), runin, NA), tt)
  ch <- function(o, t) at(o, runin + t, "UPCR")/at(o, runin, "UPCR")
  list(n = nrow(pop), pla6 = gm(ch(pla, 182)) - 1, ipt6 = gm(ch(ipt, 182)) - 1,
       c3ratio12 = gm(at(ipt, runin + 365, "C3")/at(ipt, runin, "C3")),
       ipt12 = gm(ch(ipt, 365)) - 1,
       degfr12 = mean(at(ipt, runin + 365, "EGFR") - at(ipt, runin, "EGFR")),
       u0 = gm(at(pla, runin, "UPCR")), pop = pop, ipt = ipt, pla = pla)
}

## Iptacopan phase 2 (Wong 2023 native cohort, 12 weeks; 10-100 mg for 3 weeks then 200 mg)
trial_ipt_ph2 <- function(n = 600, seed = 22, runin = 730) {
  pop <- head(trial_pop(n, seed, runin, 0.3, incl = function(b) b$UPCR >= 1 & b$EGFR >= 30), 200)
  tt <- runin + c(0, 84)
  tit <- function(r) c(ev(cmt = "IPTG", amt = 25, ii = 0.5, addl = 13, time = runin),
                      ev(cmt = "IPTG", amt = 100, ii = 0.5, addl = 27, time = runin + 7),
                      ipt_ev(63, runin + 21))
  o <- sim_pop(pop, with_bg(tit, runin, NA), tt)
  list(u12w = gm(at(o, runin + 84, "UPCR")/at(o, runin, "UPCR")) - 1)
}

## VALIANT (Fakhouri 2025): pegcetacoplan vs placebo, 26 weeks; C3G + IC-MPGN, >= 12 y
trial_valiant <- function(n = 900, seed = 23, runin = 730, nmax = 400) {
  incl <- function(b) b$UPCR >= 1 & b$EGFR >= 30
  p1 <- trial_pop(round(n*0.7), seed, runin, 0.5, "C3G", incl, age = c(12, 70))
  p2 <- trial_pop(round(n*0.3), seed + 1000, runin, 0.5, "ICMPGN", incl, age = c(12, 70))
  p1 <- head(p1, round(nmax*0.7)); p2 <- head(p2, round(nmax*0.3))
  pop <- rbind(p1, p2); pop$ID <- seq_len(nrow(pop))
  tt <- runin + c(0, 182)
  pla <- sim_pop(pop, with_bg(NULL, runin, NA), tt)
  peg <- sim_pop(pop, with_bg(function(r) peg_ev(182, runin), runin, NA), tt)
  r <- function(o) at(o, runin + 182, "UPCR")/at(o, runin, "UPCR")
  de <- function(o) at(o, runin + 182, "EGFR")/at(o, runin, "EGFR")
  comp <- function(o) r(o) <= 0.5 & de(o) >= 0.85
  list(peg = gm(r(peg)) - 1, pla = gm(r(pla)) - 1, r50peg = mean(r(peg) <= 0.5), r50pla = mean(r(pla) <= 0.5),
       comp_peg = mean(comp(peg)), comp_pla = mean(comp(pla)),
       deg_peg = mean(at(peg, runin + 182, "EGFR") - at(peg, runin, "EGFR")),
       deg_pla = mean(at(pla, runin + 182, "EGFR") - at(pla, runin, "EGFR")),
       gdep_peg = mean(at(peg, runin + 182, "GDEP") < 0.15), gdep_pla = mean(at(pla, runin + 182, "GDEP") < 0.15))
}

## Pegcetacoplan phase 2 DISCOVERY (Dixon 2023): 48 weeks
trial_peg_ph2 <- function(n = 600, seed = 24, runin = 730) {
  pop <- head(trial_pop(n, seed, runin, 0.3, incl = function(b) b$UPCR >= 1 & b$EGFR >= 30 & b$C3 < 90), 200)
  tt <- runin + c(0, 336)
  o <- sim_pop(pop, with_bg(function(r) peg_ev(336, runin), runin, NA), tt)
  list(u48 = mean(at(o, runin + 336, "UPCR")/at(o, runin, "UPCR")) - 1,
       c3fold = mean(at(o, runin + 336, "C3"))/mean(at(o, runin, "C3")),
       sc5 = mean(at(o, runin + 336, "SC5"))/mean(at(o, runin, "SC5")) - 1)
}

## Ruggenenti 2019 (EAGLE): eculizumab, sC5b-9 > 1000 ng/mL and proteinuria > 3.5 g/d
trial_eagle <- function(n = 4000, seed = 25, runin = 365) {
  incl <- function(b) b$SC5 > 1000 & b$UPCR > 3.5
  p1 <- trial_pop(round(n*0.4), seed, runin, 0.3, "C3G", incl)
  p2 <- trial_pop(round(n*0.6), seed + 1, runin, 0.3, "ICMPGN", incl)
  pop <- rbind(p1, p2); pop$ID <- seq_len(nrow(pop))
  if (nrow(pop) < 5) return(list(n = nrow(pop)))
  tt <- runin + c(0, 168)
  o <- sim_pop(pop, with_bg(function(r) ecu_ev(168, runin), runin, NA), tt)
  list(n = nrow(pop), du = median(at(o, runin + 168, "UPCR"))/median(at(o, runin, "UPCR")) - 1,
       sc5norm = mean(at(o, runin + 168, "SC5") < 244),
       dc3 = median(at(o, runin + 168, "C3")/at(o, runin, "C3")) - 1)
}

## Le Quintrec 2018: eculizumab, French registry, ~14 months
trial_lequintrec <- function(n = 600, seed = 26, runin = 730) {
  pop <- head(trial_pop(n, seed, runin, 0.85, incl = function(b) b$UPCR >= 1 & b$EGFR >= 15,
                        age = c(5, 65)), 300)
  tt <- runin + c(0, 426)
  o <- sim_pop(pop, with_bg(function(r) ecu_ev(426, runin), runin, NA), tt)
  ru <- at(o, runin + 426, "UPCR")/at(o, runin, "UPCR")
  re <- at(o, runin + 426, "EGFR")/at(o, runin, "EGFR")
  glob <- ru <= 0.5 & re >= 1.0
  part <- !glob & (ru <= 0.5 | re >= 1.2 | (ru <= 0.75 & re >= 0.9))
  list(global = mean(glob), partial = mean(part), none = mean(!glob & !part))
}

## ACCOLADE (Bomback 2025): avacopan vs placebo, 26 weeks
trial_accolade <- function(n = 600, seed = 27, runin = 730) {
  pop <- head(trial_pop(n, seed, runin, 0.4, incl = function(b) b$UPCR >= 1 & b$EGFR >= 30), 300)
  tt <- runin + c(0, 182)
  pla <- sim_pop(pop, with_bg(NULL, runin, NA), tt)
  ava <- sim_pop(pop, with_bg(function(r) ava_ev(182, runin), runin, NA), tt)
  r <- function(o) gm(at(o, runin + 182, "UPCR")/at(o, runin, "UPCR"))
  g <- function(o) mean(at(o, runin + 182, "GINF")/at(o, runin, "GINF"))
  list(ava = r(ava) - 1, pla = r(pla) - 1, ginf_ava = g(ava), ginf_pla = g(pla))
}

## Danicopan phase 2 (Nester 2022): 200 mg tid, 6 months; compare with iptacopan in same patients
trial_danicopan <- function(n = 600, seed = 28, runin = 730) {
  pop <- head(trial_pop(n, seed, runin, 0.4, incl = function(b) b$UPCR >= 1 & b$EGFR >= 30), 200)
  tt <- runin + c(0, 182, 182 + 1/3 - 1e-6)
  dan <- sim_pop(pop, with_bg(function(r) dan_ev(183, runin, 200), runin, NA), tt)
  ipt <- sim_pop(pop, with_bg(function(r) ipt_ev(183, runin), runin, NA), tt)
  r <- function(o) at(o, runin + 182, "UPCR")/at(o, runin, "UPCR")
  list(r30_dan = mean(r(dan) <= 0.7), r30_ipt = mean(r(ipt) <= 0.7),
       dan = gm(r(dan)) - 1, ipt = gm(r(ipt)) - 1,
       inh_trough = median(at(dan, runin + 182, "APINH")))
}

## Kidney transplantation (Zand 2014): recurrence and graft loss in patients who reached ESKD
trial_transplant <- function(n = 1500, seed = 29, years = 8) {
  pop <- c3g_population(n, seed, egfr_mean = 60, egfr_sd = 30, age = c(10, 55))
  pop$RAAS <- 1; pop$TX <- 0
  o <- sim_pop(pop, NULL, seq(0, 3650, 365))
  tE <- eskd_time(o)
  tx <- pop[is.finite(tE), ]
  tx$ID <- seq_len(nrow(tx)); tx$TX <- 1; tx$RAAS <- 1
  tx$GFRMAX <- 0.62*tx$GFRMAX                     # single kidney: allograft eGFR ~ 55-65
  tx$NEPH00 <- 0.95; tx$FIB00 <- 0.03
  tx$TOFF <- tE[is.finite(tE)]
  tt <- seq(0, 365*years, 30)
  tx_fn <- function(r) c(mmf_ev(365*years), ev(cmt = "PRDG", amt = 5, ii = 1, addl = 365*years - 1))
  o2 <- sim_pop(tx, tx_fn, tt)
  rec_t <- sapply(split(o2, o2$ID), function(d) { k <- which(d$GDEP > 0.3); if (length(k)) d$time[k[1]] else Inf })
  gf_t  <- sapply(split(o2, o2$ID), function(d) { k <- which(d$EGFR < 15); if (length(k)) d$time[k[1]] else Inf })
  rec <- is.finite(rec_t)
  list(n = nrow(tx), recur = mean(rec), med_rec = median(rec_t[rec])/30.44,
       gl_rec = mean(is.finite(gf_t[rec])))
}
