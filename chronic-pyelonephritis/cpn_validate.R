## ============================================================================
##  Chronic pyelonephritis QSP — validation suite (v2, 2026-12-15)
##      Rscript cpn_validate.R
##  Writes cpn_validation_results.csv and exits 1 if a structural check fails.
## ============================================================================
suppressPackageStartupMessages({
  library(mrgsolve)
  library(dplyr)
})
source("cpn_mrgsolve_model.R")

RES <- list()
chk <- function(id, area, what, value, pass, target = "") {
  RES[[length(RES) + 1]] <<- data.frame(id = id, area = area, check = what,
    target = as.character(target), value = as.character(value), pass = isTRUE(pass))
  cat(sprintf("%-5s %-4s %-62s %-26s %s\n", id, area, substr(what, 1, 62),
              substr(as.character(value), 1, 26), ifelse(isTRUE(pass), "PASS", "FAIL")))
}
near <- function(x, lo, hi) is.finite(x) && x >= lo && x <= hi

sel_states <- setdiff(names(init(mod)), c("SURV", "CUMEP"))

## ---------------------------------------------------------------------------
## Structural
## ---------------------------------------------------------------------------
chk("S1", "str", "model compiles and has 28 compartments", length(init(mod)),
    length(init(mod)) == 28, "28")

h <- as.data.frame(mrgsim(mod, end = 365 * 50, delta = 365, obsonly = TRUE))
drift <- max(abs(unlist(h[nrow(h), sel_states]) - unlist(h[1, sel_states])))
chk("S2", "str", "uninfected kidney is an exact fixed point over 50 years",
    signif(drift, 3), drift < 1e-6, "< 1e-6")

chk("S3", "str", "a sterile bladder/kidney never regrows bacteria (50 y)",
    sprintf("BB %.2f BK %.2f", h$BB[nrow(h)], h$BK[nrow(h)]),
    h$BB[nrow(h)] <= -2 + 1e-9 && h$BK[nrow(h)] <= -2 + 1e-9, "both at -2")

hv <- as.data.frame(mrgsim(setp(mod, VURG = 4, DIAB = 1, OBSTR = 1),
                           end = 365 * 20, delta = 365, obsonly = TRUE))
dv <- max(abs(unlist(hv[nrow(hv), sel_states]) - unlist(hv[1, sel_states])))
chk("S4", "str", "fixed point holds with VUR grade IV, diabetes and obstruction",
    signif(dv, 3), dv < 1e-6, "< 1e-6")

## init() must be honoured (v1 overrode it in $MAIN)
i0 <- as.data.frame(mrgsim(init(mod, BB = 5.5), end = 0, delta = 1, obsonly = TRUE))
chk("S5", "str", "an explicit init() is not overwritten by $MAIN",
    round(i0$BB[1], 2), abs(i0$BB[1] - 5.5) < 1e-9, "5.5")

code <- paste(readLines("cpn_mrgsolve_model.R"), collapse = "\n")
cap <- sub("^.*\\$CAPTURE", "", code); cap <- sub("'.*$", "", cap)
bad <- intersect(names(init(mod)), strsplit(gsub("[^A-Za-z0-9_ ]", " ", cap), " +")[[1]])
chk("S6", "str", "no compartment appears in $CAPTURE", length(bad), length(bad) == 0, "0")

st <- presenting_state(mod, lead = 2)
scn <- run_all(lead = 2, end = 730, delta = 1)
chk("S7", "str", "every scenario runs to 730 d with finite states",
    sum(!is.finite(as.matrix(scn[, sel_states]))), all(is.finite(as.matrix(scn[, sel_states]))), "0 non-finite")

mono <- scn %>% group_by(scenario) %>% summarise(m = min(diff(SCAR)), .groups = "drop")
chk("S8", "str", "scar is monotone non-decreasing in every scenario",
    signif(min(mono$m), 3), min(mono$m) >= -1e-10, ">= 0")

fmmono <- scn %>% group_by(scenario) %>% summarise(m = max(diff(FM)), .groups = "drop")
chk("S9", "str", "functional nephron mass never increases",
    signif(max(fmmono$m), 3), max(fmmono$m) <= 1e-10, "<= 0")

chk("S10", "str", "collagen stays below its cap and scar below SCARMX",
    sprintf("COL %.2f SCAR %.2f", max(scn$COL), max(scn$SCAR)),
    max(scn$COL) <= as.list(param(mod))$COLMX + 1e-6 &&
    max(scn$SCAR) <= as.list(param(mod))$SCARMX + 1e-6, "within caps")

chk("S11", "str", "no negative state in any scenario",
    signif(min(scn$BIO, scn$NEU, scn$MAC, scn$FM, scn$UPR, scn$RES, scn$IMM), 3),
    min(scn$BIO, scn$NEU, scn$MAC, scn$FM, scn$UPR, scn$RES, scn$IMM) >= -1e-8, ">= 0")

untreated <- scn %>% filter(grepl("^1 ", scenario))
chk("S12", "str", "the untreated arm is never exposed to drug",
    max(untreated$PLASC, untreated$PLAST, untreated$URINN),
    max(untreated$PLASC, untreated$PLAST, untreated$URINN) == 0, "0 mg/L")

## growth rate: immunity and drug switched off, the parenchymal burden must
## rise at exactly MUK / ln(10) log10 per day while far from carrying capacity
g <- as.data.frame(mrgsim(init(setp(mod, KINN = 0, KNK = 0, KMK = 0, KADK = 0,
                                    KASC = 0, KREL = 0), BK = 1),
                          end = 1, delta = 0.25, obsonly = TRUE))
rate <- (g$BK[g$time == 0.25] - g$BK[g$time == 0]) / 0.25
chk("S13", "str", "log10 growth equals mu/ln(10) (time-unit consistency)",
    round(rate, 4), abs(rate - as.list(param(mod))$MUK / log(10)) < 0.02,
    round(as.list(param(mod))$MUK / log(10), 3))

s_pre <- run_scn(setp(mod, VURG = 4), ev_none(), end = 120, delta = 1, init_state = st)
s_srg <- run_scn(setp(mod, VURG = 4, TSURG = 1), ev_none(), end = 120, delta = 1, init_state = st)
chk("S14", "str", "antireflux surgery lowers the recurrence hazard",
    sprintf("%.1f%% -> %.1f%%", 100 * (1 - min(as.data.frame(s_pre)$SURV)),
            100 * (1 - min(as.data.frame(s_srg)$SURV))),
    min(as.data.frame(s_srg)$SURV) > min(as.data.frame(s_pre)$SURV), "lower")

rr <- as.data.frame(run_scn(mod, ppx_tmp(40, 0, 180), end = 2000, delta = 10,
                            init_state = st))
chk("S15", "str", "selected resistance reverts after prophylaxis stops",
    sprintf("peak %.2f -> %.3f", max(rr$RES), rr$RES[nrow(rr)]),
    max(rr$RES) > 5 * as.list(param(mod))$RES0 &&
    rr$RES[nrow(rr)] < 1.5 * as.list(param(mod))$RES0, "rises then reverts to RES0")

## ---------------------------------------------------------------------------
## Pharmacokinetics
## ---------------------------------------------------------------------------
pk <- as.data.frame(mrgsim(mod, events = dose_cipro(500, 2, 0, 7), end = 8,
                           delta = 0.005, obsonly = TRUE))
ss <- pk[pk$time >= 6 & pk$time <= 6.5, ]
cmax <- max(ss$PLASC); ctr <- min(pk$PLASC[pk$time >= 6.4 & pk$time <= 6.5])
auc <- sum(pk$PLASC[pk$time >= 6 & pk$time < 7]) * 0.005 * 24   # mg*h/L per 24 h
chk("P1", "pk", "ciprofloxacin 500 mg bid Cmax,ss (obs 2.1-3.0 mg/L)",
    round(cmax, 2), near(cmax, 2.0, 3.0), "2.1-3.0")
chk("P2", "pk", "ciprofloxacin AUC0-24,ss (obs 23-33 mg*h/L)",
    round(auc, 1), near(auc, 23, 33), "23-33")
dec <- pk[pk$time >= 6.1 & pk$time <= 6.5, ]
thalf <- log(2) / (-coef(lm(log(dec$PLASC) ~ dec$time))[2]) * 24
chk("P3", "pk", "ciprofloxacin apparent half-life (obs 3-6 h)", round(thalf, 1),
    near(thalf, 3, 6), "3-6 h")
chk("P4", "pk", "ciprofloxacin urinary concentration (obs 100-400 mg/L)",
    round(max(ss$URINC)), near(max(ss$URINC), 100, 400), "100-400")
chk("P5", "pk", "kidney tissue:plasma ratio of free ciprofloxacin",
    round(max(ss$TISSC) / cmax, 2),
    near(max(ss$TISSC) / cmax, 1.8, 2.5), "KPCIP*FUCIP = 2.1")

pt <- as.data.frame(mrgsim(mod, events = dose_tmp(160, 2, 0, 7), end = 8,
                           delta = 0.005, obsonly = TRUE))
sst <- pt[pt$time >= 6 & pt$time <= 6.5, ]
chk("P6", "pk", "trimethoprim 160 mg bid Cmax,ss (obs 1.5-2.5 mg/L)",
    round(max(sst$PLAST), 2), near(max(sst$PLAST), 1.5, 2.5), "1.5-2.5")
dect <- pt[pt$time >= 6.2 & pt$time <= 6.5, ]
th_t <- log(2) / (-coef(lm(log(dect$PLAST) ~ dect$time))[2]) * 24
chk("P7", "pk", "trimethoprim half-life (obs 8-12 h)", round(th_t, 1),
    near(th_t, 8, 14), "8-14 h")
chk("P8", "pk", "trimethoprim urinary concentration (obs 30-200 mg/L)",
    round(max(sst$URINT)), near(max(sst$URINT), 30, 200), "30-200")

pn <- as.data.frame(mrgsim(mod, events = ppx_nitro(100, 0, 3), end = 3,
                           delta = 0.01, obsonly = TRUE))
chk("P9", "pk", "nitrofurantoin urinary concentration (obs 30-200 mg/L)",
    round(max(pn$URINN)), near(max(pn$URINN), 30, 200), "30-200")

pk2 <- as.data.frame(mrgsim(mod, events = dose_cipro(250, 2, 0, 7), end = 8,
                            delta = 0.01, obsonly = TRUE))
ratio <- max(pk2$PLASC[pk2$time >= 6]) / max(pk$PLASC[pk$time >= 6])
chk("P10", "pk", "dose proportionality 250 vs 500 mg", round(ratio, 2),
    abs(ratio - 0.5) < 0.03, "0.50")
auc_pred <- 0.70 * 1000 / 720 * 24
chk("P11", "pk", "bioavailability applied exactly once (AUC = F*D/CL)",
    sprintf("%.1f vs %.1f", auc, auc_pred), abs(auc - auc_pred) / auc_pred < 0.05,
    "within 5 %")

## ---------------------------------------------------------------------------
## Clinical behaviour
## ---------------------------------------------------------------------------
get <- function(n) scn %>% filter(grepl(paste0("^", n, " "), scenario))
u <- get(1); c7 <- get(2); c14 <- get(3); t14 <- get(4); tR <- get(5)
late <- get(6); nppx <- get(7); tppx <- get(8); v4 <- get(9); v4p <- get(10)
v4s <- get(11); ace <- get(12)

chk("C1", "clin", "untreated acute pyelonephritis: CRP peak 100-250 mg/L",
    round(max(u$CRP)), near(max(u$CRP), 100, 250), "100-250")
chk("C2", "clin", "untreated fever lasts at least 5 days",
    sum(u$FEVER), sum(u$FEVER) >= 5, ">= 5 d")
fd <- sum(c7$FEVER)
chk("C3", "clin", "ciprofloxacin: afebrile within 72 h", fd, fd <= 3, "<= 3 d")
chk("C4", "clin", "ciprofloxacin 7 d eradicates the kidney by day 7",
    ifelse(any(c7$ERAD > 0.5), min(c7$time[c7$ERAD > 0.5]), "never"),
    any(c7$ERAD > 0.5) && min(c7$time[c7$ERAD > 0.5]) <= 7, "<= 7 d")
chk("C5", "clin", "TMP-SMX eradicates a susceptible strain",
    ifelse(any(t14$ERAD > 0.5), min(t14$time[t14$ERAD > 0.5]), "never"),
    any(t14$ERAD > 0.5), "yes")
chk("C6", "clin", "TMP-SMX fails against a resistant strain (no eradication on therapy)",
    ifelse(any(tR$ERAD[tR$time <= 14] > 0.5), "eradicated", "not eradicated"),
    !any(tR$ERAD[tR$time <= 14] > 0.5), "not eradicated")
s7 <- max(c7$SCAR); sl <- max(late$SCAR)
chk("C7", "clin", "a 4-day delay in therapy increases scarring",
    sprintf("%.1f%% -> %.1f%%", 100 * s7, 100 * sl), sl > s7 * 1.5, "more scar")
chk("C8", "clin", "14 days is not better than 7 days (Sandberg 2012)",
    sprintf("%.2f%% vs %.2f%%", 100 * max(c14$SCAR), 100 * s7),
    abs(max(c14$SCAR) - s7) < 0.01, "equal within 1 % cortex")
chk("C9", "clin", "resistant-strain failure leaves more scar than a cured episode",
    sprintf("%.1f%% vs %.1f%%", 100 * max(tR$SCAR), 100 * s7),
    max(tR$SCAR) > s7, "more scar")
rec <- function(d) 100 * (1 - min(d$SURV))
chk("C10", "clin", "VUR grade IV raises the 2-year recurrence risk",
    sprintf("%.1f%% vs %.1f%%", rec(v4), rec(c7)), rec(v4) > rec(c7), "higher")
chk("C11", "clin", "prophylaxis lowers recurrence in reflux",
    sprintf("%.1f%% -> %.1f%%", rec(v4), rec(v4p)), rec(v4p) < rec(v4), "lower")
chk("C12", "clin", "ureteric reimplantation lowers recurrence in reflux",
    sprintf("%.1f%% -> %.1f%%", rec(v4), rec(v4s)), rec(v4s) < rec(v4), "lower")
chk("C13", "clin", "nitrofurantoin prophylaxis lowers recurrence",
    sprintf("%.1f%% -> %.1f%%", rec(c7), rec(nppx)), rec(nppx) < rec(c7), "lower")
chk("C14", "clin", "prophylaxis selects resistance (RIVUR direction)",
    sprintf("%.0f%% vs %.0f%%", 100 * max(tppx$RES), 100 * max(c7$RES)),
    max(tppx$RES) > 3 * max(c7$RES), "higher on prophylaxis")
chk("C15", "clin", "pyuria during the acute episode (> 50 WBC/HPF)",
    round(max(u$PYU)), max(u$PYU) > 50, "> 50/HPF")
chk("C16", "clin", "GFR falls acutely then recovers after eradication",
    sprintf("nadir %.0f -> %.0f", min(c7$GFR[c7$time <= 14]), c7$GFR[c7$time == 60]),
    min(c7$GFR[c7$time <= 14]) < 90 && c7$GFR[c7$time == 60] > 95, "recovers")
chk("C17", "clin", "ACE inhibition lowers MAP and proteinuria",
    sprintf("MAP %.0f vs %.0f", min(ace$MAP), min(c7$MAP)),
    min(ace$MAP) < min(c7$MAP) - 5, "lower")

prog <- run_progression(scar = 0.5, years = 20, delta = 30)
esk <- prog %>% group_by(arm) %>%
  summarise(t_eskd = ifelse(any(GFR < 15), min(time[GFR < 15]) / 365, NA),
            slope = (first(GFR) - GFR[which.min(abs(time - 3650))]) / 10, .groups = "drop")
no_a <- esk$slope[esk$arm == "no RAAS blockade"]; a <- esk$slope[esk$arm == "ACE inhibitor"]
chk("C18", "clin", "reflux nephropathy with 50 % scar: GFR slope 3-8 mL/min/year",
    round(no_a, 1), near(no_a, 3, 8), "3-8")
chk("C19", "clin", "ACE inhibition slows the GFR slope by 25-60 %",
    sprintf("%.0f %%", 100 * (1 - a / no_a)), near(100 * (1 - a / no_a), 25, 60), "25-60 %")
obs_run <- as.data.frame(run_scn(setp(mod, OBSTR = 1), dose_cipro(500, 2, 0, 14),
                                 end = 120, delta = 1, init_state = st))
chk("C20", "clin", "obstructed pyelonephritis is not cured by antibiotics alone",
    ifelse(any(obs_run$ERAD > 0.5), "eradicated", "persistent"),
    !any(obs_run$ERAD > 0.5), "persistent")

## ---------------------------------------------------------------------------
## Trial replication (from cpn_vp.R, if its results are present)
## ---------------------------------------------------------------------------
if (file.exists("cpn_vp_results.csv")) {
  vp <- read.csv("cpn_vp_results.csv")
  for (i in seq_len(nrow(vp))) {
    r <- vp[i, ]
    chk(paste0("T", i), ifelse(r$fitted, "fit", "hold"),
        substr(paste(r$trial, "-", r$endpoint), 1, 62),
        sprintf("%.1f vs %.1f", r$pred, r$obs),
        is.finite(r$ratio) && r$ratio >= 0.667 && r$ratio <= 1.5,
        sprintf("%.1f", r$obs))
  }
} else {
  cat("cpn_vp_results.csv not found - run Rscript cpn_vp.R first\n")
}

out <- bind_rows(RES)
write.csv(out, "cpn_validation_results.csv", row.names = FALSE)
cat(sprintf("\n%d/%d checks pass\n", sum(out$pass), nrow(out)))
fail_str <- out %>% filter(!pass, area %in% c("str", "pk"))
if (nrow(fail_str)) { cat("structural/PK failures:\n"); print(fail_str[, c("id", "check")]); quit(status = 1) }
