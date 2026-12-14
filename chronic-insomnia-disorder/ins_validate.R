##  Validation harness for the chronic insomnia QSP model
##  =====================================================
##  Rscript ins_validate.R
##
##  1. structural checks  - model builds; SOL + WASO + in-bed TST == TIB;
##                          the untreated arm is a genuine fixed point
##  2. phenotype table    - where each phenotype settles, against PSG norms
##                          and the pooled Phase-3 insomnia entry criteria
##  3. treatment anchors  - week-4 change from the MATCHED untreated control
##                          against the within-arm changes reported in trials
##  Writes ins_validation_anchors.csv and prints a pass/fail scorecard.

suppressPackageStartupMessages(library(mrgsolve))
source("ins_mrgsolve_model.R")

wk <- function(n, w) {
  d <- n[n$night >= (w*7 - 6) & n$night <= w*7, , drop = FALSE]
  c(SOL = mean(d$SOL), WASO = mean(d$WASO), TST = mean(d$TST), SE = mean(d$SE),
    ISI = mean(d$ISI), N3 = mean(d$N3), REM = mean(d$REM), NAW = mean(d$NAW),
    HANG = mean(d$HANG), TIB = mean(d$TIB))
}
run <- function(ph, weeks = 12, ev = NULL, cbti = NA_real_, par = list(),
                treat = list(), leadin = 150) {
  s <- ins_simulate(ph, weeks = weeks, param = par, treat = treat, events = ev,
                    cbti_start_day = cbti, leadin_days = leadin)
  list(sim = s, n = ins_nightly(s))
}
rows <- list()
add <- function(section, check, observed, model, hit)
  rows[[length(rows) + 1]] <<- data.frame(section, check, observed, model,
                                          verdict = if (hit) "HIT" else "MISS")
inrange <- function(x, lo, hi) (x >= lo && x <= hi)

## ---------------------------------------------------------------- 1. structure
cat("== 1. structural ==\n")
base <- run("chronic_insomnia", weeks = 12)
nb <- base$n
mb <- max(abs(nb$SOL + nb$WASO + nb$TST - nb$TIB))
cat(sprintf("  max |SOL + WASO + TST - TIB| over 84 nights: %.3g min\n", mb))
add("structure", "sleep-time accounting closes (max |SOL+WASO+TST-TIB|)",
    "< 0.5 min", sprintf("%.2g min", mb), mb < 0.5)

long <- run("chronic_insomnia", weeks = 104)
a <- wk(long$n, 12); b <- wk(long$n, 104)
drift <- max(abs(c(a["SOL"] - b["SOL"], a["WASO"] - b["WASO"], a["ISI"] - b["ISI"])))
cat(sprintf("  untreated drift, week 12 -> week 104: SOL %.1f->%.1f  WASO %.1f->%.1f  ISI %.1f->%.1f\n",
            a["SOL"], b["SOL"], a["WASO"], b["WASO"], a["ISI"], b["ISI"]))
add("structure", "untreated arm is stationary (week 12 vs week 104)",
    "< 5 units", sprintf("%.1f", drift), drift < 5)

li <- sapply(c(100, 150, 300), function(L)
  wk(run("chronic_insomnia", weeks = 4, leadin = L)$n, 4)["ISI"])
cat(sprintf("  ISI after a 100 / 150 / 300-day lead-in: %.1f / %.1f / %.1f\n", li[1], li[2], li[3]))
add("structure", "baseline independent of lead-in length (ISI, 100-300 d)",
    "< 1.5 ISI spread", sprintf("%.2f", diff(range(li))), diff(range(li)) < 1.5)

## -------------------------------------------------------------- 2. phenotypes
cat("\n== 2. phenotypes (week 12) ==\n")
phen <- c("good_sleeper", "chronic_insomnia", "severe_insomnia", "sleep_onset",
          "sleep_maintenance", "elderly", "comorbid_depression", "delayed_phase",
          "shift_worker")
ptab <- t(sapply(phen, function(p) wk(run(p)$n, 12)))
print(round(ptab[, c("SOL","WASO","TST","SE","ISI","N3","REM","NAW")], 1))

g <- ptab["good_sleeper", ]; ci <- ptab["chronic_insomnia", ]
add("phenotype", "good sleeper: sleep efficiency (normal PSG 90-95 %)",
    "90-95 %", sprintf("%.1f %%", g["SE"]), inrange(g["SE"], 89, 96))
add("phenotype", "good sleeper: WASO (normal 20-40 min)",
    "20-40 min", sprintf("%.0f", g["WASO"]), inrange(g["WASO"], 15, 45))
add("phenotype", "good sleeper: SOL (normal 10-20 min)",
    "10-20 min", sprintf("%.0f", g["SOL"]), inrange(g["SOL"], 8, 25))
add("phenotype", "good sleeper: awakenings/night (normal 2-5)",
    "2-5", sprintf("%.1f", g["NAW"]), inrange(g["NAW"], 1.5, 6))
add("phenotype", "chronic insomnia: WASO at entry (Phase-3 pooled 90-120 min)",
    "90-120 min", sprintf("%.0f", ci["WASO"]), inrange(ci["WASO"], 85, 125))
add("phenotype", "chronic insomnia: TST at entry (360-400 min)",
    "360-400 min", sprintf("%.0f", ci["TST"]), inrange(ci["TST"], 355, 405))
add("phenotype", "chronic insomnia: SE at entry (70-78 %)",
    "70-78 %", sprintf("%.1f", ci["SE"]), inrange(ci["SE"], 69, 79))
add("phenotype", "chronic insomnia: ISI at entry (17-21)",
    "17-21", sprintf("%.1f", ci["ISI"]), inrange(ci["ISI"], 16.5, 21.5))
add("phenotype", "chronic insomnia: LPS at entry (45-65 min)",
    "45-65 min", sprintf("%.0f", ci["SOL"]), inrange(ci["SOL"], 45, 65))
add("phenotype", "severe insomnia is worse than chronic on ISI",
    "> chronic", sprintf("%.1f vs %.1f", ptab["severe_insomnia","ISI"], ci["ISI"]),
    ptab["severe_insomnia","ISI"] > ci["ISI"])
add("phenotype", "sleep-onset type: latency-dominant (SOL > WASO)",
    "SOL > WASO", sprintf("%.0f vs %.0f", ptab["sleep_onset","SOL"], ptab["sleep_onset","WASO"]),
    ptab["sleep_onset","SOL"] > ptab["sleep_onset","WASO"])
add("phenotype", "maintenance type: WASO-dominant (WASO > 3x SOL)",
    "WASO > 3x SOL", sprintf("%.0f vs %.0f", ptab["sleep_maintenance","WASO"], ptab["sleep_maintenance","SOL"]),
    ptab["sleep_maintenance","WASO"] > 3*ptab["sleep_maintenance","SOL"])
add("phenotype", "elderly: N3 is about 40 % of the young value",
    "30-55 %", sprintf("%.0f %%", 100*ptab["elderly","N3"]/g["N3"]),
    inrange(100*ptab["elderly","N3"]/g["N3"], 30, 55))
add("phenotype", "delayed phase: long latency with little WASO",
    "SOL > 90, WASO < 60", sprintf("SOL %.0f WASO %.0f", ptab["delayed_phase","SOL"], ptab["delayed_phase","WASO"]),
    ptab["delayed_phase","SOL"] > 90 && ptab["delayed_phase","WASO"] < 60)

## --------------------------------------------------------------- 3. treatment
cat("\n== 3. treatment anchors (week 4, change from matched untreated control) ==\n")
D <- 84
arms <- list(
  list(k="zolpidem 10 mg",      ph="chronic_insomnia",   ev=ev_nightly("ZOLD",10,D), ctl="chronic_insomnia"),
  list(k="eszopiclone 3 mg",    ph="chronic_insomnia",   ev=ev_nightly("ESZD",3,D),  ctl="chronic_insomnia"),
  list(k="suvorexant 20 mg",    ph="chronic_insomnia",   ev=ev_nightly("SUVD",20,D), ctl="chronic_insomnia"),
  list(k="lemborexant 10 mg",   ph="chronic_insomnia",   ev=ev_nightly("LEMD",10,D), ctl="chronic_insomnia"),
  list(k="daridorexant 50 mg",  ph="chronic_insomnia",   ev=ev_nightly("DARD",50,D), ctl="chronic_insomnia"),
  list(k="daridorexant 25 mg",  ph="chronic_insomnia",   ev=ev_nightly("DARD",25,D), ctl="chronic_insomnia"),
  list(k="ramelteon 8 mg",      ph="chronic_insomnia",   ev=ev_nightly("RAMD",8,D),  ctl="chronic_insomnia"),
  list(k="melatonin 2 mg",      ph="elderly",            ev=ev_nightly("MELD",2,D,bedhour=21), ctl="elderly"),
  list(k="doxepin 6 mg",        ph="sleep_maintenance",  ev=ev_nightly("DOXD",6,D),  ctl="sleep_maintenance"),
  list(k="trazodone 50 mg",     ph="chronic_insomnia",   ev=ev_nightly("TRZD",50,D), ctl="chronic_insomnia"),
  list(k="caffeine 200 mg 16h", ph="chronic_insomnia",   ev=ev_daily("CAFD",200,D,hour=16), ctl="chronic_insomnia"),
  list(k="alcohol 40 g",        ph="chronic_insomnia",   ev=ev_nightly("ETHD",40,D), ctl="chronic_insomnia"),
  list(k="CBT-I",               ph="chronic_insomnia",   ev=NULL, cbti=1, ctl="chronic_insomnia")
)
ctls <- list()
for (p in unique(sapply(arms, `[[`, "ctl"))) ctls[[p]] <- wk(run(p)$n, 4)
delta <- list()
for (a in arms) {
  r <- wk(run(a$ph, ev = a$ev, cbti = if (is.null(a$cbti)) NA_real_ else a$cbti)$n, 4)
  d <- r - ctls[[a$ctl]]
  delta[[a$k]] <- d
  cat(sprintf("  %-20s dSOL %6.1f  dWASO %6.1f  dTST %6.1f  dISI %5.1f  (N3 %5.1f REM %6.1f)\n",
              a$k, d["SOL"], d["WASO"], d["TST"], d["ISI"], r["N3"], r["REM"]))
}
## Trial anchors are WITHIN-ARM changes from baseline, because the model has no
## placebo response; placebo-subtracted deltas are roughly half of these.
tg <- function(k, var, lo, hi, lab) add("treatment", paste0(k, ": ", lab),
     sprintf("%s to %s", lo, hi), sprintf("%.0f", delta[[k]][var]),
     inrange(delta[[k]][var], lo, hi))
tg("zolpidem 10 mg","SOL",-45,-10,"latency (trials -25 to -35)")
tg("zolpidem 10 mg","WASO",-90,-30,"WASO (trials -40 to -60)")
tg("zolpidem 10 mg","TST",30,110,"TST (trials +50 to +80)")
tg("eszopiclone 3 mg","WASO",-90,-30,"WASO (trials -40 to -60)")
tg("suvorexant 20 mg","WASO",-90,-25,"WASO (trials -35 to -55)")
tg("lemborexant 10 mg","SOL",-45,-10,"latency (SUNRISE-1 -25 to -35)")
tg("daridorexant 50 mg","WASO",-90,-25,"WASO (Mignot 2022 -40 to -50)")
add("treatment", "daridorexant: 50 mg is better than 25 mg on WASO",
    "50 < 25", sprintf("%.0f vs %.0f", delta[["daridorexant 50 mg"]]["WASO"],
                       delta[["daridorexant 25 mg"]]["WASO"]),
    delta[["daridorexant 50 mg"]]["WASO"] < delta[["daridorexant 25 mg"]]["WASO"])
tg("ramelteon 8 mg","SOL",-30,-3,"latency (trials -9 to -16)")
add("treatment", "ramelteon: little or no WASO effect (|dWASO| < 25 min)",
    "|dWASO| < 25", sprintf("%.0f", delta[["ramelteon 8 mg"]]["WASO"]),
    abs(delta[["ramelteon 8 mg"]]["WASO"]) < 25)
add("treatment", "melatonin (elderly): shortens latency",
    "dSOL < 0", sprintf("%.0f", delta[["melatonin 2 mg"]]["SOL"]),
    delta[["melatonin 2 mg"]]["SOL"] < 0)
add("treatment", "melatonin (elderly): no objective WASO effect",
    "|dWASO| < 25", sprintf("%.0f", delta[["melatonin 2 mg"]]["WASO"]),
    abs(delta[["melatonin 2 mg"]]["WASO"]) < 25)
tg("doxepin 6 mg","WASO",-70,-15,"WASO (Krystal 2010 -20 to -35)")
add("treatment", "doxepin 6 mg: latency effect smaller than its WASO effect",
    "|dSOL| < |dWASO|", sprintf("%.0f vs %.0f", delta[["doxepin 6 mg"]]["SOL"],
                                delta[["doxepin 6 mg"]]["WASO"]),
    abs(delta[["doxepin 6 mg"]]["SOL"]) < abs(delta[["doxepin 6 mg"]]["WASO"]))
add("treatment", "caffeine at 16:00 lengthens latency and costs TST",
    "dSOL > 0, dTST < 0", sprintf("dSOL %.0f dTST %.0f", delta[["caffeine 200 mg 16h"]]["SOL"],
                                  delta[["caffeine 200 mg 16h"]]["TST"]),
    delta[["caffeine 200 mg 16h"]]["SOL"] > 0 && delta[["caffeine 200 mg 16h"]]["TST"] < 0)
add("treatment", "alcohol: shorter latency but more WASO",
    "dSOL < 0, dWASO > 0", sprintf("dSOL %.0f dWASO %.0f", delta[["alcohol 40 g"]]["SOL"],
                                   delta[["alcohol 40 g"]]["WASO"]),
    delta[["alcohol 40 g"]]["SOL"] < 0 && delta[["alcohol 40 g"]]["WASO"] > 0)
add("treatment", "CBT-I: ISI change at week 4 (trials -7 to -11)",
    "-6 to -13", sprintf("%.1f", delta[["CBT-I"]]["ISI"]),
    inrange(delta[["CBT-I"]]["ISI"], -13, -6))

## sleep architecture
arch <- wk(run("chronic_insomnia", ev = ev_nightly("DARD", 50, D))$n, 4)
archz <- wk(run("chronic_insomnia", ev = ev_nightly("ZOLD", 10, D))$n, 4)
archt <- wk(run("chronic_insomnia", ev = ev_nightly("TRZD", 50, D))$n, 4)
arche <- wk(run("chronic_insomnia", ev = ev_nightly("ETHD", 40, D))$n, 4)
ctl <- ctls[["chronic_insomnia"]]
add("architecture", "DORA raises REM (% of TST) above untreated", "higher",
    sprintf("%.0f%% vs %.0f%%", 100*arch["REM"]/arch["TST"], 100*ctl["REM"]/ctl["TST"]),
    arch["REM"]/arch["TST"] > ctl["REM"]/ctl["TST"])
add("architecture", "zolpidem lowers the N3 fraction", "lower",
    sprintf("%.0f%% vs %.0f%%", 100*archz["N3"]/archz["TST"], 100*ctl["N3"]/ctl["TST"]),
    archz["N3"]/archz["TST"] < ctl["N3"]/ctl["TST"])
add("architecture", "trazodone raises the N3 fraction", "higher",
    sprintf("%.0f%% vs %.0f%%", 100*archt["N3"]/archt["TST"], 100*ctl["N3"]/ctl["TST"]),
    archt["N3"]/archt["TST"] > ctl["N3"]/ctl["TST"])
add("architecture", "ethanol suppresses REM", "lower",
    sprintf("%.0f%% vs %.0f%%", 100*arche["REM"]/arche["TST"], 100*ctl["REM"]/ctl["TST"]),
    arche["REM"]/arche["TST"] < ctl["REM"]/ctl["TST"])

## persistence: the model's headline claim
z  <- run("chronic_insomnia", ev = ev_nightly("ZOLD", 10, 28))$n
cb <- run("chronic_insomnia", cbti = 1)$n
u  <- base$n
add("persistence", "zolpidem and CBT-I have a similar ISI benefit at week 4",
    "within 4 ISI points", sprintf("%.1f vs %.1f", wk(z,4)["ISI"], wk(cb,4)["ISI"]),
    abs(wk(z,4)["ISI"] - wk(cb,4)["ISI"]) < 4)
add("persistence", "CBT-I benefit persists to week 12 with nothing being taken",
    "ISI < 10", sprintf("%.1f", wk(cb,12)["ISI"]), wk(cb,12)["ISI"] < 10)
add("persistence", "zolpidem stopped at week 4: no benefit left at week 12",
    ">= untreated", sprintf("%.1f vs %.1f", wk(z,12)["ISI"], wk(u,12)["ISI"]),
    wk(z,12)["ISI"] >= wk(u,12)["ISI"] - 0.5)

out <- do.call(rbind, rows)
write.csv(out, "ins_validation_anchors.csv", row.names = FALSE)
cat(sprintf("\n==== %d / %d checks pass ====\n", sum(out$verdict == "HIT"), nrow(out)))
print(out[out$verdict == "MISS", c("section","check","observed","model")], row.names = FALSE)
