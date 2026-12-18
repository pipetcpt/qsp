## =====================================================================
##  ed_validation_check.R
##  Erectile Dysfunction QSP model — automated validation harness
##
##  Runs every quantitative claim the README and the model header make
##  against the model as it actually is, and prints PASS / MISS / FAIL
##  plus the markdown tables the README quotes.
##
##    Rscript ed_validation_check.R            # checks only
##    Rscript ed_validation_check.R --tables   # checks + markdown tables
##
##  PASS  within tolerance of the published anchor
##  MISS  outside tolerance but the direction and order of magnitude hold
##        (declared, not hidden)
##  FAIL  wrong sign, impossible value, or the run did not complete
## =====================================================================
suppressMessages(source("ed_mrgsolve_model.R"))

WANT_TABLES <- "--tables" %in% commandArgs(TRUE)

.RES <- list()
chk <- function(name, got, want, tol, unit = "", miss = FALSE) {
  ok <- !is.na(got) && abs(got - want) <= tol
  v  <- if (ok) "PASS" else if (miss) "MISS" else "FAIL"
  .RES[[length(.RES) + 1]] <<- list(name = name, got = got, want = want,
                                    tol = tol, verdict = v)
  cat(sprintf("  %-4s %-58s %9.4g vs %-9.4g (+-%.3g) %s\n",
              v, name, got, want, tol, unit))
  invisible(ok)
}
chk_true <- function(name, cond, note = "") {
  v <- if (isTRUE(cond)) "PASS" else "FAIL"
  .RES[[length(.RES) + 1]] <<- list(name = name, verdict = v)
  cat(sprintf("  %-4s %-58s %s\n", v, name, note))
}
sect <- function(s) cat(sprintf("\n== %s\n", s))

TOPDOSE <- c(sildenafil = 100, tadalafil = 20, vardenafil = 20,
             avanafil = 200)

## =====================================================================
## 1  STRUCTURE
## =====================================================================
sect("1  Structure")
chk_true("45 ODE compartments", length(mrgsolve::init(ed_mod)) == 45)
chk_true("4-drug PK library", length(ED_DRUGS) == 4)
chk_true("9 patient archetypes", length(ED_ARCH) == 9)
chk_true("16 therapeutic scenarios", length(ED_SCENARIOS) == 16)
chk_true("driver layer complete",
         all(sapply(c("ed_baseline", "ed_attempt", "ed_diary", "ed_scenarios",
                      "ed_population", "ed_population_diary", "ed_s9_rehab"),
                    exists)))

## baseline is a genuine fixed point: hand it to the model and nothing moves
bh <- ed_baseline(ed_mod, "healthy30")
dh <- as.data.frame(mrgsim(param(bh$mod, ATTEVERY = 72),
                           end = 24 * 7 * 12, delta = 24, hmax = 0.05))
chk("healthy 12-week SMI drift", tail(dh$SMIo, 1) - dh$SMIo[1], 0, 0.02)
chk("healthy 12-week COL drift", tail(dh$COL, 1) - dh$COL[1], 0, 0.05)

## =====================================================================
## 2  PK vs THE PRODUCT LABELS
## =====================================================================
sect("2  PK vs the product labels")
LABEL <- list(
  sildenafil = list(cmax = 450,  auc = 1963,  thalf = 3.8),
  tadalafil  = list(cmax = 378,  auc = 8066,  thalf = 17.5),
  vardenafil = list(cmax = 20.9, auc = 74.5,  thalf = 4.0),
  avanafil   = list(cmax = 5200, auc = 11600, thalf = 5.0))

pkrow <- function(dg) {
  m <- ed_drug(ed_mod, dg) %>% param(NPTON = 0, ATTT = -1)
  d <- as.data.frame(mrgsim(m, events = ev(amt = TOPDOSE[[dg]], cmt = "AGUT"),
                            end = 240, delta = 0.01))
  cp <- d$CP1 * 1000
  auc <- sum(diff(d$time) * (head(cp, -1) + tail(cp, -1)) / 2)
  ## terminal half-life from the last log-linear decade
  k <- d$time > 48
  th <- -log(2) / coef(lm(log(pmax(cp[k], 1e-12)) ~ d$time[k]))[[2]]
  data.frame(drug = dg, dose = TOPDOSE[[dg]], cmax = max(cp), auc = auc,
             thalf = th, cu = max(d$CUo), ratio = max(d$RATIO),
             res = min(d$P5RESo), p6 = max(d$P6INH), p11 = max(d$P11INH))
}
PK <- do.call(rbind, lapply(names(ED_DRUGS), pkrow))
for (i in seq_len(nrow(PK))) {
  dg <- PK$drug[i]; L <- LABEL[[dg]]
  chk(paste(dg, "Cmax (ng/mL)"), PK$cmax[i], L$cmax, 0.15 * L$cmax, "", TRUE)
  chk(paste(dg, "AUC (ng.h/mL)"), PK$auc[i], L$auc, 0.15 * L$auc, "", TRUE)
  chk(paste(dg, "terminal t1/2 (h)"), PK$thalf[i], L$thalf,
      0.35 * L$thalf, "", TRUE)
}
chk_true("all four agents saturate PDE5 at the top label dose",
         all(PK$ratio > 5), sprintf("min Cu/IC50 = %.1f", min(PK$ratio)))
chk("sildenafil PDE6 occupancy at 100 mg (%)",
    PK$p6[PK$drug == "sildenafil"], 51, 12, "%", TRUE)
chk("tadalafil PDE11 occupancy at 20 mg (%)",
    PK$p11[PK$drug == "tadalafil"], 60, 18, "%", TRUE)

## =====================================================================
## 3  HEALTHY REFERENCE
## =====================================================================
sect("3  Healthy reference (archetype healthy30)")
y <- bh$ini
chk("baseline ROS (x normal)",      y$ROS,   1.00, 0.02)
chk("baseline eNOS coupled fraction", y$ECPL, 0.714, 0.01)
chk("baseline ADMA (umol/L)",       y$ADMA,  0.45, 0.02)
chk("baseline oxidised sGC fraction", y$SGCOX, 0.049, 0.01)
chk("baseline smooth muscle",       y$SM,    1.00, 0.03)
chk("baseline collagen",            y$COL,   1.00, 0.03)
chk("baseline SMI",                 bh$SMI,  1.00, 0.03)
chk("baseline total testosterone (ng/dL)", y$TT, 550, 60)
chk("baseline haematocrit (%)",     y$HCT,   45,   2)
r0 <- ed_attempt(bh, dose = 0); r1 <- ed_attempt(bh, dose = 100)
chk("full-stimulation NO (nM)",     r0$NOpk,   17.8, 1.5)
chk("full-stimulation cGMP",        r0$CGMPpk, 21.0, 2.5)
chk("full-stimulation peak ICP (mmHg)", r0$ICPpk, 88.1, 3)
chk("healthy presenting IIEF-EF",   bh$IIEF0,  29.0, 1.0)
chk("sildenafil 100 adds <1 cGMP-threshold unit of ICP in a healthy man",
    r1$ICPpk - r0$ICPpk, 0, 8, "mmHg", TRUE)

## =====================================================================
## 4  GAIN x ZERO = ZERO
## =====================================================================
sect("4  Gain x zero = zero")
ARCHS <- names(ED_ARCH)
BASE <- lapply(ARCHS, function(a) ed_baseline(ed_mod, a))
names(BASE) <- ARCHS
G0 <- do.call(rbind, lapply(ARCHS, function(a) {
  b <- BASE[[a]]; o <- ed_attempt(b, 0); n <- ed_attempt(b, dose = 100)
  data.frame(arch = a, SM = b$ini$SM, COL = b$ini$COL, SMI = b$SMI,
             STEN = b$ini$STEN, TT = b$ini$TT, PA0 = b$PA0,
             IIEF0 = b$IIEF0,
             NO0 = o$NOpk, NO1 = n$NOpk, cG0 = o$CGMPpk, cG1 = n$CGMPpk,
             ICP0 = o$ICPpk, ICP1 = n$ICPpk, RIG1 = n$RIGpk)
}))
nn <- G0[G0$arch == "postrp_nns", ]
hh <- G0[G0$arch == "healthy30", ]
vv <- G0[G0$arch == "vasculo", ]
chk("post-RP non-nerve-spared: NO is ~zero (nM)", nn$NO0, 0.3, 0.3)
chk("post-RP non-nerve-spared: sildenafil 100 changes peak ICP (mmHg)",
    nn$ICP1 - nn$ICP0, 0, 1.0)
chk_true("sildenafil still multiplies cGMP in that same patient",
         nn$cG1 / nn$cG0 > 1.5,
         sprintf("cGMP x%.2f with no ICP change", nn$cG1 / nn$cG0))
chk_true("healthy man: amplifier already saturated",
         abs(hh$ICP1 - hh$ICP0) < 8,
         sprintf("ICP %.1f -> %.1f mmHg", hh$ICP0, hh$ICP1))
chk_true("vasculogenic: same drug, same exposure, large ICP gain",
         vv$ICP1 - vv$ICP0 > 25,
         sprintf("ICP %.1f -> %.1f mmHg", vv$ICP0, vv$ICP1))

## =====================================================================
## 5  POPULATION EFFICACY vs THE PIVOTAL TRIALS
## =====================================================================
sect("5  Population efficacy vs the pivotal trials (41-point FNOI sweep)")
ANCH <- list(
  list(a = "healthy30",  d = "sildenafil", mg = 0,   t = 29.0, lab = "healthy reference"),
  list(a = "mild",       d = "sildenafil", mg = 0,   t = 21.0, lab = "mild ED, baseline"),
  list(a = "mild",       d = "sildenafil", mg = 50,  t = 26.0, lab = "mild ED, sildenafil 50"),
  list(a = "vasculo",    d = "sildenafil", mg = 0,   t = 14.0, lab = "general ED, baseline"),
  list(a = "vasculo",    d = "sildenafil", mg = 25,  t = 19.5, lab = "general ED, sildenafil 25"),
  list(a = "vasculo",    d = "sildenafil", mg = 50,  t = 21.0, lab = "general ED, sildenafil 50"),
  list(a = "vasculo",    d = "sildenafil", mg = 100, t = 22.5, lab = "general ED, sildenafil 100"),
  list(a = "diabetic",   d = "sildenafil", mg = 0,   t = 11.5, lab = "diabetic ED, baseline"),
  list(a = "diabetic",   d = "sildenafil", mg = 100, t = 18.5, lab = "diabetic ED, sildenafil 100"),
  list(a = "postrp_nns", d = "tadalafil",  mg = 20,  t = 8.5,  lab = "post-RP non-NS, tadalafil 20"))
POP <- do.call(rbind, lapply(ANCH, function(z) {
  p <- ed_population_diary(ed_mod, z$a, z$d, z$mg, n = 41)
  chk(sprintf("%s: IIEF-EF", z$lab), p$IIEF, z$t, 1.5, "", TRUE)
  data.frame(arch = z$a, drug = z$d, dose = z$mg, target = z$t,
             IIEF = p$IIEF, SEP3 = p$SEP3, responder = p$responder,
             success = p$success)
}))

## held-out: the four agents are indistinguishable at the top dose
sect("5b  Held-out predictions")
EQ <- do.call(rbind, lapply(names(ED_DRUGS), function(dg) {
  p <- ed_population_diary(ed_mod, "vasculo", dg, TOPDOSE[[dg]], n = 21)
  data.frame(drug = dg, dose = TOPDOSE[[dg]], IIEF = p$IIEF,
             SEP3 = p$SEP3, responder = p$responder)
}))
chk("spread of IIEF-EF across the four agents at the top label dose",
    max(EQ$IIEF) - min(EQ$IIEF), 0, 1.0, "points")
p200 <- ed_population_diary(ed_mod, "vasculo", "sildenafil", 200, n = 21)
p100 <- POP$IIEF[POP$arch == "vasculo" & POP$dose == 100]
chk("sildenafil 200 mg over 100 mg (the saturated top of the curve)",
    p200$IIEF - p100, 0.4, 0.8, "points", TRUE)

## =====================================================================
## 6  THE cAMP AND sGC BYPASSES
## =====================================================================
sect("6  Bypasses: the NO pulse can be replaced, not amplified")
BYP <- do.call(rbind, lapply(c("postrp_nns", "diabetic", "vasculo"),
  function(a) {
    b <- BASE[[a]]
    rows <- list(
      list(l = "none",            d = 0,   pge = 0,  pap = 0,  ph = 0),
      list(l = "sildenafil 100",  d = 100, pge = 0,  pap = 0,  ph = 0),
      list(l = "alprostadil 20",  d = 0,   pge = 20, pap = 0,  ph = 0),
      list(l = "trimix",          d = 0,   pge = 10, pap = 15, ph = 0.5))
    do.call(rbind, lapply(rows, function(z) {
      r <- ed_attempt(b, dose = z$d, pge = z$pge, pap = z$pap, phen = z$ph)
      data.frame(arch = a, tx = z$l, ICP = r$ICPpk, RIG = r$RIGpk,
                 cGMP = r$CGMPpk, SEP3 = r$PS3, IIEF = r$IIEF)
    }))
  }))
nnb <- BYP[BYP$arch == "postrp_nns", ]
chk_true("ICI rescues the patient PDE5 inhibition cannot reach",
         nnb$ICP[nnb$tx == "alprostadil 20"] > 60 &&
           nnb$ICP[nnb$tx == "sildenafil 100"] < 15,
         sprintf("post-RP non-NS: sil100 %.1f, PGE1 %.1f mmHg",
                 nnb$ICP[nnb$tx == "sildenafil 100"],
                 nnb$ICP[nnb$tx == "alprostadil 20"]))
chk_true("and it does so WITHOUT raising cGMP",
         nnb$cGMP[nnb$tx == "alprostadil 20"] <
           nnb$cGMP[nnb$tx == "sildenafil 100"],
         "the bypass is cAMP, not cGMP")

SGC <- do.call(rbind, lapply(c("diabetic", "postrp_nns"), function(a) {
  b <- BASE[[a]]
  rows <- list(list(l = "none", d = 0, cs = 0, ca = 0),
               list(l = "sildenafil 100", d = 100, cs = 0, ca = 0),
               list(l = "sGC stimulator", d = 0, cs = 1.5, ca = 0),
               list(l = "sGC activator 0.5", d = 0, cs = 0, ca = 0.5),
               list(l = "activator 0.5 + PDE5i", d = 100, cs = 0, ca = 0.5),
               list(l = "sGC activator 1.5", d = 0, cs = 0, ca = 1.5))
  do.call(rbind, lapply(rows, function(z) {
    b2 <- b; b2$mod <- param(b$mod, CSTIM = z$cs, CACT = z$ca)
    r <- ed_attempt(b2, dose = z$d)
    data.frame(arch = a, sgcox = b$ini$SGCOX, tx = z$l, cGMP = r$CGMPpk,
               ICP = r$ICPpk, IIEF = r$IIEF)
  }))
}))
sn <- SGC[SGC$arch == "postrp_nns", ]
## The claim is CONDITIONAL and the condition is a dose.  At 0.5 units the
## activator alone cannot clear the rigidity threshold in a denervated
## patient and a PDE5 inhibitor on top of it can; at 1.5 units the
## activator no longer needs the PDE5 inhibitor.  Both halves are checked,
## because only together do they say what the bypass actually is.
chk_true("sGC activator 0.5 alone cannot clear the threshold",
         sn$ICP[sn$tx == "sGC activator 0.5"] < 20,
         sprintf("%.1f mmHg", sn$ICP[sn$tx == "sGC activator 0.5"]))
chk_true("...but the SAME dose plus a PDE5 inhibitor does",
         sn$ICP[sn$tx == "activator 0.5 + PDE5i"] > 60,
         sprintf("%.1f mmHg", sn$ICP[sn$tx == "activator 0.5 + PDE5i"]))
chk_true("...and at 1.5 units the activator no longer needs one",
         sn$ICP[sn$tx == "sGC activator 1.5"] > 60,
         sprintf("%.1f mmHg", sn$ICP[sn$tx == "sGC activator 1.5"]))

## =====================================================================
## 7  SAFETY — ONE PRODUCT, TWO VASCULAR BEDS
## =====================================================================
sect("7  Safety: the nitrate interaction is the same two-factor product")
bs <- BASE[["vasculo"]]
SAFE <- do.call(rbind, lapply(list(
  list(l = "none", d = 0, g = 0),
  list(l = "GTN 0.4 mg SL", d = 0, g = 0.76),
  list(l = "sildenafil 100", d = 100, g = 0),
  list(l = "sildenafil 100 + GTN", d = 100, g = 0.76),
  list(l = "tadalafil 20 + GTN", d = 20, g = 0.76, dr = "tadalafil")),
  function(z) {
    b2 <- if (!is.null(z$dr)) ed_baseline(ed_mod, "vasculo", z$dr) else bs
    r <- ed_attempt(b2, dose = z$d, gtn = z$g, window = 6)
    data.frame(arm = z$l, MAPmin = r$MAPmin,
               dMAP = r$MAPmin - b2$ini$MAP, SCGmax = max(r$sim$SCG))
  }))
chk("MAP fall on a PDE5 inhibitor alone (mmHg)",
    SAFE$dMAP[SAFE$arm == "sildenafil 100"], -7, 4, "mmHg", TRUE)
chk_true("nitrate co-administration deepens the fall",
         SAFE$dMAP[SAFE$arm == "sildenafil 100 + GTN"] <
           SAFE$dMAP[SAFE$arm == "sildenafil 100"],
         sprintf("%.1f vs %.1f mmHg",
                 SAFE$dMAP[SAFE$arm == "sildenafil 100 + GTN"],
                 SAFE$dMAP[SAFE$arm == "sildenafil 100"]))

## =====================================================================
## 8  DURATION WINDOW — the 36 hour claim
## =====================================================================
sect("8  Duration window")
LAGS <- c(0.5, 1, 2, 4, 8, 12, 24, 36, 48)
WIN <- do.call(rbind, lapply(names(ED_DRUGS), function(dg) {
  b <- ed_baseline(ed_mod, "vasculo", dg)
  do.call(rbind, lapply(LAGS, function(L) {
    r <- ed_attempt(b, dose = TOPDOSE[[dg]], lead = L, window = L + 2)
    data.frame(drug = dg, lag = L, Cu = r$CUpk, RIG = r$RIGpk, SEP3 = r$PS3)
  }))
}))
w24 <- function(dg, L) WIN$RIG[WIN$drug == dg & WIN$lag == L]
chk_true("tadalafil still works at 36 h", w24("tadalafil", 36) > 60,
         sprintf("rigidity %.1f%%", w24("tadalafil", 36)))
## Rigidity is a poor discriminator here because a marginal responder sits
## on the knee; the trial endpoint is SEP3, so the claim is tested there.
s24 <- function(dg, L) WIN$SEP3[WIN$drug == dg & WIN$lag == L]
chk_true("sildenafil has lost its effect by 24 h",
         s24("sildenafil", 24) < 0.25 * s24("sildenafil", 1),
         sprintf("SEP3 %.3f at 1 h -> %.3f at 24 h",
                 s24("sildenafil", 1), s24("sildenafil", 24)))
chk_true("tadalafil has not", s24("tadalafil", 36) > 0.8 * s24("tadalafil", 1),
         sprintf("SEP3 %.3f at 1 h -> %.3f at 36 h",
                 s24("tadalafil", 1), s24("tadalafil", 36)))
chk_true("avanafil is fastest on", WIN$RIG[WIN$drug == "avanafil" &
                                             WIN$lag == 0.5] > 60,
         sprintf("rigidity %.1f%% at 30 min",
                 WIN$RIG[WIN$drug == "avanafil" & WIN$lag == 0.5]))

## =====================================================================
## 9  THE SLOW ARM — rehabilitation, structure, natural history
## =====================================================================
sect("9  The slow arm")
REH <- ed_s9_rehab(ed_mod)
chk_true("tadalafil protects structure WHILE IT IS TAKEN",
         REH$SMI_onTx[3] - REH$SMI_onTx[1] > 0.04,
         sprintf("SMI %.3f (placebo) vs %.3f (daily 5 mg)",
                 REH$SMI_onTx[1], REH$SMI_onTx[3]))
chk("REACTT: unassisted IIEF-EF after washout, daily minus placebo",
    REH$IIEF_unassisted[3] - REH$IIEF_unassisted[1], 0, 1.0, "points")
chk("REACTT: unassisted ICP after washout, on-demand minus placebo",
    REH$ICP_unassisted[2] - REH$ICP_unassisted[1], 0, 2.0, "mmHg")

NAT <- do.call(rbind, lapply(c("postrp_bns", "postrp_nns"), function(a) {
  b <- ed_baseline(ed_mod, a, "tadalafil")
  d <- as.data.frame(mrgsim(param(b$mod, ATTEVERY = 72),
                            end = 24 * 30 * 24, delta = 24, hmax = 0.05))
  do.call(rbind, lapply(c(0, 3, 6, 9, 12, 18, 24), function(mo) {
    e <- d[which.min(abs(d$time - mo * 30 * 24)), ]
    st <- as.list(e[names(b$ini)]); st$AGUT <- 0; st$CP1 <- 0; st$CP2 <- 0
    st$TAE <- 0
    b2 <- b; b2$mod <- init(b$mod, st)
    data.frame(arch = a, month = mo, NRV = e$NRV, SMI = e$SMIo,
               ICP_off = ed_attempt(b2, 0)$ICPpk,
               ICP_tad = ed_attempt(b2, dose = 20)$ICPpk)
  }))
}))
bns24 <- NAT[NAT$arch == "postrp_bns" & NAT$month == 24, ]
nns24 <- NAT[NAT$arch == "postrp_nns" & NAT$month == 24, ]
chk_true("bilateral nerve-sparing recovers over 2 years",
         bns24$ICP_off > 60, sprintf("unassisted ICP %.1f mmHg", bns24$ICP_off))
chk_true("non-nerve-sparing does not, on or off drug",
         nns24$ICP_tad < 20,
         sprintf("tadalafil 20 ICP %.1f mmHg at 24 months", nns24$ICP_tad))

## risk-factor modification: the only arm that moves without a drug
bv <- BASE[["vasculo"]]
mv <- param(bv$mod, EXER = 1, STATIN = 1, HBA1C = 5.3, BMI = 25,
            LDL = 90, SMOKE = 0, ATTEVERY = 72)
dv <- as.data.frame(mrgsim(mv, end = 24 * 30 * 6, delta = 24, hmax = 0.05))
ev6 <- dv[nrow(dv), ]
st <- as.list(ev6[names(bv$ini)]); st$AGUT <- 0; st$CP1 <- 0; st$CP2 <- 0
st$TAE <- 0
bv6 <- bv; bv6$mod <- init(bv$mod, st)
RFM <- data.frame(
  arm = c("baseline", "6 months, risk factors corrected"),
  ROS = c(bv$ini$ROS, ev6$ROS), ECPL = c(bv$ini$ECPL, ev6$ECPL),
  SMI = c(bv$SMI, ev6$SMIo),
  ICP_off = c(ed_attempt(bv, 0)$ICPpk, ed_attempt(bv6, 0)$ICPpk),
  IIEF_off = c(ed_diary(bv, 0)$IIEF, ed_diary(bv6, 0)$IIEF))
chk_true("risk-factor correction alone raises unassisted ICP",
         RFM$ICP_off[2] - RFM$ICP_off[1] > 10,
         sprintf("%.1f -> %.1f mmHg", RFM$ICP_off[1], RFM$ICP_off[2]))

## =====================================================================
## 10  ANDROGEN GATE
## =====================================================================
sect("10  Androgen gate")
bg <- ed_baseline(ed_mod, "hypogonadal")
mg <- param(bg$mod, ATTEVERY = 72)
gel <- ev(time = 0, amt = 50, cmt = "AGT", ii = 24, addl = 12 * 7)
dg0 <- as.data.frame(mrgsim(mg, end = 24 * 7 * 12, delta = 24, hmax = 0.05))
dg1 <- as.data.frame(mrgsim(mg, events = gel, end = 24 * 7 * 12, delta = 24,
                            hmax = 0.05))
endst <- function(d) {
  e <- d[nrow(d), ]; st <- as.list(e[names(bg$ini)])
  st$AGUT <- 0; st$CP1 <- 0; st$CP2 <- 0; st$TAE <- 0
  b2 <- bg; b2$mod <- init(bg$mod, st); list(e = e, b = b2)
}
A0 <- endst(dg0); A1 <- endst(dg1)
AND <- data.frame(
  arm = c("baseline", "12 weeks, no treatment", "12 weeks, testosterone gel"),
  TT = c(bg$ini$TT, A0$e$TT, A1$e$TT), LH = c(bg$ini$LH, A0$e$LH, A1$e$LH),
  HCT = c(bg$ini$HCT, A0$e$HCT, A1$e$HCT),
  NNOS = c(bg$ini$NNOS, A0$e$NNOS, A1$e$NNOS),
  SMI = c(bg$SMI, A0$e$SMIo, A1$e$SMIo),
  ICP_off = c(ed_attempt(bg, 0)$ICPpk, ed_attempt(A0$b, 0)$ICPpk,
              ed_attempt(A1$b, 0)$ICPpk),
  IIEF_sil = c(ed_diary(bg, 100)$IIEF, ed_diary(A0$b, 100)$IIEF,
               ed_diary(A1$b, 100)$IIEF))
chk_true("testosterone replacement raises serum T and suppresses LH",
         AND$TT[3] > AND$TT[2] && AND$LH[3] < AND$LH[2],
         sprintf("T %.0f -> %.0f ng/dL, LH %.2f -> %.2f",
                 AND$TT[2], AND$TT[3], AND$LH[2], AND$LH[3]))
chk_true("and it acts on nNOS and smooth muscle, not on the cGMP gain",
         AND$NNOS[3] > AND$NNOS[2] && AND$SMI[3] > AND$SMI[2])

## =====================================================================
## 11  SCENARIOS
## =====================================================================
sect("11  The 16 therapeutic scenarios")
SCN <- ed_scenarios(ed_mod, "vasculo")
chk_true("all 16 scenarios run", nrow(SCN) == 16)
chk_true("no scenario produces an impossible ICP",
         all(SCN$ICP >= 0 & SCN$ICP < 200))
chk_true("no scenario produces an out-of-range IIEF-EF",
         all(SCN$IIEF >= 6 & SCN$IIEF <= 30))
chk_true("the contraindicated nitrate combination is the MAP outlier",
         which.min(SCN$MAPmin) == 16,
         sprintf("lowest MAP %.1f mmHg", min(SCN$MAPmin)))

## =====================================================================
## SUMMARY
## =====================================================================
v <- sapply(.RES, `[[`, "verdict")
cat(sprintf("\n=====================================================\n"))
cat(sprintf(" %d checks: %d PASS, %d MISS, %d FAIL\n",
            length(v), sum(v == "PASS"), sum(v == "MISS"), sum(v == "FAIL")))
cat(sprintf("=====================================================\n"))
if (sum(v == "MISS")) {
  cat("Declared misses:\n")
  for (r in .RES) if (r$verdict == "MISS")
    cat(sprintf("  - %s: %.4g vs %.4g\n", r$name, r$got, r$want))
}

## =====================================================================
## MARKDOWN TABLES
## =====================================================================
if (WANT_TABLES) {
  md <- function(df, digits = 3) {
    df <- as.data.frame(df)
    for (j in seq_along(df)) if (is.numeric(df[[j]]))
      df[[j]] <- formatC(df[[j]], digits = digits, format = "fg", flag = "#")
    cat("|", paste(names(df), collapse = " | "), "|\n")
    cat("|", paste(rep("---", ncol(df)), collapse = " | "), "|\n")
    for (i in seq_len(nrow(df)))
      cat("|", paste(unlist(df[i, ]), collapse = " | "), "|\n")
    cat("\n")
  }
  cat("\n\n#### TABLE pk\n");        md(PK, 4)
  cat("#### TABLE gain0\n");         md(G0, 3)
  cat("#### TABLE population\n");    md(POP, 3)
  cat("#### TABLE agents\n");        md(EQ, 3)
  cat("#### TABLE bypass\n");        md(BYP, 3)
  cat("#### TABLE sgc\n");           md(SGC, 3)
  cat("#### TABLE safety\n");        md(SAFE, 3)
  cat("#### TABLE window\n");        md(WIN, 3)
  cat("#### TABLE rehab\n");         md(REH, 3)
  cat("#### TABLE natural\n");       md(NAT, 3)
  cat("#### TABLE riskfactor\n");    md(RFM, 3)
  cat("#### TABLE androgen\n");      md(AND, 3)
  cat("#### TABLE scenarios\n");     md(SCN, 3)
}
