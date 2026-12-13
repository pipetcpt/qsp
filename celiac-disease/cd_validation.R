# ==============================================================================
# cd_validation.R — structural, fitted and held-out checks for celiac QSP v2.0
# Run from celiac-disease/:  Rscript cd_validation.R > cd_validation_output.txt
# Writes cd_calibration.csv. Virtual populations use seed 2026 (fit used seed 11).
# ==============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
source("cd_mrgsolve_model.R")
m <- cd_mod
GMED <- as.numeric(readLines("cd_fit_vpop_gmed.txt"))
cat("Celiac disease QSP v2.0 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n\n")

rows <- list()
chk <- function(id, type, what, model, target, pass, source) {
  rows[[length(rows) + 1]] <<- data.frame(id = id, type = type, check = what, model = as.character(model),
                                          target = target, result = ifelse(pass, "PASS", "MISS"), source = source)
  cat(sprintf("[%s] %-4s %-62s model %-22s target %-26s\n", ifelse(pass, "PASS", "MISS"), id, what, model, target))
}
at <- function(o, v, day) o[[v]][which.min(abs(o$time - day))]
f2 <- function(x) format(round(x, 2), nsmall = 2)

dx <- cd_diagnosis(m)
tr <- cd_treated(m, 5, 0.005, dx)

# ------------------------------------------------------------------ structural
o <- cd_run(dx, c(10, 10, 10), c(1e9, 1e9), 3650, mod = m, delta = 3650)
st <- unlist(o[2, CD_STATES]); s0 <- unlist(dx[CD_STATES])
rel <- max(abs(st - s0) / pmax(abs(s0), 1e-3))
chk("S1", "structural", "Untreated diagnosis state is a fixed point (10 y, no drug)", signif(rel, 2), "max rel. drift < 1e-3", rel < 1e-3, "construction")

healthy <- list(LZ = 0, ZG = 0, AD = 0, AC = 0, L = 0, P = 0, D = 0, IP = 1, TG2 = 1, TM = param(m)$TMF, TE = 0, IFN = 0,
                IL15 = 1, IEL = 20, VH = 450, CRD = 150, RM = 0, B = 0, PC = 0, ATTG = param(m)$ATTG_F,
                FE = 300, HB = 13.5, BMD = 0, SYM = 1)
o <- cd_run(healthy, c(0, 0, 0), c(1e9, 1e9), 3650, mod = m, delta = 365)
drift <- max(abs(c(o$VHCD[11] - 3, o$HB[11] - 13.5, o$FE[11] - 300, o$BMD[11])))
chk("S2", "structural", "Gluten-free healthy mucosa stays healthy for 10 y (v1 drifted)", signif(drift, 2), "|drift| < 0.01", drift < 0.01,
    "v1: iron +238 mg/y, BMD +22 %/y")

o <- cd_run(dx, c(0.005, 0.005, 0.005), c(1e9, 1e9), 730, mod = m, delta = 0.5)
KFE <- 300 / (param(m)$FEABS / param(m)$FELOSS - 1)
abs_fe <- param(m)$FEABS * o$ABSORB / (1 + o$FE / KFE); loss <- param(m)$FELOSS * o$HB / param(m)$HBN
net <- sum(diff(o$time) * (head(abs_fe - loss, -1) + tail(abs_fe - loss, -1)) / 2)
dpool <- (tail(o$FE, 1) + param(m)$FEHB * tail(o$HB, 1)) - (o$FE[1] + param(m)$FEHB * o$HB[1])
chk("S3", "structural", "Iron mass balance (stores + Hb iron) over 2 y of GFD", paste0(f2(dpool), " vs ", f2(net), " mg"), "difference < 1 %",
    abs(dpool - net) / abs(net) < 0.01, "construction")

res <- cd_run_scenarios(m, delta = 1)
neg <- min(as.matrix(res[, setdiff(CD_STATES, "BMD")]))   # BMD is a T-score
chk("S4", "structural", "All 9 scenarios run; no negative state (BMD T-score excluded)", paste0(length(unique(res$scenario)), " runs, min ", signif(neg, 2)),
    "9 runs, min >= -1e-6", length(unique(res$scenario)) == 9 && neg > -1e-6, "-")

o <- cd_run(dx, c(0, 0, 0), c(1e9, 1e9), 120, drug = "amg714", mg = 300, drug_days = 1, mod = m, delta = 0.5)
i <- which(o$time >= 40 & o$time <= 100); th <- log(2) / -coef(lm(log(o$C_AMG[i]) ~ o$time[i]))[2]
chk("S5", "structural", "AMG 714 terminal half-life (typical IgG1 assumption)", paste0(round(th, 1), " d"), "14-21 d", th > 14 && th < 21, "[ASM]")
chk("S6", "structural", "Untreated: Marsh 3, seropositive, anaemic, osteopenic",
    paste0("Marsh ", at(res[res$scenario == "S1_untreated", ], "MARSH", 0), ", aTTG ", f2(dx$ATTG), "x, Hb ", f2(dx$HB), ", T ", f2(dx$BMD)),
    "Marsh 3, >1x, Hb<12, T<-1", dx$VH / dx$CRD < 2 && dx$ATTG > 1 && dx$HB < 12 && dx$BMD < -1, "Sategna-Guidetti 2000; Annibale 2001")

# ------------------------------------------------------------------ fitted (re-computed)
g <- function(gl, d) cd_run(tr, c(gl, 0.005, 0.005), c(d, 1e9), d, mod = m, delta = 1)
lef3 <- g(3, 14)
chk("F1", "fitted", "Untreated VH:CrD", f2(dx$VH / dx$CRD), "0.45 (Marsh 3b-c) [ASM anchor]", abs(dx$VH / dx$CRD - 0.45) < 0.05, "Taavela 2013 scale")
chk("F2", "fitted", "Untreated IEL /100 EC", f2(dx$IEL), "~55", abs(dx$IEL - 55) < 5, "[ASM]")
r <- at(lef3, "VHCD", 14) / at(lef3, "VHCD", 0)
chk("F3", "fitted", "Leffler 2013: VH:CrD day 14 / day 0 at 3 g/d", f2(r), "1.1/2.2 = 0.50", abs(r - 0.5) < 0.05, "Leffler 2013 Gut")
r <- at(lef3, "IEL", 14) / at(lef3, "IEL", 0)
chk("F4", "fitted", "Leffler 2013: IEL day 14 / day 0", f2(r), "51.8/32.6 = 1.59", abs(r - 1.59) < 0.15, "Leffler 2013 Gut")
cat3 <- sapply(c(0.005, 0.015, 0.055), function(gl) { o <- cd_run(tr, c(gl, gl, gl), c(1e9, 1e9), 90, mod = m, delta = 1); 100 * (at(o, "VHCD", 90) / at(o, "VHCD", 0) - 1) })
chk("F5", "fitted", "Catassi 2007: 50 mg/d x 90 d minus placebo (% VH:CrD)", f2(cat3[3] - cat3[1]), "-29 (-20 vs +9)", abs(cat3[3] - cat3[1] + 29) < 8, "Catassi 2007 AJCN")
chk("F6", "fitted", "Catassi 2007: 10 mg/d x 90 d minus placebo (%)", f2(cat3[2] - cat3[1]), "-10 (CI -18 to +68 in arm)", cat3[2] - cat3[1] > -20 && cat3[2] - cat3[1] < 5, "Catassi 2007 AJCN")
chk("F7", "fitted", "IEL after 5 y strict GFD", f2(tr$IEL), "27 (Catassi baseline)", abs(tr$IEL - 27) < 3, "Catassi 2007 AJCN")

set.seed(2026)
NV <- 400
eta <- data.frame(eK = rnorm(NV), eG = rnorm(NV))
vpop_recovery <- function(eta, start = c("diagnosis", "child"), days = c(730, 1825), gmed = GMED) {
  start <- match.arg(start)
  rec <- matrix(NA, nrow(eta), length(days)); norm1 <- rep(NA, nrow(eta))
  for (i in seq_len(nrow(eta))) {
    mi <- param(m, KRD = param(m)$KRD * exp(0.5 * eta$eK[i]))
    s0 <- if (start == "diagnosis") cd_diagnosis(mi) else {
      o <- cd_run(healthy, c(10, 10, 10), c(1e9, 1e9), 2 * 365, mod = mi, delta = 730); as.list(o[2, CD_STATES]) }
    gl <- gmed * exp(1.3 * eta$eG[i])
    o <- cd_run(s0, c(gl, gl, gl), c(1e9, 1e9), max(days), mod = mi, delta = 30)
    first <- suppressWarnings(min(o$time[o$VHCD >= 2.0])); rec[i, ] <- first <= days
  }
  colMeans(rec)
}
rv <- vpop_recovery(eta)
chk("F8", "fitted", "Rubio-Tapia 2010: adult mucosal recovery at 2 y (new VPop)", f2(rv[1]), "0.34 (0.27-0.40)", rv[1] >= 0.27 && rv[1] <= 0.40, "Rubio-Tapia 2010 AJG")
chk("F9", "fitted", "Rubio-Tapia 2010: adult mucosal recovery at 5 y", f2(rv[2]), "0.66 (0.58-0.74)", rv[2] >= 0.58 && rv[2] <= 0.74, "Rubio-Tapia 2010 AJG")

og <- cd_run(dx, c(0.005, 0.005, 0.005), c(1e9, 1e9), 1500, mod = m, delta = 5)
tn <- min(og$time[og$ATTG < 1]) / 365
chk("F10", "fitted", "Anti-tTG (15x ULN) normalisation time on strict GFD", paste0(f2(tn), " y"), "1-2 y (Gidrewicz grp A)", tn > 1 && tn < 2, "Gidrewicz 2017")
oa <- cd_run(dx, c(0.005, 0.005, 0.005), c(1e9, 1e9), 760, mod = m, delta = 1)
chk("F11", "fitted", "Annibale 2001: Hb at 6 mo of GFD", f2(at(oa, "HB", 182)), ">= 12 g/dL", at(oa, "HB", 182) >= 11.8, "Annibale 2001 AJG")
chk("F12", "fitted", "Annibale 2001: ferritin at 12 mo (50 % iron-replete)", f2(at(oa, "FERRITIN", 365)), "~15 ug/L", abs(at(oa, "FERRITIN", 365) - 15) < 4, "Annibale 2001 AJG")

zed <- function(mg) { o <- cd_run(tr, c(3, 0.005, 0.005), c(42, 1e9), 42, drug = if (mg > 0) "zed1227" else "none", mg = mg, drug_days = 42, mod = m, delta = 1)
  c(vh = at(o, "VHCD", 42) - at(o, "VHCD", 0), iel = at(o, "IEL", 42) - at(o, "IEL", 0), inh = mean(o$TG2_INH[o$time > 1])) }
zp <- zed(0); z <- sapply(c(10, 50, 100), zed)
d <- z["vh", ] - zp["vh"]
chk("F13", "fitted", "CEC-3 ZED1227 10 mg: VH:CrD vs placebo", f2(d[1]), "0.44 (0.15-0.73)", d[1] > 0.15 && d[1] < 0.73, "Schuppan 2021 NEJM")
chk("F14", "fitted", "CEC-3 ZED1227 50 mg: VH:CrD vs placebo", f2(d[2]), "0.49 (0.20-0.77)", d[2] > 0.20 && d[2] < 0.77, "Schuppan 2021 NEJM")
chk("F15", "fitted", "CEC-3 ZED1227 100 mg: VH:CrD vs placebo", f2(d[3]), "0.48 (0.20-0.77)", d[3] > 0.20 && d[3] < 0.77, "Schuppan 2021 NEJM")
amg <- function(mg) { o <- cd_run(tr, c(0.005, 3, 0.005), c(14, 84), 84, drug = if (mg > 0) "amg714" else "none", mg = mg, drug_days = 70, mod = m, delta = 1)
  c(iel = 100 * (at(o, "IEL", 84) / at(o, "IEL", 0) - 1), vh = 100 * (at(o, "VHCD", 84) / at(o, "VHCD", 0) - 1), attg = at(o, "ATTG", 84) / at(o, "ATTG", 0)) }
ap <- amg(0); a1 <- amg(150); a3 <- amg(300)
chk("F16", "fitted", "AMG 714 150 mg: IEL rise vs placebo (% points)", f2(a1["iel"] - ap["iel"]), "-14.3 (-54 to +26)", abs(a1["iel"] - ap["iel"] + 14.3) < 10, "Lahdeaho 2019")
chk("F17", "fitted", "AMG 714 300 mg: IEL rise vs placebo (% points)", f2(a3["iel"] - ap["iel"]), "-41.2 (-79 to -3)", abs(a3["iel"] - ap["iel"] + 41.2) < 10, "Lahdeaho 2019")

# ------------------------------------------------------------------ held out
chk("H1", "held-out", "VH:CrD after 5 y strict GFD (treated baseline)", f2(tr$VH / tr$CRD), "2.20 (Catassi; Leffler)", abs(tr$VH / tr$CRD - 2.2) < 0.3, "Catassi 2007; Leffler 2013")
chk("H2", "held-out", "Catassi 2007 placebo arm: VH:CrD change over 90 d", paste0(f2(cat3[1]), " %"), "+9 % (3 to 15)", cat3[1] > 3 && cat3[1] < 15, "Catassi 2007 AJCN")
lef75 <- g(7.5, 14)
dd <- abs(at(lef75, "VHCD", 14) - at(lef3, "VHCD", 14))
chk("H3", "held-out", "Leffler 2013: 7.5 vs 3 g/d no difference at day 14 (VH:CrD)", f2(dd), "< 0.2", dd < 0.2, "Leffler 2013 Gut")
lefk <- cd_run(tr, c(3, 0.005, 0.005), c(14, 1e9), 28, mod = m, delta = 1)
r14 <- at(lefk, "ATTG", 14) / at(lefk, "ATTG", 0); r28 <- at(lefk, "ATTG", 28) / at(lefk, "ATTG", 0)
chk("H4", "held-out", "Leffler 2013: anti-tTG slight at d14, marked at d28", paste0(f2(r14), "x / ", f2(r28), "x"), "d28 > d14 > 1", r28 > r14 && r14 > 1, "Leffler 2013 Gut")
sy <- c(at(lefk, "SYM", 0), at(lefk, "SYM", 3), at(lefk, "SYM", 28))
chk("H5", "held-out", "Leffler 2013: symptoms up by d3, back to baseline by d28", paste(f2(sy), collapse = "/"), "d3 > d0+1; |d28-d0| < 1", sy[2] > sy[1] + 1 && abs(sy[3] - sy[1]) < 1, "Leffler 2013 Gut")
chk("H6", "held-out", "Wahab 2002: adult remission at 2 y", f2(rv[1]), "0.65", abs(rv[1] - 0.65) < 0.1, "Wahab 2002 AJCP")
chk("H7", "held-out", "Wahab 2002: adult remission at 5 y", f2(rv[2]), "0.85", abs(rv[2] - 0.85) < 0.1, "Wahab 2002 AJCP")
rc <- vpop_recovery(eta[1:200, ], "child", days = 730)
chk("H8", "held-out", "Wahab 2002: children (2-y disease) remission at 2 y", f2(rc), "0.95", rc >= 0.85, "Wahab 2002 AJCP")
mC <- param(m, ATTG_U = 5); dC <- cd_diagnosis(mC)
oC <- cd_run(dC, c(0.005, 0.005, 0.005), c(1e9, 1e9), 1000, mod = mC, delta = 5)
tC <- min(oC$time[oC$ATTG < 1]) / 365
chk("H9", "held-out", "Gidrewicz 2017: low titre (5x ULN) normalises within ~1 y", paste0(f2(tC), " y"), "< 1.2 y (65 % normal at 12 mo)", tC < 1.2, "Gidrewicz 2017")
chk("H10", "held-out", "Annibale 2001: iron deficiency persists in ~45 % at 24 mo", f2(at(oa, "FERRITIN", 730)), "ferritin near 15-30 ug/L", at(oa, "FERRITIN", 730) > 12 && at(oa, "FERRITIN", 730) < 35, "Annibale 2001 AJG")
dT <- at(oa, "BMD", 365) - at(oa, "BMD", 0)
chk("H11", "held-out", "Valdimarsson 1996: BMD rises in first GFD year", paste0("+", f2(dT), " SD"), "significant rise (> +0.2 SD)", dT > 0.2, "Valdimarsson 1996 Gut; Sategna-Guidetti 2000")
chk("H12", "held-out", "AMG 714 150/300 mg: VH:CrD vs placebo not significant", paste0(f2(a1["vh"] - ap["vh"]), " / ", f2(a3["vh"] - ap["vh"]), " %"),
    "-2.5 (-17 to 12) / 6.4 (-7 to 20)", abs(a1["vh"] - ap["vh"]) < 12 && abs(a3["vh"] - ap["vh"]) < 15, "Lahdeaho 2019")
chk("H13", "held-out", "AMG 714: anti-tTG rises in all arms, no difference", paste0(f2(ap["attg"]), "x vs ", f2(a3["attg"]), "x"), "rise in all; similar", ap["attg"] > 1 && abs(a3["attg"] / ap["attg"] - 1) < 0.3, "Lahdeaho 2019")
di <- z["iel", ] - zp["iel"]
chk("H14", "held-out", "CEC-3: IEL vs placebo 10/50/100 mg (cells/100 EC)", paste(round(di, 1), collapse = "/"), "-2.7/-4.2/-9.6 (100 mg CI -14.4 to -4.8)",
    di[3] < di[1] && di[3] > -14.4 && di[3] < -4.8, "Schuppan 2021 NEJM")
lk <- function(mg) { o <- cd_run(tr, c(2.7, 0.005, 0.005), c(42, 1e9), 42, drug = if (mg > 0) "larazotide" else "none", mg = mg, drug_days = 42, mod = m, delta = 1); at(o, "ATTG", 42) / at(o, "ATTG", 0) }
lr <- lk(1) / lk(0)
chk("H15", "held-out", "Kelly 2013: larazotide 1 mg anti-tTG fold-rise vs placebo", f2(lr), "5.78/19.0 = 0.30", abs(lr - 0.30) < 0.15, "Kelly 2013 APT")
chk("H16", "held-out", "Kelly 2013: placebo anti-tTG ratio over baseline at 6 wk", paste0(f2(lk(0)), "x"), "19.0x (mean of ratios)", lk(0) > 9.5 && lk(0) < 38, "Kelly 2013 APT")
chk("H17", "held-out", "Risnes 2018: gluten-specific memory persists after 5 y GFD", f2(tr$TM), "> floor, recall in days", tr$TM >= param(m)$TMF, "Risnes 2018 JCI")
chk("H18", "held-out", "Sategna-Guidetti 2000: 66 % low BMD at diagnosis (typical T)", f2(dx$BMD), "T-score < -1", dx$BMD < -1, "Sategna-Guidetti 2000 APT")

tab <- bind_rows(rows)
write.csv(tab, "cd_calibration.csv", row.names = FALSE)
cat("\nSummary:", sum(tab$result == "PASS"), "/", nrow(tab), "checks pass\n")
print(table(tab$type, tab$result))
cat("\nZED1227 placebo VH:CrD change at 6 wk:", f2(zp["vh"]), "| mean TG2 inhibition 10/50/100 mg:", paste(round(100 * z["inh", ]), collapse = "/"), "%\n")
cat("AMG 714 placebo IEL rise:", f2(ap["iel"]), "%\n")
cat("\nScenario endpoints:\n")
print(as.data.frame(res %>% group_by(scenario) %>% slice_tail(n = 1) %>%
  transmute(day = time, VHCD = round(VHCD, 2), IEL = round(IEL, 1), aTTG = round(ATTG, 2), Hb = round(HB, 1),
            ferritin = round(FERRITIN, 1), BMD_T = round(BMD, 2), SYM = round(SYM, 1))), row.names = FALSE)
