## CHB QSP v2 — validation: numerics, PK, calibration checks and held-out trial anchors.
## Writes chb_validation_output.txt and chb_validation_anchors.csv.
## Run from the model directory: Rscript chb_validate.R   (~15 min)
source("chb_mrgsolve_model.R")
last <- function(o) o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]
at   <- function(o, t) o[abs(o$time - t) < 1e-6, ]
N <- 400
A <- list()
add <- function(id, type, qty, src, model, target, lo, hi, unit = "") {
  hit <- !is.na(model) && model >= lo && model <= hi
  A[[length(A) + 1]] <<- data.frame(ID = id, Type = type, Quantity = qty, Source = src,
    Model = signif(model, 3), Target = target, Window = sprintf("%s-%s%s", signif(lo, 3), signif(hi, 3), unit),
    Result = ifelse(hit, "HIT", "MISS"))
  cat(sprintf("[%s] %-4s %-62s model %-8s target %-10s %s\n", ifelse(hit, "HIT ", "MISS"), id, qty,
              signif(model, 3), target, src))
}
pw <- function(t) c(max(0, t - max(0.08, 0.25 * t)), min(1, t + max(0.08, 0.25 * t)))  # % window

sink("chb_validation_output.txt", split = TRUE)
cat("CHB QSP v2 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "| R", R.version.string, "| N =", N, "per arm\n\n")

## ---------------- N: numerics ----------------
cat("== Numerics\n")
st <- c("T", "I", "CC", "R1", "R2", "V", "S", "E", "Z", "X", "ALT", "HSC")
drift <- sapply(c("eplus", "eminus"), function(co) {
  u <- last(chb_run(chb_pop(50, co, seed = 3), chb_regimen("none"), end = 3650, delta = 3650))
  s2 <- if (co == "eminus") setdiff(st, "E") else st   # HBeAg is identically 0 when HBeAg-negative
  a1 <- as.matrix(at(u, 3650)[, s2]); a0 <- as.matrix(at(u, 0)[, s2])
  max(abs(a1 - a0) / (abs(a0) + 1e-9))   # guarded: HSC is 0 when baseline ALT <= ULN
})
add("N1", "N", "Untreated 10-y max relative drift, 12 disease states", "exact SS", max(drift), "<1e-5", 0, 1e-5)
p <- chb_pop(60, "eplus", seed = 4)
o1 <- last(chb_run(p, chb_regimen("ETV"), end = 336, delta = 336))
o2 <- last(mrgsim_ei(chb_mod, chb_regimen("ETV"), idata = p, end = 336, delta = 336, maxsteps = 1e6,
                     rtol = 1e-6, atol = 1e-8, output = "df"))
add("N2", "N", "Solver tolerance sensitivity, wk-48 log10 HBV DNA (max abs)", "rtol 1e-8 vs 1e-6",
    max(abs(at(o1, 336)$LOGV - at(o2, 336)$LOGV)), "<0.01", 0, 0.01)
add("N3", "N", "Hepatocyte occupancy T+I never exceeds 1 (max)", "bounded",
    max(o1$T + o1$I), "<=1", 0, 1)

## ---------------- P: PK ----------------
cat("\n== PK (single typical patient, days 28-29)\n")
pk <- function(arm) {
  o <- last(chb_run(chb_pop(1, "eplus", seed = 1), chb_regimen(arm), end = 29, delta = 1 / 96))
  o[o$time >= 28 & o$time <= 29, ]
}
e <- pk("ETV"); t <- pk("TDF")
add("P1", "P", "ETV 0.5 mg SS Cmax (ng/mL)", "label / Yan 2006", max(e$C_ETV), "4.2", 3.8, 4.6)
add("P2", "P", "ETV SS AUCtau (ng.h/mL)", "label", sum(e$C_ETV[-1]) * 24 / 96, "14.8", 13.3, 16.3)
add("P3", "P", "TFV SS Cmax (ng/mL)", "label (Kearney 2004)", max(t$C_TFV), "300", 270, 330)
add("P4", "P", "TFV SS AUCtau (ng.h/mL)", "label", sum(t$C_TFV[-1]) * 24 / 96, "2290", 2060, 2520)
ip <- last(chb_run(chb_pop(1, "eplus"), chb_regimen("PEG"), end = 343, delta = 0.05))
add("P5", "P", "Peg-IFN first-dose Cmax (ng/mL)", "label", max(ip$C_IFN[ip$time <= 7]), "14", 12, 16)
add("P6", "P", "Peg-IFN wk-48 trough (ng/mL)", "label", min(ip$C_IFN[ip$time >= 329 & ip$time <= 336]), "16", 13, 19)

## ---------------- trials ----------------
cat("\n== ETV HBeAg+ (Chang 2006; Wong 2013)\n")
pe <- chb_pop(N, "eplus", seed = 21)
oe <- last(chb_run(pe, chb_regimen("ETV"), end = 364, delta = 28))
e48 <- at(oe, 336); e0 <- at(oe, 0); e52 <- at(oe, 364)
add("C1", "C", "ETV HBeAg+ wk48 HBV DNA <300 copies", "Chang 2006", mean(e48$V < LLOQ_300c), "0.67", pw(0.67)[1], pw(0.67)[2])
add("C2", "C", "ETV HBeAg+ wk48 HBeAg loss", "Chang 2006", mean(e48$DLOGE < -CHB_POP$THE), "0.21", pw(0.21)[1], pw(0.21)[2])
add("C3", "C", "1-y NUC change in total cccDNA (log10)", "Wong 2013", mean(e52$LOGCCC), "-1.0", -1.5, -0.5)
add("C4", "C", "1-y NUC change in HBsAg (log10)", "Wong 2013", mean(e52$LOGS - e0$LOGS), "-0.2", -0.35, -0.05)
cens <- function(v) log10(pmax(v * 5.82, 300))
add("T1", "T", "ETV HBeAg+ wk48 mean HBV DNA fall (log10 copies, LLOQ-censored)", "Chang 2006",
    mean(cens(e0$V) - cens(e48$V)), "6.9", 6.4, 7.4)
add("T2", "T", "ETV HBeAg+ wk48 ALT normalisation (<40 U/L)", "Chang 2006", mean(e48$ALT < 40), "0.68", pw(0.68)[1], pw(0.68)[2])
c12 <- function(v) log10(pmax(v, 12))
add("T3", "T", "1-y NUC serum HBV DNA fall (log10 IU/mL, censored at 12 IU/mL)", "Wong 2013", mean(c12(e0$V) - c12(e52$V)), "5", 4.5, 5.5)
add("T3b", "T", "1-y NUC HBV DNA undetectable (<12 IU/mL)", "Wong 2013 (88/117)", mean(e52$V < 12), "0.75", pw(0.75)[1], pw(0.75)[2])

cat("\n== ETV HBeAg- (Lai 2006)\n")
pn <- chb_pop(N, "eminus", seed = 22)
on <- last(chb_run(pn, chb_regimen("ETV"), end = 336, delta = 28))
n48 <- at(on, 336); n0 <- at(on, 0)
add("T4", "T", "ETV HBeAg- wk48 HBV DNA <300 copies", "Lai 2006", mean(n48$V < LLOQ_300c), "0.90", pw(0.90)[1], pw(0.90)[2])
add("T5", "T", "ETV HBeAg- wk48 mean HBV DNA fall (log10 copies, censored)", "Lai 2006",
    mean(cens(n0$V) - cens(n48$V)), "5.0", 4.5, 5.5)

cat("\n== TDF (Marcellin 2008)\n")
tp <- at(last(chb_run(chb_pop(N, "tdfplus", seed = 23), chb_regimen("TDF"), end = 336, delta = 336)), 336)
tn <- at(last(chb_run(chb_pop(N, "tdfminus", seed = 24), chb_regimen("TDF"), end = 336, delta = 336)), 336)
add("T6", "T", "TDF HBeAg+ wk48 HBV DNA <400 copies", "Marcellin 2008", mean(tp$V < LLOQ_400c), "0.76", pw(0.76)[1], pw(0.76)[2])
add("T7", "T", "TDF HBeAg- wk48 HBV DNA <400 copies", "Marcellin 2008", mean(tn$V < LLOQ_400c), "0.93", pw(0.93)[1], pw(0.93)[2])
add("T8", "T", "TDF HBeAg+ wk48 HBsAg loss", "Marcellin 2008", mean(tp$S < 0.05), "0.03", 0, 0.08)

cat("\n== Peg-IFN (Lau 2005; Marcellin 2004)\n")
lp <- at(last(chb_run(chb_pop(N, "eplus", seed = 25), chb_regimen("PEG"), end = 504, delta = 504)), 504)
add("C5", "C", "Peg-IFN HBeAg+ wk72 HBeAg loss (24 wk post)", "Lau 2005", mean(lp$DLOGE < -CHB_POP$THE), "0.32", pw(0.32)[1], pw(0.32)[2])
add("T9", "T", "Peg-IFN HBeAg+ wk72 HBV DNA <1e5 copies", "Lau 2005", mean(lp$V * 5.82 < 1e5), "0.32", pw(0.32)[1], pw(0.32)[2])
add("T10", "T", "Peg-IFN HBeAg+ wk72 HBsAg loss", "Lau 2005 (16/542 seroconv.)", mean(lp$S < 0.05), "0.03", 0, 0.08)
ln <- at(last(chb_run(chb_pop(N, "eminus", seed = 26), chb_regimen("PEG"), end = 504, delta = 504)), 504)
add("T11", "T", "Peg-IFN HBeAg- wk72 HBV DNA <20,000 copies", "Marcellin 2004", mean(ln$V * 5.82 < 2e4), "0.43", pw(0.43)[1], pw(0.43)[2])
add("T12", "T", "Peg-IFN HBeAg- wk72 HBV DNA <400 copies", "Marcellin 2004", mean(ln$V < LLOQ_400c), "0.19", pw(0.19)[1], pw(0.19)[2])
add("T13", "T", "Peg-IFN HBeAg- wk72 HBsAg loss", "Marcellin 2004 (12/356)", mean(ln$S < 0.05), "0.034", 0, 0.084)

cat("\n== Long-term HBsAg kinetics on NUC (Zoutendijk 2011)\n")
zt <- function(co, seed) {
  o <- last(chb_run(chb_pop(200, co, seed = seed), chb_regimen("ETV"), end = 1095, delta = 365))
  y1 <- at(o, 365); y3 <- at(o, 1095)
  ok <- y1$V < LLOQ_300c
  slope <- (y1$LOGS - y3$LOGS)[ok] / 2
  ttl <- ifelse(slope > 0, (y3$LOGS[ok] - log10(0.05)) / slope + 3, Inf)
  median(ttl)
}
add("T14", "T", "Median predicted time to HBsAg loss on NUC, HBeAg+ (y)", "Zoutendijk 2011", zt("eplus", 27), "36", 18, 72)
add("T15", "T", "Median predicted time to HBsAg loss on NUC, HBeAg- (y)", "Zoutendijk 2011", zt("eminus", 28), "39", 19.5, 78)

cat("\n== Bepirovirsen on NA (B-Clear group 1)\n")
pb <- chb_pop(N, "eminus", seed = 29); pb$LS0 <- pmax(pb$LS0, 2.3)   # trial required HBsAg >100 IU/mL
t0 <- 3 * 365
ob <- last(chb_run(pb, chb_regimen("ETV+ASO", aso_start = t0), end = t0 + 336, delta = 365, add = t0 + c(0, 168, 336)))
eot <- at(ob, t0 + 168); sus <- at(ob, t0 + 336)
cat(sprintf("     (EOT HBsAg <0.05 & DNA <LLOQ: %.3f; mean HBsAg fall at EOT %.2f log)\n",
            mean(eot$S < 0.05 & eot$V < LLOQ_300c), mean(at(ob, t0)$LOGS - eot$LOGS)))
add("T16", "T", "Sustained HBsAg + HBV DNA loss 24 wk after 24-wk bepirovirsen", "Yuen 2022",
    mean(sus$S < 0.05 & sus$V < LLOQ_300c), "0.09", 0, 0.2)

cat("\n== Fibrosis (REVEAL natural history; Chang 2010; Marcellin 2013)\n")
rv <- function(lv, seed, n = 200) {
  p <- chb_pop(n, "eminus", seed = seed); p$LV0 <- lv; p$F0 <- pmax(rnorm(n, 1.0, 0.6), 0)
  p$LS0 <- 3.3
  last(chb_run(p, chb_regimen("none"), end = 365 * 13, delta = 365))
}
hi <- rv(6.5 - 0.765, 31); lo <- rv(2.0 - 0.765, 32)
add("C6", "C", "REVEAL >=1e6 copies: 11-y cirrhosis (F>=3.5)", "Iloeje 2006", mean(at(hi, 365 * 11)$FIB >= 3.5), "0.362", pw(0.362)[1], pw(0.362)[2])
add("T17", "T", "REVEAL <300 copies: 11-y cirrhosis (F>=3.5)", "Iloeje 2006", mean(at(lo, 365 * 11)$FIB >= 3.5), "0.045", 0, 0.125)
add("C7", "C", "REVEAL >=1e6 copies: 13-y cumulative HCC", "Chen 2006", mean(at(hi, 365 * 13)$CUMHCC), "0.149", 0.10, 0.20)
add("C8", "C", "REVEAL <300 copies: 13-y cumulative HCC", "Chen 2006", mean(at(lo, 365 * 13)$CUMHCC), "0.013", 0.005, 0.025)
pc <- rbind(chb_pop(140, "eplus", seed = 33), chb_pop(60, "eminus", seed = 34)); pc$ID <- seq_len(nrow(pc))
oc <- last(chb_run(pc, chb_regimen("ETV"), end = 365 * 6, delta = 365 * 6))
kc <- at(oc, 0)$FIB >= 1
add("C9", "C", "ETV ~6 y: >=1 Ishak pt (>=0.67 Metavir) improvement, baseline F>=1", "Chang 2010",
    mean((at(oc, 0)$FIB - at(oc, 365 * 6)$FIB)[kc] >= 0.67), "0.88", pw(0.88)[1], pw(0.88)[2])
pz <- chb_pop(200, "cirrhosis", seed = 35)
oz <- last(chb_run(pz, chb_regimen("TDF"), end = 365 * 5, delta = 365 * 5))
add("T18", "T", "TDF 5 y: cirrhotics no longer cirrhotic (fall >=0.67 Metavir)", "Marcellin 2013",
    mean(at(oz, 0)$FIB - at(oz, 365 * 5)$FIB >= 0.67), "0.74", pw(0.74)[1], pw(0.74)[2])

cat("\n== HCC under treatment (Liaw 2004; Hosaka 2013)\n")
hz <- function(o, t) { d <- at(o, t); mean(d$CUMHCC) }
lu <- last(chb_run(chb_pop(N, "cirrhosis", seed = 36), chb_regimen("none"), end = 985, delta = 985))
lt <- last(chb_run(chb_pop(N, "cirrhosis", seed = 36), chb_regimen("ETV"), end = 985, delta = 985))
add("C10", "C", "Advanced fibrosis, untreated: HCC by 32.4 mo", "Liaw 2004 placebo", hz(lu, 985), "0.074", 0.055, 0.095)
add("T19", "T", "Advanced fibrosis: HCC hazard ratio NUC vs placebo (ETV in model)", "Liaw 2004",
    log(1 - hz(lt, 985)) / log(1 - hz(lu, 985)), "0.49", 0.29, 0.69)
ph <- rbind(chb_pop(N / 2, "eminus", seed = 37), chb_pop(N / 2, "eplus", seed = 38)); ph$ID <- seq_len(nrow(ph))
ph$F0 <- pmin(pmax(rnorm(nrow(ph), 2.3, 1.0), 0), 4)
hu <- last(chb_run(ph, chb_regimen("none"), end = 1825, delta = 1825))
ht <- last(chb_run(ph, chb_regimen("ETV"), end = 1825, delta = 1825))
add("T20", "T", "Mixed cohort untreated 5-y HCC", "Hosaka 2013 control", hz(hu, 1825), "0.137", 0.09, 0.19)
add("T21", "T", "Mixed cohort ETV 5-y HCC", "Hosaka 2013", hz(ht, 1825), "0.037", 0.02, 0.06)
add("T22", "T", "HCC hazard ratio ETV vs untreated (5 y)", "Hosaka 2013 (95% CI 0.15-0.91)",
    log(1 - hz(ht, 1825)) / log(1 - hz(hu, 1825)), "0.37", 0.15, 0.91)

## ---------------- scenarios ----------------
cat("\n== Scenario summary (HBeAg+ cohort, N = 200, wk 48 / wk 72)\n")
ps <- chb_pop(200, "eplus", seed = 41)
sm <- do.call(rbind, lapply(names(chb_scenarios()), function(s) {
  sc <- chb_scenarios()[[s]]; args <- sc; args$arm <- NULL
  o <- last(chb_run(ps, do.call(chb_regimen, c(list(arm = sc$arm), args)), end = 504, delta = 168))
  a <- chb_endpoints(o, 336); b <- chb_endpoints(o, 504)
  data.frame(Scenario = s, und300_w48 = a$und300, eloss_w48 = a$eloss, sloss_w48 = a$sloss,
             und300_w72 = b$und300, eloss_w72 = b$eloss, sloss_w72 = b$sloss, ALTnorm_w48 = a$altnorm)
}))
print(format(sm, digits = 2), row.names = FALSE)

AA <- do.call(rbind, A)
write.csv(AA, "chb_validation_anchors.csv", row.names = FALSE)
cat("\nSUMMARY:", sum(AA$Result == "HIT"), "/", nrow(AA), "anchors hit;",
    "held-out tests (T):", sum(AA$Result == "HIT" & AA$Type == "T"), "/", sum(AA$Type == "T"),
    "; calibration (C):", sum(AA$Result == "HIT" & AA$Type == "C"), "/", sum(AA$Type == "C"), "\n")
sink()
