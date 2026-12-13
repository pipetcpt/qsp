# =============================================================================
# cs_validation.R — validation of the cardiogenic-shock QSP model v2
# Independent virtual populations (seed 2026); fitted values read from cs_fit.csv.
# Run from cardiogenic-shock/:  Rscript cs_validation.R > cs_validation_output.txt
# Writes cs_calibration.csv
# =============================================================================
source("cs_mrgsolve_model.R")
mod <- cs_apply_fit(build_cs())
N <- 400
chk <- list()
add <- function(id, group, check, source, target, model, pass) {
  chk[[length(chk) + 1]] <<- data.frame(id = id, group = group, check = check, source = source,
    target = as.character(target), model = as.character(model), pass = isTRUE(pass))
  cat(sprintf("[%s] %-5s %-62s target %-18s model %-22s\n", ifelse(isTRUE(pass), "PASS", "MISS"),
              id, substr(check, 1, 62), target, model))
}
f1 <- function(x, d = 1) formatC(x, format = "f", digits = d)
pc <- function(x) paste0(f1(100*x), " %")

# ============================ STRUCTURAL =====================================
cat("\n== Structural ==\n")
sc <- run_cs_scenarios(mod, end = 720, delta = 1)
add("S1", "structural", "compiles; all 12 scenarios run 30 days", "-", "12/12",
    paste0(length(unique(sc$Scenario)), "/12"), length(unique(sc$Scenario)) == 12 && max(sc$time) == 720)
h <- mod %>% param(AAR = 0, NEC0 = 0) %>% mrgsim(end = 720, delta = 6) %>% as_tibble()
st <- c("NE","EPI","DA","DOBU","MIL","LEVO","OR55","OR96","AVP","PRESS","VSA","VSV","VP","ISC","NECR",
        "STUN","SNS","ANG","DAMP","IL6","NO","VTOT","LAC","KINJ","CRM","LINJ","ISF")
drift <- max(sapply(st, function(s) max(abs(h[[s]] - h[[s]][1]))/max(1, abs(h[[s]][1]))))
add("S2", "structural", "healthy subject (AAR 0) is an exact fixed point (30 d)", "-", "< 1e-9",
    signif(drift, 2), drift < 1e-9)
add("S3", "structural", "healthy set point MAP/CO/PCWP/RAP", "physiology", "90/5.0/10/5",
    paste(f1(h$MAP[1]), f1(h$CO[1], 2), f1(h$PCWP[1]), f1(h$RAP[1]), sep = "/"),
    abs(h$MAP[1] - 90) < 0.1 && abs(h$CO[1] - 5) < 0.01)
typ <- sc %>% filter(!grepl("^1 |^2 ", Scenario))
neg <- min(typ$VSA, typ$VSV, typ$VP, typ$ISC + 1e-9, typ$STUN + 1e-9, typ$NE, typ$MIL, typ$LEVO, typ$VTOT)
add("S4", "structural", "no negative volumes/amounts in the treated scenarios", "-", ">= 0",
    signif(neg, 3), neg > -1e-6)
# volume conservation: circulation volume changes only through the reservoir exchange
vb <- mod %>% param(cs_typical) %>% param(REVT = 6, ECMO = 1, IMP = 0, TDEV = 5) %>%
  mrgsim(end = 8, delta = 1/600) %>% as_tibble()
vtot_c <- vb$VSA + vb$VSV + vb$VP
add("S5", "structural", "ECMO/Impella flows conserve circulating volume", "-", "|dV| < 1 mL",
    paste0(f1(max(abs(diff(vtot_c[vb$time > 5.1 & vb$time < 5.2]))), 3), " mL/6 s"),
    max(abs(diff(vtot_c[vb$time > 5.1 & vb$time < 5.2]))) < 1)
add("S6", "structural", "number of ODE states", "CLAUDE.md >= 15", ">= 15",
    length(mod@cmtL), length(mod@cmtL) >= 15)

# ================================ PK =========================================
cat("\n== PK ==\n")
pk <- function(pars, end, delta = 1/60) mod %>% param(AAR = 0, NEC0 = 0, PRESSON = 0, TINO = 0, TADM = 0) %>%
  param(pars) %>% mrgsim(end = end, delta = delta) %>% as_tibble()
thalf <- function(t, c) { i <- which(c > 0); fit <- lm(log(c[i]) ~ t[i]); log(2)/-coef(fit)[2] }
p1 <- pk(list(PRESSON = 1, MAPT = 200, PMAX = 0.1, KTIT = 100), 3, 1/600)
nss <- p1$cNEo[nrow(p1)]
add("P1", "PK", "NE Css at 0.1 ug/kg/min (CL 1.3 L/min)", "Beloeil 2005", "~6 ng/mL (0.1x80x60/80)", f1(nss, 2),
    abs(nss - 0.1*80*60/80) < 0.3)
d1 <- pk(list(DOBU_INF = 5, INODUR = 2), 2.5, 1/600); dd <- d1 %>% filter(time > 2.02, time < 2.2)
add("P2", "PK", "dobutamine t1/2", "Kates & Leier 1978", "2.37 min", paste(f1(60*thalf(dd$time, dd$cDOBo), 2), "min"),
    abs(60*thalf(dd$time, dd$cDOBo) - 2.37) < 0.3)
m1 <- pk(list(MIL_INF = 0.5, INODUR = 48), 60, 0.25); mm <- m1 %>% filter(time > 49, time < 58)
add("P3", "PK", "milrinone t1/2 (normal renal function)", "label", "2.3 h", paste(f1(thalf(mm$time, mm$cMILo), 2), "h"),
    abs(thalf(mm$time, mm$cMILo) - 2.3) < 0.5)
add("P4", "PK", "milrinone Css at 0.5 ug/kg/min", "label (CL 0.13 L/kg/h)", "~230 ng/mL", f1(m1$cMILo[m1$time == 48], 0),
    abs(m1$cMILo[m1$time == 48] - 231) < 25)
l1 <- pk(list(LEVO_INF = 0.1, LEVODUR = 24), 400, 0.25)
ll <- l1 %>% filter(time > 25, time < 29); lo <- l1 %>% filter(time > 250, time < 400)
add("P5", "PK", "levosimendan t1/2", "Puttonen 2007/2008", "0.9 h", paste(f1(thalf(ll$time, ll$cLEVo), 2), "h"),
    abs(thalf(ll$time, ll$cLEVo) - 0.9) < 0.25)
add("P6", "PK", "OR-1896 t1/2", "Antila 2004", "81 h", paste(f1(thalf(lo$time, lo$cORo), 0), "h"),
    abs(thalf(lo$time, lo$cORo) - 81) < 12)
tmax <- l1$time[which.max(l1$cORo)]
add("P7", "PK", "OR-1896 peaks after the 24-h infusion ends", "Antila 2004; Kivikko 2003", "> 24 h",
    paste(f1(tmax, 0), "h"), tmax > 24)
add("P8", "PK", "levosimendan Css at 0.1 ug/kg/min", "label", "~30 ng/mL", f1(l1$cLEVo[l1$time == 23], 1),
    abs(l1$cLEVo[l1$time == 23] - 30) < 8)

# ============================ FITTED (re-check) ===============================
cat("\n== Fitted (validation population) ==\n")
fitv <- read.csv("cs_fit.csv")
pop <- cs_screen(mod, cs_vpop(2400, seed = 2026, arrest_p = 0.45),
                 crit = quote(LAC > 2 & (MAP < 70 | CI < 2.2))) %>% head(N)
cat("validation population n =", nrow(pop), "\n")
std <- cs_trial_arm(mod, pop, list(REVT = 6))
iab <- cs_trial_arm(mod, pop, list(REVT = 6, IABP = 1))
add("F1", "fitted", "IABP-SHOCK II control 30-d mortality", "Thiele 2012", "41.3 %", pc(mean(std$M30)),
    abs(mean(std$M30) - 0.413) < 0.04)
add("F2", "fitted", "IABP-SHOCK II control 12-mo mortality", "Thiele 2013", "51.4 %", pc(mean(std$M365)),
    abs(mean(std$M365) - 0.514) < 0.04)
add("F3", "fitted", "arrhythmia on NE (SOAP II NE arm)", "De Backer 2010", "12.4 %", pc(mean(std$PARR)),
    abs(mean(std$PARR) - 0.124) < 0.02)

# ============================ HELD-OUT =======================================
cat("\n== Held-out: haemodynamics ==\n")
base36 <- run_cs(mod, list(REVT = 6), end = 40, delta = 1)
at <- function(d, t, v) d[[v]][d$time == t]
milr <- run_cs(mod, list(REVT = 6, TINO = 30, INODUR = 100, MIL_INF = 0.5), end = 40, delta = 1)
dobr <- run_cs(mod, list(REVT = 6, TINO = 30, INODUR = 100, DOBU_INF = 5), end = 40, delta = 1)
dp_m <- at(milr, 33, "PCWP")/at(base36, 33, "PCWP") - 1; dp_d <- at(dobr, 33, "PCWP")/at(base36, 33, "PCWP") - 1
add("H1", "held-out", "milrinone lowers PCWP more than dobutamine (0-3 h)", "Karlsberg 1996", "-53 % vs -31 %",
    paste(pc(dp_m), "vs", pc(dp_d)), dp_m < dp_d)
iabr <- run_cs(mod, list(REVT = 6, IABP = 1, TDEV = 30), end = 40, delta = 1)
dci_i <- at(iabr, 31, "CI")/at(base36, 31, "CI") - 1
add("H2", "held-out", "IABP: no meaningful CI change", "Prondzinsky 2012", "n.s. (< +10 %)", pc(dci_i), abs(dci_i) < 0.10)
impr <- run_cs(mod, list(REVT = 6, IMP = 1, TDEV = 30), end = 40, delta = 1)
add("H3", "held-out", "Impella CP: PCWP falls and native LV output falls (unloading)", "Burkhoff 2015 (physiology)",
    "PCWP down, LV SV down", paste0("PCWP ", f1(at(base36, 31, "PCWP")), "->", f1(at(impr, 31, "PCWP")),
    "; LV CO ", f1(at(base36, 31, "COL"), 2), "->", f1(at(impr, 31, "COL"), 2)),
    at(impr, 31, "PCWP") < at(base36, 31, "PCWP") && at(impr, 31, "COL") < at(base36, 31, "COL"))
ecr <- run_cs(mod, list(REVT = 6, ECMO = 1, TDEV = 30), end = 40, delta = 1)
add("H4", "held-out", "VA-ECMO: afterload rises, PCWP not lowered, native LV output falls", "Burkhoff 2015 (physiology)",
    "PCWP >=, LV CO down", paste0("PCWP ", f1(at(base36, 31, "PCWP")), "->", f1(at(ecr, 31, "PCWP")),
    "; LV CO ", f1(at(base36, 31, "COL"), 2), "->", f1(at(ecr, 31, "COL"), 2)),
    at(ecr, 31, "PCWP") >= at(base36, 31, "PCWP") - 0.5 && at(ecr, 31, "COL") < at(base36, 31, "COL"))

cat("\n== Held-out: trials ==\n")
# --- IABP-SHOCK II IABP arm ---
rr <- mean(iab$M30)/mean(std$M30)
add("H5", "held-out", "IABP-SHOCK II: IABP vs control RR, 30 d", "Thiele 2012", "0.96 (0.79-1.17)", f1(rr, 2), rr >= 0.79 && rr <= 1.17)
add("H6", "held-out", "IABP-SHOCK II: 12-mo RR", "Thiele 2013", "1.01 (0.86-1.18)",
    f1(mean(iab$M365)/mean(std$M365), 2), between(mean(iab$M365)/mean(std$M365), 0.86, 1.18))
# --- SHOCK trial: ERV vs IMS (IABP in 86 % -> all) ---
pop_s <- cs_screen(mod, cs_vpop(2400, seed = 2027, arrest_p = 0.30),
                   crit = quote(MAP < 70 & CI < 2.2), tadm = 6) %>% head(N)
erv <- cs_trial_arm(mod, pop_s, list(TADM = 6, REVT = 9, IABP = 1, TDEV = 6), rev_p = 0.77)
ims <- cs_trial_arm(mod, pop_s, list(TADM = 6, REVT = 8, IABP = 1, TDEV = 6), rev_p = 0.32)
add("H7", "held-out", "SHOCK: ERV 30-d mortality", "Hochman 1999", "46.7 %", pc(mean(erv$M30)), abs(mean(erv$M30) - 0.467) < 0.08)
add("H8", "held-out", "SHOCK: IMS 30-d mortality", "Hochman 1999", "56.0 %", pc(mean(ims$M30)), abs(mean(ims$M30) - 0.56) < 0.08)
add("H9", "held-out", "SHOCK: 6-mo mortality ERV vs IMS", "Hochman 1999", "50.3 vs 63.1 %",
    paste(pc(mean(erv$M180)), "vs", pc(mean(ims$M180))),
    abs(mean(erv$M180) - 0.503) < 0.08 && abs(mean(ims$M180) - 0.631) < 0.08)
# --- DanGer Shock: STEMI-CS, no comatose OHCA, lactate >= 2.5 ---
pop_d <- cs_screen(mod, cs_vpop(2400, seed = 2028, arrest_p = 0.0),
                   crit = quote(LAC >= 2.5 & (MAP < 70 | CI < 2.2))) %>% head(N)
dc <- cs_trial_arm(mod, pop_d, list(REVT = 6))
di <- cs_trial_arm(mod, pop_d, list(REVT = 6, IMP = 1, TDEV = 5))
add("H10", "held-out", "DanGer: control 180-d mortality", "Moller 2024", "58.5 %", pc(mean(dc$M180)), abs(mean(dc$M180) - 0.585) < 0.08)
add("H11", "held-out", "DanGer: Impella 180-d mortality", "Moller 2024", "45.8 %", pc(mean(di$M180)), abs(mean(di$M180) - 0.458) < 0.08)
rrd <- mean(di$M180)/mean(dc$M180)
add("H12", "held-out", "DanGer: Impella vs control (180 d)", "Moller 2024", "HR 0.74 (0.55-0.99)", paste("RR", f1(rrd, 2)), rrd >= 0.55 && rrd <= 0.99)
# --- ECLS-SHOCK: 78 % resuscitated, lactate >= 3 ---
pop_e <- cs_screen(mod, cs_vpop(4000, seed = 2029, arrest_p = 0.78, sev = 0.10),
                   crit = quote(LAC >= 3 & (MAP < 70 | CI < 2.2))) %>% head(N)
ec <- cs_trial_arm(mod, pop_e, list(REVT = 6))
ee <- cs_trial_arm(mod, pop_e, list(REVT = 6, ECMO = 1, TDEV = 5))
add("H13", "held-out", "ECLS-SHOCK: control 30-d mortality", "Thiele 2023", "49.0 %", pc(mean(ec$M30)), abs(mean(ec$M30) - 0.49) < 0.08)
rre <- mean(ee$M30)/mean(ec$M30)
add("H14", "held-out", "ECLS-SHOCK: ECLS vs control RR (30 d)", "Thiele 2023", "0.98 (0.80-1.18)", f1(rre, 2), rre >= 0.80 && rre <= 1.18)
cat("   ECLS-SHOCK admission lactate median", f1(median(pop_e$LAC)), "(trial median 6.8)\n")
# --- DOREMI: milrinone vs dobutamine ---
pop_m <- cs_screen(mod, cs_vpop(2400, seed = 2030, arrest_p = 0.1, sev = -0.03),
                   crit = quote(LAC > 2 | MAP < 65)) %>% head(N)
md <- cs_trial_arm(mod, pop_m, list(REVT = 6, DOBU_INF = 5, INODUR = 96))
mm <- cs_trial_arm(mod, pop_m, list(REVT = 6, MIL_INF = 0.375, INODUR = 96))
rrm <- mean(mm$M30)/mean(md$M30)
add("H15", "held-out", "DOREMI: milrinone vs dobutamine death RR", "Mathew 2021", "0.85 (0.60-1.21)",
    paste0(f1(rrm, 2), " (", pc(mean(mm$M30)), " vs ", pc(mean(md$M30)), ")"), rrm >= 0.60 && rrm <= 1.21)
# --- SOAP II: dopamine arrhythmia; Levy: epinephrine ---
da <- cs_trial_arm(mod, pop, list(REVT = 6, PTYPE = 3))
add("H16", "held-out", "SOAP II: arrhythmia on dopamine", "De Backer 2010", "24.1 %", pc(mean(da$PARR)), abs(mean(da$PARR) - 0.241) < 0.05)
add("H17", "held-out", "SOAP II CS subgroup: dopamine mortality >= NE", "De Backer 2010", "higher with DA",
    paste(pc(mean(da$M30)), "vs", pc(mean(std$M30))), mean(da$M30) >= mean(std$M30))
ep <- cs_trial_arm(mod, pop, list(REVT = 6, PTYPE = 2))
add("H18", "held-out", "Levy 2018: HR at 24 h higher with epinephrine", "Levy 2018", "EPI > NE",
    paste(f1(mean(ep$HR24)), "vs", f1(mean(std$HR24))), mean(ep$HR24) > mean(std$HR24) + 2)
add("H19", "held-out", "Levy 2018: lactate at 24 h higher with epinephrine", "Levy 2018", "EPI > NE",
    paste(f1(mean(ep$LAC24), 2), "vs", f1(mean(std$LAC24), 2)), mean(ep$LAC24) > mean(std$LAC24))
add("H20", "held-out", "Levy 2018: refractory shock EPI vs NE", "Levy 2018", "37 % vs 7 %",
    paste(pc(mean(ep$REFR)), "vs", pc(mean(std$REFR))), mean(ep$REFR) > 2*mean(std$REFR))
# --- prognostic markers ---
hi <- std$LAC8 >= 3.1
hr8 <- mean(std$M30[hi])/mean(std$M30[!hi])
add("H21", "held-out", "lactate at 8 h >= 3.1: mortality ratio", "Fuernau 2020", "HR 2.89 (2.10-3.97)", f1(hr8, 2), hr8 >= 2.10 && hr8 <= 3.97)
# levosimendan: LIDO-type haemodynamic response at 24 h (CO +30 % and PCWP -25 %)
lv <- run_cs(mod, list(REVT = 6, TINO = 30, LEVO_INF = 0.1, LEVODUR = 24), end = 60, delta = 1)
db <- run_cs(mod, list(REVT = 6, TINO = 30, DOBU_INF = 5, INODUR = 24), end = 60, delta = 1)
add("H22", "held-out", "LIDO: levosimendan lowers PCWP more than dobutamine at 24 h", "Follath 2002", "28 % vs 15 % responders",
    paste0("PCWP ", f1(at(lv, 54, "PCWP")), " vs ", f1(at(db, 54, "PCWP"))), at(lv, 54, "PCWP") < at(db, 54, "PCWP"))

calib <- bind_rows(chk)
write.csv(calib, "cs_calibration.csv", row.names = FALSE)
cat("\nSUMMARY:", sum(calib$pass), "/", nrow(calib), "checks pass\n")
print(table(calib$group, calib$pass))
