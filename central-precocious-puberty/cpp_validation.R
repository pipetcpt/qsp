# ==============================================================================
# cpp_validation.R — structural, internal and held-out checks for the CPP QSP
# model (v1.1, 2026-12-13 validation).
# Run from central-precocious-puberty/:
#     Rscript cpp_validation.R > cpp_validation_output.txt
# Writes cpp_calibration.csv.
# ==============================================================================
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
e <- new.env(); suppressMessages(sys.source("cpp_mrgsolve_model.R", envir = e))
attach(e, name = "cppmod", warn.conflicts = FALSE)

cat("CPP QSP v1.1 validation —", format(Sys.time(), "%Y-%m-%d %H:%M UTC", tz = "UTC"), "\n")
cat("mrgsolve", as.character(packageVersion("mrgsolve")), "· R", R.version$major, R.version$minor, "\n\n")

rows <- list()
chk <- function(id, type, what, model, target, pass, source) {
  rows[[length(rows) + 1]] <<- data.frame(id = id, type = type, check = what,
    model = as.character(model), target = target,
    result = ifelse(pass, "PASS", "MISS"), source = source)
  cat(sprintf("[%s] %-4s %-58s model %-26s target %-30s\n",
              ifelse(pass, "PASS", "MISS"), id, what, model, target))
}
f1 <- function(x) format(round(x, 1), nsmall = 1)
f2 <- function(x) format(round(x, 2), nsmall = 2)

# ------------------------------------------------------------------ runs
dN  <- sim_cpp(pheno_girl(MK_NORMAL))                                  # normal girl
dU  <- sim_cpp(pheno_girl(MK_CPP))                                     # untreated CPP
dT4 <- sim_cpp(pheno_girl(MK_CPP), ev_leup(11.25, 84, 7.4, 11.4), delta = 0.5)
dT5 <- sim_cpp(pheno_girl(MK_CPP), ev_leup(11.25, 84, 7.4, 12.4), delta = 0.5)
d1m <- sim_cpp(pheno_girl(MK_CPP), ev_leup(3.75, 28, 7.4, 12.4), delta = 0.25)
dHI <- sim_cpp(pheno_girl(MK_CPP), ev_hist(7.4, 12.4), delta = 0.5)
dBU <- sim_cpp(pheno_boy(MK_CPP), years = 17.5)
dBT <- sim_cpp(pheno_boy(MK_CPP), ev_leup(11.25, 84, 8, 13), years = 17.5)
dBN <- sim_cpp(pheno_boy(MK_NORMAL), years = 18.5)

# ============================================================== structural
# S1 — a normal child must have BA == CA at every age, BY CONSTRUCTION
ages <- seq(5.5, 13.5, 0.5)
dev  <- max(abs(sapply(ages, at_age, d = dN, col = "BA") - ages))
chk("S1", "structural", "Normal girl: bone age == chronological age (by construction)",
    paste0("max |BA-CA| ", f2(dev), " yr"), "< 0.25 yr", dev < 0.25,
    "Greulich-Pyle atlas is calibrated on normal children")
devm <- max(abs(sapply(ages, at_age, d = dBN, col = "BA") - ages))
chk("S2", "structural", "Normal boy: bone age == chronological age",
    paste0("max |BA-CA| ", f2(devm), " yr"), "< 0.25 yr", devm < 0.25, "same")

# S3 — plate reserve is monotone non-increasing and ends at 0 (irreversible)
mono <- max(diff(dU$GPRES)); chk("S3", "structural",
    "Growth-plate reserve never regenerates (dGPRES/dt <= 0)",
    signif(mono, 2), "<= 1e-9", mono <= 1e-9, "construction (the (-) arm)")

# S4 — height is frozen after fusion
hfz <- max(dU$HT[dU$CA_out > fusion_age(dU) + 0.5]) - adult_height(dU)
chk("S4", "structural", "No growth after epiphyseal fusion",
    paste0(signif(abs(hfz), 2), " cm"), "< 0.01 cm", abs(hfz) < 0.01, "construction")

# S5 — every scenario runs, no negative state (v1 could not run at all)
sc <- run_all_scenarios()
nbad <- sum(!is.finite(sc$adult_height))
chk("S5", "code", "All 16 scenarios run to completion in mrgsolve",
    paste0(nrow(sc) - nbad, "/", nrow(sc)), "16/16", nbad == 0 && nrow(sc) == 16,
    "v1: lsoda hit maxsteps at fusion; main() never finished")
st <- c("LH", "FSH", "E2", "TESTO", "IGF1", "UTV", "GPRES", "HT")
neg <- min(sapply(st, function(v) min(c(dU[[v]], dT5[[v]], dHI[[v]], dBT[[v]]))))
chk("S6", "structural", "No negative concentrations or states in any arm",
    signif(neg, 2), ">= -1e-12 (denormals allowed)", neg >= -1e-12, "-")

# S7 — the histrelin implant is replaced yearly, not stacked (v1.1 fix)
hmax <- max(dHI$HIMP); hend <- max(dHI$HIMP[dHI$CA_out > 12.5])
chk("S7", "code", "Histrelin reservoir <= 50 mg and 0 after explant",
    paste0("max ", round(hmax / 1000), " mg, post-stop ", round(hend / 1000), " mg"),
    "<= 50 mg; 0 mg after 12.4 y", hmax <= 50001 && hend < 1,
    "v1 stacked to 167 mg and suppressed until age 20")

# ============================================================== natural history
chk("N1", "held-out", "Normal girl: thelarche",
    paste0(f1(thelarche(dN)), " yr"), "9.7-10.4 yr (Eckert-Lind 2020)",
    thelarche(dN) >= 9.7 && thelarche(dN) <= 10.4, "PMID 32040143")
chk("N2", "held-out", "Normal girl: menarche",
    paste0(f1(menarche(dN)), " yr"), "12.4-13.2 yr",
    menarche(dN) >= 12.4 && menarche(dN) <= 13.2, "PMID 32040143 / population data")
chk("N3", "held-out", "Normal girl: adult height",
    paste0(f1(adult_height(dN)), " cm"), "162-166 cm",
    adult_height(dN) >= 162 && adult_height(dN) <= 166, "WHO/CDC female median")
chk("N4", "held-out", "Normal boy: adult height",
    paste0(f1(adult_height(dBN)), " cm"), "174-179 cm",
    adult_height(dBN) >= 174 && adult_height(dBN) <= 179, "WHO/CDC male median")
pk <- dN$CA_out[which.max(dN$GVo)]
chk("N5", "held-out", "Normal girl: age at peak height velocity",
    paste0(f1(pk), " yr"), "11.0-12.0 yr", pk >= 11 && pk <= 12, "Tanner growth charts")
chk("N6", "held-out", "Normal girl: peak growth velocity",
    paste0(f1(max(dN$GVo)), " cm/yr"), "8-9 cm/yr (model known to under-shoot)",
    max(dN$GVo) >= 8 && max(dN$GVo) <= 9, "Tanner; see cpp_references.md DISAGREE #1")
pkb <- dBN$CA_out[which.max(dBN$GVo)]
chk("N7", "held-out", "Normal boy: age at peak height velocity",
    paste0(f1(pkb), " yr"), "12.5-14.0 yr", pkb >= 12.5 && pkb <= 14, "Tanner")

# untreated CPP
r79 <- ba_ca_ratio(dU, 7, 9)
chk("N8", "held-out", "Untreated CPP girl: dBA/dCA at 7-9 y",
    f2(r79), "1.4-2.0", r79 >= 1.4 && r79 <= 2.0,
    "Silverman 2015 baseline BA/CA 1.42 (PMID 25803268)")
chk("N9", "held-out", "Untreated CPP girl: adult height",
    paste0(f1(adult_height(dU)), " cm"), "150-156 cm (untreated historical series)",
    adult_height(dU) >= 150 && adult_height(dU) <= 156, "PMID 10372696 historical group")
chk("N10", "held-out", "Untreated CPP: basal LH at 8 y is pubertal",
    paste0(f2(at_age(dU, 8, "LH")), " IU/L"), "> 0.3 IU/L",
    at_age(dU, 8, "LH") > 0.3, "Houk 2009 PMID 19482738")
chk("N11", "held-out", "Normal girl: basal LH at 8 y is prepubertal",
    paste0(f2(at_age(dN, 8, "LH")), " IU/L"), "< 0.3 IU/L",
    at_age(dN, 8, "LH") < 0.3, "Neely 1995 PMID 7608809")
chk("N12", "held-out", "Untreated CPP: uterine volume at 8 y",
    paste0(f1(at_age(dU, 8, "UTV")), " mL"), "> 4 mL (pubertal uterus)",
    at_age(dU, 8, "UTV") > 4, "de Vries 2011 PMID 21228561")
chk("N13", "structural", "Untreated CPP: BMD Z-score is ELEVATED for chronological age",
    f2(max(dU$BMDZ)), "> 0", max(dU$BMDZ) > 0, "Boot 1998 PMID 9467543")

# ============================================================== on therapy
hU <- adult_height(dU)
chk("T1", "held-out", "GnRHa from 7.4 y: adult height",
    paste0(f1(adult_height(dT5)), " cm"), "159-162 cm",
    adult_height(dT5) >= 159 && adult_height(dT5) <= 162,
    "Klein 2001 159.8 (PMID 11600530); Heger 1999 160.6 (PMID 10372699... see refs)")
chk("T2", "held-out", "GnRHa from 7.4 y: gain vs untreated counterfactual",
    paste0("+", f1(adult_height(dT5) - hU), " cm"), "+4 to +9 cm",
    (adult_height(dT5) - hU) >= 4 && (adult_height(dT5) - hU) <= 9,
    "Carel 1999 +4.8 vs PAH, +8.3 vs historical (PMID 10372696)")
lh9 <- at_age(dT5, 9, "LH"); e29 <- at_age(dT5, 9, "E2")
chk("T3", "held-out", "On GnRHa: basal LH suppressed",
    paste0(f2(lh9), " IU/L"), "< 0.3 IU/L", lh9 < 0.3, "Eugster 2007 PMID 17327379")
chk("T4", "held-out", "On GnRHa: oestradiol suppressed",
    paste0(f1(e29), " pg/mL"), "< 10 pg/mL (Eugster: 24.5 -> 5.9)",
    e29 < 10, "PMID 17327379")
rT <- ba_ca_ratio(dT5, 8.4, 11.4)
chk("T5", "held-out", "On GnRHa: dBA/dCA falls below 1",
    f2(rT), "< 1.0 (Silverman 1.42 -> 1.18 at 48 mo)", rT < 1.0, "PMID 25803268")
gvT <- gv_mean(dT5, 8.4, 11.4)
chk("T6", "held-out", "On GnRHa: growth velocity falls to 3.5-6 cm/yr",
    paste0(f1(gvT), " cm/yr"), "3.5-6 cm/yr", gvT >= 3.5 && gvT <= 6,
    "Carel 2009 consensus PMID 19332438 / clinical experience")
# the monitoring trap.  BETWEEN children, growth velocity tracks the gain
# (both are set by the plate reserve left at the start); the trap is
# WITHIN-subject.  Both directions are checked here.
sf <- a2_sign_flip(c(6.6, 7.0, 7.5, 8.0, 8.5, 9.0, 9.5, 10.0))
set.seed(2026); nv <- 60
vm <- runif(nv, 0.30, 0.60); vb <- runif(nv, 5.0, 6.5); vh <- rnorm(nv, 108, 4)
vp <- do.call(rbind, lapply(seq_len(nv), function(i) {
  p <- pheno_girl(vm[i], BA00 = vb[i], HT00 = vh[i])
  du <- sim_cpp(p); dt <- sim_cpp(p, ev_leup(11.25, 84, 7.5, 12.0), delta = 1)
  data.frame(gv = gv_mean(dt, 7.8, 9.8), dba = ba_ca_ratio(dt, 7.8, 9.8),
             gain = adult_height(dt) - adult_height(du))
}))
rgv <- cor(vp$gv, vp$gain); rba <- cor(vp$dba, vp$gain)
chk("T7", "held-out", "Virtual cohort: GV tracks gain POSITIVELY, dBA/dCA negatively",
    paste0("r(GV) ", f2(rgv), ", r(dBA/dCA) ", f2(rba), ", n = ", nv),
    "r(GV) > 0 and r(dBA/dCA) < 0", rgv > 0 && rba < 0,
    "corrects the v1 header claim of a NEGATIVE cohort correlation")
# within-subject: adequate (q28d) vs inadequate (q56d) in the SAME child
dOK <- sim_cpp(pheno_girl(MK_CPP), ev_leup(3.75, 28, 7.5, 12.0), delta = 0.5)
dNG <- sim_cpp(pheno_girl(MK_CPP), ev_leup(3.75, 84, 7.5, 12.0), delta = 0.5)
sep <- function(v) abs(mean(dNG[[v]][dNG$CA_out > 7.8 & dNG$CA_out < 11]) /
                       mean(dOK[[v]][dOK$CA_out > 7.8 & dOK$CA_out < 11]) - 1) * 100
sgv <- sep("GVo"); slh <- sep("LH")
chk("T8", "structural", "Within-subject: LH separates adequate/inadequate, GV barely",
    paste0("GV ", f1(sgv), " % vs LH ", f1(slh), " %"), "LH separation > 3x GV",
    slh > 3 * sgv, "the monitoring trap, as restated in v1.1")
# recovery after stopping
st4 <- 11.4; aft <- dT4$CA_out > st4
mLH <- 12 * (age_first(dT4, aft & dT4$LH > 1.0) - st4)
chk("T9", "held-out", "Axis recovery: months from last depot to LH > 1 IU/L",
    paste0(f1(mLH), " mo"), "2-12 mo", mLH >= 2 && mLH <= 12,
    "Lazar 2007 PMID 17579199; Heger 1999")
mMen <- 12 * (menarche(dT4) - st4)
chk("T10", "held-out", "Menarche interval after stopping GnRHa",
    paste0(f1(mMen), " mo"), "9-20 mo",  mMen >= 9 && mMen <= 20,
    "Pasquino 2008 0.9+/-0.4 yr (PMID 17940112); Hwangbo 2025 17.2+/-5.5 mo (PMID 40049673)")
menT <- menarche(dT4)
chk("T11", "held-out", "Age at menarche in treated CPP",
    paste0(f1(menT), " yr"), "12.0-13.6 yr", menT >= 12.0 && menT <= 13.6,
    "Heger 1999 12.3+/-1.4; Pasquino 13.6+/-1.1; Hwangbo 12.7+/-0.6")
chk("T12", "held-out", "BMD Z falls during suppression and recovers afterwards",
    paste0("nadir ", f2(min(dT4$BMDZ)), ", adult ", f2(tail(dT4$BMDZ, 1))),
    "nadir < 0, adult > -0.5", min(dT4$BMDZ) < 0 && tail(dT4$BMDZ, 1) > -0.5,
    "Boot 1998 PMID 9467543; van der Sluis 2002 PMID 11836277")
chk("T13", "held-out", "Treated CPP boy: adult height and gain",
    paste0(f1(adult_height(dBT)), " cm, +", f1(adult_height(dBT) - adult_height(dBU)), " cm"),
    "169-174 cm, gain > 0", adult_height(dBT) >= 169 && adult_height(dBT) <= 174 &&
      adult_height(dBT) > adult_height(dBU), "Klein 2001 171.1 cm; Cho 2026 PMID 41787710 173.6 cm")

# ============================================================== pharmacology
fl <- a4_flare(7.5)
chk("P1", "structural", "Agonist produces a FLARE, antagonist does not",
    paste0("agonist peak LH ", f2(fl["agonist", "peak_LH_14d"]),
           " vs antagonist ", f2(fl["antagonist", "peak_LH_14d"]), " IU/L"),
    "agonist > antagonist", fl["agonist", "peak_LH_14d"] > fl["antagonist", "peak_LH_14d"],
    "AINT = 1.6 > 1 (super-agonism); Conn 1991 PMID 1922209")
chk("P2", "held-out", "Flare has resolved by day 28 (LH back below 0.3)",
    f2(fl["agonist", "LH_day28"]), "< 0.3 IU/L", fl["agonist", "LH_day28"] < 0.3,
    "clinical: suppression by 1 month (Eugster 2007)")
rsmin <- min(d1m$RS[d1m$CA_out > 7.6 & d1m$CA_out < 12.4])
chk("P3", "structural", "Suppression works by LOSS of the sensitised receptor pool",
    paste0("RS min ", f2(rsmin)), "< 0.20 (predicted RSss ~0.09-0.11)", rsmin < 0.20,
    "KREC/(KREC+KDES*fa); Conn 1991")
pkl <- a5_formulations()
mC  <- pkl$mean_Cp[pkl$formulation == "leuprolide 3.75 mg q28d"]
chk("P4", "held-out", "Leuprolide 3.75 mg q28d mean steady-state concentration",
    paste0(f2(mC), " ng/mL"), "0.5-1.5 ng/mL",  mC >= 0.5 && mC <= 1.5,
    "Mostafa 2020 PMID 31024444 exposure-response; CLL 140 L/d")
hC <- pkl$mean_Cp[pkl$formulation == "histrelin 50 mg implant q12mo"]
chk("P5", "structural", "Histrelin implant is flat (zero-order, no peak or trough)",
    paste0(f2(hC), " ng/mL constant"), "= 65/130 = 0.50 ng/mL",
    abs(hC - 0.5) < 0.02, "Eugster 2007 PMID 17327379")
naf <- pkl[pkl$formulation == "nafarelin nasal 1800 ug/d", ]
chk("P6", "held-out", "Nafarelin nasal is the weakest formulation (F = 2.1 %)",
    paste0("occupancy ", f2(naf$mean_occ), ", gain +", f1(naf$gain), " cm"),
    "lowest occupancy of all formulations",
    naf$mean_occ == min(pkl$mean_occ[pkl$mean_occ > 0]), "F = 2.1 % intranasal")
spread <- max(pkl$adult_height[pkl$mean_occ > 0.4]) - min(pkl$adult_height[pkl$mean_occ > 0.4])
chk("P7", "held-out", "All adequately dosed depots give the same adult height",
    paste0("spread ", f2(spread), " cm"), "< 1 cm", spread < 1,
    "Fuld 2011 PMID 21798557: no difference in E2, GV or BA between depot doses")

# ============================================================== the thesis
chk("X1", "structural", "THE SIGN FLIP: gain falls monotonically with start age",
    paste0("+", f1(max(sf$gain)), " cm at BA ", f1(sf$start_BA[1]),
           " -> +", f1(min(sf$gain)), " cm at BA ", f1(tail(sf$start_BA, 1))),
    "monotone decreasing, crossing ~0", all(diff(sf$gain) < 0) && min(sf$gain) < 0.5,
    "Carel 1999/Klein 2001: earlier start -> greater final height")
sl <- a10_slow_variant()
chk("X2", "structural", "Slowly progressive variant gains least from treatment",
    paste0("+", f1(sl$gain[sl$MK0 == 0.76]), " cm at MK0 0.76 vs +",
           f1(sl$gain[sl$MK0 == 0.34]), " cm at MK0 0.34"),
    "monotone decreasing in MK0", all(diff(sl$gain) < 0),
    "Palmert 1999 / Latronico 2016 PMID 26852256: no benefit in slowly progressive CPP")
mas <- a7_peripheral()
chk("X3", "structural", "McCune-Albright: GnRHa alone is structurally unreachable",
    paste0("GnRHa gain ", f2(mas$gain[mas$strategy == "leuprolide 11.25 q12wk"]),
           " cm vs AI ", f1(mas$gain[mas$strategy == "potent AI (letrozole-like)"]), " cm"),
    "GnRHa gain < 0.5 cm, AI gain > 5 cm",
    mas$gain[mas$strategy == "leuprolide 11.25 q12wk"] < 0.5 &&
      mas$gain[mas$strategy == "potent AI (letrozole-like)"] > 5,
    "Feuillan 2007 PMID 17405850; Eugster 2003 PMID 12915825")
bo <- a8_boys()
chk("X4", "held-out", "Boys: AI alone preserves testosterone but blocks E2",
    paste0("T ", f1(bo$mean_T[bo$strategy == "anastrozole-like AI alone"]),
           " ng/dL, E2 ", f1(bo$mean_E2[bo$strategy == "anastrozole-like AI alone"]), " pg/mL"),
    "T stays pubertal (> 200), E2 < 10",
    bo$mean_T[bo$strategy == "anastrozole-like AI alone"] > 200 &&
      bo$mean_E2[bo$strategy == "anastrozole-like AI alone"] < 10,
    "Hero 2005 PMID 16189252; Mauras 2008 PMID 18165285")
gh <- a9_gh_addon()
dgh <- gh$gain[gh$arm == "GnRHa+rhGH" & gh$start == 7.2] - gh$gain[gh$arm == "GnRHa" & gh$start == 7.2]
chk("X5", "held-out", "rhGH add-on to GnRHa adds a few cm, rhGH alone does not",
    paste0("+", f1(dgh), " cm vs GnRHa alone; rhGH alone +",
           f1(gh$gain[gh$arm == "rhGH alone" & gh$start == 7.2]), " cm"),
    "add-on benefit 1-4 cm and < GnRHa alone",
    dgh >= 1 && dgh <= 4 && gh$gain[gh$arm == "rhGH alone" & gh$start == 7.2] <
      gh$gain[gh$arm == "GnRHa" & gh$start == 7.2],
    "Pasquino 1999 PMID 10022399 (+4.2 cm vs GnRHa alone)")
# Bayley-Pinneau over-prediction (a known, declared disagreement)
bp <- pah_bp(at_age(dU, 7.4, "HT"), at_age(dU, 7.4, "BA"))
chk("X6", "structural", "Bayley-Pinneau over-predicts the model's own integrated height",
    paste0("BP ", f1(bp), " cm vs model ", f1(hU), " cm"),
    "BP > model (declared disagreement #3)", bp > hU,
    "Bayley 1952 PMID 14918032; see cpp_references.md")

# ============================================================== write out
cal <- do.call(rbind, rows)
write.csv(cal, "cpp_calibration.csv", row.names = FALSE)
np <- sum(cal$result == "PASS")
cat(sprintf("\n%d/%d checks pass (%d structural/code, %d held-out).\n", np, nrow(cal),
            sum(cal$type %in% c("structural", "code")), sum(cal$type == "held-out")))
if (np < nrow(cal)) {
  cat("\nMISSES:\n"); print(cal[cal$result != "PASS", c("id", "check", "model", "target")], right = FALSE)
}
cat("\nScenario table:\n"); print(sc, digits = 4)
