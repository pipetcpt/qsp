## =============================================================================
## ADPKD — QSP dashboard (v2)
## -----------------------------------------------------------------------------
## Sources adpkd_mrgsolve_model.R (v2, 21 ODE states, hours), so the app and the
## validation script run exactly the same model.
##
## Tabs
##   1 Patient profile      archetype / phenotype, Mayo-type class, run summary
##   2 PK                   tolvaptan / everolimus / SSA / lisinopril concentrations
##   3 PD key indicators    V2R occupancy, AVP, cAMP, mTORC1, growth signal
##   4 Clinical endpoints   TKV, htTKV, eGFR (measured and off-drug), CKD stage
##   5 Scenario comparison  the 11 prebuilt regimens side by side
##   6 Biomarkers & safety  urine osmolality / volume, copeptin, injury index, SBP, liver
##   7 Long-term projection untreated vs treated course to ESKD from the current age
##   8 Virtual trial        drug vs control in a TEMPO / REPRISE / DIPAK-like population
##   9 Validation           adpkd_calibration.csv written by adpkd_validate()
##
## Run:  shiny::runApp("adpkd/adpkd_shiny_app.R")
## Educational / research use only — not for clinical decision-making.
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)

.adpkd_dir <- if (file.exists("adpkd_mrgsolve_model.R")) "." else "adpkd"
source(file.path(.adpkd_dir, "adpkd_mrgsolve_model.R"), local = FALSE)
mod <- adpkd_load()
CAL_FILE <- file.path(.adpkd_dir, "adpkd_calibration.csv")

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = NA))
PAL <- c("#2c6fbb", "#c0392b", "#27884a", "#8e44ad", "#d98a00", "#16a085", "#7f8c8d",
         "#c2185b", "#5d4037", "#1a237e", "#827717")

long <- function(d, vars, labels = vars, x = d$year) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(x = x, value = d[[vars[i]]], var = labels[i])))
}
lineplot <- function(d, vars, labels, ylab, hl = NULL, title = NULL, xlab = "Year", x = d$year) {
  dd <- long(d, vars, labels, x); dd$var <- factor(dd$var, levels = labels)
  p <- ggplot(dd, aes(x, value, colour = var)) + geom_line(linewidth = 0.8) +
    scale_colour_manual(values = PAL, name = NULL) + labs(x = xlab, y = ylab, title = title) + THEME
  for (h in hl) p <- p + geom_hline(yintercept = h, linetype = 2, colour = "grey45", linewidth = 0.4)
  p
}
ckd_stage <- function(e) as.character(cut(e, c(-Inf, 15, 30, 45, 60, 90, Inf),
                                          c("G5", "G4", "G3b", "G3a", "G2", "G1"), right = FALSE))
mayo_class <- function(age, httkv) {   # Irazabal 2015 class from htTKV and age (htTKV0 150 mL/m)
  r <- (httkv / 150)^(1 / max(age, 1)) - 1
  as.character(cut(r, c(-Inf, 0.015, 0.03, 0.045, 0.06, Inf), c("1A", "1B", "1C", "1D", "1E")))
}

build_reg <- function(input) {
  reg <- list()
  if (input$tlv != "none") reg$tlv <- as.numeric(strsplit(input$tlv, "/")[[1]])
  if (input$evr > 0) reg$evr <- input$evr
  if (input$ssa != "none") reg$ssa <- input$ssa_mg
  if (input$lis > 0) reg$lis <- input$lis
  if (input$start > 0) reg$start_day <- input$start * 365.25
  reg
}
build_par <- function(input) {
  list(AGE0 = input$age, TKV0 = input$tkv, GR = input$gr / 100, EGFR0 = input$egfr, SBP0 = input$sbp,
       UOSM0 = input$uosm, LCYST0 = input$lcyst, KNI = input$kni, WATER = input$water,
       BPADD = input$bpadd, SSA_DRUG = if (input$ssa == "lan") 2 else 1)
}

run_user <- function(input) {
  par <- build_par(input); reg <- build_reg(input)
  out <- adpkd_run(mod, par, reg, input$years, delta = 24 * 7)
  ctl <- adpkd_run(mod, modifyList(par, list(WATER = 0, BPADD = 0)), list(), input$years, delta = 24 * 7)
  pkd <- adpkd_run(mod, par, modifyList(reg, list(start_day = 0)), years = 84 / 365.25, delta = 0.5)
  pkd$day <- pkd$time / 24
  list(out = out, ctl = ctl, pk = pkd, par = par, reg = reg)
}

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("ADPKD — QSP model v2 (cAMP / mTOR cyst growth, nephron loss, tolvaptan · mTORi · SSA · ACEi)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      actionButton("go", "Run simulation", class = "btn-primary", width = "100%"), hr(),
      h4("Patient"),
      selectInput("arch", "Archetype", setNames(names(ADPKD_PATIENTS), sapply(ADPKD_PATIENTS, `[[`, "label"))),
      sliderInput("age", "Age (years)", 18, 70, 39),
      sliderInput("tkv", "Total kidney volume (mL)", 400, 6000, 1700, step = 50),
      sliderInput("gr", "Untreated cyst growth (%/year)", 1, 12, 6.5, step = 0.1),
      sliderInput("egfr", "eGFR (mL/min/1.73 m2)", 15, 130, 81),
      sliderInput("sbp", "Untreated SBP (mmHg)", 100, 170, 128),
      sliderInput("uosm", "Untreated urine osmolality (mOsm/kg)", 250, 900, 480, step = 10),
      sliderInput("kni", "Nephron-loss multiplier", 0.3, 3, 1, step = 0.05),
      sliderInput("lcyst", "Hepatic cyst volume (mL; 0 = no PLD)", 0, 8000, 0, step = 100),
      h4("Treatment"),
      selectInput("tlv", "Tolvaptan (AM/PM mg)", c("None" = "none", "45/15" = "45/15", "60/30" = "60/30", "90/30" = "90/30"), selected = "90/30"),
      sliderInput("evr", "Everolimus (mg twice daily; 0 = none)", 0, 5, 0, step = 0.25),
      selectInput("ssa", "Somatostatin analogue", c("None" = "none", "Lanreotide autogel" = "lan", "Octreotide LAR" = "oct")),
      conditionalPanel("input.ssa != 'none'", sliderInput("ssa_mg", "SSA dose every 28 days (mg)", 10, 120, 120, step = 10)),
      sliderInput("lis", "Lisinopril (mg once daily; 0 = none)", 0, 40, 0, step = 5),
      sliderInput("bpadd", "Extra SBP lowering by add-on drugs (mmHg)", 0, 25, 0),
      sliderInput("water", "Extra water intake (L/day)", 0, 3, 0, step = 0.25),
      sliderInput("start", "Treatment starts at year", 0, 5, 0, step = 0.5),
      sliderInput("years", "Simulated years", 1, 15, 3)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("t_prof"), tableOutput("t_sum"),
                 p("Control = same patient untreated. Off-drug eGFR removes the reversible haemodynamic component (as after the REPRISE washout).")),
        tabPanel("2 PK", br(), plotOutput("p_pk", height = 340), plotOutput("p_pk_day", height = 300)),
        tabPanel("3 PD key indicators", br(), plotOutput("p_occ", height = 300), plotOutput("p_sig", height = 300)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_tkv", height = 300), plotOutput("p_egfr", height = 300),
                 tableOutput("t_end")),
        tabPanel("5 Scenario comparison", br(),
                 selectInput("scn_pat", "Patient", setNames(names(ADPKD_PATIENTS), sapply(ADPKD_PATIENTS, `[[`, "label"))),
                 sliderInput("scn_years", "Years", 1, 10, 3),
                 actionButton("scn_go", "Run all scenarios"), br(), br(),
                 plotOutput("p_scn", height = 520), tableOutput("t_scn")),
        tabPanel("6 Biomarkers & safety", br(), plotOutput("p_urine", height = 300), plotOutput("p_bio", height = 300),
                 tableOutput("t_bio")),
        tabPanel("7 Long-term projection", br(),
                 p("Course from the current age to age 85 or ESKD (eGFR < 15) with and without the selected regimen."),
                 actionButton("lt_go", "Run projection"), br(), br(),
                 plotOutput("p_lt", height = 360), tableOutput("t_lt")),
        tabPanel("8 Virtual trial", br(),
                 fluidRow(column(4, selectInput("vt_pop", "Population", c("TEMPO 3:4" = "tempo", "REPRISE" = "reprise",
                   "HALT-PKD A" = "halta", "DIPAK 1" = "dipak", "Walz 2010" = "walz", "CRISP" = "crisp"))),
                   column(4, sliderInput("vt_n", "Patients per arm", 20, 200, 60, step = 20)),
                   column(4, sliderInput("vt_years", "Years", 1, 5, 3))),
                 p("The active arm receives the regimen selected in the sidebar; the control arm receives nothing."),
                 actionButton("vt_go", "Run virtual trial"), br(), br(),
                 tableOutput("t_vt"), plotOutput("p_vt", height = 300)),
        tabPanel("9 Validation", br(), uiOutput("cal_head"), tableOutput("t_cal"))
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {
  observeEvent(input$arch, {
    p <- ADPKD_PATIENTS[[input$arch]]$par
    updateSliderInput(session, "age", value = p$AGE0); updateSliderInput(session, "tkv", value = p$TKV0)
    updateSliderInput(session, "gr", value = 100 * p$GR); updateSliderInput(session, "egfr", value = p$EGFR0)
    updateSliderInput(session, "sbp", value = p$SBP0)
    updateSliderInput(session, "uosm", value = if (is.null(p$UOSM0)) 480 else p$UOSM0)
    updateSliderInput(session, "lcyst", value = if (is.null(p$LCYST0)) 0 else p$LCYST0)
  })

  sim <- eventReactive(input$go, run_user(input), ignoreNULL = FALSE)

  output$t_prof <- renderTable({
    s <- sim(); p <- s$par; o <- s$out
    data.frame(Item = c("Age (y)", "TKV (mL)", "htTKV (mL/m, height 1.75 m)", "Mayo-type class (Irazabal 2015)",
                        "eGFR (mL/min/1.73 m2)", "CKD stage", "Untreated cyst growth (%/y)", "SBP (mmHg)",
                        "Liver volume (mL)", "Regimen"),
               Value = c(p$AGE0, p$TKV0, round(p$TKV0 / 1.75), mayo_class(p$AGE0, p$TKV0 / 1.75), p$EGFR0,
                         ckd_stage(p$EGFR0), 100 * p$GR, p$SBP0, round(o$LIVER[1]),
                         if (length(s$reg)) paste(names(s$reg), sapply(s$reg, paste, collapse = "/"), collapse = "; ") else "none"))
  })
  output$t_sum <- renderTable({
    s <- sim(); o <- s$out; c0 <- s$ctl; n <- nrow(o); y <- o$year[n]
    data.frame(Endpoint = c("TKV growth (%/y)", "TKV at end (mL)", "eGFR at end (mL/min/1.73 m2)",
                            "Off-drug eGFR slope (mL/min/1.73 m2/y)", "SBP at end (mmHg)"),
               Regimen = c(round(100 * ((o$TKVt[n] / o$TKVt[1])^(1 / y) - 1), 2), round(o$TKVt[n]), round(o$EGFR[n], 1),
                           round((o$EGFR_S[n] - o$EGFR_S[1]) / y, 2), round(o$SBP[n], 1)),
               Control = c(round(100 * ((c0$TKVt[n] / c0$TKVt[1])^(1 / y) - 1), 2), round(c0$TKVt[n]), round(c0$EGFR[n], 1),
                           round((c0$EGFR_S[n] - c0$EGFR_S[1]) / y, 2), round(c0$SBP[n], 1)))
  })

  output$p_pk <- renderPlot({
    d <- sim()$pk
    vars <- c("C_TLV", "C_EVR", "C_SSA", "C_LIS"); labs <- c("Tolvaptan", "Everolimus (blood)", "SSA", "Lisinopril")
    keep <- sapply(vars, function(v) max(d[[v]]) > 0)
    if (!any(keep)) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    lineplot(d, vars[keep], labs[keep], "Concentration (ng/mL)", x = d$day, xlab = "Day", title = "First 12 weeks") +
      facet_wrap(~var, scales = "free_y")
  })
  output$p_pk_day <- renderPlot({
    d <- sim()$pk; d <- d[d$day >= 20 & d$day <= 22, ]
    if (max(d$C_TLV) <= 0) return(ggplot() + annotate("text", 0, 0, label = "Tolvaptan not selected") + theme_void())
    ggplot(d, aes((time - 480), C_TLV)) + geom_line(colour = PAL[1], linewidth = 0.9) +
      labs(x = "Hour after AM dose (days 21-22)", y = "Tolvaptan (ng/mL)", title = "Split-dose tolvaptan at steady state") + THEME
  })
  output$p_occ <- renderPlot({
    d <- sim()$pk; d <- d[d$day <= 28, ]
    lineplot(d, c("V2OCC"), c("V2R occupancy (%)"), "%", x = d$day, xlab = "Day", hl = 90)
  })
  output$p_sig <- renderPlot({
    o <- sim()$out
    lineplot(o, c("AVP", "CAMP", "MTOR", "GROWTH"), c("AVP / copeptin", "Epithelial cAMP", "mTORC1", "Cyst growth signal G"),
             "Relative to untreated (= 1)", hl = 1)
  })

  output$p_tkv <- renderPlot({
    s <- sim(); d <- rbind(data.frame(year = s$out$year, v = s$out$TKVt, arm = "Regimen"),
                           data.frame(year = s$ctl$year, v = s$ctl$TKVt, arm = "Control"))
    ggplot(d, aes(year, v, colour = arm)) + geom_line(linewidth = 0.9) + scale_colour_manual(values = PAL[c(7, 1)], name = NULL) +
      labs(x = "Year", y = "TKV (mL)") + THEME
  })
  output$p_egfr <- renderPlot({
    s <- sim(); d <- rbind(data.frame(year = s$out$year, v = s$out$EGFR, arm = "Regimen (measured)"),
                           data.frame(year = s$out$year, v = s$out$EGFR_S, arm = "Regimen (off-drug)"),
                           data.frame(year = s$ctl$year, v = s$ctl$EGFR, arm = "Control"))
    ggplot(d, aes(year, v, colour = arm)) + geom_line(linewidth = 0.9) + scale_colour_manual(values = PAL[c(7, 1, 3)], name = NULL) +
      geom_hline(yintercept = c(60, 30, 15), linetype = 2, colour = "grey55") +
      labs(x = "Year", y = "eGFR (mL/min/1.73 m2)") + THEME
  })
  output$t_end <- renderTable({
    o <- sim()$out; i <- unique(c(1, which(abs(o$year - round(o$year)) < 0.01 & o$year > 0.5)))
    data.frame(Year = round(o$year[i]), Age = round(o$AGE[i], 1), TKV_mL = round(o$TKVt[i]), htTKV = round(o$HTTKV[i]),
               eGFR = round(o$EGFR[i], 1), eGFR_offdrug = round(o$EGFR_S[i], 1), Stage = ckd_stage(o$EGFR[i]))
  })

  scn <- eventReactive(input$scn_go, adpkd_simulate_scenarios(mod, input$scn_pat, input$scn_years), ignoreNULL = FALSE)
  output$p_scn <- renderPlot({
    d <- scn(); d$scenario <- factor(d$scenario, levels = unique(d$scenario))
    dd <- rbind(data.frame(year = d$year, v = d$TKVt, s = d$scenario, k = "TKV (mL)"),
                data.frame(year = d$year, v = d$EGFR_S, s = d$scenario, k = "Off-drug eGFR"),
                data.frame(year = d$year, v = d$SBP, s = d$scenario, k = "SBP (mmHg)"),
                data.frame(year = d$year, v = d$GROWTH, s = d$scenario, k = "Growth signal G"))
    ggplot(dd, aes(year, v, colour = s)) + geom_line(linewidth = 0.7) + facet_wrap(~k, scales = "free_y") +
      scale_colour_manual(values = PAL, name = NULL) + labs(x = "Year", y = NULL) + THEME +
      guides(colour = guide_legend(ncol = 3))
  })
  output$t_scn <- renderTable({
    d <- scn(); y <- max(d$year)
    do.call(rbind, lapply(split(d, factor(d$scenario, levels = unique(d$scenario))), function(x) {
      f <- x[1, ]; l <- x[nrow(x), ]
      data.frame(Scenario = f$scenario, TKV_growth_pct_y = round(100 * ((l$TKVt / f$TKVt)^(1 / y) - 1), 2),
                 eGFR_end = round(l$EGFR, 1), offdrug_slope = round((l$EGFR_S - f$EGFR_S) / y, 2),
                 SBP_end = round(l$SBP, 1), Uosm_trough = round(l$UOSM24))
    }))
  })

  output$p_urine <- renderPlot({
    d <- sim()$pk; d <- d[d$day <= 28, ]
    dd <- rbind(data.frame(x = d$day, v = d$UOSM24, k = "24-h urine osmolality (mOsm/kg)"),
                data.frame(x = d$day, v = d$UVOL, k = "Urine flow (L/day equivalent)"))
    ggplot(dd, aes(x, v)) + geom_line(colour = PAL[1]) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Aquaresis") + THEME
  })
  output$p_bio <- renderPlot({
    o <- sim()$out
    dd <- rbind(data.frame(x = o$year, v = o$INJ, k = "Injury / MCP-1 index"),
                data.frame(x = o$year, v = o$SBP, k = "SBP (mmHg)"),
                data.frame(x = o$year, v = o$COPEPTIN, k = "Copeptin (relative)"),
                data.frame(x = o$year, v = o$LIVER, k = "Liver volume (mL)"))
    ggplot(dd, aes(x, v)) + geom_line(colour = PAL[2]) + facet_wrap(~k, scales = "free_y", ncol = 4) +
      labs(x = "Year", y = NULL) + THEME
  })
  output$t_bio <- renderTable({
    s <- sim(); d <- s$pk; d <- d[d$time >= 480 & d$time < 504, ]
    data.frame(Marker = c("Mean V2R occupancy, day 21 (%)", "24-h urine volume, day 21 (L)", "Trough urine osmolality, day 21 (mOsm/kg)",
                          "Copeptin, day 21 (fold)", "Reversible GFR factor, day 21", "ANG II (relative), end of run"),
               Value = round(c(mean(d$V2OCC), mean(d$UVOL), d$UOSM24[1], mean(d$AVP), d$HEMO[nrow(d)],
                               tail(s$out$ANG2, 1)), 2))
  })

  lt <- eventReactive(input$lt_go, {
    par <- build_par(input); reg <- build_reg(input); yrs <- max(5, 85 - input$age)
    rbind(cbind(adpkd_run(mod, par, list(), yrs, delta = 24 * 91), arm = "Untreated"),
          cbind(adpkd_run(mod, par, reg, yrs, delta = 24 * 91), arm = "Selected regimen"))
  }, ignoreNULL = FALSE)
  output$p_lt <- renderPlot({
    d <- lt()
    ggplot(d, aes(AGE, EGFR, colour = arm)) + geom_line(linewidth = 0.9) + geom_hline(yintercept = 15, linetype = 2) +
      scale_colour_manual(values = PAL[c(1, 7)], name = NULL) + labs(x = "Age (years)", y = "eGFR (mL/min/1.73 m2)") + THEME
  })
  output$t_lt <- renderTable({
    d <- lt()
    do.call(rbind, lapply(split(d, d$arm), function(x) {
      i <- which(x$EGFR < 15)[1]
      data.frame(Arm = x$arm[1], Age_at_ESKD = if (is.na(i)) "not reached by 85" else format(round(x$AGE[i], 1)),
                 TKV_at_60_mL = round(x$TKVt[which.min(abs(x$AGE - 60))]))
    }))
  })

  vt <- eventReactive(input$vt_go, {
    vp <- adpkd_vpop(input$vt_n, input$vt_pop, seed = 3)
    par <- list(SSA_DRUG = if (input$ssa == "lan") 2 else 1, WATER = input$water, BPADD = input$bpadd)
    y <- input$vt_years
    list(c = adpkd_trial(mod, vp, list(), y, par = list(SSA_DRUG = par$SSA_DRUG)),
         a = adpkd_trial(mod, vp, modifyList(build_reg(input), list(start_day = NULL)), y, par = par), y = y)
  }, ignoreNULL = TRUE)
  output$t_vt <- renderTable({
    r <- vt(); y <- r$y
    f <- function(o, lab) data.frame(Arm = lab, N = sum(o$time == 0), TKV_growth_pct_y = round(mean(tkv_rate(o, y)), 2),
                                     eGFR_change_per_y = round(mean(d_at(o, "EGFR", y)) / y, 2),
                                     offdrug_eGFR_change_per_y = round(mean(d_at(o, "EGFR_S", y)) / y, 2),
                                     SBP_change = round(mean(d_at(o, "SBP", y)), 1))
    rbind(f(r$c, "Control"), f(r$a, "Active (sidebar regimen)"))
  })
  output$p_vt <- renderPlot({
    r <- vt(); y <- r$y
    d <- rbind(data.frame(arm = "Control", g = tkv_rate(r$c, y)), data.frame(arm = "Active", g = tkv_rate(r$a, y)))
    ggplot(d, aes(g, fill = arm)) + geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
      scale_fill_manual(values = PAL[c(1, 7)], name = NULL) + labs(x = "Annual TKV growth (%)", y = "Patients") + THEME
  })

  output$cal_head <- renderUI({
    if (!file.exists(CAL_FILE)) return(p("Run Rscript adpkd_mrgsolve_model.R to create adpkd_calibration.csv."))
    t <- read.csv(CAL_FILE); p(sprintf("%d of %d targets within range (use = calibration / prediction / structural).", sum(t$pass), nrow(t)))
  })
  output$t_cal <- renderTable({ if (file.exists(CAL_FILE)) read.csv(CAL_FILE) })
}

shinyApp(ui, server)
