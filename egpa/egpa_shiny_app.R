# =============================================================================
# EGPA QSP - Shiny dashboard (v2.0, 2026-12-18)
#
# The app does NOT carry its own copy of the model: it sources
# egpa_mrgsolve_model.R, so the dashboard, the stand-alone script and the
# validation suite (egpa_validation_checks.R) all run the same ODEs.
#
# Run:  shiny::runApp("egpa_shiny_app.R")   (from the egpa/ folder)
# Packages: shiny, mrgsolve, dplyr, ggplot2, DT
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(ggplot2)
  library(DT)
})

.app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(.app_dir, "egpa_mrgsolve_model.R"))) .app_dir <- getwd()
source(file.path(.app_dir, "egpa_mrgsolve_model.R"))  # demo block is skipped when sourced
`%||%` <- function(a, b) if (is.null(a)) b else a
MOD <- egpa_model()

PAL <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
         "#000000", "#F0E442", "#999999", "#882255", "#44AA99", "#117733")
theme_q <- function() theme_bw(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

kpi_box <- function(title, value, sub = NULL, col = "#0072B2") {
  div(style = paste0("border-left:6px solid ", col,
                     ";padding:8px 12px;margin:4px;background:#f7f9fb;border-radius:4px;"),
      div(style = "font-size:12px;color:#555;", title),
      div(style = "font-size:24px;font-weight:600;", value),
      if (!is.null(sub)) div(style = "font-size:11px;color:#777;", sub))
}

BIOLOGICS <- c("None", "Mepolizumab 300 mg q4w", "Mepolizumab 100 mg q4w", "Benralizumab 30 mg q4w")

# ---- Build parameters and events from UI inputs -------------------------------
patient_pars <- function(inp) {
  list(DZ = inp$dz, FCHR = inp$fchr, ANCAPOS = as.numeric(isTRUE(inp$anca)), DA = inp$da,
       CARD_S = inp$card, W_A13 = inp$a13, EC50_G = inp$ec50)
}

regimen <- function(inp) {
  e <- list()
  n <- ceiling(inp$years * 13) + 1
  if (inp$bio == "Mepolizumab 300 mg q4w") e <- c(e, list(dose_mepo(300, 0, n)))
  if (inp$bio == "Mepolizumab 100 mg q4w") e <- c(e, list(dose_mepo(100, 0, n)))
  if (inp$bio == "Benralizumab 30 mg q4w") e <- c(e, list(dose_benra(30, 0, n)))
  if (isTRUE(inp$rtx)) e <- c(e, list(dose_rtx(0)))
  if (isTRUE(inp$cyc)) e <- c(e, list(dose_cyc(0)))
  p <- list(P_ENTRY = inp$pred0, T_HOLD = 21,
            ADAPT = if (inp$taper == "BVAS-driven (taper + rescue)") 1 else 0,
            P_FLOOR = inp$floor, K_TAPX = 0.02)
  list(param = p, ev = if (length(e)) Reduce(c, e) else NULL)
}

regimen_label <- function(inp) {
  x <- c(if (inp$pred0 > 0) sprintf("prednisone %g mg/d (%s)", inp$pred0, inp$taper),
         if (inp$bio != "None") inp$bio, if (isTRUE(inp$rtx)) "rituximab 1 g x2",
         if (isTRUE(inp$cyc)) "cyclophosphamide 6 pulses")
  if (length(x) == 0) "Untreated" else paste(x, collapse = " + ")
}

simulate <- function(inp, reg, delta = 1, untreated = FALSE) {
  days <- round(inp$years * 365)
  m <- do.call(param, c(list(MOD), patient_pars(inp), if (untreated) list(P_ENTRY = 0, ADAPT = 0) else reg$param))
  o <- if (untreated || is.null(reg$ev)) mrgsim_df(m, end = days, delta = delta)
       else mrgsim_df(m, events = as.ev(reg$ev), end = days, delta = delta)
  o <- o[!duplicated(o$time, fromLast = TRUE), ]
  o$weeks <- o$time / 7
  o
}

remission_weeks <- function(o, lim = 4) sum(o$BVAS < 1 & o$PDOSE_mg <= lim & o$time > 0) * mean(diff(o$time)) / 7

# =============================================================================
ui <- fluidPage(
  titlePanel("EGPA QSP model v2.0 - eosinophils, IL-5, vasculitis and glucocorticoid sparing"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("pheno", "Phenotype preset", names(PHENOTYPES)),
      sliderInput("dz", "Th2/ILC2 drive in the active phase (x healthy)", 1, 15, 6, 0.5),
      sliderInput("fchr", "Chronic drive after induction (fraction of active)", 0.05, 1, 0.3, 0.05),
      checkboxInput("anca", "MPO-ANCA positive", FALSE),
      sliderInput("da", "Plasmablast / ANCA drive", 0.2, 3, 1, 0.1),
      sliderInput("card", "Myocardial susceptibility", 0, 1, 0, 0.1),
      sliderInput("a13", "IL-5-independent airway disease (IL-13/IgE)", 0, 0.9, 0.45, 0.05),
      sliderInput("ec50", "GC potency EC50 (prednisolone ng/mL; higher = resistant)", 10, 150, 40, 5),
      hr(),
      h4("Treatment"),
      sliderInput("pred0", "Starting prednisone (mg/d)", 0, 80, 60, 2.5),
      selectInput("taper", "GC taper", c("BVAS-driven (taper + rescue)", "Fixed exponential taper")),
      conditionalPanel("input.taper == 'Fixed exponential taper'",
        sliderInput("floor", "Fixed taper floor (mg/d)", 0, 20, 5, 0.5)),
      selectInput("bio", "Anti-IL-5 pathway biologic", BIOLOGICS),
      checkboxInput("rtx", "Rituximab 1 g day 0 + 14", FALSE),
      checkboxInput("cyc", "Cyclophosphamide 15 mg/kg x6", FALSE),
      sliderInput("years", "Duration (years)", 0.5, 4, 2, 0.5),
      actionButton("run", "Run simulation", class = "btn-primary"),
      helpText("Educational/research model. Not for clinical decisions.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          br(), fluidRow(uiOutput("kpis")),
          h4("Untreated (active-phase) steady state of this patient"),
          tableOutput("t_profile"),
          plotOutput("p_bvas_main", height = 320)),
        tabPanel("2 PK",
          plotOutput("p_pk_gc", height = 300),
          plotOutput("p_pk_bio", height = 300),
          tableOutput("t_pk")),
        tabPanel("3 Eosinophils & IL-5 (PD)",
          plotOutput("p_eos", height = 520),
          tableOutput("t_eos")),
        tabPanel("4 Clinical endpoints",
          plotOutput("p_endp", height = 480),
          tableOutput("t_endp")),
        tabPanel("5 Scenario comparison",
          br(),
          selectInput("cmp_var", "Variable",
                      c("BVAS" = "BVAS", "Prednisone dose (mg/d)" = "PDOSE_mg",
                        "Blood eosinophils (/uL)" = "EOSB", "Cumulative prednisone (g)" = "GCUM",
                        "FEV1 (% pred)" = "FEV1", "MPO-ANCA (IU/mL)" = "ANCA",
                        "B cells (/uL)" = "BC", "Neuropathy impairment (%)" = "NIS")),
          actionButton("run_all", "Run all 12 scenarios"),
          plotOutput("p_cmp", height = 420),
          DTOutput("t_cmp")),
        tabPanel("6 Biomarkers",
          plotOutput("p_bio1", height = 300),
          plotOutput("p_bio2", height = 300)),
        tabPanel("7 Virtual trial & calibration",
          br(),
          p("Virtual relapsing/refractory EGPA population (MIRRA design): newly diagnosed patients receive",
            "1 mg/kg prednisone with a BVAS-driven taper for a year; those still on 7.5-50 mg/d enter a",
            "52-week trial of add-on placebo, mepolizumab or benralizumab."),
          fluidRow(column(4, sliderInput("vp_n", "Source population size", 200, 1000, 400, 100)),
                   column(4, br(), actionButton("run_trial", "Run virtual trial"))),
          tableOutput("t_trial"),
          plotOutput("p_trial", height = 320),
          h4("Calibration targets (egpa_validation_checks.R)"),
          verbatimTextOutput("model_txt"),
          DTOutput("t_cal"))
      )
    )
  )
)

# =============================================================================
server <- function(input, output, session) {

  observeEvent(input$pheno, {
    p <- modifyList(list(DZ = 6, ANCAPOS = 0, DA = 1, CARD_S = 0, W_A13 = 0.45), PHENOTYPES[[input$pheno]])
    updateSliderInput(session, "dz", value = p$DZ)
    updateCheckboxInput(session, "anca", value = p$ANCAPOS == 1)
    updateSliderInput(session, "da", value = p$DA)
    updateSliderInput(session, "card", value = p$CARD_S)
    updateSliderInput(session, "a13", value = p$W_A13)
  })

  snapshot <- function() {
    list(dz = input$dz %||% 6, fchr = input$fchr %||% 0.3, anca = isTRUE(input$anca), da = input$da %||% 1,
         card = input$card %||% 0, a13 = input$a13 %||% 0.45, ec50 = input$ec50 %||% 40,
         pred0 = input$pred0 %||% 60, taper = input$taper %||% "BVAS-driven (taper + rescue)",
         floor = input$floor %||% 5, bio = input$bio %||% "None", rtx = isTRUE(input$rtx),
         cyc = isTRUE(input$cyc), years = input$years %||% 2)
  }

  sim <- eventReactive(input$run, {
    inp <- snapshot(); reg <- regimen(inp)
    list(inp = inp, reg = reg, out = simulate(inp, reg), base = simulate(inp, reg, untreated = TRUE))
  }, ignoreNULL = FALSE)

  # ---- Tab 1 -----------------------------------------------------------------
  output$kpis <- renderUI({
    s <- sim(); o <- s$out; n <- nrow(o)
    tagList(
      column(3, kpi_box("BVAS start -> end", sprintf("%.0f -> %.1f", o$BVAS[1], o$BVAS[n]),
                        if (o$BVAS[n] < 1) "BVAS 0 (remission)" else "active", col = "#D55E00")),
      column(3, kpi_box("Prednisone at end (mg/d)", sprintf("%.1f", o$PDOSE_mg[n]),
                        sprintf("cumulative %.1f g", o$GCUM[n]), col = "#0072B2")),
      column(3, kpi_box("Blood eosinophils (/uL)", sprintf("%.0f -> %.0f", o$EOSB[1], o$EOSB[n]), col = "#CC79A7")),
      column(3, kpi_box("Weeks in remission (BVAS 0, pred <= 4)", sprintf("%.0f", remission_weeks(o)),
                        sprintf("of %.0f weeks", max(o$weeks)), col = "#009E73")))
  })

  output$t_profile <- renderTable({
    b <- sim()$base[1, ]
    data.frame(Quantity = c("Blood eosinophils", "Free serum IL-5", "Tissue eosinophils (x healthy)",
                            "Total IgE", "MPO-ANCA", "BVAS", "FEV1", "Regimen"),
               Value = c(sprintf("%.0f /uL", b$EOSB), sprintf("%.1f pg/mL", b$IL5_FREE), sprintf("%.0f", b$EOST),
                         sprintf("%.0f IU/mL", b$IGE), sprintf("%.0f IU/mL", b$ANCA), sprintf("%.0f", b$BVAS),
                         sprintf("%.0f %% pred", b$FEV1), regimen_label(sim()$inp)))
  })

  output$p_bvas_main <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(weeks = s$out$weeks, v = s$out$BVAS, w = "BVAS", arm = "Treated"),
               data.frame(weeks = s$base$weeks, v = s$base$BVAS, w = "BVAS", arm = "Untreated"),
               data.frame(weeks = s$out$weeks, v = s$out$PDOSE_mg, w = "Prednisone (mg/d)", arm = "Treated"))
    ggplot(d, aes(weeks, v, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~w, scales = "free_y") + scale_colour_manual(values = PAL[c(2, 9)]) +
      labs(x = "Weeks", y = NULL, colour = NULL, title = "Disease activity and glucocorticoid dose") + theme_q()
  })

  # ---- Tab 2: PK -------------------------------------------------------------
  output$p_pk_gc <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(w = o$weeks, v = o$PDOSE_mg, k = "Prednisone dose (mg/d)"),
               data.frame(w = o$weeks, v = o$PRED_ngmL, k = "Prednisolone, daily-average (ng/mL)"),
               data.frame(w = o$weeks, v = o$CYC / 40, k = "Cyclophosphamide (mg/L)"))
    ggplot(d, aes(w, v)) + geom_line(colour = PAL[1], linewidth = 0.9) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Weeks", y = NULL, title = "Glucocorticoid and cyclophosphamide") + theme_q()
  })

  output$p_pk_bio <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(w = o$weeks, v = o$CM_ugmL, k = "Mepolizumab (ug/mL)"),
               data.frame(w = o$weeks, v = o$CB_ugmL, k = "Benralizumab (ug/mL)"),
               data.frame(w = o$weeks, v = o$CR_ugmL, k = "Rituximab (ug/mL)"))
    ggplot(d, aes(w, v)) + geom_line(colour = PAL[2], linewidth = 0.9) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Weeks", y = NULL, title = "Monoclonal antibodies") + theme_q()
  })

  output$t_pk <- renderTable({
    o <- sim()$out
    data.frame(Drug = c("Mepolizumab", "Benralizumab", "Rituximab", "Prednisolone (daily average)"),
               Cmax = c(max(o$CM_ugmL), max(o$CB_ugmL), max(o$CR_ugmL), max(o$PRED_ngmL)),
               At_end = c(tail(o$CM_ugmL, 1), tail(o$CB_ugmL, 1), tail(o$CR_ugmL, 1), tail(o$PRED_ngmL, 1)),
               Unit = c("ug/mL", "ug/mL", "ug/mL", "ng/mL"))
  }, digits = 3)

  # ---- Tab 3: eosinophils ----------------------------------------------------
  output$p_eos <- renderPlot({
    o <- sim()$out
    vars <- c(EOSB = "Blood eosinophils (/uL)", EOST = "Tissue eosinophils (x healthy)",
              E2 = "IL-5Ra+ marrow eosinophils (x healthy)", IL5_FREE = "Free IL-5 (pg/mL)",
              IL5T = "Total IL-5, free + bound (pg/mL)", TH2 = "Th2/ILC2 activity (x healthy)")
    d <- do.call(rbind, lapply(names(vars), function(v) data.frame(w = o$weeks, v = o[[v]], k = vars[[v]])))
    ggplot(d, aes(w, v)) + geom_line(colour = PAL[4], linewidth = 0.9) +
      facet_wrap(~k, scales = "free_y", ncol = 3) + labs(x = "Weeks", y = NULL) + theme_q()
  })

  output$t_eos <- renderTable({
    o <- sim()$out; n <- nrow(o)
    vv <- c("EOSB", "EOST", "IL5_FREE", "IL5T", "TH2")
    data.frame(Marker = c("Blood eosinophils", "Tissue eosinophils", "Free IL-5", "Total IL-5", "Th2/ILC2"),
               Baseline = sapply(vv, function(v) o[[v]][1]), End = sapply(vv, function(v) o[[v]][n]),
               Change_pct = sapply(vv, function(v) 100 * (o[[v]][n] / o[[v]][1] - 1)))
  }, digits = 1)

  # ---- Tab 4: clinical endpoints ---------------------------------------------
  output$p_endp <- renderPlot({
    s <- sim(); o <- s$out; b <- s$base
    vars <- c(BVAS = "BVAS", FEV1 = "FEV1 (% predicted)", LVEF = "LVEF (%)", EGFR = "eGFR",
              NIS = "Neuropathy impairment (%)", VDI = "Damage index (VDI-like)")
    d <- do.call(rbind, lapply(names(vars), function(v)
      rbind(data.frame(w = o$weeks, v = o[[v]], k = vars[[v]], arm = "Treated"),
            data.frame(w = b$weeks, v = b[[v]], k = vars[[v]], arm = "Untreated"))))
    ggplot(d, aes(w, v, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~k, scales = "free_y", ncol = 3) + scale_colour_manual(values = PAL[c(3, 9)]) +
      labs(x = "Weeks", y = NULL, colour = NULL) + theme_q()
  })

  output$t_endp <- renderTable({
    o <- sim()$out; n <- nrow(o)
    first_rem <- o$weeks[which(o$BVAS < 1)[1]]
    data.frame(Endpoint = c("Time to BVAS 0 (weeks)", "BVAS at end", "Remission at end (BVAS 0, pred <= 4 mg)",
                            "Weeks in remission", "Relapses (rescue episodes)", "Prednisone at end (mg/d)",
                            "Cumulative prednisone (g)", "FEV1 at end (% pred)", "LVEF at end (%)",
                            "eGFR at end", "VDI-like damage at end"),
               Value = c(if (is.na(first_rem)) "not reached" else sprintf("%.1f", first_rem),
                         sprintf("%.1f", o$BVAS[n]), ifelse(o$BVAS[n] < 1 && o$PDOSE_mg[n] <= 4, "yes", "no"),
                         sprintf("%.0f", remission_weeks(o)),
                         sprintf("%d", sum(diff(o$REL[o$time > 42] > 0.5) == 1)),
                         sprintf("%.1f", o$PDOSE_mg[n]), sprintf("%.1f", o$GCUM[n]), sprintf("%.0f", o$FEV1[n]),
                         sprintf("%.0f", o$LVEF[n]), sprintf("%.0f", o$EGFR[n]), sprintf("%.0f", o$VDI[n])))
  })

  # ---- Tab 5: scenario comparison --------------------------------------------
  cmp <- eventReactive(input$run_all, {
    inp <- snapshot(); days <- round(inp$years * 365)
    do.call(rbind, lapply(names(SCENARIOS), function(nm) {
      o <- run_scenario(MOD, SCENARIOS[[nm]], days, pheno = patient_pars(inp), delta = 7)
      o <- o[!duplicated(o$time, fromLast = TRUE), ]
      o$weeks <- o$time / 7; o$scenario <- nm; o
    })) %>% mutate(scenario = factor(scenario, levels = names(SCENARIOS)))
  }, ignoreNULL = FALSE)

  output$p_cmp <- renderPlot({
    d <- cmp(); v <- input$cmp_var %||% "BVAS"
    d$y <- d[[v]]
    ggplot(d, aes(weeks, y, colour = scenario)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL) + labs(x = "Weeks", y = v, colour = NULL) +
      theme_q() + guides(colour = guide_legend(ncol = 2))
  })

  output$t_cmp <- renderDT({
    d <- cmp()
    t <- d %>% group_by(scenario) %>%
      summarise(BVAS_end = round(last(BVAS), 1), pred_end = round(last(PDOSE_mg), 1),
                GC_cum_g = round(last(GCUM), 1), eos_end = round(last(EOSB)),
                FEV1_end = round(last(FEV1)), B_cells_end = round(last(BC)),
                NIS_end = round(last(NIS)), VDI_end = round(last(VDI), 1), .groups = "drop")
    datatable(t, rownames = FALSE, options = list(pageLength = 12, dom = "t"))
  })

  # ---- Tab 6: biomarkers -----------------------------------------------------
  output$p_bio1 <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(w = o$weeks, v = o$ANCA, k = "MPO-ANCA (IU/mL)"),
               data.frame(w = o$weeks, v = o$BC, k = "CD19+ B cells (/uL)"),
               data.frame(w = o$weeks, v = o$PB, k = "Plasmablasts (rel.)"),
               data.frame(w = o$weeks, v = o$IGE, k = "Total IgE (IU/mL)"))
    ggplot(d, aes(w, v)) + geom_line(colour = PAL[3], linewidth = 0.9) + facet_wrap(~k, nrow = 1, scales = "free_y") +
      labs(x = "Weeks", y = NULL, title = "Humoral biomarkers") + theme_q()
  })

  output$p_bio2 <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(w = o$weeks, v = o$VASC, k = "Vasculitic inflammation"),
               data.frame(w = o$weeks, v = o$AIRW, k = "Airway/sinonasal inflammation"),
               data.frame(w = o$weeks, v = o$PHASE, k = "Active-phase fraction"),
               data.frame(w = o$weeks, v = o$REL, k = "Relapse flag"))
    ggplot(d, aes(w, v)) + geom_line(colour = PAL[5], linewidth = 0.9) + facet_wrap(~k, nrow = 1, scales = "free_y") +
      labs(x = "Weeks", y = NULL, title = "Inflammation and controller states") + theme_q()
  })

  # ---- Tab 7: virtual trial + calibration ------------------------------------
  trial <- eventReactive(input$run_trial, {
    pop <- egpa_vpop(input$vp_n %||% 400)
    arms <- c(Placebo = "placebo", `Mepolizumab 300` = "mepo300", `Benralizumab 30` = "benra")
    eps <- lapply(arms, function(a) trial_endpoints(sim_trial(MOD, pop, a)))
    list(eps = eps, tab = sapply(eps, summarise_trial))
  }, ignoreNULL = TRUE)

  output$t_trial <- renderTable({
    s <- trial()$tab
    data.frame(Endpoint = c("Remission at weeks 36 and 48 (%)", ">=24 weeks accrued remission (%)",
                            "No remission (%)", "Relapses per patient-year", "Prednisone <=4 mg, wk 48-52 (%)",
                            "Prednisone withdrawn, wk 48-52 (%)", "Eosinophils at entry (/uL)", "Eosinophils at week 52 (/uL)",
                            "Eligible patients (n)"),
               rbind(round(s, 2), sapply(trial()$eps, nrow)),
               MIRRA_placebo = c("3", "3", "81", "2.27", "7", "-", "-", "-", "68"),
               MIRRA_mepolizumab = c("32", "28", "47", "1.14", "44", "-", "-", "-", "68"),
               check.names = FALSE)
  })

  output$p_trial <- renderPlot({
    d <- do.call(rbind, lapply(names(trial()$eps), function(a) data.frame(arm = a, wk = trial()$eps[[a]]$accrued_wk)))
    ggplot(d, aes(wk, fill = arm)) + geom_histogram(binwidth = 4, position = "dodge") +
      scale_fill_manual(values = PAL[c(9, 1, 2)]) +
      labs(x = "Accrued weeks of remission (BVAS 0 and prednisone <= 4 mg/d)", y = "Patients", fill = NULL) + theme_q()
  })

  output$model_txt <- renderText({
    paste0("Model: egpa_mrgsolve_model.R v2.0 (", length(init(MOD)), " ODEs, time unit = day)\n",
           "Regimen: ", regimen_label(sim()$inp), "\n",
           "Validated 2026-12-18; see egpa_validation_report.md")
  })

  output$t_cal <- renderDT({
    f <- file.path(.app_dir, "egpa_calibration_results.csv")
    t <- if (file.exists(f)) read.csv(f) else data.frame(note = "Run egpa_validation_checks.R to generate the table")
    datatable(t, rownames = FALSE, options = list(pageLength = 15))
  })
}

shinyApp(ui, server)
