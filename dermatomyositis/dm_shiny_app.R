## =============================================================================
##  Dermatomyositis QSP — Interactive Shiny Dashboard
##  피부근염 정량적 시스템 약리학 인터랙티브 대시보드
##  6 Tabs: Patient Profile · Drug PK · IFN/Immune · Muscle+Skin ·
##           Scenario Comparison · ILD & Biomarkers
##  ---------------------------------------------------------------------------
##  VERSION 2.0 — 2026-12-17 (validation rebuild)
##
##  v1 carried its own hand-written deSolve copy of the ODE system.  That copy
##  had drifted from the mrgsolve model (it dropped CD8_ACT entirely and gave
##  baricitinib a different elimination path), and it inherited every one of
##  the v1 defects - including the runaway IFN/autoantibody feedback loop, so
##  every curve the dashboard drew ran off to infinity.  Three further bugs
##  were dashboard-only:
##    * the patient sliders (CK / MMT-8 / CDASI / FVC) only set initial
##      conditions, and the ODE pulled every state straight back to its own
##      hardcoded baseline - so the sliders were cosmetic;
##    * the baricitinib dose-response tab was not a simulation at all but a
##      closed-form approximation using c_ss = dose*F/(CL/V) = 11.4 mg/L at
##      4 mg, about 240x the real Cmax of 0.047 mg/L;
##    * the TIS thresholds were wrong and self-contradictory (the plot said
##      ">=40 minimal / >=60 major", the biomarker table said ">=40 minimal /
##      >=60 moderate / >=80 major"; IMACS is >=20 / >=40 / >=60).
##
##  v2 removes the duplicate ODE system entirely and drives the dashboard from
##  dm_mrgsolve_model.R, so there is exactly one set of equations in the repo.
## =============================================================================

library(shiny)
library(shinydashboard)
library(plotly)
library(DT)
library(dplyr)
library(mrgsolve)

## ---------------------------------------------------------------------------
## MODEL — compiled once from the single source of truth
## ---------------------------------------------------------------------------
if (!file.exists("dm_mrgsolve_model.R"))
  stop("dm_mrgsolve_model.R not found - run this app from the dermatomyositis/ directory.")
.src <- readLines("dm_mrgsolve_model.R")
.i1  <- grep("^dm_code <- '", .src)
.i2  <- grep("^'$", .src); .i2 <- .i2[.i2 > .i1][1]
DM_CODE <- paste(.src[(.i1 + 1):(.i2 - 1)], collapse = "\n")
DM_MOD  <- mcode("dm_shiny", DM_CODE)

## Volumes pulled from the model itself so the PK plots can never drift out of
## step with the parameters (v1 hardcoded "/60", "/3.5", "/25", "/2.9", "/75").
PARS <- as.list(param(DM_MOD))

## ---------------------------------------------------------------------------
## DOSING
## ---------------------------------------------------------------------------
pred_taper_ev <- function(wt = 70, mgkg = 1.0, dur_wk = 52) {
  if (mgkg <= 0) return(NULL)
  full <- mgkg * wt
  steps <- list(c(0, 28, full), c(28, 56, full * 0.75), c(56, 84, full * 0.55),
                c(84, 140, full * 0.35), c(140, 196, full * 0.20),
                c(196, 273, full * 0.12), c(273, 730, max(5, full * 0.07)))
  maxd <- dur_wk * 7
  evs <- list()
  for (s in steps) {
    if (s[1] >= maxd) break
    nd <- min(s[2], maxd) - s[1]
    if (nd <= 0) next
    evs[[length(evs) + 1]] <- ev(cmt = "PRED_GUT", amt = s[3], ii = 24,
                                 addl = nd - 1, time = s[1] * 24)
  }
  if (!length(evs)) return(NULL)
  Reduce(c, evs)
}

build_events <- function(p) {
  e <- list()
  e$pred <- pred_taper_ev(p$wt, p$pred_dose, p$duration_wk)
  if (p$ivig_dose > 0)
    e$ivig <- ev(cmt = "IVIG_C", amt = p$ivig_dose * p$wt, ii = 28 * 24,
                 addl = max(0, min(5, floor(p$duration_wk / 4) - 1)), time = 0)
  if (p$mtx_dose > 0)
    e$mtx <- ev(cmt = "MTX_GUT", amt = p$mtx_dose, ii = 168,
                addl = max(0, p$duration_wk - 1), time = 0)
  if (p$rtx_dose > 0) {
    e$rtx <- ev(cmt = "RTX_C", amt = p$rtx_dose, ii = 14 * 24, addl = 1, time = 0)
    if (p$duration_wk >= 30)
      e$rtx2 <- ev(cmt = "RTX_C", amt = p$rtx_dose, ii = 14 * 24, addl = 1, time = 180 * 24)
  }
  if (p$jaki_dose > 0)
    e$jaki <- ev(cmt = "JAKI_GUT", amt = p$jaki_dose, ii = 24,
                 addl = p$duration_wk * 7 - 1, time = 0)
  e <- Filter(Negate(is.null), e)
  if (!length(e)) return(ev(cmt = "PRED_GUT", amt = 0, time = 0))
  Reduce(c, e)
}

## ---------------------------------------------------------------------------
## SIMULATION — patient sliders now map onto MODEL PARAMETERS, so changing a
## baseline really does move the whole trajectory (in v1 they moved only the
## first time point).
## ---------------------------------------------------------------------------
run_sim <- function(p) {
  ck_base <- as.numeric(PARS$CK_BASE)
  pset <- list(
    MDA5_FLAG  = p$mda5_flag,
    MMT8_LOSS  = max(1, as.numeric(PARS$MMT8_MAX) - p$MMT8_INIT),
    CK_SLOPE   = max(50, p$CK_INIT - ck_base),
    CDASI_BASE = max(1, p$CDASI_INIT),
    FVC_BASE   = p$FVC_INIT
  )
  DM_MOD %>%
    param(pset) %>%
    ev(build_events(p)) %>%
    mrgsim(end = p$duration_wk * 7 * 24, delta = 12) %>%
    as_tibble() %>%
    mutate(time_weeks = time / (24 * 7)) %>%
    as.data.frame()
}

## ---------------------------------------------------------------------------
## UI
## ---------------------------------------------------------------------------
ui <- dashboardPage(
  skin = "purple",
  dashboardHeader(title = "Dermatomyositis QSP", titleWidth = 280),

  dashboardSidebar(
    width = 280,
    sidebarMenu(
      menuItem("① Patient Profile",     tabName = "tab_patient",  icon = icon("user-md")),
      menuItem("② Drug PK",             tabName = "tab_pk",       icon = icon("flask")),
      menuItem("③ IFN & Immune",        tabName = "tab_immune",   icon = icon("dna")),
      menuItem("④ Muscle & Skin",       tabName = "tab_muscle",   icon = icon("hand-paper")),
      menuItem("⑤ Scenario Comparison", tabName = "tab_scenario", icon = icon("chart-bar")),
      menuItem("⑥ ILD & Biomarkers",    tabName = "tab_ild",      icon = icon("lungs"))
    ),
    hr(),
    h5("── Patient Parameters ──", style = "color:#ccc; padding-left:10px;"),
    sliderInput("wt", "Weight (kg)", 40, 120, 65, step = 5),
    sliderInput("age", "Age (years)", 20, 80, 48, step = 1),
    selectInput("msa_type", "MSA Type",
                choices = c("Anti-Mi-2 (Classic DM)" = "mi2",
                            "Anti-MDA5 (ILD/Skin)"   = "mda5",
                            "Anti-TIF1γ (Paraneoplastic)" = "tif1",
                            "Anti-Jo-1 (Antisynthetase)"  = "jo1",
                            "Anti-NXP2 (Calcinosis)" = "nxp2",
                            "Seronegative"           = "neg")),
    sliderInput("MMT8_base", "Baseline MMT-8 (0–80)", 10, 70, 40, step = 2),
    sliderInput("CDASI_base", "Baseline CDASI (0–100)", 2, 80, 30, step = 2),
    sliderInput("FVC_base", "Baseline FVC (% pred)", 40, 100, 70, step = 2),
    numericInput("CK_base", "Baseline CK (U/L)", value = 2500, min = 200, max = 20000),
    sliderInput("duration_wk", "Simulation Duration (weeks)", 12, 104, 52, step = 4),
    hr(),
    h5("── Drug Regimen ──", style = "color:#ccc; padding-left:10px;"),
    sliderInput("pred_dose", "Prednisone (mg/kg/d, tapered)", 0, 1.5, 1.0, step = 0.1),
    sliderInput("ivig_dose", "IVIG (g/kg q4w)", 0, 2, 0, step = 0.5),
    sliderInput("mtx_dose", "MTX (mg/wk)", 0, 25, 0, step = 2.5),
    numericInput("rtx_dose", "Rituximab (mg × 2)", value = 0, min = 0, max = 1000),
    sliderInput("jaki_dose", "Baricitinib (mg QD)", 0, 8, 0, step = 1),
    actionButton("run_btn", "▶ Run Simulation",
                 style = "background:#8E24AA; color:white; width:100%; font-weight:bold; margin-top:10px;")
  ),

  dashboardBody(
    tags$head(tags$style(HTML("
      .content-wrapper { background:#F5F5F5; }
      .box { border-top-color:#8E24AA; }
      .small-box.bg-purple { background:#7B1FA2 !important; }
      .value-box-description { font-size: 11px; }
    "))),

    tabItems(
      tabItem(tabName = "tab_patient",
        fluidRow(valueBoxOutput("vb_mmt8", 3), valueBoxOutput("vb_ck", 3),
                 valueBoxOutput("vb_cdasi", 3), valueBoxOutput("vb_fvc", 3)),
        fluidRow(
          box(title = "Patient Summary & Risk Classification", width = 6, status = "warning",
              tableOutput("patient_summary_tbl")),
          box(title = "DM Activity Classification", width = 6, status = "danger",
              tableOutput("dm_activity_tbl"))),
        fluidRow(box(title = "MSA Profile & Clinical Associations", width = 12,
                     status = "primary", tableOutput("msa_tbl")))
      ),

      tabItem(tabName = "tab_pk",
        fluidRow(
          box(title = "Prednisolone — plasma vs biophase", width = 6, status = "success",
              plotlyOutput("pk_pred_plot", height = 280)),
          box(title = "IVIG — serum IgG increment", width = 6, status = "success",
              plotlyOutput("pk_ivig_plot", height = 280))),
        fluidRow(
          box(title = "Methotrexate — central & polyglutamate", width = 6, status = "info",
              plotlyOutput("pk_mtx_plot", height = 280)),
          box(title = "Rituximab & baricitinib", width = 6, status = "warning",
              plotlyOutput("pk_bio_plot", height = 280))),
        fluidRow(box(title = "PK parameters (read directly from the compiled model)",
                     width = 12, status = "primary", DTOutput("pk_param_tbl")))
      ),

      tabItem(tabName = "tab_immune",
        fluidRow(
          box(title = "Type I IFN signature score", width = 6, status = "danger",
              plotlyOutput("ifn_plot", height = 300)),
          box(title = "Autoantibody & B-cell dynamics", width = 6, status = "warning",
              plotlyOutput("bcell_ab_plot", height = 300))),
        fluidRow(
          box(title = "Complement activation & capillary density", width = 6, status = "primary",
              plotlyOutput("comp_cap_plot", height = 300)),
          box(title = "Treg / Th17 / CD8 balance", width = 6, status = "success",
              plotlyOutput("treg_th17_plot", height = 300)))
      ),

      tabItem(tabName = "tab_muscle",
        fluidRow(
          box(title = "Creatine kinase", width = 6, status = "danger",
              plotlyOutput("ck_plot", height = 300)),
          box(title = "MMT-8 score", width = 6, status = "success",
              plotlyOutput("mmt8_plot", height = 300))),
        fluidRow(
          box(title = "CDASI (skin activity)", width = 6, status = "warning",
              plotlyOutput("cdasi_plot", height = 300)),
          box(title = "Total Improvement Score (TIS proxy)", width = 6, status = "primary",
              plotlyOutput("tis_plot", height = 300)))
      ),

      tabItem(tabName = "tab_scenario",
        fluidRow(box(title = "Scenario comparison", width = 12, status = "primary",
          p("Six standard DM regimens simulated to 24 weeks with the patient baselines from the sidebar."),
          p(HTML("All arms carry a tapered prednisone backbone, matching the scenarios in <code>dm_mrgsolve_model.R</code>."))
        )),
        fluidRow(
          box(title = "24-week TIS & MMT-8", width = 6, status = "success",
              plotlyOutput("scenario_bar", height = 380)),
          box(title = "24-week IFN score & CK", width = 6, status = "danger",
              plotlyOutput("scenario_bar2", height = 380))),
        fluidRow(box(title = "Summary table (24-week endpoints)", width = 12,
                     status = "primary", DTOutput("scenario_tbl")))
      ),

      tabItem(tabName = "tab_ild",
        fluidRow(
          box(title = "FVC (% predicted)", width = 6, status = "warning",
              plotlyOutput("fvc_plot", height = 300)),
          box(title = "Muscle injury index", width = 6, status = "danger",
              plotlyOutput("minj_plot", height = 300))),
        fluidRow(box(title = "Biomarker reference ranges & interpretation", width = 12,
                     status = "info", DTOutput("biomarker_ref_tbl"))),
        fluidRow(box(title = "Baricitinib dose-response (simulated, 12 weeks)", width = 12,
                     status = "primary", plotlyOutput("dr_plot", height = 350)))
      )
    )
  )
)

## ---------------------------------------------------------------------------
## SERVER
## ---------------------------------------------------------------------------
server <- function(input, output, session) {

  base_params <- reactive({
    list(wt = input$wt, pred_dose = input$pred_dose, ivig_dose = input$ivig_dose,
         mtx_dose = input$mtx_dose, rtx_dose = input$rtx_dose,
         jaki_dose = input$jaki_dose, duration_wk = input$duration_wk,
         mda5_flag = ifelse(input$msa_type == "mda5", 1, 0),
         CK_INIT = input$CK_base, MMT8_INIT = input$MMT8_base,
         CDASI_INIT = input$CDASI_base, FVC_INIT = input$FVC_base)
  })

  sim_data <- eventReactive(input$run_btn, ignoreNULL = FALSE, { run_sim(base_params()) })

  ## ── Value boxes ──────────────────────────────────────────────────────────
  output$vb_mmt8 <- renderValueBox({
    lab <- if (input$MMT8_base >= 70) "Mild" else if (input$MMT8_base >= 50) "Moderate" else "Severe"
    valueBox(input$MMT8_base, paste("MMT-8 —", lab), icon = icon("dumbbell"), color = "purple")
  })
  output$vb_ck <- renderValueBox({
    lab <- if (input$CK_base > 5000) "Very high" else if (input$CK_base > 1000) "High" else "Moderate"
    valueBox(paste0(input$CK_base, " U/L"), paste("CK —", lab), icon = icon("vials"), color = "red")
  })
  output$vb_cdasi <- renderValueBox({
    lab <- if (input$CDASI_base >= 30) "Severe skin" else if (input$CDASI_base >= 15) "Moderate" else "Mild"
    valueBox(input$CDASI_base, paste("CDASI —", lab), icon = icon("allergies"), color = "orange")
  })
  output$vb_fvc <- renderValueBox({
    lab <- if (input$FVC_base >= 80) "Normal" else if (input$FVC_base >= 60) "Mild ILD" else "Severe ILD"
    valueBox(paste0(input$FVC_base, "%"), paste("FVC —", lab), icon = icon("lungs"),
             color = if (input$FVC_base >= 80) "green" else "yellow")
  })

  output$patient_summary_tbl <- renderTable({
    data.frame(
      Parameter = c("Age", "Weight", "MSA type", "Baseline MMT-8", "Baseline CDASI",
                    "Baseline FVC", "Baseline CK", "ILD risk"),
      Value = c(paste(input$age, "years"), paste(input$wt, "kg"), input$msa_type,
                paste(input$MMT8_base, "/ 80"), paste(input$CDASI_base, "/ 100"),
                paste(input$FVC_base, "% predicted"), paste(input$CK_base, "U/L"),
                ifelse(input$msa_type %in% c("mda5", "jo1"), "HIGH (ILD-associated MSA)", "Standard")))
  })

  output$dm_activity_tbl <- renderTable({
    data.frame(
      Category = c("Muscle (MMT-8)", "Skin (CDASI)", "CK", "FVC"),
      Baseline = c(input$MMT8_base, input$CDASI_base, input$CK_base, input$FVC_base),
      Normal = c("≥72/80", "≤4/100", "≤200 U/L", "≥80%"),
      Activity = c(
        if (input$MMT8_base >= 70) "Mild" else if (input$MMT8_base >= 50) "Moderate" else "Severe",
        if (input$CDASI_base <= 10) "Mild" else if (input$CDASI_base <= 25) "Moderate" else "Severe",
        if (input$CK_base <= 500) "Mild" else if (input$CK_base <= 3000) "Moderate" else "Severe",
        if (input$FVC_base >= 80) "Normal" else if (input$FVC_base >= 60) "Mild ↓" else "Severe ↓"))
  })

  output$msa_tbl <- renderTable({
    data.frame(
      MSA = c("Anti-Mi-2", "Anti-MDA5", "Anti-TIF1γ", "Anti-Jo-1", "Anti-NXP2", "Anti-SAE", "Seronegative"),
      ILD_Risk = c("Low", "Very high (RP-ILD)", "Low–moderate", "High (NSIP)", "Low", "Moderate", "Variable"),
      Cancer_Risk = c("Low", "Low", "High (ovarian/breast)", "Low", "Moderate", "Low", "Unknown"),
      Skin = c("Classic rash", "Ulcerating Gottron's", "Diffuse", "Mechanic's hands",
               "Calcinosis++", "Diffuse", "Variable"),
      Muscle = c("Proximal, severe", "Mild–moderate", "Severe", "Moderate", "Severe", "Proximal", "Variable"),
      Note = c("Responds well to steroids", "Urgent IVIG ± JAK inhibitor", "Screen malignancy q6mo",
               "MTX/MMF for ILD", "Surgical debridement for calcinosis", "High-dose steroids",
               "Exclude overlap syndromes"))
  })

  ## ── PK plots (volumes read from the model, never hardcoded) ──────────────
  output$pk_pred_plot <- renderPlotly({
    df <- sim_data(); tw <- min(input$duration_wk, 8)
    d <- df[df$time_weeks <= tw, ]
    plot_ly(d, x = ~time_weeks) %>%
      add_lines(y = ~CONC_PRED, name = "Plasma", line = list(color = "#43A047", width = 2)) %>%
      add_lines(y = ~CONC_PRED_EFF, name = "Biophase (drives PD)",
                line = list(color = "#1B5E20", width = 2.5, dash = "dash")) %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Prednisolone (mg/L)"), hovermode = "x unified")
  })

  output$pk_ivig_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~CONC_IVIG, type = "scatter", mode = "lines",
            line = list(color = "#1E88E5", width = 2.5)) %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "IgG increment above endogenous (g/L)"),
             hovermode = "x unified")
  })

  output$pk_mtx_plot <- renderPlotly({
    df <- sim_data()
    plot_ly() %>%
      add_lines(data = df, x = ~time_weeks, y = ~CONC_MTX, name = "MTX central (mg/L)",
                line = list(color = "#F9A825", width = 2)) %>%
      add_lines(data = df, x = ~time_weeks, y = ~MTX_POLY, name = "MTX polyglutamate (norm.)",
                line = list(color = "#BF360C", width = 2)) %>%
      layout(xaxis = list(title = "Time (weeks)"), yaxis = list(title = "Concentration"),
             hovermode = "x unified")
  })

  output$pk_bio_plot <- renderPlotly({
    df <- sim_data()
    plot_ly() %>%
      add_lines(data = df, x = ~time_weeks, y = ~CONC_RTX, name = "Rituximab (mg/L)",
                line = list(color = "#6D4C41", width = 2)) %>%
      add_lines(data = df, x = ~time_weeks, y = ~(CONC_JAKI * 1000),
                name = "Baricitinib (ng/mL)", yaxis = "y2",
                line = list(color = "#E64A19", width = 2)) %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Rituximab (mg/L)"),
             yaxis2 = list(title = "Baricitinib (ng/mL)", overlaying = "y", side = "right"),
             hovermode = "x unified", legend = list(orientation = "h", y = -0.2))
  })

  output$pk_param_tbl <- renderDT({
    g <- function(x) as.numeric(PARS[[x]])
    thalf <- function(cl, v) sprintf("%.1f h", log(2) * v / cl)
    datatable(data.frame(
      Drug  = c("Prednisone→prednisolone", "IVIG", "Methotrexate", "Rituximab", "Baricitinib"),
      Route = c("Oral QD (tapered)", "IV q4w", "Oral weekly", "IV × 2", "Oral QD"),
      F     = c(g("PRED_F1"), 1.00, g("MTX_F1"), 1.00, g("JAKI_F1")),
      V1_L  = c(g("PRED_V1"), g("IVIG_V1"), g("MTX_V1"), g("RTX_V1"), g("JAKI_V1")),
      CL_Lh = c(g("PRED_CL"), g("IVIG_CL"), g("MTX_CL"), g("RTX_CL"), g("JAKI_CL")),
      t_half_central = c(thalf(g("PRED_CL"), g("PRED_V1")),
                         sprintf("%.0f d", log(2) * (g("IVIG_V1") + g("IVIG_V2")) / g("IVIG_CL") / 24),
                         thalf(g("MTX_CL"), g("MTX_V1")),
                         sprintf("%.0f d", log(2) * (g("RTX_V1") + g("RTX_V2")) / g("RTX_CL") / 24),
                         thalf(g("JAKI_CL"), g("JAKI_V1"))),
      PD_target = c("GR (NF-κB / AP-1)", "FcRn + complement scavenging",
                    "DHFR, polyglutamates", "CD20 (B-cell depletion)", "JAK1 / JAK2"),
      Evidence = c("Standard of care",
                   "Dalakas 1993 NEJM (PMID 8247075), randomised crossover",
                   "Vencovský 2000 (PMID 10777122)",
                   "RIM / Oddis 2013 (PMID 23124935) — primary endpoint NOT met",
                   "Kim 2021 (PMID 32843325), open-label refractory JDM")
    ), options = list(pageLength = 5, scrollX = TRUE), rownames = FALSE)
  })

  ## ── Immune plots ─────────────────────────────────────────────────────────
  output$ifn_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~IFN_SCORE, type = "scatter", mode = "lines",
            line = list(color = "#1565C0", width = 2.5),
            fill = "tozeroy", fillcolor = "rgba(21,101,192,0.1)", name = "IFN score") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 1, yend = 1,
                   line = list(color = "darkgreen", dash = "dash"), name = "Healthy reference (1.0)") %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Type I IFN signature score (healthy = 1.0)"),
             hovermode = "x unified")
  })

  output$bcell_ab_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks) %>%
      add_lines(y = ~B_CELL, name = "B cells", line = list(color = "#6A1B9A", width = 2.5)) %>%
      add_lines(y = ~AUTO_AB, name = "Autoantibody", line = list(color = "#AD1457", width = 2.5)) %>%
      add_lines(y = ~(CD20_OCC / 100), name = "CD20 occupancy",
                line = list(color = "#8D6E63", width = 1.5, dash = "dot")) %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Normalized level (baseline = 1.0)"), hovermode = "x unified")
  })

  output$comp_cap_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks) %>%
      add_lines(y = ~COMPLEMENT, name = "Complement activation",
                line = list(color = "#C62828", width = 2.5)) %>%
      add_lines(y = ~CAPILLARY, name = "Capillary density",
                line = list(color = "#00838F", width = 2.5)) %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Normalized (healthy capillary = 1.0)"), hovermode = "x unified")
  })

  output$treg_th17_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks) %>%
      add_lines(y = ~TREG, name = "Treg", line = list(color = "#2E7D32", width = 2.5)) %>%
      add_lines(y = ~TH17, name = "Th17", line = list(color = "#EF6C00", width = 2.5)) %>%
      add_lines(y = ~CD8_ACT, name = "CD8 activation", line = list(color = "#4527A0", width = 2.5)) %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Normalized level (healthy = 1.0)"), hovermode = "x unified")
  })

  ## ── Muscle & skin ────────────────────────────────────────────────────────
  output$ck_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~CK, type = "scatter", mode = "lines",
            line = list(color = "#C62828", width = 2.5), name = "CK") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 200, yend = 200,
                   line = list(color = "grey40", dash = "dash"), name = "ULN 200 U/L") %>%
      layout(xaxis = list(title = "Time (weeks)"), yaxis = list(title = "CK (U/L)"),
             hovermode = "x unified")
  })

  output$mmt8_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~MMT8, type = "scatter", mode = "lines",
            line = list(color = "#2E7D32", width = 2.5), name = "MMT-8") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 72, yend = 72,
                   line = list(color = "grey40", dash = "dash"), name = "Near-normal 72/80") %>%
      layout(xaxis = list(title = "Time (weeks)"), yaxis = list(title = "MMT-8 (0–80)"),
             hovermode = "x unified")
  })

  output$cdasi_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~CDASI, type = "scatter", mode = "lines",
            line = list(color = "#EF6C00", width = 2.5), name = "CDASI activity") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 4, yend = 4,
                   line = list(color = "grey40", dash = "dash"), name = "Skin remission ≤4") %>%
      layout(xaxis = list(title = "Time (weeks)"), yaxis = list(title = "CDASI activity (0–100)"),
             hovermode = "x unified")
  })

  ## IMACS thresholds: TIS >=20 minimal, >=40 moderate, >=60 major
  ## (Aggarwal 2017 Ann Rheum Dis, PMID 28385805).  v1 had these wrong in two
  ## places, and the two places disagreed with each other.
  output$tis_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~TIS, type = "scatter", mode = "lines",
            line = list(color = "#6A1B9A", width = 3), name = "TIS proxy") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 20, yend = 20,
                   line = list(color = "#9E9D24", dash = "dash"), name = "Minimal (≥20)") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 40, yend = 40,
                   line = list(color = "#1565C0", dash = "dash"), name = "Moderate (≥40)") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 60, yend = 60,
                   line = list(color = "#33691E", dash = "dash"), name = "Major (≥60)") %>%
      layout(xaxis = list(title = "Time (weeks)"), yaxis = list(title = "TIS proxy (0–100)"),
             hovermode = "x unified")
  })

  ## ── Scenario comparison ──────────────────────────────────────────────────
  scenario_results <- reactive({
    base <- base_params()
    base$duration_wk <- 24
    sc <- list(
      list(l = "1 Untreated",         pred = 0,   ivig = 0, mtx = 0,  rtx = 0,    jaki = 0),
      list(l = "2 Pred 1 mg/kg",      pred = 1.0, ivig = 0, mtx = 0,  rtx = 0,    jaki = 0),
      list(l = "3 Pred + MTX",        pred = 1.0, ivig = 0, mtx = 15, rtx = 0,    jaki = 0),
      list(l = "4 Pred + MTX + IVIG", pred = 1.0, ivig = 2, mtx = 15, rtx = 0,    jaki = 0),
      list(l = "5 Pred + Rituximab",  pred = 1.0, ivig = 0, mtx = 0,  rtx = 1000, jaki = 0),
      list(l = "6 Pred + Baricitinib",pred = 1.0, ivig = 0, mtx = 0,  rtx = 0,    jaki = 4)
    )
    bind_rows(lapply(sc, function(s) {
      p <- base
      p$pred_dose <- s$pred; p$ivig_dose <- s$ivig; p$mtx_dose <- s$mtx
      p$rtx_dose <- s$rtx;   p$jaki_dose <- s$jaki
      d <- run_sim(p); last <- d[which.min(abs(d$time_weeks - 24)), ]
      data.frame(Scenario = s$l, TIS = round(last$TIS, 1), MMT8 = round(last$MMT8, 1),
                 CK = round(last$CK, 0), IFN_Score = round(last$IFN_SCORE, 2),
                 CDASI = round(last$CDASI, 1), FVC = round(last$FVC, 1))
    }))
  })

  output$scenario_bar <- renderPlotly({
    df <- scenario_results()
    plot_ly(df, x = ~Scenario, y = ~TIS, type = "bar", name = "TIS proxy",
            marker = list(color = "#7B1FA2")) %>%
      add_trace(y = ~MMT8, name = "MMT-8", marker = list(color = "#1B5E20")) %>%
      layout(barmode = "group", xaxis = list(title = ""), yaxis = list(title = "Score"),
             shapes = list(list(type = "line", x0 = -0.5, x1 = nrow(df) - 0.5,
                                y0 = 40, y1 = 40,
                                line = list(color = "red", dash = "dash"))))
  })

  output$scenario_bar2 <- renderPlotly({
    df <- scenario_results()
    plot_ly(df, x = ~Scenario, y = ~CK, type = "bar", name = "CK (U/L)",
            marker = list(color = "#C62828")) %>%
      add_trace(y = ~(IFN_Score * 200), name = "IFN score × 200",
                marker = list(color = "#1565C0")) %>%
      layout(barmode = "group", xaxis = list(title = ""), yaxis = list(title = "CK (U/L)"))
  })

  output$scenario_tbl <- renderDT({
    datatable(scenario_results(), options = list(pageLength = 6, scrollX = TRUE),
              rownames = FALSE)
  })

  ## ── ILD & biomarkers ─────────────────────────────────────────────────────
  output$fvc_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~FVC, type = "scatter", mode = "lines",
            line = list(color = "#EF6C00", width = 2.5), name = "FVC") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 80, yend = 80,
                   line = list(color = "darkgreen", dash = "dash"), name = "Normal ≥80%") %>%
      add_segments(x = 0, xend = max(df$time_weeks), y = 60, yend = 60,
                   line = list(color = "red", dash = "dash"), name = "Severe <60%") %>%
      layout(xaxis = list(title = "Time (weeks)"), yaxis = list(title = "FVC (% predicted)"),
             hovermode = "x unified")
  })

  output$minj_plot <- renderPlotly({
    df <- sim_data()
    plot_ly(df, x = ~time_weeks, y = ~MUSCLE_INJ, type = "scatter", mode = "lines",
            line = list(color = "#BF360C", width = 2.5), fill = "tozeroy",
            fillcolor = "rgba(191,54,12,0.1)") %>%
      layout(xaxis = list(title = "Time (weeks)"),
             yaxis = list(title = "Muscle injury index (0–1)"), hovermode = "x unified")
  })

  output$biomarker_ref_tbl <- renderDT({
    datatable(data.frame(
      Biomarker = c("CK", "LDH", "Aldolase", "IFN signature score", "Anti-Jo-1",
                    "Anti-MDA5", "Anti-TIF1γ", "KL-6", "FVC", "MMT-8", "CDASI", "TIS"),
      Normal = c("< 200 U/L", "120–240 U/L", "< 8 U/L", "≈1.0 (model scale)", "Negative",
                 "Negative", "Negative", "< 500 U/mL", "> 80% pred.", "≥ 72/80",
                 "≤ 4/100", "n/a"),
      Significance = c(
        "Primary muscle damage marker; often >5× ULN in active DM",
        "Muscle/hepatic damage; less specific than CK",
        "Elevated in a majority of DM; sometimes raised when CK is normal",
        "Elevated in most DM; tracks disease activity and treatment response",
        "Antisynthetase syndrome; ILD + mechanic's hands; NSIP pattern",
        "Rapidly progressive ILD; poor prognosis without aggressive therapy",
        "Present in 20–30% of adult DM; prompts malignancy screening",
        "ILD severity marker; correlates with HRCT extent",
        "Lung function; a >10% relative fall over 6 months warrants escalation",
        "Primary muscle strength endpoint; ≥72 is near-normal",
        "Skin activity; CDASI ≤4 indicates skin remission",
        "IMACS composite: ≥20 minimal, ≥40 moderate, ≥60 major improvement")
    ), options = list(pageLength = 12, scrollX = TRUE), rownames = FALSE)
  })

  ## Real simulation, not the v1 closed-form approximation
  output$dr_plot <- renderPlotly({
    p <- base_params(); p$duration_wk <- 12; p$jaki_dose <- 0
    doses <- c(0, 1, 2, 4, 6, 8)
    res <- bind_rows(lapply(doses, function(d) {
      pp <- p; pp$jaki_dose <- d
      dd <- run_sim(pp); last <- dd[nrow(dd), ]
      data.frame(dose = d, IFN = last$IFN_SCORE, TIS = last$TIS, CDASI = last$CDASI)
    }))
    plot_ly(res, x = ~dose) %>%
      add_trace(y = ~IFN, type = "scatter", mode = "lines+markers", name = "IFN score",
                line = list(color = "#1565C0", width = 2.5), marker = list(size = 8)) %>%
      add_trace(y = ~(TIS / 25), type = "scatter", mode = "lines+markers", name = "TIS / 25",
                line = list(color = "#E65100", width = 2.5, dash = "dash"), marker = list(size = 8)) %>%
      layout(xaxis = list(title = "Baricitinib dose (mg QD)", dtick = 1),
             yaxis = list(title = "IFN score  |  TIS / 25"),
             hovermode = "x unified",
             title = list(text = "Simulated 12-week dose-response on background prednisone",
                          font = list(size = 13)))
  })
}

shinyApp(ui = ui, server = server)
