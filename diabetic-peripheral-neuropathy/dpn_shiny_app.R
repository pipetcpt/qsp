## =====================================================================
## Diabetic Peripheral Neuropathy (DPN) — Shiny Dashboard
## ---------------------------------------------------------------------
## File:    dpn_shiny_app.R      Version: v1.1 (2026-12-17)
##
## 8 tabs:
##   1) Patient profile & model baseline
##   2) Drug PK (plasma concentration-time)
##   3) Mechanistic PD (sorbitol, AGE, ROS/GSH, vasa nervorum, NGF)
##   4) Pain & sensitisation (NRS, peripheral/central, descending tone)
##   5) Clinical endpoints (MNSI, TCNS, BPI, Norfolk QoL, sleep)
##   6) Scenario comparison (all 13 arms, same patient)
##   7) Biomarker panel (HbA1c, IENFD, NCV, AGE)
##   8) Outcomes, foot-ulcer hazard & calibration anchors
##
## Run from inside this directory:
##   shiny::runApp("dpn_shiny_app.R")
##
## Requires: shiny, shinydashboard, mrgsolve, dplyr, tidyr, ggplot2, DT,
##           scales — and dpn_scenarios.R / dpn_mrgsolve_model.R beside
##           this file.
##
## v1.0 notes: the app set the disease compartments by hand with an
## init() list because the model itself initialised them all to zero; it
## dosed with ii = 12 and ii = 24 on a model whose time unit is days
## (one dose every 12 or 24 days); and its "Untreated" arm still drove
## HbA1c down to the treatment target. v1.1 takes the scenarios from
## dpn_scenarios.R and lets the model initialise itself.
## =====================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
  library(scales)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                    error = function(e) getwd())
if (!file.exists(file.path(app_dir, "dpn_scenarios.R"))) app_dir <- getwd()
old_wd <- setwd(app_dir)
source("dpn_scenarios.R")
setwd(old_wd)

SCN <- names(DPN_SCENARIOS)

patient_pars <- function(input) {
  list(HbA1c0      = input$HbA1c0,
       DM_DURATION = input$DM_DURATION,
       AGE_PT      = input$AGE_PT,
       BMI         = input$BMI,
       EGFR        = input$EGFR,
       GLUC_VAR    = input$GLUC_VAR,
       HTN_FLAG    = as.integer(input$HTN_FLAG),
       SMOKE_FLAG  = as.integer(input$SMOKE_FLAG),
       ACEI_FLAG   = as.integer(input$ACEI_FLAG),
       DLX_CYP2D6  = as.numeric(input$CYP2D6))
}

ui <- dashboardPage(
  dashboardHeader(title = "DPN QSP Dashboard v1.1"),
  dashboardSidebar(
    sidebarMenu(
      menuItem("1. Patient profile",      tabName = "patient", icon = icon("user")),
      menuItem("2. Drug PK",              tabName = "pk",      icon = icon("flask")),
      menuItem("3. Mechanistic PD",       tabName = "pd",      icon = icon("dna")),
      menuItem("4. Pain & sensitisation", tabName = "pain",    icon = icon("bolt")),
      menuItem("5. Clinical endpoints",   tabName = "clin",    icon = icon("stethoscope")),
      menuItem("6. Scenario comparison",  tabName = "compare", icon = icon("scale-balanced")),
      menuItem("7. Biomarker panel",      tabName = "biom",    icon = icon("vial")),
      menuItem("8. Outcomes & anchors",   tabName = "outcome", icon = icon("notes-medical"))
    ),
    hr(),
    sliderInput("HbA1c0",      "Baseline HbA1c (%)",      5.0, 13.0, 8.5, 0.1),
    sliderInput("DM_DURATION", "Diabetes duration (y)",     0,   40,  10, 1),
    sliderInput("AGE_PT",      "Age (y)",                  20,   90,  60, 1),
    sliderInput("BMI",         "BMI (kg/m2)",              18,   50,  30, 0.5),
    sliderInput("EGFR",        "eGFR (mL/min/1.73m2)",     10,  130,  75, 5),
    sliderInput("GLUC_VAR",    "Glycaemic variability x",  0.5,  2.5, 1.0, 0.1),
    selectInput("CYP2D6", "CYP2D6 phenotype",
                choices = c("Poor (0.4)" = 0.4, "Extensive (1.0)" = 1.0,
                            "Ultrarapid (2.0)" = 2.0),
                selected = 1.0),
    checkboxInput("HTN_FLAG",  "Hypertension",   TRUE),
    checkboxInput("SMOKE_FLAG","Current smoker", FALSE),
    checkboxInput("ACEI_FLAG", "ACE inhibitor / ARB", FALSE),
    hr(),
    sliderInput("sim_days", "Simulation length (days)", 84, 1825, 365, 7),
    selectInput("scn", "Scenario", choices = SCN,
                selected = "S3 Pregabalin 300 mg BID"),
    actionButton("run", "Run simulation", icon = icon("play"),
                 style = "color:#fff;background:#117864;margin:10px;")
  ),
  dashboardBody(
    tabItems(
      tabItem("patient", fluidRow(
        box(width = 12, status = "primary", title = "Patient covariates",
            tableOutput("ptbl")),
        box(width = 12, status = "primary",
            title = "Model baseline (self-initialised at t = 0)",
            tableOutput("btbl"),
            tags$small(paste(
              "The model places its own initial conditions: the metabolic",
              "states at the steady state implied by baseline HbA1c, and",
              "the structural states on the trajectory implied by the",
              "duration of diabetes. Nothing is set by this app."))))),
      tabItem("pk", fluidRow(
        box(width = 12, status = "info", title = "Plasma concentrations",
            plotOutput("pk_plot", height = 420)),
        box(width = 12, status = "info",
            title = "Steady-state exposure over the last simulated week",
            tableOutput("pk_tbl")))),
      tabItem("pd", fluidRow(
        box(width = 6, title = "Polyol & AGE burden",      plotOutput("pd_age")),
        box(width = 6, title = "ROS & glutathione",        plotOutput("pd_ros")),
        box(width = 6, title = "Vasa nervorum / hypoxia",  plotOutput("pd_vasa")),
        box(width = 6, title = "NGF, Schwann & injury flux", plotOutput("pd_nerve")))),
      tabItem("pain", fluidRow(
        box(width = 6, title = "Pain NRS (0-10)",                plotOutput("pn_nrs")),
        box(width = 6, title = "Peripheral / central sensitisation", plotOutput("pn_sens")),
        box(width = 6, title = "Descending inhibitory tone",     plotOutput("pn_desc")),
        box(width = 6, title = "Sleep interference",             plotOutput("pn_sleep")))),
      tabItem("clin", fluidRow(
        box(width = 6, title = "MNSI examination (0-10)", plotOutput("cl_mnsi")),
        box(width = 6, title = "TCNS (0-19)",             plotOutput("cl_tcns")),
        box(width = 6, title = "BPI interference (0-10)", plotOutput("cl_bpi")),
        box(width = 6, title = "Norfolk QoL-DN (0-100)",  plotOutput("cl_qol")))),
      tabItem("compare", fluidRow(
        box(width = 12, title = "All scenarios, same patient",
            plotOutput("cmp_plot", height = 560)),
        box(width = 12, title = "Endpoints at the end of the simulation",
            DTOutput("cmp_tbl")))),
      tabItem("biom", fluidRow(
        box(width = 6, title = "HbA1c",  plotOutput("bm_hba1c")),
        box(width = 6, title = "Sural NCV (m/s)", plotOutput("bm_ncv")),
        box(width = 6, title = "IENFD (fibres/mm)", plotOutput("bm_ienfd")),
        box(width = 6, title = "AGE burden", plotOutput("bm_age")))),
      tabItem("outcome", fluidRow(
        box(width = 12, title = "Cumulative foot-ulcer incidence",
            plotOutput("ou_hazard", height = 340)),
        box(width = 12, title = "Calibration anchors (model vs published targets)",
            DTOutput("ou_anchor"))))
    )
  )
)

server <- function(input, output, session) {

  mod <- dpn_mod()

  sim_main <- eventReactive(input$run, {
    dpn_run(input$scn, input$sim_days, 1, patient_pars(input), mod)
  }, ignoreNULL = FALSE)

  sim_all <- eventReactive(input$run, {
    pp <- patient_pars(input)
    dd <- input$sim_days
    do.call(rbind, lapply(SCN, function(s) dpn_run(s, dd, max(1, dd %/% 365), pp, mod)))
  }, ignoreNULL = FALSE)

  anchors <- eventReactive(input$run, dpn_validate(verbose = FALSE),
                           ignoreNULL = FALSE)

  base_theme <- theme_minimal(base_size = 12) +
    theme(legend.position = "bottom", legend.title = element_blank())

  tl <- function(s, vars, ylab) {
    s %>% select(time, all_of(vars)) %>%
      pivot_longer(-time) %>%
      ggplot(aes(time, value, colour = name)) +
      geom_line(linewidth = 0.8) +
      labs(x = "Days", y = ylab) + base_theme
  }

  output$ptbl <- renderTable({
    p <- patient_pars(input)
    data.frame(Covariate = names(p), Value = as.character(unlist(p)))
  })

  output$btbl <- renderTable({
    s <- sim_main()
    v <- c("HbA1c", "SORB", "AGE", "ROS", "GSH", "TNFA", "VASA", "NGF",
           "SCHWANN", "IENFD", "NCV", "NRS", "MNSI", "TCNS", "Norfolk_QoL")
    data.frame(State = v,
               `At t=0` = sprintf("%.3f", unlist(s[1, v])),
               `At end` = sprintf("%.3f", unlist(s[nrow(s), v])),
               check.names = FALSE)
  })

  output$pk_plot <- renderPlot({
    s <- sim_main()
    s %>% select(time, Cp_PG, Cp_DLX, Cp_ALA, Cp_EP) %>%
      pivot_longer(-time, names_to = "drug", values_to = "Cp") %>%
      ggplot(aes(time, Cp, colour = drug)) + geom_line(linewidth = 0.7) +
      facet_wrap(~ drug, scales = "free_y") +
      labs(x = "Days", y = "Plasma concentration (mg/L)") + base_theme
  })

  output$pk_tbl <- renderTable({
    s <- sim_main()
    s <- s[s$time >= max(s$time) - 7, ]
    data.frame(
      Drug = c("Pregabalin", "Duloxetine", "Alpha-lipoic acid", "Epalrestat"),
      `Mean (mg/L)` = sprintf("%.4f", c(mean(s$Cp_PG), mean(s$Cp_DLX),
                                        mean(s$Cp_ALA), mean(s$Cp_EP))),
      `Max (mg/L)`  = sprintf("%.4f", c(max(s$Cp_PG), max(s$Cp_DLX),
                                        max(s$Cp_ALA), max(s$Cp_EP))),
      check.names = FALSE)
  })

  output$pd_age   <- renderPlot(tl(sim_main(), c("SORB", "AGE"), "Relative burden"))
  output$pd_ros   <- renderPlot(tl(sim_main(), c("ROS", "GSH"),  "Relative level"))
  output$pd_vasa  <- renderPlot(tl(sim_main(), c("VASA", "hypoxia"), "Index (0-1)"))
  output$pd_nerve <- renderPlot(tl(sim_main(), c("NGF", "SCHWANN", "DMG", "DMGN"),
                                   "Relative"))

  output$pn_nrs   <- renderPlot(tl(sim_main(), "NRS", "NRS") + ylim(0, 10))
  output$pn_sens  <- renderPlot(tl(sim_main(), c("PERIPH_S", "CENTRAL_S"), "Relative"))
  output$pn_desc  <- renderPlot(tl(sim_main(), "DESC_TONE", "Descending tone"))
  output$pn_sleep <- renderPlot(tl(sim_main(), "SLEEP_INTERF", "Sleep interference"))

  output$cl_mnsi <- renderPlot(tl(sim_main(), "MNSI", "MNSI") + ylim(0, 10))
  output$cl_tcns <- renderPlot(tl(sim_main(), "TCNS", "TCNS") + ylim(0, 19))
  output$cl_bpi  <- renderPlot(tl(sim_main(), "BPI_INT", "BPI interference"))
  output$cl_qol  <- renderPlot(tl(sim_main(), "Norfolk_QoL", "Norfolk QoL-DN"))

  output$bm_hba1c <- renderPlot(tl(sim_main(), "HbA1c", "HbA1c (%)"))
  output$bm_ncv   <- renderPlot(tl(sim_main(), "NCV", "Sural NCV (m/s)"))
  output$bm_ienfd <- renderPlot(tl(sim_main(), "IENFD", "IENFD (fibres/mm)"))
  output$bm_age   <- renderPlot(tl(sim_main(), "AGE", "AGE burden"))

  output$ou_hazard <- renderPlot({
    ggplot(sim_main(), aes(time, DFU_INC)) +
      geom_line(linewidth = 0.9, colour = "#C0392B") +
      labs(x = "Days", y = "Cumulative foot-ulcer incidence") +
      scale_y_continuous(labels = percent) + base_theme
  })

  output$cmp_plot <- renderPlot({
    sim_all() %>%
      select(scenario, time, NRS, IENFD, NCV, Norfolk_QoL) %>%
      pivot_longer(c(NRS, IENFD, NCV, Norfolk_QoL)) %>%
      ggplot(aes(time, value, colour = scenario)) +
      geom_line(linewidth = 0.7) +
      facet_wrap(~ name, scales = "free_y") +
      labs(x = "Days", y = NULL) + base_theme +
      guides(colour = guide_legend(ncol = 3))
  })

  output$cmp_tbl <- renderDT({
    s <- sim_all() %>%
      group_by(scenario) %>%
      filter(time == max(time)) %>%
      summarise(NRS   = round(NRS, 2),
                MNSI  = round(MNSI, 2),
                TCNS  = round(TCNS, 2),
                IENFD = round(IENFD, 2),
                NCV   = round(NCV, 1),
                QoL   = round(Norfolk_QoL, 1),
                `Foot ulcer` = percent(DFU_INC, 0.1),
                .groups = "drop")
    datatable(s, options = list(dom = "t", pageLength = 20), rownames = FALSE)
  })

  output$ou_anchor <- renderDT(
    datatable(anchors(), options = list(dom = "t", pageLength = 20),
              rownames = FALSE))
}

shinyApp(ui, server)
