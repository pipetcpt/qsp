## =====================================================================
## Acute Kidney Injury (AKI) QSP model — Shiny dashboard (v2, 2026-12-10)
## =====================================================================
## Run with:  shiny::runApp("aki_shiny_app.R")
##
## The app sources aki_mrgsolve_model.R, so there is exactly one model in
## this directory.  (v1 embedded a second, different copy of the model.)
## Packages: shiny, mrgsolve, ggplot2, dplyr, tidyr only.
## =====================================================================

library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)

## Locate the model file whether the app is launched from this directory or
## from the repository root.
.aki_model_file <- c("aki_mrgsolve_model.R",
                     file.path("acute-kidney-injury", "aki_mrgsolve_model.R"))
.aki_model_file <- .aki_model_file[file.exists(.aki_model_file)][1]
if (is.na(.aki_model_file)) stop("aki_mrgsolve_model.R not found")
source(.aki_model_file)

theme_aki <- function() {
  theme_bw(base_size = 12) +
    theme(legend.position = "bottom", plot.title = element_text(face = "bold"))
}

long_plot <- function(d, vars, labels = vars, ylab = "", title = "", xunit = "day") {
  dd <- d %>%
    select(time, all_of(vars)) %>%
    pivot_longer(-time, names_to = "Variable", values_to = "Value") %>%
    mutate(Variable = factor(Variable, levels = vars, labels = labels),
           x = if (xunit == "day") time / 24 else time)
  ggplot(dd, aes(x, Value, colour = Variable)) +
    geom_line(linewidth = 1) +
    labs(x = if (xunit == "day") "Time (days)" else "Time (hours)",
         y = ylab, title = title, colour = NULL) +
    theme_aki()
}

SUBTYPES <- c("Ischaemia-reperfusion (IRI)" = "iri",
              "Sepsis-associated (SA-AKI)"  = "sepsis",
              "Nephrotoxic (cisplatin)"     = "cisplatin",
              "No insult (control)"         = "none")

ui <- fluidPage(
  titlePanel("Acute Kidney Injury — QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      numericInput("wt",   "Body weight (kg)", 70, min = 35, max = 150, step = 1),
      numericInput("gfr0", "Baseline GFR (mL/min/1.73m2)", 100, min = 30, max = 140, step = 5),
      numericInput("scr0", "Baseline serum creatinine (mg/dL)", 0.9, min = 0.4, max = 3, step = 0.1),
      hr(),
      h4("Insult"),
      selectInput("subtype", "AKI subtype", SUBTYPES, selected = "iri"),
      conditionalPanel("input.subtype == 'iri'",
        sliderInput("isch", "Ischaemia severity (fraction of RBF lost)", 0, 1, 0.85, 0.05),
        sliderInput("ischdur", "Ischaemia duration (h)", 0, 4, 0.6, 0.1),
        sliderInput("hypov", "Additional MAP fall (hypovolaemia, fraction)", 0, 0.4, 0, 0.02)),
      conditionalPanel("input.subtype == 'sepsis'",
        sliderInput("seps", "Sepsis severity", 0, 1, 0.6, 0.05)),
      conditionalPanel("input.subtype == 'cisplatin'",
        sliderInput("cisdose", "Cisplatin dose (mg/m2)", 0, 100, 75, 5),
        sliderInput("ciscycles", "Cycles (q3w)", 1, 4, 1, 1)),
      hr(),
      h4("Treatment"),
      checkboxInput("fur", "Furosemide 40 mg IV q12h (from 4 h)", FALSE),
      checkboxInput("nac", "N-acetylcysteine IV protocol (from 0 h)", FALSE),
      checkboxInput("ne",  "Noradrenaline infusion", FALSE),
      conditionalPanel("input.ne",
        sliderInput("nerate", "Noradrenaline (ug/kg/min)", 0, 0.6, 0.2, 0.05),
        sliderInput("nedur",  "Infusion duration (h)", 6, 120, 48, 6)),
      checkboxInput("crrt", "CRRT", FALSE),
      conditionalPanel("input.crrt",
        sliderInput("crrtt0",  "CRRT start (h)", 0, 120, 24, 6),
        sliderInput("crrteff", "Effluent dose (mL/kg/h)", 15, 45, 25, 5)),
      hr(),
      sliderInput("days", "Simulation length (days)", 3, 90, 14, 1),
      actionButton("run", "Run simulation", class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 · Patient profile", br(),
                 fluidRow(column(6, verbatimTextOutput("profile")),
                          column(6, tableOutput("kdigo_tbl"))),
                 plotOutput("p_overview", height = "360px")),
        tabPanel("2 · Drug PK", br(), plotOutput("p_pk", height = "320px"),
                 plotOutput("p_pk2", height = "300px")),
        tabPanel("3 · Tubular biology", br(), plotOutput("p_cell", height = "320px"),
                 plotOutput("p_pools", height = "300px")),
        tabPanel("4 · Clinical endpoints", br(), plotOutput("p_gfr", height = "320px"),
                 plotOutput("p_uo", height = "300px")),
        tabPanel("5 · Biomarkers", br(), plotOutput("p_bm", height = "320px"),
                 plotOutput("p_cyt", height = "300px")),
        tabPanel("6 · Scenario comparison", br(),
                 plotOutput("p_scen", height = "360px"), tableOutput("scen_tbl")),
        tabPanel("7 · AKI-to-CKD", br(), plotOutput("p_fib", height = "320px"),
                 verbatimTextOutput("ckd_txt")),
        tabPanel("8 · Calibration", br(),
                 p("Model output against published data (aki_calibration.csv)."),
                 tableOutput("calib_tbl"))
      )
    )
  )
)

server <- function(input, output, session) {

  sim <- eventReactive(input$run, {
    end <- input$days * 24
    pars <- list(WT = input$wt, GFR0 = input$gfr0, SCR_B = input$scr0)
    evs <- NULL
    add <- function(e) if (is.null(evs)) e else evs + e

    if (input$subtype == "iri") {
      pars <- c(pars, list(ISCH = input$isch, ISCH_T0 = 1,
                           ISCH_DUR = input$ischdur, HYPOV = input$hypov))
    } else if (input$subtype == "sepsis") {
      pars <- c(pars, list(SEPS = input$seps, SEPS_T0 = 1))
    } else if (input$subtype == "cisplatin") {
      for (k in seq_len(input$ciscycles))
        evs <- add(cis_ev(input$cisdose, start = (k - 1) * 504))
    }
    if (input$fur) evs <- add(fur_ev(40, 12, max(1, floor(end / 12)) - 1, start = 4, route = "iv"))
    if (input$nac) evs <- add(nac_ev(start = 0, wt = input$wt))
    if (input$ne)  evs <- add(ne_inf(input$nerate, dur = input$nedur, start = 1, wt = input$wt))
    if (input$crrt) pars <- c(pars, list(CRRT = 1, CRRT_T0 = input$crrtt0,
                                         CRRT_EFF = input$crrteff))

    do.call(aki_sim, c(list(events = evs, end = end,
                            delta = if (end > 24 * 30) 1 else 0.25), pars))
  }, ignoreNULL = FALSE)

  output$profile <- renderPrint({
    d <- sim()
    stage <- kdigo_stage(d, input$wt)
    pk <- max(d$SCR); tpk <- d$time[which.max(d$SCR)]
    cat("Subtype         :", names(SUBTYPES)[SUBTYPES == input$subtype], "\n")
    cat("Weight / GFR0   :", input$wt, "kg /", input$gfr0, "mL/min/1.73m2\n")
    cat("Peak sCr        :", sprintf("%.2f mg/dL (%.2f x baseline) at %.0f h",
                                     pk, pk / input$scr0, tpk), "\n")
    cat("Peak KDIGO stage:", stage, "(creatinine and urine criteria)\n")
    cat("Nadir eGFR      :", sprintf("%.0f mL/min/1.73m2", min(d$eGFR)), "\n")
    cat("Lowest 6-h urine:", sprintf("%.2f mL/kg/h", min(uo_window(d, input$wt)$uo)), "\n")
    cat("Tubular mass    :", sprintf("viable %.0f %% at the nadir, %.1f %% lost at the end",
                                     min(d$VIABLE), 100 * dplyr::last(d$DEAD)), "\n")
    cat("eGFR at the end :", sprintf("%.0f mL/min/1.73m2 (fibrosis %.1f %%)",
                                     dplyr::last(d$eGFR), 100 * dplyr::last(d$FIB)), "\n")
  })

  output$kdigo_tbl <- renderTable({
    data.frame(
      Stage = c("1", "2", "3"),
      Creatinine = c("1.5-1.9 x baseline or +0.3 mg/dL", "2.0-2.9 x baseline",
                     ">=3.0 x baseline, >=4.0 mg/dL or RRT"),
      `Urine output` = c("<0.5 mL/kg/h for 6-12 h", "<0.5 mL/kg/h for >=12 h",
                         "<0.3 mL/kg/h for >=24 h or anuria >=12 h"),
      check.names = FALSE)
  })

  output$p_overview <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 24)) +
      geom_line(aes(y = SCR / input$scr0, colour = "sCr (x baseline)"), linewidth = 1) +
      geom_line(aes(y = eGFR / input$gfr0, colour = "eGFR (fraction)"), linewidth = 1) +
      geom_line(aes(y = VIABLE / 100, colour = "Viable tubular mass"), linewidth = 1) +
      geom_hline(yintercept = c(1.5, 2, 3), linetype = "dotted", colour = "grey50") +
      labs(x = "Time (days)", y = "Relative to baseline", colour = NULL,
           title = "Overview: function, injury and staging thresholds") +
      theme_aki()
  })

  output$p_pk <- renderPlot({
    long_plot(sim(), c("CFUR", "CNAC"), c("Furosemide (mg/L)", "NAC (mg/L)"),
              "Concentration (mg/L)", "Drug concentrations")
  })
  output$p_pk2 <- renderPlot({
    long_plot(sim(), c("CNE", "CCIS", "CKID"),
              c("Noradrenaline (ug/L)", "Free platinum, plasma (mg/L)",
                "Platinum, kidney (mg/L)"), "Concentration", "Vasopressor and platinum")
  })

  output$p_cell <- renderPlot({
    long_plot(sim(), c("ATP", "ROS", "GSH", "STRESS"),
              c("ATP", "ROS", "GSH", "Composite stress"),
              "Normalised (1 = baseline)", "Energy, redox and tubular stress")
  })
  output$p_pools <- renderPlot({
    d <- sim() %>% mutate(Viable = TUB, Injured = INJ, Lost = DEAD)
    long_plot(d, c("Viable", "Injured", "Lost"), ylab = "Fraction of tubular mass",
              title = "Tubular mass pools (sum = 1)")
  })

  output$p_gfr <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 24)) +
      geom_line(aes(y = eGFR, colour = "eGFR (mL/min/1.73m2)"), linewidth = 1) +
      geom_line(aes(y = SCR * 30, colour = "sCr x 30 (mg/dL)"), linewidth = 1) +
      geom_line(aes(y = MAP_OUT, colour = "MAP (mmHg)"), linewidth = 0.8, linetype = "dashed") +
      labs(x = "Time (days)", y = "Value", colour = NULL,
           title = "Filtration, creatinine and perfusion pressure") +
      theme_aki()
  })
  output$p_uo <- renderPlot({
    uo <- uo_window(sim(), input$wt)
    ggplot(uo, aes(time / 24, uo)) +
      geom_step(linewidth = 1, colour = "#1f77b4") +
      geom_hline(yintercept = c(0.5, 0.3), linetype = c("dashed", "dotted"), colour = "red") +
      labs(x = "Time (days)", y = "Urine output (mL/kg/h)",
           title = "Six-hourly urine output with the KDIGO thresholds") +
      theme_aki()
  })

  output$p_bm <- renderPlot({
    long_plot(sim(), c("NGAL", "KIM1", "CYSC"),
              c("Plasma NGAL (ng/mL)", "Urinary KIM-1 (ng/mL)", "Cystatin C (mg/L)"),
              "Concentration", "Tubular damage and filtration markers")
  })
  output$p_cyt <- renderPlot({
    long_plot(sim(), c("TNF", "IL6"), c("TNF-alpha (pg/mL)", "IL-6 (pg/mL)"),
              "pg/mL", "Systemic inflammation")
  })

  scen <- reactive(aki_scenarios())
  output$p_scen <- renderPlot({
    ggplot(scen(), aes(time / 24, SCR, colour = Scenario)) +
      geom_line(linewidth = 0.9) +
      coord_cartesian(xlim = c(0, 21)) +
      labs(x = "Time (days)", y = "Serum creatinine (mg/dL)",
           title = "Built-in scenarios") +
      theme_aki() + guides(colour = guide_legend(ncol = 2))
  })
  output$scen_tbl <- renderTable({
    scen() %>%
      group_by(Scenario) %>%
      summarise(`Peak sCr` = round(max(SCR), 2),
                `Peak stage` = as.integer(max(STAGE)),
                `Nadir eGFR` = round(min(eGFR), 1),
                `Peak NGAL` = round(max(NGAL)),
                `Viable nadir (%)` = round(min(VIABLE), 1),
                `Final eGFR` = round(dplyr::last(eGFR), 1),
                `Fibrosis (%)` = round(100 * dplyr::last(FIB), 2),
                .groups = "drop")
  })

  output$p_fib <- renderPlot({
    long_plot(sim(), c("TGFB", "MYO", "FIB", "REPAIR"),
              c("TGF-beta1", "Myofibroblasts", "Fibrosis", "Repair capacity"),
              "Normalised / fraction", "Repair versus fibrosis")
  })
  output$ckd_txt <- renderPrint({
    d <- sim()
    cat("End of simulation (day", round(max(d$time) / 24), "):\n")
    cat("  eGFR            :", sprintf("%.0f mL/min/1.73m2 (%.0f %% of baseline)",
                                       dplyr::last(d$eGFR),
                                       100 * dplyr::last(d$eGFR) / input$gfr0), "\n")
    cat("  Lost tubular mass:", sprintf("%.1f %%", 100 * dplyr::last(d$DEAD)), "\n")
    cat("  Interstitial fibrosis:", sprintf("%.1f %%", 100 * dplyr::last(d$FIB)), "\n")
    cat("  Repair capacity :", sprintf("%.2f", dplyr::last(d$REPAIR)), "\n\n")
    cat("Fibrosis caps regeneration in the model: lost tubular mass can only be\n")
    cat("replaced where it has not been replaced by scar, which is how a severe\n")
    cat("or repeated insult leaves a permanent GFR deficit.\n")
  })

  output$calib_tbl <- renderTable({
    f <- "aki_calibration.csv"
    if (file.exists(f)) read.csv(f, check.names = FALSE) else aki_validate(write_csv = FALSE)
  })
}

shinyApp(ui, server)
