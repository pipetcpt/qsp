## =============================================================================
##  div_shiny_app.R  ·  v2.0 (2026-12-17)
##  Diverticular Disease (게실병) — QSP explorer
##
##  Eight tabs:
##    1 Patient profile     — age, diet, NSAID, prior episodes → baseline state,
##                            lifetime diverticula trajectory
##    2 Drug PK             — rifaximin (stool), mesalamine (mucosa),
##                            ciprofloxacin / metronidazole (plasma)
##    3 Luminal PD          — commensals, SCFA, pathobionts, barrier,
##                            low-grade inflammation, visceral hypersensitivity
##    4 Acute episode       — micro-perforation inoculum → tissue bacteria,
##                            abscess, neutrophils, IL-6, CRP, pain; antibiotics
##    5 Clinical endpoints  — cumulative diverticulitis risk, SUDD symptom score
##    6 Scenario comparison — the 12 named scenarios side by side
##    7 Biomarkers          — CRP, IL-6, calprotectin-like CHR, microbiome index
##    8 Calibration         — the 40 checks from div_calibration_checks.R
##
##  Run:      shiny::runApp("div_shiny_app.R")
##  Requires: shiny, mrgsolve, dplyr, tidyr, ggplot2
##  Sources:  div_mrgsolve_model.R (same directory) — the app holds no model copy.
## =============================================================================

library(shiny)
library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

source("div_mrgsolve_model.R", local = TRUE)
mod0 <- div_model()

theme_div <- function() {
  theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank(), legend.position = "bottom",
          plot.title = element_text(face = "bold"), strip.text = element_text(face = "bold"))
}
PAL <- c(untreated = "#9E9E9E", treated = "#1565C0", observation = "#C62828",
         antibiotics = "#2E7D32")

## ---------------------------------------------------------------- helpers
regimen_events <- function(input, days) {
  ev <- NULL
  if (isTRUE(input$rx_on))
    ev <- rbind(ev, rifaximin_cyclic(dose = input$rx_dose, per_day = 2, days_on = input$rx_days,
                                     months = ceiling(days / 30) + 1))
  if (isTRUE(input$mes_on))
    ev <- rbind(ev, mesalamine_daily(g_day = input$mes_dose, days = days,
                                     days_on = if (input$mes_cyclic) 10 else NULL))
  if (!is.null(ev)) ev <- ev[ev$time <= days, ]
  ev
}
sim1 <- function(m, ev, end, delta) {
  if (is.null(ev) || !nrow(ev)) as.data.frame(mrgsim(m, end = end, delta = delta))
  else as.data.frame(mrgsim_d(m, as_events(ev), end = end, delta = delta, obsonly = TRUE))
}

## ===================================================================== UI
ui <- navbarPage(
  title = "Diverticular disease QSP · 게실병",
  header = div(style = "padding: 0 16px;",
    fluidRow(
      column(2, numericInput("age", "Age (years)", 60, min = 30, max = 90)),
      column(2, sliderInput("fiber", "Fibre intake (g/day)", 5, 45, 15, step = 1)),
      column(2, checkboxInput("nsaid", "Regular NSAID use", FALSE)),
      column(2, sliderInput("scar0", "Prior-episode damage (SCAR)", 0, 2, 0, step = 0.05)),
      column(2, sliderInput("susd", "Diverticulum susceptibility (×)", 0.1, 20, 3, step = 0.1)),
      column(2, sliderInput("frail", "Hazard frailty (×)", 0.2, 4, 1, step = 0.1))
    )),

  tabPanel("1 · Patient profile",
    fluidRow(
      column(5, h4("Baseline state (drug-free steady state)"), tableOutput("baseline")),
      column(7, plotOutput("lifetime", height = 380))
    ),
    p("Diverticula form with age-related wall elastosis; fibre changes them only weakly (the model ",
      "follows Peery 2012/2016, not the Painter–Burkitt pressure hypothesis). Fibre acts on ",
      "diverticulitis risk through commensals, SCFA and the mucosal barrier.")),

  tabPanel("2 · Drug PK",
    sidebarLayout(
      sidebarPanel(width = 3,
        checkboxInput("rx_on", "Rifaximin (cyclic)", TRUE),
        sliderInput("rx_dose", "Rifaximin dose (mg, BID)", 200, 800, 400, step = 100),
        sliderInput("rx_days", "Days on per month", 1, 30, 7),
        checkboxInput("mes_on", "Mesalamine", FALSE),
        sliderInput("mes_dose", "Mesalamine (g/day)", 0.8, 4.8, 1.6, step = 0.4),
        checkboxInput("mes_cyclic", "Cyclic (10 d/month)", FALSE),
        sliderInput("pk_days", "Window (days)", 7, 120, 40)),
      mainPanel(width = 9, plotOutput("pk_lum", height = 330), plotOutput("pk_abx", height = 300)))),

  tabPanel("3 · Luminal PD",
    fluidRow(column(3, sliderInput("pd_years", "Horizon (years)", 0.5, 5, 1, step = 0.5)),
             column(9, helpText("Uses the regimen chosen on the PK tab; grey = same patient untreated."))),
    plotOutput("pd_panel", height = 560)),

  tabPanel("4 · Acute episode",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("inoc", "Micro-perforation inoculum (relative)", 0.1, 6, 0.85, step = 0.05),
        sliderInput("tpres", "Presentation (days after onset)", 0.5, 5, 2, step = 0.5),
        sliderInput("abx_days", "Cipro 500 BID + metro 500 TID (days)", 0, 14, 7),
        helpText("Typical inoculum 0.85 (VP median). Complicated = abscess > 1 unit.")),
      mainPanel(width = 9, tableOutput("ep_summary"), plotOutput("ep_panel", height = 520)))),

  tabPanel("5 · Clinical endpoints",
    fluidRow(column(3, sliderInput("ce_years", "Horizon (years)", 1, 20, 10))),
    fluidRow(column(6, plotOutput("risk_plot", height = 380)),
             column(6, plotOutput("sym_plot", height = 380))),
    tableOutput("risk_table")),

  tabPanel("6 · Scenario comparison",
    fluidRow(column(4, checkboxGroupInput("scen", "Scenarios", div_scenarios,
                                          selected = div_scenarios[c(1, 2, 4, 5)])),
             column(8, selectInput("scen_var", "Output",
                                   c("PATH", "CHR", "VH", "SYM", "PDIV", "COMM", "BARR", "CRP", "PAIN", "ABSC"),
                                   selected = "PDIV"))),
    plotOutput("scen_plot", height = 420), tableOutput("scen_table")),

  tabPanel("7 · Biomarkers",
    fluidRow(column(3, radioButtons("bm_case", "Case",
                                    c("Acute episode (tab 4 settings)" = "ep",
                                      "Chronic regimen (tab 2 settings)" = "chr")))),
    plotOutput("bm_plot", height = 520)),

  tabPanel("8 · Calibration",
    p("40 checks produced by ", code("Rscript div_calibration_checks.R"),
      "; ‘fit’ marks targets used to set a parameter, the rest are independent."),
    tableOutput("calib"))
)

## ================================================================= server
server <- function(input, output, session) {

  pat <- reactive({
    param(mod0, AGE0 = input$age, FIBER = input$fiber, NSAID = as.numeric(input$nsaid),
          SCAR0 = input$scar0, SUSD = input$susd, FRAIL = input$frail)
  })

  ## ---- 1 patient profile
  output$baseline <- renderTable({
    dd <- as.data.frame(mrgsim(pat(), end = 1, delta = 1)); d <- dd[1, ]
    data.frame(
      Quantity = c("Diverticula (n)", "Stool mass (g/day)", "Segmental pressure (mmHg)",
                   "Butyrogenic commensals (rel.)", "Butyrate (mmol/kg)", "Pathobionts (rel.)",
                   "Barrier integrity (0-1)", "Low-grade inflammation (ug/g)",
                   "Visceral hypersensitivity (%)", "SUDD symptom score (0-10)",
                   "Diverticulitis hazard (/1000 py)"),
      Value = c(d$DIV, d$STOOL, d$PRES, d$COMM, d$SCFA, d$PATH, d$BARR, d$CHR, d$VH, d$SYM,
                dd$CUMH[2] * 365 * 1000))
  }, digits = 2)
  output$lifetime <- renderPlot({
    ages <- seq(30, 90, by = 5)
    dv <- sapply(ages, function(a) as.data.frame(mrgsim(param(pat(), AGE0 = a), end = 0, delta = 1))$DIV)
    ggplot(data.frame(age = ages, DIV = dv), aes(age, DIV)) + geom_line(linewidth = 1.1, colour = "#6A1B9A") +
      geom_vline(xintercept = input$age, linetype = 2) +
      scale_y_continuous(trans = "log1p", breaks = c(0, 1, 3, 10, 30, 100)) +
      labs(title = "Diverticula over life (this patient)", x = "Age (years)", y = "Diverticula (n)") +
      theme_div()
  })

  ## ---- 2 PK
  pkdat <- reactive({
    sim1(pat(), regimen_events(input, input$pk_days), input$pk_days, 1/24)
  })
  output$pk_lum <- renderPlot({
    d <- pkdat() %>% select(time, `Rifaximin stool (ug/g)` = CRXstool, `Mucosal 5-ASA (ng/mg)` = MESM) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(colour = "#1565C0", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Luminal drugs", x = "Day", y = NULL) + theme_div()
  })
  output$pk_abx <- renderPlot({
    d <- sim1(pat(), cipro_metro(start = 0, days = 7), 8, 1/48) %>%
      select(time, `Ciprofloxacin (mg/L)` = CIPC, `Metronidazole (mg/L)` = METC) %>% pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(colour = "#2E7D32", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(title = "Systemic antibiotics: 500 mg BID / 500 mg TID for 7 days", x = "Day", y = NULL) +
      theme_div()
  })

  ## ---- 3 luminal PD
  pd <- reactive({
    end <- input$pd_years * 365
    a <- sim1(pat(), regimen_events(input, end), end, 1); a$arm <- "treated"
    b <- sim1(pat(), NULL, end, 1); b$arm <- "untreated"
    bind_rows(a, b)
  })
  output$pd_panel <- renderPlot({
    d <- pd() %>% select(time, arm, `Commensals` = COMM, `Butyrate (mmol/kg)` = SCFA,
                         `Pathobionts` = PATH, `Barrier (0-1)` = BARR,
                         `Low-grade inflammation (ug/g)` = CHR, `Visceral hypersens. (%)` = VH) %>%
      pivot_longer(-c(time, arm))
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + scale_colour_manual(values = PAL) +
      labs(x = "Day", y = NULL, colour = NULL) + theme_div()
  })

  ## ---- 4 acute episode
  ep <- reactive({
    m <- pat()
    o <- sim1(m, episode(input$inoc), 60, 0.05); o$arm <- "observation"
    a <- if (input$abx_days > 0) {
      x <- sim1(m, rbind(episode(input$inoc), cipro_metro(start = input$tpres, days = input$abx_days)), 60, 0.05)
      x$arm <- "antibiotics"; x
    } else NULL
    bind_rows(o, a)
  })
  output$ep_summary <- renderTable({
    ep() %>% group_by(arm) %>% summarise(
      `CRP at presentation (mg/L)` = CRP[which.min(abs(time - input$tpres))],
      `Peak CRP (mg/L)` = max(CRP), `Peak IL-6 (pg/mL)` = max(IL6),
      `Peak abscess` = max(ABSC),
      Complicated = ifelse(max(ABSC) > 1, "yes", "no"),
      `Recovery (days after presentation)` = {
        ipk <- which.max(PAIN); r <- time[time > max(input$tpres, time[ipk]) & PAIN < 2][1] - input$tpres
        ifelse(is.na(r), ">58", sprintf("%.1f", r)) },
      .groups = "drop")
  }, digits = 1)
  output$ep_panel <- renderPlot({
    d <- ep() %>% select(time, arm, `Tissue bacteria` = TB, `Abscess` = ABSC, `Neutrophil inflammation` = NEU,
                         `IL-6 (pg/mL)` = IL6, `CRP (mg/L)` = CRP, `Pain (0-10)` = PAIN) %>%
      pivot_longer(-c(time, arm))
    ggplot(d, aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      geom_vline(xintercept = input$tpres, linetype = 3) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + scale_colour_manual(values = PAL) +
      labs(x = "Days after micro-perforation", y = NULL, colour = NULL) + theme_div()
  })

  ## ---- 5 clinical endpoints
  ce <- reactive({
    end <- input$ce_years * 365
    a <- sim1(pat(), regimen_events(input, end), end, 30); a$arm <- "treated"
    b <- sim1(pat(), NULL, end, 30); b$arm <- "untreated"
    bind_rows(a, b)
  })
  output$risk_plot <- renderPlot({
    ggplot(ce(), aes(time / 365, 100 * PDIV, colour = arm)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL) +
      labs(title = "P(≥1 diverticulitis episode)", x = "Years", y = "%", colour = NULL) + theme_div()
  })
  output$sym_plot <- renderPlot({
    ggplot(ce(), aes(time / 365, SYM, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 3, linetype = 2, colour = "grey40") + scale_colour_manual(values = PAL) +
      labs(title = "SUDD symptom score (≥3 = symptomatic)", x = "Years", y = "Score", colour = NULL) + theme_div()
  })
  output$risk_table <- renderTable({
    ce() %>% group_by(arm) %>% summarise(
      `P(episode) at 1 y (%)` = 100 * PDIV[which.min(abs(time - 365))],
      `P(episode) at horizon (%)` = 100 * last(PDIV),
      `Symptom score at horizon` = last(SYM), .groups = "drop")
  }, digits = 2)

  ## ---- 6 scenarios
  scen <- reactive({
    shiny::req(input$scen)
    bind_rows(lapply(input$scen, function(s)
      run_scenario(s, age = input$age, fiber = input$fiber, nsaid = as.numeric(input$nsaid),
                   years = if (grepl("Acute|inoculum", s)) 60 / 365 else 1)))
  })
  output$scen_plot <- renderPlot({
    ggplot(scen(), aes(time, .data[[input$scen_var]], colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = input$scen_var, colour = NULL) + theme_div() +
      guides(colour = guide_legend(ncol = 2))
  })
  output$scen_table <- renderTable({
    scen() %>% group_by(scenario) %>% summarise(
      days = max(time), `peak CRP` = max(CRP), `peak abscess` = max(ABSC),
      `PATH end` = last(PATH), `CHR end` = last(CHR), `VH end` = last(VH), `SYM end` = last(SYM),
      `P(episode) %` = 100 * last(PDIV), .groups = "drop")
  }, digits = 2)

  ## ---- 7 biomarkers
  output$bm_plot <- renderPlot({
    d <- if (input$bm_case == "ep") ep() else pd()
    d %>% select(time, arm, `CRP (mg/L)` = CRP, `IL-6 (pg/mL)` = IL6,
                 `Calprotectin-like CHR (ug/g)` = CHR, `Microbiome index C/(C+P)` = MICRO) %>%
      pivot_longer(-c(time, arm)) %>%
      ggplot(aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + scale_colour_manual(values = PAL) +
      labs(x = "Day", y = NULL, colour = NULL) + theme_div()
  })

  ## ---- 8 calibration
  output$calib <- renderTable({
    f <- "div_calibration_results.csv"
    if (!file.exists(f)) return(data.frame(note = "Run Rscript div_calibration_checks.R first"))
    read.csv(f, stringsAsFactors = FALSE)[, c("verdict", "area", "check", "observed", "model", "band", "fitted", "source")]
  })
}

shinyApp(ui, server)
