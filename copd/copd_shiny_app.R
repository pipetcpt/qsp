## =============================================================================
## COPD QSP Model — Shiny dashboard (v2, 2026-12-16)
## =============================================================================
## This app does NOT carry its own copy of the model. It sources
## copd_mrgsolve_model.R, so the dashboard and the published model can never
## drift apart. (The v1 app embedded a second, divergent model whose $TABLE
## block referenced variables declared in $ODE; neither it nor the model file
## could compile.)
##
##   shiny::runApp("copd_shiny_app.R")
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(plotly)
  library(DT)
})

# source() evaluates in the global environment by default, so the guard flag
# has to be set there too or the model file would run its whole demo on startup.
assign("COPD_SOURCE_ONLY", TRUE, envir = globalenv())
.copd_dir <- if (nzchar(Sys.getenv("COPD_DIR"))) Sys.getenv("COPD_DIR") else "."
source(file.path(.copd_dir, "copd_mrgsolve_model.R"))

SCEN   <- copd_scenarios(365)
SNAMES <- names(SCEN)
PAL <- c("#616161", "#1565C0", "#00838F", "#2E7D32", "#AD1457",
         "#E65100", "#6A1B9A", "#4E342E", "#827717", "#283593")
names(PAL) <- SNAMES

pl <- function(df, x, y, ylab, title, colour = "#1565C0", hline = NULL) {
  p <- plot_ly(df, x = df[[x]], y = df[[y]], type = "scatter",
               mode = "lines", line = list(color = colour, width = 2),
               hovertemplate = paste0("day %{x:.0f}<br>%{y:.3f}<extra></extra>")) |>
    layout(title = list(text = title, font = list(size = 13)),
           xaxis = list(title = "Day"), yaxis = list(title = ylab),
           margin = list(t = 36))
  if (!is.null(hline))
    p <- p |> layout(shapes = list(list(type = "line", xref = "paper",
            x0 = 0, x1 = 1, y0 = hline, y1 = hline,
            line = list(dash = "dot", color = "#9E9E9E"))))
  p
}

multi <- function(df, y, ylab, title) {
  p <- plot_ly()
  for (s in unique(df$Scenario)) {
    d <- df[df$Scenario == s, ]
    p <- add_trace(p, x = d$day, y = d[[y]], type = "scatter", mode = "lines",
                   name = s, line = list(color = PAL[[s]], width = 2))
  }
  layout(p, title = list(text = title, font = list(size = 13)),
         xaxis = list(title = "Day"), yaxis = list(title = ylab),
         legend = list(orientation = "h", y = -0.25, font = list(size = 9)),
         margin = list(t = 36, b = 110))
}

# =============================================================================
# UI
# =============================================================================
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "COPD QSP Model", titleWidth = 300),
  dashboardSidebar(width = 300,
    sidebarMenu(
      menuItem("Patient profile",        tabName = "profile",  icon = icon("user")),
      menuItem("Pharmacokinetics",       tabName = "pk",       icon = icon("flask")),
      menuItem("Lung function",          tabName = "lung",     icon = icon("wind")),
      menuItem("Inflammation",           tabName = "inflam",   icon = icon("vial")),
      menuItem("Clinical endpoints",     tabName = "clin",     icon = icon("chart-line")),
      menuItem("Structure & circulation",tabName = "struct",   icon = icon("heart-pulse")),
      menuItem("Scenario comparison",    tabName = "compare",  icon = icon("layer-group")),
      menuItem("Exacerbation risk",      tabName = "risk",     icon = icon("triangle-exclamation"))
    ),
    hr(),
    selectInput("scen", "Treatment scenario", choices = SNAMES, selected = SNAMES[6]),
    sliderInput("fev1", "Baseline FEV1 (% predicted)", 20, 80, 55, 1),
    sliderInput("eos",  "Blood eosinophils (cells/uL)", 50, 800, 200, 25),
    sliderInput("emph", "Baseline emphysema (% LAA)", 5, 50, 20, 1),
    sliderInput("smoke","Smoking exposure (0 = never)", 0, 2, 1, 0.1),
    sliderInput("quit", "Smoking cessation on day (999 = never)", 0, 999, 999, 1),
    sliderInput("a1at", "Alpha-1 antitrypsin gene dose", 0.1, 1.2, 1.0, 0.05),
    sliderInput("years","Simulation horizon (years)", 1, 10, 1, 1),
    checkboxInput("chal", "Add acute exacerbation challenge at day 30", FALSE)
  ),
  dashboardBody(
    tags$head(tags$style(HTML(
      ".content-wrapper{background:#F4F6F8}.small-box h3{font-size:26px}"))),
    tabItems(
      tabItem("profile",
        fluidRow(valueBoxOutput("vb_gold", 3), valueBoxOutput("vb_fev1", 3),
                 valueBoxOutput("vb_ae", 3),  valueBoxOutput("vb_cat", 3)),
        fluidRow(box(width = 7, status = "primary", solidHeader = TRUE,
                     title = "Where this patient ends up",
                     DTOutput("tbl_profile")),
                 box(width = 5, status = "primary", solidHeader = TRUE,
                     title = "Steroid responsiveness (HDAC2)",
                     plotlyOutput("p_hdac", height = 260),
                     helpText("Oxidative stress inactivates HDAC2, which NF-kB",
                              "transrepression by inhaled corticosteroid depends on.",
                              "Cessation restores it; type-2 suppression does not need it.")))),
      tabItem("pk",
        fluidRow(box(width = 6, title = "Plasma concentrations (ng/mL)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_pk_plasma", height = 320)),
                 box(width = 6, title = "Lung lining-fluid concentrations (ng/mL)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_pk_elf", height = 320))),
        fluidRow(box(width = 12, title = "Receptor / target occupancy",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_occ", height = 320),
                     helpText("Tiotropium's 24-hour action comes from a 27-hour M3",
                              "dissociation half-life, not from lung drug levels.")))),
      tabItem("lung",
        fluidRow(box(width = 8, title = "FEV1 (% predicted)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_fev1", height = 340)),
                 box(width = 4, title = "Structural vs observed", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_fev1s", height = 340))),
        fluidRow(box(width = 6, title = "Mucus / MUC5AC index", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_muc", height = 280)),
                 box(width = 6, title = "Resting SpO2 (%)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_spo2", height = 280)))),
      tabItem("inflam",
        fluidRow(box(width = 6, title = "Sputum CXCL8 / IL-8 (pg/mL)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_il8", height = 270)),
                 box(width = 6, title = "Sputum neutrophils (x10^6/mL)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_neut", height = 270))),
        fluidRow(box(width = 6, title = "Free neutrophil elastase (normalised)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_ne", height = 270)),
                 box(width = 6, title = "Blood eosinophils (cells/uL)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_eos", height = 270))),
        fluidRow(box(width = 4, title = "Serum CRP (mg/L)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_crp", height = 250)),
                 box(width = 4, title = "Plasma fibrinogen (g/L)", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_fib", height = 250)),
                 box(width = 4, title = "Airway bacterial load", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_bact", height = 250)))),
      tabItem("clin",
        fluidRow(box(width = 6, title = "Cumulative expected exacerbations",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_ae", height = 300)),
                 box(width = 6, title = "Exacerbation hazard (events/yr)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_haz", height = 300))),
        fluidRow(box(width = 6, title = "CAT score", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_cat", height = 280)),
                 box(width = 6, title = "mMRC dyspnoea grade", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_mmrc", height = 280)))),
      tabItem("struct",
        fluidRow(box(width = 6, title = "Emphysema index (% LAA-950)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_emph", height = 300)),
                 box(width = 6, title = "Pulmonary vascular resistance (Wood units)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_pvr", height = 300))),
        fluidRow(box(width = 6, title = "Mean pulmonary artery pressure (mmHg)",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_mpap", height = 280)),
                 box(width = 6, title = "RV mass index", status = "primary",
                     solidHeader = TRUE, plotlyOutput("p_rv", height = 280)))),
      tabItem("compare",
        fluidRow(box(width = 12, status = "warning", solidHeader = TRUE,
                     title = "All 10 scenarios at the current patient phenotype",
                     actionButton("go", "Run all scenarios", class = "btn-primary"),
                     helpText("Runs 10 one-year simulations; takes a few seconds."))),
        fluidRow(box(width = 6, title = "FEV1", status = "primary", solidHeader = TRUE,
                     plotlyOutput("c_fev1", height = 380)),
                 box(width = 6, title = "Cumulative exacerbations", status = "primary",
                     solidHeader = TRUE, plotlyOutput("c_ae", height = 380))),
        fluidRow(box(width = 12, title = "End-of-year summary", status = "primary",
                     solidHeader = TRUE, DTOutput("c_tbl")))),
      tabItem("risk",
        fluidRow(box(width = 12, status = "warning", solidHeader = TRUE,
                     title = "Blood-eosinophil gradient in inhaled-corticosteroid benefit",
                     actionButton("go2", "Compute gradient", class = "btn-primary"),
                     helpText("Triple therapy versus LAMA/LABA, as a function of the",
                              "patient's blood eosinophil count. The gradient is an",
                              "emergent property of the HDAC2 / type-2 split, not a",
                              "hard-coded response rule."))),
        fluidRow(box(width = 7, title = "Exacerbation rate ratio vs eosinophil count",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_grad", height = 360)),
                 box(width = 5, title = "Hazard decomposition at end of year",
                     status = "primary", solidHeader = TRUE,
                     plotlyOutput("p_decomp", height = 360))))
    )
  )
)

# =============================================================================
# SERVER
# =============================================================================
server <- function(input, output, session) {

  phen <- reactive(list(
    FEV1_INIT  = input$fev1,
    EOS_SET    = input$eos,
    EMPH_INIT  = input$emph,
    SMOKE_RATE = input$smoke,
    QUIT_DAY   = if (input$quit >= 999) 1e7 else input$quit,
    A1AT_GENE  = input$a1at
  ))

  # A scenario's own parameters must win over the generic patient sliders:
  # scenarios 9 and 10 set QUIT_DAY = 0, and the sidebar's cessation slider
  # would otherwise silently override it and run them as non-cessation arms.
  phen_for <- function(sc) {
    p <- phen()
    p[setdiff(names(p), names(sc$par))]
  }

  sim <- reactive({
    sc <- SCEN[[input$scen]]
    if (isTRUE(input$chal)) {
      ch <- copd_challenge(30)
      sc$ev <- if (is.null(sc$ev)) ch else c(sc$ev, ch)
    }
    o <- copd_run(sc, phen_for(sc), end = 8760 * input$years, delta = 3)
    o$day <- o$time / 24
    o
  })

  last <- function(v) tail(sim()[[v]], 1)

  output$vb_gold <- renderValueBox(
    valueBox(paste("GOLD", last("GOLD")), "Airflow-limitation grade at end",
             icon = icon("lungs"), color = "aqua"))
  output$vb_fev1 <- renderValueBox(
    valueBox(sprintf("%.1f %%", last("FEV1")), "FEV1 % predicted at end",
             icon = icon("wind"), color = "blue"))
  output$vb_ae <- renderValueBox(
    valueBox(sprintf("%.2f", last("AE_CUM") / input$years),
             "Exacerbations per year", icon = icon("triangle-exclamation"),
             color = "orange"))
  output$vb_cat <- renderValueBox(
    valueBox(sprintf("%.1f", last("CAT")), "CAT score at end",
             icon = icon("clipboard-list"), color = "purple"))

  output$tbl_profile <- renderDT({
    o <- sim()
    d <- data.frame(
      Quantity = c("FEV1 (% predicted)", "FEV1 decline (mL/yr)",
                   "Emphysema (% LAA)", "Exacerbations / yr",
                   "Blood eosinophils (cells/uL)", "Sputum IL-8 (ng/mL)",
                   "Serum CRP (mg/L)", "Fibrinogen (g/L)",
                   "SpO2 (%)", "mPAP (mmHg)", "RV mass index",
                   "CAT", "mMRC", "HDAC2 activity"),
      Start = sprintf("%.2f", c(o$FEV1[1], NA, o$EMPH[1], o$AE_RATE[1], o$EOS[1],
                 o$IL8[1]/1000, o$CRP[1], o$FIB[1], o$SpO2[1], o$mPAP[1],
                 o$RVMI[1], o$CAT[1], o$mMRC[1], o$HDAC2T[1])),
      End = sprintf("%.2f", c(tail(o$FEV1,1),
                 (tail(o$FEV1S,1) - o$FEV1S[1]) * 30 / input$years,
                 tail(o$EMPH,1), tail(o$AE_RATE,1), tail(o$EOS,1),
                 tail(o$IL8,1)/1000, tail(o$CRP,1), tail(o$FIB,1),
                 tail(o$SpO2,1), tail(o$mPAP,1), tail(o$RVMI,1),
                 tail(o$CAT,1), tail(o$mMRC,1), tail(o$HDAC2T,1))),
      check.names = FALSE)
    datatable(d, rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  output$p_hdac <- renderPlotly(pl(sim(), "day", "HDAC2T",
    "HDAC2 activity (fraction of normal)", "HDAC2", "#6A1B9A"))

  # ---- PK ------------------------------------------------------------------
  output$p_pk_plasma <- renderPlotly({
    o <- sim(); o <- o[o$day <= min(14, max(o$day)), ]
    plot_ly() |>
      add_trace(x = o$day, y = o$CP_LAMA * 1000, name = "tiotropium (pg/mL)",
                type = "scatter", mode = "lines", line = list(color = "#1565C0")) |>
      add_trace(x = o$day, y = o$CP_LABA * 1000, name = "salmeterol (pg/mL)",
                type = "scatter", mode = "lines", line = list(color = "#2E7D32")) |>
      add_trace(x = o$day, y = o$CP_ICS, name = "budesonide (ng/mL)",
                type = "scatter", mode = "lines", line = list(color = "#AD1457")) |>
      add_trace(x = o$day, y = o$CP_PDE4, name = "roflumilast (ng/mL)",
                type = "scatter", mode = "lines", line = list(color = "#E65100")) |>
      add_trace(x = o$day, y = o$CP_NOX, name = "roflumilast N-oxide (ng/mL)",
                type = "scatter", mode = "lines", line = list(color = "#FF8F00")) |>
      layout(xaxis = list(title = "Day"), yaxis = list(title = "Concentration"),
             legend = list(orientation = "h", y = -0.25, font = list(size = 9)),
             margin = list(b = 90))
  })

  output$p_pk_elf <- renderPlotly({
    o <- sim(); o <- o[o$day <= min(7, max(o$day)), ]
    plot_ly() |>
      add_trace(x = o$day, y = o$CELF_LAMA, name = "tiotropium", type = "scatter",
                mode = "lines", line = list(color = "#1565C0")) |>
      add_trace(x = o$day, y = o$CELF_LABA, name = "salmeterol", type = "scatter",
                mode = "lines", line = list(color = "#2E7D32")) |>
      add_trace(x = o$day, y = o$CELF_ICS, name = "budesonide", type = "scatter",
                mode = "lines", line = list(color = "#AD1457")) |>
      layout(xaxis = list(title = "Day"),
             yaxis = list(title = "ELF concentration (ng/mL)", type = "log"),
             legend = list(orientation = "h", y = -0.25, font = list(size = 9)),
             margin = list(b = 90))
  })

  output$p_occ <- renderPlotly({
    o <- sim(); o <- o[o$day <= min(14, max(o$day)), ]
    plot_ly() |>
      add_trace(x = o$day, y = o$OCC_M3, name = "M3 (tiotropium)", type = "scatter",
                mode = "lines", line = list(color = "#1565C0")) |>
      add_trace(x = o$day, y = o$OCC_B2, name = "beta2 (salmeterol)", type = "scatter",
                mode = "lines", line = list(color = "#2E7D32")) |>
      add_trace(x = o$day, y = o$OCC_GR, name = "GR (budesonide)", type = "scatter",
                mode = "lines", line = list(color = "#AD1457")) |>
      add_trace(x = o$day, y = o$OCCPDE4, name = "PDE4 (roflumilast)", type = "scatter",
                mode = "lines", line = list(color = "#E65100")) |>
      add_trace(x = o$day, y = o$OCCAZI, name = "azithromycin tissue", type = "scatter",
                mode = "lines", line = list(color = "#4E342E")) |>
      layout(xaxis = list(title = "Day"),
             yaxis = list(title = "Occupancy (fraction)", range = c(0, 1.05)),
             legend = list(orientation = "h", y = -0.25, font = list(size = 9)),
             margin = list(b = 90))
  })

  # ---- lung function -------------------------------------------------------
  output$p_fev1 <- renderPlotly(pl(sim(), "day", "FEV1", "FEV1 (% predicted)",
                                   "Observed FEV1", "#1565C0", hline = 50))
  output$p_fev1s <- renderPlotly({
    o <- sim()
    plot_ly() |>
      add_trace(x = o$day, y = o$FEV1, name = "observed", type = "scatter",
                mode = "lines", line = list(color = "#1565C0")) |>
      add_trace(x = o$day, y = o$FEV1S, name = "structural", type = "scatter",
                mode = "lines", line = list(color = "#9E9E9E", dash = "dot")) |>
      layout(xaxis = list(title = "Day"), yaxis = list(title = "% predicted"),
             legend = list(orientation = "h", y = -0.25), margin = list(b = 80))
  })
  output$p_muc  <- renderPlotly(pl(sim(), "day", "MUC", "Mucus index", "MUC5AC", "#00838F", 1))
  output$p_spo2 <- renderPlotly(pl(sim(), "day", "SpO2", "SpO2 (%)", "Oxygen saturation", "#C62828"))

  # ---- inflammation --------------------------------------------------------
  output$p_il8  <- renderPlotly(pl(sim(), "day", "IL8",  "pg/mL", "CXCL8", "#E53935", 8000))
  output$p_neut <- renderPlotly(pl(sim(), "day", "NEUT", "x10^6/mL", "Neutrophils", "#C62828", 5))
  output$p_ne   <- renderPlotly(pl(sim(), "day", "NE",   "normalised", "Free elastase", "#8E24AA", 1))
  output$p_eos  <- renderPlotly(pl(sim(), "day", "EOS",  "cells/uL", "Eosinophils", "#2E7D32", 300))
  output$p_crp  <- renderPlotly(pl(sim(), "day", "CRP",  "mg/L", "CRP", "#F57C00", 4))
  output$p_fib  <- renderPlotly(pl(sim(), "day", "FIB",  "g/L", "Fibrinogen", "#6D4C41", 3.8))
  output$p_bact <- renderPlotly(pl(sim(), "day", "BACT", "normalised", "Bacterial load", "#455A64", 1))

  # ---- clinical ------------------------------------------------------------
  output$p_ae   <- renderPlotly(pl(sim(), "day", "AE_CUM",  "events", "Cumulative exacerbations", "#E65100"))
  output$p_haz  <- renderPlotly(pl(sim(), "day", "AE_RATE", "events/yr", "Hazard", "#BF360C"))
  output$p_cat  <- renderPlotly(pl(sim(), "day", "CAT",     "points", "CAT", "#6A1B9A", 10))
  output$p_mmrc <- renderPlotly(pl(sim(), "day", "mMRC",    "grade", "mMRC", "#283593", 2))

  # ---- structure -----------------------------------------------------------
  output$p_emph <- renderPlotly(pl(sim(), "day", "EMPH",   "% LAA-950", "Emphysema", "#5D4037"))
  output$p_pvr  <- renderPlotly(pl(sim(), "day", "PVR_WU", "Wood units", "PVR", "#00695C", 2))
  output$p_mpap <- renderPlotly(pl(sim(), "day", "mPAP",   "mmHg", "mPAP", "#AD1457", 20))
  output$p_rv   <- renderPlotly(pl(sim(), "day", "RVMI",   "normalised", "RV mass", "#37474F", 1))

  # ---- scenario comparison -------------------------------------------------
  allsim <- eventReactive(input$go, {
    withProgress(message = "Running 10 scenarios", value = 0, {
      out <- lapply(seq_along(SCEN), function(i) {
        incProgress(1 / length(SCEN))
        o <- copd_run(SCEN[[i]], phen_for(SCEN[[i]]), end = 8760, delta = 12)
        o$day <- o$time / 24; o$Scenario <- SNAMES[i]; o
      })
      do.call(rbind, out)
    })
  }, ignoreNULL = FALSE)

  output$c_fev1 <- renderPlotly(multi(allsim(), "FEV1", "FEV1 (% predicted)", "FEV1"))
  output$c_ae   <- renderPlotly(multi(allsim(), "AE_CUM", "events", "Cumulative exacerbations"))
  output$c_tbl  <- renderDT({
    a <- allsim()
    pbo <- a[a$Scenario == SNAMES[1], ]
    d <- do.call(rbind, lapply(SNAMES, function(s) {
      o <- a[a$Scenario == s, ]
      data.frame(Scenario = s,
        `FEV1 trough` = round(tail(o$FEV1, 1), 2),
        `dFEV1 (mL)`  = round((tail(o$FEV1,1) - tail(pbo$FEV1,1)) * 30, 0),
        `Decline (mL/yr)` = round((tail(o$FEV1S,1) - o$FEV1S[1]) * 30, 1),
        `Exac/yr` = round(tail(o$AE_CUM, 1), 3),
        `Rate ratio` = round(tail(o$AE_CUM,1) / tail(pbo$AE_CUM,1), 3),
        `IL-8 (ng/mL)` = round(tail(o$IL8,1)/1000, 2),
        Eos = round(tail(o$EOS,1), 0),
        CRP = round(tail(o$CRP,1), 2),
        CAT = round(tail(o$CAT,1), 1),
        check.names = FALSE)
    }))
    datatable(d, rownames = FALSE, options = list(dom = "t", pageLength = 12))
  })

  # ---- eosinophil gradient -------------------------------------------------
  grad <- eventReactive(input$go2, {
    es <- c(50, 100, 150, 200, 300, 400, 600)
    withProgress(message = "Sweeping eosinophil counts", value = 0, {
      rr <- sapply(es, function(e) {
        incProgress(1 / length(es))
        a <- copd_run(SCEN[[6]], modifyList(phen_for(SCEN[[6]]), list(EOS_SET = e)), delta = 12)
        b <- copd_run(SCEN[[4]], modifyList(phen_for(SCEN[[4]]), list(EOS_SET = e)), delta = 12)
        tail(a$AE_CUM, 1) / tail(b$AE_CUM, 1)
      })
    })
    data.frame(eos = es, rr = rr)
  }, ignoreNULL = FALSE)

  output$p_grad <- renderPlotly({
    g <- grad()
    plot_ly(g, x = ~eos, y = ~rr, type = "scatter", mode = "lines+markers",
            line = list(color = "#AD1457", width = 3),
            marker = list(size = 9, color = "#AD1457")) |>
      layout(xaxis = list(title = "Blood eosinophils (cells/uL)"),
             yaxis = list(title = "Exacerbation rate ratio, triple vs LAMA/LABA"),
             shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                y0 = 1, y1 = 1,
                                line = list(dash = "dot", color = "#9E9E9E"))))
  })

  output$p_decomp <- renderPlotly({
    o <- tail(sim(), 1)
    p <- param(mod_copd)
    comp <- c(Neutrophilic = as.numeric(p$W_NEUT) * o$NEUT / as.numeric(p$NEUT_SET),
              Eosinophilic = as.numeric(p$W_EOS)  * o$EOS  / as.numeric(p$EOS_REF),
              Bacterial    = as.numeric(p$W_BACT) * o$BACT,
              Mucus        = as.numeric(p$W_MUC)  * o$MUC)
    plot_ly(x = names(comp), y = as.numeric(comp), type = "bar",
            marker = list(color = c("#C62828", "#2E7D32", "#455A64", "#00838F"))) |>
      layout(xaxis = list(title = ""),
             yaxis = list(title = "Contribution to exacerbation hazard"))
  })
}

shinyApp(ui, server)
