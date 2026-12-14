## =====================================================================
## Chronic hepatitis B — QSP Shiny dashboard (v2)
## 만성 B형 간염 QSP 대시보드 (v2)
##
## Sources chb_mrgsolve_model.R (the validated v2 model), so the app and
## the model can never diverge. Needs only shiny, ggplot2, dplyr, mrgsolve.
## Run:  shiny::runApp("chb_shiny_app.R")   or   Rscript -e 'shiny::runApp("chb_shiny_app.R")'
## Tabs: Patient profile · PK · Viral & antigen kinetics · Immune & liver ·
##       Clinical endpoints · Scenario comparison · Biomarkers · Validation
## =====================================================================
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(mrgsolve)
})

app_dir <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "chb_mrgsolve_model.R"))) d <- getwd()
  if (!file.exists(file.path(d, "chb_mrgsolve_model.R")) &&
      file.exists(file.path(d, "chronic-hepatitis-b", "chb_mrgsolve_model.R")))
    d <- file.path(d, "chronic-hepatitis-b")
  d
})
source(file.path(app_dir, "chb_mrgsolve_model.R"))

anchors_file <- file.path(app_dir, "chb_validation_anchors.csv")
theme_set(theme_bw(base_size = 13))
COLS <- c("#1f77b4", "#d62728", "#2ca02c", "#9467bd", "#ff7f0e", "#17becf", "#8c564b", "#e377c2")

## numeric inputs can arrive NULL (before the UI is flushed) or NA (box cleared)
`%||%` <- function(a, b) if (is.null(a) || length(a) != 1 || is.na(a)) b else a

## ---- regimen builder ---------------------------------------------------
build_events <- function(nuc, nuc_start_wk, nuc_stop_wk, peg, peg_start_wk, peg_wk,
                         kd, kd_start_wk, kd_wk, end_day, smooth) {
  ev_list <- list()
  if (nuc != "None") {
    s <- nuc_start_wk*7
    stop_day <- if (is.na(nuc_stop_wk) || nuc_stop_wk <= 0) end_day else min(end_day, nuc_stop_wk*7)
    if (stop_day > s) ev_list <- c(ev_list, list(chb_dose(nuc, s, stop_day - s, smooth = smooth)))
  }
  if (peg) ev_list <- c(ev_list, list(chb_dose("PEG", peg_start_wk*7, peg_wk*7)))
  if (kd == "GalNAc-siRNA 100 mg q4w")  ev_list <- c(ev_list, list(chb_dose("SIRNA", kd_start_wk*7, kd_wk*7, 100)))
  if (kd == "GalNAc-siRNA 200 mg q4w")  ev_list <- c(ev_list, list(chb_dose("SIRNA", kd_start_wk*7, kd_wk*7, 200)))
  if (kd == "ASO 300 mg weekly")        ev_list <- c(ev_list, list(chb_dose("ASO", kd_start_wk*7, kd_wk*7, 300)))
  if (!length(ev_list)) return(NULL)
  Reduce(c, ev_list)
}
kd_par <- function(kd) if (kd == "ASO 300 mg weekly") ASO_PAR else list()

## ---- population scenarios (Scenario tab) ------------------------------
scenario_defs <- list(
  "ETV 0.5 mg (HBeAg+), wk48"           = list(pop = "eplus", ev = function() chb_dose("ETV", 0, 336, smooth = TRUE), day = 336, par = list()),
  "TDF 300 mg (HBeAg+), wk48"           = list(pop = "eplus", ev = function() chb_dose("TDF", 0, 336, smooth = TRUE), day = 336, par = list()),
  "TAF 25 mg (HBeAg+), wk48"            = list(pop = "eplus", ev = function() chb_dose("TAF", 0, 336, smooth = TRUE), day = 336, par = list()),
  "Peg-IFN 48 wk (HBeAg+), wk72"        = list(pop = "eplus", ev = function() chb_dose("PEG", 0, 336), day = 504, par = list()),
  "ETV 0.5 mg (HBeAg-), wk48"           = list(pop = "eneg",  ev = function() chb_dose("ETV", 0, 336, smooth = TRUE), day = 336, par = list()),
  "Peg-IFN 48 wk (HBeAg-), wk72"        = list(pop = "eneg",  ev = function() chb_dose("PEG", 0, 336), day = 504, par = list()),
  "NUC 3 y + siRNA 48 wk (HBeAg-), EOT+24 wk" = list(pop = "eneg", ev = function() c(chb_dose("ETV", 0, 1599, smooth = TRUE), chb_dose("SIRNA", 1095, 336)), day = 1599, par = list()),
  "NUC 3 y + siRNA + Peg-IFN 48 wk, EOT+24 wk" = list(pop = "eneg", ev = function() c(chb_dose("ETV", 0, 1599, smooth = TRUE), chb_dose("SIRNA", 1095, 336, 200), chb_dose("PEG", 1095, 336)), day = 1599, par = list())
)

## =====================================================================
ui <- navbarPage(
  title = "Chronic hepatitis B · QSP v2",
  header = tags$style(HTML(".well{background:#f7f9fb} .small-note{color:#555;font-size:12px}")),
  tabPanel("Patient profile",
    sidebarLayout(
      sidebarPanel(width = 4,
        selectInput("pheno", "Phenotype", c("HBeAg-positive immune-active" = "eplus",
                                            "HBeAg-negative chronic hepatitis" = "eneg")),
        sliderInput("logV0", "Untreated HBV DNA (log10 IU/mL)", 3, 10, 8.7, 0.1),
        sliderInput("logS0", "HBsAg (log10 IU/mL)", 1.5, 5.5, 4.3, 0.1),
        sliderInput("I0", "Infected hepatocyte fraction", 0.02, 0.8, 0.45, 0.01),
        sliderInput("FZ", "HBsAg fraction from integrated DNA", 0.02, 0.95, 0.10, 0.01),
        sliderInput("logEA0", "HBeAg (log10 PEIU/mL; ignored if HBeAg-negative)", 0, 4, 2.6, 0.1),
        sliderInput("E0", "HBV-specific effector T-cell activity (rel.)", 0.1, 4, 0.9, 0.05),
        sliderInput("X0", "T-cell exhaustion (0-1)", 0.5, 0.97, 0.85, 0.01),
        sliderInput("AGE", "Age (y)", 18, 75, 35, 1),
        sliderInput("FIB0", "METAVIR fibrosis at start", 0, 3.4, 1.5, 0.1),
        sliderInput("ALTN", "Non-HBV ALT floor (IU/L)", 12, 60, 22, 1)),
      mainPanel(width = 8,
        h4("Solved untreated set point"),
        p(class = "small-note", "The model solves infection, production and immune constants so that the values on the left are an exact steady state (untreated drift < 1e-6 per decade)."),
        tableOutput("setpoint"),
        h4("Treatment regimen (used by every patient-level tab)"),
        fluidRow(
          column(4, selectInput("nuc", "Nucleos(t)ide analogue", c("None", "ETV", "TDF", "TAF"), "ETV"),
                    numericInput("nuc_start", "NUC start (week)", 0, 0, 520),
                    numericInput("nuc_stop", "NUC stop (week; 0 = never)", 0, 0, 520)),
          column(4, checkboxInput("peg", "Peginterferon alfa-2a 180 ug weekly", FALSE),
                    numericInput("peg_start", "Peg-IFN start (week)", 0, 0, 520),
                    numericInput("peg_wk", "Peg-IFN duration (weeks)", 48, 4, 96)),
          column(4, selectInput("kd", "HBV transcript knock-down", c("None", "GalNAc-siRNA 100 mg q4w",
                                   "GalNAc-siRNA 200 mg q4w", "ASO 300 mg weekly")),
                    numericInput("kd_start", "Knock-down start (week)", 156, 0, 520),
                    numericInput("kd_wk", "Knock-down duration (weeks)", 48, 4, 96))),
        sliderInput("years", "Simulation horizon (years)", 1, 15, 5, 1),
        verbatimTextOutput("regimen_txt"))
    )),
  tabPanel("PK",
    fluidRow(column(12, p(class = "small-note", "First 21 days of the selected regimen with real once-daily / weekly dosing (no smoothing)."),
                    plotOutput("pk_plot", height = 520), tableOutput("pk_table")))),
  tabPanel("Viral & antigen kinetics",
    fluidRow(column(12, plotOutput("viral_plot", height = 640)))),
  tabPanel("Immune & liver",
    fluidRow(column(12, plotOutput("immune_plot", height = 640)))),
  tabPanel("Clinical endpoints",
    fluidRow(column(12, plotOutput("clin_plot", height = 460), tableOutput("clin_table")))),
  tabPanel("Scenario comparison",
    fluidRow(column(3, numericInput("npop", "Virtual patients per scenario", 120, 40, 400, 20),
                       checkboxGroupInput("scen", "Scenarios", names(scenario_defs), names(scenario_defs)[c(1, 2, 4, 5, 7, 8)]),
                       actionButton("run_pop", "Run virtual trials")),
             column(9, plotOutput("scen_plot", height = 520), tableOutput("scen_table")))),
  tabPanel("Biomarkers",
    fluidRow(column(12, p(class = "small-note", "Quantitative HBsAg, HBeAg and ALT for the current patient, and on-treatment predictors in a virtual HBeAg-positive cohort on Peg-IFN (HBsAg decline by week 12 vs HBeAg loss at week 72)."),
                    plotOutput("bio_plot", height = 380), plotOutput("bio_pred", height = 360)))),
  tabPanel("Validation",
    fluidRow(column(12, h4("Held-out and calibration anchors (chb_validate.R)"),
                    tableOutput("anchors"))))
)

## =====================================================================
server <- function(input, output, session) {

  patient <- reactive({
    eplus <- (input$pheno %||% "eplus") == "eplus"
    data.frame(ID = 1,
               V0   = 10^(input$logV0  %||% if (eplus) 8.7 else 6.8),
               I0   = input$I0   %||% if (eplus) 0.45 else 0.15,
               S0   = 10^(input$logS0 %||% if (eplus) 4.3 else 3.4),
               FZ   = input$FZ   %||% if (eplus) 0.10 else 0.60,
               EA0  = if (eplus) 10^(input$logEA0 %||% 2.6) else 0,
               E0   = input$E0   %||% 0.9,
               X0   = input$X0   %||% 0.85,
               AGE  = input$AGE  %||% if (eplus) 35 else 44,
               FIB0 = input$FIB0 %||% 1.5,
               ALTN = input$ALTN %||% 22)
  })
  observeEvent(input$pheno, {
    if (input$pheno == "eneg") {
      updateSliderInput(session, "logV0", value = 6.8); updateSliderInput(session, "logS0", value = 3.4)
      updateSliderInput(session, "I0", value = 0.15); updateSliderInput(session, "FZ", value = 0.6)
      updateSliderInput(session, "AGE", value = 44)
    } else {
      updateSliderInput(session, "logV0", value = 8.7); updateSliderInput(session, "logS0", value = 4.3)
      updateSliderInput(session, "I0", value = 0.45); updateSliderInput(session, "FZ", value = 0.10)
      updateSliderInput(session, "AGE", value = 35)
    }
  }, ignoreInit = TRUE)

  end_day <- reactive(round((input$years %||% 5)*365.25))
  events <- reactive({
    build_events(input$nuc %||% "ETV", input$nuc_start %||% 0, input$nuc_stop %||% 0,
                 isTRUE(input$peg), input$peg_start %||% 0, input$peg_wk %||% 48,
                 input$kd %||% "None", input$kd_start %||% 156, input$kd_wk %||% 48,
                 end_day(), smooth = TRUE)
  })
  sim <- reactive({
    out <- chb_run(patient(), events(), end = end_day(), delta = 3, par = kd_par(input$kd %||% "None"))
    out$week <- out$time/7; out
  })

  output$setpoint <- renderTable({
    o <- chb_run(patient(), NULL, end = 3650, delta = 3650, par = list(FREEZE = 1))
    b <- o[o$time == 0, ]; e <- o[o$time == 3650, ]
    data.frame(Quantity = c("HBV DNA (log10 IU/mL)", "HBsAg (log10 IU/mL)", "HBeAg (log10 PEIU/mL)",
                            "ALT (IU/L)", "Infected hepatocytes", "Functional effector E(1-X)/(1-XREF)",
                            "Drift over 10 y untreated (log10 HBV DNA)"),
               Value = c(sprintf("%.2f", b$LOGV), sprintf("%.2f", b$LOGS),
                         if (b$EAG > 0) sprintf("%.2f", b$LOGE) else "negative",
                         sprintf("%.0f", b$ALT), sprintf("%.3f", b$I),
                         sprintf("%.3f", b$E*(1 - b$X)/0.15),
                         sprintf("%.1e", e$LOGV - b$LOGV)))
  })
  output$regimen_txt <- renderText({
    ev <- events(); if (is.null(ev)) return("No treatment (natural history).")
    d <- as.data.frame(ev)
    paste(capture.output(print(d[, intersect(c("time", "cmt", "amt", "rate", "ii", "addl"), names(d))], row.names = FALSE)), collapse = "\n")
  })

  output$pk_plot <- renderPlot({
    ev <- build_events(input$nuc %||% "ETV", 0, 0, isTRUE(input$peg), 0, 3,
                       input$kd %||% "None", 0, 3, 21, smooth = FALSE)
    validate(need(!is.null(ev), "Select at least one drug on the Patient profile tab."))
    o <- chb_run(data.frame(ID = 1, V0 = 0, I0 = 0), ev, end = 21, delta = 1/24, par = kd_par(input$kd %||% "None"))
    d <- bind_rows(
      data.frame(time = o$time, value = o$CETVo, what = "Entecavir plasma (ng/mL)"),
      data.frame(time = o$time, value = o$CTFVo, what = "Tenofovir plasma (ng/mL)"),
      data.frame(time = o$time, value = o$CPEGo, what = "Peg-IFN alfa-2a serum (ng/mL)"),
      data.frame(time = o$time, value = 100*o$KDo, what = "Transcript knock-down (%)"),
      data.frame(time = o$time, value = o$NUCLOG, what = "NUC block of reverse transcription (log10)"))
    d <- d %>% group_by(what) %>% filter(max(value) > 0) %>% ungroup()
    ggplot(d, aes(time, value)) + geom_line(colour = COLS[1], linewidth = 0.8) +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL)
  })
  output$pk_table <- renderTable({
    ev <- build_events(input$nuc %||% "ETV", 0, 0, isTRUE(input$peg), 0, 10, "None", 0, 3, 70, smooth = FALSE)
    if (is.null(ev)) return(data.frame(Drug = "none", Metric = "-", Model = "-",
                                       Reference = "No drug selected on the Patient profile tab."))
    o <- chb_run(data.frame(ID = 1, V0 = 0, I0 = 0), ev, end = 70, delta = 1/24)
    rows <- list()
    nuc <- input$nuc %||% "ETV"
    if (nuc == "ETV") { s <- o[o$time >= 13 & o$time <= 14, ]
      rows[[length(rows) + 1]] <- data.frame(Drug = "Entecavir 0.5 mg", Metric = "Cmax,ss / Cmin,ss (ng/mL)",
        Model = sprintf("%.2f / %.2f", max(s$CETVo), min(s$CETVo)), Reference = "4.2 / 0.3 (label; Yan 2006)") }
    if (nuc %in% c("TDF", "TAF")) { s <- o[o$time >= 13 & o$time <= 14, ]
      rows[[length(rows) + 1]] <- data.frame(Drug = nuc, Metric = "TFV Cmax,ss (ng/mL); AUC0-24 (ng.h/mL)",
        Model = sprintf("%.0f; %.0f", max(s$CTFVo), sum(s$CTFVo)*24/nrow(s)),
        Reference = if (nuc == "TDF") "~300; ~2290 (Kearney 2004)" else "~90 % lower than TDF") }
    if (isTRUE(input$peg)) { s <- o[o$time >= 62 & o$time <= 70, ]
      rows[[length(rows) + 1]] <- data.frame(Drug = "Peg-IFN alfa-2a", Metric = "Steady-state trough; peak:trough",
        Model = sprintf("%.1f ng/mL; %.2f", min(s$CPEGo), max(s$CPEGo)/min(s$CPEGo)), Reference = "~16 ng/mL; 1.5-2 (label)") }
    if (length(rows)) bind_rows(rows) else
      data.frame(Drug = "-", Metric = "-", Model = "-", Reference = "No PK reference for this selection.")
  })

  output$viral_plot <- renderPlot({
    o <- sim()
    d <- bind_rows(
      data.frame(week = o$week, value = o$LOGV, what = "HBV DNA (log10 IU/mL)"),
      data.frame(week = o$week, value = o$LOGS, what = "HBsAg (log10 IU/mL)"),
      data.frame(week = o$week, value = o$LOGE, what = "HBeAg (log10 PEIU/mL)"),
      data.frame(week = o$week, value = log10(pmax(o$CCCT, 1e-8)), what = "Intrahepatic cccDNA, I x C (log10 rel.)"))
    ref <- data.frame(what = c("HBV DNA (log10 IU/mL)", "HBsAg (log10 IU/mL)", "HBeAg (log10 PEIU/mL)"),
                      y = c(log10(LLOQ_300C), log10(HBSAG_LOSS), log10(HBEAG_LOSS)),
                      lab = c("LLOQ 300 copies/mL", "HBsAg loss 0.05 IU/mL", "HBeAg loss ~0.3 PEIU/mL"))
    ggplot(d, aes(week, value)) + geom_line(colour = COLS[1], linewidth = 0.9) +
      geom_hline(data = ref, aes(yintercept = y), linetype = 2, colour = "grey40") +
      geom_text(data = ref, aes(x = 0, y = y, label = lab), hjust = 0, vjust = -0.4, size = 3.4, colour = "grey30") +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Week", y = NULL)
  })

  output$immune_plot <- renderPlot({
    o <- sim()
    d <- bind_rows(
      data.frame(week = o$week, value = o$E, what = "Effector T cells E (rel.)"),
      data.frame(week = o$week, value = o$X, what = "Exhaustion X (0-1)"),
      data.frame(week = o$week, value = o$ALT, what = "ALT (IU/L)"),
      data.frame(week = o$week, value = o$I, what = "Infected hepatocytes (fraction)"),
      data.frame(week = o$week, value = o$Z, what = "Integrant HBsAg pool Z (rel.)"),
      data.frame(week = o$week, value = o$TOTo, what = "Hepatocyte mass H + I (fraction)"))
    ggplot(d, aes(week, value)) + geom_line(colour = COLS[2], linewidth = 0.9) +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Week", y = NULL)
  })

  clin <- reactive({
    yrs <- max(10, input$years %||% 5); e2 <- round(yrs*365.25)
    ev2 <- build_events(input$nuc %||% "ETV", input$nuc_start %||% 0, input$nuc_stop %||% 0,
                        isTRUE(input$peg), input$peg_start %||% 0, input$peg_wk %||% 48,
                        input$kd %||% "None", input$kd_start %||% 156, input$kd_wk %||% 48,
                        e2, smooth = TRUE)
    nat <- chb_run(patient(), NULL, end = e2, delta = 30)
    trt <- chb_run(patient(), ev2, end = e2, delta = 30, par = kd_par(input$kd %||% "None"))
    bind_rows(mutate(nat, arm = "Untreated"), mutate(trt, arm = "Selected regimen"))
  })
  output$clin_plot <- renderPlot({
    d <- clin(); d$year <- d$time/365.25
    dd <- bind_rows(data.frame(year = d$year, arm = d$arm, value = d$FIB, what = "METAVIR fibrosis (cirrhosis >= 3.5)"),
                    data.frame(year = d$year, arm = d$arm, value = 100*d$PHCC, what = "Cumulative HCC risk (%)"),
                    data.frame(year = d$year, arm = d$arm, value = d$ALT, what = "ALT (IU/L)"))
    ggplot(dd, aes(year, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~what, scales = "free_y", ncol = 3) + scale_colour_manual(values = COLS[c(2, 1)]) +
      labs(x = "Year", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$clin_table <- renderTable({
    d <- clin(); last <- max(d$time)
    d %>% filter(time == last) %>% transmute(Arm = arm, `Year` = round(time/365.25, 1),
      `HBV DNA (log10)` = round(LOGV, 2), `HBsAg (log10)` = round(LOGS, 2),
      `Fibrosis` = round(FIB, 2), `Cirrhosis` = ifelse(FIB >= 3.5, "yes", "no"),
      `HCC risk (%)` = round(100*PHCC, 1))
  })

  pop <- eventReactive(input$run_pop, {
    n <- input$npop %||% 120; sel <- input$scen
    validate(need(length(sel) > 0, "Select at least one scenario."))
    ep <- chb_screen(chb_vp(n, "eplus", 101)); en <- chb_screen(chb_vp(n, "eneg", 202))
    withProgress(message = "Simulating virtual trials", value = 0, {
      bind_rows(lapply(seq_along(sel), function(k) {
        s <- scenario_defs[[sel[k]]]; vp <- if (s$pop == "eplus") ep else en
        o <- chb_run(vp, s$ev(), end = s$day, delta = 28, add = s$day, par = s$par)
        a <- at_day(o, s$day); incProgress(1/length(sel))
        data.frame(Scenario = sel[k], N = nrow(a),
                   `HBV DNA <300 copies (%)` = pct(a$V < LLOQ_300C),
                   `HBeAg loss (%)` = if (s$pop == "eplus") pct(a$EAG < HBEAG_LOSS) else NA,
                   `HBsAg loss (%)` = pct(a$S < HBSAG_LOSS),
                   `ALT <40 IU/L (%)` = pct(a$ALT < 40), check.names = FALSE)
      }))
    })
  })
  output$scen_plot <- renderPlot({
    validate(need(input$run_pop > 0, "Press 'Run virtual trials'."))
    d <- pop(); long <- bind_rows(lapply(names(d)[3:6], function(k) data.frame(Scenario = d$Scenario, Endpoint = k, value = d[[k]])))
    ggplot(filter(long, !is.na(value)), aes(Scenario, value, fill = Endpoint)) +
      geom_col(position = position_dodge(0.8), width = 0.75) + coord_flip() +
      scale_fill_manual(values = COLS) + labs(x = NULL, y = "% of virtual patients", fill = NULL) +
      theme(legend.position = "bottom")
  })
  output$scen_table <- renderTable({ validate(need(input$run_pop > 0, "")); pop() })

  output$bio_plot <- renderPlot({
    o <- sim()
    d <- bind_rows(data.frame(week = o$week, value = o$LOGS - o$LOGS[1], what = "HBsAg change (log10)"),
                   data.frame(week = o$week, value = if (o$EAG[1] > 0) o$LOGE - o$LOGE[1] else NA, what = "HBeAg change (log10)"),
                   data.frame(week = o$week, value = o$LOGV - o$LOGV[1], what = "HBV DNA change (log10)"))
    ggplot(filter(d, !is.na(value)), aes(week, value, colour = what)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = COLS) + labs(x = "Week", y = "Change from baseline (log10)", colour = NULL) +
      theme(legend.position = "bottom")
  })
  bio_cohort <- reactive({
    ep <- chb_screen(chb_vp(150, "eplus", 404))
    o <- chb_run(ep, chb_dose("PEG", 0, 336), end = 504, delta = 84)
    b <- at_day(o, 0); w12 <- at_day(o, 84); w72 <- at_day(o, 504)
    data.frame(dS12 = w12$LOGS - b$LOGS, resp = ifelse(w72$EAG < HBEAG_LOSS, "HBeAg loss at wk72", "No HBeAg loss"))
  })
  output$bio_pred <- renderPlot({
    d <- bio_cohort()
    ggplot(d, aes(resp, dS12, fill = resp)) + geom_boxplot(alpha = 0.6, outlier.shape = NA) +
      geom_jitter(width = 0.15, size = 1, alpha = 0.6) + scale_fill_manual(values = COLS[c(3, 2)]) +
      labs(x = NULL, y = "HBsAg change at week 12 (log10)", title = "Peg-IFN, HBeAg-positive virtual cohort") +
      theme(legend.position = "none")
  })

  output$anchors <- renderTable({
    validate(need(file.exists(anchors_file), "Run chb_validate.R to create chb_validation_anchors.csv."))
    read.csv(anchors_file, check.names = FALSE)
  })
}

shinyApp(ui, server)
