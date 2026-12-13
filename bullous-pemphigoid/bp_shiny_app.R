## =============================================================================
## Bullous Pemphigoid QSP v2 — Shiny dashboard
## Sources bp_mrgsolve_model.R (single source of truth) and bp_trials.R.
## Run from the repository root or from bullous-pemphigoid/:
##   shiny::runApp("bullous-pemphigoid/bp_shiny_app.R")
## =============================================================================
library(shiny)
library(ggplot2)
app_dir <- if (file.exists("bp_mrgsolve_model.R")) "." else "bullous-pemphigoid"
local({ owd <- setwd(app_dir); on.exit(setwd(owd)); source("bp_trials.R", local = FALSE) })
calib_file <- file.path(app_dir, "bp_calibration.csv")

regimens <- c("Untreated", "Oral prednisone (Joly taper)", "Clobetasol 40 g/d (Joly standard)",
              "Clobetasol mild 10-30 g/d (4 months)", "Doxycycline 200 mg/d",
              "Dupilumab + OCS taper", "Omalizumab + OCS taper", "Rituximab 1 g x2 + OCS")

build_ev <- function(reg, wt, mgkg, topg, horizon) {
  switch(reg,
    "Untreated" = NULL,
    "Oral prednisone (Joly taper)" = daily_ev("PRED_GUT", pred_schedule(mgkg, wt, stop = min(365, horizon), horizon = horizon)),
    "Clobetasol 40 g/d (Joly standard)" = daily_ev("TOP_SK", top_schedule(topg, stop = min(365, horizon), horizon = horizon)),
    "Clobetasol mild 10-30 g/d (4 months)" = daily_ev("TOP_SK", top_schedule(topg, mild = TRUE, horizon = max(120, horizon))),
    "Doxycycline 200 mg/d" = dox_ev(horizon),
    "Dupilumab + OCS taper" = combine_ev(dup_ev(2 * ceiling(horizon / 28)), daily_ev("PRED_GUT", pred_linear(mgkg, wt))),
    "Omalizumab + OCS taper" = combine_ev(oma_ev(300, 28, ceiling(horizon / 28)), daily_ev("PRED_GUT", pred_linear(mgkg, wt))),
    "Rituximab 1 g x2 + OCS" = combine_ev(rtx_ev(), daily_ev("PRED_GUT", pred_linear(mgkg, wt, full = 28, end = 90))))
}

ui <- fluidPage(
  titlePanel("Bullous pemphigoid QSP model v2 · 수포성 유천포창"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("A0", "Autoimmune drive (1 = typical)", 0.3, 2.5, 1, 0.05),
      sliderInput("G0", "Anti-BP180 IgG per unit drive (U/mL)", 20, 400, 110, 10),
      sliderInput("WE", "IgE-mast-cell path weight", 0.05, 2, 0.5, 0.05),
      sliderInput("KAM", "Tolerance-recovery multiplier", 0.3, 3, 1, 0.1),
      sliderInput("GCS", "Glucocorticoid sensitivity", 0.3, 3, 1, 0.1),
      numericInput("AGE", "Age (years)", 78, 50, 100), numericInput("WT", "Weight (kg)", 65, 35, 120),
      h4("Treatment"),
      selectInput("reg", "Regimen", regimens, "Oral prednisone (Joly taper)"),
      sliderInput("mgkg", "Prednisone start (mg/kg/d)", 0.1, 1, 0.5, 0.05),
      sliderInput("topg", "Clobetasol start (g/d)", 10, 40, 40, 5),
      sliderInput("horizon", "Horizon (days)", 90, 730, 365, 5)),
    mainPanel(width = 9, tabsetPanel(id = "tabs",
      tabPanel("Patient profile", tableOutput("profile"), plotOutput("p_drive", height = 300)),
      tabPanel("Pharmacokinetics", plotOutput("p_pk", height = 520)),
      tabPanel("Immune PD", plotOutput("p_immune", height = 520)),
      tabPanel("Clinical endpoints", plotOutput("p_clin", height = 520), tableOutput("t_clin")),
      tabPanel("Scenario comparison", checkboxGroupInput("cmp", NULL, regimens, regimens[c(1, 2, 3, 5, 6)], inline = TRUE),
               plotOutput("p_cmp", height = 450), tableOutput("t_cmp")),
      tabPanel("Biomarkers", plotOutput("p_bio", height = 420), textOutput("bio_note")),
      tabPanel("Safety & survival", plotOutput("p_safe", height = 420)),
      tabPanel("Virtual trials", p("Runs a small virtual trial (n = 60 per arm) on the current fitted parameters."),
               selectInput("trial", "Trial", c("BLISTER (doxycycline vs prednisolone)", "Joly 2002 extensive",
                                               "LIBERTY-BP (dupilumab vs placebo)", "Bernard 2009 (relapse after stopping)")),
               actionButton("run_trial", "Run"), tableOutput("t_trial")),
      tabPanel("Calibration", tableOutput("t_calib"))
    )))
)

server <- function(input, output, session) {
  pars <- reactive(list(A0 = input$A0, G0 = input$G0, WE = input$WE, KAM = input$KAM, GCS = input$GCS,
                        AGE = input$AGE, WT = input$WT))
  sim1 <- function(reg) {
    e <- build_ev(reg, input$WT, input$mgkg, input$topg, input$horizon)
    do.call(run_bp, c(list(events = e, end = input$horizon), pars()))
  }
  out <- reactive(sim1(input$reg))
  lng <- function(d, vars, lab = vars) {
    data.frame(time = rep(d$time, length(vars)), value = unlist(d[vars]),
               var = factor(rep(lab, each = nrow(d)), levels = lab))
  }
  facet_plot <- function(d, vars, lab = vars) ggplot(lng(d, vars, lab), aes(time, value)) +
    geom_line(colour = "#3F51B5", linewidth = 0.8) + facet_wrap(~var, scales = "free_y") +
    labs(x = "Day", y = NULL) + theme_bw(12)

  output$profile <- renderTable({
    d <- out()[1, ]
    data.frame(Quantity = c("New blisters/day", "Blisters present", "BPDAI activity (skin)", "Itch NRS",
                            "Anti-BP180 IgG (U/mL)", "Blood eosinophils (x10^9/L)", "Extent (Joly)"),
               Value = c(round(d$NB, 1), round(d$BLISTERS, 0), round(d$BPDAI, 1), round(d$ITCH, 1),
                         round(d$IGG, 0), round(d$EOS, 2), ifelse(d$NB > 10, "extensive (>10/day)", "moderate")))
  })
  output$p_drive <- renderPlot(facet_plot(out(), c("ASET", "AUTO"), c("Set-point", "Autoreactive drive")))
  output$p_pk <- renderPlot(facet_plot(out(), c("Cpred_ngmL", "TOP_SK", "Cdox_mgL", "Cdup_mgL", "Coma_mgL", "Crtx_mgL"),
    c("Prednisolone (ng/mL)", "Clobetasol on skin (g)", "Doxycycline (mg/L)", "Dupilumab (mg/L)",
      "Omalizumab (mg/L)", "Rituximab (mg/L)")))
  output$p_immune <- renderPlot(facet_plot(out(), c("TH2", "BCELL", "PB", "LLPC", "IGE", "FCER"),
    c("Th2 output", "CD20+ B cells", "Plasmablasts", "Long-lived PC", "Anti-BP180 IgE", "IgE on mast cells")))
  output$p_clin <- renderPlot(facet_plot(out(), c("NB", "BPDAI", "LES", "URT", "ITCH", "INF"),
    c("New blisters/day", "BPDAI activity", "Erosion/blister score", "Urticaria score", "Itch NRS", "Lesional inflammation")))
  output$t_clin <- renderTable({
    d <- out(); h <- input$horizon
    ctrl <- d$time[d$NB < CONTROL_NB]; cr <- d$time[CR(d)]
    data.frame(Endpoint = c("Day of disease control (<1 new blister/day)", "Day of complete remission",
                            "Relapse after control (>= 3 lesions/month)", "Cumulative prednisolone-eq (mg)"),
               Value = c(ifelse(length(ctrl), min(ctrl), NA), ifelse(length(cr), min(cr), NA),
                         ifelse(length(ctrl) && any(d$NB[d$time > min(ctrl)] >= RELAPSE_NB), "yes", "no"),
                         round(d$CUMGC[d$time == h])))
  })
  cmp <- reactive({
    shiny::req(input$cmp)
    do.call(rbind, lapply(input$cmp, function(r) { d <- sim1(r); d$regimen <- r; d }))
  })
  output$p_cmp <- renderPlot({
    d <- cmp()
    ggplot(d, aes(time, BPDAI, colour = regimen)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "BPDAI activity", colour = NULL) + theme_bw(12) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$t_cmp <- renderTable({
    d <- cmp(); h <- input$horizon
    do.call(rbind, lapply(split(d, d$regimen), function(x) data.frame(
      Regimen = x$regimen[1], `NB day 21` = round(x$NB[x$time == 21], 2), `Blisters wk 6` = round(x$BLISTERS[x$time == 42], 1),
      `BPDAI end` = round(x$BPDAI[x$time == h], 1), `Survival end` = round(x$SURV[x$time == h], 3),
      `P(grade 3-5 AE)` = round(x$PSAE[x$time == h], 3), check.names = FALSE)))
  })
  output$p_bio <- renderPlot(facet_plot(out(), c("IGG", "EOS", "FREE_IGE", "BCELL"),
    c("Anti-BP180 IgG ELISA (U/mL)", "Blood eosinophils", "Free IgE fraction", "CD20+ B cells")))
  output$bio_note <- renderText(sprintf("Anti-BP180 IgG at the end: %.0f U/mL (Bernard 2009: high-titre ELISA when therapy stops predicts relapse).",
                                        tail(out()$IGG, 1)))
  output$p_safe <- renderPlot(facet_plot(out(), c("SURV", "PSAE", "PDOSE", "CUMGC"),
    c("Survival", "P(related grade 3-5 AE)", "Systemic prednisolone-eq (mg/kg/d)", "Cumulative prednisolone-eq (mg)")))
  trial_res <- eventReactive(input$run_trial, {
    withProgress(message = "Simulating", {
      r <- switch(input$trial,
        "BLISTER (doxycycline vs prednisolone)" = trial_blister(60, 11),
        "Joly 2002 extensive" = trial_joly2002(60, 12)[2:7],
        "LIBERTY-BP (dupilumab vs placebo)" = trial_liberty(60, 13),
        "Bernard 2009 (relapse after stopping)" = trial_bernard(60, 14)[c("frac_remit", "relapse", "t_rel_mo", "elisa_pos", "rel_hi", "rel_lo")])
      data.frame(Endpoint = names(r), Value = round(sapply(r, function(v) as.numeric(v)[1]), 3))
    })
  })
  output$t_trial <- renderTable(trial_res())
  output$t_calib <- renderTable(if (file.exists(calib_file)) read.csv(calib_file) else data.frame(note = "run bp_validation.R"))
}

shinyApp(ui, server)
