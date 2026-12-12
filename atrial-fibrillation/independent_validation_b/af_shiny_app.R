## =============================================================================
## Atrial Fibrillation (AF) — Shiny dashboard, v2
## 심방세동 인터랙티브 QSP 대시보드
##
## Sources af_mrgsolve_model.R (single source of truth; v1 embedded a second,
## different copy of the model and needed shinydashboard, plotly and
## shinycssloaders).
## Run:  shiny::runApp("af_shiny_app.R")   or
##       Rscript -e 'shiny::runApp("af_shiny_app.R", port = 8080)'
## Tabs: Patient profile · PK · Rhythm & rate PD · Clinical endpoints ·
##       Scenario comparison · Biomarkers · Virtual trial · Calibration · About
## =============================================================================

library(shiny)
library(ggplot2)
library(dplyr)

.af_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("af_run")) {
  mf <- file.path(.af_dir, "af_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "af_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_af <- theme_bw(base_size = 12) + theme(legend.position = "bottom")

## CHA2DS2-VASc -> untreated stroke/TE rate (%/yr), Lip 2010 (Euro Heart Survey)
CHA_RATE <- c(0, 1.3, 2.2, 3.2, 4.0, 6.7, 9.8, 9.6, 6.7, 15.2)
## HAS-BLED -> relative major-bleeding rate (Pisters 2010), normalised to score 2
HASBLED_REL <- c(1.13, 1.02, 1.88, 3.74, 8.70, 12.5) / 1.88

rate_choices <- c("None" = "none", "Metoprolol succinate 100 mg QD" = "metoprolol",
                  "Metoprolol succinate 200 mg QD" = "metoprolol200",
                  "Diltiazem CD 240 mg QD" = "diltiazem", "Digoxin 0.25 mg QD" = "digoxin",
                  "Digoxin + metoprolol" = "dig_met", "Digoxin + diltiazem" = "dig_dil")
rhythm_choices <- c("None" = "none", "Amiodarone (400 mg BID x2 wk, 400 QD x2 wk, 200 QD)" = "amiodarone",
                    "Flecainide 100 mg BID" = "flecainide")
ac_choices <- c("None" = "none", "Apixaban 5 mg BID" = "apixaban", "Apixaban 2.5 mg BID" = "apixaban2.5",
                "Warfarin (dose for INR 2.5)" = "warfarin", "Aspirin 81 mg QD" = "aspirin")
proc_choices <- c("None" = "none", "DC cardioversion" = "cv", "PV isolation (ablation)" = "abl")

ui <- navbarPage(
  title = "Atrial fibrillation QSP (v2)",
  id = "tabs",
  header = tags$div(style = "padding:0 15px;", tags$small(
    "Model v2 (validated 2026-12-12). Every output is simulated by af_mrgsolve_model.R; ",
    "fitted and held-out trial checks are listed in the Calibration tab.")),

  tabPanel("1 Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        h4("Patient"),
        selectInput("pheno", "AF type (attractor at baseline)",
                    c("Persistent" = "persistent", "Paroxysmal" = "paroxysmal", "Recent onset (<48 h)" = "recent")),
        sliderInput("fib", "Atrial fibrosis (% LGE)", 2, 40, 20.5, 0.5),
        sliderInput("lavi", "LA volume index in SR (mL/m2)", 24, 60, 38, 1),
        numericInput("t0", "Trigger bursts per day (T0)", 0.043, 0.001, 20, 0.01),
        sliderInput("cha", "CHA2DS2-VASc score", 0, 9, 3, 1),
        sliderInput("hasbled", "HAS-BLED score", 0, 5, 2, 1),
        sliderInput("lvef", "LVEF without AF (%)", 20, 70, 55, 1),
        sliderInput("defaf", "LVEF loss from AF irregularity (points)", 0, 30, 4, 1),
        sliderInput("vr0", "Untreated 24-h mean ventricular rate (bpm)", 60, 150, 93, 1),
        actionButton("pheno_defaults", "Reset to phenotype defaults")),
      mainPanel(width = 9,
        h4("Untreated baseline (fixed point)"),
        tableOutput("profile_tbl"),
        plotOutput("profile_plot", height = 330),
        tags$p(tags$small("Initiation and termination rates as functions of the AF index Q = (LAVI/28)^(1/3)/(ERP x CV). ",
          "The dotted lines mark this patient's Q in sinus rhythm (ER = 0) and after full electrical remodelling (ER = 1).")))
    )),

  tabPanel("2 PK",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("rate", "Rate control", rate_choices, "metoprolol"),
        selectInput("rhythm", "Rhythm control", rhythm_choices, "amiodarone"),
        selectInput("ac", "Antithrombotic", ac_choices, "apixaban"),
        selectInput("proc", "Procedure", proc_choices, "cv"),
        numericInput("proc_day", "Procedure day", 28, 0, 3000, 1),
        numericInput("days", "Simulated days", 365, 30, 3650, 5)),
      mainPanel(width = 9, plotOutput("pk_plot", height = 560),
                tags$small("Regimen inputs on this tab drive tabs 2-4 and 6."))
    )),

  tabPanel("3 Rhythm & rate PD",
    plotOutput("pd_plot", height = 600)),

  tabPanel("4 Clinical endpoints",
    fluidRow(column(12, tableOutput("endpoint_tbl"))),
    plotOutput("endpoint_plot", height = 460)),

  tabPanel("5 Scenario comparison",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("sc_var", "Variable", c("AF burden (PAF)" = "PAF", "Freedom from recurrence (SURV)" = "SURV",
          "Ventricular rate in AF" = "VR_AF", "Mean heart rate" = "HR", "LVEF" = "LVEF",
          "NT-proBNP" = "NTPRO", "Stroke/SE (cumulative)" = "P_STROKE", "Major bleeding (cumulative)" = "P_MB")),
        numericInput("sc_days", "Days", 365, 60, 1825, 5)),
      mainPanel(width = 9, plotOutput("sc_plot", height = 430), tableOutput("sc_tbl"))
    )),

  tabPanel("6 Biomarkers",
    plotOutput("bm_plot", height = 600)),

  tabPanel("7 Virtual trial",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("trial", "Trial emulation",
          c("SAFE-T: amiodarone vs placebo after cardioversion" = "safet",
            "EARLY-AF: cryoablation vs AAD (paroxysmal)" = "earlyaf",
            "ARISTOTLE: apixaban vs warfarin" = "aristotle",
            "Flec-SL: flecainide vs none after cardioversion" = "flecsl")),
        sliderInput("n_tr", "Virtual patients per arm", 20, 300, 60, 10),
        actionButton("run_trial", "Run trial")),
      mainPanel(width = 9, plotOutput("trial_plot", height = 380), tableOutput("trial_tbl"))
    )),

  tabPanel("8 Calibration",
    tags$p("Fitted (one parameter per target), held-out and structural checks produced by af_validate(); ",
           "see af_validation_report.md."),
    tableOutput("calib_tbl")),

  tabPanel("9 About",
    tags$div(style = "max-width:900px",
      h4("Model"),
      tags$p("39 ODE states in days: metoprolol, diltiazem, digoxin, amiodarone (deep-tissue effect site), flecainide, apixaban, ",
             "warfarin with the Hamberg 2007 INR transit model, aspirin with platelet COX-1 turnover; mean-field AF probability, ",
             "electrical remodelling, recurrence hazard, fibrosis, LA volume, PV conduction after ablation, LVEF, and cumulative ",
             "hazards of ischaemic stroke/SE, ICH, major bleeding and death."),
      tags$p("Rhythm: wavelength = ERP x CV, AF index Q = atrial size / wavelength; sustained AF starts at trigger rate x P(sustain|Q) ",
             "and stops at KOFF/(1+exp((Q-QO)/SO)). Because AF shortens ERP (\"AF begets AF\"), paroxysmal and persistent attractors coexist."),
      h4("Limits"),
      tags$ul(
        tags$li("AF burden is a mean-field probability per patient; individual episodes are not simulated."),
        tags$li("Mortality is background + case fatality of strokes and bleeds; AFFIRM/EAST-AFNET 4 composite outcomes are not modelled."),
        tags$li("Sotalol, dronedarone, propafenone, dabigatran, rivaroxaban and edoxaban are not modelled."),
        tags$li("Educational/research use only; not for clinical decisions.")))
  )
)

server <- function(input, output, session) {

  observeEvent(input$pheno_defaults, {
    ph <- AF_PHENO[[input$pheno]]
    updateSliderInput(session, "fib", value = round(ph$FIB_ref))
    updateSliderInput(session, "lavi", value = round(ph$LAVI_ref))
    updateNumericInput(session, "t0", value = signif(ph$T0_ref, 3))
  })
  observeEvent(input$pheno, {
    ph <- AF_PHENO[[input$pheno]]
    updateSliderInput(session, "fib", value = round(ph$FIB_ref))
    updateSliderInput(session, "lavi", value = round(ph$LAVI_ref))
    updateNumericInput(session, "t0", value = signif(ph$T0_ref, 3))
  }, ignoreInit = TRUE)

  pars <- reactive({
    p0 <- as.list(param(af_mod))
    list(T0 = max(input$t0, 1e-4), FIB = input$fib, LAVI_B = input$lavi,
         R_IS = CHA_RATE[input$cha + 1] * p0$R_IS / 3.2,
         R_MB = p0$R_MB * HASBLED_REL[input$hasbled + 1],
         LVEF_INT = input$lvef, DEF_AF = input$defaf, VR0 = input$vr0)
  })

  ini <- reactive(af_init(input$pheno, pars()))

  output$profile_tbl <- renderTable({
    i <- ini()$init; p <- pars()
    m <- param(af_mod, ini()$par)
    o <- af_run(input$pheno, list(), 1, p, ini = ini())
    data.frame(
      Quantity = c("AF burden PAF (%)", "Electrical remodelling ER", "LA volume index (mL/m2)", "LVEF (%)",
                   "AF index Q", "Ventricular rate in AF (bpm)", "NT-proBNP (pg/mL)",
                   "Untreated stroke/SE at 100 % AF (%/yr)", "Untreated major bleeding (%/yr)"),
      Value = c(round(100 * i$PAF, 2), round(i$ER, 3), round(i$LAVI, 1), round(i$LVEF, 1),
                round(o$QIDX[1], 3), round(o$VR_AF[1], 1), round(o$NTPRO[1], 0),
                round(p$R_IS, 2), round(p$R_MB, 2)))
  })

  output$profile_plot <- renderPlot({
    m <- as.list(param(af_mod))
    q <- seq(0.9, 2.6, by = 0.01)
    t0 <- max(input$t0, 1e-4)
    d <- rbind(data.frame(Q = q, rate = t0 / (1 + exp(-(q - m$QS) / m$S_SUS)), what = "Initiation (per day in SR)"),
               data.frame(Q = q, rate = m$KOFF / (1 + exp((q - m$QO) / m$SO)), what = "Termination (per day in AF)"))
    lav <- input$lavi
    cv <- 1 - m$C_FIB * input$fib / 100
    q_sr <- (lav / 28)^(1 / 3) / cv
    q_af <- ((lav + m$DLA) / 28)^(1 / 3) / ((1 - m$A_ER) * cv)
    ggplot(d, aes(Q, rate, colour = what)) + geom_line(linewidth = 1.1) +
      geom_vline(xintercept = c(q_sr, q_af), linetype = 3) +
      scale_y_log10() + labs(x = "AF index Q", y = "Rate (1/day, log)", colour = NULL) + theme_af
  })

  reg <- reactive({
    r <- c(af_std(input$rate), af_std(input$rhythm))
    if (input$ac %in% c("apixaban", "apixaban2.5", "aspirin")) r <- c(r, af_std(input$ac))
    if (input$ac == "warfarin") r <- c(r, list(af_dose("warfarin", af_warf_dose(pars()), 1, 0, input$days)))
    r
  })

  sim <- reactive({
    shiny::req(input$days >= 30)
    proc <- if (input$proc == "none") NULL else data.frame(time = min(input$proc_day, input$days - 1), kind = input$proc)
    af_run(input$pheno, reg(), input$days, pars(), proc = proc, delta = if (input$days > 730) 2 else 1, ini = ini())
  })

  output$pk_plot <- renderPlot({
    o <- sim()
    long <- rbind(
      data.frame(time = o$time, value = o$C_MET, drug = "Metoprolol (ng/mL)"),
      data.frame(time = o$time, value = o$C_DIL, drug = "Diltiazem (ng/mL)"),
      data.frame(time = o$time, value = o$C_DIG, drug = "Digoxin (ng/mL)"),
      data.frame(time = o$time, value = o$C_AMI, drug = "Amiodarone plasma (mg/L)"),
      data.frame(time = o$time, value = o$C_AMIT, drug = "Amiodarone tissue (mg/L equiv.)"),
      data.frame(time = o$time, value = o$C_FLE, drug = "Flecainide (mg/L)"),
      data.frame(time = o$time, value = o$C_API, drug = "Apixaban (ng/mL)"),
      data.frame(time = o$time, value = o$INR_T, drug = "INR"))
    long <- long %>% group_by(drug) %>% filter(max(value) > ifelse(drug[1] == "INR", 1.05, 0)) %>% ungroup()
    shiny::validate(shiny::need(nrow(long) > 0, "No drug selected."))
    ggplot(long, aes(time, value)) + geom_line(colour = "#1F6FB2") +
      facet_wrap(~drug, scales = "free_y", ncol = 2) +
      labs(x = "Day (daily trough-time samples)", y = NULL) + theme_af
  })

  output$pd_plot <- renderPlot({
    o <- sim()
    long <- rbind(
      data.frame(time = o$time, value = 100 * o$PAF, what = "AF burden PAF (%)"),
      data.frame(time = o$time, value = 100 * o$SURV, what = "Freedom from recurrence since last reset (%)"),
      data.frame(time = o$time, value = o$ER, what = "Electrical remodelling ER"),
      data.frame(time = o$time, value = o$QIDX, what = "AF index Q"),
      data.frame(time = o$time, value = o$VR_AF, what = "Ventricular rate in AF (bpm)"),
      data.frame(time = o$time, value = o$HR, what = "Mean heart rate (bpm)"))
    ggplot(long, aes(time, value)) + geom_line(colour = "#5E35B1", linewidth = 0.9) +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL) + theme_af
  })

  output$endpoint_tbl <- renderTable({
    o <- sim(); e <- o[nrow(o), ]; yrs <- e$time / 365
    data.frame(
      Endpoint = c("Ischaemic stroke/SE (cumulative %)", "Intracranial haemorrhage (%)", "Major bleeding (%)",
                   "Death (%)", "AF burden over the period (%)", "Freedom from recurrence (%)", "LVEF at end (%)"),
      Value = c(round(100 * e$P_STROKE, 2), round(100 * e$P_ICH, 2), round(100 * e$P_MB, 2), round(100 * e$P_DTH, 2),
                round(100 * e$AFD / e$time, 1), round(100 * e$SURV, 1), round(e$LVEF, 1)),
      `Per year` = c(round(100 * e$P_STROKE / yrs, 2), round(100 * e$P_ICH / yrs, 2), round(100 * e$P_MB / yrs, 2),
                     round(100 * e$P_DTH / yrs, 2), NA, NA, NA), check.names = FALSE)
  })

  output$endpoint_plot <- renderPlot({
    o <- sim()
    long <- rbind(
      data.frame(time = o$time, value = 100 * o$P_STROKE, what = "Ischaemic stroke/SE"),
      data.frame(time = o$time, value = 100 * o$P_ICH, what = "ICH"),
      data.frame(time = o$time, value = 100 * o$P_MB, what = "Major bleeding"),
      data.frame(time = o$time, value = 100 * o$P_DTH, what = "Death"))
    ggplot(long, aes(time, value, colour = what)) + geom_line(linewidth = 1.1) +
      labs(x = "Day", y = "Cumulative incidence (%)", colour = NULL) + theme_af
  })

  scen <- reactive(af_scenarios(days = input$sc_days, delta = 1))

  output$sc_plot <- renderPlot({
    sc <- scen()
    sc$y <- sc[[input$sc_var]]
    ggplot(sc, aes(time, y, colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = input$sc_var, colour = NULL) + theme_af +
      guides(colour = guide_legend(ncol = 2))
  })
  output$sc_tbl <- renderTable(af_scenario_summary(scen()))

  output$bm_plot <- renderPlot({
    o <- sim()
    long <- rbind(
      data.frame(time = o$time, value = o$NTPRO, what = "NT-proBNP (pg/mL)"),
      data.frame(time = o$time, value = o$LAVI, what = "LA volume index (mL/m2)"),
      data.frame(time = o$time, value = o$FIB, what = "Atrial fibrosis (% LGE)"),
      data.frame(time = o$time, value = o$LVEF, what = "LVEF (%)"),
      data.frame(time = o$time, value = o$QTC, what = "QTc (ms)"),
      data.frame(time = o$time, value = o$QRS, what = "QRS (ms)"),
      data.frame(time = o$time, value = o$INR_T, what = "INR"),
      data.frame(time = o$time, value = 100 * o$PVC, what = "PV conduction (%)"))
    ggplot(long, aes(time, value)) + geom_line(colour = "#2E7D32", linewidth = 0.9) +
      facet_wrap(~what, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL) + theme_af
  })

  trial_res <- eventReactive(input$run_trial, {
    n <- input$n_tr
    switch(input$trial,
      safet = {
        a <- af_t_safet(n, "placebo", horizon = 365); b <- af_t_safet(n, "amiodarone", horizon = 365)
        s <- rbind(af_shift(a$tr, 28) %>% mutate(arm = "Placebo"), af_shift(b$tr, 28) %>% mutate(arm = "Amiodarone"))
        list(curve = s %>% group_by(arm, time) %>% summarise(y = 100 * mean(SURV), .groups = "drop"),
             ylab = "Free of AF recurrence after cardioversion (%)",
             tbl = data.frame(Arm = c("Placebo", "Amiodarone"),
                              `Spontaneous conversion by day 28 (%)` = round(100 * c(a$conv28, b$conv28), 1),
                              `Free at 1 year (%)` = round(100 * c(af_mean_at(af_shift(a$tr, 28), "SURV", 365),
                                                                   af_mean_at(af_shift(b$tr, 28), "SURV", 365)), 1),
                              check.names = FALSE))
      },
      earlyaf = {
        pop <- af_make_pop(n, "paroxysmal", seed = 15)
        a <- af_trial(pop, "paroxysmal", af_std("flecainide"), 365, obs = seq(0, 365, 5))
        b <- af_trial(pop, "paroxysmal", list(), 365, proc = data.frame(time = 0, kind = "abl"), obs = seq(0, 365, 5))
        s <- rbind(a %>% mutate(arm = "AAD (flecainide)"), b %>% mutate(arm = "Cryoablation"))
        list(curve = s %>% group_by(arm, time) %>% summarise(y = 100 * mean(SURV), .groups = "drop"),
             ylab = "Free of AF since day 0 (%)",
             tbl = data.frame(Arm = c("AAD", "Ablation"),
                              `Recurrence day 91-365 (%)` = round(100 * c(1 - af_ratio(a, 90, 365), 1 - af_ratio(b, 90, 365)), 1),
                              Observed = c(67.8, 42.9), check.names = FALSE))
      },
      aristotle = {
        r <- af_t_aristotle(n)
        d <- data.frame(Outcome = rep(c("Ischaemic stroke/SE", "ICH", "Major bleeding", "Death"), 2),
                        arm = rep(c("Apixaban", "Warfarin"), each = 4),
                        y = c(r$is_apix, r$ich_apix, r$mb_apix, r$dth_apix, r$is_warf, r$ich_warf, r$mb_warf, r$dth_warf),
                        obs = c(1.03, 0.33, 2.13, 3.52, 1.13, 0.80, 3.09, 3.94))
        list(bar = d, ylab = "%/year",
             tbl = data.frame(d[, c("Outcome", "arm")], Model = round(d$y, 2), Observed = d$obs,
                              `Warfarin TTR (%)` = round(r$ttr, 1), check.names = FALSE))
      },
      flecsl = {
        f <- af_t_flecsl(n, "flecainide"); z <- af_t_flecsl(n, "none")
        list(bar = data.frame(Outcome = "Free at 4 weeks", arm = c("Flecainide", "None"), y = 100 * c(f, z), obs = c(70.2, 52.5)),
             ylab = "%", tbl = data.frame(Arm = c("Flecainide", "None"), Model = round(100 * c(f, z), 1), Observed = c(70.2, 52.5)))
      })
  })

  output$trial_plot <- renderPlot({
    r <- trial_res()
    if (!is.null(r$curve)) {
      ggplot(r$curve, aes(time, y, colour = arm)) + geom_line(linewidth = 1.1) +
        labs(x = "Day", y = r$ylab, colour = NULL) + theme_af
    } else {
      ggplot(r$bar, aes(Outcome, y, fill = arm)) + geom_col(position = "dodge") +
        geom_point(aes(y = obs), position = position_dodge(0.9), shape = 4, size = 3) +
        labs(x = NULL, y = r$ylab, fill = NULL, caption = "x = observed") + theme_af
    }
  })
  output$trial_tbl <- renderTable(trial_res()$tbl)

  output$calib_tbl <- renderTable({
    f <- file.path(.af_dir, "af_calibration.csv")
    if (!file.exists(f)) f <- "af_calibration.csv"
    shiny::validate(shiny::need(file.exists(f), "Run Rscript af_mrgsolve_model.R to create af_calibration.csv"))
    read.csv(f)
  })
}

shinyApp(ui, server)
