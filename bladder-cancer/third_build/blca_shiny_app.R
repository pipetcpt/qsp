## =============================================================================
##  blca_shiny_app.R — Bladder cancer (urothelial carcinoma) QSP dashboard, v2.0
##
##  Front-end for blca_mrgsolve_model.R (sourced, not copied). Needs shiny,
##  ggplot2, mrgsolve and survival. Run from the repository root or from
##  bladder-cancer/:
##    shiny::runApp("bladder-cancer/third_build/blca_shiny_app.R")
##
##  Tabs: 1 Patient profile · 2 Pharmacokinetics · 3 Tumour & immunity PD ·
##        4 Clinical endpoints (virtual trial) · 5 Scenario comparison ·
##        6 Biomarkers & toxicity · 7 NMIBC / BCG · 8 About & validation
##  Single-patient panels update reactively; the virtual trials (tabs 4 and 5)
##  run only when their button is pressed because each arm takes seconds.
##  Tests: blca_shiny_test.R (shiny::testServer over every output).
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(survival)
})

## Locate the directory that holds the model, whether the app is launched from
## the repository root, from bladder-cancer/, or sourced from elsewhere.
blca_app_dir <- local({
  of <- unlist(lapply(sys.frames(), function(f) if (!is.null(f$ofile)) f$ofile))
  cand <- c(Sys.getenv("BLCA_APP_DIR", ""), getwd(), file.path(getwd(), "bladder-cancer", "third_build"),
            if (length(of)) dirname(normalizePath(of[length(of)], mustWork = FALSE)))
  cand <- cand[nzchar(cand) & file.exists(file.path(cand, "blca_mrgsolve_model.R"))]
  if (!length(cand)) stop("blca_mrgsolve_model.R not found next to blca_shiny_app.R")
  normalizePath(cand[1])
})
if (!exists("blca_run") || !exists("blca_trial") || !exists("blca"))
  source(file.path(blca_app_dir, "blca_mrgsolve_model.R"), local = FALSE)

theme_set(theme_bw(base_size = 13))
reg_choices <- setNames(names(blca_regimens), blca_regimen_labels[names(blca_regimens)])
reg_label <- function(k) unname(ifelse(is.na(blca_regimen_labels[k]), k, blca_regimen_labels[k]))
setting_choices <- c("1L, cisplatin-eligible" = "1L", "1L, cisplatin-ineligible" = "1L_inel",
                     "2L, after platinum" = "2L", "3L, after platinum and PD-(L)1" = "3L")
frail_mult <- function(setting) {
  m <- tryCatch(blca_pop_pars$frail_mult[[setting]], error = function(e) NULL)
  if (is.null(m)) 1 else m
}

## Drugs (capture name, label) shown on the PK tab for each regimen
pk_map <- list(
  C_CIS = "Cisplatin, unbound Pt (mg/L)", C_GEM = "Gemcitabine (mg/L)",
  C_CARB = "Carboplatin (mg/L)", C_DOC = "Docetaxel (mg/L)",
  C_PEM = "Pembrolizumab (ug/mL)", C_ATZ = "Atezolizumab (ug/mL)",
  C_AVE = "Avelumab (ug/mL)", C_ERD = "Erdafitinib total (ng/mL)",
  C_EV = "Enfortumab vedotin ADC (ug/mL)", C_MMAE = "Free MMAE (ng/mL)")
reg_drugs <- list(
  none = character(0), gc = c("C_CIS", "C_GEM"), gc_q21 = c("C_CIS", "C_GEM"),
  gcarbo = c("C_GEM", "C_CARB"), platinum_q21 = c("C_CIS", "C_GEM", "C_CARB"),
  docetaxel = "C_DOC", pembro = "C_PEM", atezo = "C_ATZ", avelumab = "C_AVE",
  erda = "C_ERD", ev = c("C_EV", "C_MMAE"), ev_pembro = c("C_EV", "C_MMAE", "C_PEM"))
drugs_for <- function(reg) { x <- reg_drugs[[reg]]; if (is.null(x)) names(pk_map) else x }

long <- function(d, cols, labels = cols, tcol = "time") {
  do.call(rbind, lapply(seq_along(cols), function(i)
    data.frame(time = d[[tcol]], value = d[[cols[i]]], series = unname(labels[i]))))
}
empty_plot <- function(msg) {
  ggplot() + annotate("text", x = 0, y = 0, label = msg, size = 5) + theme_void()
}
fmt_mo <- function(x) ifelse(is.finite(x), sprintf("%.1f", x), "NR")

## Kaplan-Meier from event times (Inf = no event) censored at the horizon
km_df <- function(t, horizon, arm) {
  ev <- is.finite(t) & t <= horizon
  tt <- ifelse(ev, t, horizon)
  f <- survfit(Surv(tt, ev) ~ 1)
  data.frame(month = mo(c(0, f$time)), surv = c(1, f$surv), arm = arm)
}
safe_hr <- function(t1, t0, horizon) {
  if (!any(is.finite(c(t1, t0)))) return(NA_real_)
  tryCatch(suppressWarnings(unname(blca_hr(t1, t0, horizon))), error = function(e) NA_real_)
}
surv_at <- function(t, day) mean(!(is.finite(t) & t <= day))

## ---------------------------------------------------------------------------
##  UI
## ---------------------------------------------------------------------------
pt_inputs <- tagList(
  selectInput("setting", "Clinical setting", setting_choices, "1L"),
  sliderInput("sld0", "Baseline SLD, SLD0 (mm)", 15, 250, 65, 5),
  sliderInput("kg", "Net growth rate KG (1/day)", 0.001, 0.05, 0.010, 0.001),
  sliderInput("fr0", "Cross-resistant fraction FR0", 0, 0.9, 0.08, 0.01),
  sliderInput("imm", "Immune infiltration IMM (1 = typical, <0.3 desert)", 0.05, 3, 1, 0.05),
  sliderInput("pdl1b", "Constitutive PD-L1 index PDL1B", 0.1, 5, 1, 0.1),
  radioButtons("fgfr", "FGFR2/3 alteration", c("Absent" = 0, "Present" = 1), 0, inline = TRUE),
  sliderInput("nec", "Nectin-4 expression NEC (relative)", 0.1, 3, 1, 0.1)
)
pt_inputs2 <- tagList(
  sliderInput("sch", "Chemotherapy sensitivity SCH", 0.1, 3, 1, 0.05),
  sliderInput("frail", "Frailty multiplier (x setting multiplier)", 0.3, 4, 1, 0.05),
  sliderInput("sneu", "Marrow sensitivity SNEU", 0.3, 3, 1, 0.05),
  sliderInput("gfr", "Creatinine clearance GFR (mL/min)", 15, 140, 75, 5),
  sliderInput("wt", "Body weight (kg)", 35, 150, 75, 1),
  sliderInput("bsa", "Body surface area (m2)", 1.2, 2.6, 1.9, 0.05)
)

ui <- fluidPage(
  titlePanel("Bladder Cancer QSP Model v2.0: chemotherapy, checkpoint inhibitors, ADC, FGFR inhibition and BCG"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("regimen", "Regimen (single patient)", reg_choices, "gc"),
      sliderInput("days", "Simulation length (days)", 28, 1095, 365, 7),
      sliderInput("pk_days", "PK window (days, hourly output)", 7, 180, 42, 7),
      helpText("Patient characteristics are set on tab 1. Tabs 1-3 and 6 update",
               "immediately; tabs 4 and 5 run virtual trials on button press.",
               "Time unit of the model is the day; SLD is the RECIST sum of",
               "longest diameters.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", value = "profile",
          fluidRow(
            column(4, pt_inputs),
            column(4, pt_inputs2),
            column(4, h4("Derived baseline (time-0 run)"), tableOutput("profile_table"))),
          h4("Baseline tumour-immune state"), plotOutput("profile_plot", height = 300),
          textOutput("profile_text")),
        tabPanel("2 PK", value = "pk",
          plotOutput("pk_plot", height = 460),
          h4("PD-1 / PD-L1 receptor occupancy (tumour)"), plotOutput("ro_plot", height = 260),
          h4("Exposure summary over the PK window"), tableOutput("pk_table")),
        tabPanel("3 Tumour & immunity", value = "pd",
          fluidRow(column(12, textOutput("pd_kpi"))),
          plotOutput("sld_plot", height = 330),
          plotOutput("immune_plot", height = 480)),
        tabPanel("4 Clinical endpoints", value = "trial",
          fluidRow(
            column(3, sliderInput("trial_n", "Virtual patients", 20, 400, 150, 10)),
            column(3, sliderInput("trial_h", "Horizon (months)", 12, 60, 36, 6)),
            column(3, radioButtons("trial_fgfr", "FGFR status of population",
                                   c("Mixed (20 % FGFR+)" = "mixed", "All FGFR+" = "pos",
                                     "All FGFR-" = "neg"), "mixed")),
            column(3, numericInput("trial_seed", "Seed", 1, 1, 9999),
                   actionButton("run_trial", "Run virtual trial", class = "btn-primary"))),
          helpText("Population of the setting chosen on tab 1, treated with the sidebar regimen until",
                   "RECIST progression (scans every 8 weeks). Confirmed response = two consecutive PR/CR scans."),
          tableOutput("trial_table"),
          fluidRow(column(6, plotOutput("waterfall_plot", height = 380)),
                   column(6, plotOutput("trial_km_plot", height = 380)))),
        tabPanel("5 Scenario comparison", value = "scen",
          fluidRow(
            column(5, checkboxGroupInput("scen_regs", "Regimens", reg_choices,
                                         c("platinum_q21", "pembro", "ev_pembro"))),
            column(4, selectInput("scen_ref", "Reference arm for HR", reg_choices, "platinum_q21"),
                   sliderInput("scen_n", "Virtual patients per arm (same population)", 20, 400, 150, 10),
                   sliderInput("scen_h", "Horizon (months)", 12, 60, 36, 6)),
            column(3, numericInput("scen_seed", "Seed", 7, 1, 9999),
                   actionButton("run_scen", "Run comparison", class = "btn-primary"))),
          helpText("All arms use the same virtual population (setting from tab 1, mixed FGFR status).",
                   "Hazard ratios from a Cox model of each arm vs the reference (blca_hr)."),
          tableOutput("scen_table"),
          plotOutput("scen_km_plot", height = 420)),
        tabPanel("6 Biomarkers", value = "bio",
          plotOutput("bio_plot", height = 520),
          tableOutput("bio_table")),
        tabPanel("7 NMIBC / BCG", value = "bcg",
          fluidRow(
            column(4, sliderInput("bcg_pc", "SWOG 8507 maintenance: fraction completing all 7 courses",
                                  0.05, 1, 0.16, 0.01)),
            column(4, sliderInput("bcg_years", "Follow-up (years)", 2, 10, 10, 1)),
            column(4, selectInput("bcg_course", "Immune time course",
                                  c("Induction (6 weekly)" = "induction",
                                    "Induction + SWOG maintenance" = "maintenance",
                                    "No BCG" = "none"), "maintenance"))),
          plotOutput("bcg_rfs_plot", height = 360),
          tableOutput("bcg_table"),
          plotOutput("bcg_immune_plot", height = 320)),
        tabPanel("8 About & validation", value = "about",
          h4("Model"),
          p("Bladder cancer (urothelial carcinoma) QSP model v2.0, rebuilt at the scheduled validation of",
            "2026-12-13. The v1 model did not compile and, once patched, had no usable dynamics; v2",
            "models tumour size directly as RECIST SLD (Claret/Stein tumour-growth-inhibition framework)",
            "with sensitive, cross-resistant and killed-but-not-cleared tumour, a PD-1/PD-L1 tumour-immunity",
            "loop, Friberg neutropenia, erdafitinib hyperphosphataemia, death and new-lesion hazards, and an",
            "independent intravesical BCG module for NMIBC."),
          p("Full validation write-up: ",
            tags$a(href = "https://github.com/pipetcpt/qsp/blob/main/bladder-cancer/third_build/blca_validation_report.md",
                   target = "_blank", "blca_validation_report.md"),
            " (in this directory). Calibration scripts and numbers: blca_validation.R and blca_calibration.csv."),
          h4("Calibrated against"),
          tags$ul(
            tags$li("First-line chemotherapy response and survival (gemcitabine-cisplatin, gemcitabine-carboplatin)"),
            tags$li("Second-line chemotherapy and PD-1 blockade response in pretreated disease"),
            tags$li("Enfortumab vedotin and erdafitinib (FGFR-altered) response rates"),
            tags$li("Chemotherapy-control progression-free survival; grade 3/4 neutropenia rate"),
            tags$li("Erdafitinib day-14 phosphate relative to the 5.5 mg/dL up-titration threshold"),
            tags$li("NMIBC high-risk recurrence without BCG and after BCG induction")),
          p("Held-out comparisons (other trial cohorts, hazard ratios, BCG maintenance) are reported in the",
            "validation report, not tuned. Parameter values below are read live from the loaded model, so",
            "they reflect the current calibration."),
          tableOutput("about_table"),
          p(em("Research and teaching tool only; not for clinical decision-making.")))
      )
    )
  )
)

## ---------------------------------------------------------------------------
##  Server
## ---------------------------------------------------------------------------
server <- function(input, output, session) {

  pars <- reactive({
    shiny::req(input$setting)
    list(SLD0 = input$sld0, KG = input$kg, FR0 = input$fr0, IMM = input$imm,
         PDL1B = input$pdl1b, FGFR = as.numeric(input$fgfr), NEC = input$nec,
         SCH = input$sch, FRAIL = input$frail * frail_mult(input$setting),
         SNEU = input$sneu, GFR = input$gfr, WT = input$wt, BSA = input$bsa)
  })
  base <- reactive(blca_run("none", pars(), days = 0))
  sim <- reactive({ shiny::req(input$regimen); blca_run(input$regimen, pars(), days = input$days, delta = 1) })
  pk_sim <- reactive({
    shiny::req(input$regimen)
    blca_run(input$regimen, pars(), days = min(input$pk_days, input$days), delta = 1 / 24)
  })

  ## ---- 1 patient profile ----
  output$profile_table <- renderTable({
    b <- base()[1, ]
    data.frame(
      Quantity = c("Setting frailty multiplier", "Effective FRAIL", "Viable SLD (mm)",
                   "Sensitive TS / resistant TR (mm)", "Effector CD8 (TEFF)", "IFN-g index",
                   "PD-L1 (IFN-g-induced)", "Effector activity ACT", "Immune kill (1/day)",
                   "Treg", "MDSC", "Untreated doubling time (days)"),
      Value = c(sprintf("%.2f", frail_mult(input$setting)), sprintf("%.2f", pars()$FRAIL),
                sprintf("%.0f", b$TS + b$TR), sprintf("%.1f / %.1f", b$TS, b$TR),
                sprintf("%.2f", b$TEFF), sprintf("%.2f", b$IFNG), sprintf("%.2f", b$PDL1),
                sprintf("%.2f", b$ACT), sprintf("%.4f", b$KILL_IMM), sprintf("%.2f", b$TREG),
                sprintf("%.2f", b$MDSC), sprintf("%.0f", log(2) / input$kg)))
  })
  output$profile_plot <- renderPlot({
    b <- base()[1, ]
    v <- c("Effector CD8" = b$TEFF, "IFN-g" = b$IFNG, "PD-L1" = b$PDL1, "Activity" = b$ACT,
           "Treg" = b$TREG, "MDSC" = b$MDSC)
    ggplot(data.frame(m = factor(names(v), names(v)), v = v), aes(m, v)) +
      geom_col(fill = "steelblue") + geom_hline(yintercept = 1, linetype = 2) +
      labs(x = NULL, y = "index (1 = reference)")
  })
  output$profile_text <- renderText({
    b <- base()[1, ]
    sprintf("PD-L1 index %.2f (%s); FGFR %s; erdafitinib %s. Regimen: %s.",
            b$PDL1, if (b$PDL1 >= 2.2) "high, IFN-g-inflamed" else "low/intermediate",
            if (input$fgfr == "1") "altered" else "wild type",
            if (input$fgfr == "1") "expected to act" else "has no target in this patient",
            reg_label(input$regimen))
  })

  ## ---- 2 PK ----
  output$pk_plot <- renderPlot({
    d <- pk_sim(); cols <- drugs_for(input$regimen)
    cols <- cols[vapply(cols, function(k) max(d[[k]]) > 0, logical(1))]
    if (!length(cols)) return(empty_plot("No drug in this regimen"))
    l <- long(d, cols, unname(unlist(pk_map[cols])))
    ggplot(l, aes(time, value)) + geom_line(colour = "firebrick") +
      facet_wrap(~series, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL)
  })
  output$ro_plot <- renderPlot({
    d <- pk_sim()
    l <- long(d, c("RO_PD1", "RO_PDL1"), c("PD-1 occupancy (pembrolizumab)",
                                           "PD-L1 occupancy (atezolizumab/avelumab)"))
    ggplot(l, aes(time, 100 * value, colour = series)) + geom_line(linewidth = 1) +
      coord_cartesian(ylim = c(0, 100)) + labs(x = "Day", y = "Occupancy (%)", colour = NULL) +
      theme(legend.position = "bottom")
  })
  output$pk_table <- renderTable({
    d <- pk_sim(); cols <- drugs_for(input$regimen)
    if (!length(cols)) return(data.frame(Note = "No drug in this regimen"))
    last <- d$time >= max(d$time) - 21
    data.frame(Analyte = unname(unlist(pk_map[cols])),
               Cmax = sapply(cols, function(k) max(d[[k]])),
               `Trough (last 21 d)` = sapply(cols, function(k) min(d[[k]][last])),
               `AUC (unit x day)` = sapply(cols, function(k) sum(diff(d$time) * head(d[[k]], -1))),
               check.names = FALSE)
  }, digits = 3)

  ## ---- 3 tumour & immunity ----
  output$pd_kpi <- renderText({
    d <- sim(); i <- which.min(d$SLDm)
    sprintf("SLD %.0f mm at day 0 -> nadir %.0f mm (%+.0f %%) on day %d -> %.0f mm at day %d. Overall survival probability at end: %.2f.",
            d$SLDm[1], d$SLDm[i], d$SLDchg[i], round(d$time[i]), tail(d$SLDm, 1), round(tail(d$time, 1)),
            tail(d$SURV, 1))
  })
  output$sld_plot <- renderPlot({
    d <- sim(); s0 <- d$SLDm[1]
    l <- long(d, c("TS", "TR", "TD"), c("Sensitive (TS)", "Cross-resistant (TR)", "Killed, not cleared (TD)"))
    ggplot(l, aes(time, value)) + geom_area(aes(fill = series), alpha = 0.6) +
      geom_line(data = d, aes(time, SLDm), linewidth = 1) +
      geom_hline(yintercept = c(0.7, 1.2) * s0, linetype = 2, colour = c("darkgreen", "firebrick")) +
      labs(x = "Day", y = "SLD (mm)", fill = NULL,
           subtitle = "Black line = total SLD; dashed = PR (-30 %) and PD (+20 %) thresholds vs baseline") +
      theme(legend.position = "bottom")
  })
  output$immune_plot <- renderPlot({
    d <- sim()
    l <- long(d, c("TEFF", "IFNG", "PDL1", "TREG", "MDSC", "ANT", "ACT", "KILL_IMM"),
              c("Effector CD8 (TEFF)", "IFN-g", "PD-L1", "Treg", "MDSC",
                "ICD antigen (ANT)", "Effector activity (ACT)", "Immune kill rate (1/d)"))
    l$series <- factor(l$series, unique(l$series))
    ggplot(l, aes(time, value)) + geom_line(colour = "navy") +
      facet_wrap(~series, scales = "free_y", ncol = 4) + labs(x = "Day", y = NULL)
  })

  ## ---- 4 virtual trial ----
  trial <- eventReactive(input$run_trial, {
    fg <- switch(input$trial_fgfr, mixed = NA, pos = 1, neg = 0)
    h <- round(input$trial_h * 30.44)
    withProgress(message = "Simulating virtual trial", value = 0.3, {
      pop <- blca_population(input$trial_n, input$setting, fgfr = fg, seed = input$trial_seed)
      e <- blca_trial(pop, input$regimen, horizon = h)
    })
    list(e = e, pop = pop, h = h, regimen = input$regimen, setting = input$setting)
  })
  output$trial_table <- renderTable({
    tr <- trial(); e <- tr$e; s <- blca_summary(e, tr$h)
    data.frame(Setting = tr$setting, Regimen = reg_label(tr$regimen), N = nrow(e),
               `ORR (%)` = 100 * s[["ORR"]], `CR (%)` = 100 * s[["CR"]],
               `Median PFS (mo)` = fmt_mo(s[["mPFS"]]), `Median OS (mo)` = fmt_mo(s[["mOS"]]),
               `12-mo OS (%)` = 100 * surv_at(e$os, 365), check.names = FALSE)
  }, digits = 1)
  output$waterfall_plot <- renderPlot({
    e <- trial()$e
    b <- 100 * ifelse(is.finite(e$best), e$best, 0)
    resp <- ifelse(e$cr, "Confirmed CR", ifelse(e$orr, "Confirmed PR", "No confirmed response"))
    w <- data.frame(rank = rank(-b, ties.method = "first"), b = pmin(b, 100), resp = resp)
    ggplot(w, aes(rank, b, fill = resp)) + geom_col(width = 1) +
      geom_hline(yintercept = c(-30, 20), linetype = 2) +
      scale_fill_manual(values = c("Confirmed CR" = "darkgreen", "Confirmed PR" = "steelblue",
                                   "No confirmed response" = "grey60")) +
      labs(x = "Patient", y = "Best change in SLD (%, capped at +100)", fill = NULL, title = "Waterfall") +
      theme(legend.position = "bottom")
  })
  output$trial_km_plot <- renderPlot({
    tr <- trial()
    k <- rbind(km_df(tr$e$pfs, tr$h, "PFS"), km_df(tr$e$os, tr$h, "OS"))
    ggplot(k, aes(month, surv, colour = arm)) + geom_step(linewidth = 1) +
      geom_hline(yintercept = 0.5, linetype = 3) + coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Months", y = "Probability", colour = NULL, title = "Kaplan-Meier") +
      theme(legend.position = "bottom")
  })

  ## ---- 5 scenario comparison ----
  scen <- eventReactive(input$run_scen, {
    regs <- unique(c(input$scen_ref, input$scen_regs))
    h <- round(input$scen_h * 30.44)
    pop <- blca_population(input$scen_n, input$setting, seed = input$scen_seed)
    res <- list()
    withProgress(message = "Simulating arms", value = 0, {
      for (r in regs) {
        incProgress(1 / length(regs), detail = r)
        res[[r]] <- blca_trial(pop, r, horizon = h)
      }
    })
    list(res = res, h = h, ref = input$scen_ref)
  })
  output$scen_table <- renderTable({
    sc <- scen(); h <- sc$h; ref <- sc$res[[sc$ref]]
    do.call(rbind, lapply(names(sc$res), function(r) {
      e <- sc$res[[r]]; s <- blca_summary(e, h)
      data.frame(Regimen = reg_label(r), `ORR (%)` = 100 * s[["ORR"]], `CR (%)` = 100 * s[["CR"]],
                 `mPFS (mo)` = fmt_mo(s[["mPFS"]]), `mOS (mo)` = fmt_mo(s[["mOS"]]),
                 `HR PFS vs ref` = if (r == sc$ref) "ref" else sprintf("%.2f", safe_hr(e$pfs, ref$pfs, h)),
                 `HR OS vs ref` = if (r == sc$ref) "ref" else sprintf("%.2f", safe_hr(e$os, ref$os, h)),
                 check.names = FALSE)
    }))
  }, digits = 1)
  output$scen_km_plot <- renderPlot({
    sc <- scen()
    k <- do.call(rbind, lapply(names(sc$res), function(r) {
      e <- sc$res[[r]]
      rbind(cbind(km_df(e$pfs, sc$h, reg_label(r)), end = "Progression-free survival"),
            cbind(km_df(e$os, sc$h, reg_label(r)), end = "Overall survival"))
    }))
    ggplot(k, aes(month, surv, colour = arm)) + geom_step(linewidth = 0.9) +
      facet_wrap(~end) + coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Months", y = "Probability", colour = NULL) +
      theme(legend.position = "bottom", legend.direction = "vertical")
  })

  ## ---- 6 biomarkers ----
  output$bio_plot <- renderPlot({
    d <- sim()
    l <- long(d, c("CTD", "PHOS", "ANC", "SURV"),
              c("ctDNA (relative to baseline)", "Serum phosphate (mg/dL)",
                "ANC (10^9/L)", "Survival probability"))
    l$series <- factor(l$series, unique(l$series))
    ref <- data.frame(series = factor(c("Serum phosphate (mg/dL)", "ANC (10^9/L)", "ANC (10^9/L)"),
                                      levels(l$series)),
                      y = c(5.5, 1.0, 0.5),
                      lab = c("5.5: erdafitinib up-titration cut-off", "grade 3 (<1.0)", "grade 4 (<0.5)"))
    ggplot(l, aes(time, value)) + geom_line(colour = "darkred") +
      geom_hline(data = ref, aes(yintercept = y), linetype = 2, colour = "grey30") +
      geom_text(data = ref, aes(x = 0, y = y, label = lab), hjust = 0, vjust = -0.4, size = 3.3) +
      facet_wrap(~series, scales = "free_y", ncol = 2) + labs(x = "Day", y = NULL)
  })
  output$bio_table <- renderTable({
    d <- sim(); d14 <- d[which.min(abs(d$time - 14)), ]
    data.frame(
      Marker = c("ctDNA nadir (relative)", "Phosphate on day 14 (mg/dL)", "Peak phosphate (mg/dL)",
                 "Erdafitinib 9 mg up-titration (day-14 phosphate < 5.5)", "ANC nadir (10^9/L)",
                 "Days with grade 3/4 neutropenia (ANC < 1.0)", "Survival probability at 12 months"),
      Value = c(sprintf("%.3f", min(d$CTD)), sprintf("%.2f", d14$PHOS), sprintf("%.2f", max(d$PHOS)),
                if (input$regimen == "erda") (if (d14$PHOS < 5.5) "yes" else "no (stay on 8 mg)") else "n/a",
                sprintf("%.2f", min(d$ANC)), sprintf("%d", sum(d$ANC < 1.0)),
                if (max(d$time) >= 365) sprintf("%.2f", d$SURV[which.min(abs(d$time - 365))]) else "beyond run"))
  })

  ## ---- 7 NMIBC / BCG ----
  bcg <- reactive({
    days <- round(input$bcg_years * 365.25)
    regs <- c("none", "induction", "maintenance", "maintenance_full")
    setNames(lapply(regs, function(r) blca_bcg_cohort(r, p_complete = input$bcg_pc, days = days)), regs)
  })
  bcg_lab <- c(none = "No BCG (TURBT only)", induction = "Induction only",
               maintenance = "SWOG maintenance as delivered", maintenance_full = "Maintenance, all 7 courses")
  output$bcg_rfs_plot <- renderPlot({
    b <- bcg()
    k <- do.call(rbind, lapply(names(b), function(r)
      data.frame(month = mo(b[[r]]$time), RFS = b[[r]]$RFS, arm = bcg_lab[[r]])))
    k$arm <- factor(k$arm, bcg_lab)
    ggplot(k, aes(month, RFS, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 0.5, linetype = 3) + coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Months", y = "Recurrence-free survival", colour = NULL,
           title = "High-risk NMIBC after TURBT") + theme(legend.position = "bottom")
  })
  output$bcg_table <- renderTable({
    b <- bcg()
    data.frame(Arm = unname(bcg_lab[names(b)]),
               `Median RFS (mo)` = sapply(b, function(x) fmt_mo(blca_rfs_median_cohort(x))),
               `RFS at 1 y (%)` = sapply(b, function(x) 100 * x$RFS[which.min(abs(x$time - 365))]),
               `RFS at 5 y (%)` = sapply(b, function(x) if (max(x$time) >= 1826)
                 sprintf("%.1f", 100 * x$RFS[which.min(abs(x$time - 1826))]) else "-"),
               check.names = FALSE)
  }, digits = 1)
  output$bcg_immune_plot <- renderPlot({
    r <- blca_bcg(input$bcg_course, days = round(input$bcg_years * 365.25))
    l <- long(r, c("IL8", "TH1"), c("Local inflammation (IL-8 index)", "BCG-trained Th1 memory"))
    ggplot(l, aes(time / 30.44, value)) + geom_line(colour = "purple4") +
      facet_wrap(~series, scales = "free_y", ncol = 2) + labs(x = "Months", y = "index")
  })

  ## ---- 8 about ----
  output$about_table <- renderTable({
    ## parameters flagged "(fitted" in the model's $PARAM block, read live
    p <- as.list(param(blca))
    src <- if (exists("blca_code")) strsplit(blca_code, "\n")[[1]] else character(0)
    src <- grep("^\\s*[A-Za-z0-9_]+\\s*=.*//.*\\(fitted", src, value = TRUE)
    k <- intersect(trimws(sub("=.*", "", src)), names(p))
    note <- trimws(sub(".*//", "", src))[match(k, trimws(sub("=.*", "", src)))]
    if (!length(k)) return(data.frame(Note = "No fitted parameters flagged in the model source",
                                      `ODE states` = length(as.list(init(blca))), check.names = FALSE))
    data.frame(Parameter = k, Value = signif(unlist(p[k]), 4), Description = note,
               `ODE states` = c(length(as.list(init(blca))), rep("", length(k) - 1)),
               check.names = FALSE)
  })
}

shinyApp(ui, server)
