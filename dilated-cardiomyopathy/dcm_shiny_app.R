## =====================================================================
## Dilated Cardiomyopathy (DCM) — Shiny dashboard  v2.0  (2026-12-17)
## ---------------------------------------------------------------------
## 8 tabs
##   1) Patient profile      — phenotype, burned-in baseline, trial match
##   2) Pharmacokinetics     — plasma concentrations and receptor occupancy
##   3) Neurohormonal PD     — renin, AngII, aldosterone, NE, beta1 density
##   4) LV mechanics         — LVEF, volumes, Ees/Ea coupling, filling pressure
##   5) Clinical endpoints   — 6MWT, KCCQ, NYHA, event-free survival
##   6) Scenario comparison  — the 15 library scenarios side by side
##   7) Biomarkers           — BNP, NT-proBNP, cGMP, TGF-beta, IL-6, collagen
##   8) Calibration & about  — the published anchors, PASS / MISS
##
## Run from this directory:  shiny::runApp("dcm_shiny_app.R")
## Requires: shiny, shinydashboard, mrgsolve, dplyr, tidyr, ggplot2, DT
##
## v1.0 embedded a SECOND copy of the ODE system inside the app, so the
## app and dcm_mrgsolve_model.R could drift apart - and both copies were
## broken in the same way (see dcm_validation_report.md).  v2.0 sources
## the model file, so there is exactly one set of equations.
## =====================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                    error = function(e) getwd())
if (!file.exists(file.path(app_dir, "dcm_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "dcm_mrgsolve_model.R"), local = TRUE)

.dcm_mod <- dcm_model(quiet = TRUE)
MOD <- .dcm_mod

PHEN_CHOICES <- setNames(names(PHENOTYPES),
                         vapply(PHENOTYPES, function(p) p$label, character(1)))

DRUG_CHOICES <- c(
  "Enalapril 10 mg BID (ACEi)"                   = "enalapril",
  "Sacubitril/valsartan 97/103 mg BID (ARNI)"    = "arni",
  "Valsartan 160 mg BID (ARB alone)"             = "valsartan",
  "Carvedilol 25 mg BID (beta-blocker)"          = "carvedilol",
  "Spironolactone 25 mg QD (MRA)"                = "spironolactone",
  "Dapagliflozin 10 mg QD (SGLT2 inhibitor)"     = "dapagliflozin",
  "Ivabradine 7.5 mg BID (If inhibitor)"         = "ivabradine")

## translate the UI selection into model drug names
expand_drugs <- function(sel) {
  d <- character(0)
  if ("enalapril"      %in% sel) d <- c(d, "enalapril")
  if ("arni"           %in% sel) d <- c(d, "sacubitril", "valsartan_arni")
  if ("valsartan"      %in% sel) d <- c(d, "valsartan")
  if ("carvedilol"     %in% sel) d <- c(d, "carvedilol")
  if ("spironolactone" %in% sel) d <- c(d, "spironolactone")
  if ("dapagliflozin"  %in% sel) d <- c(d, "dapagliflozin")
  if ("ivabradine"     %in% sel) d <- c(d, "ivabradine")
  d
}

plot_theme <- theme_bw(base_size = 13) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

line_plot <- function(d, y, ylab, title, hline = NULL, hlab = NULL) {
  p <- ggplot(d, aes(x = .data$month, y = .data[[y]])) +
    geom_line(colour = "#1f77b4", linewidth = 1.1) +
    labs(x = "Month", y = ylab, title = title) + plot_theme
  if (!is.null(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                        colour = "#d62728")
  p
}

multi_plot <- function(d, ys, labels, ylab, title, logy = FALSE) {
  dd <- d %>% select(month, all_of(ys)) %>%
    pivot_longer(-month, names_to = "series", values_to = "value") %>%
    mutate(series = factor(series, levels = ys, labels = labels))
  p <- ggplot(dd, aes(x = month, y = value, colour = series)) +
    geom_line(linewidth = 1.1) +
    labs(x = "Month", y = ylab, title = title, colour = NULL) + plot_theme
  if (logy) {
    dd <- dd[dd$value > 0, , drop = FALSE]
    p <- ggplot(dd, aes(x = month, y = value, colour = series)) +
      geom_line(linewidth = 1.1) + scale_y_log10() +
      labs(x = "Month", y = ylab, title = title, colour = NULL) + plot_theme
  }
  p
}

## =====================================================================
## UI
## =====================================================================
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "DCM QSP v2.0", titleWidth = 300),
  dashboardSidebar(
    width = 300,
    sidebarMenu(
      menuItem("Patient profile",     tabName = "profile",   icon = icon("user")),
      menuItem("Pharmacokinetics",    tabName = "pk",        icon = icon("pills")),
      menuItem("Neurohormonal PD",    tabName = "nh",        icon = icon("wave-square")),
      menuItem("LV mechanics",        tabName = "lv",        icon = icon("heartbeat")),
      menuItem("Clinical endpoints",  tabName = "endpoints", icon = icon("chart-line")),
      menuItem("Scenario comparison", tabName = "compare",   icon = icon("layer-group")),
      menuItem("Biomarkers",          tabName = "bio",       icon = icon("flask")),
      menuItem("Calibration & about", tabName = "calib",     icon = icon("clipboard-check"))
    ),
    hr(),
    selectInput("phen", "Patient phenotype", choices = PHEN_CHOICES,
                selected = "paradigm"),
    sliderInput("diur", "Background loop diuretic (0-1)",
                min = 0, max = 1, value = 0.35, step = 0.05),
    sliderInput("months", "Follow-up (months)", min = 3, max = 60,
                value = 24, step = 3),
    hr(),
    checkboxGroupInput("drugs", "Therapy",
                       choices = DRUG_CHOICES,
                       selected = c("enalapril", "carvedilol", "spironolactone")),
    actionButton("run", "Run simulation", icon = icon("play"),
                 style = "margin:10px; background-color:#2c7fb8; color:white;")
  ),
  dashboardBody(
    tabItems(
      tabItem("profile",
        fluidRow(
          box(width = 12, status = "primary", solidHeader = TRUE,
              title = "How this model makes a patient",
              p("A dilated cardiomyopathy patient is not typed in as a set of ",
                "initial conditions. The model starts from a normal heart, which ",
                "is an exact fixed point of the 32 differential equations, and a ",
                "primary insult (genetic, inflammatory, toxic or peripartum) is ",
                "applied for the phenotype's duration with no drug on board. ",
                "Whatever the heart has become at the end of that burn-in is the ",
                "patient you see at month 0."),
              p("Ejection fraction is not a state variable with a drift term. It ",
                "follows from ventricular-arterial coupling: stroke volume is ",
                "(LVEDV - V0) / (1 + Ea/Ees), where Ees falls with contractile ",
                "function and beta1 receptor availability and Ea carries the ",
                "afterload."))
        ),
        fluidRow(
          valueBoxOutput("vb_lvef",  width = 3),
          valueBoxOutput("vb_ntpb",  width = 3),
          valueBoxOutput("vb_mwt",   width = 3),
          valueBoxOutput("vb_nyha",  width = 3)
        ),
        fluidRow(
          box(width = 6, status = "info", title = "Baseline and final state",
              tableOutput("tbl_profile")),
          box(width = 6, status = "info", title = "Trial populations represented",
              tableOutput("tbl_trials"))
        )
      ),
      tabItem("pk",
        fluidRow(box(width = 12, status = "primary", solidHeader = TRUE,
                     title = "Plasma concentrations (first 14 days)",
                     plotOutput("p_pk", height = "400px"))),
        fluidRow(box(width = 12, status = "info",
                     title = "Receptor occupancy / enzyme inhibition",
                     plotOutput("p_occ", height = "340px"))),
        fluidRow(box(width = 12, title = "Dosing and disposition",
                     DTOutput("tbl_pk")))
      ),
      tabItem("nh",
        fluidRow(
          box(width = 6, status = "warning", solidHeader = TRUE,
              title = "Renin and angiotensin II", plotOutput("p_ren", height = "320px")),
          box(width = 6, status = "warning", solidHeader = TRUE,
              title = "Aldosterone and MR signalling", plotOutput("p_ald", height = "320px"))
        ),
        fluidRow(
          box(width = 6, status = "danger", solidHeader = TRUE,
              title = "Norepinephrine", plotOutput("p_ne", height = "320px")),
          box(width = 6, status = "info", solidHeader = TRUE,
              title = "Beta1 receptor availability", plotOutput("p_bar", height = "320px"))
        )
      ),
      tabItem("lv",
        fluidRow(
          box(width = 6, status = "primary", solidHeader = TRUE,
              title = "Ejection fraction", plotOutput("p_lvef", height = "320px")),
          box(width = 6, status = "primary", solidHeader = TRUE,
              title = "LV volumes (indexed)", plotOutput("p_vol", height = "320px"))
        ),
        fluidRow(
          box(width = 6, status = "info", title = "Ees, Ea and their ratio",
              plotOutput("p_coup", height = "320px")),
          box(width = 6, status = "info", title = "Filling pressure and wall stress",
              plotOutput("p_edp", height = "320px"))
        ),
        fluidRow(
          box(width = 6, title = "Heart rate and cardiac output",
              plotOutput("p_co", height = "300px")),
          box(width = 6, title = "Contractile function and collagen",
              plotOutput("p_cf", height = "300px"))
        )
      ),
      tabItem("endpoints",
        fluidRow(
          box(width = 6, status = "success", solidHeader = TRUE,
              title = "6-minute walk distance", plotOutput("p_mwt", height = "320px")),
          box(width = 6, status = "success", solidHeader = TRUE,
              title = "KCCQ overall summary", plotOutput("p_kccq", height = "320px"))
        ),
        fluidRow(
          box(width = 6, status = "danger", solidHeader = TRUE,
              title = "Freedom from HF hospitalisation", plotOutput("p_shhf", height = "320px")),
          box(width = 6, status = "danger", solidHeader = TRUE,
              title = "Cardiovascular survival", plotOutput("p_scvd", height = "320px"))
        ),
        fluidRow(box(width = 12, title = "Endpoints at 3, 6, 12 months and at the end of follow-up",
                     DTOutput("tbl_end")))
      ),
      tabItem("compare",
        fluidRow(box(width = 12, status = "primary", solidHeader = TRUE,
                     title = "LVEF across the 15 library scenarios",
                     plotOutput("p_cmp_lvef", height = "420px"))),
        fluidRow(
          box(width = 6, status = "info", title = "NT-proBNP",
              plotOutput("p_cmp_nt", height = "320px")),
          box(width = 6, status = "info", title = "6-minute walk distance",
              plotOutput("p_cmp_mwt", height = "320px"))
        ),
        fluidRow(box(width = 12, title = "Scenario summary at 12 months",
                     DTOutput("tbl_cmp")))
      ),
      tabItem("bio",
        fluidRow(
          box(width = 6, status = "danger", solidHeader = TRUE,
              title = "BNP and NT-proBNP (the ARNI signature)",
              plotOutput("p_np", height = "330px")),
          box(width = 6, status = "info", solidHeader = TRUE,
              title = "cGMP / natriuretic peptide signalling",
              plotOutput("p_cgmp", height = "330px"))
        ),
        fluidRow(
          box(width = 6, status = "warning", title = "TGF-beta and interleukin-6",
              plotOutput("p_infl", height = "320px")),
          box(width = 6, status = "warning", title = "Collagen volume fraction",
              plotOutput("p_fib", height = "320px"))
        ),
        fluidRow(box(width = 12, title = "Reference ranges used in the model",
                     DTOutput("tbl_bio")))
      ),
      tabItem("calib",
        fluidRow(box(width = 12, status = "primary", solidHeader = TRUE,
                     title = "Published anchors",
                     p("The table below is produced by dcm_calibration_checks.R. ",
                       "Checks marked 'test' had no parameter fitted to them. ",
                       "Running them takes about a minute."),
                     actionButton("runcal", "Run calibration checks",
                                  icon = icon("vial")),
                     br(), br(),
                     DTOutput("tbl_calib")))
      )
    )
  )
)

## =====================================================================
## server
## =====================================================================
server <- function(input, output, session) {

  sim <- eventReactive(input$run, ignoreNULL = FALSE, {
    drugs <- expand_drugs(input$drugs)
    end <- input$months * (365.25 * 24 / 12)
    m <- dcm_patient(MOD, input$phen, diur = input$diur)
    m <- param(m, dcm_flags(drugs, diur = input$diur))
    m <- init(m, CUMH_HHF = 0, CUMH_CVD = 0)
    evd <- dcm_events(drugs, start = 0, end = end)
    out <- if (is.null(evd)) mrgsim_df(m, end = end, delta = 24)
           else mrgsim_df(m, events = evd, end = end, delta = 24)
    out$month <- out$time / (365.25 * 24 / 12)
    out
  })

  sim_pk <- eventReactive(input$run, ignoreNULL = FALSE, {
    drugs <- expand_drugs(input$drugs)
    m <- dcm_patient(MOD, input$phen, diur = input$diur)
    m <- param(m, dcm_flags(drugs, diur = input$diur))
    evd <- dcm_events(drugs, start = 0, end = 14 * 24)
    out <- if (is.null(evd)) mrgsim_df(m, end = 14 * 24, delta = 1)
           else mrgsim_df(m, events = evd, end = 14 * 24, delta = 1)
    out$day <- out$time / 24
    out
  })

  cmp <- eventReactive(input$run, ignoreNULL = FALSE, {
    run_all(MOD, end = 365.25 * 24, delta = 7 * 24)
  })

  last <- reactive({ d <- sim(); d[nrow(d), ] })
  first <- reactive({ d <- sim(); d[1, ] })

  ## ---- tab 1 ----
  output$vb_lvef <- renderValueBox({
    v <- last()$LVEF
    valueBox(sprintf("%.1f %%", v), "LVEF at end of follow-up",
             icon = icon("heart"), color = if (v < 35) "red" else "green")
  })
  output$vb_ntpb <- renderValueBox({
    v <- last()$NTPB
    valueBox(sprintf("%.0f", v), "NT-proBNP (pg/mL)",
             icon = icon("vial"), color = if (v > 1000) "red" else "yellow")
  })
  output$vb_mwt <- renderValueBox({
    valueBox(sprintf("%.0f m", last()$FUNC), "6-minute walk distance",
             icon = icon("person-walking"), color = "blue")
  })
  output$vb_nyha <- renderValueBox({
    valueBox(c("I", "II", "III", "IV")[last()$NYHA], "NYHA class",
             icon = icon("stethoscope"), color = "purple")
  })

  output$tbl_profile <- renderTable({
    a <- first(); b <- last()
    data.frame(
      Variable = c("LVEF (%)", "LVEDV index (mL/m2)", "LVESV index (mL/m2)",
                   "Ees (mmHg/mL)", "Ea/Ees", "LVEDP (mmHg)",
                   "Heart rate (bpm)", "Mean arterial pressure (mmHg)",
                   "Cardiac index (L/min/m2)", "NT-proBNP (pg/mL)",
                   "BNP (pg/mL)", "Norepinephrine (pg/mL)",
                   "Aldosterone (pg/mL)", "Collagen volume fraction (%)",
                   "eGFR (mL/min/1.73m2)", "6MWT (m)", "KCCQ"),
      Baseline = sprintf("%.1f", c(a$LVEF, a$EDVI, a$ESVI, a$Ees, a$VAC, a$EDP,
                                   a$HRbpm, a$MAP, a$CI, a$NTPB, a$BNP, a$NE,
                                   a$ALD, a$FIBpct, a$GFR, a$FUNC, a$KCCQ)),
      Final    = sprintf("%.1f", c(b$LVEF, b$EDVI, b$ESVI, b$Ees, b$VAC, b$EDP,
                                   b$HRbpm, b$MAP, b$CI, b$NTPB, b$BNP, b$NE,
                                   b$ALD, b$FIBpct, b$GFR, b$FUNC, b$KCCQ)),
      check.names = FALSE)
  })

  output$tbl_trials <- renderTable({
    data.frame(
      Phenotype = c("early", "paradigm", "dapa", "solvd", "shift",
                    "severe", "consensus", "myocarditis", "peripartum"),
      `Matched to` = c("mild DCM, NYHA I-II",
                       "PARADIGM-HF (LVEF 29.6 %, NT-proBNP 1631)",
                       "DAPA-HF (LVEF 31.2 %, NT-proBNP 1428)",
                       "SOLVD-Treatment / V-HeFT II, drug naive",
                       "SHIFT (sinus rhythm, heart rate >= 70)",
                       "COPERNICUS / RALES, NYHA III-IV",
                       "CONSENSUS, NYHA IV",
                       "inflammatory DCM, resolving insult",
                       "peripartum cardiomyopathy (IPAC)"),
      check.names = FALSE)
  }, striped = TRUE)

  ## ---- tab 2 ----
  output$p_pk <- renderPlot({
    d <- sim_pk()
    ys <- c("C_ENAL", "C_VALS", "C_CARV", "C_CANR", "C_LBQ", "C_DAPA", "C_IVAB")
    lb <- c("enalaprilat", "valsartan", "carvedilol", "canrenone",
            "LBQ657", "dapagliflozin", "ivabradine")
    keep <- vapply(ys, function(v) max(d[[v]]) > 1e-9, logical(1))
    if (!any(keep)) return(ggplot() + labs(title = "No drug selected") + plot_theme)
    dd <- d %>% select(day, all_of(ys[keep])) %>%
      pivot_longer(-day, names_to = "drug", values_to = "conc") %>%
      mutate(drug = factor(drug, levels = ys[keep], labels = lb[keep])) %>%
      filter(conc > 0)
    ggplot(dd, aes(day, conc, colour = drug)) + geom_line(linewidth = 1) +
      scale_y_log10() +
      labs(x = "Day", y = "Concentration (mg/L, log scale)", colour = NULL) +
      plot_theme
  })

  output$p_occ <- renderPlot({
    d <- sim_pk()
    ys <- c("Eff_ACEI", "Eff_ARB", "Eff_BB", "Eff_MRA", "Eff_NEP",
            "Eff_SGLT", "Eff_IVA")
    lb <- c("ACE inhibition", "AT1 blockade", "beta1 blockade",
            "MR blockade", "neprilysin inhibition", "SGLT2 inhibition",
            "If blockade")
    keep <- vapply(ys, function(v) max(d[[v]]) > 1e-9, logical(1))
    if (!any(keep)) return(ggplot() + labs(title = "No drug selected") + plot_theme)
    dd <- d %>% select(day, all_of(ys[keep])) %>%
      pivot_longer(-day, names_to = "eff", values_to = "frac") %>%
      mutate(eff = factor(eff, levels = ys[keep], labels = lb[keep]))
    ggplot(dd, aes(day, frac, colour = eff)) + geom_line(linewidth = 1) +
      ylim(0, 1) + labs(x = "Day", y = "Fraction blocked / inhibited",
                        colour = NULL) + plot_theme
  })

  output$tbl_pk <- renderDT({
    datatable(data.frame(
      Drug = c("Enalapril -> enalaprilat", "Valsartan", "Carvedilol",
               "Spironolactone -> canrenone", "Sacubitril -> LBQ657",
               "Dapagliflozin", "Ivabradine"),
      Dose = c("10 mg BID", "103 or 160 mg BID", "25 mg BID", "25 mg QD",
               "97 mg BID", "10 mg QD", "7.5 mg BID"),
      `V (L)` = c(70, 17, 120, 100, 103, 118, 100),
      `CL (L/h)` = c(5.6, 2.2, 12, 5.0, 7.4, 9.0, 17),
      `Target` = c("ACE", "AT1 receptor", "beta1 receptor",
                   "mineralocorticoid receptor", "neprilysin",
                   "SGLT2", "If current"),
      check.names = FALSE), rownames = FALSE, options = list(dom = "t"))
  })

  ## ---- tab 3 ----
  output$p_ren <- renderPlot(multi_plot(sim(), c("REN", "AT1sig"),
    c("renin activity", "AT1 receptor signal"), "normalised (1 = healthy)",
    "Renin-angiotensin axis"))
  output$p_ald <- renderPlot({
    d <- sim(); d$MR100 <- 100 * d$MRsig
    multi_plot(d, c("ALD", "MR100"),
      c("aldosterone (pg/mL)", "MR signal x 100"), "value",
      "Aldosterone and mineralocorticoid signalling")
  })
  output$p_ne  <- renderPlot(line_plot(sim(), "NE", "Norepinephrine (pg/mL)",
    "Sympathetic activation", hline = 250))
  output$p_bar <- renderPlot(line_plot(sim(), "BAR",
    "beta1 receptor availability", "Receptor down-regulation and recovery",
    hline = 1))

  ## ---- tab 4 ----
  output$p_lvef <- renderPlot(line_plot(sim(), "LVEF", "LVEF (%)",
    "Ejection fraction", hline = 35))
  output$p_vol  <- renderPlot(multi_plot(sim(), c("EDVI", "ESVI"),
    c("LVEDV index", "LVESV index"), "mL/m2", "Chamber volumes"))
  output$p_coup <- renderPlot(multi_plot(sim(), c("Ees", "Ea", "VAC"),
    c("Ees", "Ea", "Ea/Ees"), "mmHg/mL (ratio dimensionless)",
    "Ventricular-arterial coupling"))
  output$p_edp  <- renderPlot(multi_plot(sim(), c("EDP", "WallStress"),
    c("LVEDP (mmHg)", "wall stress (x normal)"), "value",
    "Filling pressure and wall stress"))
  output$p_co   <- renderPlot(multi_plot(sim(), c("HRbpm", "CO", "MAP"),
    c("heart rate (bpm)", "cardiac output (L/min)", "MAP (mmHg)"), "value",
    "Haemodynamics"))
  output$p_cf   <- renderPlot(multi_plot(sim(), c("CF", "FIBpct"),
    c("contractile function (0-1)", "collagen volume fraction (%)"), "value",
    "Myocardium"))

  ## ---- tab 5 ----
  output$p_mwt  <- renderPlot(line_plot(sim(), "FUNC", "6MWT (m)",
    "Exercise capacity", hline = 300))
  output$p_kccq <- renderPlot(line_plot(sim(), "KCCQ", "KCCQ overall summary",
    "Health status"))
  output$p_shhf <- renderPlot(line_plot(sim(), "S_HHF",
    "freedom from HF hospitalisation", "Event-free survival"))
  output$p_scvd <- renderPlot(line_plot(sim(), "S_CVD",
    "cardiovascular survival", "Survival"))

  output$tbl_end <- renderDT({
    d <- sim()
    want <- unique(c(0, 3, 6, 12, max(d$month)))
    idx <- vapply(want, function(m) which.min(abs(d$month - m)), integer(1))
    out <- d[idx, ] %>%
      transmute(Month = round(month, 1),
                `LVEF (%)` = round(LVEF, 1),
                `LVEDVI (mL/m2)` = round(EDVI, 1),
                `NT-proBNP` = round(NTPB),
                `BNP` = round(BNP),
                `6MWT (m)` = round(FUNC),
                KCCQ = round(KCCQ),
                `eGFR` = round(GFR),
                `Collagen (%)` = round(FIBpct, 1),
                `HHF-free (%)` = round(100 * S_HHF, 1),
                `CV survival (%)` = round(100 * S_CVD, 1))
    datatable(out, rownames = FALSE, options = list(dom = "t"))
  })

  ## ---- tab 6 ----
  output$p_cmp_lvef <- renderPlot({
    ggplot(cmp(), aes(month, LVEF, colour = id)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 35, linetype = "dashed", colour = "grey40") +
      labs(x = "Month", y = "LVEF (%)", colour = NULL) + plot_theme +
      guides(colour = guide_legend(ncol = 4))
  })
  output$p_cmp_nt <- renderPlot({
    ggplot(filter(cmp(), NTPB > 0), aes(month, NTPB, colour = id)) +
      geom_line(linewidth = 1) +
      scale_y_log10() + labs(x = "Month", y = "NT-proBNP (pg/mL)", colour = NULL) +
      plot_theme + guides(colour = guide_legend(ncol = 4))
  })
  output$p_cmp_mwt <- renderPlot({
    ggplot(cmp(), aes(month, FUNC, colour = id)) + geom_line(linewidth = 1) +
      labs(x = "Month", y = "6MWT (m)", colour = NULL) + plot_theme +
      guides(colour = guide_legend(ncol = 4))
  })
  output$tbl_cmp <- renderDT({
    out <- cmp() %>% group_by(id, Scenario) %>%
      summarise(`LVEF 0` = round(LVEF[which.min(time)], 1),
                `LVEF 12m` = round(LVEF[which.max(time)], 1),
                `LVEDVI 12m` = round(EDVI[which.max(time)], 1),
                `NT-proBNP 12m` = round(NTPB[which.max(time)]),
                `6MWT 12m` = round(FUNC[which.max(time)]),
                `HHF 1y (%)` = round(100 * (1 - S_HHF[which.max(time)]), 1),
                `CV death 1y (%)` = round(100 * (1 - S_CVD[which.max(time)]), 1),
                .groups = "drop")
    datatable(out, rownames = FALSE, options = list(pageLength = 15, dom = "t"))
  })

  ## ---- tab 7 ----
  output$p_np <- renderPlot(multi_plot(sim(), c("BNP", "NTPB"),
    c("BNP", "NT-proBNP"), "pg/mL (log scale)",
    "Natriuretic peptides", logy = TRUE))
  output$p_cgmp <- renderPlot(line_plot(sim(), "CGMP",
    "cGMP signalling (1 = healthy)", "Natriuretic peptide signalling", hline = 1))
  output$p_infl <- renderPlot(multi_plot(sim(), c("TGFB", "IL6"),
    c("TGF-beta (x normal)", "IL-6 (pg/mL)"), "value",
    "Pro-fibrotic and inflammatory signals"))
  output$p_fib <- renderPlot(line_plot(sim(), "FIBpct",
    "collagen volume fraction (%)", "Myocardial fibrosis", hline = 5))
  output$tbl_bio <- renderDT({
    datatable(data.frame(
      Biomarker = c("BNP", "NT-proBNP", "Norepinephrine", "Aldosterone",
                    "Angiotensin II", "IL-6", "Collagen volume fraction",
                    "LVEDP", "eGFR"),
      `Model reference (healthy)` = c("20 pg/mL", "60 pg/mL", "250 pg/mL",
                                      "100 pg/mL", "10 pg/mL", "2 pg/mL",
                                      "5 %", "8 mmHg", "90 mL/min/1.73m2"),
      `Typical in untreated HFrEF` = c("300-900", "1500-6000", "450-800",
                                       "150-350", "12-20", "4-10", "8-15 %",
                                       "14-22 mmHg", "50-70"),
      check.names = FALSE), rownames = FALSE, options = list(dom = "t"))
  })

  ## ---- tab 8 ----
  calib <- reactive({
    if (is.null(input$runcal) || input$runcal < 1) return(NULL)
    res <- NULL
    try({
      e <- new.env()
      assign(".dcm_mod", MOD, envir = e)
      res <- source(file.path(app_dir, "dcm_calibration_checks.R"),
                    local = e)$value
    }, silent = TRUE)
    res
  })
  output$tbl_calib <- renderDT({
    r <- calib()
    if (is.null(r)) return(datatable(data.frame(
      Message = "Press 'Run calibration checks' (takes about a minute)."),
      rownames = FALSE, options = list(dom = "t")))
    datatable(r[, c("id", "check", "model", "target", "result", "kind")],
              rownames = FALSE, options = list(pageLength = 25))
  })
}

shinyApp(ui, server)
