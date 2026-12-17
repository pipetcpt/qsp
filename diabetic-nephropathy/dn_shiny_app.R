## =============================================================================
## Diabetic Nephropathy QSP — Interactive Shiny Dashboard (v1.1)
## =============================================================================
## Tabs:
##  1. Patient Profile      — baseline demographics, KDIGO staging, risk grid
##  2. Drug PK              — plasma / effect-site concentration-time profiles
##  3. PD / Biomarkers      — AngII, TGF-beta, ROS, ECM, podocyte, fibrosis, AGE
##  4. Clinical Endpoints   — eGFR, UACR, CKD stage, albuminuria category
##  5. Scenario Comparison  — endpoint table and forest plots
##  6. GFR Slope & ESKD     — chronic slope, time to eGFR < 15
##  7. Safety               — serum potassium, blood pressure, HbA1c
##  8. Model & Calibration  — structure, trial anchors, known limitations
##
## Run with:  shiny::runApp("dn_shiny_app.R")
##
## IMPORTANT — single source of truth for the model.
## In v1.0 this app carried its own copy of the mrgsolve code, and the copy had
## silently drifted from the model file (the podocyte mechanical-stress term was
## written differently in the two). The app now reads the model text out of
## dn_mrgsolve_model.R, so the dashboard and the model can never disagree again.
## =============================================================================

library(shiny)
library(shinydashboard)
library(mrgsolve)
library(dplyr)
library(ggplot2)
library(tidyr)
library(DT)
library(plotly)
library(scales)

## ---------------------------------------------------------------------------
## Load the model from dn_mrgsolve_model.R
## ---------------------------------------------------------------------------
read_model_code <- function() {
  candidates <- c("dn_mrgsolve_model.R",
                  file.path("diabetic-nephropathy", "dn_mrgsolve_model.R"))
  path <- candidates[file.exists(candidates)][1]
  if (is.na(path)) {
    stop("dn_mrgsolve_model.R not found; run the app from the model directory.")
  }
  src <- readLines(path, warn = FALSE)
  i0 <- grep("^code <- '", src)[1]
  i1 <- grep("^'$", src)
  i1 <- i1[i1 > i0][1]
  if (is.na(i0) || is.na(i1)) stop("could not locate the model block.")
  paste(src[(i0 + 1):(i1 - 1)], collapse = "\n")
}

mod <- mcode("DN_Shiny", read_model_code(), quiet = TRUE)
CMTS <- names(init(mod))
DEPOT <- vapply(c(acei = "GI_acei", arb = "GI_arb",
                  sglt2 = "GI_sglt2", fine = "GI_fine"),
                function(nm) match(nm, CMTS), integer(1))
PAR <- as.list(param(mod))

SCEN <- list(
  "S0: No Treatment"              = c(acei = 0, arb = 0, sglt2 = 0, fine = 0),
  "S1: ACEi"                      = c(acei = 1, arb = 0, sglt2 = 0, fine = 0),
  "S2: ARB"                       = c(acei = 0, arb = 1, sglt2 = 0, fine = 0),
  "S3: SGLT2i"                    = c(acei = 0, arb = 0, sglt2 = 1, fine = 0),
  "S4: ACEi+SGLT2i"               = c(acei = 1, arb = 0, sglt2 = 1, fine = 0),
  "S5: SGLT2i+Fine"               = c(acei = 0, arb = 0, sglt2 = 1, fine = 1),
  "S6: ACEi+SGLT2i+Fine"          = c(acei = 1, arb = 0, sglt2 = 1, fine = 1)
)
PAL <- c("S0: No Treatment"       = "#E53935",
         "S1: ACEi"               = "#1E88E5",
         "S2: ARB"                = "#43A047",
         "S3: SGLT2i"             = "#FB8C00",
         "S4: ACEi+SGLT2i"        = "#8E24AA",
         "S5: SGLT2i+Fine"        = "#00897B",
         "S6: ACEi+SGLT2i+Fine"   = "#F4511E")

## Dosing interval in DAYS (the model time unit): ACEi BID, the rest QD.
II <- c(acei = 0.5, arb = 1, sglt2 = 1, fine = 1)

build_ev <- function(flags, doses, end_days) {
  parts <- list()
  for (d in names(DEPOT)) {
    if (flags[[d]] > 0 && doses[[d]] > 0) {
      amt <- doses[[d]] * as.numeric(PAR[[paste0("F_", d)]])
      parts[[length(parts) + 1]] <- ev(
        amt = amt, cmt = unname(DEPOT[[d]]), ii = II[[d]],
        addl = max(as.integer(ceiling(end_days / II[[d]])) - 1L, 0L), time = 0)
    }
  }
  if (length(parts) == 0) return(ev(time = 0, amt = 0, cmt = 1))
  Reduce(c, parts)   # ev_c() does not exist in mrgsolve 2.x
}

run_sim <- function(which_scen, patient, doses, end_days) {
  m <- param(mod,
             GFR_init   = patient$GFR,
             UACR_init  = patient$UACR,
             BG_init    = patient$BG,
             HbA1c_init = patient$HbA1c,
             K_init     = patient$K,
             SBP_base   = patient$SBP,
             BG_base    = patient$BG,
             HbA1c_base = patient$HbA1c,
             UACR_base  = patient$UACR,
             K_base     = patient$K)
  out <- lapply(which_scen, function(nm) {
    df <- as.data.frame(mrgsim(m, ev = build_ev(SCEN[[nm]], doses, end_days),
                               end = end_days, delta = 7, obsonly = TRUE,
                               maxsteps = 100000))
    df$Scenario <- nm
    df$time_yr  <- df$time / 365
    df
  })
  bind_rows(out)
}

## ---------------------------------------------------------------------------
## UI
## ---------------------------------------------------------------------------
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "Diabetic Nephropathy QSP", titleWidth = 300),

  dashboardSidebar(
    width = 275,
    sidebarMenu(
      id = "tabs",
      menuItem("Patient Profile",    tabName = "tab_patient",   icon = icon("user")),
      menuItem("Drug PK",            tabName = "tab_pk",        icon = icon("pills")),
      menuItem("PD / Biomarkers",    tabName = "tab_pd",        icon = icon("dna")),
      menuItem("Clinical Endpoints", tabName = "tab_endpoints", icon = icon("chart-line")),
      menuItem("Scenario Comparison",tabName = "tab_compare",   icon = icon("scale-balanced")),
      menuItem("GFR Slope & ESKD",   tabName = "tab_slope",     icon = icon("gauge")),
      menuItem("Safety",             tabName = "tab_safety",    icon = icon("triangle-exclamation")),
      menuItem("Model & Calibration",tabName = "tab_model",     icon = icon("book"))
    ),
    hr(),
    h5("Simulation", style = "padding-left:15px;color:#b8c7ce;"),
    sliderInput("sim_years", "Horizon (years)", 1, 6, 3, step = 0.5),
    h5("Scenarios", style = "padding-left:15px;color:#b8c7ce;"),
    checkboxGroupInput("scens", NULL, choices = names(SCEN),
                       selected = c("S0: No Treatment", "S1: ACEi",
                                    "S3: SGLT2i", "S4: ACEi+SGLT2i",
                                    "S5: SGLT2i+Fine", "S6: ACEi+SGLT2i+Fine")),
    actionButton("run_btn", "Run simulation", class = "btn-primary",
                 style = "margin:10px 15px;width:240px;")
  ),

  dashboardBody(
    tags$head(tags$style(HTML("
      .content-wrapper { background:#f4f6f9; }
      .box { border-radius:8px; box-shadow:0 2px 8px rgba(0,0,0,.09); }
      h3 { font-weight:600; }
    "))),
    tabItems(

      ## ---------------------------------------------------------------- 1 ---
      tabItem("tab_patient",
        fluidRow(
          box(title = "Patient baseline", width = 4, status = "primary",
              numericInput("pt_age",  "Age (years)", 60, 30, 85),
              selectInput ("pt_sex",  "Sex", c("Male", "Female")),
              numericInput("pt_dur",  "Diabetes duration (years)", 12, 1, 40),
              numericInput("pt_GFR",  "Baseline eGFR (mL/min/1.73m2)", 55, 10, 120),
              numericInput("pt_UACR", "Baseline UACR (mg/g)", 300, 5, 3500),
              numericInput("pt_BG",   "Fasting glucose (mmol/L)", 8.5, 4, 20, step = .1),
              numericInput("pt_HbA1c","HbA1c (%)", 8.2, 5, 15, step = .1),
              numericInput("pt_SBP",  "Systolic BP (mmHg)", 145, 90, 200),
              numericInput("pt_K",    "Serum potassium (mmol/L)", 4.4, 3, 6, step = .1)),
          box(title = "Drug doses", width = 4, status = "warning",
              numericInput("dose_acei",  "ACEi — enalapril (mg BID)", 10, 0, 40),
              numericInput("dose_arb",   "ARB — losartan (mg QD)", 100, 0, 200),
              numericInput("dose_sglt2", "SGLT2i — empagliflozin (mg QD)", 25, 0, 50),
              numericInput("dose_fine",  "Finerenone (mg QD)", 20, 0, 40),
              helpText("Doses enter a depot compartment after bioavailability ",
                       "F is applied. ACEi is dosed twice daily (ii = 0.5 d).")),
          box(title = "KDIGO classification", width = 4, status = "info",
              valueBoxOutput("vb_gfr",  width = 12),
              valueBoxOutput("vb_uacr", width = 12),
              valueBoxOutput("vb_risk", width = 12))
        ),
        fluidRow(
          box(title = "Baseline risk profile", width = 5, status = "success",
              plotOutput("plot_staging", height = "290px")),
          box(title = "Diabetic nephropathy — mechanisms represented in the model",
              width = 7, status = "success",
              HTML("
<table class='table table-bordered' style='font-size:13px;'>
<thead><tr><th>Pathway</th><th>Model states</th><th>Clinical read-out</th></tr></thead>
<tbody>
<tr><td><b>Haemodynamic</b></td><td>AngII, AT1 signal, Pglo</td>
    <td>Glomerular hypertension, acute eGFR dip</td></tr>
<tr><td><b>Metabolic</b></td><td>BG, HbA1c, AGE</td>
    <td>Glycaemic burden, AGE accumulation</td></tr>
<tr><td><b>Oxidative</b></td><td>ROS</td>
    <td>Nox4-driven amplification of TGF-beta</td></tr>
<tr><td><b>Fibrotic</b></td><td>TGF-beta, ECM, interstitial fibrosis</td>
    <td>Glomerulosclerosis, cortical fibrosis fraction</td></tr>
<tr><td><b>Podocyte</b></td><td>Podocyte density</td>
    <td>Albuminuria (UACR)</td></tr>
<tr><td><b>Tubular</b></td><td>Tubular integrity</td>
    <td>Proteinuric tubular injury, hypoxia</td></tr>
<tr><td><b>Mineralocorticoid</b></td><td>MR blockade, serum K+</td>
    <td>Antifibrotic benefit vs hyperkalaemia</td></tr>
</tbody></table>"))
        )
      ),

      ## ---------------------------------------------------------------- 2 ---
      tabItem("tab_pk",
        fluidRow(
          box(title = "PK settings", width = 3, status = "primary",
              selectInput("pk_drug", "Drug",
                          c("ACEi (enalaprilat)" = "acei",
                            "ARB (EXP3174)"      = "arb",
                            "SGLT2i (empagliflozin)" = "sglt2",
                            "Finerenone"         = "fine")),
              numericInput("pk_dose", "Dose (mg)", 25, 1, 200),
              numericInput("pk_days", "Duration (days)", 5, 1, 14),
              helpText("The dosing interval follows the agent: ACEi twice ",
                       "daily, the others once daily.")),
          box(title = "Concentration-time profile", width = 9, status = "info",
              plotlyOutput("plot_pk_ct", height = "330px"))
        ),
        fluidRow(
          box(title = "Target-site inhibition", width = 6, status = "info",
              plotlyOutput("plot_pk_effect", height = "300px")),
          box(title = "Steady-state exposure (final dosing interval)",
              width = 6, status = "info",
              DTOutput("table_pk_ss"),
              helpText("The model uses one central compartment per agent, ",
                       "fitted to published half-life and AUC. Cmax is ",
                       "therefore lower than the multi-phasic observed Cmax ",
                       "for empagliflozin and finerenone."))
        )
      ),

      ## ---------------------------------------------------------------- 3 ---
      tabItem("tab_pd",
        fluidRow(
          valueBoxOutput("vb_tgf", 3), valueBoxOutput("vb_ros", 3),
          valueBoxOutput("vb_pod", 3), valueBoxOutput("vb_fib", 3)),
        fluidRow(
          box(plotlyOutput("plot_ang2"), width = 6, title = "AngII / AT1 signal"),
          box(plotlyOutput("plot_tgf"),  width = 6, title = "TGF-beta")),
        fluidRow(
          box(plotlyOutput("plot_ros"),  width = 6, title = "Oxidative stress"),
          box(plotlyOutput("plot_ecm"),  width = 6, title = "ECM / glomerulosclerosis")),
        fluidRow(
          box(plotlyOutput("plot_pod"),  width = 6, title = "Podocyte integrity"),
          box(plotlyOutput("plot_fib"),  width = 6, title = "Interstitial fibrosis"))
      ),

      ## ---------------------------------------------------------------- 4 ---
      tabItem("tab_endpoints",
        fluidRow(
          box(plotlyOutput("plot_egfr", height = "340px"), width = 6,
              title = "eGFR (measured, includes the acute haemodynamic dip)"),
          box(plotlyOutput("plot_uacr", height = "340px"), width = 6,
              title = "UACR (log scale)")),
        fluidRow(
          box(plotlyOutput("plot_ckd"),  width = 6, title = "CKD stage"),
          box(plotlyOutput("plot_pglo"), width = 6,
              title = "Intraglomerular pressure"))
      ),

      ## ---------------------------------------------------------------- 5 ---
      tabItem("tab_compare",
        fluidRow(
          box(title = "Endpoints at the simulation horizon", width = 12,
              status = "primary", DTOutput("table_compare"),
              downloadButton("dl_compare", "Download CSV"))),
        fluidRow(
          box(plotlyOutput("plot_forest_gfr"),  width = 6, title = "eGFR at horizon"),
          box(plotlyOutput("plot_forest_uacr"), width = 6, title = "UACR change from baseline"))
      ),

      ## ---------------------------------------------------------------- 6 ---
      tabItem("tab_slope",
        fluidRow(
          box(plotlyOutput("plot_slope"), width = 6,
              title = "Chronic eGFR slope (fitted from day 90)"),
          box(plotlyOutput("plot_eskd"),  width = 6,
              title = "Trajectory against the ESKD threshold")),
        fluidRow(
          box(title = "Slope and time to eGFR < 15", width = 12,
              DTOutput("table_slope"),
              helpText("Chronic slope is fitted from day 90 onwards, after the ",
                       "acute haemodynamic dip has settled — the convention ",
                       "used by CREDENCE, DAPA-CKD and FIDELIO-DKD.")))
      ),

      ## ---------------------------------------------------------------- 7 ---
      tabItem("tab_safety",
        fluidRow(
          box(plotlyOutput("plot_k"), width = 6,
              title = "Serum potassium (hyperkalaemia threshold 5.5 mmol/L)"),
          box(plotlyOutput("plot_sbp"), width = 6, title = "Systolic blood pressure")),
        fluidRow(
          box(plotlyOutput("plot_hba1c"), width = 6, title = "HbA1c"),
          box(title = "Peak serum potassium by scenario", width = 6,
              DTOutput("table_k")))
      ),

      ## ---------------------------------------------------------------- 8 ---
      tabItem("tab_model",
        fluidRow(
          box(title = "Model structure", width = 6, status = "primary",
              DTOutput("table_cmts")),
          box(title = "Calibration anchors", width = 6, status = "info",
              HTML("
<table class='table table-bordered' style='font-size:13px;'>
<thead><tr><th>Quantity</th><th>Observed</th><th>Source</th></tr></thead>
<tbody>
<tr><td>Untreated chronic eGFR slope</td><td>-4 to -6 mL/min/yr</td><td>RENAAL, IDNT placebo arms</td></tr>
<tr><td>ACEi / ARB slope benefit</td><td>+0.8 to +1.3</td><td>RENAAL, IDNT</td></tr>
<tr><td>SGLT2i slope benefit</td><td>+1.5 to +1.7</td><td>CREDENCE, DAPA-CKD</td></tr>
<tr><td>Finerenone slope benefit</td><td>+0.6</td><td>FIDELIO-DKD</td></tr>
<tr><td>ACEi UACR reduction</td><td>-30 to -35 %</td><td>Lewis 1993</td></tr>
<tr><td>ARB UACR reduction</td><td>-35 %</td><td>RENAAL</td></tr>
<tr><td>SGLT2i UACR reduction</td><td>-31 %</td><td>CREDENCE</td></tr>
<tr><td>Finerenone UACR reduction</td><td>-31 %</td><td>FIDELIO-DKD</td></tr>
<tr><td>Finerenone serum K+ change</td><td>+0.23 mmol/L</td><td>FIDELIO-DKD</td></tr>
<tr><td>Empagliflozin HbA1c change</td><td>-0.7 %</td><td>EMPA-REG</td></tr>
</tbody></table>"))),
        fluidRow(
          box(title = "Known limitations", width = 12, status = "warning",
              HTML("
<ul style='font-size:13px;'>
<li>One central PK compartment per agent, fitted to published half-life and
    AUC; simulated Cmax is therefore below the observed multi-phasic Cmax for
    empagliflozin and finerenone.</li>
<li>No hard clinical outcomes (kidney failure, death) and no competing risks —
    only eGFR, albuminuria and the biomarker trajectory.</li>
<li>One deterministic average patient: no inter-individual variability, no
    virtual population, no residual error.</li>
<li>Albuminuria regression below the presenting value is driven by drug effect
    on a steady-state target; genuine remission and relapse are not modelled.</li>
<li>Hyperkalaemia is modelled as a shift in mean serum potassium, not as a
    probability of a discontinuation event.</li>
<li>GLP-1 receptor agonists appear on the mechanistic map but are not
    implemented in the ODE model.</li>
</ul>")))
      )
    )
  )
)

## ---------------------------------------------------------------------------
## SERVER
## ---------------------------------------------------------------------------
server <- function(input, output, session) {

  ## eventReactive with ignoreNULL = FALSE runs once at startup, so the app
  ## opens with a populated simulation. v1.0 instead called shinyjs::click()
  ## from an observer, with shinyjs neither loaded nor listed as a dependency.
  sim_data <- eventReactive(input$run_btn, {
    scens <- input$scens
    if (is.null(scens) || length(scens) == 0) return(NULL)
    patient <- list(GFR = num(input$pt_GFR, 55), UACR = num(input$pt_UACR, 300),
                    BG = num(input$pt_BG, 8.5), HbA1c = num(input$pt_HbA1c, 8.2),
                    SBP = num(input$pt_SBP, 145), K = num(input$pt_K, 4.4))
    doses <- list(acei = num(input$dose_acei, 10), arb = num(input$dose_arb, 100),
                  sglt2 = num(input$dose_sglt2, 25), fine = num(input$dose_fine, 20))
    run_sim(scens, patient, doses, round(num(input$sim_years, 3) * 365))
  }, ignoreNULL = FALSE)

  ## A numericInput returns NULL while the user has the field cleared, which
  ## crashed every value box in v1.0 ("argument is of length zero"). num() falls
  ## back to the field default so the dashboard stays usable mid-edit.
  num <- function(x, default) {
    if (is.null(x) || length(x) != 1 || is.na(x)) default else as.numeric(x)
  }

  cols_for <- function(scs) unname(PAL[scs])

  line_plot <- function(df, yvar, ytitle, log_y = FALSE) {
    if (is.null(df) || !yvar %in% names(df)) return(plotly_empty())
    d <- df[, c("time_yr", "Scenario", yvar)]
    names(d)[3] <- "val"
    plot_ly(d, x = ~time_yr, y = ~val, color = ~Scenario,
            colors = cols_for(unique(d$Scenario)),
            type = "scatter", mode = "lines") %>%
      layout(xaxis = list(title = "Time (years)"),
             yaxis = list(title = ytitle,
                          type = if (log_y) "log" else "linear"),
             legend = list(orientation = "h", y = -0.2))
  }

  ## ---- Tab 1 ----
  output$vb_gfr <- renderValueBox({
    g <- num(input$pt_GFR, 55)
    st <- if (g >= 90) "G1" else if (g >= 60) "G2" else if (g >= 45) "G3a" else
          if (g >= 30) "G3b" else if (g >= 15) "G4" else "G5"
    valueBox(paste0(g, " mL/min"), paste("eGFR —", st),
             icon = icon("droplet"),
             color = if (g >= 60) "green" else if (g >= 30) "yellow" else "red")
  })
  output$vb_uacr <- renderValueBox({
    u <- num(input$pt_UACR, 300)
    ct <- if (u < 30) "A1 (normal)" else if (u < 300) "A2 (moderate)" else "A3 (severe)"
    valueBox(paste0(u, " mg/g"), paste("UACR —", ct), icon = icon("flask"),
             color = if (u < 30) "green" else if (u < 300) "yellow" else "red")
  })
  output$vb_risk <- renderValueBox({
    g <- num(input$pt_GFR, 55); u <- num(input$pt_UACR, 300)
    gi <- if (g >= 90) 1 else if (g >= 60) 2 else if (g >= 45) 3 else
          if (g >= 30) 4 else if (g >= 15) 5 else 6
    ai <- if (u < 30) 1 else if (u < 300) 2 else 3
    sc <- gi + ai
    risk <- if (sc <= 2) "Low" else if (sc <= 4) "Moderate" else
            if (sc <= 6) "High" else "Very high"
    valueBox(risk, "KDIGO risk of progression", icon = icon("heart-pulse"),
             color = switch(risk, Low = "green", Moderate = "yellow",
                            High = "orange", "red"))
  })
  output$plot_staging <- renderPlot({
    df <- data.frame(
      Category = factor(c("eGFR", "UACR", "HbA1c", "SBP"),
                        levels = c("eGFR", "UACR", "HbA1c", "SBP")),
      Value = c(num(input$pt_GFR, 55) / 120, min(num(input$pt_UACR, 300) / 3500, 1),
                num(input$pt_HbA1c, 8.2) / 15, num(input$pt_SBP, 145) / 200),
      Label = c(paste0(num(input$pt_GFR, 55), " mL/min"),
                paste0(num(input$pt_UACR, 300), " mg/g"),
                paste0(num(input$pt_HbA1c, 8.2), " %"),
                paste0(num(input$pt_SBP, 145), " mmHg")))
    ggplot(df, aes(Category, Value, fill = Category)) +
      geom_col(width = .65) +
      geom_text(aes(label = Label), vjust = -0.4, size = 3.6) +
      scale_y_continuous(limits = c(0, 1.12)) +
      scale_fill_manual(values = c(eGFR = "#1E88E5", UACR = "#E53935",
                                   HbA1c = "#FB8C00", SBP = "#8E24AA")) +
      labs(y = "Fraction of scale maximum", x = NULL) +
      theme_minimal(base_size = 12) + theme(legend.position = "none")
  })

  ## ---- Tab 2: PK ----
  pk_data <- reactive({
    d <- input$pk_drug
    if (is.null(d) || !d %in% names(DEPOT)) d <- "acei"
    ii <- II[[d]]
    days <- max(num(input$pk_days, 5), 1)
    amt <- num(input$pk_dose, 25) * as.numeric(PAR[[paste0("F_", d)]])
    e <- ev(amt = amt, cmt = unname(DEPOT[[d]]), ii = ii,
            addl = max(as.integer(ceiling(days / ii)) - 1L, 0L), time = 0)
    df <- as.data.frame(mrgsim(mod, ev = e, end = days, delta = 1 / 96,
                               obsonly = TRUE, maxsteps = 100000))
    df$time_h <- df$time * 24
    df$Cp <- df[[paste0("Cp_", d, "_o")]]
    df$Ce <- df[[paste0("Ce_", d, "_o")]]
    df$Inh <- df[[switch(d, acei = "Inh_ACE", arb = "Inh_AT1R",
                         sglt2 = "Inh_SGLT2", fine = "Inh_MR")]]
    df$ii <- ii
    df
  })

  output$plot_pk_ct <- renderPlotly({
    df <- pk_data(); if (is.null(df)) return(plotly_empty())
    plot_ly(df, x = ~time_h) %>%
      add_lines(y = ~Cp, name = "Plasma", line = list(color = "#1E88E5", width = 2.4)) %>%
      add_lines(y = ~Ce, name = "Effect site",
                line = list(color = "#FB8C00", width = 2, dash = "dash")) %>%
      layout(xaxis = list(title = "Time (h)"),
             yaxis = list(title = "Concentration (ng/mL)"))
  })

  output$plot_pk_effect <- renderPlotly({
    df <- pk_data(); if (is.null(df)) return(plotly_empty())
    plot_ly(df, x = ~time_h, y = ~Inh, type = "scatter", mode = "lines",
            line = list(color = "#43A047", width = 2.4)) %>%
      layout(xaxis = list(title = "Time (h)"),
             yaxis = list(title = "% inhibition", range = c(0, 100)))
  })

  output$table_pk_ss <- renderDT({
    df <- pk_data(); if (is.null(df)) return(datatable(data.frame()))
    last_ii <- max(df$time) - df$ii[1]
    w <- df[df$time >= last_ii, ]
    ss <- data.frame(
      Cmax = round(max(w$Cp), 2), Cmin = round(min(w$Cp), 2),
      Cavg = round(mean(w$Cp), 2),
      `AUCtau` = round(sum(w$Cp) * (1 / 96) * 24, 1),
      `Inhibition max %` = round(max(w$Inh), 1),
      `Inhibition min %` = round(min(w$Inh), 1),
      check.names = FALSE)
    datatable(ss, rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
  })

  ## ---- Tab 3: PD ----
  last_val <- function(var) {
    df <- sim_data()
    if (is.null(df) || !var %in% names(df)) return(NA_real_)
    d <- df[df$Scenario == df$Scenario[1], ]
    d[[var]][nrow(d)]
  }
  vb <- function(var, title, icn, bad, worse_when_high = TRUE, dig = 2) {
    renderValueBox({
      v <- last_val(var)
      hot <- !is.na(v) && (if (worse_when_high) v > bad else v < bad)
      valueBox(if (is.na(v)) "—" else round(v, dig), title,
               icon = icon(icn), color = if (hot) "red" else "green")
    })
  }
  output$vb_tgf <- vb("TGF_cmpt", "TGF-beta (AU)",  "arrow-trend-up", 1.2)
  output$vb_ros <- vb("ROS_cmpt", "Oxidative stress (AU)", "bolt", 1.2)
  output$vb_pod <- vb("Pod_cmpt", "Podocyte integrity (AU)", "shield", 0.75, FALSE, 3)
  output$vb_fib <- vb("Fib_cmpt", "Interstitial fibrosis", "layer-group", 0.30, TRUE, 3)

  output$plot_ang2 <- renderPlotly(line_plot(sim_data(), "AT1_o", "AT1 signal (AU)"))
  output$plot_tgf  <- renderPlotly(line_plot(sim_data(), "TGF_cmpt", "TGF-beta (AU)"))
  output$plot_ros  <- renderPlotly(line_plot(sim_data(), "ROS_cmpt", "ROS (AU)"))
  output$plot_ecm  <- renderPlotly(line_plot(sim_data(), "ECM_cmpt", "ECM (AU)"))
  output$plot_pod  <- renderPlotly(line_plot(sim_data(), "Pod_cmpt", "Podocyte density (AU)"))
  output$plot_fib  <- renderPlotly(line_plot(sim_data(), "Fib_cmpt", "Cortical fibrosis (fraction)"))

  ## ---- Tab 4: endpoints ----
  output$plot_egfr <- renderPlotly(line_plot(sim_data(), "eGFR", "eGFR (mL/min/1.73m2)"))
  output$plot_uacr <- renderPlotly(line_plot(sim_data(), "UACR_o", "UACR (mg/g)", TRUE))
  output$plot_pglo <- renderPlotly(line_plot(sim_data(), "Pglo_o", "Pglo (mmHg)"))
  output$plot_ckd  <- renderPlotly({
    df <- sim_data(); if (is.null(df)) return(plotly_empty())
    plot_ly(df, x = ~time_yr, y = ~CKD_Stage_num, color = ~Scenario,
            colors = cols_for(unique(df$Scenario)),
            type = "scatter", mode = "lines") %>%
      layout(xaxis = list(title = "Time (years)"),
             yaxis = list(title = "CKD stage",
                          tickvals = c(1, 2, 3.1, 3.2, 4, 5),
                          ticktext = c("G1","G2","G3a","G3b","G4","G5")),
             legend = list(orientation = "h", y = -0.2))
  })

  ## ---- Tab 5: comparison ----
  compare_tab <- reactive({
    df <- sim_data(); if (is.null(df)) return(NULL)
    end_t <- max(df$time_yr)
    df %>% filter(abs(time_yr - end_t) < 1e-6) %>%
      group_by(Scenario) %>%
      summarise(`eGFR (mL/min)` = round(mean(eGFR), 1),
                `dGFR`          = round(mean(eGFR) - num(input$pt_GFR, 55), 1),
                `UACR (mg/g)`   = round(mean(UACR_o), 0),
                `dUACR %`       = round(mean(pct_UACR), 1),
                `SBP (mmHg)`    = round(mean(SBP), 1),
                `K+ (mmol/L)`   = round(mean(K_o), 2),
                `HbA1c (%)`     = round(mean(HbA1c_o), 2),
                `TGF-beta`      = round(mean(TGF_cmpt), 2),
                `Fibrosis`      = round(mean(Fib_cmpt), 3),
                `Podocyte`      = round(mean(Pod_cmpt), 3),
                .groups = "drop") %>%
      arrange(desc(`eGFR (mL/min)`))
  })

  output$table_compare <- renderDT({
    ct <- compare_tab(); if (is.null(ct)) return(datatable(data.frame()))
    datatable(ct, rownames = FALSE, options = list(scrollX = TRUE, dom = "t",
                                                   pageLength = 10)) %>%
      formatStyle("dGFR",    color = styleInterval(c(-8, -4), c("red","orange","green"))) %>%
      formatStyle("dUACR %", color = styleInterval(c(-20, 0),  c("green","orange","red"))) %>%
      formatStyle("K+ (mmol/L)", color = styleInterval(5.5, c("black","red")))
  })

  output$dl_compare <- downloadHandler(
    filename = function() paste0("DN_QSP_comparison_", Sys.Date(), ".csv"),
    content  = function(f) {
      ct <- compare_tab()
      write.csv(if (is.null(ct)) data.frame() else ct, f, row.names = FALSE)
    })

  forest <- function(valcol, xtitle, vline = NULL) {
    ct <- compare_tab(); if (is.null(ct)) return(plotly_empty())
    ct <- ct %>% mutate(Scenario = factor(Scenario, levels = rev(Scenario)))
    p <- plot_ly(ct, x = ct[[valcol]], y = ~Scenario, type = "bar",
                 orientation = "h",
                 marker = list(color = cols_for(as.character(ct$Scenario)))) %>%
      layout(xaxis = list(title = xtitle), yaxis = list(title = ""),
             showlegend = FALSE)
    if (!is.null(vline)) {
      p <- p %>% layout(shapes = list(list(
        type = "line", x0 = vline, x1 = vline, y0 = -0.5, y1 = nrow(ct) - 0.5,
        line = list(dash = "dash", color = "red"))))
    }
    p
  }
  output$plot_forest_gfr  <- renderPlotly(
    forest("eGFR (mL/min)", "eGFR (mL/min/1.73m2)", num(input$pt_GFR, 55)))
  output$plot_forest_uacr <- renderPlotly(
    forest("dUACR %", "UACR change from baseline (%)", 0))

  ## ---- Tab 6: slope ----
  slope_tab <- reactive({
    df <- sim_data(); if (is.null(df)) return(NULL)
    df %>% group_by(Scenario) %>%
      summarise(
        `Chronic slope (mL/min/yr)` =
          if (sum(time >= 90) >= 3)
            round(unname(coef(lm(eGFR ~ time_yr, data = pick(everything())
                                 [time >= 90, ]))[2]), 2)
          else NA_real_,
        `Final eGFR` = round(eGFR[which.max(time)], 1),
        `Final UACR` = round(UACR_o[which.max(time)], 0),
        `Years to eGFR<15` =
          if (any(eGFR < 15)) round(min(time_yr[eGFR < 15]), 2) else NA_real_,
        .groups = "drop")
  })

  output$plot_slope <- renderPlotly({
    st <- slope_tab(); if (is.null(st)) return(plotly_empty())
    plot_ly(st, x = ~Scenario, y = st[["Chronic slope (mL/min/yr)"]],
            type = "bar", marker = list(color = cols_for(st$Scenario))) %>%
      layout(yaxis = list(title = "mL/min/1.73m2 per year"),
             xaxis = list(title = ""), showlegend = FALSE)
  })

  output$plot_eskd <- renderPlotly({
    df <- sim_data(); if (is.null(df)) return(plotly_empty())
    line_plot(df, "eGFR", "eGFR (mL/min/1.73m2)") %>%
      layout(shapes = list(list(type = "line", x0 = 0, x1 = max(df$time_yr),
                                y0 = 15, y1 = 15,
                                line = list(dash = "dash", color = "red"))))
  })

  output$table_slope <- renderDT({
    st <- slope_tab(); if (is.null(st)) return(datatable(data.frame()))
    datatable(st, rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
  })

  ## ---- Tab 7: safety ----
  output$plot_k <- renderPlotly({
    df <- sim_data(); if (is.null(df)) return(plotly_empty())
    line_plot(df, "K_o", "Serum potassium (mmol/L)") %>%
      layout(shapes = list(list(type = "line", x0 = 0, x1 = max(df$time_yr),
                                y0 = 5.5, y1 = 5.5,
                                line = list(dash = "dash", color = "red"))))
  })
  output$plot_sbp   <- renderPlotly(line_plot(sim_data(), "SBP", "SBP (mmHg)"))
  output$plot_hba1c <- renderPlotly(line_plot(sim_data(), "HbA1c_o", "HbA1c (%)"))
  output$table_k <- renderDT({
    df <- sim_data(); if (is.null(df)) return(datatable(data.frame()))
    tk <- df %>% group_by(Scenario) %>%
      summarise(`Peak K+` = round(max(K_o), 2),
                `Final K+` = round(K_o[which.max(time)], 2),
                `Above 5.5 mmol/L` = ifelse(any(K_o > 5.5), "yes", "no"),
                .groups = "drop")
    datatable(tk, rownames = FALSE, options = list(dom = "t"))
  })

  ## ---- Tab 8: model ----
  output$table_cmts <- renderDT({
    datatable(data.frame(`#` = seq_along(CMTS), Compartment = CMTS,
                         check.names = FALSE),
              rownames = FALSE,
              options = list(pageLength = 25, dom = "tp", scrollX = TRUE))
  })
}

shinyApp(ui, server)
