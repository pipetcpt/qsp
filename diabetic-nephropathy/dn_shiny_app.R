## =============================================================================
## Diabetic Nephropathy QSP — Interactive Shiny Dashboard
## =============================================================================
## Version 1.1 (2026-12-17) — rebuilt during validation.
##
## The 2026-06 app never started.  Its embedded `$PARAM` block was not
## comma-separated, so `mcode()` threw a parse error at source time; the same
## 19 compartments were declared in both `$CMT` and `$INIT`; compartments were
## listed in `$CAPTURE`; every multi-drug scenario called `ev_c()`, which
## mrgsolve does not export; `shinyjs::click()` was called without shinyjs
## being loaded; and the baseline SBP / HbA1c / potassium inputs were collected
## from the user but never passed to the model, so moving those sliders did
## nothing.  Worst of all it carried a SECOND, separately-edited copy of the
## whole ODE system, which had already drifted from the one in the model file.
##
## v1.1 sources dn_mrgsolve_model.R instead, so there is exactly one model.
##
## Tabs:
##  1. Patient Profile     — baseline state, KDIGO staging, drug doses
##  2. Drug PK             — concentration-time and target-engagement profiles
##  3. PD / Biomarkers     — AT1, P_glo, ROS, inflammation, TGF-beta, ECM,
##                           podocytes, fibrosis
##  4. Clinical Endpoints  — eGFR, UACR, SBP, HbA1c, potassium, CKD stage
##  5. Scenario Comparison — endpoint table, forest plots, CSV download
##  6. eGFR Slope & ESKD   — acute dip, chronic slope, time to eGFR < 15
##  7. Trial Anchors       — dn_validation() against the published trials
##
## Launch:  shiny::runApp("dn_shiny_app.R")
## =============================================================================

library(shiny)
library(shinydashboard)
library(dplyr)
library(ggplot2)
library(tidyr)
library(DT)
library(plotly)

## One model, one definition: suppress the model file's demo block and source it
Sys.setenv(DN_RUN = "0")
source("dn_mrgsolve_model.R", chdir = TRUE)

SCEN_CHOICES <- setNames(dn_scenarios, unname(dn_labels[dn_scenarios]))

PAL <- setNames(
  c("#E53935","#1E88E5","#43A047","#FB8C00","#8E24AA","#00897B","#6D4C41","#C2185B"),
  dn_scenarios)

ckd_stage_label <- function(g)
  ifelse(g >= 90, "G1", ifelse(g >= 60, "G2", ifelse(g >= 45, "G3a",
    ifelse(g >= 30, "G3b", ifelse(g >= 15, "G4", "G5")))))

acr_label <- function(u)
  ifelse(u < 30, "A1 (normal/mild)", ifelse(u < 300, "A2 (moderate)", "A3 (severe)"))

kdigo_risk <- function(g, u) {
  gi <- if (g >= 90) 1 else if (g >= 60) 2 else if (g >= 45) 3 else if (g >= 30) 4 else if (g >= 15) 5 else 6
  ai <- if (u < 30) 1 else if (u < 300) 2 else 3
  m <- matrix(c("Low","Moderate","High",
                "Low","Moderate","High",
                "Moderate","High","Very high",
                "High","Very high","Very high",
                "Very high","Very high","Very high",
                "Very high","Very high","Very high"),
              nrow = 6, byrow = TRUE)
  m[gi, ai]
}

## -----------------------------------------------------------------------------
## UI
## -----------------------------------------------------------------------------
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "Diabetic Nephropathy QSP v1.1", titleWidth = 320),

  dashboardSidebar(
    width = 300,
    sidebarMenu(
      id = "tabs",
      menuItem("Patient profile",     tabName = "tab_patient",   icon = icon("user")),
      menuItem("Drug PK",             tabName = "tab_pk",        icon = icon("pills")),
      menuItem("PD / biomarkers",     tabName = "tab_pd",        icon = icon("dna")),
      menuItem("Clinical endpoints",  tabName = "tab_endpoints", icon = icon("chart-line")),
      menuItem("Scenario comparison", tabName = "tab_compare",   icon = icon("scale-balanced")),
      menuItem("eGFR slope & ESKD",   tabName = "tab_slope",     icon = icon("gauge-high")),
      menuItem("Trial anchors",       tabName = "tab_valid",     icon = icon("clipboard-check"))
    ),
    hr(),
    div(style = "padding: 0 15px;",
      h5("Simulation", style = "color:#b8c7ce;"),
      sliderInput("sim_years", "Horizon (years)", 1, 10, 3, step = 0.5),
      checkboxGroupInput("scens", "Scenarios",
                         choices  = SCEN_CHOICES,
                         selected = c("S0","S1","S3","S4","S5","S7")),
      actionButton("run_btn", "Run simulation",
                   class = "btn-primary btn-block", icon = icon("play"))
    )
  ),

  dashboardBody(
    tags$head(tags$style(HTML("
      .content-wrapper { background:#f4f6f9; }
      .box { border-radius:8px; box-shadow:0 1px 4px rgba(0,0,0,.12); }
      .small-note { font-size:12px; color:#777; }
    "))),

    tabItems(

      ## -------------------------------------------------- 1. patient -------
      tabItem("tab_patient",
        fluidRow(
          box(title = "Baseline patient state", width = 4, status = "primary",
              solidHeader = TRUE,
              numericInput("pt_age",   "Age (years)", 60, 30, 85),
              selectInput ("pt_sex",   "Sex", c("Male","Female")),
              numericInput("pt_dmdur", "Diabetes duration (years)", 12, 1, 40),
              numericInput("pt_GFR",   "Baseline eGFR (mL/min/1.73m2)", 55, 10, 120),
              numericInput("pt_UACR",  "Baseline UACR (mg/g)", 300, 5, 5000),
              numericInput("pt_BG",    "Fasting glucose (mmol/L)", 8.5, 4.5, 20, step = 0.1),
              numericInput("pt_HbA1c", "HbA1c (%)", 8.2, 5, 14, step = 0.1),
              numericInput("pt_SBP",   "Systolic BP (mmHg)", 145, 95, 200),
              numericInput("pt_K",     "Serum potassium (mEq/L)", 4.4, 3.0, 5.5, step = 0.1),
              p(class = "small-note",
                "Every field here is passed to the model as a parameter. ",
                "In the 2026-06 app the BP, HbA1c and potassium fields were inert.")
          ),
          box(title = "Drug doses", width = 4, status = "warning", solidHeader = TRUE,
              numericInput("dose_acei",  "ACEi — enalapril (mg BID)", 10, 0, 40),
              numericInput("dose_arb",   "ARB — losartan (mg QD)", 100, 0, 200),
              numericInput("dose_sglt2", "SGLT2i — empagliflozin (mg QD)", 25, 0, 50),
              numericInput("dose_fine",  "Finerenone (mg QD)", 20, 0, 40),
              hr(),
              p(class = "small-note",
                "Time unit is days; BID is ii = 0.5 and QD is ii = 1. ",
                "The 2026-06 model integrated hour-scale PK on a day axis, so ",
                "its 'BID' regimen dosed once every twelve days.")
          ),
          box(title = "KDIGO classification at baseline", width = 4, status = "info",
              solidHeader = TRUE,
              valueBoxOutput("vb_gfr",  width = 12),
              valueBoxOutput("vb_uacr", width = 12),
              valueBoxOutput("vb_risk", width = 12),
              plotOutput("plot_profile", height = "230px")
          )
        ),
        fluidRow(
          box(title = "Model structure", width = 12, status = "success", solidHeader = TRUE,
              HTML("
<table class='table table-bordered table-sm' style='font-size:13px;'>
<thead><tr><th>Block</th><th>States</th><th>What drives it</th></tr></thead>
<tbody>
<tr><td><b>PK</b></td><td>GI + central + effect site &times; 4 drugs (12)</td>
    <td>first-order oral absorption, linear elimination, k<sub>eo</sub> effect site</td></tr>
<tr><td><b>Metabolic</b></td><td>glucose, HbA1c, AGE (3)</td>
    <td>SGLT2i lowers FPG; AGE accumulates over years and is the engine of progression</td></tr>
<tr><td><b>RAAS / haemodynamic</b></td><td>AngII, P<sub>glo</sub> (algebraic) (1)</td>
    <td>ACEi lowers AngII (ACE escape capped); ARB raises AngII but blocks AT1; SGLT2i restores tubuloglomerular feedback</td></tr>
<tr><td><b>Injury</b></td><td>ROS, inflammation, TGF-&beta;, ECM, podocytes, tubules, fibrosis (7)</td>
    <td>glycaemia, AGE, AT1 signal; finerenone suppresses inflammation and fibrosis</td></tr>
<tr><td><b>Outcomes</b></td><td>UACR, structural GFR, haemodynamic GFR offset, SBP, K<sup>+</sup> (5)</td>
    <td>eGFR = structural + haemodynamic, which is what produces the acute dip then the flatter chronic slope</td></tr>
</tbody></table>"))
        )
      ),

      ## -------------------------------------------------- 2. PK ------------
      tabItem("tab_pk",
        fluidRow(
          box(title = "PK settings", width = 3, status = "primary", solidHeader = TRUE,
              selectInput("pk_drug", "Drug",
                          c("ACEi (enalaprilat)" = "acei",
                            "ARB (EXP3174)"      = "arb",
                            "SGLT2i (empagliflozin)" = "sglt2",
                            "Finerenone"         = "fine")),
              numericInput("pk_days", "Days to simulate", 5, 1, 14),
              p(class = "small-note",
                "Enalapril is given BID, the other three QD. Concentrations are ",
                "of the species that carries the effect (enalaprilat, EXP3174).")
          ),
          box(title = "Plasma concentration-time", width = 9, status = "info",
              solidHeader = TRUE, plotlyOutput("plot_pk_ct", height = "360px"))
        ),
        fluidRow(
          box(title = "Steady-state exposure (last dosing interval)", width = 5,
              status = "success", solidHeader = TRUE, DTOutput("tbl_pk_ss")),
          box(title = "Target engagement (%)", width = 7, status = "warning",
              solidHeader = TRUE, plotlyOutput("plot_pk_eff", height = "300px"))
        )
      ),

      ## -------------------------------------------------- 3. PD ------------
      tabItem("tab_pd",
        fluidRow(
          valueBoxOutput("vb_tgf", 3), valueBoxOutput("vb_inf", 3),
          valueBoxOutput("vb_pod", 3), valueBoxOutput("vb_fib", 3)
        ),
        fluidRow(
          box(title = "AT1 receptor signal", width = 6, status = "danger",
              solidHeader = TRUE, plotlyOutput("p_at1", height = "270px")),
          box(title = "Intraglomerular pressure", width = 6, status = "danger",
              solidHeader = TRUE, plotlyOutput("p_pglo", height = "270px"))
        ),
        fluidRow(
          box(title = "Oxidative stress", width = 6, status = "warning",
              solidHeader = TRUE, plotlyOutput("p_ros", height = "270px")),
          box(title = "Renal inflammation", width = 6, status = "warning",
              solidHeader = TRUE, plotlyOutput("p_inf", height = "270px"))
        ),
        fluidRow(
          box(title = "TGF-beta1", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_tgf", height = "270px")),
          box(title = "Mesangial ECM", width = 6, status = "primary",
              solidHeader = TRUE, plotlyOutput("p_ecm", height = "270px"))
        ),
        fluidRow(
          box(title = "Podocyte density", width = 6, status = "success",
              solidHeader = TRUE, plotlyOutput("p_pod", height = "270px")),
          box(title = "Interstitial fibrosis", width = 6, status = "info",
              solidHeader = TRUE, plotlyOutput("p_fib", height = "270px"))
        )
      ),

      ## -------------------------------------------------- 4. endpoints -----
      tabItem("tab_endpoints",
        fluidRow(
          box(title = "eGFR", width = 6, status = "primary", solidHeader = TRUE,
              plotlyOutput("p_egfr", height = "340px")),
          box(title = "UACR (log scale)", width = 6, status = "warning",
              solidHeader = TRUE, plotlyOutput("p_uacr", height = "340px"))
        ),
        fluidRow(
          box(title = "Systolic blood pressure", width = 4, status = "danger",
              solidHeader = TRUE, plotlyOutput("p_sbp", height = "260px")),
          box(title = "HbA1c", width = 4, status = "success", solidHeader = TRUE,
              plotlyOutput("p_hba1c", height = "260px")),
          box(title = "Serum potassium", width = 4, status = "info",
              solidHeader = TRUE, plotlyOutput("p_k", height = "260px"))
        ),
        fluidRow(
          box(title = "KDIGO G stage over time", width = 12, status = "info",
              solidHeader = TRUE, plotlyOutput("p_ckd", height = "280px"))
        )
      ),

      ## -------------------------------------------------- 5. compare -------
      tabItem("tab_compare",
        fluidRow(
          box(title = "Outcomes at the simulation horizon", width = 12,
              status = "primary", solidHeader = TRUE,
              DTOutput("tbl_compare"), br(),
              downloadButton("dl_compare", "Download CSV"))
        ),
        fluidRow(
          box(title = "eGFR change from baseline", width = 6, status = "success",
              solidHeader = TRUE, plotlyOutput("p_forest_gfr", height = "330px")),
          box(title = "UACR change from baseline (%)", width = 6, status = "warning",
              solidHeader = TRUE, plotlyOutput("p_forest_uacr", height = "330px"))
        )
      ),

      ## -------------------------------------------------- 6. slope ---------
      tabItem("tab_slope",
        fluidRow(
          box(title = "eGFR slope decomposition", width = 12, status = "primary",
              solidHeader = TRUE,
              p(class = "small-note",
                "Total slope is fitted over the whole horizon; chronic slope ",
                "from day 90, after the haemodynamic dip has settled. The gap ",
                "between them is the acute dip, which is a real feature of ",
                "RAASi and SGLT2i and not a loss of kidney tissue."),
              DTOutput("tbl_slope"))
        ),
        fluidRow(
          box(title = "Total vs chronic slope", width = 6, status = "info",
              solidHeader = TRUE, plotlyOutput("p_slope", height = "330px")),
          box(title = "Trajectory toward the ESKD threshold", width = 6,
              status = "danger", solidHeader = TRUE,
              plotlyOutput("p_eskd", height = "330px"))
        )
      ),

      ## -------------------------------------------------- 7. anchors -------
      tabItem("tab_valid",
        fluidRow(
          box(title = "Calibration anchors — model vs published trials",
              width = 12, status = "primary", solidHeader = TRUE,
              p(class = "small-note",
                "Runs dn_validation() at the model's default patient (eGFR 55, ",
                "UACR 300 mg/g) and 3-year horizon, independently of the ",
                "sidebar settings. Every row names the trial it comes from; ",
                "PMIDs are in dn_references.md."),
              actionButton("run_valid", "Run anchor check", class = "btn-primary",
                           icon = icon("clipboard-check")),
              br(), br(),
              DTOutput("tbl_valid"))
        )
      )
    )
  )
)

## -----------------------------------------------------------------------------
## SERVER
## -----------------------------------------------------------------------------
server <- function(input, output, session) {

  sim_data <- eventReactive(input$run_btn, {
    scens <- input$scens
    if (is.null(scens) || !length(scens)) return(NULL)
    end_days <- round(input$sim_years * 365)

    pov <- list(
      GFR_0      = input$pt_GFR,
      UACR_base  = input$pt_UACR,
      BG_base    = input$pt_BG,
      HbA1c_base = input$pt_HbA1c,
      SBP_base   = input$pt_SBP,
      K_base     = input$pt_K,
      GFR0_ref   = input$pt_GFR    # hyperfiltration reference = this patient
    )

    withProgress(message = "Simulating", value = 0, {
      out <- lapply(seq_along(scens), function(i) {
        incProgress(1 / length(scens), detail = scens[i])
        dn_simulate(scens[i], end_days = end_days, delta = max(1, end_days / 400),
                    param_override = pov,
                    acei_dose = input$dose_acei, arb_dose = input$dose_arb,
                    sglt2_dose = input$dose_sglt2, fine_dose = input$dose_fine)
      })
      bind_rows(out)
    })
  }, ignoreNULL = FALSE)

  ## ---------------------------------------------------- tab 1 -------------
  output$vb_gfr <- renderValueBox({
    g <- input$pt_GFR
    valueBox(paste0(g, " mL/min"), paste("eGFR —", ckd_stage_label(g)),
             icon = icon("droplet"),
             color = if (g >= 60) "green" else if (g >= 30) "yellow" else "red")
  })
  output$vb_uacr <- renderValueBox({
    u <- input$pt_UACR
    valueBox(paste0(u, " mg/g"), paste("UACR —", acr_label(u)),
             icon = icon("flask"),
             color = if (u < 30) "green" else if (u < 300) "yellow" else "red")
  })
  output$vb_risk <- renderValueBox({
    r <- kdigo_risk(input$pt_GFR, input$pt_UACR)
    valueBox(r, "KDIGO risk category", icon = icon("heart-pulse"),
             color = switch(r, "Low" = "green", "Moderate" = "yellow",
                            "High" = "orange", "red"))
  })
  output$plot_profile <- renderPlot({
    df <- data.frame(
      Metric = factor(c("eGFR","UACR","HbA1c","SBP","K+"),
                      levels = c("eGFR","UACR","HbA1c","SBP","K+")),
      Frac = c(input$pt_GFR / 120, min(input$pt_UACR / 3000, 1),
               input$pt_HbA1c / 14, input$pt_SBP / 200, input$pt_K / 6),
      Lab = c(paste0(input$pt_GFR), paste0(input$pt_UACR),
              paste0(input$pt_HbA1c, "%"), paste0(input$pt_SBP),
              paste0(input$pt_K)))
    ggplot(df, aes(Metric, Frac, fill = Metric)) +
      geom_col(width = .65) +
      geom_text(aes(label = Lab), vjust = -0.4, size = 3.6) +
      scale_y_continuous(limits = c(0, 1.15), expand = c(0, 0)) +
      scale_fill_manual(values = c("#1E88E5","#E53935","#FB8C00","#8E24AA","#00897B")) +
      labs(y = "fraction of scale max", x = NULL) +
      theme_minimal(base_size = 11) + theme(legend.position = "none")
  })

  ## ---------------------------------------------------- tab 2 -------------
  pk_data <- reactive({
    d <- input$pk_drug
    dose <- switch(d, acei = input$dose_acei, arb = input$dose_arb,
                   sglt2 = input$dose_sglt2, fine = input$dose_fine)
    if (is.null(dose) || dose <= 0) return(NULL)
    sc <- switch(d, acei = "S1", arb = "S2", sglt2 = "S3", fine = "S5")
    nd <- input$pk_days
    df <- dn_simulate(sc, end_days = nd, delta = 1 / 96,
                      acei_dose = input$dose_acei, arb_dose = input$dose_arb,
                      sglt2_dose = input$dose_sglt2, fine_dose = input$dose_fine)
    df$Cp  <- df[[switch(d, acei = "Cp_acei_ng", arb = "Cp_arb_ng",
                         sglt2 = "Cp_sglt2_ng", fine = "Cp_fine_ng")]]
    df$Eff <- df[[switch(d, acei = "Inh_ACE", arb = "Inh_AT1R",
                         sglt2 = "Inh_SGLT2", fine = "Inh_MR")]]
    df$hours <- df$time * 24
    df
  })

  output$plot_pk_ct <- renderPlotly({
    df <- pk_data()
    if (is.null(df)) return(plotly_empty(type = "scatter", mode = "lines"))
    plot_ly(df, x = ~hours, y = ~Cp, type = "scatter", mode = "lines",
            line = list(color = "#1E88E5", width = 2)) %>%
      layout(xaxis = list(title = "Time (hours)"),
             yaxis = list(title = "Plasma concentration (ng/mL)"))
  })

  output$tbl_pk_ss <- renderDT({
    df <- pk_data()
    if (is.null(df)) return(datatable(data.frame(note = "dose is zero")))
    tau <- if (input$pk_drug == "acei") 0.5 else 1
    last <- df[df$time >= max(df$time) - tau, ]
    ss <- data.frame(
      Metric = c("Cmax (ng/mL)","Cmin (ng/mL)","Cavg (ng/mL)",
                 "AUCtau (ng*h/mL)","mean target engagement (%)"),
      Value = round(c(max(last$Cp), min(last$Cp), mean(last$Cp),
                      mean(last$Cp) * tau * 24, mean(last$Eff)), 2))
    datatable(ss, rownames = FALSE, options = list(dom = "t"))
  })

  output$plot_pk_eff <- renderPlotly({
    df <- pk_data()
    if (is.null(df)) return(plotly_empty(type = "scatter", mode = "lines"))
    plot_ly(df, x = ~hours, y = ~Eff, type = "scatter", mode = "lines",
            line = list(color = "#FB8C00", width = 2)) %>%
      layout(xaxis = list(title = "Time (hours)"),
             yaxis = list(title = "% target engagement", range = c(0, 100)))
  })

  ## ------------------------------------------------ generic line plot -----
  lineplot <- function(col, ytitle, logy = FALSE, hline = NULL) {
    df <- sim_data()
    if (is.null(df)) return(plotly_empty(type = "scatter", mode = "lines"))
    df$val <- df[[col]]
    p <- plot_ly(df, x = ~time_yr, y = ~val, color = ~Scenario,
                 colors = PAL[sort(unique(df$Scenario))],
                 type = "scatter", mode = "lines") %>%
      layout(xaxis = list(title = "Years"),
             yaxis = list(title = ytitle, type = if (logy) "log" else "linear"),
             legend = list(orientation = "h", y = -0.2))
    if (!is.null(hline))
      p <- p %>% add_segments(x = 0, xend = max(df$time_yr),
                              y = hline, yend = hline, inherit = FALSE,
                              line = list(dash = "dash", color = "grey"),
                              showlegend = FALSE)
    p
  }

  output$p_at1   <- renderPlotly(lineplot("AT1_sig", "AT1 signal (AU)"))
  output$p_pglo  <- renderPlotly(lineplot("Pglo_o",  "P_glo (mmHg)"))
  output$p_ros   <- renderPlotly(lineplot("ROS_c",   "ROS (AU)"))
  output$p_inf   <- renderPlotly(lineplot("INF_c",   "inflammation (AU)"))
  output$p_tgf   <- renderPlotly(lineplot("TGF_c",   "TGF-beta (AU)"))
  output$p_ecm   <- renderPlotly(lineplot("ECM_c",   "ECM (AU)"))
  output$p_pod   <- renderPlotly(lineplot("Pod_c",   "podocyte density (AU)"))
  output$p_fib   <- renderPlotly(lineplot("Fib_c",   "cortical fraction"))
  output$p_egfr  <- renderPlotly(lineplot("eGFR",    "eGFR (mL/min/1.73m2)", hline = 15))
  output$p_uacr  <- renderPlotly(lineplot("UACR_o",  "UACR (mg/g)", logy = TRUE, hline = 300))
  output$p_sbp   <- renderPlotly(lineplot("SBP_c",   "SBP (mmHg)", hline = 130))
  output$p_hba1c <- renderPlotly(lineplot("HbA1c",   "HbA1c (%)"))
  output$p_k     <- renderPlotly(lineplot("K_c",     "K+ (mEq/L)", hline = 5.5))
  output$p_ckd   <- renderPlotly(lineplot("CKD_Stage_num", "KDIGO G stage"))

  ## ---------------------------------------------------- PD value boxes ----
  last_of <- function(col) {
    df <- sim_data()
    if (is.null(df)) return(NA_real_)
    sc <- sort(unique(df$Scenario))[1]
    d <- df[df$Scenario == sc, ]
    d[[col]][which.max(d$time)]
  }
  vb <- function(col, label, digits, bad, icon_name, worse_is_high = TRUE) {
    renderValueBox({
      v <- last_of(col)
      col_ok <- if (is.na(v)) "black" else
        if (worse_is_high) { if (v > bad) "red" else "green" } else
                           { if (v < bad) "red" else "green" }
      valueBox(ifelse(is.na(v), "-", round(v, digits)),
               paste0(label, " (first selected scenario, end of horizon)"),
               icon = icon(icon_name), color = col_ok)
    })
  }
  output$vb_tgf <- vb("TGF_c", "TGF-beta",   2, 1.3, "arrow-trend-up")
  output$vb_inf <- vb("INF_c", "Inflammation",2, 1.3, "fire")
  output$vb_pod <- vb("Pod_c", "Podocytes",  3, 0.80, "shield-halved", worse_is_high = FALSE)
  output$vb_fib <- vb("Fib_c", "Fibrosis",   3, 0.25, "layer-group")

  ## ---------------------------------------------------- tab 5 -------------
  compare_tab <- reactive({
    df <- sim_data(); if (is.null(df)) return(NULL)
    df %>% group_by(Scenario, ScenLabel) %>%
      filter(time == max(time)) %>% ungroup() %>%
      transmute(
        Scenario, Regimen = ScenLabel,
        eGFR          = round(eGFR, 1),
        `dGFR`        = round(eGFR - input$pt_GFR, 1),
        UACR          = round(UACR_o, 0),
        `dUACR_pct`   = round((UACR_o - input$pt_UACR) / input$pt_UACR * 100, 1),
        SBP           = round(SBP_c, 1),
        `K`           = round(K_c, 2),
        HbA1c         = round(HbA1c, 2),
        `TGF_beta`    = round(TGF_c, 2),
        Fibrosis      = round(Fib_c, 3),
        Podocytes     = round(Pod_c, 3),
        `CKD_stage`   = CKD_Stage_num
      ) %>% arrange(desc(eGFR))
  })

  output$tbl_compare <- renderDT({
    ct <- compare_tab(); if (is.null(ct)) return(datatable(data.frame()))
    datatable(ct, rownames = FALSE, options = list(scrollX = TRUE, dom = "t",
                                                   pageLength = 10)) %>%
      formatStyle("dGFR", color = styleInterval(c(-5, -0.001),
                                                c("red","orange","green"))) %>%
      formatStyle("dUACR_pct", color = styleInterval(c(-20, 0),
                                                     c("green","orange","red")))
  })

  output$dl_compare <- downloadHandler(
    filename = function() paste0("DN_QSP_v11_comparison_", Sys.Date(), ".csv"),
    content  = function(f) write.csv(compare_tab(), f, row.names = FALSE))

  output$p_forest_gfr <- renderPlotly({
    ct <- compare_tab(); if (is.null(ct)) return(plotly_empty(type = "bar"))
    ct$Regimen <- factor(ct$Regimen, levels = rev(ct$Regimen))
    plot_ly(ct, x = ~dGFR, y = ~Regimen, type = "bar", orientation = "h",
            marker = list(color = unname(PAL[ct$Scenario]))) %>%
      layout(xaxis = list(title = "change in eGFR from baseline (mL/min)"),
             yaxis = list(title = ""), margin = list(l = 230))
  })
  output$p_forest_uacr <- renderPlotly({
    ct <- compare_tab(); if (is.null(ct)) return(plotly_empty(type = "bar"))
    ct$Regimen <- factor(ct$Regimen, levels = rev(ct$Regimen))
    plot_ly(ct, x = ~dUACR_pct, y = ~Regimen, type = "bar", orientation = "h",
            marker = list(color = unname(PAL[ct$Scenario]))) %>%
      layout(xaxis = list(title = "change in UACR from baseline (%)"),
             yaxis = list(title = ""), margin = list(l = 230))
  })

  ## ---------------------------------------------------- tab 6 -------------
  slope_tab <- reactive({
    df <- sim_data(); if (is.null(df)) return(NULL)
    df %>% group_by(Scenario, ScenLabel) %>%
      summarise(
        total_slope   = round(unname(coef(lm(eGFR ~ time_yr))[2]), 2),
        chronic_slope = {
          d <- pick(everything())
          d <- d[d$time >= 90, ]
          if (nrow(d) > 2) round(unname(coef(lm(eGFR ~ time_yr, data = d))[2]), 2)
          else NA_real_
        },
        ## change from baseline at day 90: for a treated arm this is the
        ## haemodynamic dip PLUS 90 days of progression, not the dip alone
        dGFR_d90      = round(eGFR[which.min(abs(time - 90))] - eGFR[which.min(time)], 2),
        final_eGFR    = round(eGFR[which.max(time)], 1),
        yrs_to_ESKD   = {
          d <- pick(everything())
          s <- unname(coef(lm(eGFR ~ time_yr, data = d[d$time >= 90, ]))[2])
          f <- d$eGFR[which.max(d$time)]
          if (is.na(s) || s >= -0.01) Inf else
            round(max(d$time_yr) + (f - 15) / (-s), 1)
        },
        .groups = "drop") %>%
      rename(Regimen = ScenLabel)
  })

  output$tbl_slope <- renderDT({
    st <- slope_tab(); if (is.null(st)) return(datatable(data.frame()))
    datatable(st, rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
  })

  output$p_slope <- renderPlotly({
    st <- slope_tab(); if (is.null(st)) return(plotly_empty(type = "bar"))
    plot_ly(st, x = ~Regimen, y = ~total_slope, type = "bar",
            name = "total", marker = list(color = "#1E88E5")) %>%
      add_trace(y = ~chronic_slope, name = "chronic (from d90)",
                marker = list(color = "#43A047")) %>%
      layout(barmode = "group", xaxis = list(title = "", tickangle = -25),
             yaxis = list(title = "eGFR slope (mL/min/1.73m2 per year)"),
             margin = list(b = 150))
  })

  output$p_eskd <- renderPlotly({
    df <- sim_data(); if (is.null(df)) return(plotly_empty(type = "scatter"))
    plot_ly(df, x = ~time_yr, y = ~eGFR, color = ~Scenario,
            colors = PAL[sort(unique(df$Scenario))],
            type = "scatter", mode = "lines") %>%
      add_segments(x = 0, xend = max(df$time_yr), y = 15, yend = 15,
                   inherit = FALSE, line = list(dash = "dash", color = "red"),
                   showlegend = FALSE) %>%
      layout(xaxis = list(title = "Years"),
             yaxis = list(title = "eGFR (mL/min/1.73m2)"),
             legend = list(orientation = "h", y = -0.2))
  })

  ## ---------------------------------------------------- tab 7 -------------
  valid_res <- eventReactive(input$run_valid, {
    withProgress(message = "Running trial anchors", value = 0.5,
                 dn_validation(verbose = FALSE))
  })

  output$tbl_valid <- renderDT({
    v <- valid_res()
    if (is.null(v)) return(datatable(data.frame()))
    datatable(v, rownames = FALSE, options = list(dom = "t", pageLength = 20,
                                                  scrollX = TRUE)) %>%
      formatStyle("pass", backgroundColor = styleEqual(c(TRUE, FALSE),
                                                       c("#C8E6C9", "#FFCDD2")))
  })
}

shinyApp(ui, server)
