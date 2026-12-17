## =============================================================================
##  Shiny dashboard for the Diabetes Insipidus (AVP-D / AVP-R) QSP model v2.0
##
##  8 tabs: Patient profile · Disease severity · Desmopressin PK · AQP2/V2R PD ·
##          Electrolytes & osmolality · Urine & thirst endpoints ·
##          Scenario comparison · Biomarkers & safety
##
##  There is exactly ONE set of equations in this repository: this app sources
##  di_mrgsolve_model.R and simulates with it. (v1 sourced the model inside a
##  function with local = TRUE, so nothing it defined ever reached the app, and
##  it then built a patient-specific model object that it threw away before
##  simulating the library defaults.)
##
##  Run from the repository root or from this directory:
##    shiny::runApp("diabetes-insipidus/di_shiny_app.R")
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(ggplot2)
})

## --- load the model into THIS environment (not a function-local one) --------
.di_file <- "di_mrgsolve_model.R"
if (!file.exists(.di_file)) .di_file <- file.path("diabetes-insipidus", .di_file)
if (!file.exists(.di_file))
  stop("di_mrgsolve_model.R not found; run from the repo root or this directory")
source(.di_file)
stopifnot(exists("di_mod"), exists("run_scenario"), exists("di_scenarios"))

pal <- c("#1c7ed6", "#c92a2a", "#2f9e44", "#e67700", "#6741d9", "#0c8599",
         "#fd7e14", "#c2255c", "#495057")

scenario_labels <- c(
  "normal_physiology"                 = "Normal physiology (no DI)",
  "untreated_AVPD"                    = "Untreated complete AVP-D (central DI)",
  "partial_AVPD"                      = "Partial AVP-D (60 % deficiency)",
  "DDAVP_SC_1ug_BID"                  = "DDAVP 1 µg SC q12h",
  "DDAVP_IN_10ug_BID"                 = "DDAVP 10 µg intranasal q12h",
  "DDAVP_PO_200ug_TID"                = "DDAVP 200 µg oral q8h",
  "DDAVP_SL_120ug_TID"                = "DDAVP 120 µg sublingual melt q8h",
  "DDAVP_overdose_polydipsia"         = "DDAVP 4 µg SC q8h + 4 L/d intake (overdose)",
  "untreated_AVPR"                    = "Untreated AVP-R (nephrogenic DI)",
  "AVPR_HCTZ"                         = "AVP-R + hydrochlorothiazide 25 mg/d",
  "AVPR_HCTZ_amiloride"               = "AVP-R + HCTZ 25 mg + amiloride 10 mg/d",
  "AVPR_indomethacin"                 = "AVP-R + indomethacin 50 mg q8h",
  "lithium_induction_2yr"             = "Lithium 20 mmol BID for 2 years",
  "lithium_amiloride_protection_2yr"  = "Lithium 2 yr + amiloride from day 0",
  "lithium_established_NDI"           = "Established lithium NDI, lithium continued",
  "lithium_established_NDI_amiloride" = "Established lithium NDI + amiloride (Batlle design)",
  "tolvaptan_comparator"              = "Tolvaptan 15 mg/d (V2 antagonist control)",
  "primary_polydipsia"                = "Primary polydipsia (+6 L/d intake)",
  "gestational_DI_DDAVP"              = "Gestational DI (vasopressinase) + DDAVP IN",
  "pediatric_DDAVP_SC"                = "Paediatric 20 kg, DDAVP 0.3 µg SC q12h",
  "water_deprivation_test_AVPD"       = "Water deprivation test — AVP-D",
  "water_deprivation_test_AVPR"       = "Water deprivation test — AVP-R",
  "hypertonic_saline_test_AVPD"       = "Hypertonic saline copeptin test — AVP-D",
  "hypertonic_saline_test_polydipsia" = "Hypertonic saline copeptin test — polydipsia"
)
scenario_choices <- setNames(di_scenarios, scenario_labels[di_scenarios])

## scenarios that define their own phenotype: the phenotype sliders are then
## informational only, and the app says so rather than pretending otherwise
fixed_phenotype <- c("normal_physiology", "untreated_AVPD", "partial_AVPD",
                     "untreated_AVPR", "AVPR_HCTZ", "AVPR_HCTZ_amiloride",
                     "AVPR_indomethacin", "lithium_induction_2yr",
                     "lithium_amiloride_protection_2yr",
                     "lithium_established_NDI", "lithium_established_NDI_amiloride",
                     "tolvaptan_comparator", "primary_polydipsia",
                     "gestational_DI_DDAVP", "pediatric_DDAVP_SC",
                     "water_deprivation_test_AVPD", "water_deprivation_test_AVPR",
                     "hypertonic_saline_test_AVPD",
                     "hypertonic_saline_test_polydipsia")

theme_di <- function() theme_minimal(base_size = 13)

line_plot <- function(d, ycol, ylab, title, colour = pal[1], hlines = NULL) {
  g <- ggplot(d, aes(x = .data$time / 24, y = .data[[ycol]])) +
    geom_line(linewidth = 1.1, colour = colour) +
    labs(x = "Time (days)", y = ylab, title = title) +
    theme_di()
  for (h in hlines)
    g <- g + geom_hline(yintercept = h, lty = 2, colour = pal[9])
  g
}

# -----------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Diabetes Insipidus (AVP-D / AVP-R) — QSP Simulator  ·  v2.0"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      tags$h4("Patient profile"),
      numericInput("WT", "Body weight (kg)", 70, 5, 160, 1),
      sliderInput("AGE", "Age (yr)", 0, 90, 40),
      radioButtons("SEX", "Sex", c("Male" = 1, "Female" = 0), inline = TRUE),
      numericInput("eGFR", "eGFR (mL/min/1.73 m²)", 95, 10, 130, 1),
      tags$hr(),
      tags$h4("Scenario"),
      selectInput("scen", NULL, choices = scenario_choices,
                  selected = "DDAVP_SC_1ug_BID"),
      sliderInput("dur", "Simulated duration (days)", 1, 60, 10),
      uiOutput("phenoNote"),
      tags$hr(),
      tags$h4("Phenotype (free-simulation scenarios)"),
      sliderInput("AVP_D_sev", "AVP-D severity (central)", 0, 1, 1, step = 0.05),
      sliderInput("AVP_R_sev", "AVP-R severity (nephrogenic)", 0, 1, 0, step = 0.05),
      sliderInput("PSYCH_drive", "Non-osmotic intake (L/d)", 0, 10, 0, step = 0.5),
      checkboxInput("GEST", "Pregnancy (placental vasopressinase)", FALSE),
      tags$hr(),
      actionButton("run", "Run simulation", class = "btn-primary"),
      tags$p(tags$small("Each run first solves the patient's own untreated
                        steady state, then simulates the scenario from it."))
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("1 · Patient profile",
                 tags$h3("Simulated patient"), tableOutput("profileTbl"),
                 tags$h3("Phenotype"), tableOutput("dxTbl"),
                 tags$h3("Baseline (steady state before the scenario starts)"),
                 tableOutput("baselineTbl")),
        tabPanel("2 · Disease severity",
                 tags$h3("AVP–osmolality response for this patient"),
                 plotOutput("avpOsmPlot", height = "320px"),
                 tags$h3("Predicted steady-state labs vs reference"),
                 tableOutput("sevTbl")),
        tabPanel("3 · Desmopressin PK",
                 plotOutput("ddavpPK", height = "300px"),
                 tags$h3("Exposure summary"), tableOutput("pkTbl"),
                 plotOutput("otherPK", height = "300px")),
        tabPanel("4 · AQP2 / V2R PD",
                 plotOutput("occPlot", height = "260px"),
                 plotOutput("aqp2plot", height = "260px"),
                 plotOutput("medPlot", height = "260px")),
        tabPanel("5 · Electrolytes & osmolality",
                 plotOutput("naPlot", height = "280px"),
                 plotOutput("osmPlot", height = "260px"),
                 plotOutput("tbwPlot", height = "260px")),
        tabPanel("6 · Urine & thirst",
                 plotOutput("uflowPlot", height = "260px"),
                 plotOutput("uosmPlot", height = "260px"),
                 plotOutput("cumPlot", height = "260px"),
                 plotOutput("thirstPlot", height = "260px")),
        tabPanel("7 · Scenario comparison",
                 tags$p("The selected scenario against untreated complete AVP-D
                        and normal physiology, for the same patient."),
                 plotOutput("scenCompare", height = "340px"),
                 tableOutput("scenTbl")),
        tabPanel("8 · Biomarkers & safety",
                 tags$h3("Copeptin"),
                 plotOutput("copPlot", height = "260px"),
                 tags$p("Basal copeptin < 2.6 pmol/L indicates AVP-D; after
                        hypertonic saline, a stimulated copeptin above
                        4.9 pmol/L excludes AVP-D (Fenske 2018)."),
                 tags$h3("Hyponatraemia hazard"),
                 plotOutput("hazPlot", height = "260px"),
                 tableOutput("safetyTbl"))
      )
    )
  )
)

# -----------------------------------------------------------------------------
server <- function(input, output, session) {

  output$phenoNote <- renderUI({
    if (input$scen %in% fixed_phenotype)
      tags$p(tags$small(tags$em("This scenario sets its own phenotype; the
        sliders below are ignored for it. Weight, age, sex and eGFR always
        apply.")), style = "color:#c92a2a")
    else
      tags$p(tags$small(tags$em("The phenotype sliders below drive this
                                scenario.")))
  })

  patient <- reactive({
    p <- list(WT = input$WT, AGE = input$AGE, SEX = as.numeric(input$SEX),
              eGFR = input$eGFR)
    if (!(input$scen %in% fixed_phenotype)) {
      p$AVP_D_sev   <- input$AVP_D_sev
      p$AVP_R_sev   <- input$AVP_R_sev
      p$PSYCH_drive <- input$PSYCH_drive
      p$GEST        <- as.numeric(input$GEST)
    }
    p
  })

  simulate <- eventReactive(input$run, {
    withProgress(message = "Solving baseline and scenario", value = 0.3, {
      r <- run_scenario(input$scen, duration_h = input$dur * 24,
                        delta = max(0.1, input$dur * 24 / 1500),
                        extra_param = patient())
      list(d = as.data.frame(r$sim), mod = r$mod, scen = input$scen)
    })
  }, ignoreNULL = FALSE)

  ref_sims <- eventReactive(input$run, {
    withProgress(message = "Solving reference arms", value = 0.6, {
      base <- list(WT = input$WT, AGE = input$AGE,
                   SEX = as.numeric(input$SEX), eGFR = input$eGFR)
      list(
        avpd = as.data.frame(run_scenario("untreated_AVPD",
                 duration_h = input$dur * 24,
                 delta = max(0.1, input$dur * 24 / 1500),
                 extra_param = base)$sim),
        norm = as.data.frame(run_scenario("normal_physiology",
                 duration_h = input$dur * 24,
                 delta = max(0.1, input$dur * 24 / 1500),
                 extra_param = base)$sim))
    })
  }, ignoreNULL = FALSE)

  dat <- reactive(simulate()$d)

  # ---- Tab 1 ---------------------------------------------------------------
  output$profileTbl <- renderTable({
    data.frame(Variable = c("Weight (kg)", "Age (yr)", "Sex",
                            "eGFR (mL/min/1.73 m²)", "Scenario"),
               Value = c(as.character(input$WT), as.character(input$AGE),
                         ifelse(input$SEX == 1, "Male", "Female"),
                         as.character(input$eGFR),
                         scenario_labels[[simulate()$scen]]))
  })

  output$dxTbl <- renderTable({
    p <- mrgsolve::param(simulate()$mod)
    pl <- as.list(p)
    typ <- if (pl$AVP_D_sev >= 0.9 && pl$AVP_R_sev < 0.3) "Complete AVP-D (central DI)"
           else if (pl$AVP_D_sev > 0.2 && pl$AVP_R_sev < 0.3) "Partial AVP-D"
           else if (pl$AVP_R_sev > 0.5) "AVP-R (nephrogenic DI)"
           else if (pl$PSYCH_drive > 3) "Primary polydipsia"
           else "No AVP disorder"
    data.frame(Phenotype = typ,
               `AVP-D severity` = pl$AVP_D_sev,
               `AVP-R severity` = pl$AVP_R_sev,
               `Non-osmotic intake (L/d)` = pl$PSYCH_drive,
               Gestational = ifelse(pl$GEST == 1, "Yes", "No"),
               check.names = FALSE)
  })

  output$baselineTbl <- renderTable({
    d <- dat()[1, ]
    data.frame(
      Variable = c("Plasma Na+ (mmol/L)", "Plasma osmolality (mOsm/kg)",
                   "Urine osmolality (mOsm/kg)", "Urine output (L/d)",
                   "Water intake (L/d)", "Plasma AVP (pmol/L)",
                   "Copeptin (pmol/L)", "Apical AQP2 (fraction)",
                   "Medullary gradient (fraction)", "Total body water (L)"),
      Value = round(c(d$Plasma_Na, d$Plasma_Osm, d$Uosm_mosm, d$Urine_Lday,
                      d$Drink_Lday, d$AVP_pmolL, d$Copeptin_pmol,
                      d$AQP2_apical, d$MedGrad, d$TBW), 2))
  })

  # ---- Tab 2 ---------------------------------------------------------------
  output$avpOsmPlot <- renderPlot({
    pl  <- as.list(mrgsolve::param(simulate()$mod))
    Posm <- seq(265, 315, 0.5)
    avp <- pmin(pl$AVP_MAX, pmax(0, (Posm - pl$OSM_TH_AVP) * pl$SLOPE_AVP)) *
             (1 - pl$AVP_D_sev) / ifelse(pl$GEST == 1, pl$VPASE_GEST, 1)
    hea <- pmin(pl$AVP_MAX, pmax(0, (Posm - pl$OSM_TH_AVP) * pl$SLOPE_AVP))
    df <- rbind(data.frame(Posm, AVP = hea, who = "Intact axis"),
                data.frame(Posm, AVP = avp, who = "This patient"))
    cur <- dat()[nrow(dat()), ]
    ggplot(df, aes(Posm, AVP, colour = who)) +
      geom_line(linewidth = 1.2) +
      geom_vline(xintercept = pl$OSM_TH_AVP, lty = 2, colour = pal[2]) +
      geom_vline(xintercept = pl$OSM_TH_THIRST, lty = 2, colour = pal[3]) +
      geom_point(data = data.frame(Posm = cur$Plasma_Osm, AVP = cur$AVP_pmolL,
                                   who = "This patient"),
                 size = 3.5) +
      scale_colour_manual(values = c("Intact axis" = pal[9],
                                     "This patient" = pal[1])) +
      annotate("text", pl$OSM_TH_AVP + 0.5, max(hea) * 0.95,
               label = "AVP threshold", hjust = 0, size = 3.5) +
      annotate("text", pl$OSM_TH_THIRST + 0.5, max(hea) * 0.80,
               label = "thirst threshold", hjust = 0, size = 3.5) +
      labs(x = "Plasma osmolality (mOsm/kg)", y = "Plasma AVP (pmol/L)",
           colour = NULL,
           title = "Osmotic AVP response (Robertson slope 0.4 pmol/L per mOsm/kg)",
           subtitle = "point = this patient at the end of the simulation") +
      theme_di()
  })

  output$sevTbl <- renderTable({
    d <- dat()[nrow(dat()), ]
    data.frame(
      Endpoint = c("Plasma Na+ (mmol/L)", "Plasma osmolality (mOsm/kg)",
                   "Urine osmolality (mOsm/kg)", "Urine output (L/d)",
                   "Free water clearance (L/d)", "Copeptin (pmol/L)"),
      Patient = round(c(d$Plasma_Na, d$Plasma_Osm, d$Uosm_mosm,
                        d$Urine_Lday, d$FWC_Lday, d$Copeptin_pmol), 2),
      Reference = c("135 to 145", "275 to 295", "500 to 800 (ad lib)",
                    "1.0 to 2.0", "negative (concentrating)", "2 to 12"))
  })

  # ---- Tab 3 ---------------------------------------------------------------
  output$ddavpPK <- renderPlot({
    d <- dat()
    if (max(d$DDAVP_pgmL) <= 0)
      return(ggplot() + annotate("text", 0, 0,
             label = "No desmopressin in this scenario") + theme_void())
    line_plot(d, "DDAVP_pgmL", "Desmopressin (pg/mL)",
              "Plasma desmopressin", pal[1])
  })

  output$pkTbl <- renderTable({
    d <- dat()
    tr <- function(y, t) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
    data.frame(
      Metric = c("Cmax (pg/mL)", "Cmax (pmol/L)", "AUC (pg·h/mL)",
                 "Peak V2 occupancy", "Trough V2 occupancy (last 24 h)"),
      Value = round(c(max(d$DDAVP_pgmL), max(d$DDAVP_pmolL),
                      tr(d$DDAVP_pgmL, d$time), max(d$V2_occupancy),
                      min(d$V2_occupancy[d$time >= max(d$time) - 24])), 3))
  })

  output$otherPK <- renderPlot({
    d <- dat()
    df <- rbind(
      data.frame(time = d$time, conc = d$HCTZ_ngmL, drug = "HCTZ (ng/mL)"),
      data.frame(time = d$time, conc = d$Tolv_ngmL, drug = "Tolvaptan (ng/mL)"),
      data.frame(time = d$time, conc = d$Li_mmolL * 1000, drug = "Lithium (µmol/L)"))
    df <- df[ave(df$conc, df$drug, FUN = max) > 0, ]
    if (!nrow(df))
      return(ggplot() + annotate("text", 0, 0,
             label = "No concomitant drug in this scenario") + theme_void())
    ggplot(df, aes(time / 24, conc, colour = drug)) +
      geom_line(linewidth = 1.1) +
      scale_colour_manual(values = pal[c(4, 5, 6)]) +
      labs(x = "Time (days)", y = "Concentration", colour = NULL,
           title = "Concomitant drug exposure") + theme_di()
  })

  # ---- Tab 4 ---------------------------------------------------------------
  output$occPlot <- renderPlot(
    line_plot(dat(), "V2_occupancy", "Fraction", "V2 receptor occupancy",
              pal[5], hlines = c(0.5)))
  output$aqp2plot <- renderPlot(
    line_plot(dat(), "AQP2_apical", "Fraction of maximum",
              "Apical AQP2", pal[3]))
  output$medPlot <- renderPlot(
    line_plot(dat(), "MedGrad", "Fraction of normal",
              "Inner-medullary osmotic gradient (washout and recovery)", pal[4]))

  # ---- Tab 5 ---------------------------------------------------------------
  output$naPlot <- renderPlot(
    line_plot(dat(), "Plasma_Na", "mmol/L", "Plasma sodium", pal[2],
              hlines = c(135, 145)))
  output$osmPlot <- renderPlot(
    line_plot(dat(), "Plasma_Osm", "mOsm/kg", "Plasma osmolality", pal[6],
              hlines = c(275, 295)))
  output$tbwPlot <- renderPlot(
    line_plot(dat(), "TBW", "L", "Total body water", pal[7]))

  # ---- Tab 6 ---------------------------------------------------------------
  output$uflowPlot <- renderPlot(
    line_plot(dat(), "Urine_Lday", "L/d", "Urine output", pal[1],
              hlines = c(2.5)))
  output$uosmPlot <- renderPlot(
    line_plot(dat(), "Uosm_mosm", "mOsm/kg", "Urine osmolality", pal[6],
              hlines = c(300)))
  output$cumPlot <- renderPlot({
    d <- dat()
    df <- rbind(data.frame(time = d$time, v = d$CUM_URINE, what = "Cumulative urine (L)"),
                data.frame(time = d$time, v = cumsum(c(0, diff(d$time)) *
                             d$Drink_Lday / 24), what = "Cumulative intake (L)"))
    ggplot(df, aes(time / 24, v, colour = what)) + geom_line(linewidth = 1.1) +
      scale_colour_manual(values = pal[c(1, 3)]) +
      labs(x = "Time (days)", y = "Litres", colour = NULL,
           title = "Cumulative water turnover") + theme_di()
  })
  output$thirstPlot <- renderPlot({
    d <- dat()
    df <- rbind(data.frame(time = d$time, v = d$Drink_Lday, what = "Intake (L/d)"),
                data.frame(time = d$time, v = d$Thirst_score,
                           what = "Thirst drive (mOsm/kg above threshold)"))
    ggplot(df, aes(time / 24, v, colour = what)) + geom_line(linewidth = 1.1) +
      scale_colour_manual(values = pal[c(3, 8)]) +
      labs(x = "Time (days)", y = NULL, colour = NULL,
           title = "Thirst and drinking") + theme_di()
  })

  # ---- Tab 7 ---------------------------------------------------------------
  output$scenCompare <- renderPlot({
    s <- simulate(); r <- ref_sims()
    mk <- function(d, lab) data.frame(time = d$time, Urine = d$Urine_Lday,
                                      Uosm = d$Uosm_mosm, Na = d$Plasma_Na,
                                      arm = lab)
    df <- rbind(mk(s$d, "Selected scenario"),
                mk(r$avpd, "Untreated AVP-D"),
                mk(r$norm, "Normal physiology"))
    long <- rbind(
      data.frame(time = df$time, arm = df$arm, v = df$Urine, what = "Urine (L/d)"),
      data.frame(time = df$time, arm = df$arm, v = df$Uosm,  what = "Uosm (mOsm/kg)"),
      data.frame(time = df$time, arm = df$arm, v = df$Na,    what = "Plasma Na+ (mmol/L)"))
    ggplot(long, aes(time / 24, v, colour = arm)) +
      geom_line(linewidth = 1.05) +
      facet_wrap(~what, scales = "free_y", ncol = 1) +
      scale_colour_manual(values = c("Selected scenario" = pal[1],
                                     "Untreated AVP-D" = pal[2],
                                     "Normal physiology" = pal[3])) +
      labs(x = "Time (days)", y = NULL, colour = NULL) + theme_di()
  })

  output$scenTbl <- renderTable({
    s <- simulate(); r <- ref_sims()
    f <- function(d) c(d$Urine_Lday[nrow(d)], d$Uosm_mosm[nrow(d)],
                       d$Plasma_Na[nrow(d)], d$CUM_URINE[nrow(d)],
                       d$Copeptin_pmol[nrow(d)])
    out <- data.frame(Endpoint = c("Urine (L/d)", "Uosm (mOsm/kg)",
                                   "Plasma Na+ (mmol/L)", "Cumulative urine (L)",
                                   "Copeptin (pmol/L)"),
                      Scenario = round(f(s$d), 2),
                      `Untreated AVP-D` = round(f(r$avpd), 2),
                      `Normal` = round(f(r$norm), 2), check.names = FALSE)
    out
  })

  # ---- Tab 8 ---------------------------------------------------------------
  output$copPlot <- renderPlot(
    line_plot(dat(), "Copeptin_pmol", "pmol/L",
              "Plasma copeptin (dashed: 2.6 basal and 4.9 stimulated cut-offs)",
              pal[5], hlines = c(2.6, 4.9)))
  output$hazPlot <- renderPlot(
    line_plot(dat(), "CUM_HAZ", "Arbitrary units",
              "Cumulative hyponatraemia hazard (accrues below Na+ 130)", pal[2]))
  output$safetyTbl <- renderTable({
    d <- dat()
    data.frame(
      Metric = c("Minimum plasma Na+ (mmol/L)", "Maximum plasma Na+ (mmol/L)",
                 "Hours below Na+ 130", "Cumulative hazard",
                 "Maximum 24 h Na+ change (mmol/L)"),
      Value = round(c(min(d$Plasma_Na), max(d$Plasma_Na),
                      sum(diff(d$time) * (head(d$Plasma_Na, -1) < 130)),
                      d$CUM_HAZ[nrow(d)],
                      if (max(d$time) >= 24)
                        max(abs(sapply(which(d$time >= 24), function(i)
                          d$Plasma_Na[i] -
                            d$Plasma_Na[which.min(abs(d$time - (d$time[i] - 24)))])))
                      else NA_real_), 2))
  })
}

shinyApp(ui, server)
