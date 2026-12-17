## =============================================================================
## Cytokine Release Syndrome (CRS) QSP dashboard — v2 · 2026-12-17
## =============================================================================
## Run with:  shiny::runApp("crs_shiny_app.R")
##
## The app SOURCES crs_mrgsolve_model.R.  It does not carry its own copy of the
## model (the v1 app did, and the two copies had drifted apart — both were
## broken).  Every number on every tab comes from the same compiled model that
## crs_checks.R validates.
## =============================================================================

library(shiny)

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
if (!file.exists(file.path(app_dir, "crs_mrgsolve_model.R"))) app_dir <- "."
source(file.path(app_dir, "crs_mrgsolve_model.R"), local = FALSE)

PAL <- c("Supportive care only"                     = "#c62828",
         "Tocilizumab (grade 2)"                    = "#1565c0",
         "Tocilizumab + dexamethasone (grade 3)"    = "#2e7d32",
         "Ruxolitinib + dexamethasone (refractory)" = "#ef6c00",
         "Anakinra + dexamethasone (IEC-HS)"        = "#6a1b9a",
         "Siltuximab (tocilizumab-refractory)"      = "#00838f",
         "Early pre-emptive tocilizumab (day 1)"    = "#ad1457")

GRADE_COL <- c("0" = "#a5d6a7", "1" = "#fff176", "2" = "#ffb74d",
               "3" = "#ef5350", "4" = "#b71c1c")

# ---- small base-graphics helpers (no ggplot dependency) ---------------------
panel <- function(x, y, col, xlab, ylab, main, ylim = NULL, lwd = 2.4,
                  hline = NULL, hcol = "#9e9e9e", hlab = NULL, log = "") {
  if (is.null(ylim)) ylim <- range(c(y, hline), na.rm = TRUE)
  plot(x, y, type = "n", xlab = xlab, ylab = ylab, main = main,
       ylim = ylim, bty = "l", las = 1, cex.main = 1.05, log = log)
  grid(col = "#e0e0e0", lty = 1)
  if (!is.null(hline)) {
    abline(h = hline, col = hcol, lty = 2)
    if (!is.null(hlab)) mtext(hlab, side = 4, at = hline, las = 1,
                              cex = 0.65, col = hcol, line = 0.2)
  }
  lines(x, y, col = col, lwd = lwd)
}

multi <- function(df, var, main, ylab, log = "", hline = NULL, hlab = NULL) {
  sc <- unique(df$scenario)
  yl <- range(c(df[[var]], hline), na.rm = TRUE)
  if (log == "y") yl[1] <- max(yl[1], min(df[[var]][df[[var]] > 0], na.rm = TRUE))
  plot(NA, xlim = range(df$time), ylim = yl, xlab = "Day after infusion",
       ylab = ylab, main = main, bty = "l", las = 1, log = log, cex.main = 1.05)
  grid(col = "#e0e0e0", lty = 1)
  if (!is.null(hline)) {
    abline(h = hline, col = "#9e9e9e", lty = 2)
    if (!is.null(hlab)) mtext(hlab, side = 4, at = hline, las = 1,
                              cex = 0.65, col = "#9e9e9e", line = 0.2)
  }
  for (s in sc) {
    d <- df[df$scenario == s, ]
    lines(d$time, d[[var]], col = PAL[[s]], lwd = 2.4)
  }
  legend("topright", legend = sc, col = unname(PAL[sc]), lwd = 2.4,
         bty = "n", cex = 0.72)
}

grade_strip <- function(d, main = "ASTCT CRS grade") {
  plot(NA, xlim = range(d$time), ylim = c(-0.3, 4.4), xlab = "Day after infusion",
       ylab = "ASTCT grade", main = main, bty = "l", las = 1, yaxt = "n")
  axis(2, 0:4, las = 1)
  dt <- c(diff(d$time), 0)
  rect(d$time, -0.3, d$time + dt, d$CRS_grade,
       col = GRADE_COL[as.character(d$CRS_grade)], border = NA)
  lines(d$time, d$CRS_grade, lwd = 2, col = "#37474f")
  legend("topright", legend = paste("grade", 0:4), fill = GRADE_COL,
         border = NA, bty = "n", cex = 0.75, horiz = TRUE)
}

# =============================================================================
# UI
# =============================================================================
ui <- fluidPage(
  tags$head(tags$style(HTML("
    body { font-family: -apple-system, 'Segoe UI', Roboto, sans-serif; }
    .wellish { background:#f5f7f9; border:1px solid #e0e4e8; border-radius:8px;
               padding:12px 14px; margin-bottom:10px; }
    .kpi { display:inline-block; min-width:140px; margin:4px 10px 4px 0;
           padding:8px 12px; border-radius:8px; background:#eceff1; }
    .kpi b { display:block; font-size:19px; color:#263238; }
    .kpi span { font-size:11px; color:#607d8b; text-transform:uppercase; }
    .note { font-size:12px; color:#546e7a; }
    h4 { margin-top:4px; }
  "))),
  titlePanel("Cytokine Release Syndrome — QSP model (v2)"),
  p(class = "note",
    "35-state mrgsolve model of CRS after CAR-T / bispecific therapy. ",
    "ASTCT 2019 grade is read off simulated temperature, mean arterial pressure ",
    "and oxygen requirement, not from a free-floating severity score. ",
    "Validated 2026-12-17: 88/88 checks pass (52 held out)."),

  sidebarLayout(
    sidebarPanel(
      width = 3,
      div(class = "wellish",
        h4("Patient and product"),
        sliderInput("tb", "Tumour burden index (0-100)", 1, 100, 25, step = 1),
        sliderInput("dose", "Engrafting CAR-T (cells/uL at t=0)",
                    0.05, 1.0, 0.30, step = 0.05),
        sliderInput("rho", "CAR-T expansion capacity (1/day)",
                    1.5, 4.5, 3.10, step = 0.05),
        sliderInput("kmac", "Myeloid activation threshold",
                    0.15, 0.60, 0.30, step = 0.01),
        p(class = "note", "A lower threshold means monocytes ignite more easily ",
          "and is the strongest single driver of severe CRS in this model.")
      ),
      div(class = "wellish",
        h4("Management"),
        selectInput("scn", "Scenario", crs_scenarios, crs_scenarios[2]),
        sliderInput("tstart", "Day CRS-directed therapy starts", 0.5, 7, 3, step = 0.5),
        sliderInput("fluid", "Fluid / vasopressor support (fraction)",
                    0, 0.6, 0.30, step = 0.05),
        sliderInput("end", "Simulation length (days)", 14, 60, 28, step = 1)
      ),
      div(class = "wellish",
        h4("Compare"),
        checkboxGroupInput("cmp", NULL, choices = crs_scenarios,
                           selected = crs_scenarios[c(1, 2, 3)])
      )
    ),

    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs", type = "tabs",

        tabPanel("1. Patient profile", br(),
          uiOutput("kpis"),
          plotOutput("p_strip", height = "230px"),
          br(), tableOutput("t_summary"),
          p(class = "note",
            "ASTCT 2019: grade 1 fever >= 38 C; grade 2 adds fluid-responsive ",
            "hypotension and/or low-flow oxygen; grade 3 adds one vasopressor ",
            "and/or high-flow oxygen; grade 4 adds multiple vasopressors and/or ",
            "positive-pressure ventilation.")),

        tabPanel("2. CAR-T and tumour", br(),
          plotOutput("p_cart", height = "520px"),
          p(class = "note",
            "Expansion is antigen-driven and IL-2-amplified; exhaustion is ",
            "antigen-driven, so the peak falls as the tumour clears. Normal ",
            "B cells are a second CD19 source and their loss is the B-cell aplasia ",
            "that follows a working product.")),

        tabPanel("3. Cytokines", br(),
          plotOutput("p_cyt", height = "560px"),
          p(class = "note",
            "Log scale. T-cell cytokines (IFN-gamma, IL-2, GM-CSF) rise first; ",
            "the myeloid cytokines (IL-6, IL-1 beta, TNF-alpha) follow once the ",
            "monocyte switch is crossed. IL-10 is the counter-regulatory arm.")),

        tabPanel("4. ASTCT physiology", br(),
          plotOutput("p_phys", height = "560px"),
          p(class = "note",
            "These four curves ARE the grade. Note that mean arterial pressure ",
            "falls through a threshold rather than a ramp: compensated shock, ",
            "then decompensation.")),

        tabPanel("5. Biomarkers", br(),
          plotOutput("p_bio", height = "560px"),
          p(class = "note",
            "CRP and ferritin are IL-6- and myeloid-driven acute-phase readouts; ",
            "fibrinogen falls because consumption beats IL-6-driven synthesis. ",
            "sIL-2R alpha is shed by activated T cells and has the longest ",
            "half-life, so it lags.")),

        tabPanel("6. Drug PK and target engagement", br(),
          plotOutput("p_pk", height = "540px"),
          p(class = "note",
            "All PK compartments hold amounts in mg; concentrations are ",
            "amount/volume. Cmax and half-life for all five agents are checked ",
            "against the product labels in crs_checks.R.")),

        tabPanel("7. Scenario comparison", br(),
          plotOutput("p_cmp", height = "540px"),
          br(), tableOutput("t_cmp")),

        tabPanel("8. Virtual population", br(),
          fluidRow(
            column(4, numericInput("n", "Patients", 200, 50, 600, 50)),
            column(4, numericInput("tbmed", "Median tumour burden", 25, 1, 100, 1)),
            column(4, checkboxInput("treat",
                                    "Tocilizumab at grade 2 (as in ZUMA-1)", TRUE))),
          actionButton("go", "Simulate cohort", class = "btn-primary"),
          br(), br(),
          tableOutput("t_pop"),
          plotOutput("p_pop", height = "400px"),
          p(class = "note",
            "Variability is placed on tumour burden, engraftment, expansion ",
            "capacity and the myeloid threshold. Tocilizumab is given at grade 2 ",
            "after a 6 h recognise-order-infuse delay, as ZUMA-1 was managed. ",
            "Four parameters were tuned so that this cohort matches the ZUMA-1 ",
            "any-CRS, grade >= 3, tocilizumab-use and neurotoxicity rates; the ",
            "onset, duration, grade-4 and mortality rows in the table were not ",
            "fitted and come out on their own.")),

        tabPanel("9. Model and validation", br(),
          h4("What this model is"),
          verbatimTextOutput("t_struct"),
          h4("Validation checks"),
          p(class = "note",
            "Produced by crs_checks.R. FIT = the check was used to choose a ",
            "parameter; HELD OUT = it was not."),
          tableOutput("t_checks"))
      )
    )
  )
)

# =============================================================================
# Server
# =============================================================================
server <- function(input, output, session) {

  extra <- reactive(list(CART_DOSE = input$dose, rho_E = input$rho,
                         K_MACsig = input$kmac, f_fluid = input$fluid))

  sim <- reactive({
    crs_simulate(input$scn, TB0 = input$tb, end = input$end, delta = 0.05,
                 t_start = input$tstart, extra_param = extra())
  })

  cmp <- reactive({
    scs <- input$cmp
    if (!length(scs)) scs <- crs_scenarios[1]
    do.call(rbind, lapply(scs, function(s)
      crs_simulate(s, TB0 = input$tb, end = input$end, delta = 0.05,
                   t_start = input$tstart, extra_param = extra())))
  })

  # ---- tab 1 ----------------------------------------------------------------
  output$kpis <- renderUI({
    s <- crs_summary(sim())
    k <- function(lab, val) div(class = "kpi", tags$b(val), tags$span(lab))
    tagList(
      k("peak ASTCT grade", s$peak_grade),
      k("onset (day)", if (is.na(s$onset_day)) "none" else sprintf("%.1f", s$onset_day)),
      k("duration (day)", sprintf("%.1f", s$duration_day)),
      k("peak temp (C)", sprintf("%.1f", s$peak_temp)),
      k("nadir MAP (mmHg)", sprintf("%.0f", s$nadir_MAP)),
      k("peak IL-6 (pg/mL)", format(round(s$peak_IL6), big.mark = ",")),
      k("peak ICANS grade", s$peak_ICANS),
      k("survival", sprintf("%.1f%%", 100 * s$survival_d28)))
  })

  output$p_strip <- renderPlot(grade_strip(sim()))

  output$t_summary <- renderTable({
    s <- crs_summary(sim())
    data.frame(
      Quantity = c("Peak CAR-T (cells/uL)", "Day of peak CAR-T",
                   "Days at grade >= 2", "Days at grade >= 3",
                   "Peak IFN-gamma (pg/mL)", "Peak CRP (mg/L)",
                   "Peak ferritin (ng/mL)", "Fibrinogen nadir (g/L)",
                   "Tumour burden at end", "Grade-AUC (grade x days)"),
      Value = c(sprintf("%.1f", s$peak_CART), sprintf("%.1f", s$day_peak_CART),
                sprintf("%.1f", s$days_ge2), sprintf("%.1f", s$days_ge3),
                sprintf("%.0f", s$peak_IFNG), sprintf("%.0f", s$peak_CRP),
                format(round(s$peak_ferritin), big.mark = ","),
                sprintf("%.2f", s$nadir_fibrin), sprintf("%.1f", s$tumour_d28),
                sprintf("%.1f", s$auc_grade)))
  }, width = "60%")

  # ---- tab 2 ----------------------------------------------------------------
  output$p_cart <- renderPlot({
    d <- sim(); par(mfrow = c(2, 2), mar = c(4.2, 4.6, 2.6, 2.2))
    panel(d$time, d$CARTe, "#2e7d32", "Day", "cells/uL",
          "Effector CAR-T cells")
    panel(d$time, d$CART_tot, "#1b5e20", "Day", "cells/uL",
          "Total CAR-T (effector + memory + exhausted)")
    panel(d$time, d$TBidx, "#c62828", "Day", "burden index",
          "Tumour burden")
    panel(d$time, d$Bcells, "#1565c0", "Day", "cells/uL",
          "Normal CD19+ B cells (aplasia)")
  })

  # ---- tab 3 ----------------------------------------------------------------
  output$p_cyt <- renderPlot({
    d <- sim(); par(mfrow = c(3, 3), mar = c(4, 4.4, 2.4, 1.6))
    for (v in list(c("IFNG_pg", "IFN-gamma"), c("IL2_pg", "IL-2"),
                   c("GMCSF_pg", "GM-CSF"), c("IL6_pg", "IL-6"),
                   c("IL1B_pg", "IL-1 beta"), c("TNFA_pg", "TNF-alpha"),
                   c("IL10_pg", "IL-10"), c("SIL2R_pg", "sIL-2R alpha"))) {
      panel(d$time, pmax(d[[v[1]]], 1e-2), "#6a1b9a", "Day", "pg/mL", v[2],
            log = "y")
    }
    panel(d$time, d$MACact, "#ad1457", "Day", "fraction",
          "Activated myeloid fraction")
  })

  # ---- tab 4 ----------------------------------------------------------------
  output$p_phys <- renderPlot({
    d <- sim(); par(mfrow = c(2, 2), mar = c(4.2, 4.6, 2.6, 3.2))
    panel(d$time, d$Temp_C, "#e65100", "Day", "deg C", "Core temperature",
          hline = 38, hlab = "38 C")
    panel(d$time, d$MAP_mmHg, "#c62828", "Day", "mmHg",
          "Mean arterial pressure", hline = c(70, 62, 55),
          hlab = NULL)
    panel(d$time, d$O2_req, "#0277bd", "Day", "0-1", "Oxygen requirement",
          hline = c(0.25, 0.40, 0.70))
    grade_strip(d)
  })

  # ---- tab 5 ----------------------------------------------------------------
  output$p_bio <- renderPlot({
    d <- sim(); par(mfrow = c(3, 2), mar = c(4, 4.6, 2.4, 1.6))
    panel(d$time, d$CRP_mgL, "#795548", "Day", "mg/L", "CRP")
    panel(d$time, d$FERR_ngm, "#8d6e63", "Day", "ng/mL", "Ferritin")
    panel(d$time, d$FIB_gL, "#455a64", "Day", "g/L", "Fibrinogen",
          hline = 1.5, hlab = "1.5")
    panel(d$time, d$SIL2R_pg, "#00838f", "Day", "pg/mL", "sIL-2R alpha")
    panel(d$time, d$LEAK, "#00897b", "Day", "0-1", "Capillary leak")
    panel(d$time, d$BBBperm, "#283593", "Day", "0-1",
          "Blood-brain-barrier permeability")
  })

  # ---- tab 6 ----------------------------------------------------------------
  output$p_pk <- renderPlot({
    d <- sim(); par(mfrow = c(2, 3), mar = c(4, 4.6, 2.4, 1.6))
    panel(d$time, d$TOCIc, "#1565c0", "Day", "ug/mL", "Tocilizumab")
    panel(d$time, d$SILTc, "#00838f", "Day", "ug/mL", "Siltuximab")
    panel(d$time, d$DEXc, "#2e7d32", "Day", "ng/mL", "Dexamethasone")
    panel(d$time, d$RUXc, "#ef6c00", "Day", "ng/mL", "Ruxolitinib")
    panel(d$time, d$ANAc, "#6a1b9a", "Day", "ng/mL", "Anakinra")
    p <- as.list(mrgsolve::param(crs_mod))
    occ <- function(c_, e50, emax) emax * c_ / (e50 + c_)
    plot(NA, xlim = range(d$time), ylim = c(0, 1), xlab = "Day",
         ylab = "fractional target engagement", main = "Target engagement",
         bty = "l", las = 1)
    grid(col = "#e0e0e0", lty = 1)
    lines(d$time, occ(d$TOCIc, p$EC50_TOCI, p$Emax_TOCI), col = "#1565c0", lwd = 2.4)
    lines(d$time, occ(d$SILTc, p$EC50_SILT, p$Emax_SILT), col = "#00838f", lwd = 2.4)
    lines(d$time, occ(d$DEXc,  p$EC50_DEX,  1),           col = "#2e7d32", lwd = 2.4)
    lines(d$time, occ(d$RUXc,  p$EC50_RUX,  p$Emax_RUX),  col = "#ef6c00", lwd = 2.4)
    lines(d$time, occ(d$ANAc,  p$EC50_ANA,  p$Emax_ANA),  col = "#6a1b9a", lwd = 2.4)
    legend("topright", c("IL-6R (toci)", "IL-6 (silt)", "GR (dex)",
                         "JAK1/2 (rux)", "IL-1R (ana)"),
           col = c("#1565c0", "#00838f", "#2e7d32", "#ef6c00", "#6a1b9a"),
           lwd = 2.4, bty = "n", cex = 0.75)
  })

  # ---- tab 7 ----------------------------------------------------------------
  output$p_cmp <- renderPlot({
    d <- cmp(); par(mfrow = c(2, 2), mar = c(4.2, 4.6, 2.6, 3.0))
    multi(d, "CRS_grade", "ASTCT CRS grade", "grade")
    multi(d, "Temp_C", "Core temperature", "deg C", hline = 38, hlab = "38 C")
    multi(d, "IL6_pg", "Serum IL-6 (log scale)", "pg/mL", log = "y")
    multi(d, "MAP_mmHg", "Mean arterial pressure", "mmHg", hline = 62)
  })

  output$t_cmp <- renderTable({
    d <- cmp()
    do.call(rbind, lapply(split(d, d$scenario), function(x) {
      s <- crs_summary(x)
      data.frame(Scenario = s$scenario, `Peak grade` = s$peak_grade,
                 `Onset (d)` = round(s$onset_day, 1),
                 `Days >= 2` = round(s$days_ge2, 1),
                 `Days >= 3` = round(s$days_ge3, 1),
                 `Peak temp` = round(s$peak_temp, 1),
                 `Nadir MAP` = round(s$nadir_MAP),
                 `Peak IL-6` = round(s$peak_IL6),
                 `Peak CRP` = round(s$peak_CRP),
                 `ICANS` = s$peak_ICANS,
                 `Survival` = sprintf("%.1f%%", 100 * s$survival_d28),
                 check.names = FALSE)
    }))
  }, width = "100%")

  # ---- tab 8 ----------------------------------------------------------------
  pop <- eventReactive(input$go, {
    withProgress(message = "Simulating cohort", value = 0.5,
                 crs_population(n = input$n, TB_med = input$tbmed,
                                treat = input$treat))
  }, ignoreNULL = FALSE)

  output$t_pop <- renderTable({
    r <- pop()$rates
    data.frame(
      Endpoint = c("Any-grade CRS", "ASTCT grade >= 2", "ASTCT grade >= 3",
                   "ASTCT grade 4", "Any neurologic event",
                   "Neurologic grade >= 3", "Median onset (day)",
                   "Median duration (day)", "CRS-attributable death",
                   "Tocilizumab given"),
      Model = c(sprintf("%.0f%%", 100 * r[["any_CRS"]]),
                sprintf("%.0f%%", 100 * r[["grade_ge2"]]),
                sprintf("%.0f%%", 100 * r[["grade_ge3"]]),
                sprintf("%.0f%%", 100 * r[["grade_4"]]),
                sprintf("%.0f%%", 100 * r[["any_ICANS"]]),
                sprintf("%.0f%%", 100 * r[["ICANS_ge3"]]),
                sprintf("%.1f", r[["median_onset"]]),
                sprintf("%.1f", r[["median_dur"]]),
                sprintf("%.1f%%", 100 * r[["CRS_death"]]),
                sprintf("%.0f%%", 100 * pop()$tocilizumab_used)),
      `ZUMA-1 (Neelapu 2017)` = c("93%", "-", "13%", "3%", "64%", "28%",
                                  "2", "8", "1%", "43%"),
      check.names = FALSE)
  }, width = "80%")

  output$p_pop <- renderPlot({
    d <- pop()$per_patient
    par(mfrow = c(1, 3), mar = c(4.4, 4.6, 3, 1.5))
    barplot(table(factor(d$peak_grade, levels = 0:4)),
            col = GRADE_COL, border = NA, main = "Peak ASTCT CRS grade",
            xlab = "grade", ylab = "patients", las = 1)
    plot(d$TB0, d$peak_grade, pch = 19, col = "#1565c080",
         xlab = "tumour burden index", ylab = "peak CRS grade",
         main = "Tumour burden drives severity", las = 1, bty = "l")
    plot(d$peak_CART, d$peak_IL6, pch = 19, col = "#6a1b9a80", log = "y",
         xlab = "peak CAR-T (cells/uL)", ylab = "peak IL-6 (pg/mL)",
         main = "Expansion drives IL-6", las = 1, bty = "l")
  })

  # ---- tab 9 ----------------------------------------------------------------
  output$t_struct <- renderPrint({
    ss <- check_steady_state()
    cat("ODE states          :", length(mrgsolve::outvars(crs_mod)$cmt), "\n")
    cat("Parameters          :", length(mrgsolve::param(crs_mod)), "\n")
    cat("Treatment scenarios :", length(crs_scenarios), "\n")
    cat("No-CAR-T steady state:", if (ss$ok) "EXACT (drift < 1e-8)" else "DRIFTS",
        "- max CRS grade", ss$max_grade, "\n")
    cat("\nDrugs: tocilizumab (IL-6R), siltuximab (IL-6), dexamethasone (GR),\n")
    cat("       ruxolitinib (JAK1/2), anakinra (IL-1R)\n")
  })

  output$t_checks <- renderTable({
    f <- file.path(app_dir, "crs_check_results.csv")
    if (!file.exists(f)) {
      return(data.frame(Note = "Run `Rscript crs_checks.R` to generate crs_check_results.csv"))
    }
    r <- read.csv(f, stringsAsFactors = FALSE)
    r$pass <- ifelse(r$pass == "TRUE" | r$pass == TRUE, "pass", "FAIL")
    r[, c("id", "kind", "what", "value", "lo", "hi", "pass", "source")]
  }, width = "100%")
}

shinyApp(ui, server)
