# =============================================================================
# Dyslipidemia QSP — Shiny dashboard (v2.0, 2026-12-18)
#
# The app does NOT carry its own copy of the model: it sources
# dyslip_mrgsolve_model.R, so the dashboard, the stand-alone script and the
# validation suite (dyslip_validation_checks.R) all run the same ODEs.
#
# Run:  shiny::runApp("dyslip_shiny_app.R")   (from the dyslipidemia/ folder)
# Packages: shiny, mrgsolve, dplyr, ggplot2, DT
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(ggplot2)
  library(DT)
})

.app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(.app_dir, "dyslip_mrgsolve_model.R"))) .app_dir <- getwd()
source(file.path(.app_dir, "dyslip_mrgsolve_model.R"))  # stand-alone block is skipped when sourced
`%||%` <- function(a, b) if (is.null(a)) b else a
MOD <- dyslip_model()

PAL <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
         "#000000", "#F0E442", "#999999", "#882255", "#44AA99", "#117733")

theme_q <- function() theme_bw(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

# ---- Build a regimen from UI inputs -------------------------------------------
build_regimen <- function(inp) {
  sc <- list()
  if (inp$statin == "Atorvastatin") sc <- c(sc, list(c("atorvastatin", inp$atv_dose)))
  if (inp$statin == "Rosuvastatin") sc <- c(sc, list(c("rosuvastatin", inp$ros_dose)))
  if (isTRUE(inp$eze)) sc <- c(sc, list(c("ezetimibe", 10)))
  if (isTRUE(inp$bemp)) sc <- c(sc, list(c("bempedoic", 180)))
  if (isTRUE(inp$feno)) sc <- c(sc, list(c("fenofibrate", 145)))
  sc <- switch(inp$pcsk9,
    "None" = sc,
    "Evolocumab 140 mg Q2W" = c(sc, list(c("evolocumab_q2w", 140))),
    "Evolocumab 420 mg monthly" = c(sc, list(c("evolocumab_qm", 420))),
    "Alirocumab 75 mg Q2W" = c(sc, list(c("alirocumab_q2w", 75))),
    "Alirocumab 150 mg Q2W" = c(sc, list(c("alirocumab_q2w", 150))),
    "Inclisiran 284 mg (d1, d90, q6m)" = c(sc, list(c("inclisiran", 284))))
  sc
}

regimen_label <- function(sc) {
  if (length(sc) == 0) return("No lipid-lowering therapy")
  paste(vapply(sc, function(d) paste0(d[1], " ", d[2], " mg"), ""), collapse = " + ")
}

pheno_pars <- function(inp) {
  list(LDLR_CAP = inp$ldlr_cap, PCSK9_GOF = inp$pcsk9_gof,
       VLDL_MULT = inp$vldl_mult, LPA_MULT = inp$lpa_mult)
}

simulate <- function(sc, inp, delta = 1) {
  days <- round(inp$years * 365)
  o <- run_scenario(MOD, sc, days = days, pheno = pheno_pars(inp), delta = delta,
                    extra = list(H0 = inp$h0))
  o$years <- o$time / 365
  o
}

kpi_box <- function(title, value, sub = NULL, col = "#0072B2") {
  div(style = paste0("border-left:6px solid ", col,
                     ";padding:8px 12px;margin:4px;background:#f7f9fb;border-radius:4px;"),
      div(style = "font-size:12px;color:#555;", title),
      div(style = "font-size:24px;font-weight:600;", value),
      if (!is.null(sub)) div(style = "font-size:11px;color:#777;", sub))
}

# =============================================================================
ui <- fluidPage(
  titlePanel("Dyslipidemia QSP model v2.0 — LDL-C, PCSK9, Lp(a), plaque and event risk"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("pheno", "Phenotype preset", names(PHENOTYPES)),
      sliderInput("ldlr_cap", "LDLR capacity (1 = normal, FH ~0.5)", 0.2, 1.5, 1, 0.05),
      sliderInput("pcsk9_gof", "PCSK9 activity on LDLR (GOF > 1)", 0.5, 3, 1, 0.1),
      sliderInput("vldl_mult", "Hepatic VLDL secretion (x)", 0.5, 3, 1, 0.1),
      sliderInput("lpa_mult", "Lp(a) production (x)", 0.2, 6, 1, 0.1),
      sliderInput("h0", "MACE hazard at LDL-C 92 mg/dL (per year)", 0.005, 0.10, 0.045, 0.005),
      hr(),
      h4("Treatment"),
      selectInput("statin", "Statin", c("None", "Atorvastatin", "Rosuvastatin"), "Atorvastatin"),
      conditionalPanel("input.statin == 'Atorvastatin'",
        selectInput("atv_dose", "Atorvastatin dose (mg)", c(10, 20, 40, 80), 40)),
      conditionalPanel("input.statin == 'Rosuvastatin'",
        selectInput("ros_dose", "Rosuvastatin dose (mg)", c(5, 10, 20, 40), 20)),
      checkboxInput("eze", "Ezetimibe 10 mg", FALSE),
      checkboxInput("bemp", "Bempedoic acid 180 mg", FALSE),
      checkboxInput("feno", "Fenofibrate 145 mg", FALSE),
      selectInput("pcsk9", "PCSK9-directed therapy",
                  c("None", "Evolocumab 140 mg Q2W", "Evolocumab 420 mg monthly",
                    "Alirocumab 75 mg Q2W", "Alirocumab 150 mg Q2W",
                    "Inclisiran 284 mg (d1, d90, q6m)")),
      sliderInput("years", "Duration (years)", 0.25, 5, 2, 0.25),
      actionButton("run", "Run simulation", class = "btn-primary"),
      helpText("Educational/research model. Not for clinical decisions.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          br(), fluidRow(uiOutput("kpis")),
          h4("Untreated steady state of this patient"),
          tableOutput("t_profile"),
          plotOutput("p_ldl_main", height = 330)),
        tabPanel("2 PK",
          plotOutput("p_pk_oral", height = 330),
          plotOutput("p_pk_bio", height = 330),
          tableOutput("t_pk")),
        tabPanel("3 Lipids (PD)",
          plotOutput("p_lipids", height = 520),
          tableOutput("t_lipids")),
        tabPanel("4 Clinical endpoints",
          plotOutput("p_risk", height = 300),
          plotOutput("p_pav", height = 300),
          tableOutput("t_endp")),
        tabPanel("5 Scenario comparison",
          br(),
          selectInput("cmp_var", "Variable",
                      c("LDL-C" = "LDL", "Non-HDL-C" = "NONHDL", "HDL-C" = "HDL",
                        "Triglycerides" = "TGc", "Free PCSK9 (ng/mL)" = "PCSK9_ng",
                        "Lp(a)" = "LPA", "PAV (%)" = "PAV", "Cumulative MACE risk" = "RISK")),
          actionButton("run_all", "Run all 12 scenarios"),
          plotOutput("p_cmp", height = 420),
          DTOutput("t_cmp")),
        tabPanel("6 Biomarkers & mechanism",
          plotOutput("p_pcsk9", height = 300),
          plotOutput("p_hep", height = 300),
          plotOutput("p_flux", height = 300)),
        tabPanel("7 Model & calibration",
          br(), verbatimTextOutput("model_txt"),
          h4("Calibration targets (see dyslip_validation_checks.R)"),
          DTOutput("t_cal"))
      )
    )
  )
)

# =============================================================================
server <- function(input, output, session) {

  observeEvent(input$pheno, {
    p <- modifyList(list(LDLR_CAP = 1, PCSK9_GOF = 1, VLDL_MULT = 1, LPA_MULT = 1),
                    PHENOTYPES[[input$pheno]])
    updateSliderInput(session, "ldlr_cap", value = p$LDLR_CAP)
    updateSliderInput(session, "pcsk9_gof", value = p$PCSK9_GOF)
    updateSliderInput(session, "vldl_mult", value = p$VLDL_MULT)
    updateSliderInput(session, "lpa_mult", value = p$LPA_MULT)
  })

  inp_snapshot <- function() {
    list(statin = input$statin %||% "None", atv_dose = as.numeric(input$atv_dose %||% 40),
         ros_dose = as.numeric(input$ros_dose %||% 20), eze = input$eze, bemp = input$bemp,
         feno = input$feno, pcsk9 = input$pcsk9 %||% "None", years = input$years %||% 2,
         ldlr_cap = input$ldlr_cap %||% 1, pcsk9_gof = input$pcsk9_gof %||% 1,
         vldl_mult = input$vldl_mult %||% 1, lpa_mult = input$lpa_mult %||% 1,
         h0 = input$h0 %||% 0.045)
  }

  sim <- eventReactive(input$run, {
    inp <- inp_snapshot()
    sc <- build_regimen(inp)
    list(inp = inp, sc = sc, out = simulate(sc, inp),
         base = simulate(list(), inp))
  }, ignoreNULL = FALSE)

  # ---- Tab 1 ----------------------------------------------------------------
  output$kpis <- renderUI({
    s <- sim(); o <- s$out; d <- max(o$time)
    l0 <- o$LDL[1]; l1 <- tail_mean(o, "LDL", d)
    tagList(
      column(3, kpi_box("LDL-C baseline → end (mg/dL)", sprintf("%.0f → %.0f", l0, l1),
                        sprintf("%+.1f %%", 100 * (l1 / l0 - 1)))),
      column(3, kpi_box("Free PCSK9 (ng/mL)", sprintf("%.0f → %.0f", o$PCSK9_ng[1], tail_mean(o, "PCSK9_ng", d)),
                        col = "#D55E00")),
      column(3, kpi_box("Lp(a) (nmol/L)", sprintf("%.0f → %.0f", o$LPA[1], tail_mean(o, "LPA", d)),
                        col = "#CC79A7")),
      column(3, kpi_box(sprintf("MACE risk over %.1f y", s$inp$years),
                        sprintf("%.1f %%", 100 * tail(o$RISK, 1)),
                        sprintf("untreated %.1f %%", 100 * tail(s$base$RISK, 1)), col = "#009E73")))
  })

  output$t_profile <- renderTable({
    b <- sim()$base[1, ]
    data.frame(Quantity = c("LDL-C", "HDL-C", "Triglycerides", "Non-HDL-C", "Total cholesterol",
                            "Friedewald LDL-C", "Free PCSK9", "Lp(a)", "Regimen"),
               Value = c(sprintf("%.0f mg/dL", b$LDL), sprintf("%.0f mg/dL", b$HDL),
                         sprintf("%.0f mg/dL", b$TGc), sprintf("%.0f mg/dL", b$NONHDL),
                         sprintf("%.0f mg/dL", b$TCc), sprintf("%.0f mg/dL", b$LDLF),
                         sprintf("%.0f ng/mL", b$PCSK9_ng), sprintf("%.0f nmol/L", b$LPA),
                         regimen_label(sim()$sc)))
  })

  output$p_ldl_main <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(years = s$out$years, LDL = s$out$LDL, arm = "Treated"),
               data.frame(years = s$base$years, LDL = s$base$LDL, arm = "Untreated"))
    ggplot(d, aes(years, LDL, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(55, 70), linetype = c("dotted", "dashed"), colour = "grey40") +
      scale_colour_manual(values = PAL[c(1, 9)]) +
      labs(x = "Years", y = "LDL-C (mg/dL)", colour = NULL,
           title = "LDL-C (dashed 70, dotted 55 mg/dL = ESC/EAS targets)") + theme_q()
  })

  # ---- Tab 2: PK -------------------------------------------------------------
  pk_sim <- reactive({
    s <- sim(); inp <- s$inp; inp$years <- min(inp$years, 0.25)
    simulate(s$sc, inp, delta = 1 / 24)
  })

  output$p_pk_oral <- renderPlot({
    o <- pk_sim(); o <- o[o$time <= 14, ]
    d <- rbind(data.frame(t = o$time, C = o$CATV, drug = "Atorvastatin (ng/mL)"),
               data.frame(t = o$time, C = o$CROS, drug = "Rosuvastatin (ng/mL)"),
               data.frame(t = o$time, C = o$CEZE, drug = "Total ezetimibe (ng/mL)"),
               data.frame(t = o$time, C = o$CBA, drug = "Bempedoic acid (mg/L)"),
               data.frame(t = o$time, C = o$CFEN, drug = "Fenofibric acid (mg/L)"))
    d <- d[ave(d$C, d$drug, FUN = max) > 0, ]
    if (nrow(d) == 0)
      return(ggplot() + annotate("text", x = 0, y = 0, label = "No oral drug in this regimen") + theme_void())
    ggplot(d, aes(t, C, colour = drug)) + geom_line() + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Day", y = "Plasma concentration", title = "Oral drugs: first 14 days") +
      theme_q() + theme(legend.position = "none")
  })

  output$p_pk_bio <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(t = o$time, v = o$CMAB, what = "Anti-PCSK9 mAb (ug/mL)"),
               data.frame(t = o$time, v = o$INC_LIV, what = "Inclisiran, hepatic RISC-loaded (mg)"))
    ggplot(d, aes(t, v)) + geom_line(colour = PAL[2]) + facet_wrap(~what, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Biologics / siRNA") + theme_q()
  })

  output$t_pk <- renderTable({
    o <- pk_sim(); d <- max(o$time); w <- o$time > d - 7
    data.frame(Drug = c("Atorvastatin", "Rosuvastatin", "Ezetimibe (total)", "Bempedoic acid", "Fenofibric acid", "Anti-PCSK9 mAb"),
               Cmax_last_week = c(max(o$CATV[w]), max(o$CROS[w]), max(o$CEZE[w]), max(o$CBA[w]), max(o$CFEN[w]), max(o$CMAB)),
               Unit = c("ng/mL", "ng/mL", "ng/mL", "mg/L", "mg/L", "ug/mL (max over run)"))
  }, digits = 2)

  # ---- Tab 3: lipids ----------------------------------------------------------
  output$p_lipids <- renderPlot({
    o <- sim()$out
    vars <- c(LDL = "LDL-C", HDL = "HDL-C", TGc = "Triglycerides", NONHDL = "Non-HDL-C",
              VLDL = "VLDL-C", APOB = "ApoB (approx.)")
    d <- do.call(rbind, lapply(names(vars), function(v)
      data.frame(years = o$years, value = o[[v]], var = vars[[v]])))
    ggplot(d, aes(years, value)) + geom_line(colour = PAL[1], linewidth = 0.9) +
      facet_wrap(~var, scales = "free_y", ncol = 3) +
      labs(x = "Years", y = "mg/dL") + theme_q()
  })

  output$t_lipids <- renderTable({
    o <- sim()$out; d <- max(o$time)
    vv <- c("LDL", "HDL", "TGc", "NONHDL", "APOB", "LPA")
    data.frame(Marker = c("LDL-C", "HDL-C", "TG", "Non-HDL-C", "ApoB", "Lp(a)"),
               Baseline = sapply(vv, function(v) o[[v]][1]),
               End = sapply(vv, function(v) tail_mean(o, v, d)),
               Change_pct = sapply(vv, function(v) 100 * (tail_mean(o, v, d) / o[[v]][1] - 1)))
  }, digits = 1)

  # ---- Tab 4: endpoints -------------------------------------------------------
  output$p_risk <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(years = s$out$years, r = 100 * s$out$RISK, arm = "Treated"),
               data.frame(years = s$base$years, r = 100 * s$base$RISK, arm = "Untreated"))
    ggplot(d, aes(years, r, colour = arm)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL[c(3, 9)]) +
      labs(x = "Years", y = "Cumulative MACE (%)", colour = NULL,
           title = "Event risk: CTT 22 % lower hazard per mmol/L, 1-year lag") + theme_q()
  })

  output$p_pav <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(years = s$out$years, p = s$out$PAV - 40, arm = "Treated"),
               data.frame(years = s$base$years, p = s$base$PAV - 40, arm = "Untreated"))
    ggplot(d, aes(years, p, colour = arm)) + geom_line(linewidth = 1) + geom_hline(yintercept = 0) +
      scale_colour_manual(values = PAL[c(4, 9)]) +
      labs(x = "Years", y = "Change in PAV (percentage points)", colour = NULL,
           title = "Coronary percent atheroma volume (IVUS-calibrated)") + theme_q()
  })

  output$t_endp <- renderTable({
    s <- sim(); o <- s$out; b <- s$base; d <- max(o$time)
    l1 <- tail_mean(o, "LDL", d)
    data.frame(Endpoint = c("LDL-C at end (mg/dL)", "LDL-C < 70 mg/dL", "LDL-C < 55 mg/dL",
                            "Cumulative MACE risk, treated", "Cumulative MACE risk, untreated",
                            "Relative risk reduction", "Change in PAV, treated (pp)"),
               Value = c(sprintf("%.0f", l1), ifelse(l1 < 70, "yes", "no"), ifelse(l1 < 55, "yes", "no"),
                         sprintf("%.1f %%", 100 * tail(o$RISK, 1)), sprintf("%.1f %%", 100 * tail(b$RISK, 1)),
                         sprintf("%.0f %%", 100 * (1 - tail(o$CUMH, 1) / tail(b$CUMH, 1))),
                         sprintf("%+.2f", tail(o$PAV, 1) - 40)))
  })

  # ---- Tab 5: scenario comparison ------------------------------------------
  cmp <- eventReactive(input$run_all, {
    inp <- inp_snapshot()
    do.call(rbind, lapply(names(SCENARIOS), function(nm) {
      o <- simulate(SCENARIOS[[nm]], inp, delta = 7)
      o$scenario <- nm; o
    })) %>% mutate(scenario = factor(scenario, levels = names(SCENARIOS)))
  }, ignoreNULL = FALSE)

  output$p_cmp <- renderPlot({
    d <- cmp(); v <- input$cmp_var %||% "LDL"
    d$y <- if (v == "RISK") 100 * d[[v]] else d[[v]]
    ggplot(d, aes(years, y, colour = scenario)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL) + labs(x = "Years", y = v, colour = NULL) +
      theme_q() + guides(colour = guide_legend(ncol = 2))
  })

  output$t_cmp <- renderDT({
    d <- cmp()
    t <- d %>% group_by(scenario) %>%
      summarise(LDL_end = round(last(LDL), 1), LDL_pct = round(100 * (last(LDL) / first(LDL) - 1), 1),
                HDL_end = round(last(HDL), 1), TG_end = round(last(TGc), 1),
                PCSK9_end = round(last(PCSK9_ng)), LPA_pct = round(100 * (last(LPA) / first(LPA) - 1), 1),
                dPAV = round(last(PAV) - 40, 2), MACE_pct = round(100 * last(RISK), 2), .groups = "drop")
    datatable(t, rownames = FALSE, options = list(pageLength = 12, dom = "t"))
  })

  # ---- Tab 6: biomarkers -----------------------------------------------------
  output$p_pcsk9 <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(years = o$years, v = o$PCSK9_ng, w = "Free PCSK9"),
               data.frame(years = o$years, v = o$PCSK9_tot_ng, w = "Total PCSK9 (free + mAb-bound)"),
               data.frame(years = o$years, v = o$LPA, w = "Lp(a) (nmol/L)"))
    ggplot(d, aes(years, v, colour = w)) + geom_line(linewidth = 0.9) + facet_wrap(~w, scales = "free_y") +
      labs(x = "Years", y = NULL) + theme_q() + theme(legend.position = "none")
  })

  output$p_hep <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(years = o$years, v = o$LDLR, w = "Hepatic LDLR (rel.)"),
               data.frame(years = o$years, v = o$HMGCR, w = "HMGCR protein (rel.)"),
               data.frame(years = o$years, v = o$SREBP, w = "SREBP-2 activity (rel.)"),
               data.frame(years = o$years, v = o$CH / 3000, w = "Hepatic cholesterol (rel.)"))
    ggplot(d, aes(years, v)) + geom_line(colour = PAL[3], linewidth = 0.9) + facet_wrap(~w, nrow = 1, scales = "free_y") +
      labs(x = "Years", y = NULL) + theme_q()
  })

  output$p_flux <- renderPlot({
    o <- sim()$out
    d <- rbind(data.frame(years = o$years, v = o$JSYNc, w = "Hepatic synthesis"),
               data.frame(years = o$years, v = o$JABSc, w = "Intestinal absorption"),
               data.frame(years = o$years, v = o$JBILc, w = "Biliary cholesterol"),
               data.frame(years = o$years, v = o$JBAc, w = "Bile-acid synthesis"))
    ggplot(d, aes(years, v, colour = w)) + geom_line(linewidth = 0.9) +
      labs(x = "Years", y = "mg/day", colour = NULL, title = "Hepatic sterol fluxes") + theme_q()
  })

  # ---- Tab 7 -----------------------------------------------------------------
  output$model_txt <- renderText({
    paste0("Model: dyslip_mrgsolve_model.R v2.0 (", length(init(MOD)), " ODEs, time unit = day)\n",
           "Regimen: ", regimen_label(sim()$sc), "\n",
           "Phenotype: LDLR capacity ", input$ldlr_cap, ", PCSK9 activity ", input$pcsk9_gof,
           ", VLDL secretion x", input$vldl_mult, ", Lp(a) production x", input$lpa_mult, "\n",
           "Validated 2026-12-18; see dyslip_validation_report.md")
  })

  output$t_cal <- renderDT({
    f <- file.path(.app_dir, "dyslip_calibration_results.csv")
    t <- if (file.exists(f)) read.csv(f) else data.frame(note = "Run dyslip_validation_checks.R to generate the table")
    datatable(t, rownames = FALSE, options = list(pageLength = 15))
  })
}

shinyApp(ui, server)
