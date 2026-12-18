# =============================================================================
# Dyslipidemia QSP Model — Shiny dashboard
# 이상지질혈증 QSP 모델 — 인터랙티브 대시보드
#
# Version : 2.0.0  (2026-12-18 validation rebuild)
#
# The v1 app embedded a *second*, slightly different copy of the model inside
# the app file, so the dashboard and the published model disagreed; it also
# used tidyverse/patchwork, which are not in the project stack.  This version
# sources dyslip_mrgsolve_model.R, so every figure comes from exactly the model
# that is validated in dyslip_validation_report.md, and it uses only
# shiny + ggplot2 + dplyr + tidyr + DT + mrgsolve.
#
# Run:  shiny::runApp("dyslip_shiny_app.R")
#   or  Rscript -e 'shiny::runApp("dyslip_shiny_app.R", port = 8080)'
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DT)
})

# ── Load the validated model (without running its scenario script) ───────────
DYSLIP_RUN_SCENARIOS <- FALSE
.app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) ".")
.model_file <- file.path(.app_dir, "dyslip_mrgsolve_model.R")
if (!file.exists(.model_file)) .model_file <- "dyslip_mrgsolve_model.R"
source(.model_file, local = FALSE)

PALETTE <- c(
  "No treatment"          = "#8D8D8D",
  "Statin"                = "#0072B2",
  "Statin + ezetimibe"    = "#009E73",
  "Statin + PCSK9 mAb"    = "#D55E00",
  "Statin + eze + mAb"    = "#CC79A7",
  "Statin + inclisiran"   = "#56B4E9",
  "Bempedoic + ezetimibe" = "#E69F00",
  "Fenofibrate"           = "#7E57C2",
  "Colesevelam"           = "#795548"
)

REGIMENS <- names(PALETTE)

#' Build the parameter list and event table for one regimen.
regimen_spec <- function(reg, days, statin, statin_dose, eze_dose, mab, mab_dose,
                         mab_int, incl_dose, bemp_dose, feno_dose, cole_dose) {
  p <- list(); e <- NULL
  add <- function(ev2) if (is.null(e)) ev2 else e + ev2
  want_statin <- reg %in% c("Statin", "Statin + ezetimibe", "Statin + PCSK9 mAb",
                            "Statin + eze + mAb", "Statin + inclisiran")
  if (want_statin) {
    if (statin == "Atorvastatin") {
      p$USE_ATOR <- 1; e <- add(ev_ator(statin_dose, days))
    } else {
      p$USE_ROSU <- 1; e <- add(ev_rosu(statin_dose, days))
    }
  }
  if (reg %in% c("Statin + ezetimibe", "Statin + eze + mAb",
                 "Bempedoic + ezetimibe")) {
    p$USE_EZE <- 1; e <- add(ev_eze(eze_dose, days))
  }
  if (reg %in% c("Statin + PCSK9 mAb", "Statin + eze + mAb")) {
    p$USE_MAB <- 1
    if (mab == "Alirocumab") p <- c(p, alirocumab_param)
    n <- max(1, floor(days / mab_int))
    e <- add(ev_mab(mab_dose, mab_int, n))
  }
  if (reg == "Statin + inclisiran") {
    p$USE_INCL <- 1; e <- add(ev_incl(incl_dose, end_day = days))
  }
  if (reg == "Bempedoic + ezetimibe") {
    p$USE_BEMP <- 1; e <- add(ev_bemp(bemp_dose, days))
  }
  if (reg == "Fenofibrate")  p$DOSE_FENO <- feno_dose
  if (reg == "Colesevelam")  p$DOSE_COLE <- cole_dose
  list(param = p, dose = e, label = reg)
}

# ── UI ───────────────────────────────────────────────────────────────────────
ui <- fluidPage(
  titlePanel("Dyslipidemia QSP Model — 이상지질혈증 정량적 시스템 약리학 모델"),
  tags$p(style = "color:#555;margin-top:-8px;",
         "mrgsolve v2.0.0 · 36 ODEs · every figure is produced by ",
         tags$code("dyslip_mrgsolve_model.R"),
         " · educational model, not for clinical use"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("환자 프로파일 · Patient"),
      sliderInput("ldl_bl", "Baseline LDL-C (mg/dL)", 70, 320, 130, step = 5),
      sliderInput("tg_bl",  "Baseline triglycerides (mg/dL)", 60, 600, 150, step = 10),
      sliderInput("hdl_bl", "Baseline HDL-C (mg/dL)", 20, 100, 48, step = 1),
      sliderInput("pcsk9_bl", "Baseline free PCSK9 (nM)", 1, 12, 4.03, step = 0.1),
      sliderInput("pav_bl", "Baseline percent atheroma volume (%)", 20, 60, 36, step = 1),
      hr(),
      h4("치료 · Treatment"),
      checkboxGroupInput("regs", "Regimens to simulate", choices = REGIMENS,
                         selected = c("No treatment", "Statin",
                                      "Statin + ezetimibe", "Statin + PCSK9 mAb")),
      selectInput("statin", "Statin", c("Atorvastatin", "Rosuvastatin")),
      sliderInput("statin_dose", "Statin dose (mg/day)", 5, 80, 40, step = 5),
      sliderInput("eze_dose", "Ezetimibe (mg/day)", 0, 20, 10, step = 5),
      selectInput("mab", "PCSK9 antibody", c("Evolocumab", "Alirocumab")),
      sliderInput("mab_dose", "PCSK9 mAb dose (mg)", 70, 450, 140, step = 10),
      selectInput("mab_int", "PCSK9 mAb interval", c("Q2W" = 14, "Q4W" = 28),
                  selected = 14),
      sliderInput("incl_dose", "Inclisiran (mg)", 100, 400, 284, step = 4),
      sliderInput("bemp_dose", "Bempedoic acid (mg/day)", 0, 240, 180, step = 20),
      sliderInput("feno_dose", "Fenofibrate (mg/day)", 0, 200, 145, step = 5),
      sliderInput("cole_dose", "Colesevelam (mg/day)", 0, 4500, 3750, step = 250),
      hr(),
      sliderInput("weeks", "Simulation length (weeks)", 12, 104, 52, step = 4),
      actionButton("go", "Run simulation", class = "btn-primary btn-block")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 · 환자 프로파일 Patient",       br(), uiOutput("profile_box"),
                 br(), DTOutput("profile_tbl")),
        tabPanel("2 · PK",                          br(), plotOutput("pk_plot", height = 620)),
        tabPanel("3 · 지질 PD Lipids",              br(), plotOutput("lipid_plot", height = 620)),
        tabPanel("4 · 임상 엔드포인트 Endpoints",   br(), plotOutput("endpoint_plot", height = 380),
                 br(), DTOutput("endpoint_tbl")),
        tabPanel("5 · 시나리오 비교 Comparison",    br(), plotOutput("compare_plot", height = 420),
                 br(), DTOutput("compare_tbl")),
        tabPanel("6 · 바이오마커 Biomarkers",       br(), plotOutput("biomarker_plot", height = 620)),
        tabPanel("7 · 용량-반응 Dose-response",     br(), plotOutput("dr_plot", height = 460),
                 br(), helpText("Points are the CURVES (atorvastatin) and STELLAR",
                                "(rosuvastatin) trial means; the line is this model.")),
        tabPanel("8 · 보정 Calibration",            br(), DTOutput("calib_tbl"),
                 br(), helpText("Targets reproduced by the validated model at the",
                                "default patient. Full table:",
                                tags$code("Rscript dyslip_calibration_checks.R")))
      )
    )
  )
)

# ── Server ───────────────────────────────────────────────────────────────────
server <- function(input, output, session) {

  patient <- reactive({
    list(LDL_BL = input$ldl_bl, TG_BL = input$tg_bl, HDL_BL = input$hdl_bl,
         PCSK9_BL = input$pcsk9_bl, PAV_BL = input$pav_bl)
  })

  sim <- eventReactive(input$go, {
    regs <- input$regs
    if (!length(regs)) regs <- "No treatment"
    days <- input$weeks * 7
    out <- lapply(regs, function(r) {
      sc <- regimen_spec(r, days, input$statin, input$statin_dose, input$eze_dose,
                         input$mab, input$mab_dose, as.numeric(input$mab_int),
                         input$incl_dose, input$bemp_dose, input$feno_dose,
                         input$cole_dose)
      sc$id <- match(r, REGIMENS)
      d <- dyslip_run(sc, patient = patient(), end_h = days * 24, delta = 24)
      d$regimen <- r
      d
    })
    do.call(rbind, out)
  }, ignoreNULL = FALSE)

  # The PD panels are sampled once a day, at the same time of day, so the
  # diurnal oscillation from once-daily oral dosing does not turn every line
  # into a filled band.  The PK tab needs hourly resolution instead, so it
  # runs its own short simulation.
  simpk <- eventReactive(input$go, {
    regs <- input$regs
    if (!length(regs)) regs <- "No treatment"
    days <- min(28, input$weeks * 7)
    out <- lapply(regs, function(r) {
      sc <- regimen_spec(r, days, input$statin, input$statin_dose, input$eze_dose,
                         input$mab, input$mab_dose, as.numeric(input$mab_int),
                         input$incl_dose, input$bemp_dose, input$feno_dose,
                         input$cole_dose)
      sc$id <- match(r, REGIMENS)
      d <- dyslip_run(sc, patient = patient(), end_h = days * 24, delta = 1)
      d$regimen <- r
      d
    })
    do.call(rbind, out)
  }, ignoreNULL = FALSE)

  endval <- reactive({
    d <- sim()
    d %>% group_by(regimen) %>%
      summarise(LDLC = last(LDLC), HDLC = last(HDLC), TG = last(TG),
                NONHDL = last(NONHDL), APOB = last(APOB), TC = last(TC),
                PCSK9 = last(PCSK9_ng), LDLR = last(LDLR_rel),
                PAV = last(PAV_pct), RRR = last(RRR_CTT),
                dLDL = 100 * (last(LDLC) - first(LDLC)) / first(LDLC),
                dTG  = 100 * (last(TG) - first(TG)) / first(TG),
                dHDL = 100 * (last(HDLC) - first(HDLC)) / first(HDLC),
                .groups = "drop")
  })

  thm <- function() theme_bw(base_size = 12) +
    theme(legend.position = "bottom", legend.title = element_blank(),
          strip.background = element_rect(fill = "#ECEFF1"))

  # -- Tab 1: patient ---------------------------------------------------------
  output$profile_box <- renderUI({
    p <- patient()
    nonhdl <- p$LDL_BL + p$TG_BL / 5
    cat_ <- if (p$LDL_BL >= 190) "severe hypercholesterolaemia (consider FH)"
            else if (p$LDL_BL >= 160) "high"
            else if (p$LDL_BL >= 130) "borderline high" else "near optimal"
    tagList(
      h4(sprintf("LDL-C %.0f · non-HDL-C %.0f · TG %.0f · HDL-C %.0f mg/dL",
                 p$LDL_BL, nonhdl, p$TG_BL, p$HDL_BL)),
      p(sprintf("NCEP category: %s. ESC/EAS 2019 targets: < 70 mg/dL (high risk), < 55 mg/dL (very high risk).", cat_)),
      p(sprintf("Baseline percent atheroma volume %.0f %%; free PCSK9 %.2f nM (%.0f ng/mL).",
                p$PAV_BL, p$PCSK9_BL, p$PCSK9_BL * 62))
    )
  })

  output$profile_tbl <- renderDT({
    d <- sim()
    b <- d[d$time == 0, ][1, ]
    data.frame(
      Quantity = c("LDL-C", "VLDL-C", "IDL / remnant-C", "HDL-C", "Triglycerides",
                   "non-HDL-C", "Total cholesterol", "apoB (estimated)",
                   "Free PCSK9", "LDL-receptor activity",
                   "Hepatic cholesterol pool", "Fractional cholesterol absorption"),
      Unit = c(rep("mg/dL", 8), "ng/mL", "relative", "mg/dL-eq", "fraction"),
      Baseline = round(c(b$LDLC, b$VLDLC, b$IDLC, b$HDLC, b$TG, b$NONHDL, b$TC,
                         b$APOB, b$PCSK9_ng, b$LDLR_rel, b$CHOLHEP, b$ABSFRAC), 2)
    ) %>% datatable(rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  # -- Tab 2: PK --------------------------------------------------------------
  output$pk_plot <- renderPlot({
    d <- simpk()
    pk <- d %>%
      select(time, regimen, `Atorvastatin (ng/mL)` = ATOR_ng,
             `Rosuvastatin (ng/mL)` = ROSU_ng,
             `PCSK9 mAb (ug/mL)` = MAB_ugmL,
             `Bempedoyl-CoA, hepatic (mg)` = BEMP_mg,
             `RISC-loaded siRNA (relative)` = RISC_rel,
             `Free PCSK9 (ng/mL)` = PCSK9_ng) %>%
      pivot_longer(-c(time, regimen)) %>%
      mutate(day = time / 24)
    ggplot(pk, aes(day, value, colour = regimen)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PALETTE, drop = TRUE) +
      labs(x = "Day", y = NULL,
           title = "Drug exposure and the PCSK9 target (first 28 days, hourly)",
           subtitle = "Oral drugs are dosed once daily; the PCSK9 antibody is subcutaneous") + thm()
  })

  # -- Tab 3: lipids ----------------------------------------------------------
  output$lipid_plot <- renderPlot({
    d <- sim() %>%
      select(time, regimen, `LDL-C` = LDLC, `non-HDL-C` = NONHDL,
             `HDL-C` = HDLC, `Triglycerides` = TG,
             `Remnant cholesterol` = REMNANT, `apoB (estimated)` = APOB) %>%
      pivot_longer(-c(time, regimen)) %>% mutate(week = time / 168)
    hl <- data.frame(name = "LDL-C", y = c(70, 55))
    ggplot(d, aes(week, value, colour = regimen)) +
      geom_line(linewidth = 0.9) +
      geom_hline(data = hl, aes(yintercept = y), linetype = "dashed",
                 colour = "#B71C1C", alpha = 0.7) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PALETTE, drop = TRUE) +
      labs(x = "Week", y = "mg/dL",
           title = "Lipid response",
           subtitle = "Dashed lines on the LDL-C panel: ESC/EAS 2019 targets (70 and 55 mg/dL)") +
      thm()
  })

  # -- Tab 4: clinical endpoints ---------------------------------------------
  output$endpoint_plot <- renderPlot({
    e <- endval() %>%
      mutate(`LDL-C < 70` = LDLC < 70, `LDL-C < 55` = LDLC < 55) %>%
      select(regimen, `Relative risk reduction (CTT, per year)` = RRR,
             `Percent atheroma volume (%)` = PAV) %>%
      pivot_longer(-regimen)
    ggplot(e, aes(reorder(regimen, value), value, fill = regimen)) +
      geom_col() + coord_flip() +
      facet_wrap(~name, scales = "free_x") +
      scale_fill_manual(values = PALETTE, drop = TRUE) +
      labs(x = NULL, y = NULL,
           title = "Clinical endpoints at the end of the simulation") +
      thm() + theme(legend.position = "none")
  })

  output$endpoint_tbl <- renderDT({
    endval() %>%
      transmute(Regimen = regimen,
                `LDL-C (mg/dL)` = round(LDLC, 1),
                `LDL-C change (%)` = round(dLDL, 1),
                `Goal < 70` = ifelse(LDLC < 70, "yes", "no"),
                `Goal < 55` = ifelse(LDLC < 55, "yes", "no"),
                `non-HDL-C` = round(NONHDL, 1),
                `apoB` = round(APOB, 1),
                `CTT RRR (%/y)` = round(100 * RRR, 1),
                `PAV (%)` = round(PAV, 2)) %>%
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 15))
  })

  # -- Tab 5: scenario comparison --------------------------------------------
  output$compare_plot <- renderPlot({
    ggplot(sim(), aes(time / 168, LDLC, colour = regimen)) +
      geom_line(linewidth = 1.1) +
      geom_hline(yintercept = c(70, 55), linetype = "dashed",
                 colour = "#B71C1C", alpha = 0.6) +
      scale_colour_manual(values = PALETTE, drop = TRUE) +
      labs(x = "Week", y = "LDL-C (mg/dL)",
           title = "LDL-C by regimen") + thm()
  })

  output$compare_tbl <- renderDT({
    endval() %>%
      transmute(Regimen = regimen,
                `LDL-C %` = round(dLDL, 1), `TG %` = round(dTG, 1),
                `HDL-C %` = round(dHDL, 1),
                `PCSK9 (ng/mL)` = round(PCSK9, 1),
                `LDLR (relative)` = round(LDLR, 2)) %>%
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 15))
  })

  # -- Tab 6: biomarkers ------------------------------------------------------
  output$biomarker_plot <- renderPlot({
    d <- sim() %>%
      select(time, regimen, `Free PCSK9 (ng/mL)` = PCSK9_ng,
             `LDL receptor (relative)` = LDLR_rel,
             `SREBP-2 activity (relative)` = SREBP,
             `Hepatic cholesterol synthesis` = SYNRATE,
             `Fractional cholesterol absorption` = ABSFRAC,
             `Percent atheroma volume (%)` = PAV_pct) %>%
      pivot_longer(-c(time, regimen)) %>% mutate(week = time / 168)
    ggplot(d, aes(week, value, colour = regimen)) +
      geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PALETTE, drop = TRUE) +
      labs(x = "Week", y = NULL,
           title = "Mechanistic biomarkers",
           subtitle = "Statins lower hepatic cholesterol, so SREBP-2 rises and raises both the LDL receptor and PCSK9") +
      thm()
  })

  # -- Tab 7: dose-response ---------------------------------------------------
  output$dr_plot <- renderPlot({
    days <- 12 * 7
    doses <- c(5, 10, 20, 40, 80)
    curve <- do.call(rbind, lapply(doses, function(dz) {
      sc <- list(id = 1, label = "x",
                 param = if (input$statin == "Atorvastatin") list(USE_ATOR = 1)
                         else list(USE_ROSU = 1),
                 dose = if (input$statin == "Atorvastatin") ev_ator(dz, days)
                        else ev_rosu(dz, days))
      d <- dyslip_run(sc, patient = patient(), end_h = days * 24, delta = 168)
      data.frame(dose = dz,
                 pct = 100 * (d$LDLC[nrow(d)] - d$LDLC[1]) / d$LDLC[1])
    }))
    obs <- if (input$statin == "Atorvastatin")
      data.frame(dose = c(10, 20, 40, 80), pct = c(-37, -43, -49, -55),
                 src = "CURVES (Jones 1998)")
    else
      data.frame(dose = c(10, 20, 40), pct = c(-46, -52, -55),
                 src = "STELLAR (Jones 2003)")
    ggplot(curve, aes(dose, pct)) +
      geom_line(linewidth = 1.2, colour = "#0072B2") +
      geom_point(size = 3, colour = "#0072B2") +
      geom_point(data = obs, aes(dose, pct), shape = 17, size = 4,
                 colour = "#D55E00") +
      scale_x_log10(breaks = doses, labels = doses) +
      labs(x = sprintf("%s dose (mg/day, log scale)", input$statin),
           y = "LDL-C change at week 12 (%)",
           title = sprintf("%s dose-response vs trial data", input$statin),
           subtitle = unique(obs$src)) + thm()
  })

  # -- Tab 8: calibration -----------------------------------------------------
  output$calib_tbl <- renderDT({
    f <- file.path(.app_dir, "dyslip_calibration_results.csv")
    if (!file.exists(f)) f <- "dyslip_calibration_results.csv"
    if (!file.exists(f)) {
      return(datatable(data.frame(
        Note = "Run `Rscript dyslip_calibration_checks.R` to generate dyslip_calibration_results.csv"),
        rownames = FALSE, options = list(dom = "t")))
    }
    datatable(read.csv(f, check.names = FALSE), rownames = FALSE,
              options = list(pageLength = 25))
  })
}

shinyApp(ui, server)
