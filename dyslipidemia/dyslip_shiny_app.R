# =============================================================================
# Dyslipidemia QSP Model — Shiny dashboard
# 이상지질혈증 QSP 대시보드
#
# Version : 2.0.0 (2026-12-18 rebuild)
#
# The v1 app could not start: the UI called icon_text() 328 lines before that
# function was defined, so shinyApp() failed at load.  It also carried a
# completely separate, empirical percent-reduction model that shared no
# parameter with the mrgsolve ODEs, so the dashboard and the model could not
# agree by construction.
#
# This version sources dyslip_mrgsolve_model.R and runs the same 29-ODE model
# for every curve on every tab.  There is one engine.
#
# Run with:  shiny::runApp("dyslip_shiny_app.R")
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(bslib)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DT)
  library(scales)
})

# ── Load the QSP engine ──────────────────────────────────────────────────────
# sys.frames() is empty when runApp() sources this file, so the model script's
# own entry-point guard keeps its demo block from firing here.
.app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                     error = function(e) getwd())
.model_file <- file.path(.app_dir, "dyslip_mrgsolve_model.R")
if (!file.exists(.model_file)) .model_file <- "dyslip_mrgsolve_model.R"
source(.model_file, local = FALSE)

MOD <- dyslip_model()

# ── Palette (Okabe-Ito, colour-vision-deficiency safe) ───────────────────────
PAL <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442",
         "#0072B2", "#D55E00", "#CC79A7", "#999999", "#44AA99",
         "#882255", "#117733", "#AA4499", "#DDCC77")

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "grey35", size = 10))

STATIN_CHOICES <- c("None" = "none",
                    "Atorvastatin" = "atorvastatin",
                    "Rosuvastatin" = "rosuvastatin",
                    "Simvastatin"  = "simvastatin",
                    "Pravastatin"  = "pravastatin")

MAB_CHOICES <- c("None" = "none",
                 "Evolocumab 140 mg Q2W" = "evolocumab|140 mg Q2W",
                 "Evolocumab 420 mg Q4W" = "evolocumab|420 mg Q4W",
                 "Alirocumab 75 mg Q2W"  = "alirocumab|75 mg Q2W",
                 "Alirocumab 150 mg Q2W" = "alirocumab|150 mg Q2W")

# -----------------------------------------------------------------------------
# UI
# -----------------------------------------------------------------------------
ui <- page_navbar(
  title = "Dyslipidemia QSP · 이상지질혈증",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  fillable = FALSE,

  sidebar = sidebar(
    width = 330,
    h5("Patient profile"),
    sliderInput("age", "Age (years)", 30, 85, 58, step = 1),
    radioButtons("sex", "Sex", c("male", "female"), selected = "male",
                 inline = TRUE),
    radioButtons("race", "Race (for Pooled Cohort Equations)",
                 c("white", "black"), selected = "white", inline = TRUE),
    sliderInput("ldl0", "Baseline LDL-C (mg/dL)", 70, 300, 130, step = 5),
    sliderInput("hdl0", "Baseline HDL-C (mg/dL)", 20, 90, 48, step = 1),
    sliderInput("tg0",  "Baseline triglycerides (mg/dL)", 50, 600, 150,
                step = 10),
    sliderInput("sbp",  "Systolic BP (mmHg)", 90, 200, 136, step = 2),
    checkboxInput("bptx", "On antihypertensive treatment", FALSE),
    checkboxInput("dm",   "Diabetes mellitus", FALSE),
    checkboxInput("smk",  "Current smoker", FALSE),
    selectInput("risk_cat", "ASCVD risk category",
                c("very high", "high", "moderate", "low"), selected = "high"),
    hr(),
    h5("Regimen"),
    selectInput("statin", "Statin", STATIN_CHOICES, selected = "atorvastatin"),
    uiOutput("statin_dose_ui"),
    checkboxInput("eze",  "Ezetimibe 10 mg daily", FALSE),
    checkboxInput("bmp",  "Bempedoic acid 180 mg daily", FALSE),
    checkboxInput("fen",  "Fenofibrate 145 mg daily", FALSE),
    selectInput("mab", "PCSK9 antibody", MAB_CHOICES, selected = "none"),
    checkboxInput("incl", "Inclisiran 284 mg SC (d0, d90, then Q6M)", FALSE),
    sliderInput("weeks", "Simulation length (weeks)", 12, 260, 52, step = 4),
    hr(),
    helpText(HTML(paste0(
      "<small>Every curve in this dashboard comes from the same 29-ODE ",
      "mrgsolve model in <code>dyslip_mrgsolve_model.R</code>. ",
      "Educational model — not for clinical use.</small>")))
  ),

  nav_panel(
    "1 · Patient profile",
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Baseline lipid panel and risk"),
           tableOutput("tbl_profile")),
      card(card_header("Untreated model is a fixed point"),
           plotOutput("p_fixed", height = "300px"),
           p(class = "text-muted small",
             "With no drug on board, every state holds its baseline exactly ",
             "(relative drift < 1e-9 over the whole horizon) apart from ",
             "atheroma volume, which progresses because LDL-C exceeds the ",
             "90 mg/dL no-progression threshold."))
    ),
    card(card_header("Where this patient sits against guideline goals"),
         plotOutput("p_goal", height = "260px"))
  ),

  nav_panel(
    "2 · Pharmacokinetics",
    card(card_header("Drug concentrations over the simulation"),
         plotOutput("p_pk", height = "380px")),
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("PCSK9 antibody and target engagement"),
           plotOutput("p_tmdd", height = "320px")),
      card(card_header("Statin concentration, first 7 days"),
           plotOutput("p_pk_early", height = "320px"))
    )
  ),

  nav_panel(
    "3 · Lipid response",
    card(card_header("LDL-C, non-HDL-C, HDL-C and triglycerides"),
         plotOutput("p_lipids", height = "460px")),
    card(card_header("Percent change from baseline at the end of simulation"),
         tableOutput("tbl_lipid_change"))
  ),

  nav_panel(
    "4 · Clinical endpoints",
    layout_columns(
      col_widths = c(4, 4, 4),
      value_box(title = "LDL-C at end of simulation",
                value = textOutput("vb_ldl"), showcase = NULL,
                theme = "primary"),
      value_box(title = "10-year ASCVD risk (PCE)",
                value = textOutput("vb_risk"), theme = "secondary"),
      value_box(title = "Relative risk reduction (CTT)",
                value = textOutput("vb_rrr"), theme = "success")
    ),
    card(card_header("Percent atheroma volume (IVUS equivalent)"),
         plotOutput("p_pav", height = "340px"),
         p(class = "text-muted small",
           "Calibrated to GLAGOV: on a statin background (mean LDL-C 93 mg/dL) ",
           "PAV changed +0.05 % over 76 weeks, and with evolocumab added ",
           "(mean LDL-C 36.6 mg/dL) it changed -0.95 %.")),
    card(card_header("Guideline goal attainment"),
         tableOutput("tbl_goals"))
  ),

  nav_panel(
    "5 · Scenario comparison",
    card(card_header("Fourteen regimens on this patient's baseline"),
         plotOutput("p_scen", height = "440px")),
    card(card_header("LDL-C at week 12 and at end of simulation"),
         DTOutput("dt_scen"))
  ),

  nav_panel(
    "6 · Biomarkers and mechanism",
    layout_columns(
      col_widths = c(6, 6),
      card(card_header("Free and total plasma PCSK9"),
           plotOutput("p_pcsk9", height = "320px")),
      card(card_header("Hepatic LDL receptor and SREBP-2"),
           plotOutput("p_ldlr", height = "320px"))
    ),
    card(card_header("Target engagement by drug class"),
         plotOutput("p_engage", height = "320px"),
         p(class = "text-muted small",
           "Fractional inhibition at each node of the regulatory loop. ",
           "No drug writes onto LDL-C directly; each one moves a node and ",
           "LDL-C follows."))
  ),

  nav_panel(
    "7 · Dose-response",
    card(card_header("Statin dose-response at week 12 against CURVES / STELLAR"),
         plotOutput("p_dr", height = "400px")),
    card(card_header("Model vs published LDL-C reduction"),
         tableOutput("tbl_dr"))
  ),

  nav_panel(
    "8 · Model and references",
    card(card_header("Compartments"), verbatimTextOutput("txt_cmt")),
    card(card_header("Current parameter set"), DTOutput("dt_par")),
    card(card_header("Calibration anchors"),
         HTML(paste0(
           "<ul>",
           "<li>Atorvastatin 10/20/40/80 mg: LDL-C -37 / -43 / -49 / -55 % ",
           "(CURVES, Jones 1998)</li>",
           "<li>Rosuvastatin 10/20/40 mg: LDL-C -46 / -52 / -55 % ",
           "(STELLAR, Jones 2003)</li>",
           "<li>Ezetimibe added to a statin: -24 % further (IMPROVE-IT, ",
           "Cannon 2015)</li>",
           "<li>Evolocumab 140 mg Q2W on a statin: LDL-C -59 % (FOURIER, ",
           "Sabatine 2017)</li>",
           "<li>Inclisiran 284 mg: LDL-C -51 %, PCSK9 -80 % (ORION-10/11, ",
           "Ray 2020)</li>",
           "<li>Percent atheroma volume: GLAGOV (Nicholls 2016), SATURN ",
           "(Nicholls 2011)</li>",
           "<li>Event risk: Pooled Cohort Equations (Goff 2014); CTT 22 % ",
           "per mmol/L (Lancet 2010)</li>",
           "</ul>")))
  )
)

# -----------------------------------------------------------------------------
# Server
# -----------------------------------------------------------------------------
server <- function(input, output, session) {

  output$statin_dose_ui <- renderUI({
    if (identical(input$statin, "none")) return(NULL)
    d <- STATINS[[input$statin]]$doses
    selectInput("statin_dose", "Statin dose (mg daily)",
                choices = d, selected = d[min(3, length(d))])
  })

  patient <- reactive({
    list(LDL0 = input$ldl0, HDL0 = input$hdl0, TG0 = input$tg0,
         VLDLC0 = max(5, input$tg0 / 5))
  })

  days <- reactive(input$weeks * 7)

  regimen_args <- reactive({
    a <- list()
    if (!identical(input$statin, "none") && !is.null(input$statin_dose)) {
      a$statin <- input$statin
      a$statin_dose <- as.numeric(input$statin_dose)
    }
    if (isTRUE(input$eze)) a$ezetimibe <- TRUE
    if (isTRUE(input$bmp)) a$bempedoic <- TRUE
    if (isTRUE(input$fen)) a$fenofibrate <- TRUE
    if (!identical(input$mab, "none")) {
      pp <- strsplit(input$mab, "|", fixed = TRUE)[[1]]
      a$mab <- pp[1]; a$mab_regimen <- pp[2]
    }
    if (isTRUE(input$incl)) a$inclisiran <- TRUE
    a
  })

  sim <- reactive({
    reg <- do.call(build_regimen, c(regimen_args(), list(days = days())))
    d <- simulate_regimen(MOD, reg, days = days(), delta = 1,
                          patient = patient())
    d$week <- d$time / 7
    d
  })

  sim_untreated <- reactive({
    d <- simulate_regimen(MOD, build_regimen(days = days()), days = days(),
                          delta = 1, patient = patient())
    d$week <- d$time / 7
    d
  })

  sim_pk_early <- reactive({
    if (identical(input$statin, "none") || is.null(input$statin_dose))
      return(NULL)
    reg <- build_regimen(statin = input$statin,
                         statin_dose = as.numeric(input$statin_dose), days = 7)
    d <- simulate_regimen(MOD, reg, days = 7, delta = 0.02,
                          patient = patient())
    d
  })

  scen <- reactive({
    out <- lapply(SCENARIOS, function(sc) {
      reg <- do.call(build_regimen, c(sc$args, list(days = days())))
      d <- simulate_regimen(MOD, reg, days = days(), delta = 7,
                            patient = patient())
      d$label <- sc$label
      d$scenario_id <- sc$id
      d$week <- d$time / 7
      d
    })
    do.call(rbind, out)
  })

  dose_resp <- reactive({
    do.call(rbind, lapply(c("atorvastatin", "rosuvastatin"), function(st) {
      do.call(rbind, lapply(STATINS[[st]]$doses, function(dd) {
        reg <- build_regimen(statin = st, statin_dose = dd, days = 84)
        o <- simulate_regimen(MOD, reg, days = 84, delta = 84,
                              patient = patient())
        data.frame(statin = STATINS[[st]]$label, dose = dd,
                   pct = (tail(o$LDL_C, 1) - o$LDL_C[1]) / o$LDL_C[1] * 100)
      }))
    }))
  })

  risk_baseline <- reactive({
    d <- sim()
    pce_risk(input$age, input$sex, input$race,
             total_chol = d$TC[1], hdl_c = d$HDL_C[1], sbp = input$sbp,
             bp_treated = input$bptx, diabetes = input$dm, smoker = input$smk)
  })

  # ── Tab 1 ─────────────────────────────────────────────────────────────────
  output$tbl_profile <- renderTable({
    d <- sim()
    data.frame(
      Quantity = c("LDL-C", "HDL-C", "Triglycerides", "VLDL-C", "IDL-C",
                   "Total cholesterol", "Non-HDL-C", "Apolipoprotein B",
                   "Free PCSK9", "Percent atheroma volume",
                   "10-year ASCVD risk (PCE)"),
      Baseline = c(sprintf("%.0f mg/dL", d$LDL_C[1]),
                   sprintf("%.0f mg/dL", d$HDL_C[1]),
                   sprintf("%.0f mg/dL", d$VLDL_TG[1]),
                   sprintf("%.0f mg/dL", d$VLDL_C[1]),
                   sprintf("%.0f mg/dL", d$IDL_C[1]),
                   sprintf("%.0f mg/dL", d$TC[1]),
                   sprintf("%.0f mg/dL", d$NONHDL[1]),
                   sprintf("%.0f mg/dL", d$APOB[1]),
                   sprintf("%.0f ng/mL", d$P9_NG[1]),
                   sprintf("%.1f %%", d$PAV[1]),
                   sprintf("%.1f %%", risk_baseline())))
  }, striped = TRUE, width = "100%")

  output$p_fixed <- renderPlot({
    d <- sim_untreated()
    long <- d %>%
      select(week, LDL_C, HDL_C, VLDL_TG, P9_NG, PAV) %>%
      pivot_longer(-week) %>%
      group_by(name) %>%
      mutate(rel = value / first(value)) %>%
      ungroup()
    ggplot(long, aes(week, rel, colour = name)) +
      geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL[2:7]) +
      labs(title = "Untreated subject, relative to baseline",
           subtitle = "Flat lines are the point: nothing drifts without a drug",
           x = "Week", y = "Value / baseline") +
      THEME
  })

  output$p_goal <- renderPlot({
    d <- sim()
    g <- ldl_goal(input$risk_cat)
    fin <- tail(d$LDL_C, 1)
    df <- data.frame(what = c("Baseline", "On treatment"),
                     ldl = c(d$LDL_C[1], fin))
    ggplot(df, aes(what, ldl, fill = what)) +
      geom_col(width = 0.5) +
      geom_hline(yintercept = g$esc, linetype = "dashed",
                 colour = PAL[7], linewidth = 0.9) +
      geom_hline(yintercept = g$aha, linetype = "dotted",
                 colour = PAL[6], linewidth = 0.9) +
      annotate("text", x = 2.4, y = g$esc, vjust = -0.5, hjust = 1,
               colour = PAL[7], size = 3.4,
               label = sprintf("ESC/EAS 2019 goal %d mg/dL", g$esc)) +
      annotate("text", x = 2.4, y = g$aha, vjust = 1.4, hjust = 1,
               colour = PAL[6], size = 3.4,
               label = sprintf("ACC/AHA 2018 threshold %d mg/dL", g$aha)) +
      scale_fill_manual(values = PAL[c(3, 4)], guide = "none") +
      labs(title = sprintf("LDL-C against %s-risk goals", input$risk_cat),
           x = NULL, y = "LDL-C (mg/dL)") +
      THEME
  })

  # ── Tab 2 ─────────────────────────────────────────────────────────────────
  output$p_pk <- renderPlot({
    d <- sim()
    long <- d %>%
      transmute(week,
                `Statin (ng/mL)` = Cst,
                `PCSK9 antibody (ug/mL)` = MAB_UG,
                `Inclisiran, hepatic (mg)` = INCL_LIV,
                `Ezetimibe (mg in body)` = EZE_C,
                `Bempedoic acid (mg in body)` = BEMP_C,
                `Fenofibric acid (mg in body)` = FENO_C) %>%
      pivot_longer(-week) %>%
      group_by(name) %>% filter(max(value) > 1e-9) %>% ungroup()
    validate(need(nrow(long) > 0, "No drug is on board in this regimen."))
    ggplot(long, aes(week, value, colour = name)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PAL[2:8], guide = "none") +
      labs(title = "Drug exposure", x = "Week", y = NULL) +
      THEME
  })

  output$p_tmdd <- renderPlot({
    d <- sim()
    validate(need(max(d$MAB_UG) > 1e-9,
                  "Select a PCSK9 antibody to see target engagement."))
    long <- d %>%
      transmute(week,
                `Free antibody (ug/mL)` = MAB_UG,
                `Free PCSK9 (ng/mL)` = P9_NG,
                `Total PCSK9 (ng/mL)` = P9_TOT) %>%
      pivot_longer(-week)
    ggplot(long, aes(week, value, colour = name)) +
      geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 1) +
      scale_colour_manual(values = PAL[c(6, 7, 2)], guide = "none") +
      labs(title = "Target-mediated disposition",
           subtitle = "Free PCSK9 falls while total PCSK9 rises as complex accumulates",
           x = "Week", y = NULL) +
      THEME
  })

  output$p_pk_early <- renderPlot({
    d <- sim_pk_early()
    validate(need(!is.null(d), "Select a statin to see its concentration."))
    ggplot(d, aes(time, Cst)) +
      geom_line(colour = PAL[6], linewidth = 0.8) +
      labs(title = sprintf("%s %s mg once daily",
                           STATINS[[input$statin]]$label, input$statin_dose),
           subtitle = STATINS[[input$statin]]$note,
           x = "Day", y = "Plasma concentration (ng/mL)") +
      THEME
  })

  # ── Tab 3 ─────────────────────────────────────────────────────────────────
  output$p_lipids <- renderPlot({
    d <- sim(); u <- sim_untreated()
    mk <- function(df, lab) df %>%
      transmute(week, arm = lab, `LDL-C` = LDL_C, `Non-HDL-C` = NONHDL,
                `HDL-C` = HDL_C, `Triglycerides` = VLDL_TG,
                `Apolipoprotein B` = APOB)
    long <- rbind(mk(d, "Selected regimen"), mk(u, "Untreated")) %>%
      pivot_longer(-c(week, arm))
    ggplot(long, aes(week, value, colour = arm)) +
      geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PAL[c(6, 9)]) +
      labs(title = "Lipid response", x = "Week", y = "mg/dL") +
      THEME
  })

  output$tbl_lipid_change <- renderTable({
    d <- sim()
    v <- c("LDL_C", "NONHDL", "HDL_C", "VLDL_TG", "APOB", "P9_NG", "PAV")
    nm <- c("LDL-C", "Non-HDL-C", "HDL-C", "Triglycerides",
            "Apolipoprotein B", "Free PCSK9", "Percent atheroma volume")
    data.frame(
      Marker = nm,
      Baseline = sprintf("%.1f", sapply(v, function(x) d[[x]][1])),
      End = sprintf("%.1f", sapply(v, function(x) tail(d[[x]], 1))),
      Change = sprintf("%+.1f %%", sapply(v, function(x)
        (tail(d[[x]], 1) - d[[x]][1]) / d[[x]][1] * 100)))
  }, striped = TRUE, width = "100%")

  # ── Tab 4 ─────────────────────────────────────────────────────────────────
  output$vb_ldl <- renderText(sprintf("%.0f mg/dL", tail(sim()$LDL_C, 1)))

  output$vb_risk <- renderText({
    d <- sim()
    r0 <- risk_baseline()
    rrr <- ctt_rrr(d$LDL_C[1] - tail(d$LDL_C, 1))
    sprintf("%.1f %% -> %.1f %%", r0, r0 * (1 - rrr))
  })

  output$vb_rrr <- renderText({
    d <- sim()
    sprintf("%.0f %%", 100 * ctt_rrr(d$LDL_C[1] - tail(d$LDL_C, 1)))
  })

  output$p_pav <- renderPlot({
    d <- sim(); u <- sim_untreated()
    df <- rbind(data.frame(week = d$week, pav = d$PAV, arm = "Selected regimen"),
                data.frame(week = u$week, pav = u$PAV, arm = "Untreated"))
    ggplot(df, aes(week, pav, colour = arm)) +
      geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL[c(6, 9)]) +
      labs(title = "Percent atheroma volume",
           subtitle = "Net progression is zero at LDL-C 90 mg/dL; below that, plaque regresses",
           x = "Week", y = "PAV (%)") +
      THEME
  })

  output$tbl_goals <- renderTable({
    d <- sim(); fin <- tail(d$LDL_C, 1)
    out <- do.call(rbind, lapply(c("very high", "high", "moderate", "low"),
      function(cat) {
        g <- ldl_goal(cat)
        data.frame(Category = cat,
                   `ESC EAS 2019 goal` = sprintf("%d mg/dL", g$esc),
                   `Met` = ifelse(fin < g$esc, "yes", "no"),
                   `ACC AHA 2018 threshold` = sprintf("%d mg/dL", g$aha),
                   `Met ` = ifelse(fin < g$aha, "yes", "no"),
                   check.names = FALSE)
      }))
    out
  }, striped = TRUE, width = "100%")

  # ── Tab 5 ─────────────────────────────────────────────────────────────────
  output$p_scen <- renderPlot({
    s <- scen()
    ggplot(s, aes(week, LDL_C, colour = label)) +
      geom_line(linewidth = 0.9) +
      scale_colour_manual(values = rep(PAL, 2)[seq_along(SCENARIOS)]) +
      guides(colour = guide_legend(ncol = 2)) +
      labs(title = "LDL-C under 14 regimens", x = "Week", y = "LDL-C (mg/dL)") +
      THEME
  })

  output$dt_scen <- renderDT({
    s <- scen()
    bl <- s$LDL_C[s$scenario_id == 1][1]
    wk12 <- s %>% filter(abs(week - 12) < 0.5) %>%
      group_by(label) %>% summarise(w12 = first(LDL_C), .groups = "drop")
    fin <- s %>% group_by(label, scenario_id) %>%
      summarise(end = last(LDL_C), tg = last(VLDL_TG), hdl = last(HDL_C),
                p9 = last(P9_NG), pav = last(PAV), .groups = "drop")
    tab <- fin %>% left_join(wk12, by = "label") %>% arrange(scenario_id) %>%
      transmute(Regimen = label,
                `LDL wk12` = round(w12, 1),
                `LDL end` = round(end, 1),
                `LDL %` = round((end - bl) / bl * 100, 1),
                `TG %` = round((tg - s$VLDL_TG[1]) / s$VLDL_TG[1] * 100, 1),
                `HDL %` = round((hdl - s$HDL_C[1]) / s$HDL_C[1] * 100, 1),
                `PCSK9 %` = round((p9 - s$P9_NG[1]) / s$P9_NG[1] * 100, 1),
                `PAV end` = round(pav, 2))
    datatable(tab, rownames = FALSE, options = list(pageLength = 14, dom = "t"))
  })

  # ── Tab 6 ─────────────────────────────────────────────────────────────────
  output$p_pcsk9 <- renderPlot({
    d <- sim()
    long <- d %>% transmute(week, Free = P9_NG, Total = P9_TOT) %>%
      pivot_longer(-week)
    ggplot(long, aes(week, value, colour = name)) +
      geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL[c(7, 6)]) +
      labs(title = "Plasma PCSK9", x = "Week", y = "ng/mL") +
      THEME
  })

  output$p_ldlr <- renderPlot({
    d <- sim()
    long <- d %>%
      transmute(week, `LDL receptor` = LDLR, `SREBP-2 activity` = srebp,
                `Hepatic cholesterol` = CHOL_HEP) %>%
      pivot_longer(-week)
    ggplot(long, aes(week, value, colour = name)) +
      geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL[c(4, 2, 6)]) +
      labs(title = "The regulatory loop",
           subtitle = "Falling hepatic cholesterol raises SREBP-2, which raises the LDL receptor",
           x = "Week", y = "Relative to baseline") +
      THEME
  })

  output$p_engage <- renderPlot({
    d <- sim()
    long <- d %>%
      transmute(week,
                `Statin: cholesterol synthesis` = inh_st,
                `Bempedoic acid: ATP-citrate lyase` = inh_bmp,
                `Ezetimibe: NPC1L1 absorption` = fr_eze,
                `Inclisiran: PCSK9 mRNA` = silence,
                `Fenofibrate: PPAR-alpha` = ppar) %>%
      pivot_longer(-week) %>%
      group_by(name) %>% filter(max(value) > 1e-9) %>% ungroup()
    validate(need(nrow(long) > 0,
                  "No small-molecule or RNAi drug selected."))
    ggplot(long, aes(week, value, colour = name)) +
      geom_line(linewidth = 1) +
      scale_y_continuous(labels = percent_format(accuracy = 1),
                         limits = c(0, 1)) +
      scale_colour_manual(values = PAL[2:7]) +
      guides(colour = guide_legend(ncol = 2)) +
      labs(title = "Fractional target engagement", x = "Week", y = NULL) +
      THEME
  })

  # ── Tab 7 ─────────────────────────────────────────────────────────────────
  OBS_DR <- data.frame(
    statin = c(rep("Atorvastatin", 4), rep("Rosuvastatin", 3)),
    dose   = c(10, 20, 40, 80, 10, 20, 40),
    pct    = c(-37, -43, -49, -55, -46, -52, -55))

  output$p_dr <- renderPlot({
    dr <- dose_resp()
    ggplot(dr, aes(dose, pct, colour = statin)) +
      geom_line(linewidth = 1) + geom_point(size = 2.4) +
      geom_point(data = OBS_DR, aes(dose, pct, colour = statin),
                 shape = 17, size = 4, alpha = 0.8) +
      scale_x_log10(breaks = c(5, 10, 20, 40, 80)) +
      scale_colour_manual(values = PAL[c(6, 7)]) +
      labs(title = "Statin dose-response at week 12",
           subtitle = "Lines and circles: model.  Triangles: CURVES (atorvastatin) and STELLAR (rosuvastatin)",
           x = "Daily dose (mg, log scale)",
           y = "LDL-C change from baseline (%)") +
      THEME
  })

  output$tbl_dr <- renderTable({
    dr <- dose_resp()
    m <- merge(dr, OBS_DR, by = c("statin", "dose"),
               suffixes = c("_model", "_obs"), all.x = TRUE)
    data.frame(Statin = m$statin, `Dose mg` = m$dose,
               Model = sprintf("%.1f %%", m$pct_model),
               Published = ifelse(is.na(m$pct_obs), "-",
                                  sprintf("%.0f %%", m$pct_obs)),
               Difference = ifelse(is.na(m$pct_obs), "-",
                                   sprintf("%+.1f", m$pct_model - m$pct_obs)),
               check.names = FALSE)
  }, striped = TRUE, width = "100%")

  # ── Tab 8 ─────────────────────────────────────────────────────────────────
  output$txt_cmt <- renderPrint({
    print(mrgsolve::init(MOD))
  })

  output$dt_par <- renderDT({
    p <- as.list(mrgsolve::param(MOD))
    datatable(data.frame(Parameter = names(p),
                         Value = unlist(p, use.names = FALSE)),
              rownames = FALSE, options = list(pageLength = 15))
  })
}

shinyApp(ui, server)
