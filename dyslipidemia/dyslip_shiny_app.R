# =============================================================================
# Dyslipidemia QSP Model — Shiny dashboard
# 이상지질혈증 QSP 모델 대시보드
#
# Version : 2.0.0  (2026-12-18 validation rebuild)
#
# v1 of this app did not use the QSP model at all: it carried its own
# hard-coded table of percent LDL-C reductions per drug and dose, so the
# dashboard and the mrgsolve model could never disagree because they were
# never connected.  Its Pooled Cohort Equations also used -29.799 as the mean
# for white women (that is the ln(age) coefficient, not the mean), which
# inflated every womans 10-year ASCVD risk by a factor of ~1.9.
#
# v2 sources dyslip_mrgsolve_model.R and every number on every tab is a
# read-out of the simulated ODE system.
#
# Run with:  shiny::runApp("dyslip_shiny_app.R")
# =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(DT)
  library(scales)
})

# --- The QSP model is the single source of truth for this dashboard ---------
# sys.nframe() is non-zero here, so sourcing does not trigger the model file's
# own demonstration block.
source("dyslip_mrgsolve_model.R")

if (file.exists("dyslip_fitted_params.rds")) {
  mod <- param(mod, as.list(readRDS("dyslip_fitted_params.rds")))
}

# =============================================================================
# Helpers
# =============================================================================

#' 10-year ASCVD risk, Pooled Cohort Equations (Goff 2014 Circulation).
#' The group means are -29.18 (white women) and 61.18 (white men); using the
#' ln(age) coefficient in place of the womens mean was the v1 bug.
compute_pce_risk <- function(age, sex, total_chol, hdl_c, sbp,
                             bp_treatment = FALSE, diabetes = FALSE,
                             smoker = FALSE) {
  age <- min(max(age, 40), 79)
  ln_age <- log(age); ln_tc <- log(total_chol); ln_hdl <- log(hdl_c)
  ln_sbp_tx   <- if (bp_treatment) log(sbp) else 0
  ln_sbp_notx <- if (!bp_treatment) log(sbp) else 0
  dm <- as.numeric(diabetes); smk <- as.numeric(smoker)

  if (sex == "Female") {
    s <- (-29.799 * ln_age + 4.884 * ln_age^2 + 13.540 * ln_tc
          - 3.114 * ln_age * ln_tc - 13.578 * ln_hdl + 3.149 * ln_age * ln_hdl
          + 2.019 * ln_sbp_tx + 1.957 * ln_sbp_notx
          + 7.574 * smk - 1.665 * ln_age * smk + 0.661 * dm)
    s0 <- 0.9665; mean_coef <- -29.18
  } else {
    s <- (12.344 * ln_age + 11.853 * ln_tc - 2.664 * ln_age * ln_tc
          - 7.990 * ln_hdl + 1.769 * ln_age * ln_hdl
          + 1.797 * ln_sbp_tx + 1.764 * ln_sbp_notx
          + 7.837 * smk - 1.795 * ln_age * smk + 0.658 * dm)
    s0 <- 0.9144; mean_coef <- 61.18
  }
  r <- (1 - s0^exp(s - mean_coef)) * 100
  pmax(0.1, pmin(r, 99))
}

#' LDL-C goal by risk category (ESC/EAS 2019 and ACC/AHA 2018).
LDL_GOALS <- list(
  "Very high" = list(esc = 55, acc = 70),
  "High"      = list(esc = 70, acc = 100),
  "Moderate"  = list(esc = 100, acc = 130),
  "Low"       = list(esc = 116, acc = 160)
)

#' CTT: each 1 mmol/L (38.7 mg/dL) LDL-C reduction cuts major vascular events
#' by ~22 % per year of treatment (Baigent 2010 Lancet).
ctt_rrr <- function(delta_ldl_mgdl, years = 5) {
  rr_per_year <- 0.78^(delta_ldl_mgdl / 38.7)
  # The benefit accrues with duration; the first year is attenuated.
  eff_years <- max(years - 0.5, 0)
  rr <- 0.78^((delta_ldl_mgdl / 38.7) * min(eff_years / 5, 1.3))
  (1 - rr) * 100
}

STATIN_CHOICES <- c("None" = "none", "Atorvastatin" = "atorvastatin",
                    "Rosuvastatin" = "rosuvastatin",
                    "Simvastatin" = "simvastatin", "Pravastatin" = "pravastatin")
STATIN_DOSES <- list(
  atorvastatin = c(10, 20, 40, 80), rosuvastatin = c(5, 10, 20, 40),
  simvastatin  = c(10, 20, 40),     pravastatin  = c(10, 20, 40, 80))

PALETTE <- c("#4C78A8", "#F58518", "#54A24B", "#E45756", "#72B7B2",
             "#B279A2", "#FF9DA6", "#9D755D")

theme_qsp <- function(base = 12) {
  theme_minimal(base_size = base) +
    theme(panel.grid.minor = element_blank(),
          plot.title = element_text(face = "bold", size = base + 1),
          legend.position = "bottom",
          legend.title = element_blank())
}

# =============================================================================
# UI
# =============================================================================
ui <- fluidPage(
  title = "Dyslipidemia QSP Dashboard",
  tags$head(tags$style(HTML("
    body { background:#f7f8fa; }
    .kpi { background:#fff; border:1px solid #e3e6eb; border-radius:8px;
           padding:12px 14px; margin-bottom:10px; }
    .kpi .v { font-size:24px; font-weight:700; color:#1f3b57; }
    .kpi .l { font-size:12px; color:#6b7684; text-transform:uppercase;
              letter-spacing:.04em; }
    .kpi .s { font-size:12px; color:#8a94a2; }
    .well { background:#fff; }
    h4 { color:#1f3b57; font-weight:600; }
  "))),

  titlePanel("Dyslipidemia QSP Model — Interactive Dashboard"),
  tags$p(style = "color:#6b7684;margin-top:-10px;",
         "이상지질혈증 정량적 시스템 약리학 모델 · every panel is a read-out of the ",
         tags$code("dyslip_mrgsolve_model.R"), " ODE system (35 compartments)."),

  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("age", "Age (years)", 40, 79, 58, 1),
      radioButtons("sex", "Sex", c("Male", "Female"), inline = TRUE),
      sliderInput("ldl_bl", "Baseline LDL-C (mg/dL)", 70, 300, 130, 5),
      sliderInput("hdl_bl", "Baseline HDL-C (mg/dL)", 20, 90, 48, 1),
      sliderInput("tg_bl", "Baseline triglycerides (mg/dL)", 50, 500, 130, 10),
      sliderInput("sbp", "Systolic BP (mmHg)", 90, 200, 135, 5),
      checkboxInput("bp_tx", "On antihypertensive therapy", FALSE),
      checkboxInput("dm", "Diabetes mellitus", FALSE),
      checkboxInput("smoke", "Current smoker", FALSE),
      selectInput("risk_cat", "Risk category (for LDL-C goal)",
                  names(LDL_GOALS), selected = "High"),

      hr(), h4("Regimen"),
      selectInput("statin", "Statin", STATIN_CHOICES, selected = "atorvastatin"),
      uiOutput("statin_dose_ui"),
      checkboxInput("eze", "Ezetimibe 10 mg QD", FALSE),
      selectInput("mab", "PCSK9 monoclonal antibody",
                  c("None" = "none", "Evolocumab 140 mg Q2W" = "evo140",
                    "Evolocumab 420 mg QM" = "evo420",
                    "Alirocumab 75 mg Q2W" = "ali75",
                    "Alirocumab 150 mg Q2W" = "ali150"), selected = "none"),
      checkboxInput("incl", "Inclisiran 284 mg (day 1, 90, then Q6M)", FALSE),
      checkboxInput("bemp", "Bempedoic acid 180 mg QD", FALSE),
      checkboxInput("feno", "Fenofibrate 145 mg QD", FALSE),
      checkboxInput("seq", "Bile acid sequestrant (colesevelam)", FALSE),

      hr(),
      sliderInput("days", "Simulation horizon (days)", 90, 720, 365, 30),
      helpText("Inclisiran needs a horizon of at least 540 days to show a full",
               "Q6M dosing interval.")
    ),

    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("Patient profile",  icon = icon("user"),      br(), uiOutput("kpi_profile"),  fluidRow(column(7, plotOutput("p_profile", height = "330px")), column(5, tableOutput("t_profile")))),
        tabPanel("Pharmacokinetics", icon = icon("flask"),     br(), uiOutput("kpi_pk"),       plotOutput("p_pk", height = "430px"), br(), tableOutput("t_pk")),
        tabPanel("Lipid response",   icon = icon("chart-line"),br(), uiOutput("kpi_pd"),       plotOutput("p_pd", height = "430px")),
        tabPanel("Mechanism",        icon = icon("sitemap"),   br(), uiOutput("kpi_mech"),     plotOutput("p_mech", height = "430px"), br(), tags$p(style="color:#6b7684;", "LDLR relative is surface LDL-receptor density as a multiple of the untreated baseline. phi is the fraction of internalised receptors that PCSK9 diverts to the lysosome instead of recycling; it is the single node through which every PCSK9-directed drug acts.")),
        tabPanel("Clinical endpoints", icon = icon("heart-pulse"), br(), uiOutput("kpi_clin"), fluidRow(column(6, plotOutput("p_goal", height = "330px")), column(6, plotOutput("p_risk", height = "330px")))),
        tabPanel("Scenario comparison", icon = icon("layer-group"), br(), DTOutput("t_scen"), br(), plotOutput("p_scen", height = "460px")),
        tabPanel("Atherosclerosis",  icon = icon("notes-medical"), br(), uiOutput("kpi_ather"), plotOutput("p_ather", height = "430px")),
        tabPanel("Calibration",      icon = icon("clipboard-check"), br(), uiOutput("calib_note"), DTOutput("t_calib"))
      )
    )
  )
)

# =============================================================================
# Server
# =============================================================================
server <- function(input, output, session) {

  output$statin_dose_ui <- renderUI({
    st <- iv(input$statin, "atorvastatin")
    if (identical(st, "none")) return(NULL)
    d <- STATIN_DOSES[[st]]
    selectInput("statin_dose", "Statin dose (mg QD)", d,
                selected = if (40 %in% d) 40 else d[length(d)])
  })

  # Small helper: fall back to the UI default when an input is not yet set.
  # Without this the first reactive flush (and shiny::testServer, which does
  # not populate inputs from the UI) hits NULL and every panel shows an error.
  iv <- function(x, default) if (is.null(x) || length(x) != 1 || is.na(x)) default else x

  patient <- reactive({
    list(LDL_BL = iv(input$ldl_bl, 130),
         HDL_BL = iv(input$hdl_bl, 48),
         TG_BL  = iv(input$tg_bl, 130))
  })

  # --- Assemble the regimen from the sidebar ------------------------------
  regimen <- reactive({
    d <- iv(input$days, 365)
    st <- iv(input$statin, "atorvastatin")
    mb <- iv(input$mab, "none")
    parts <- list()
    if (!identical(st, "none")) {
      dose <- iv(suppressWarnings(as.numeric(input$statin_dose)),
                 STATIN_DOSES[[st]][1])
      parts <- c(parts, list(rx_statin(st, dose, days = d)))
    }
    if (isTRUE(input$eze))  parts <- c(parts, list(rx_eze(days = d)))
    if (!identical(mb, "none")) {
      m <- switch(mb,
                  evo140 = list("evolocumab", 140, 14),
                  evo420 = list("evolocumab", 420, 28),
                  ali75  = list("alirocumab", 75, 14),
                  ali150 = list("alirocumab", 150, 14))
      parts <- c(parts, list(rx_mab(m[[1]], m[[2]], m[[3]], days = d)))
    }
    if (isTRUE(input$incl)) parts <- c(parts, list(rx_incl(284, days = d)))
    if (isTRUE(input$bemp)) parts <- c(parts, list(rx_bemp(days = d)))
    if (isTRUE(input$feno)) parts <- c(parts, list(rx_feno(days = d)))
    if (isTRUE(input$seq))  parts <- c(parts, list(rx_seq(days = d)))
    do.call(combine_rx, parts)
  })

  sim <- reactive({
    sim_rx(regimen(), days = iv(input$days, 365), delta = 6,
           patient = patient()) %>% mutate(day = time / 24)
  })

  sim_untreated <- reactive({
    sim_rx(combine_rx(), days = iv(input$days, 365), delta = 6,
           patient = patient()) %>% mutate(day = time / 24)
  })

  final <- reactive({ s <- sim(); s[nrow(s), ] })
  base  <- reactive({ s <- sim(); s[1, ] })

  kpi <- function(label, value, sub = NULL) {
    div(class = "kpi", div(class = "l", label), div(class = "v", value),
        if (!is.null(sub)) div(class = "s", sub))
  }
  pct <- function(a, b) sprintf("%+.1f %%", (a - b) / b * 100)

  # ── Patient profile ──────────────────────────────────────────────────────
  output$kpi_profile <- renderUI({
    b <- base()
    fluidRow(
      column(3, kpi("Baseline LDL-C", sprintf("%.0f", b$LDLC), "mg/dL")),
      column(3, kpi("Baseline non-HDL-C", sprintf("%.0f", b$NONHDL), "mg/dL")),
      column(3, kpi("Baseline apoB", sprintf("%.0f", b$APOB), "mg/dL")),
      column(3, kpi("10-year ASCVD risk",
                    sprintf("%.1f %%", compute_pce_risk(
                      iv(input$age, 58), iv(input$sex, "Male"), b$TOTALC,
                      b$HDLC, iv(input$sbp, 135), isTRUE(input$bp_tx),
                      isTRUE(input$dm), isTRUE(input$smoke))),
                    "Pooled Cohort Equations")))
  })

  output$p_profile <- renderPlot({
    b <- base()
    d <- tibble(
      Fraction = factor(c("LDL-C", "IDL-C", "VLDL-C", "HDL-C"),
                        levels = c("HDL-C", "VLDL-C", "IDL-C", "LDL-C")),
      mgdL = c(b$LDLC, b$IDLC, b$VLDLC, b$HDLC))
    ggplot(d, aes(Fraction, mgdL, fill = Fraction)) +
      geom_col(width = .65) +
      geom_text(aes(label = sprintf("%.0f", mgdL)), hjust = -0.2, size = 4) +
      coord_flip() + scale_fill_manual(values = PALETTE) +
      expand_limits(y = max(d$mgdL) * 1.15) +
      labs(title = "Baseline cholesterol distribution", x = NULL,
           y = "mg/dL") +
      theme_qsp() + theme(legend.position = "none")
  })

  output$t_profile <- renderTable({
    b <- base(); g <- LDL_GOALS[[iv(input$risk_cat, "High")]]
    data.frame(
      Measure = c("Total cholesterol", "LDL-C", "HDL-C", "Triglycerides",
                  "Non-HDL-C", "ApoB", "Lp(a)", "Free PCSK9",
                  "LDL-C goal (ESC/EAS)", "LDL-C goal (ACC/AHA)"),
      Value = c(sprintf("%.0f mg/dL", b$TOTALC), sprintf("%.0f mg/dL", b$LDLC),
                sprintf("%.0f mg/dL", b$HDLC), sprintf("%.0f mg/dL", b$TG),
                sprintf("%.0f mg/dL", b$NONHDL), sprintf("%.0f mg/dL", b$APOB),
                sprintf("%.0f mg/dL", b$LPA), sprintf("%.0f ng/mL", b$PCSK9_ng),
                sprintf("< %d mg/dL", g$esc), sprintf("< %d mg/dL", g$acc)),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")

  # ── Pharmacokinetics ─────────────────────────────────────────────────────
  pk_long <- reactive({
    s <- sim()
    d <- list()
    if (!identical(iv(input$statin, "atorvastatin"), "none"))
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$C_STAT,
                                 drug = "Statin, plasma (ng/mL)")
    if (!identical(iv(input$mab, "none"), "none"))
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$C_MAB_ug,
                                 drug = "PCSK9 mAb (ug/mL)")
    if (isTRUE(input$eze))
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$C_EZE,
                                 drug = "Ezetimibe, plasma (ng/mL)")
    if (isTRUE(input$incl)) {
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$C_INCL,
                                 drug = "Inclisiran, plasma (ng/mL)")
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$A_INCL_L,
                                 drug = "Inclisiran, hepatic RISC pool (mg)")
    }
    if (isTRUE(input$bemp))
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$C_BEMP,
                                 drug = "Bempedoic acid (mg/L)")
    if (isTRUE(input$feno))
      d[[length(d)+1]] <- tibble(day = s$day, conc = s$C_FENO,
                                 drug = "Fenofibric acid (mg/L)")
    if (!length(d)) return(NULL)
    bind_rows(d)
  })

  output$kpi_pk <- renderUI({
    s <- sim()
    items <- list()
    if (!identical(iv(input$statin, "atorvastatin"), "none"))
      items <- c(items, list(kpi("Statin Cmax", sprintf("%.1f", max(s$C_STAT)), "ng/mL, plasma")))
    if (!identical(iv(input$mab, "none"), "none"))
      items <- c(items, list(kpi("mAb Cmax", sprintf("%.1f", max(s$C_MAB_ug)), "ug/mL")))
    if (isTRUE(input$incl))
      items <- c(items, list(kpi("Hepatic siRNA", sprintf("%.2f", s$A_INCL_L[nrow(s)]), "mg, RISC-loaded")))
    if (!length(items))
      return(tags$p(style = "color:#6b7684;", "No drug selected."))
    do.call(fluidRow, lapply(items, function(i) column(3, i)))
  })

  output$p_pk <- renderPlot({
    d <- pk_long()
    validate(need(!is.null(d), "Select at least one drug in the sidebar."))
    ggplot(d, aes(day, conc, colour = drug)) +
      geom_line(linewidth = .8) +
      facet_wrap(~drug, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = PALETTE) +
      labs(title = "Simulated drug exposure", x = "Day", y = NULL) +
      theme_qsp() + theme(legend.position = "none")
  })

  output$t_pk <- renderTable({
    d <- pk_long(); if (is.null(d)) return(NULL)
    d %>% group_by(Drug = drug) %>%
      summarise(Cmax = sprintf("%.3g", max(conc)),
                `Cmin (last 30 d)` = sprintf("%.3g", min(conc[day >= max(day) - 30])),
                `Final` = sprintf("%.3g", conc[which.max(day)]), .groups = "drop")
  }, striped = TRUE, width = "100%")

  # ── Lipid response ───────────────────────────────────────────────────────
  output$kpi_pd <- renderUI({
    b <- base(); f <- final()
    fluidRow(
      column(3, kpi("LDL-C", sprintf("%.0f mg/dL", f$LDLC), pct(f$LDLC, b$LDLC))),
      column(3, kpi("Non-HDL-C", sprintf("%.0f mg/dL", f$NONHDL), pct(f$NONHDL, b$NONHDL))),
      column(3, kpi("Triglycerides", sprintf("%.0f mg/dL", f$TG), pct(f$TG, b$TG))),
      column(3, kpi("HDL-C", sprintf("%.0f mg/dL", f$HDLC), pct(f$HDLC, b$HDLC))))
  })

  output$p_pd <- renderPlot({
    s <- sim(); u <- sim_untreated(); g <- LDL_GOALS[[iv(input$risk_cat, "High")]]
    d <- bind_rows(
      s %>% select(day, LDLC, NONHDL, TG, HDLC, APOB) %>%
        pivot_longer(-day) %>% mutate(arm = "Selected regimen"),
      u %>% select(day, LDLC, NONHDL, TG, HDLC, APOB) %>%
        pivot_longer(-day) %>% mutate(arm = "Untreated"))
    d$name <- factor(d$name, c("LDLC", "NONHDL", "APOB", "TG", "HDLC"),
                     c("LDL-C", "Non-HDL-C", "ApoB", "Triglycerides", "HDL-C"))
    goal <- tibble(name = factor("LDL-C", levels = levels(d$name)),
                   y = c(g$esc, g$acc))
    ggplot(d, aes(day, value, colour = arm)) +
      geom_hline(data = goal, aes(yintercept = y), linetype = "dashed",
                 colour = "#E45756", linewidth = .4) +
      geom_line(linewidth = .9) +
      facet_wrap(~name, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = c("Untreated" = "#9aa5b1",
                                     "Selected regimen" = "#4C78A8")) +
      labs(title = "Lipid response over time",
           subtitle = "Dashed red lines on the LDL-C panel are the ESC/EAS and ACC/AHA goals",
           x = "Day", y = "mg/dL") +
      theme_qsp()
  })

  # ── Mechanism ────────────────────────────────────────────────────────────
  output$kpi_mech <- renderUI({
    b <- base(); f <- final()
    fluidRow(
      column(3, kpi("Surface LDLR", sprintf("%.2f x", f$LDLR_REL), "relative to untreated")),
      column(3, kpi("SREBP-2 activity", sprintf("%.2f x", f$SREBP), "relative to untreated")),
      column(3, kpi("Free PCSK9", sprintf("%.0f ng/mL", f$PCSK9_ng), pct(f$PCSK9_nM, b$PCSK9_nM))),
      column(3, kpi("LDLR degraded fraction", sprintf("%.2f", f$PHI), sprintf("baseline %.2f", b$PHI))))
  })

  output$p_mech <- renderPlot({
    s <- sim()
    d <- s %>%
      transmute(day,
                `Surface LDLR (x baseline)` = LDLR_REL,
                `SREBP-2 activity (x baseline)` = SREBP,
                `Free PCSK9 (ng/mL)` = PCSK9_ng,
                `PCSK9-mAb complex (nM)` = PCSK9_CXnM,
                `Hepatic sterol pool (x baseline)` = CHOLHEP,
                `LDLR degraded fraction (phi)` = PHI) %>%
      pivot_longer(-day)
    ggplot(d, aes(day, value, colour = name)) +
      geom_line(linewidth = .85) +
      facet_wrap(~name, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = PALETTE) +
      labs(title = "Mechanistic drivers", x = "Day", y = NULL) +
      theme_qsp() + theme(legend.position = "none")
  })

  # ── Clinical endpoints ───────────────────────────────────────────────────
  risk_pair <- reactive({
    b <- base(); f <- final()
    ag <- iv(input$age, 58); sx <- iv(input$sex, "Male")
    sb <- iv(input$sbp, 135)
    r0 <- compute_pce_risk(ag, sx, b$TOTALC, b$HDLC, sb,
                           isTRUE(input$bp_tx), isTRUE(input$dm), isTRUE(input$smoke))
    r1 <- compute_pce_risk(ag, sx, f$TOTALC, f$HDLC, sb,
                           isTRUE(input$bp_tx), isTRUE(input$dm), isTRUE(input$smoke))
    list(r0 = r0, r1 = r1, dldl = b$LDLC - f$LDLC)
  })

  output$kpi_clin <- renderUI({
    b <- base(); f <- final(); rp <- risk_pair()
    g <- LDL_GOALS[[iv(input$risk_cat, "High")]]
    rrr <- ctt_rrr(rp$dldl, years = 5)
    arr <- rp$r0 * rrr / 100
    fluidRow(
      column(3, kpi("LDL-C reduction", sprintf("%.0f mg/dL", rp$dldl),
                    sprintf("%.1f mmol/L", rp$dldl / 38.7))),
      column(3, kpi("ESC/EAS goal", if (f$LDLC < g$esc) "Reached" else "Not reached",
                    sprintf("%.0f vs < %d mg/dL", f$LDLC, g$esc))),
      column(3, kpi("CTT relative risk reduction", sprintf("%.0f %%", rrr),
                    "major vascular events, 5 y")),
      column(3, kpi("Number needed to treat",
                    if (arr > 0) sprintf("%.0f", 100 / arr) else "n/a",
                    "5 years, one event prevented")))
  })

  output$p_goal <- renderPlot({
    s <- sim(); g <- LDL_GOALS[[iv(input$risk_cat, "High")]]
    ggplot(s, aes(day, LDLC)) +
      geom_ribbon(aes(ymin = 0, ymax = LDLC), fill = "#4C78A8", alpha = .12) +
      geom_line(colour = "#4C78A8", linewidth = 1) +
      geom_hline(yintercept = g$esc, linetype = "dashed", colour = "#E45756") +
      geom_hline(yintercept = g$acc, linetype = "dotted", colour = "#F58518") +
      annotate("text", x = max(s$day), y = g$esc, hjust = 1, vjust = -0.5,
               size = 3.4, colour = "#E45756",
               label = sprintf("ESC/EAS < %d", g$esc)) +
      annotate("text", x = max(s$day), y = g$acc, hjust = 1, vjust = -0.5,
               size = 3.4, colour = "#F58518",
               label = sprintf("ACC/AHA < %d", g$acc)) +
      labs(title = "LDL-C versus guideline goals", x = "Day", y = "LDL-C (mg/dL)") +
      theme_qsp()
  })

  output$p_risk <- renderPlot({
    rp <- risk_pair()
    d <- tibble(Arm = factor(c("Untreated", "On treatment"),
                             levels = c("Untreated", "On treatment")),
                Risk = c(rp$r0, rp$r1))
    ggplot(d, aes(Arm, Risk, fill = Arm)) +
      geom_col(width = .55) +
      geom_text(aes(label = sprintf("%.1f %%", Risk)), vjust = -0.4, size = 4.4) +
      scale_fill_manual(values = c("#9aa5b1", "#54A24B")) +
      expand_limits(y = max(d$Risk) * 1.2) +
      labs(title = "10-year ASCVD risk (Pooled Cohort Equations)",
           subtitle = "Lipid inputs are taken from the simulated profile",
           x = NULL, y = "Risk (%)") +
      theme_qsp() + theme(legend.position = "none")
  })

  # ── Scenario comparison ──────────────────────────────────────────────────
  scen <- reactive({
    withProgress(message = "Simulating treatment scenarios", value = 0, {
      n <- length(SCENARIOS)
      out <- lapply(seq_along(SCENARIOS), function(i) {
        incProgress(1 / n, detail = names(SCENARIOS)[i])
        nm <- names(SCENARIOS)[i]
        d <- if (grepl("Inclisiran|ORION", nm)) 540 else 365
        s <- sim_rx(SCENARIOS[[nm]], days = d, delta = 24, patient = patient())
        b <- s[1, ]; f <- s[nrow(s), ]
        tibble(Scenario = nm,
               `LDL-C (mg/dL)` = round(f$LDLC, 1),
               `LDL-C %` = round((f$LDLC - b$LDLC) / b$LDLC * 100, 1),
               `Non-HDL %` = round((f$NONHDL - b$NONHDL) / b$NONHDL * 100, 1),
               `ApoB %` = round((f$APOB - b$APOB) / b$APOB * 100, 1),
               `TG %` = round((f$TG - b$TG) / b$TG * 100, 1),
               `HDL-C %` = round((f$HDLC - b$HDLC) / b$HDLC * 100, 1),
               `PCSK9 %` = round((f$PCSK9_nM - b$PCSK9_nM) / b$PCSK9_nM * 100, 1),
               `Lp(a) %` = round((f$LPA - b$LPA) / b$LPA * 100, 1),
               `LDLR x` = round(f$LDLR_REL, 2))
      })
      bind_rows(out)
    })
  })

  output$t_scen <- renderDT({
    datatable(scen(), rownames = FALSE,
              options = list(pageLength = 16, dom = "t", scrollX = TRUE)) %>%
      formatStyle("LDL-C %",
                  background = styleColorBar(c(-100, 0), "#cfe3f5"),
                  backgroundSize = "98% 60%",
                  backgroundRepeat = "no-repeat",
                  backgroundPosition = "center")
  })

  output$p_scen <- renderPlot({
    d <- scen() %>% mutate(Scenario = reorder(Scenario, `LDL-C %`))
    ggplot(d, aes(`LDL-C %`, Scenario, fill = `LDL-C %`)) +
      geom_col(width = .68) +
      geom_text(aes(label = sprintf("%.0f %%", `LDL-C %`)),
                hjust = ifelse(d$`LDL-C %` < -4, 1.1, -0.15), size = 3.6,
                colour = ifelse(d$`LDL-C %` < -4, "white", "#333333")) +
      scale_fill_gradient(low = "#1f3b57", high = "#cfe3f5", guide = "none") +
      labs(title = "LDL-C change from the untreated baseline, by regimen",
           subtitle = "Simulated for the patient phenotype set in the sidebar",
           x = "LDL-C change (%)", y = NULL) +
      theme_qsp()
  })

  # ── Atherosclerosis ──────────────────────────────────────────────────────
  output$kpi_ather <- renderUI({
    s <- sim(); u <- sim_untreated()
    f <- s[nrow(s), ]; b <- s[1, ]; fu <- u[nrow(u), ]
    fluidRow(
      column(3, kpi("Percent atheroma volume", sprintf("%.2f %%", f$PAVpct),
                    sprintf("%+.2f pp from baseline", f$PAVpct - b$PAVpct))),
      column(3, kpi("PAV avoided vs untreated",
                    sprintf("%.2f pp", fu$PAVpct - f$PAVpct), "over the horizon")),
      column(3, kpi("Foam-cell burden", sprintf("%.2f", f$FOAMC),
                    pct(f$FOAMC, b$FOAMC))),
      column(3, kpi("Lp(a)", sprintf("%.0f mg/dL", f$LPA), pct(f$LPA, b$LPA))))
  })

  output$p_ather <- renderPlot({
    s <- sim(); u <- sim_untreated()
    d <- bind_rows(
      s %>% transmute(day, PAVpct, FOAMC, WALL, LPA) %>%
        pivot_longer(-day) %>% mutate(arm = "Selected regimen"),
      u %>% transmute(day, PAVpct, FOAMC, WALL, LPA) %>%
        pivot_longer(-day) %>% mutate(arm = "Untreated"))
    d$name <- factor(d$name, c("PAVpct", "FOAMC", "WALL", "LPA"),
                     c("Percent atheroma volume (%)", "Foam-cell burden",
                       "Intimal LDL (mg/dL-eq)", "Lp(a) (mg/dL)"))
    ggplot(d, aes(day, value, colour = arm)) +
      geom_line(linewidth = .9) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = c("Untreated" = "#9aa5b1",
                                     "Selected regimen" = "#54A24B")) +
      labs(title = "Atherosclerosis and residual-risk biomarkers",
           x = "Day", y = NULL) +
      theme_qsp()
  })

  # ── Calibration ──────────────────────────────────────────────────────────
  calib <- reactive({
    f <- "dyslip_calibration_results.csv"
    if (!file.exists(f)) return(NULL)
    read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  })

  output$calib_note <- renderUI({
    d <- calib()
    if (is.null(d))
      return(tags$p(style = "color:#6b7684;",
                    "Run ", tags$code("Rscript dyslip_calibration_checks.R"),
                    " to generate dyslip_calibration_results.csv."))
    np <- sum(d$Pass == "PASS")
    tagList(
      fluidRow(column(4, kpi("Checks within range",
                             sprintf("%d / %d", np, nrow(d)),
                             sprintf("%.0f %%", 100 * np / nrow(d))))),
      tags$p(style = "color:#6b7684;",
             "Every row compares this ODE model with published trial or",
             "natural-history data. Rows marked MISS are documented in",
             tags$code("dyslip_validation_report.md"), "rather than hidden."))
  })

  output$t_calib <- renderDT({
    d <- calib()
    validate(need(!is.null(d), "No calibration results file found."))
    datatable(d, rownames = FALSE,
              options = list(pageLength = 40, dom = "tp", scrollX = TRUE)) %>%
      formatStyle("Pass", target = "row",
                  backgroundColor = styleEqual(c("PASS", "MISS"),
                                               c("#f3faf4", "#fdf4f4")))
  })
}

shinyApp(ui, server)
