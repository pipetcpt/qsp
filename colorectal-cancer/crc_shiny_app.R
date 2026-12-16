## =============================================================================
## Colorectal Cancer QSP — Shiny dashboard (v2.0, rebuilt 2026-12-15)
##
## v1 embedded a *second*, different model inside the app and needed
## shinydashboard, plotly and DT, none of which is part of this library's
## stack.  v2 sources the single mrgsolve model in crc_mrgsolve_model.R and
## uses only shiny, mrgsolve, dplyr, tidyr and ggplot2.
##
## Run with:  shiny::runApp("crc_shiny_app.R")
## =============================================================================

library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)

## ── load the model (never a copy of it) ──────────────────────────────────────
## runApp() sources this file into its own environment, so the guard has to be
## placed in the global environment, where the model file looks for it -
## otherwise loading the app would run all 16 virtual trials first.
assign("CRC_SOURCE_ONLY", TRUE, envir = globalenv())
CRC_SOURCE_ONLY <- TRUE
.crc_dir <- tryCatch({
  f <- normalizePath(sys.frames()[[1]]$ofile, mustWork = TRUE); dirname(f)
}, error = function(e) {
  if (file.exists("crc_mrgsolve_model.R")) "." else
    file.path(getwd(), "colorectal-cancer")
})
source(file.path(.crc_dir, "crc_mrgsolve_model.R"), local = FALSE)

REGIMENS <- c("Best supportive care"           = "bsc",
              "FOLFOX6"                        = "folfox",
              "FOLFIRI"                        = "folfiri",
              "CAPOX"                          = "capox",
              "FOLFOX + bevacizumab"           = "folfox_bev",
              "FOLFIRI + bevacizumab"          = "folfiri_bev",
              "FOLFOXIRI + bevacizumab (TRIBE)" = "folfoxiri_bev",
              "FOLFIRI + cetuximab"            = "folfiri_ctx",
              "Pembrolizumab"                  = "pembro",
              "Regorafenib"                    = "rego",
              "Trifluridine/tipiracil"         = "tas102")

build_regimen <- function(key, bsa, wt, n_cycles = 26) {
  switch(key,
    bsc           = reg_none(),
    folfox        = reg_FOLFOX(n_cycles, bsa),
    folfiri       = reg_FOLFIRI(n_cycles, bsa),
    capox         = reg_CAPOX(max(1, round(n_cycles * 2 / 3)), bsa),
    folfox_bev    = combine_reg(reg_FOLFOX(n_cycles, bsa), reg_BEV(n_cycles, wt)),
    folfiri_bev   = combine_reg(reg_FOLFIRI(n_cycles, bsa), reg_BEV(n_cycles, wt)),
    folfoxiri_bev = combine_reg(reg_FOLFOXIRI(min(12, n_cycles), bsa),
                                reg_5FU_MAINT(13, max(0, n_cycles - 12), bsa),
                                reg_BEV(n_cycles, wt)),
    folfiri_ctx   = combine_reg(reg_FOLFIRI(n_cycles, bsa),
                                reg_CTX(n_cycles * 2, bsa)),
    pembro        = reg_PEM(max(1, round(n_cycles * 2 / 3))),
    rego          = reg_REG(max(1, round(n_cycles / 2))),
    tas102        = reg_FTD(max(1, round(n_cycles / 2)), bsa),
    reg_none())
}

theme_crc <- function() theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

## ─────────────────────────────────────────────────────────────────────────────
## UI
## ─────────────────────────────────────────────────────────────────────────────
ui <- fluidPage(
  titlePanel("Colorectal Cancer QSP model — v2.0 (validated 2026-12-15)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("bsa", "Body surface area (m²)", 1.3, 2.4, 1.78, 0.01),
      sliderInput("wt", "Body weight (kg)", 40, 130, 74, 1),
      sliderInput("sld0", "Baseline sum of diameters (mm)", 15, 220, 62, 1),
      sliderInput("dt", "Tumour volume doubling time (days)", 20, 400, 95, 5),
      sliderInput("cea0", "Baseline CEA (ng/mL)", 1, 1000, 25, 1),
      h4("Tumour biology"),
      radioButtons("ras", "RAS/BRAF status", c("Wild type" = 1, "Mutant" = 0),
                   selected = 1, inline = TRUE),
      radioButtons("msi", "MMR status", c("MSS/pMMR" = 0, "MSI-H/dMMR" = 1),
                   selected = 0, inline = TRUE),
      sliderInput("resfrac", "Pre-existing resistant fraction", 0, 0.4, 0.01, 0.005),
      sliderInput("infilt", "Effector-T-cell infiltration (relative)", 0, 5, 0.55, 0.05),
      h4("Pharmacogenetics"),
      radioButtons("ugt", "UGT1A1 genotype",
                   c("*1/*1 or *1/*28" = 1, "*28/*28" = 0.5), selected = 1),
      h4("Therapy"),
      selectInput("reg", "Regimen", REGIMENS, selected = "folfox_bev"),
      sliderInput("ncyc", "Cycles of therapy", 1, 26, 12, 1),
      sliderInput("horizon", "Simulation horizon (days)", 120, 1095, 540, 30),
      h4("Virtual trial"),
      sliderInput("npop", "Patients per arm", 20, 300, 80, 10),
      selectInput("arms", "Arms to compare", REGIMENS, multiple = TRUE,
                  selected = c("folfox", "folfox_bev", "folfoxiri_bev")),
      actionButton("run_trial", "Run virtual trial", class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 · Patient profile",
                 h4("Simulated patient"), tableOutput("profile_tbl"),
                 h4("Dosing schedule (first 90 days)"), tableOutput("dose_tbl")),
        tabPanel("2 · Pharmacokinetics",
                 plotOutput("pk_chemo", height = "320px"),
                 plotOutput("pk_bio", height = "320px"),
                 h4("Exposure summary"), tableOutput("pk_tbl")),
        tabPanel("3 · Tumour dynamics",
                 plotOutput("pd_sld", height = "320px"),
                 plotOutput("pd_clones", height = "320px"),
                 h4("Response"), tableOutput("pd_tbl")),
        tabPanel("4 · Clinical endpoints",
                 plotOutput("ce_spider", height = "340px"),
                 h4("RECIST outcome for this patient"), tableOutput("ce_tbl"),
                 plotOutput("ce_surv", height = "300px")),
        tabPanel("5 · Biomarkers",
                 plotOutput("bm_cea", height = "300px"),
                 plotOutput("bm_ctdna", height = "300px"),
                 plotOutput("bm_target", height = "300px")),
        tabPanel("6 · Toxicity",
                 plotOutput("tox_anc", height = "320px"),
                 plotOutput("tox_neuro", height = "300px"),
                 h4("Toxicity summary"), tableOutput("tox_tbl")),
        tabPanel("7 · Scenario comparison",
                 plotOutput("cmp_sld", height = "360px"),
                 h4("Single-patient comparison across regimens"),
                 tableOutput("cmp_tbl")),
        tabPanel("8 · Virtual trial",
                 helpText("Press 'Run virtual trial' in the sidebar."),
                 tableOutput("vt_tbl"),
                 plotOutput("vt_waterfall", height = "340px"),
                 plotOutput("vt_km", height = "320px")),
        tabPanel("9 · Calibration & model",
                 h4("Calibration against published trials"),
                 tableOutput("cal_tbl"),
                 h4("Model structure"), verbatimTextOutput("model_txt"))
      )
    )
  )
)

## ─────────────────────────────────────────────────────────────────────────────
## SERVER
## ─────────────────────────────────────────────────────────────────────────────
server <- function(input, output, session) {

  ## testServer leaves unset inputs NULL, and a NULL in a data.frame() call
  ## silently drops the row; every input is therefore read through getv()
  DEFAULTS <- list(bsa = 1.78, wt = 74, sld0 = 62, dt = 95, cea0 = 25,
                   ras = "1", msi = "0", resfrac = 0.01, infilt = 0.55,
                   ugt = "1", reg = "folfox_bev", ncyc = 12, horizon = 540,
                   npop = 80, arms = c("folfox", "folfox_bev", "folfoxiri_bev"))
  getv <- function(nm) {
    v <- input[[nm]]
    if (is.null(v) || length(v) == 0 || (is.atomic(v) && all(is.na(v))))
      DEFAULTS[[nm]] else v
  }

  patient <- reactive({
    ts0 <- 4.95e8 * (getv("sld0") / 60)^3
    data.frame(
      ID = 1, BSA = getv("bsa"), WT = getv("wt"), SLD0 = getv("sld0"), TS0 = ts0,
      KG = log(2) / (getv("dt") * 24) / log(1e12 / ts0),
      RESFRAC = getv("resfrac"), EGFRESF = 0.004,
      ANTIG = if (as.numeric(getv("msi")) == 1) 3.2 else 1.0,
      INFILT = getv("infilt"), MSIH = as.numeric(getv("msi")),
      RASWT = as.numeric(getv("ras")), UGTEFF = as.numeric(getv("ugt")),
      CEA0 = getv("cea0"), CEASEC = 1, CIRC0 = 4.0, MTT = 125, KNIN = 0.011
    )
  })

  dosing <- reactive(build_regimen(getv("reg"), getv("bsa"), getv("wt"), getv("ncyc")))

  sim <- reactive({
    p <- patient()
    simulate_arm(p, function(x) build_regimen(getv("reg"), x$BSA, x$WT, getv("ncyc")),
                 end_days = getv("horizon"), delta_h = 24, fine = FALSE)
  })

  sim_fine <- reactive({
    p <- patient()
    simulate_arm(p, function(x) build_regimen(getv("reg"), x$BSA, x$WT,
                                              min(getv("ncyc"), 3)),
                 end_days = 42, fine = TRUE)
  })

  ## ── 1 · profile ───────────────────────────────────────────────────────────
  output$profile_tbl <- renderTable({
    p <- patient()
    data.frame(
      Quantity = c("Body surface area (m²)", "Weight (kg)",
                   "Baseline SLD (mm)", "Baseline tumour burden (cells)",
                   "Gompertz growth constant (1/h)", "Volume doubling time (d)",
                   "Resistant fraction at entry", "RAS/BRAF", "MMR",
                   "UGT1A1", "Baseline CEA (ng/mL)", "Regimen"),
      Value = c(sprintf("%.2f", p$BSA), sprintf("%.0f", p$WT),
                sprintf("%.0f", p$SLD0), format(signif(p$TS0, 3), big.mark = ","),
                signif(p$KG, 3), getv("dt"), sprintf("%.1f %%", 100 * p$RESFRAC),
                ifelse(p$RASWT == 1, "wild type", "mutant"),
                ifelse(p$MSIH == 1, "MSI-H / dMMR", "MSS / pMMR"),
                ifelse(p$UGTEFF == 1, "*1/*1 or *1/*28", "*28/*28"),
                sprintf("%.0f", p$CEA0),
                names(REGIMENS)[match(getv("reg"), REGIMENS)]),
      check.names = FALSE)
  })

  output$dose_tbl <- renderTable({
    d <- dosing()
    if (!nrow(d)) return(data.frame(Note = "No drug (best supportive care)"))
    cmtname <- names(mrgsolve::init(crc_mod))
    d %>%
      filter(time <= 90 * 24) %>%
      transmute(Day = round(time / 24, 2), Compartment = cmtname[cmt],
                `Dose (mg)` = round(amt, 1),
                `Infusion duration (h)` = ifelse(rate > 0,
                                                 round(amt / rate, 2), 0)) %>%
      head(40)
  })

  ## ── 2 · PK ────────────────────────────────────────────────────────────────
  output$pk_chemo <- renderPlot({
    s <- sim_fine()
    d <- s %>% select(time, CFU, COX, CIRI, CSN, CFTD) %>%
      pivot_longer(-time, names_to = "analyte", values_to = "conc") %>%
      filter(conc > 0)
    if (!nrow(d)) return(ggplot() + annotate("text", 0, 0, label = "no cytotoxic drug") +
                           theme_void())
    ggplot(d, aes(time / 24, conc, colour = analyte)) +
      geom_line(linewidth = 0.8) +
      scale_y_log10() +
      labs(x = "Day", y = "Plasma concentration (mg/L, log)",
           title = "Cytotoxic drug pharmacokinetics — first three cycles",
           colour = NULL) + theme_crc()
  })

  output$pk_bio <- renderPlot({
    s <- sim()
    d <- s %>% select(time, CBEV, CCTX, CPEM, CREG) %>%
      pivot_longer(-time, names_to = "analyte", values_to = "conc") %>%
      filter(conc > 0)
    if (!nrow(d)) return(ggplot() +
                           annotate("text", 0, 0, label = "no antibody or oral agent") +
                           theme_void())
    ggplot(d, aes(time / 24, conc, colour = analyte)) +
      geom_line(linewidth = 0.8) +
      labs(x = "Day", y = "Concentration (mg/L)",
           title = "Antibody and oral targeted-agent pharmacokinetics",
           colour = NULL) + theme_crc()
  })

  output$pk_tbl <- renderTable({
    s <- sim_fine(); sl <- sim()
    trap <- function(t, y) sum(diff(t) * (head(y, -1) + tail(y, -1)) / 2)
    data.frame(
      Analyte = c("5-FU", "ultrafilterable Pt", "irinotecan", "SN-38",
                  "bevacizumab", "cetuximab", "pembrolizumab", "regorafenib",
                  "trifluridine"),
      `Cmax (mg/L)` = signif(c(max(s$CFU), max(s$COX), max(s$CIRI), max(s$CSN),
                               max(sl$CBEV), max(sl$CCTX), max(sl$CPEM),
                               max(sl$CREG), max(s$CFTD)), 3),
      `AUC cycle 1 (mg·h/L)` = signif(c(
        trap(s$time[s$time <= 336], s$CFU[s$time <= 336]),
        trap(s$time[s$time <= 336], s$COX[s$time <= 336]),
        trap(s$time[s$time <= 336], s$CIRI[s$time <= 336]),
        trap(s$time[s$time <= 336], s$CSN[s$time <= 336]),
        NA, NA, NA, NA,
        trap(s$time[s$time <= 336], s$CFTD[s$time <= 336])), 3),
      check.names = FALSE)
  })

  ## ── 3 · tumour ────────────────────────────────────────────────────────────
  output$pd_sld <- renderPlot({
    s <- sim()
    ggplot(s, aes(time / 24, PCTSLD)) +
      geom_hline(yintercept = c(20, -30), linetype = "dashed",
                 colour = c("firebrick", "forestgreen")) +
      geom_line(linewidth = 1, colour = "#1f4e79") +
      labs(x = "Day", y = "Change in sum of diameters (%)",
           title = "RECIST target-lesion kinetics",
           caption = "dashed: +20 % progression, −30 % partial response") +
      theme_crc()
  })

  output$pd_clones <- renderPlot({
    s <- sim() %>% select(time, TS, TR, TE) %>%
      pivot_longer(-time, names_to = "clone", values_to = "cells") %>%
      mutate(clone = recode(clone, TS = "chemo-sensitive",
                            TR = "fluoropyrimidine/platinum-resistant",
                            TE = "anti-EGFR-resistant"))
    ggplot(s, aes(time / 24, pmax(cells, 1), colour = clone)) +
      geom_line(linewidth = 0.9) + scale_y_log10() +
      labs(x = "Day", y = "Tumour cells (log)", colour = NULL,
           title = "Clonal composition") + theme_crc()
  })

  output$pd_tbl <- renderTable({
    s <- sim()
    data.frame(
      Metric = c("Best change in SLD (%)", "Nadir SLD (mm)",
                 "Day of nadir", "Resistant fraction at end",
                 "Tumour burden at end (cells)"),
      Value = c(sprintf("%.1f", min(s$PCTSLD)), sprintf("%.1f", min(s$SLD)),
                sprintf("%.0f", s$time[which.min(s$SLD)] / 24),
                sprintf("%.1f %%", 100 * tail(s$RESFR, 1)),
                format(signif(tail(s$TTOTAL, 1), 3), big.mark = ",")),
      check.names = FALSE)
  })

  ## ── 4 · endpoints ─────────────────────────────────────────────────────────
  output$ce_spider <- renderPlot({
    s <- sim()
    at <- seq(0, max(s$time) / 24, by = 56)
    sld <- stats::approx(s$time / 24, s$SLD, xout = at, rule = 2)$y
    d <- data.frame(day = at, pct = (sld - sld[1]) / sld[1] * 100)
    ggplot(d, aes(day, pct)) +
      geom_hline(yintercept = c(20, -30), linetype = "dashed",
                 colour = c("firebrick", "forestgreen")) +
      geom_line(colour = "#1f4e79") + geom_point(size = 2) +
      labs(x = "Day", y = "Change from baseline (%)",
           title = "Simulated 8-weekly imaging") + theme_crc()
  })

  output$ce_tbl <- renderTable({
    p <- patient(); s <- sim()
    r <- recist_engine(s, p, seed = 7)
    data.frame(
      Endpoint = c("Best overall response", "Time to progression (months)",
                   "Progression event", "Best % change",
                   "Change at week 8 (%)"),
      Value = c(as.character(r$BOR), sprintf("%.1f", r$t_pfs / 30.44),
                ifelse(r$pfs_event == 1, "yes", "censored"),
                sprintf("%.1f", r$best_pct), sprintf("%.1f", r$wk8_pct)),
      check.names = FALSE)
  })

  output$ce_surv <- renderPlot({
    s <- sim()
    ggplot(s, aes(time / 24, SURV)) + geom_line(linewidth = 1, colour = "#7b1f1f") +
      coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Day", y = "Survival probability",
           title = "Tumour-burden-driven survival for this patient") + theme_crc()
  })

  ## ── 5 · biomarkers ────────────────────────────────────────────────────────
  output$bm_cea <- renderPlot({
    ggplot(sim(), aes(time / 24, CEA)) +
      geom_line(linewidth = 1, colour = "#8e44ad") + scale_y_log10() +
      labs(x = "Day", y = "CEA (ng/mL, log)", title = "CEA kinetics") + theme_crc()
  })

  output$bm_ctdna <- renderPlot({
    ggplot(sim(), aes(time / 24, pmax(CTD, 1e-3))) +
      geom_line(linewidth = 1, colour = "#148f77") + scale_y_log10() +
      labs(x = "Day", y = "ctDNA (mutant copies/mL, log)",
           title = "Circulating tumour DNA") + theme_crc()
  })

  output$bm_target <- renderPlot({
    d <- sim() %>% select(time, VEGF, VASC, EGFROCC, PD1OCC, CD8) %>%
      pivot_longer(-time, names_to = "marker", values_to = "value")
    ggplot(d, aes(time / 24, value)) + geom_line(linewidth = 0.8) +
      facet_wrap(~marker, scales = "free_y") +
      labs(x = "Day", y = NULL,
           title = "Free VEGF, vascular support, target occupancy, CD8 tone") +
      theme_crc()
  })

  ## ── 6 · toxicity ──────────────────────────────────────────────────────────
  output$tox_anc <- renderPlot({
    ggplot(sim(), aes(time / 24, CIRC)) +
      geom_hline(yintercept = c(1.0, 0.5), linetype = "dashed",
                 colour = c("darkorange", "firebrick")) +
      geom_line(linewidth = 0.9, colour = "#2c3e50") +
      labs(x = "Day", y = "ANC (10⁹/L)",
           title = "Neutrophils (Friberg transit model)",
           caption = "dashed: grade 3 (1.0) and grade 4 (0.5) thresholds") +
      theme_crc()
  })

  output$tox_neuro <- renderPlot({
    ggplot(sim(), aes(time / 24, NEURO)) +
      geom_hline(yintercept = 1, linetype = "dashed", colour = "firebrick") +
      geom_line(linewidth = 0.9, colour = "#b9770e") +
      labs(x = "Day", y = "Cumulative neuropathy (relative)",
           title = "Oxaliplatin neuropathy",
           caption = "dashed: grade ≥2 threshold") + theme_crc()
  })

  output$tox_tbl <- renderTable({
    s <- sim()
    data.frame(
      Metric = c("ANC nadir (10⁹/L)", "Grade 3 neutropenia reached",
                 "Grade 4 neutropenia reached", "Peak neuropathy index",
                 "Grade ≥2 neuropathy reached"),
      Value = c(sprintf("%.2f", min(s$CIRC)),
                ifelse(min(s$CIRC) < 1.0, "yes", "no"),
                ifelse(min(s$CIRC) < 0.5, "yes", "no"),
                sprintf("%.2f", max(s$NEURO)),
                ifelse(max(s$NEURO) > 1, "yes", "no")),
      check.names = FALSE)
  })

  ## ── 7 · scenario comparison ───────────────────────────────────────────────
  cmp <- reactive({
    p <- patient()
    keys <- if (length(getv("arms"))) getv("arms") else c("folfox", "folfox_bev")
    do.call(rbind, lapply(keys, function(k) {
      s <- simulate_arm(p, function(x) build_regimen(k, x$BSA, x$WT, getv("ncyc")),
                        end_days = getv("horizon"), delta_h = 24)
      s$regimen <- names(REGIMENS)[match(k, REGIMENS)]
      s
    }))
  })

  output$cmp_sld <- renderPlot({
    ggplot(cmp(), aes(time / 24, PCTSLD, colour = regimen)) +
      geom_hline(yintercept = c(20, -30), linetype = "dashed",
                 colour = c("firebrick", "forestgreen")) +
      geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Change in SLD (%)", colour = NULL,
           title = "Regimen comparison in one patient") + theme_crc()
  })

  output$cmp_tbl <- renderTable({
    cmp() %>% group_by(regimen) %>%
      summarise(`Best change (%)` = round(min(PCTSLD), 1),
                `Nadir day` = round(time[which.min(SLD)] / 24),
                `ANC nadir` = round(min(CIRC), 2),
                `Survival at end` = round(tail(SURV, 1), 3), .groups = "drop") %>%
      as.data.frame()
  })

  ## ── 8 · virtual trial ─────────────────────────────────────────────────────
  trial <- eventReactive(input$run_trial, {
    keys <- if (length(getv("arms"))) getv("arms") else c("folfox", "folfox_bev")
    msi <- as.numeric(getv("msi")) == 1
    pop <- make_population(getv("npop"), msi = msi, line = 1L,
                           raswt = as.numeric(getv("ras")) == 1, seed = 2026)
    lapply(setNames(keys, keys), function(k) {
      s <- simulate_arm(pop, function(x) build_regimen(k, x$BSA, x$WT, getv("ncyc")),
                        end_days = 1095)
      list(rec = recist_engine(s, pop), sim = s)
    })
  })

  output$vt_tbl <- renderTable({
    tr <- trial()
    do.call(rbind, lapply(names(tr), function(k)
      arm_summary(tr[[k]]$rec, names(REGIMENS)[match(k, REGIMENS)]))) %>%
      mutate(across(where(is.numeric), ~ round(.x, 1))) %>% as.data.frame()
  })

  output$vt_waterfall <- renderPlot({
    tr <- trial()
    d <- do.call(rbind, lapply(names(tr), function(k) {
      r <- tr[[k]]$rec
      data.frame(regimen = names(REGIMENS)[match(k, REGIMENS)],
                 pct = sort(r$best_pct, decreasing = TRUE))
    }))
    d <- d %>% group_by(regimen) %>% mutate(rank = row_number()) %>% ungroup()
    ggplot(d, aes(rank, pmax(pmin(pct, 100), -100), fill = regimen)) +
      geom_col(width = 0.9) + facet_wrap(~regimen, scales = "free_x") +
      geom_hline(yintercept = -30, linetype = "dashed") +
      labs(x = "Patient (ranked)", y = "Best change in SLD (%)",
           title = "Waterfall plot") + theme_crc() +
      theme(legend.position = "none")
  })

  output$vt_km <- renderPlot({
    tr <- trial()
    d <- do.call(rbind, lapply(names(tr), function(k) {
      r <- tr[[k]]$rec
      ts <- seq(0, 1000, by = 10)
      data.frame(regimen = names(REGIMENS)[match(k, REGIMENS)], day = ts,
                 s = sapply(ts, function(t) km_at(r$t_pfs, r$pfs_event, t)))
    }))
    ggplot(d, aes(day, s, colour = regimen)) + geom_step(linewidth = 0.9) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Day", y = "Progression-free", colour = NULL,
           title = "Progression-free survival") + theme_crc()
  })

  ## ── 9 · calibration ───────────────────────────────────────────────────────
  output$cal_tbl <- renderTable({
    f <- file.path(.crc_dir, "crc_calibration.csv")
    if (!file.exists(f))
      return(data.frame(Note = "Run crc_mrgsolve_model.R to generate crc_calibration.csv"))
    read.csv(f, check.names = FALSE) %>%
      transmute(Target = target, Source = source, Observed = observed,
                Model = model, Pass = ifelse(pass, "yes", "NO"))
  })

  output$model_txt <- renderPrint({
    cat("mrgsolve model: crc_qsp_v2\n")
    cat("ODE states:", length(mrgsolve::init(crc_mod)), "\n")
    cat(paste(names(mrgsolve::init(crc_mod)), collapse = ", "), "\n\n")
    cat("Parameters:", length(mrgsolve::param(crc_mod)), "\n")
    cat("References: crc_references.md (168 PubMed-verified entries)\n")
    cat("Validation report: crc_validation_report.md\n")
  })
}

if (!exists("CRC_APP_NO_RUN") || !isTRUE(CRC_APP_NO_RUN)) {
  shinyApp(ui, server)
} else {
  crc_app <- shinyApp(ui, server)
}
