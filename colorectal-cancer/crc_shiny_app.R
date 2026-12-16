# =============================================================================
# Metastatic colorectal cancer QSP v2 — Shiny dashboard
#   Run:  Rscript -e 'shiny::runApp("crc_shiny_app.R")'   (from this directory)
# Tabs: 1 Patient profile · 2 PK · 3 Tumour & immune PD · 4 Clinical endpoints ·
#       5 Scenario comparison · 6 Biomarkers · 7 Toxicity · 8 Virtual trial ·
#       9 References
# Requires: shiny, mrgsolve, dplyr, ggplot2
# =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(ggplot2)
})
if (!exists("crc_mod")) source("crc_mrgsolve_model.R")
theme_set(theme_minimal(base_size = 13))

REG_CHOICES <- setNames(crc_regimens, c(
  "None (natural history)", "5-FU/LV (sLV5FU2)", "mFOLFOX6", "FOLFIRI",
  "mFOLFOX6 + bevacizumab", "FOLFIRI + bevacizumab", "FOLFIRI + cetuximab",
  "Cetuximab monotherapy", "Bevacizumab monotherapy", "Pembrolizumab 200 mg q3w",
  "Regorafenib 160 mg 3/4 wk"))

pars_from <- function(i) list(
  BSA = i$bsa, WT = i$wt, SLD0 = i$sld0, G0 = i$g0, FR0 = i$fr0, SENS = i$sens,
  RAS_MUT = as.numeric(i$ras == "mut"), MSI_H = as.numeric(i$msi == "msih"),
  UGT28 = as.numeric(i$ugt), ANC0 = i$anc0, CEA0 = i$cea0, IMM = i$imm, CTXS = i$ctxs)

run_one <- function(reg, i, delta = 1) {
  crc_sim(reg, pars_from(i), horizon = i$horizon, delta = delta, ox_cycles = i$oxc)
}

ui <- navbarPage(
  "Colorectal cancer QSP v2", id = "nav",

  tabPanel("1. Patient profile",
    sidebarLayout(
      sidebarPanel(width = 4,
        selectInput("reg", "Regimen", REG_CHOICES, "FOLFOX"),
        sliderInput("horizon", "Horizon (days)", 112, 1095, 730, 7),
        sliderInput("oxc", "Oxaliplatin cycles before stop (OPTIMOX-style)", 1, 52, 52, 1),
        radioButtons("ras", "RAS status", c("Wild type" = "wt", "Mutant" = "mut"), "wt", inline = TRUE),
        radioButtons("msi", "MMR status", c("MSS / pMMR" = "mss", "MSI-H / dMMR" = "msih"), "mss", inline = TRUE),
        checkboxInput("ugt", "UGT1A1*28/*28", FALSE),
        numericInput("bsa", "BSA (m2)", 1.73, 1.2, 2.6, 0.01),
        numericInput("wt", "Weight (kg)", 70, 35, 150),
        sliderInput("sld0", "Baseline sum of longest diameters (mm)", 20, 250, 80, 5),
        sliderInput("g0", "Net tumour growth rate (1/day)", 0.003, 0.025, 0.0102, 0.0002),
        sliderInput("fr0", "Pre-existing chemo-resistant fraction", 0.001, 0.5, 0.01, 0.001),
        sliderInput("sens", "Chemosensitivity multiplier", 0.2, 3, 1, 0.05),
        sliderInput("ctxs", "EGFR-dependence multiplier", 0, 4, 1, 0.1),
        sliderInput("imm", "Immune-kill multiplier", 0, 4, 1, 0.1),
        sliderInput("anc0", "Baseline ANC (x10^9/L)", 1.5, 9, 4.5, 0.1),
        sliderInput("cea0", "Baseline CEA (ng/mL)", 3, 500, 30, 1)
      ),
      mainPanel(
        h4("Patient and tumour at baseline"), tableOutput("tbl_profile"),
        h4("Clonal composition at baseline"), plotOutput("p_clones0", height = 240),
        verbatimTextOutput("txt_note")
      ))),

  tabPanel("2. Pharmacokinetics",
    fluidRow(column(12, h4("Plasma concentrations, first 6 weeks"), plotOutput("p_pk", height = 520))),
    fluidRow(column(12, h4("Exposure summary"), tableOutput("tbl_pk")))),

  tabPanel("3. Tumour & immune PD",
    fluidRow(column(6, h4("Tumour clones (relative to baseline burden)"), plotOutput("p_clones", height = 330)),
             column(6, h4("Effective chemotherapy exposure"), plotOutput("p_exposure", height = 330))),
    fluidRow(column(6, h4("CD8 effectors and PD-1 occupancy"), plotOutput("p_immune", height = 300)),
             column(6, h4("Target engagement: VEGF-A neutralised / EGFR blockade"), plotOutput("p_target", height = 300)))),

  tabPanel("4. Clinical endpoints",
    fluidRow(column(8, h4("Sum of longest diameters (RECIST, 8-weekly scans)"), plotOutput("p_sld", height = 380)),
             column(4, h4("RECIST read-out"), tableOutput("tbl_end"), verbatimTextOutput("txt_resp")))),

  tabPanel("5. Scenario comparison",
    fluidRow(column(12, checkboxGroupInput("scen", "Regimens to compare", REG_CHOICES,
             c("None", "5-FU/LV", "FOLFOX", "FOLFOX+BEV", "FOLFIRI+CTX"), inline = TRUE))),
    fluidRow(column(12, plotOutput("p_scen", height = 400))),
    fluidRow(column(12, tableOutput("tbl_scen")))),

  tabPanel("6. Biomarkers",
    fluidRow(column(4, h4("CEA (ng/mL)"), plotOutput("p_cea", height = 300)),
             column(4, h4("ctDNA (copies/mL)"), plotOutput("p_ctdna", height = 300)),
             column(4, h4("Total plasma VEGF-A (pg/mL)"), plotOutput("p_vegf", height = 300))),
    fluidRow(column(12, h4("Resistant share of viable tumour"), plotOutput("p_fres", height = 260)))),

  tabPanel("7. Toxicity",
    fluidRow(column(6, h4("Absolute neutrophil count (Friberg model)"), plotOutput("p_anc", height = 330)),
             column(6, h4("Cumulative oxaliplatin neuropathy (mg/m2-equivalent)"), plotOutput("p_neuro", height = 330))),
    fluidRow(column(12, tableOutput("tbl_tox")))),

  tabPanel("8. Virtual trial",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("vt_reg", "Regimen", REG_CHOICES, "FOLFOX"),
        radioButtons("vt_pop", "Population", c("First-line MSS" = "mss", "First-line MSI-H" = "msi",
                     "Refractory (third line+)" = "ref"), "mss"),
        radioButtons("vt_ras", "RAS", c("Wild type" = "wt", "Mutant" = "mut"), "wt", inline = TRUE),
        sliderInput("vt_n", "Virtual patients", 20, 300, 60, 10),
        actionButton("vt_go", "Run virtual trial")),
      mainPanel(h4("Progression-free survival (Kaplan-Meier)"), plotOutput("p_vt", height = 360),
                tableOutput("tbl_vt")))),

  tabPanel("9. References",
    fluidRow(column(12, uiOutput("refs"))))
)

server <- function(input, output, session) {
  sim <- reactive({ run_one(input$reg, input) })
  sim_pk <- reactive({
    i <- reactiveValuesToList(input); i$horizon <- 42
    run_one(input$reg, i, delta = 0.02)
  })

  output$tbl_profile <- renderTable({
    p <- pars_from(input)
    data.frame(Item = c("Regimen", "RAS", "MMR", "UGT1A1", "Baseline SLD (mm)", "Volume doubling time (d)",
                        "Chemo-resistant fraction", "EGFR-independent subclone", "Baseline CEA (ng/mL)"),
               Value = c(names(REG_CHOICES)[REG_CHOICES == input$reg], ifelse(p$RAS_MUT == 1, "mutant", "wild type"),
                         ifelse(p$MSI_H == 1, "MSI-H", "MSS"), ifelse(p$UGT28 == 1, "*28/*28", "*1/*1"),
                         p$SLD0, round(log(2) / p$G0), p$FR0, ifelse(p$RAS_MUT == 1, "whole tumour", "2.5 %"), p$CEA0))
  })
  output$p_clones0 <- renderPlot({
    p <- pars_from(input); fx <- ifelse(p$RAS_MUT == 1, 0, 0.025)
    d <- data.frame(clone = c("Chemo-sensitive S", "Chemo-resistant R", "Anti-EGFR-resistant X"),
                    frac = c(1 - p$FR0 - 0.025, p$FR0 + ifelse(p$RAS_MUT == 1, 0.025, 0), fx))
    ggplot(d[d$frac > 0, ], aes(clone, frac, fill = clone)) + geom_col(show.legend = FALSE) + scale_y_log10() +
      labs(x = NULL, y = "Fraction of baseline burden (log)")
  })
  output$txt_note <- renderText({
    paste("Time unit: days. Doses: mFOLFOX6 (oxaliplatin 85 mg/m2, 5-FU 400 bolus + 2400 mg/m2/46 h q14d),",
          "FOLFIRI (irinotecan 180 mg/m2), bevacizumab 5 mg/kg q2w, cetuximab 400 then 250 mg/m2 weekly,",
          "pembrolizumab 200 mg q3w (max 35), regorafenib 160 mg days 1-21 q28.",
          "Leucovorin is not modelled separately. Dose delays and reductions are not modelled.")
  })

  output$p_pk <- renderPlot({
    o <- sim_pk()
    d <- bind_rows(
      data.frame(time = o$time, drug = "5-FU (mg/L)", c = o$C_FU),
      data.frame(time = o$time, drug = "Ultrafilterable Pt (mg/L)", c = o$C_PT),
      data.frame(time = o$time, drug = "SN-38 (ng/mL)", c = o$C_SN38),
      data.frame(time = o$time, drug = "Bevacizumab (mg/L)", c = o$C_BEV),
      data.frame(time = o$time, drug = "Cetuximab (mg/L)", c = o$C_CTX),
      data.frame(time = o$time, drug = "Pembrolizumab (mg/L)", c = o$C_PEM),
      data.frame(time = o$time, drug = "Regorafenib (mg/L)", c = o$C_REG))
    d <- d %>% group_by(drug) %>% filter(max(c) > 1e-6) %>% ungroup()
    if (!nrow(d)) d <- data.frame(time = o$time, drug = "no drug", c = 0)
    ggplot(d, aes(time, c)) + geom_line(colour = "#2b6cb0") + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Day", y = "Concentration")
  })
  output$tbl_pk <- renderTable({
    o <- sim_pk(); a <- function(x) sum(diff(o$time) * head(x, -1)) * 24
    data.frame(Drug = c("5-FU", "Ultrafilterable Pt", "SN-38", "Bevacizumab", "Cetuximab", "Pembrolizumab", "Regorafenib"),
      Cmax = signif(c(max(o$C_FU), max(o$C_PT), max(o$C_SN38), max(o$C_BEV), max(o$C_CTX), max(o$C_PEM), max(o$C_REG)), 3),
      Unit = c("mg/L", "mg/L", "ng/mL", rep("mg/L", 4)),
      AUC_0_42d = signif(c(a(o$C_FU), a(o$C_PT), a(o$C_SN38), a(o$C_BEV), a(o$C_CTX), a(o$C_PEM), a(o$C_REG)), 3),
      AUC_unit = c("mg*h/L", "mg*h/L", "ng*h/mL", rep("mg*h/L", 4)))
  })

  output$p_clones <- renderPlot({
    o <- sim()
    d <- bind_rows(data.frame(t = o$time, clone = "S sensitive", v = o$S), data.frame(t = o$time, clone = "R chemo-resistant", v = o$R),
                   data.frame(t = o$time, clone = "X anti-EGFR-resistant", v = o$X), data.frame(t = o$time, clone = "I immune-escape", v = o$I),
                   data.frame(t = o$time, clone = "Damaged (K1+K2)", v = o$K1 + o$K2))
    ggplot(d, aes(t, pmax(v, 1e-8), colour = clone)) + geom_line(linewidth = 0.9) + scale_y_log10() +
      labs(x = "Day", y = "Burden (relative)", colour = NULL) + theme(legend.position = "bottom")
  })
  output$p_exposure <- renderPlot({
    o <- sim(); p <- as.list(param(crc_mod))
    d <- bind_rows(data.frame(t = o$time, d = "5-FU (TS inhibition)", k = p$KD_FU * o$FUE * input$sens),
                   data.frame(t = o$time, d = "Oxaliplatin (Pt-DNA adducts)", k = p$KD_OX * o$ADD * input$sens),
                   data.frame(t = o$time, d = "SN-38 (Top1 complexes)", k = p$KD_SN * o$SNE * input$sens))
    ggplot(d, aes(t, k, colour = d)) + geom_line() + geom_hline(yintercept = input$g0, linetype = 2) +
      labs(x = "Day", y = "Kill rate on S (1/day); dashed = net growth", colour = NULL) + theme(legend.position = "bottom")
  })
  output$p_immune <- renderPlot({
    o <- sim()
    ggplot(o, aes(time)) + geom_line(aes(y = TE, colour = "CD8 effectors (fold)")) +
      geom_line(aes(y = PD1OCC * max(TE), colour = "PD-1 occupancy (scaled)")) +
      labs(x = "Day", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$p_target <- renderPlot({
    o <- sim()
    ggplot(o, aes(time)) + geom_line(aes(y = 1 - FREEVEGF, colour = "VEGF-A neutralised")) +
      geom_line(aes(y = EGFRB, colour = "Tumour EGFR blockade")) + ylim(0, 1) +
      labs(x = "Day", y = "Fraction", colour = NULL) + theme(legend.position = "bottom")
  })

  endp <- reactive({ o <- sim(); crc_endpoints(o$time, o$SLD, o$BURDEN, horizon = input$horizon) })
  output$p_sld <- renderPlot({
    o <- sim(); e <- endp(); s0 <- input$sld0
    sc <- seq(56, input$horizon, 56)
    ggplot(o, aes(time, SLD)) + geom_line(linewidth = 1, colour = "#2b6cb0") +
      geom_point(data = data.frame(time = sc, SLD = approx(o$time, o$SLD, sc)$y), colour = "black") +
      geom_hline(yintercept = s0 * 0.7, linetype = 2, colour = "darkgreen") +
      geom_hline(yintercept = s0 * 1.2, linetype = 2, colour = "firebrick") +
      { if (is.finite(e$pfs)) geom_vline(xintercept = e$pfs, colour = "firebrick") } +
      labs(x = "Day", y = "SLD (mm)", caption = "green: -30 % (PR); red dashed: +20 % of baseline; red line: progression")
  })
  output$tbl_end <- renderTable({
    e <- endp()
    data.frame(Endpoint = c("Best overall response", "Best change in SLD (%)", "PFS (months)", "Disease control at week 8"),
               Value = c(e$bor, round(e$best, 1), ifelse(is.finite(e$pfs), round(e$pfs / 30.44, 1), "not reached"),
                         ifelse(e$dc8, "yes", "no")))
  })
  output$txt_resp <- renderText({
    "RECIST 1.1 on target lesions only: PR/CR need confirmation at the next 8-weekly scan; PD = +20 % and +5 mm over nadir. New lesions are not modelled."
  })

  scen_res <- reactive({
    shiny::req(length(input$scen) > 0)
    bind_rows(lapply(input$scen, function(r) { o <- run_one(r, input); o$regimen <- names(REG_CHOICES)[REG_CHOICES == r]; o }))
  })
  output$p_scen <- renderPlot({
    d <- scen_res()
    ggplot(d, aes(time, PCHG, colour = regimen)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(-30, 20), linetype = 2) + coord_cartesian(ylim = c(-100, 200)) +
      labs(x = "Day", y = "SLD change from baseline (%)", colour = NULL) + theme(legend.position = "bottom")
  })
  output$tbl_scen <- renderTable({
    d <- scen_res()
    d %>% group_by(regimen) %>% group_modify(function(x, k) {
      e <- crc_endpoints(x$time, x$SLD, x$BURDEN, horizon = input$horizon)
      data.frame(BOR = e$bor, best_pct = round(e$best, 1), PFS_mo = ifelse(is.finite(e$pfs), round(e$pfs / 30.44, 1), NA),
                 ANC_nadir = round(min(x$ANC), 2), CEA_wk8 = round(x$CEA[which.min(abs(x$time - 56))], 1))
    }) %>% ungroup()
  })

  output$p_cea <- renderPlot({ o <- sim(); ggplot(o, aes(time, CEA)) + geom_line(colour = "#805ad5") + scale_y_log10() + labs(x = "Day", y = NULL) })
  output$p_ctdna <- renderPlot({ o <- sim(); ggplot(o, aes(time, CTDNA)) + geom_line(colour = "#dd6b20") + scale_y_log10() + labs(x = "Day", y = NULL) })
  output$p_vegf <- renderPlot({ o <- sim(); ggplot(o, aes(time, VEGFT)) + geom_line(colour = "#38a169") + scale_y_log10() + labs(x = "Day", y = NULL) })
  output$p_fres <- renderPlot({ o <- sim(); ggplot(o, aes(time, FRES)) + geom_line(colour = "#c53030") + ylim(0, 1) + labs(x = "Day", y = "R + X share") })

  output$p_anc <- renderPlot({
    o <- sim()
    ggplot(o, aes(time, ANC)) + geom_line(colour = "#2c5282") +
      geom_hline(yintercept = c(1.5, 1.0, 0.5), linetype = 2, colour = c("orange", "red", "darkred")) +
      labs(x = "Day", y = "ANC (x10^9/L)", caption = "dashed: grade 2 / 3 / 4 thresholds")
  })
  output$p_neuro <- renderPlot({
    o <- sim()
    ggplot(o, aes(time, NEURO)) + geom_line(colour = "#6b46c1") + geom_hline(yintercept = 1300, linetype = 2) +
      labs(x = "Day", y = "mg/m2-equivalent", caption = "dashed: population median grade-3 threshold (1300)")
  })
  output$tbl_tox <- renderTable({
    o <- sim()
    data.frame(Measure = c("ANC nadir (x10^9/L)", "Worst neutropenia grade", "Peak neuropathy index (mg/m2-eq.)"),
               Value = c(round(min(o$ANC), 2),
                         as.character(cut(min(o$ANC), c(-Inf, 0.5, 1, 1.5, 2, Inf), labels = c("4", "3", "2", "1", "0"))),
                         round(max(o$NEURO))))
  })

  vt <- eventReactive(input$vt_go, {
    n <- input$vt_n; ras <- as.numeric(input$vt_ras == "mut")
    vp <- switch(input$vt_pop,
      mss = crc_vpop(n, seed = 5, ras = ras),
      msi = crc_vpop(n, seed = 5, ras = ras, msi = 1),
      ref = crc_vpop_refractory(n, seed = 5, ras = ras))
    if (input$vt_pop == "ref") crc_run_vpop(vp, input$vt_reg, h0 = CRC_H0, gh = CRC_GH) else crc_run_vpop(vp, input$vt_reg)
  }, ignoreNULL = FALSE)
  output$p_vt <- renderPlot({
    x <- vt(); t <- ifelse(is.finite(x$pfs), x$pfs, 731); e <- x$event & is.finite(x$pfs)
    o <- order(t); t <- t[o]; e <- e[o]; n <- length(t)
    s <- cumprod(1 - e / (n - seq_len(n) + 1))
    ggplot(data.frame(t = c(0, t) / 30.44, s = c(1, s)), aes(t, s)) + geom_step(colour = "#2b6cb0", linewidth = 1) +
      ylim(0, 1) + labs(x = "Months", y = "Progression-free")
  })
  output$tbl_vt <- renderTable({
    x <- vt()
    data.frame(ORR_pct = round(100 * mean(x$bor %in% c("PR", "CR")), 1), CR_pct = round(100 * mean(x$bor == "CR"), 1),
               PD_pct = round(100 * mean(x$bor == "PD"), 1), median_PFS_mo = round(km_median(x$pfs, x$event) / 30.44, 1),
               G34_neutropenia_pct = round(100 * mean(x$anc_nadir < 1), 1), n = nrow(x))
  })

  output$refs <- renderUI({
    f <- "crc_references.md"
    if (!file.exists(f)) return(p("crc_references.md not found"))
    l <- readLines(f, warn = FALSE)
    l <- gsub("\\[([^]]+)\\]\\(([^)]+)\\)", "<a href='\\2' target='_blank'>\\1</a>", l)
    l <- gsub("\\*\\*([^*]+)\\*\\*", "<b>\\1</b>", l)
    HTML(paste(ifelse(grepl("^#+ ", l), paste0("<h4>", sub("^#+ ", "", l), "</h4>"), paste0(l, "<br/>")), collapse = "\n"))
  })
}

shinyApp(ui, server)
