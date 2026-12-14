## =============================================================================
## Cervical cancer QSP v2 - Shiny dashboard
## Run from the repository root:  shiny::runApp("cervical-cancer/second_build/cc_shiny_app.R")
## or from this directory:        shiny::runApp("cc_shiny_app.R")
## The ODE model is not duplicated here: it is sourced from cc_mrgsolve_model.R.
## =============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(ggplot2)
  library(tidyr)
  library(DT)
})
app_dir <- if (file.exists("cc_mrgsolve_model.R") && file.exists("cc_validation.R") && dir.exists("../second_build")) "." else
  if (file.exists("second_build/cc_mrgsolve_model.R")) "second_build" else "cervical-cancer/second_build"
source(file.path(app_dir, "cc_mrgsolve_model.R"), local = TRUE)
MOD <- cc_build()
CAL <- tryCatch(read.csv(file.path(app_dir, "cc_calibration.csv")), error = function(e) NULL)

settings <- c("Locally advanced (FIGO IB3-IVA)" = "LACC",
              "Recurrent / metastatic, 1st line" = "RM1",
              "Recurrent / metastatic, 2nd line" = "RM2")
scen_for <- function(st) {
  keep <- vapply(cc_scenarios, function(s) {
    (st == "LACC" && s$setting %in% c("LACC", "A18")) || s$setting == st
  }, logical(1))
  nm <- names(cc_scenarios)[keep]
  ## A18 entries duplicate S3/S4 for a different population; hide them here
  nm <- setdiff(nm, c("ccrt_a18", "ccrt_pembro_a18"))
  stats::setNames(nm, vapply(cc_scenarios[nm], `[[`, "", "label"))
}
theme_set(theme_bw(base_size = 12))
pal <- c("#1b6ca8", "#d1495b", "#2e933c", "#edae49", "#6a4c93", "#00798c", "#8d6a9f",
         "#bc4b51", "#5b8e7d", "#f4a259")

ui <- dashboardPage(
  skin = "purple",
  dashboardHeader(title = "Cervical cancer QSP v2", titleWidth = 300),
  dashboardSidebar(width = 300,
    sidebarMenu(id = "tabs",
      menuItem("1 Patient profile", tabName = "patient", icon = icon("user")),
      menuItem("2 Pharmacokinetics", tabName = "pk", icon = icon("syringe")),
      menuItem("3 PD / mechanism", tabName = "pd", icon = icon("flask")),
      menuItem("4 Clinical endpoints", tabName = "clinical", icon = icon("chart-line")),
      menuItem("5 Scenario comparison", tabName = "scen", icon = icon("layer-group")),
      menuItem("6 Biomarkers", tabName = "bio", icon = icon("vial")),
      menuItem("7 Virtual trial", tabName = "trial", icon = icon("users")),
      menuItem("8 Validation", tabName = "valid", icon = icon("check"))
    ),
    selectInput("setting", "Disease setting", settings, "LACC"),
    selectInput("scenario", "Regimen", scen_for("LACC"), "ccrt"),
    sliderInput("v0", "Tumour volume at start (cm3)", 5, 200, 40, 5),
    sliderInput("td", "Untreated doubling time (days)", 20, 150, 60, 5),
    sliderInput("alpha", "Radiosensitivity alpha (1/Gy)", 0.15, 0.50, 0.33, 0.01),
    sliderInput("p0", "PD-L1 (relative; CPS<1 ~ 0.1)", 0.1, 4, 1.5, 0.1),
    sliderInput("kim", "Immune kill capacity (x typical)", 0.1, 5, 1, 0.1),
    sliderInput("tf", "Tissue factor expression (rel.)", 0.1, 4, 1, 0.1),
    sliderInput("mlog", "Occult micrometastases, log10 cm3 (LACC; -8 = none)", -8, -2, -5, 0.5),
    sliderInput("gap", "RT break after EBRT (days)", 0, 28, 0, 7),
    sliderInput("ncis", "Weekly cisplatin cycles during RT", 0, 6, 6, 1),
    sliderInput("days", "Simulation length (days)", 180, 1825, 730, 30)
  ),
  dashboardBody(
    tabItems(
      tabItem("patient",
        fluidRow(box(width = 6, title = "Patient and tumour", status = "primary", tableOutput("tbl_patient")),
                 box(width = 6, title = "Derived baseline (model steady state)", status = "primary", tableOutput("tbl_baseline"))),
        fluidRow(box(width = 12, title = "Regimen events", status = "info", DTOutput("tbl_events")))),
      tabItem("pk",
        fluidRow(box(width = 6, title = "Cytotoxics (mg/L)", plotOutput("pk_cyto")),
                 box(width = 6, title = "Antibodies and ADC (mg/L)", plotOutput("pk_mab"))),
        fluidRow(box(width = 6, title = "Free MMAE (ng/mL) and PD-1 occupancy", plotOutput("pk_mmae")),
                 box(width = 6, title = "Exposure summary", tableOutput("tbl_pk")))),
      tabItem("pd",
        fluidRow(box(width = 6, title = "Radiotherapy: cumulative dose and repopulation drive", plotOutput("pd_rt")),
                 box(width = 6, title = "Platinum-DNA adducts", plotOutput("pd_pta"))),
        fluidRow(box(width = 6, title = "CD8 effectors and PD-L1", plotOutput("pd_imm")),
                 box(width = 6, title = "Metastatic vascular capacity vs volume (R/M)", plotOutput("pd_vasc")))),
      tabItem("clinical",
        fluidRow(box(width = 6, title = "Tumour volume (imaging: viable + damaged)", plotOutput("cl_vol")),
                 box(width = 6, title = "Surviving clonogens (log10) and control probability", plotOutput("cl_clon"))),
        fluidRow(box(width = 12, title = "Endpoints for this patient", tableOutput("tbl_endpoints")))),
      tabItem("scen",
        fluidRow(box(width = 12, title = "Typical patient under every regimen of this setting", plotOutput("sc_vol", height = 420))),
        fluidRow(box(width = 12, title = "Summary", tableOutput("tbl_scen")))),
      tabItem("bio",
        fluidRow(box(width = 6, title = "Serum SCC-Ag (ng/mL)", plotOutput("bm_scc")),
                 box(width = 6, title = "Circulating tumour HPV DNA (copies/mL)", plotOutput("bm_hpv"))),
        fluidRow(box(width = 6, title = "Free plasma VEGF-A (pg/mL)", plotOutput("bm_vegf")),
                 box(width = 6, title = "Absolute neutrophil count (10^9/L)", plotOutput("bm_anc")))),
      tabItem("trial",
        fluidRow(box(width = 4, title = "Virtual trial", status = "warning",
                     sliderInput("nvp", "Patients per arm", 20, 300, 60, 20),
                     checkboxGroupInput("arms", "Arms", choices = scen_for("LACC"), selected = c("rt_alone", "ccrt")),
                     actionButton("run_trial", "Run", icon = icon("play")),
                     helpText("The same virtual patients receive every arm. LACC uses the RTOG 90-01-like population; R/M settings use their own populations.")),
                 box(width = 8, title = "Progression-free survival (Kaplan-Meier)", plotOutput("tr_km", height = 380))),
        fluidRow(box(width = 12, title = "Arm summary", tableOutput("tbl_trial")))),
      tabItem("valid",
        fluidRow(box(width = 12, title = "Calibration and validation checks (cc_validation.R)", DTOutput("tbl_valid"))))
    )
  )
)

server <- function(input, output, session) {
  observeEvent(input$setting, {
    ch <- scen_for(input$setting)
    sel <- switch(input$setting, LACC = "ccrt", RM1 = "tp_bev", RM2 = "tv_2l")
    updateSelectInput(session, "scenario", choices = ch, selected = sel)
    updateCheckboxGroupInput(session, "arms", choices = ch, selected = head(ch, 2))
    if (input$setting != "LACC") updateSliderInput(session, "td", value = 40)
  }, ignoreInit = TRUE)

  patient <- reactive({
    st <- input$setting
    kim <- 0.006*input$kim
    p <- data.frame(ID = 1, ALPHA = input$alpha, P0 = input$p0, KIM = kim, TF = input$tf)
    if (st == "LACC") {
      p$LL0 <- log(input$v0)
      m <- if (input$mlog <= -8) -50 else log(10^input$mlog)
      p$LMS0 <- if (m > -50) log(exp(m)*(1 - 1e-3)) else -50
      p$LMR0 <- if (m > -50) log(exp(m)*1e-3) else -50
      p$HAHN <- 0; p$KM0 <- 800; K <- 1500; vt <- input$v0
    } else {
      rf <- if (st == "RM1") 0.02 else 0.25
      p$LL0 <- -50; p$LMS0 <- log(input$v0*(1 - rf)); p$LMR0 <- log(input$v0*rf)
      p$HAHN <- 1; p$KM0 <- (0.8/0.005)*input$v0^(1/3); K <- p$KM0; vt <- input$v0
    }
    p$G <- (log(2)/input$td + kim/(1 + input$p0))/log(K/vt)
    p
  })

  events <- reactive({
    nm <- input$scenario
    shiny::req(nm %in% names(cc_scenarios))   # mrgsolve also exports req()
    if (cc_scenarios[[nm]]$setting %in% c("LACC", "A18") && nm != "untreated") {
      t0 <- if (nm == "interlace") 42 else 0
      ev <- rt_schedule(t0, gap_d = if (nm == "ccrt_gap") 14 else input$gap)
      if (input$ncis > 0 && nm != "rt_alone") ev <- rbind(ev, cis_weekly(t0, input$ncis))
      if (nm == "ccrt_pembro") ev <- rbind(ev, pembro_a18())
      if (nm == "interlace") ev <- rbind(ev, carbo(0, 6, 2, 7), pac(0, 6, 80, 7, dur_h = 1))
      ev
    } else cc_scenarios[[nm]]$ev()
  })

  sim <- reactive({
    ev <- events()
    out <- cc_sim(MOD, patient(), ev, end = input$days, delta = 0.25)
    out
  })
  simfine <- reactive({                       # 0.01-day grid for the first 3 weeks (PK)
    cc_sim(MOD, patient(), events(), end = 21, delta = 0.01)
  })

  ## ---- tab 1
  output$tbl_patient <- renderTable({
    p <- patient()
    data.frame(Item = c("Setting", "Regimen", "Tumour volume (cm3)", "Doubling time (d)",
                        "alpha (1/Gy), alpha/beta 10 Gy", "PD-L1 (rel.)", "CPS >= 1",
                        "Tissue factor (rel.)", "Gompertz rate G (1/d)"),
               Value = c(names(settings)[settings == input$setting], cc_scenarios[[input$scenario]]$label,
                         input$v0, input$td, input$alpha, input$p0, ifelse(input$p0 > 0.5, "yes", "no"),
                         input$tf, signif(p$G, 3)))
  })
  output$tbl_baseline <- renderTable({
    s <- sim()[1, ]
    hf <- 0.5*input$v0/(input$v0 + 50)
    data.frame(Quantity = c("SCC-Ag (ng/mL)", "ctHPV DNA (copies/mL)", "free VEGF-A (pg/mL)",
                            "hypoxic fraction", "oxygen modification of alpha", "ANC (10^9/L)",
                            "local clonogens"),
               Value = c(signif(s$SCC, 3), signif(s$HPV, 3), signif(s$VEGF_FREE, 3), signif(hf, 2),
                         signif(1 - hf*0.6, 3), s$ANC, format(s$N_LOCAL, digits = 3)))
  })
  output$tbl_events <- renderDT({
    ev <- events(); if (is.null(ev)) ev <- data.frame(time = numeric(0), cmt = character(0), amt = numeric(0))
    datatable(ev[, c("time", "cmt", "amt")], options = list(pageLength = 8), rownames = FALSE,
              colnames = c("Day", "Compartment", "Amount (mg or Gy)"))
  })

  ## ---- tab 2
  longp <- function(d, cols, labs) {
    x <- d[, c("time", cols)]; names(x) <- c("time", labs)
    pivot_longer(x, -time)
  }
  output$pk_cyto <- renderPlot({
    d <- longp(simfine(), c("C_CIS", "C_CARB", "C_PAC"), c("cisplatin (UF Pt)", "carboplatin", "paclitaxel"))
    ggplot(d, aes(time, value + 1e-4, colour = name)) + geom_line(linewidth = 0.8) +
      scale_y_log10() + labs(x = "day", y = "mg/L (log)", colour = NULL) + scale_colour_manual(values = pal)
  })
  output$pk_mab <- renderPlot({
    d <- longp(sim(), c("C_BEV", "C_PEM", "C_ADC"), c("bevacizumab", "pembrolizumab", "tisotumab vedotin"))
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.8) +
      labs(x = "day", y = "mg/L", colour = NULL) + scale_colour_manual(values = pal)
  })
  output$pk_mmae <- renderPlot({
    d <- longp(sim(), c("C_MMAE", "PD1_RO"), c("free MMAE (ng/mL)", "PD-1 occupancy (0-1)"))
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 1) + labs(x = "day", y = NULL) +
      scale_colour_manual(values = pal) + theme(legend.position = "none")
  })
  output$tbl_pk <- renderTable({
    f <- simfine(); s <- sim()
    data.frame(Drug = c("cisplatin", "carboplatin", "paclitaxel", "bevacizumab", "pembrolizumab", "tisotumab vedotin"),
               `Cmax first cycle (mg/L)` = signif(c(max(f$C_CIS), max(f$C_CARB), max(f$C_PAC), max(f$C_BEV), max(f$C_PEM), max(f$C_ADC)), 3),
               `Max over simulation (mg/L)` = signif(c(max(s$C_CIS), max(s$C_CARB), max(s$C_PAC), max(s$C_BEV), max(s$C_PEM), max(s$C_ADC)), 3),
               check.names = FALSE)
  })

  ## ---- tab 3
  output$pd_rt <- renderPlot({
    d <- longp(sim(), c("GY", "REP"), c("cumulative dose (Gy)", "repopulation drive (0-1)"))
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 1) + labs(x = "day", y = NULL) +
      scale_colour_manual(values = pal) + theme(legend.position = "none") + coord_cartesian(xlim = c(0, 150))
  })
  output$pd_pta <- renderPlot({
    ggplot(sim(), aes(time, PTA)) + geom_line(colour = pal[2], linewidth = 0.8) +
      labs(x = "day", y = "adducts (rel.)") + coord_cartesian(xlim = c(0, 200))
  })
  output$pd_imm <- renderPlot({
    d <- longp(sim(), c("TEF", "PDL1"), c("CD8 effectors (rel.)", "PD-L1 (rel.)"))
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.8) +
      labs(x = "day", y = "relative", colour = NULL) + scale_colour_manual(values = pal)
  })
  output$pd_vasc <- renderPlot({
    d <- longp(sim(), c("V_MET", "K_MET"), c("metastatic volume", "vascular capacity"))
    ggplot(d, aes(time, value + 1e-6, colour = name)) + geom_line(linewidth = 0.8) + scale_y_log10() +
      labs(x = "day", y = "cm3 (log)", colour = NULL) + scale_colour_manual(values = pal)
  })

  ## ---- tab 4
  output$cl_vol <- renderPlot({
    d <- longp(sim(), c("V_LOCAL", "V_MET"), c("local / pelvic", "metastatic"))
    ggplot(d, aes(time, value + 1e-6, colour = name)) + geom_line(linewidth = 0.9) + scale_y_log10() +
      geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
      labs(x = "day", y = "cm3 (log); dashed = 1 cm3 detection", colour = NULL,
           caption = paste("Regrowth after the nadir is the trajectory conditional on failure: it starts from one",
                           "surviving clonogen\nand occurs with probability 1 - TCP (local) or 1 - eradication probability (metastatic).")) +
      scale_colour_manual(values = pal)
  })
  output$cl_clon <- renderPlot({
    s <- sim()
    d <- data.frame(time = s$time, local = log10(pmax(s$N_LOCAL, 1e-30)), metastatic = log10(pmax(s$N_MET, 1e-30)))
    d <- pivot_longer(d, -time)
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) +
      geom_hline(yintercept = 0, linetype = 2) + labs(x = "day", y = "log10 expected surviving clonogens", colour = NULL) +
      scale_colour_manual(values = pal)
  })
  output$tbl_endpoints <- renderTable({
    s <- sim(); v0 <- s$V_TOTAL[1]
    tcp <- exp(-min(s$N_LOCAL)); tcpm <- exp(-min(s$N_MET))
    nadir <- min(s$V_TOTAL); tn <- s$time[which.min(s$V_TOTAL)]
    t_reg <- s$time[s$time > tn & s$V_TOTAL >= 1.728*nadir]
    data.frame(Endpoint = c("Local tumour-control probability", "Micrometastasis eradication probability",
                            "Best volume change (%)", "Best diameter change (%)", "RECIST best response",
                            "Day of nadir", "Day of regrowth to 1.73 x nadir"),
               Value = c(signif(tcp, 3), signif(tcpm, 3), round(100*(nadir/v0 - 1), 1),
                         round(100*((nadir/v0)^(1/3) - 1), 1),
                         ifelse(nadir < 1e-3, "CR", ifelse(nadir/v0 <= 0.343, "PR", ifelse(nadir/v0 < 1.728, "SD", "PD"))),
                         tn, ifelse(length(t_reg), min(t_reg), "none in window")))
  })

  ## ---- tab 5
  scen_all <- reactive({
    nms <- scen_for(input$setting)
    do.call(rbind, lapply(nms, function(nm) {
      d <- cc_sim(MOD, patient(), cc_scenarios[[nm]]$ev(), end = input$days, delta = 1)
      d$scenario <- cc_scenarios[[nm]]$label; d
    }))
  })
  output$sc_vol <- renderPlot({
    ggplot(scen_all(), aes(time, V_TOTAL + 1e-6, colour = scenario)) + geom_line(linewidth = 0.8) +
      scale_y_log10() + geom_hline(yintercept = 1, linetype = 2, colour = "grey50") +
      labs(x = "day", y = "total tumour volume, cm3 (log)", colour = NULL) +
      scale_colour_manual(values = pal) + theme(legend.position = "bottom", legend.direction = "vertical")
  })
  output$tbl_scen <- renderTable({
    d <- scen_all()
    do.call(rbind, lapply(split(d, d$scenario), function(x) data.frame(
      Regimen = x$scenario[1], `Nadir (cm3)` = signif(min(x$V_TOTAL), 3),
      `Local TCP` = signif(exp(-min(x$N_LOCAL)), 3), `ANC nadir` = signif(min(x$ANC), 3),
      `Volume at end (cm3)` = signif(tail(x$V_TOTAL, 1), 3), check.names = FALSE)))
  })

  ## ---- tab 6
  bplot <- function(col, ylab, logy = FALSE, h = NULL) {
    g <- ggplot(sim(), aes(time, .data[[col]])) + geom_line(colour = pal[1], linewidth = 0.9) + labs(x = "day", y = ylab)
    if (logy) g <- g + scale_y_log10()
    if (!is.null(h)) g <- g + geom_hline(yintercept = h, linetype = 2, colour = "grey40")
    g
  }
  output$bm_scc <- renderPlot(bplot("SCC", "ng/mL (dashed: 1.5 upper normal)", h = 1.5))
  output$bm_hpv <- renderPlot(bplot("HPV", "copies/mL (log)", logy = TRUE))
  output$bm_vegf <- renderPlot(bplot("VEGF_FREE", "pg/mL"))
  output$bm_anc <- renderPlot(bplot("ANC", "10^9/L (dashed: grade 3 < 1.0)", h = 1.0))

  ## ---- tab 7
  trial <- eventReactive(input$run_trial, {
    st <- input$setting
    vp <- cc_vpop(input$nvp, switch(st, LACC = "LACC_RTOG", RM1 = "RM1", RM2 = "RM2"))
    arms <- intersect(input$arms, names(cc_scenarios))
    validate(need(length(arms) > 0, "Select at least one arm"))
    withProgress(message = "Simulating virtual trial", value = 0, {
      lapply(arms, function(nm) { incProgress(1/length(arms)); cc_run(nm, MOD, vp) })
    })
  })
  output$tr_km <- renderPlot({
    r <- trial()
    km <- do.call(rbind, lapply(r, function(e) {
      tend <- if ("TCP" %in% names(e)) 1825 else 1095      # follow-up; Inf = no event (censored)
      te <- sort(unique(e$t_pfs[is.finite(e$t_pfs)]))
      data.frame(time = c(0, te, tend)/30.44, surv = c(1, sapply(te, function(x) mean(e$t_pfs > x)),
                 mean(e$t_pfs > tend)), arm = cc_scenarios[[e$scenario[1]]]$label)
    }))
    ggplot(km, aes(time, surv, colour = arm)) + geom_step(linewidth = 0.9) +
      labs(x = "months", y = "progression-free", colour = NULL) + ylim(0, 1) +
      scale_colour_manual(values = pal) + theme(legend.position = "bottom", legend.direction = "vertical")
  })
  output$tbl_trial <- renderTable({
    r <- trial()
    do.call(rbind, lapply(r, function(e) cbind(Arm = cc_scenarios[[e$scenario[1]]]$label, round(cc_summary(e), 1))))
  })

  ## ---- tab 8
  output$tbl_valid <- renderDT({
    validate(need(!is.null(CAL), "cc_calibration.csv not found - run cc_validation.R"))
    datatable(CAL, options = list(pageLength = 15), rownames = FALSE)
  })
}

shinyApp(ui, server)
