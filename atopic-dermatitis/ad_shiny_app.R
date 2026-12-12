## =============================================================================
## Atopic Dermatitis (AD) — Shiny dashboard, v2
## 아토피 피부염 인터랙티브 QSP 대시보드
##
## Sources ad_mrgsolve_model.R (single source of truth; v1 embedded a second,
## different copy of the model that could not compile and needed
## shinydashboard, plotly and DT).
## Run:  shiny::runApp("ad_shiny_app.R")   or
##       Rscript -e 'shiny::runApp("ad_shiny_app.R", port = 8080)'
## Tabs: Patient profile · PK · Immune PD · Clinical endpoints · Scenario
##       comparison · Biomarkers · Virtual trial · Calibration · About
## =============================================================================

library(shiny)
library(ggplot2)
library(dplyr)

.ad_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("ad_run")) {
  mf <- file.path(.ad_dir, "ad_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "ad_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_ad <- theme_bw(base_size = 12) + theme(legend.position = "bottom")
pal2 <- c("Untreated" = "#9E3D3D", "Treated" = "#1F6FB2")

drug_choices <- c(
  "None" = "none",
  "Dupilumab 600 mg then 300 mg Q2W" = "dup_q2w",
  "Dupilumab 600 mg then 300 mg QW" = "dup_qw",
  "Dupilumab 300 mg Q4W (no load)" = "dup_q4w",
  "Tralokinumab 600 mg then 300 mg Q2W" = "tra_q2w",
  "Lebrikizumab 500 mg x2 then 250 mg Q2W" = "leb_q2w",
  "Nemolizumab 60 mg then 30 mg Q4W" = "nem_q4w",
  "Upadacitinib 15 mg QD" = "upa15",
  "Upadacitinib 30 mg QD" = "upa30",
  "Abrocitinib 100 mg QD" = "abr100",
  "Abrocitinib 200 mg QD" = "abr200")

ui <- navbarPage(
  title = "Atopic dermatitis QSP (v2)",
  id = "tabs",
  header = tags$div(style = "padding:0 15px;", tags$small(
    "Model v2 (validated 2026-12-12). Every output is simulated by ad_mrgsolve_model.R; ",
    "fitted and held-out trial checks are listed in the Calibration tab.")),

  tabPanel("1 Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        h4("Patient (untreated baseline)"),
        numericInput("easi0", "EASI (0-72)", 30, 1, 72, 1),
        numericInput("nrs0", "Peak-pruritus NRS (0-10)", 7.3, 0, 10, 0.1),
        sliderInput("phi", "Type-2 share of lesional drive (PHI)", 0.05, 0.95, 0.33, 0.01),
        sliderInput("b0", "Barrier integrity B0 (healthy = 1)", 0.2, 0.9, 0.45, 0.01),
        numericInput("tarc0", "Serum TARC (pg/mL)", 3000, 200, 20000, 100),
        numericInput("ige0", "Total IgE (IU/mL)", 1500, 10, 30000, 10),
        numericInput("eos0", "Blood eosinophils (/µL)", 450, 20, 3000, 10),
        h4("Background care"),
        sliderInput("pbo", "Emollient / placebo-context effect", 0, 0.8, 0.25, 0.01),
        checkboxInput("tcs", "Topical corticosteroid as needed", FALSE),
        h4("Systemic treatment"),
        selectInput("drug", "Regimen", drug_choices, "dup_q2w"),
        numericInput("start", "Start (week)", 0, 0, 52, 1),
        numericInput("stopw", "Stop (week)", 52, 1, 104, 1),
        numericInput("weeks", "Horizon (weeks)", 52, 8, 156, 4)),
      mainPanel(width = 9,
        h4("Typical response for this patient"),
        tableOutput("profile_tbl"),
        plotOutput("profile_plot", height = 330),
        tags$p(tags$small("PHI is the share of the lesional drive that is IL-4/IL-13 dependent; the rest ",
          "(IL-22/IL-17/IFN-γ) is blocked by JAK1 inhibitors but not by IL-4Rα or IL-13 antibodies. ",
          "Population mean 0.33 (fitted to SOLO); dupilumab also lowers the non-type-2 part indirectly ",
          "through barrier repair, S. aureus and alarmins."))))),

  tabPanel("2 PK",
    fluidRow(column(6, plotOutput("pk_plot", height = 380)),
             column(6, plotOutput("te_plot", height = 380))),
    tags$p(tags$small("Dupilumab: 2-compartment with linear + target-mediated (Michaelis-Menten) elimination; ",
      "other antibodies 1-compartment; JAK inhibitors 1-compartment oral. Antibody effects act through a ",
      "skin effect compartment (equilibration t½ ~6 days)."))),

  tabPanel("3 Immune PD",
    plotOutput("pd_plot", height = 520)),

  tabPanel("4 Clinical endpoints",
    fluidRow(column(6, plotOutput("easi_plot", height = 360)),
             column(6, plotOutput("nrs_plot", height = 360))),
    fluidRow(column(6, plotOutput("tewl_plot", height = 300)),
             column(6, tableOutput("endpoint_tbl")))),

  tabPanel("5 Scenario comparison",
    sidebarLayout(
      sidebarPanel(width = 3,
        checkboxGroupInput("scen", "Scenarios (typical patient)", names(ad_scenario_defs()),
                           selected = names(ad_scenario_defs())[c(1, 2, 4, 6, 8, 10, 12)])),
      mainPanel(width = 9,
        plotOutput("scen_plot", height = 420),
        tableOutput("scen_tbl")))),

  tabPanel("6 Biomarkers",
    plotOutput("bio_plot", height = 520),
    tags$p(tags$small("Held-out checks: dupilumab TARC −77 % at week 16 (Hamilton 2021 range −25 to −89 %), ",
      "IgE falls gradually (−61 % at week 52), eosinophils rise transiently (+24 % at week 4) ",
      "and return below baseline (Wechsler 2022)."))),

  tabPanel("7 Virtual trial",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("vt_drug", "Active arm", drug_choices[-1], "dup_q2w"),
        checkboxInput("vt_tcs", "Both arms on TCS (CHRONOS-type)", FALSE),
        numericInput("vt_n", "Patients per arm", 200, 50, 600, 50),
        numericInput("vt_seed", "Seed", 2026, 1, 1e6, 1),
        actionButton("vt_go", "Run trial")),
      mainPanel(width = 9,
        tableOutput("vt_tbl"),
        plotOutput("vt_plot", height = 360),
        tags$p(tags$small("Patients are drawn from the calibrated phase 3 population (observed EASI ≥ 16), ",
          "with visit noise, so placebo responses and regression to the mean arise from the model. ",
          "IGA 0/1 is approximated as observed EASI ≤ 5.95; this overstates IGA for JAK inhibitors ",
          "(see Calibration).")))) ),

  tabPanel("8 Calibration",
    tags$p("Fitted checks were used to set one parameter each (ad_fit()); held-out checks were never used for fitting."),
    tableOutput("cal_tbl")),

  tabPanel("9 About",
    tags$div(style = "max-width:900px;",
      h4("Model"),
      tags$p("30 ODE states in days: 17 PK/effect-site states for dupilumab, tralokinumab, lebrikizumab, ",
        "nemolizumab, upadacitinib and abrocitinib; 13 disease states (barrier, S. aureus, alarmins, ILC2, ",
        "Th2, Th22/Th17, lesional inflammation, neural itch, TARC, IgE-switched plasma cells, eosinophils, ",
        "placebo/emollient and topical-steroid effects). The untreated patient is an exact fixed point."),
      h4("Limits"),
      tags$ul(
        tags$li("IGA 0/1 is an EASI threshold; JAK and TCS arms over-predict IGA."),
        tags$li("Lebrikizumab cannot exceed dupilumab in the model (it blocks a subset of the same pathway); ADvocate is under-predicted."),
        tags$li("Nemolizumab itch relief is under-predicted (−49 % vs −60 %) because dupilumab's smaller itch effect caps the IL-31 weight."),
        tags$li("No safety endpoints (conjunctivitis, herpes zoster, lipids, platelets) are modelled."),
        tags$li("Not for clinical decision making.")),
      tags$p("Validation report: ad_validation_report.md. References: ad_references.md."))))

server <- function(input, output, session) {

  pars <- reactive({
    list(EASI0 = input$easi0, NRS0 = input$nrs0, PHI = input$phi, B0 = input$b0,
         TARC0 = input$tarc0, IGE0 = input$ige0, EOS0 = input$eos0,
         PBO = input$pbo, TCS_ON = as.numeric(input$tcs))
  })
  reg <- reactive({
    if (input$drug == "none") return(NULL)
    list(ad_std(input$drug, start = 7 * input$start, stop = 7 * max(input$stopw, input$start + 1)))
  })
  sim <- reactive({
    days <- 7 * input$weeks
    tr <- ad_run(pars(), reg(), days = days, delta = 1); tr$arm <- "Treated"
    un <- ad_run(modifyList(pars(), list(PBO = 0, TCS_ON = 0)), NULL, days = days, delta = 7); un$arm <- "Untreated"
    list(tr = tr, un = un)
  })
  at <- function(o, d) o[which.min(abs(o$time - d)), ]

  output$profile_tbl <- renderTable({
    o <- sim()$tr
    wk <- c(0, 2, 4, 16, input$weeks)
    data.frame(Week = wk,
      EASI = sapply(wk, function(w) round(at(o, 7 * w)$EASI, 1)),
      `% EASI` = sapply(wk, function(w) round(100 * (at(o, 7 * w)$EASI / o$EASI[1] - 1))),
      NRS = sapply(wk, function(w) round(at(o, 7 * w)$NRS, 1)),
      TEWL = sapply(wk, function(w) round(at(o, 7 * w)$TEWL, 1)),
      TARC = sapply(wk, function(w) round(at(o, 7 * w)$TARC)),
      check.names = FALSE)
  })
  output$profile_plot <- renderPlot({
    d <- rbind(sim()$tr[, c("WEEK", "EASI", "arm")], sim()$un[, c("WEEK", "EASI", "arm")])
    ggplot(d, aes(WEEK, EASI, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 0.25 * input$easi0, linetype = 2, colour = "grey40") +
      annotate("text", x = 0, y = 0.25 * input$easi0, label = "EASI-75", vjust = -0.4, hjust = 0, size = 3) +
      scale_colour_manual(values = pal2) + labs(x = "Week", y = "EASI", colour = NULL) + theme_ad
  })

  output$pk_plot <- renderPlot({
    o <- sim()$tr
    d <- rbind(
      data.frame(WEEK = o$WEEK, conc = o$DUP_C, drug = "Dupilumab (mg/L)"),
      data.frame(WEEK = o$WEEK, conc = o$TRA_C, drug = "Tralokinumab (mg/L)"),
      data.frame(WEEK = o$WEEK, conc = o$LEB_C, drug = "Lebrikizumab (mg/L)"),
      data.frame(WEEK = o$WEEK, conc = o$NEM_C, drug = "Nemolizumab (mg/L)"))
    d <- d[d$drug %in% unique(d$drug[d$conc > 1e-6]), ]
    if (nrow(d) == 0) {
      pk <- ad_run(pars(), reg(), days = min(7, 7 * input$weeks), delta = 1 / 24)
      d <- rbind(data.frame(WEEK = pk$time * 24, conc = pk$UPA_C, drug = "Upadacitinib (ng/mL)"),
                 data.frame(WEEK = pk$time * 24, conc = pk$ABR_C, drug = "Abrocitinib (ng/mL)"))
      d <- d[d$drug %in% unique(d$drug[d$conc > 1e-6]), ]
      if (nrow(d) == 0) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
      return(ggplot(d, aes(WEEK, conc, colour = drug)) + geom_line(linewidth = 1) +
               labs(x = "Hour (first 7 days)", y = "Plasma concentration", colour = NULL) + theme_ad)
    }
    ggplot(d, aes(WEEK, conc, colour = drug)) + geom_line(linewidth = 1) +
      labs(x = "Week", y = "Serum concentration", colour = NULL) + theme_ad
  })
  output$te_plot <- renderPlot({
    o <- sim()$tr
    d <- rbind(data.frame(WEEK = o$WEEK, v = o$RO_PCT, k = "IL-4Rα blockade (skin)"),
               data.frame(WEEK = o$WEEK, v = o$IL13_NEUT_PCT, k = "IL-13 neutralised (skin)"),
               data.frame(WEEK = o$WEEK, v = o$IL31RA_PCT, k = "IL-31RA blockade"),
               data.frame(WEEK = o$WEEK, v = o$JAK_PCT, k = "JAK1 signalling block (daily sample)"))
    ggplot(d, aes(WEEK, v, colour = k)) + geom_line(linewidth = 1) + ylim(0, 100) +
      labs(x = "Week", y = "% target engagement", colour = NULL) + theme_ad +
      guides(colour = guide_legend(ncol = 2))
  })

  output$pd_plot <- renderPlot({
    o <- sim()$tr
    v <- c(TH2 = "Skin Th2 (rel.)", ILC = "ILC2 (rel.)", ALM = "Alarmins TSLP/IL-33 (rel.)",
           TNS = "Th22/Th17/Th1 (rel.)", SA = "S. aureus abundance (rel.)", BAR = "Barrier integrity (0-1)",
           S2_SIG = "Type-2 skin signal", SN_SIG = "Non-type-2 skin signal", ITCH = "Itch drive (rel.)")
    d <- do.call(rbind, lapply(names(v), function(k) data.frame(WEEK = o$WEEK, val = o[[k]], var = v[[k]])))
    ggplot(d, aes(WEEK, val)) + geom_line(colour = "#1F6FB2", linewidth = 0.9) +
      facet_wrap(~var, scales = "free_y", ncol = 3) + labs(x = "Week", y = NULL) + theme_ad
  })

  output$easi_plot <- renderPlot({
    d <- rbind(sim()$tr[, c("WEEK", "EASI", "arm")], sim()$un[, c("WEEK", "EASI", "arm")])
    ggplot(d, aes(WEEK, EASI, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(7, 21), linetype = 3, colour = "grey50") +
      scale_colour_manual(values = pal2) + labs(x = "Week", y = "EASI", colour = NULL) + theme_ad
  })
  output$nrs_plot <- renderPlot({
    d <- rbind(sim()$tr[, c("WEEK", "NRS", "arm")], sim()$un[, c("WEEK", "NRS", "arm")])
    ggplot(d, aes(WEEK, NRS, colour = arm)) + geom_line(linewidth = 1) + ylim(0, 10) +
      scale_colour_manual(values = pal2) + labs(x = "Week", y = "Peak-pruritus NRS", colour = NULL) + theme_ad
  })
  output$tewl_plot <- renderPlot({
    o <- sim()$tr
    ggplot(o, aes(WEEK, TEWL)) + geom_line(colour = "#1F6FB2", linewidth = 1) +
      geom_hline(yintercept = 8, linetype = 2, colour = "grey40") +
      labs(x = "Week", y = "TEWL (g/m²/h); dashed = healthy") + theme_ad
  })
  output$endpoint_tbl <- renderTable({
    o <- sim()$tr; e0 <- o$EASI[1]
    w16 <- at(o, 112); wl <- o[nrow(o), ]
    sev <- function(e) cut(e, c(-Inf, 1, 7, 21, 50, Inf), c("clear/almost clear", "mild", "moderate", "severe", "very severe"))
    data.frame(Endpoint = c("EASI wk 16", "% change wk 16", "EASI-75 wk 16 (typical patient)",
                            "Severity band wk 16", "NRS wk 16", "NRS change wk 16",
                            "EASI at horizon", "Severity band at horizon"),
               Value = c(round(w16$EASI, 1), round(100 * (w16$EASI / e0 - 1)),
                         ifelse(w16$EASI <= 0.25 * e0, "yes", "no"), as.character(sev(w16$EASI)),
                         round(w16$NRS, 1), round(w16$NRS - o$NRS[1], 1),
                         round(wl$EASI, 1), as.character(sev(wl$EASI))))
  })

  scen <- reactive({
    shiny::req(length(input$scen) > 0)
    defs <- ad_scenario_defs()[input$scen]
    base <- list(EASI0 = input$easi0, NRS0 = input$nrs0, PHI = input$phi, B0 = input$b0)
    do.call(rbind, lapply(names(defs), function(nm) {
      o <- ad_run(modifyList(base, defs[[nm]]$par), defs[[nm]]$reg, days = 364, delta = 2)
      o$scenario <- nm; o
    }))
  })
  output$scen_plot <- renderPlot({
    ggplot(scen(), aes(WEEK, EASI, colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Week", y = "EASI", colour = NULL) + theme_ad + guides(colour = guide_legend(ncol = 2))
  })
  output$scen_tbl <- renderTable({
    s <- scen()
    s %>% group_by(scenario) %>%
      summarise(`EASI wk 16` = round(EASI[which.min(abs(time - 112))], 1),
                `EASI wk 52` = round(EASI[which.min(abs(time - 364))], 1),
                `NRS wk 16` = round(NRS[which.min(abs(time - 112))], 1),
                `TARC wk 16` = round(TARC[which.min(abs(time - 112))]), .groups = "drop")
  })

  output$bio_plot <- renderPlot({
    o <- sim()$tr
    d <- rbind(data.frame(WEEK = o$WEEK, v = o$TARC, k = "Serum TARC/CCL17 (pg/mL)"),
               data.frame(WEEK = o$WEEK, v = o$IGE, k = "Total IgE (IU/mL)"),
               data.frame(WEEK = o$WEEK, v = o$EOS, k = "Blood eosinophils (/µL)"),
               data.frame(WEEK = o$WEEK, v = o$FLG, k = "Filaggrin expression (rel. untreated)"))
    ggplot(d, aes(WEEK, v)) + geom_line(colour = "#1F6FB2", linewidth = 1) +
      facet_wrap(~k, scales = "free_y") + labs(x = "Week", y = NULL) + theme_ad
  })

  vt <- eventReactive(input$vt_go, {
    pop <- ad_make_pop(input$vt_n, seed = input$vt_seed)
    par <- if (isTRUE(input$vt_tcs)) list(TCS_ON = 1) else list()
    obs <- c(0, 7, 14, 28, 56, 84, 112)
    a <- ad_trial(pop, list(ad_std(input$vt_drug)), obs = obs, par = par); a$arm <- "Active"
    p <- ad_trial(pop, NULL, obs = obs, par = par); p$arm <- "Placebo"
    rbind(a, p)
  }, ignoreNULL = FALSE)
  output$vt_tbl <- renderTable({
    d <- vt()
    do.call(rbind, lapply(c("Active", "Placebo"), function(a) {
      s <- ad_summ(d[d$arm == a, ], 112)
      data.frame(Arm = a, N = s$n, `EASI-75 %` = round(s$EASI75, 1), `EASI-90 %` = round(s$EASI90, 1),
                 `IGA 0/1 % (approx.)` = round(s$IGA01, 1), `Itch ≥4 %` = round(s$ITCH4, 1),
                 `Mean % EASI` = round(s$PCT_EASI, 1), check.names = FALSE)
    }))
  })
  output$vt_plot <- renderPlot({
    d <- vt() %>% group_by(arm, time) %>% summarise(EASI75 = 100 * mean(EASI75), .groups = "drop")
    ggplot(d, aes(time / 7, EASI75, colour = arm)) + geom_line(linewidth = 1) + geom_point() +
      scale_colour_manual(values = c(Active = "#1F6FB2", Placebo = "#9E3D3D")) +
      labs(x = "Week", y = "EASI-75 responders (%)", colour = NULL) + theme_ad
  })

  output$cal_tbl <- renderTable({
    f <- file.path(.ad_dir, "ad_calibration.csv")
    if (!file.exists(f)) f <- "ad_calibration.csv"
    if (!file.exists(f)) return(data.frame(note = "Run Rscript ad_mrgsolve_model.R to create ad_calibration.csv"))
    v <- read.csv(f)
    v$pass <- ifelse(v$pass, "PASS", "MISS")
    v[, c("area", "target", "model", "lower", "upper", "pass", "type", "source")]
  })
}

shinyApp(ui, server)
