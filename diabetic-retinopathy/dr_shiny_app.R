## =====================================================================
## Diabetic Retinopathy / DME — Shiny dashboard (v2.0, 2026-12-17)
## ---------------------------------------------------------------------
## 8 tabs
##   1) Patient profile   — phenotype, baseline state, natural history
##   2) Drug PK           — vitreous / plasma anti-VEGF, dexamethasone
##   3) VEGF & Ang-2 PD   — free VEGF, drug-VEGF complex, free Ang-2
##   4) Disease drivers   — ROS, cytokines, leukostasis, pericytes, perfusion
##   5) Clinical endpoints— BCVA, CST, DRSS, neovascularisation
##   6) Scenario comparison — the 12 library scenarios side by side
##   7) Biomarkers        — HbA1c/eAG, aqueous VEGF, Ang-2, IOP, NPI
##   8) Calibration & about — 37 published anchors, PASS / MISS
##
## Run from this directory:   shiny::runApp("dr_shiny_app.R")
## Requires: shiny, shinydashboard, mrgsolve, dplyr, tidyr, ggplot2, DT
##
## v1.0 shipped its own fixed-step Euler solver with different equations
## and parameters from dr_mrgsolve_model.R, so the app and the model could
## never agree. v2.0 sources the model file and simulates with mrgsolve.
## =====================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)),
                    error = function(e) getwd())
if (!file.exists(file.path(app_dir, "dr_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "dr_mrgsolve_model.R"), local = TRUE)
MOD <- dr_model(quiet = TRUE)

PHEN_LABELS <- c(
  "Centre-involved DME, vision loss (VIVID / YOSEMITE)" = "dme",
  "DME, Protocol T entry"                                = "dme_protT",
  "Severe NPDR without DME (PANORAMA)"                   = "npdr",
  "Active PDR without DME (CLARITY)"                     = "pdr",
  "Mild NPDR, DCCT conventional"                         = "dcct",
  "No diabetes (reference)"                              = "healthy")

DRUG_LABELS <- c("None" = "none", "Aflibercept 2 mg" = "aflibercept",
                 "Ranibizumab 0.5 mg" = "ranibizumab",
                 "Bevacizumab 1.25 mg" = "bevacizumab",
                 "Faricimab 6 mg" = "faricimab")

theme_dr <- theme_bw(base_size = 13) +
  theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

long_plot <- function(d, vars, labels, ylab, log = FALSE, hline = NULL) {
  dd <- d %>% select(time, all_of(vars)) %>%
    pivot_longer(-time, names_to = "var", values_to = "value") %>%
    mutate(var = factor(var, levels = vars, labels = labels),
           week = time / 7)
  if (log) dd <- dd %>% filter(value > 0)
  p <- ggplot(dd, aes(week, value, colour = var)) + geom_line(linewidth = 1) +
    labs(x = "Week", y = ylab, colour = NULL) + theme_dr
  if (log) p <- p + scale_y_log10()
  if (!is.null(hline)) p <- p + geom_hline(yintercept = hline, linetype = 2, colour = "grey40")
  p
}

## ---------------------------------------------------------------------
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "DR / DME QSP v2.0", titleWidth = 260),
  dashboardSidebar(
    width = 300,
    sidebarMenu(
      id = "tabs",
      menuItem("1 Patient profile", tabName = "patient", icon = icon("user")),
      menuItem("2 Drug PK", tabName = "pk", icon = icon("syringe")),
      menuItem("3 VEGF & Ang-2", tabName = "pd", icon = icon("dna")),
      menuItem("4 Disease drivers", tabName = "drivers", icon = icon("fire")),
      menuItem("5 Clinical endpoints", tabName = "clin", icon = icon("eye")),
      menuItem("6 Scenario comparison", tabName = "scen", icon = icon("layer-group")),
      menuItem("7 Biomarkers", tabName = "bio", icon = icon("vial")),
      menuItem("8 Calibration & about", tabName = "about", icon = icon("check"))
    ),
    selectInput("phen", "Patient phenotype", PHEN_LABELS, selected = "dme"),
    numericInput("a1c0", "Baseline HbA1c (%)", 7.7, 5, 14, 0.1),
    numericInput("va0", "Baseline BCVA (ETDRS letters)", 62, 20, 90, 1),
    sliderInput("a1c_tgt", "HbA1c target from day 0 (%)", 5.5, 12, 7.7, 0.1),
    selectInput("drug", "Intravitreal anti-VEGF", DRUG_LABELS, "aflibercept"),
    sliderInput("nload", "Monthly loading doses", 0, 8, 5, 1),
    sliderInput("maint", "Maintenance interval (weeks, 0 = none)", 0, 16, 8, 4),
    checkboxInput("dex", "Dexamethasone implant 0.7 mg", FALSE),
    sliderInput("dexint", "Implant interval (weeks)", 12, 36, 24, 4),
    checkboxInput("prp", "Panretinal photocoagulation at day 0", FALSE),
    sliderInput("yrs", "Simulation horizon (years)", 1, 5, 2, 1)
  ),
  dashboardBody(
    tabItems(
      tabItem("patient",
        fluidRow(valueBoxOutput("vb_va", 3), valueBoxOutput("vb_cst", 3),
                 valueBoxOutput("vb_drss", 3), valueBoxOutput("vb_vegf", 3)),
        fluidRow(
          box(width = 5, title = "Baseline state (after drug-free burn-in)",
              DTOutput("tbl_base")),
          box(width = 7, title = "Natural history from diagnosis to baseline",
              plotOutput("p_hist", height = 360)))),
      tabItem("pk",
        fluidRow(box(width = 6, title = "Vitreous free drug (ug/mL)",
                     plotOutput("p_cvit", height = 330)),
                 box(width = 6, title = "Plasma free drug (ng/mL)",
                     plotOutput("p_cplas", height = 330))),
        fluidRow(box(width = 6, title = "Vitreous dexamethasone (ug/mL)",
                     plotOutput("p_dex", height = 300)),
                 box(width = 6, title = "PK summary", DTOutput("tbl_pk")))),
      tabItem("pd",
        fluidRow(box(width = 6, title = "Free VEGF (pg/mL)",
                     plotOutput("p_vegf", height = 340)),
                 box(width = 6, title = "Drug-VEGF complex (pM)",
                     plotOutput("p_cplx", height = 340))),
        fluidRow(box(width = 6, title = "Angiopoietin-2: total vs free (relative)",
                     plotOutput("p_ang2", height = 300)),
                 box(width = 6, title = "Notes", htmlOutput("pd_note")))),
      tabItem("drivers",
        fluidRow(box(width = 6, title = "Injury network (healthy = 1)",
                     plotOutput("p_inj", height = 340)),
                 box(width = 6, title = "Microvasculature",
                     plotOutput("p_vasc", height = 340))),
        fluidRow(box(width = 12, title = "Blood-retinal barrier leakage index",
                     plotOutput("p_perm", height = 260)))),
      tabItem("clin",
        fluidRow(box(width = 6, title = "BCVA (ETDRS letters)",
                     plotOutput("p_va", height = 320)),
                 box(width = 6, title = "Central subfield thickness (um)",
                     plotOutput("p_cst", height = 320))),
        fluidRow(box(width = 6, title = "DR severity (continuous ETDRS steps)",
                     plotOutput("p_drss", height = 300)),
                 box(width = 6, title = "Endpoint summary", DTOutput("tbl_end")))),
      tabItem("scen",
        fluidRow(box(width = 4,
                     selectInput("scen_var", "Endpoint",
                                 c("BCVA (letters)" = "VA", "CST (um)" = "CST",
                                   "DRSS (steps)" = "DRSS", "Free VEGF (pg/mL)" = "VEGF_PG",
                                   "NV (disc areas)" = "NV", "HbA1c (%)" = "A1C")),
                     checkboxGroupInput("scen_sel", "Scenarios",
                                        choices = NULL)),
                 box(width = 8, plotOutput("p_scen", height = 430))),
        fluidRow(box(width = 12, title = "Week 52 / 104 summary (each scenario uses its own phenotype)",
                     DTOutput("tbl_scen")))),
      tabItem("bio",
        fluidRow(box(width = 6, title = "HbA1c and estimated average glucose",
                     plotOutput("p_a1c", height = 300)),
                 box(width = 6, title = "Intraocular pressure (steroid response, mmHg)",
                     plotOutput("p_iop", height = 300))),
        fluidRow(box(width = 6, title = "Nonperfusion index",
                     plotOutput("p_npi", height = 280)),
                 box(width = 6, title = "Biomarker table (week 0 / 52 / end)",
                     DTOutput("tbl_bio")))),
      tabItem("about",
        fluidRow(box(width = 12, title = "Calibration anchors",
                     actionButton("run_checks", "Run the 37 checks (about 5 s)"),
                     br(), br(), DTOutput("tbl_checks"))),
        fluidRow(box(width = 12, title = "About the model", htmlOutput("about"))))
    )
  )
)

## ---------------------------------------------------------------------
server <- function(input, output, session) {

  observeEvent(input$phen, {
    ph <- dr_phenotypes[[input$phen]]
    updateNumericInput(session, "a1c0", value = ph$A1C0)
    updateSliderInput(session, "a1c_tgt", value = ph$A1C0)
    updateNumericInput(session, "va0", value = if (is.na(ph$VA0)) 85 else ph$VA0)
  })

  phen <- reactive({
    ph <- dr_phenotypes[[input$phen]]
    ph$A1C0 <- input$a1c0
    if (input$phen != "healthy") ph$VA0 <- input$va0
    ph
  })

  base_state <- reactive(dr_baseline(MOD, phen()))

  sim <- reactive({
    ph <- phen()
    end <- input$yrs * 364
    m <- set_par(MOD, ph$par)
    m <- param(m, A1C_BASE = ph$A1C0, A1C_TGT = input$a1c_tgt, T_GLY = 0,
               PRP = as.numeric(input$prp), T_PRP = 0)
    m <- init(m, base_state())
    evs <- NULL
    if (input$drug != "none" && (input$nload > 0 || input$maint > 0)) {
      m <- param(m, drug_par(input$drug))
      tt <- reg_times(max(input$nload, 1), 28,
                      if (input$maint > 0) input$maint * 7 else NA, end)
      evs <- ivt(input$drug, tt)
    }
    if (input$dex) {
      e2 <- dex_implant(seq(0, end - 1, by = input$dexint * 7))
      evs <- if (is.null(evs)) e2 else c(evs, e2)
    }
    if (is.null(evs)) mrgsim_df(m, end = end, delta = 1)
    else mrgsim_df(m, events = evs, end = end, delta = 1)
  })

  hist_sim <- reactive({
    ph <- phen()
    m <- set_par(MOD, ph$par)
    m <- param(m, A1C_BASE = ph$A1C_HIST, A1C_TGT = ph$A1C_HIST)
    m <- init(m, A1C = ph$A1C_HIST)
    mrgsim_df(m, end = ph$DUR * 365.25, delta = 30) %>% mutate(year = time / 365.25)
  })

  ## ---- tab 1 ----
  output$vb_va <- renderValueBox({ s <- base_state()
    valueBox(sprintf("%.0f", s$VA), sprintf("BCVA letters (20/%.0f)",
             20 * 10^((85 - s$VA) / 50)), icon = icon("eye"), color = "blue") })
  output$vb_cst <- renderValueBox({ s <- base_state()
    valueBox(sprintf("%.0f um", s$CST), "Central subfield thickness",
             icon = icon("layer-group"), color = if (s$CST > 320) "red" else "green") })
  output$vb_drss <- renderValueBox({ d <- sim()
    valueBox(drss_level(d$DRSS[1]), sprintf("ETDRS DRSS level (%.1f steps)", d$DRSS[1]),
             icon = icon("chart-line"), color = "yellow") })
  output$vb_vegf <- renderValueBox({ s <- base_state()
    valueBox(sprintf("%.0f", s$VEGF * 38), "Free VEGF (pg/mL)",
             icon = icon("dna"), color = "purple") })
  output$tbl_base <- renderDT({
    s <- base_state()
    v <- c("A1C","AGE","ROS","CYT","LEUK","ANG2","VEGF","PERI","CAP","PERM","CST","DRV","NV","DEF","VA")
    datatable(data.frame(State = v, Value = round(unlist(s[v]), 3)),
              rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })
  output$p_hist <- renderPlot({
    d <- hist_sim()
    dd <- d %>% transmute(year, `Pericyte coverage` = PERI,
                          `Nonperfusion` = 1 - CAP,
                          `Free VEGF / 50 pM` = VEGF / 50,
                          `DRSS / 12` = DRSS / 12) %>%
      pivot_longer(-year)
    ggplot(dd, aes(year, value, colour = name)) + geom_line(linewidth = 1) +
      labs(x = "Years since diagnosis", y = "Fraction", colour = NULL) + theme_dr
  })

  ## ---- tab 2 ----
  output$p_cvit  <- renderPlot(long_plot(sim(), "C_VIT", "Vitreous", "ug/mL", log = TRUE))
  output$p_cplas <- renderPlot(long_plot(sim(), "C_PLAS", "Plasma", "ng/mL", log = TRUE))
  output$p_dex   <- renderPlot(long_plot(sim(), c("C_DEX", "E_DEX"),
                                         c("Dexamethasone (ug/mL)", "Fractional effect"), "value"))
  output$tbl_pk <- renderDT({
    d <- sim()
    datatable(data.frame(
      Metric = c("Vitreous Cmax (ug/mL)", "Plasma Cmax (ng/mL)",
                 "Vitreous half-life (d)", "Apparent KD for VEGF (nM)",
                 "Injections in horizon"),
      Value = c(signif(max(d$C_VIT), 3), signif(max(d$C_PLAS), 3),
                if (input$drug == "none") NA else dr_drugs[[input$drug]]$THALF_VIT,
                if (input$drug == "none") NA else dr_drugs[[input$drug]]$KD_APP,
                if (input$drug == "none") 0 else
                  length(reg_times(max(input$nload, 1), 28,
                                   if (input$maint > 0) input$maint * 7 else NA,
                                   input$yrs * 364)))),
      rownames = FALSE, options = list(dom = "t"))
  })

  ## ---- tab 3 ----
  output$p_vegf <- renderPlot(long_plot(sim(), "VEGF_PG", "Free VEGF", "pg/mL",
                                        log = TRUE, hline = 38))
  output$p_cplx <- renderPlot(long_plot(sim(), "CPLX", "Complex", "pM"))
  output$p_ang2 <- renderPlot(long_plot(sim(), c("ANG2", "ANG2_FREE"),
                                        c("Total Ang-2", "Free Ang-2"), "relative to healthy"))
  output$pd_note <- renderUI(HTML(paste0(
    "<p>Dashed line: healthy vitreous VEGF (1 pM, ~38 pg/mL).</p>",
    "<p>Suppression times are calibrated to aqueous measurements: ranibizumab 34 &plusmn; 5 d, ",
    "aflibercept 67-71 d (Fauser 2014, 2016). Only faricimab neutralises Ang-2 ",
    "(Diack 2024: ~80 % suppressed at week 8).</p>")))

  ## ---- tab 4 ----
  output$p_inj <- renderPlot(long_plot(sim(), c("ROS", "CYT", "LEUK", "ANG2"),
                                       c("ROS", "Cytokines", "Leukostasis", "Ang-2"), "relative"))
  output$p_vasc <- renderPlot(long_plot(sim(), c("PERI", "CAP"),
                                        c("Pericyte coverage", "Perfused capillaries"), "fraction"))
  output$p_perm <- renderPlot(long_plot(sim(), "PERM", "Leakage index", "relative", hline = 1))

  ## ---- tab 5 ----
  output$p_va   <- renderPlot(long_plot(sim(), "VA", "BCVA", "letters"))
  output$p_cst  <- renderPlot(long_plot(sim(), "CST", "CST", "um", hline = 320))
  output$p_drss <- renderPlot(long_plot(sim(), c("DRSS", "DRV"),
                                        c("Total DRSS", "VEGF-dependent part"), "steps"))
  output$tbl_end <- renderDT({
    d <- sim(); tt <- c(0, 364, max(d$time))
    g <- function(v) sapply(tt, function(t) d[[v]][which.min(abs(d$time - t))])
    datatable(data.frame(
      Endpoint = c("BCVA (letters)", "CST (um)", "DRSS (steps)", "DRSS level",
                   "NV (disc areas)"),
      Baseline = c(round(g("VA")[1], 1), round(g("CST")[1]), round(g("DRSS")[1], 2),
                   drss_level(g("DRSS")[1]), round(g("NV")[1], 2)),
      Week52 = c(round(g("VA")[2], 1), round(g("CST")[2]), round(g("DRSS")[2], 2),
                 drss_level(g("DRSS")[2]), round(g("NV")[2], 2)),
      End = c(round(g("VA")[3], 1), round(g("CST")[3]), round(g("DRSS")[3], 2),
              drss_level(g("DRSS")[3]), round(g("NV")[3], 2))),
      rownames = FALSE, options = list(dom = "t"))
  })

  ## ---- tab 6 ----
  scen_all <- reactive({
    withProgress(message = "Running 12 scenarios", value = 0.5, run_all(MOD, delta = 7))
  })
  observe({
    labs <- unique(scen_all()$Scenario)
    updateCheckboxGroupInput(session, "scen_sel", choices = labs,
                             selected = labs[grepl("^S[0-8] ", labs)])
  })
  output$p_scen <- renderPlot({
    shiny::req(input$scen_sel)
    d <- scen_all() %>% filter(Scenario %in% input$scen_sel)
    ggplot(d, aes(time / 7, .data[[input$scen_var]], colour = Scenario)) +
      geom_line(linewidth = 1) + labs(x = "Week", y = input$scen_var, colour = NULL) +
      theme_dr + guides(colour = guide_legend(ncol = 2))
  })
  output$tbl_scen <- renderDT({
    d <- scen_all()
    s <- d %>% group_by(Scenario) %>% summarise(
      `BCVA 0` = VA[time == 0][1],
      `dBCVA w52` = VA[time == 364][1] - VA[time == 0][1],
      `dBCVA w104` = VA[time == 728][1] - VA[time == 0][1],
      `CST 0` = CST[time == 0][1],
      `dCST w52` = CST[time == 364][1] - CST[time == 0][1],
      `dDRSS w52` = DRSS[time == 364][1] - DRSS[time == 0][1],
      `NV w52` = NV[time == 364][1], .groups = "drop") %>%
      mutate(across(where(is.numeric), ~ round(.x, 1)))
    datatable(s, rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  ## ---- tab 7 ----
  output$p_a1c <- renderPlot(long_plot(sim() %>% mutate(EAG10 = EAG / 20),
                                       c("A1C", "EAG10"), c("HbA1c (%)", "eAG / 20 (mg/dL)"), "value"))
  output$p_iop <- renderPlot(long_plot(sim(), "IOP", "IOP", "mmHg"))
  output$p_npi <- renderPlot(long_plot(sim(), "NPI", "Nonperfusion index", "fraction"))
  output$tbl_bio <- renderDT({
    d <- sim(); tt <- c(0, 364, max(d$time))
    g <- function(v) round(sapply(tt, function(t) d[[v]][which.min(abs(d$time - t))]), 2)
    vv <- c(HbA1c = "A1C", `eAG (mg/dL)` = "EAG", `Free VEGF (pg/mL)` = "VEGF_PG",
            `Free Ang-2 (rel.)` = "ANG2_FREE", `Cytokines (rel.)` = "CYT",
            `Leakage index` = "PERM", `Pericytes` = "PERI", `Nonperfusion` = "NPI",
            `IOP (mmHg)` = "IOP")
    m <- t(sapply(vv, g)); colnames(m) <- c("Week 0", "Week 52", "End")
    datatable(data.frame(Biomarker = names(vv), m, check.names = FALSE),
              rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  ## ---- tab 8 ----
  checks <- eventReactive(input$run_checks, {
    withProgress(message = "Running calibration checks", value = 0.5, {
      env <- new.env()
      env$.dr_mod <- MOD
      old <- setwd(app_dir); on.exit(setwd(old))
      capture.output(res <- source("dr_calibration_checks.R", local = env)$value)
      res
    })
  })
  output$tbl_checks <- renderDT({
    shiny::req(checks())
    datatable(checks(), rownames = FALSE, options = list(pageLength = 40, dom = "t")) %>%
      formatStyle("result", color = styleEqual(c("PASS", "MISS"), c("green", "red")))
  })
  output$about <- renderUI(HTML(paste0(
    "<p><b>Structure.</b> 22 ODEs: anti-VEGF ocular/systemic PK with drug-VEGF binding, ",
    "a two-stage dexamethasone implant, HbA1c with a slow glycaemic-memory state, an injury ",
    "network (ROS, cytokines, leukostasis, Ang-2, VEGF), pericyte coverage and capillary ",
    "perfusion, barrier leakage driving CST, VEGF-dependent DRSS lesions, neovascularisation, ",
    "an irreversible letter deficit and BCVA.</p>",
    "<p><b>Patients</b> are generated by a drug-free burn-in from a healthy eye (an exact fixed ",
    "point) over the diabetes duration at the historical HbA1c; baseline BCVA is an input.</p>",
    "<p><b>Not modelled:</b> early worsening after rapid HbA1c reduction, vitreous haemorrhage ",
    "and tractional detachment as discrete events, cataract after steroid, inter-patient ",
    "variability (each phenotype is a mean patient).</p>",
    "<p>Audit and calibration: <code>dr_validation_report.md</code>. References: ",
    "<code>dr_references.md</code>.</p>")))
}

shinyApp(ui, server)
