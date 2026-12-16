## =============================================================================
## Colorectal Cancer (CRC) QSP — interactive Shiny dashboard (v2.0)
##
##   Rscript -e 'shiny::runApp("colorectal-cancer/crc_shiny_app.R", port = 8080)'
##
## 8 tabs: Patient Profile · PK · PD Indicators · Clinical Endpoints ·
##         Scenario Comparison · Biomarkers · Toxicity · Virtual Population
##
## v1 kept a *second, abridged copy* of the model inline, so the app and the
## model file could (and did) disagree.  This version sources
## crc_mrgsolve_model.R, which is the single definition of the model.
## =============================================================================

suppressPackageStartupMessages({
  library(shiny); library(shinydashboard); library(mrgsolve)
  library(dplyr); library(tidyr); library(ggplot2); library(DT)
})

.app_dir <- tryCatch(dirname(attr(body(function() NULL), "srcfile")$filename),
                     error = function(e) NULL)
if (is.null(.app_dir) || !nzchar(.app_dir)) .app_dir <- getwd()
.model_file <- file.path(.app_dir, "crc_mrgsolve_model.R")
if (!file.exists(.model_file)) .model_file <- "crc_mrgsolve_model.R"
source(.model_file, local = FALSE)

MOD <- crc_model()

REGIMENS <- c("No treatment"                   = "none",
              "mFOLFOX6"                       = "FOLFOX",
              "FOLFIRI"                        = "FOLFIRI",
              "FOLFOXIRI"                      = "FOLFOXIRI",
              "mFOLFOX6 + bevacizumab"         = "FOLFOX_BEV",
              "FOLFIRI + bevacizumab"          = "FOLFIRI_BEV",
              "FOLFOXIRI + bevacizumab"        = "FOLFOXIRI_BEV",
              "FOLFIRI + cetuximab"            = "FOLFIRI_CTX",
              "Pembrolizumab 200 mg q3w"       = "PEMBRO",
              "Regorafenib 160 mg (3 wk on)"   = "REGORAFENIB")

THEME <- theme_bw(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom")

PAL <- c("#2F6FB7", "#C0392B", "#1E8449", "#8E44AD", "#D68910",
         "#117A8B", "#7F8C8D", "#B03A6B", "#4D5656", "#5B8C5A")

## ─────────────────────────────────────────────────────────────────────────────
## UI
## ─────────────────────────────────────────────────────────────────────────────
ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "CRC QSP v2.0", titleWidth = 260),
  dashboardSidebar(width = 260,
    sidebarMenu(id = "tabs",
      menuItem("Patient profile",    tabName = "patient",   icon = icon("user")),
      menuItem("Pharmacokinetics",   tabName = "pk",        icon = icon("pills")),
      menuItem("PD indicators",      tabName = "pd",        icon = icon("chart-line")),
      menuItem("Clinical endpoints", tabName = "clinical",  icon = icon("hospital")),
      menuItem("Scenario comparison",tabName = "scenario",  icon = icon("layer-group")),
      menuItem("Biomarkers",         tabName = "biomarker", icon = icon("dna")),
      menuItem("Toxicity",           tabName = "tox",       icon = icon("triangle-exclamation")),
      menuItem("Virtual population", tabName = "vpop",      icon = icon("users"))
    ),
    tags$div(style = "padding:10px 14px; color:#b8c7ce; font-size:12px;",
      "Research and teaching model. Not for clinical use.")
  ),
  dashboardBody(
    tabItems(

      tabItem("patient",
        fluidRow(
          box(title = "Patient", width = 4, status = "primary", solidHeader = TRUE,
            numericInput("bsa", "Body surface area (m²)", 1.73, 1.2, 2.5, 0.01),
            numericInput("wt",  "Body weight (kg)", 70, 40, 130, 1),
            numericInput("sld0","Baseline sum of diameters (mm)", 35, 10, 150, 1),
            numericInput("tvdt","Tumour volume doubling time (days)", 110, 30, 300, 5)
          ),
          box(title = "Tumour molecular profile", width = 4, status = "warning",
              solidHeader = TRUE,
            radioButtons("ras", "RAS / BRAF status",
              c("Wild type (anti-EGFR can work)" = "1",
                "RAS or BRAF mutant"             = "0"), selected = "1"),
            radioButtons("msi", "Mismatch repair status",
              c("MSS / pMMR" = "0", "MSI-H / dMMR" = "1"), selected = "0"),
            helpText("Cetuximab has effect only with wild-type RAS/BRAF; ",
                     "pembrolizumab only with MSI-H disease. Both nulls are ",
                     "enforced by the model, not by the interface.")
          ),
          box(title = "Pharmacogenetics and regimen", width = 4, status = "success",
              solidHeader = TRUE,
            checkboxInput("ugt", "UGT1A1*28/*28 poor glucuronidator", FALSE),
            checkboxInput("dpd", "Partial DPYD deficiency", FALSE),
            selectInput("regimen", "Regimen", REGIMENS, selected = "FOLFOX"),
            numericInput("ncyc", "Number of 2-weekly cycles", 12, 1, 26, 1),
            numericInput("months", "Simulation horizon (months)", 18, 3, 60, 3),
            actionButton("run", "Run simulation", class = "btn-success btn-lg",
                         icon = icon("play"))
          )
        ),
        fluidRow(
          box(title = "What this profile implies", width = 12, status = "info",
              solidHeader = TRUE, tableOutput("eligibility"))
        )
      ),

      tabItem("pk",
        fluidRow(
          box(title = "5-FU plasma concentration, cycle 1", width = 6,
              plotOutput("pk_fu", height = 300)),
          box(title = "Oxaliplatin (Pt-UF) and SN-38, cycle 1", width = 6,
              plotOutput("pk_ox", height = 300))
        ),
        fluidRow(
          box(title = "Monoclonal antibody concentrations", width = 6,
              plotOutput("pk_mab", height = 300)),
          box(title = "Target occupancy", width = 6,
              plotOutput("pk_occ", height = 300))
        ),
        fluidRow(
          box(title = "Exposure summary, cycle 1", width = 12,
              DTOutput("pk_tbl"))
        )
      ),

      tabItem("pd",
        fluidRow(
          box(title = "Sum of longest diameters", width = 6,
              plotOutput("pd_sld", height = 320)),
          box(title = "Sensitive and resistant tumour cells", width = 6,
              plotOutput("pd_cells", height = 320))
        ),
        fluidRow(
          box(title = "Resistant fraction", width = 4,
              plotOutput("pd_rfrac", height = 280)),
          box(title = "CD8 effector level", width = 4,
              plotOutput("pd_teff", height = 280)),
          box(title = "Tumour perfusion (bevacizumab target)", width = 4,
              plotOutput("pd_perf", height = 280))
        )
      ),

      tabItem("clinical",
        fluidRow(
          valueBoxOutput("vb_bor", width = 3),
          valueBoxOutput("vb_best", width = 3),
          valueBoxOutput("vb_pfs", width = 3),
          valueBoxOutput("vb_nadir", width = 3)
        ),
        fluidRow(
          box(title = "Change from baseline with RECIST thresholds", width = 8,
              plotOutput("clin_pct", height = 360)),
          box(title = "RECIST 1.1 rules used", width = 4, status = "info",
            tags$ul(
              tags$li("PR: at least a 30 % decrease in the sum of diameters"),
              tags$li("PD: at least a 20 % increase over the nadir and at least 5 mm"),
              tags$li("SD: neither PR nor PD"),
              tags$li("Scans every 8 weeks, with a ±7-day window")),
            tags$hr(),
            tags$p(tags$b("Limitation: "),
                   "this is a lesion-sum model. New lesions and non-target ",
                   "progression are not represented, so progression is read ",
                   "off the diameter sum alone.")
          )
        ),
        fluidRow(
          box(title = "Reference trial endpoints", width = 12, status = "info",
              DTOutput("trial_tbl"))
        )
      ),

      tabItem("scenario",
        fluidRow(
          box(title = "Regimens to compare", width = 12, status = "primary",
            checkboxGroupInput("cmp", NULL, choices = REGIMENS,
              selected = c("none", "FOLFOX", "FOLFOX_BEV", "FOLFIRI_CTX"),
              inline = TRUE),
            actionButton("runcmp", "Compare", class = "btn-primary",
                         icon = icon("scale-balanced"))
          )
        ),
        fluidRow(
          box(title = "Sum of diameters", width = 6, plotOutput("cmp_sld", height = 340)),
          box(title = "CEA", width = 6, plotOutput("cmp_cea", height = 340))
        ),
        fluidRow(box(title = "Summary", width = 12, DTOutput("cmp_tbl")))
      ),

      tabItem("biomarker",
        fluidRow(
          box(title = "CEA", width = 6, plotOutput("bm_cea", height = 300)),
          box(title = "ctDNA", width = 6, plotOutput("bm_ct", height = 300))
        ),
        fluidRow(
          box(title = "Free plasma VEGF", width = 6, plotOutput("bm_vegf", height = 300)),
          box(title = "Biomarker nadirs and timing", width = 6, DTOutput("bm_tbl"))
        )
      ),

      tabItem("tox",
        fluidRow(
          box(title = "Absolute neutrophil count", width = 8,
              plotOutput("tox_anc", height = 360)),
          box(title = "Neutropenia grading", width = 4, status = "info",
            tags$ul(
              tags$li("Grade 1: 1.5 to below the lower limit of normal"),
              tags$li("Grade 2: 1.0 to below 1.5"),
              tags$li("Grade 3: 0.5 to below 1.0"),
              tags$li("Grade 4: below 0.5")),
            tags$hr(),
            tableOutput("tox_tbl"))
        ),
        fluidRow(
          box(title = "Myelosuppression model", width = 12, status = "info",
            tags$p("Five-compartment transit model of Friberg et al. ",
                   tags$i("J Clin Oncol"), " 2002 (PMID 12488418): a ",
                   "proliferating pool, three transit compartments and the ",
                   "circulating pool, with mean transit time 125 h, feedback ",
                   "exponent 0.17, and linear drug effect on proliferation ",
                   "from 5-FU, platinum and SN-38."))
        )
      ),

      tabItem("vpop",
        fluidRow(
          box(title = "Virtual population", width = 4, status = "primary",
            numericInput("npop", "Number of subjects", 120, 20, 1000, 20),
            numericInput("vmonths", "Horizon (months)", 24, 6, 48, 6),
            actionButton("runpop", "Simulate population", class = "btn-primary",
                         icon = icon("users")),
            helpText("Between-subject variability on drug sensitivity, growth ",
                     "rate, baseline burden, pre-existing resistance, 5-FU ",
                     "clearance, antigenicity, marrow sensitivity and baseline ",
                     "neutrophil count.")),
          box(title = "Waterfall plot of best response", width = 8,
              plotOutput("pop_wf", height = 340))
        ),
        fluidRow(
          box(title = "Spaghetti plot", width = 6, plotOutput("pop_spag", height = 320)),
          box(title = "Endpoints", width = 6, DTOutput("pop_tbl"))
        )
      )
    )
  )
)

## ─────────────────────────────────────────────────────────────────────────────
## SERVER
## ─────────────────────────────────────────────────────────────────────────────
server <- function(input, output, session) {

  pars <- reactive({
    list(BSA = input$bsa, WT = input$wt, SLD0 = input$sld0, TVDT = input$tvdt,
         RASWT = as.numeric(input$ras), MSI = as.numeric(input$msi),
         UGTPM = as.numeric(isTRUE(input$ugt)), DPDdef = as.numeric(isTRUE(input$dpd)))
  })

  run_one <- function(regimen, months = NULL, fine = FALSE) {
    crc_simulate(MOD, regimen = regimen, params = pars(),
                 n_cycles = input$ncyc,
                 end = 24 * 30.4375 * (months %||% input$months),
                 delta = if (fine) 1 else 12)
  }
  `%||%` <- function(a, b) if (is.null(a)) b else a

  sim <- eventReactive(input$run, { run_one(input$regimen) }, ignoreNULL = FALSE)
  sim1 <- eventReactive(input$run, { run_one(input$regimen, months = 1, fine = TRUE) },
                        ignoreNULL = FALSE)

  ## ── Tab 1 ------------------------------------------------------------------
  output$eligibility <- renderTable({
    ras <- input$ras == "1"; msi <- input$msi == "1"
    data.frame(
      Agent = c("Cetuximab / panitumumab", "Pembrolizumab", "Irinotecan",
                "Fluoropyrimidine", "Bevacizumab"),
      `Model behaviour` = c(
        if (ras) "Active (RAS/BRAF wild type)" else "No effect (RAS/BRAF mutant)",
        if (msi) "Active (MSI-H / dMMR)" else "Essentially no effect (MSS)",
        if (isTRUE(input$ugt)) "SN-38 exposure raised; more neutropenia"
          else "Standard SN-38 exposure",
        if (isTRUE(input$dpd)) "Clearance halved; exposure roughly doubled"
          else "Standard 5-FU clearance",
        "Cytostatic: lowers growth rate through tumour perfusion"),
      Evidence = c("PMID 18316791, 24024839", "PMID 26028255, 33264544",
                   "PMID 15007088", "PMID 26573078", "PMID 18421054"),
      check.names = FALSE)
  })

  ## ── Tab 2: PK --------------------------------------------------------------
  output$pk_fu <- renderPlot({
    d <- sim1()
    ggplot(d, aes(time, CP_FU)) + geom_line(colour = PAL[1], linewidth = 0.9) +
      labs(x = "Time (h)", y = "5-FU (mg/L)") +
      coord_cartesian(xlim = c(0, 120)) + THEME
  })
  output$pk_ox <- renderPlot({
    d <- sim1() %>%
      transmute(time, `Oxaliplatin Pt-UF (mg/L)` = CP_OX,
                `SN-38 (ng/mL)` = CP_SN) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value, colour = name)) +
      geom_line(linewidth = 0.9) + facet_wrap(~name, scales = "free_y", ncol = 1) +
      scale_colour_manual(values = PAL[2:3], guide = "none") +
      labs(x = "Time (h)", y = NULL) + coord_cartesian(xlim = c(0, 120)) + THEME
  })
  output$pk_mab <- renderPlot({
    d <- sim() %>%
      transmute(month, Bevacizumab = CP_BEV, Cetuximab = CP_CTX,
                Pembrolizumab = CP_PEM) %>%
      pivot_longer(-month) %>% filter(value > 1e-6)
    if (!nrow(d)) return(ggplot() + annotate("text", 1, 1,
      label = "No monoclonal antibody in this regimen") + theme_void())
    ggplot(d, aes(month, value, colour = name)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(x = "Months", y = "Concentration (µg/mL)") + THEME
  })
  output$pk_occ <- renderPlot({
    d <- sim() %>% transmute(month, `EGFR occupancy` = OCCCTX,
                             `PD-1 occupancy` = OCCPD1) %>% pivot_longer(-month)
    ggplot(d, aes(month, value, colour = name)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = PAL[c(4, 5)], name = NULL) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(x = "Months", y = "Fractional occupancy") + THEME
  })
  output$pk_tbl <- renderDT({
    d <- sim1()
    auc <- function(x) sum(diff(d$time) * head(x, -1))
    datatable(data.frame(
      Analyte = c("5-FU", "Oxaliplatin (Pt-UF)", "Irinotecan", "SN-38",
                  "Bevacizumab", "Cetuximab", "Pembrolizumab"),
      Cmax = signif(c(max(d$CP_FU), max(d$CP_OX), max(d$CP_IRI), max(d$CP_SN),
                      max(d$CP_BEV), max(d$CP_CTX), max(d$CP_PEM)), 3),
      Units = c("mg/L", "mg/L", "mg/L", "ng/mL", "µg/mL", "µg/mL", "µg/mL"),
      `AUC 0-28 d` = signif(c(auc(d$CP_FU), auc(d$CP_OX), auc(d$CP_IRI),
                              auc(d$CP_SN), auc(d$CP_BEV), auc(d$CP_CTX),
                              auc(d$CP_PEM)), 3),
      check.names = FALSE), options = list(dom = "t", pageLength = 10),
      rownames = FALSE)
  })

  ## ── Tab 3: PD --------------------------------------------------------------
  output$pd_sld <- renderPlot({
    ggplot(sim(), aes(month, SLD)) + geom_line(colour = PAL[1], linewidth = 1) +
      labs(x = "Months", y = "Sum of diameters (mm)") + THEME
  })
  output$pd_cells <- renderPlot({
    d <- sim() %>% transmute(month, Sensitive = TUMTOT * (1 - RFRAC),
                             Resistant = TUMTOT * RFRAC) %>% pivot_longer(-month)
    ggplot(d, aes(month, value, colour = name)) + geom_line(linewidth = 1) +
      scale_y_log10() + scale_colour_manual(values = PAL[c(3, 2)], name = NULL) +
      labs(x = "Months", y = "Cells (log scale)") + THEME
  })
  output$pd_rfrac <- renderPlot({
    ggplot(sim(), aes(month, RFRAC * 100)) +
      geom_line(colour = PAL[2], linewidth = 1) +
      labs(x = "Months", y = "Resistant cells (%)") + THEME
  })
  output$pd_teff <- renderPlot({
    ggplot(sim(), aes(month, TEFFo)) + geom_line(colour = PAL[4], linewidth = 1) +
      labs(x = "Months", y = "CD8 effector level") + THEME
  })
  output$pd_perf <- renderPlot({
    ggplot(sim(), aes(month, PERFo)) + geom_line(colour = PAL[6], linewidth = 1) +
      coord_cartesian(ylim = c(0, 1.05)) +
      labs(x = "Months", y = "Perfusion (1 = untreated)") + THEME
  })

  ## ── Tab 4: clinical --------------------------------------------------------
  rec1 <- reactive({
    d <- sim(); d$ID <- 1
    crc_recist(d, max_months = input$months, jitter_d = 0)
  })
  output$vb_bor <- renderValueBox(valueBox(rec1()$response[1],
    "Best overall response", icon = icon("bullseye"), color = "blue"))
  output$vb_best <- renderValueBox(valueBox(
    sprintf("%+.1f %%", rec1()$best_pct[1]), "Best change in diameters",
    icon = icon("arrow-down"), color = "teal"))
  output$vb_pfs <- renderValueBox(valueBox(
    if (is.na(rec1()$pfs_months[1])) "not reached"
      else sprintf("%.1f mo", rec1()$pfs_months[1]),
    "Time to RECIST progression", icon = icon("clock"), color = "purple"))
  output$vb_nadir <- renderValueBox(valueBox(
    sprintf("%.2f", rec1()$nadir_anc[1]),
    "Neutrophil nadir (10⁹/L)", icon = icon("flask"), color = "orange"))
  output$clin_pct <- renderPlot({
    ggplot(sim(), aes(month, PCT)) +
      geom_hline(yintercept = 20, linetype = "dashed", colour = PAL[2]) +
      geom_hline(yintercept = -30, linetype = "dashed", colour = PAL[3]) +
      geom_line(linewidth = 1, colour = PAL[1]) +
      annotate("text", x = 0.3, y = 23, label = "PD threshold",
               hjust = 0, size = 3.5, colour = PAL[2]) +
      annotate("text", x = 0.3, y = -33, label = "PR threshold",
               hjust = 0, size = 3.5, colour = PAL[3]) +
      labs(x = "Months", y = "Change from baseline (%)") + THEME
  })
  output$trial_tbl <- renderDT({
    datatable(data.frame(
      Trial = c("NO16966", "CRYSTAL (RAS wild type)", "GERCOR", "TRIBE",
                "KEYNOTE-177", "CORRECT"),
      Regimen = c("FOLFOX ± bevacizumab", "FOLFIRI + cetuximab",
                  "FOLFIRI", "FOLFOXIRI + bevacizumab",
                  "Pembrolizumab (MSI-H)", "Regorafenib"),
      ORR = c("49 % / 47 %", "57.3 %", "39 %", "65 %", "43.8 %", "1.0 %"),
      `Median PFS` = c("8.0 / 9.4 mo", "9.9 mo", "8.5 mo", "12.1 mo",
                       "16.5 mo", "1.9 mo"),
      PMID = c(18421054, 21502544, 14657227, 25337750, 33264544, 23177514),
      check.names = FALSE), options = list(dom = "t"), rownames = FALSE)
  })

  ## ── Tab 5: comparison ------------------------------------------------------
  cmp <- eventReactive(input$runcmp, {
    # shiny::req must be qualified: mrgsolve also exports req(), and it is
    # attached after shiny by the sourced model file.
    shiny::req(length(input$cmp) > 0)
    withProgress(message = "Simulating regimens", {
      do.call(rbind, lapply(input$cmp, function(r) {
        incProgress(1 / length(input$cmp))
        d <- run_one(r); d$label <- names(REGIMENS)[match(r, REGIMENS)]; d
      }))
    })
  }, ignoreNULL = FALSE)
  output$cmp_sld <- renderPlot({
    ggplot(cmp(), aes(month, SLD, colour = label)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(x = "Months", y = "Sum of diameters (mm)") + THEME
  })
  output$cmp_cea <- renderPlot({
    ggplot(cmp(), aes(month, CEAo, colour = label)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = PAL, name = NULL) +
      labs(x = "Months", y = "CEA (ng/mL)") + THEME
  })
  output$cmp_tbl <- renderDT({
    d <- cmp() %>% group_by(label) %>%
      summarise(`Best change (%)` = round(min(PCT), 1),
                `SLD at horizon (mm)` = round(SLD[which.max(day)], 1),
                `CEA nadir (ng/mL)` = round(min(CEAo), 2),
                `Resistant fraction at end` = signif(RFRAC[which.max(day)], 3),
                `ANC nadir` = round(min(ANC), 2), .groups = "drop")
    datatable(d, options = list(dom = "t"), rownames = FALSE)
  })

  ## ── Tab 6: biomarkers ------------------------------------------------------
  output$bm_cea <- renderPlot({
    ggplot(sim(), aes(month, CEAo)) + geom_line(colour = PAL[1], linewidth = 1) +
      labs(x = "Months", y = "CEA (ng/mL)") + THEME
  })
  output$bm_ct <- renderPlot({
    ggplot(sim(), aes(month, CTDNAo)) + geom_line(colour = PAL[2], linewidth = 1) +
      scale_y_log10() + labs(x = "Months", y = "ctDNA (log scale)") + THEME
  })
  output$bm_vegf <- renderPlot({
    ggplot(sim(), aes(month, VEGFpM)) + geom_line(colour = PAL[3], linewidth = 1) +
      labs(x = "Months", y = "Free VEGF (pM)") + THEME
  })
  output$bm_tbl <- renderDT({
    d <- sim()
    datatable(data.frame(
      Biomarker = c("Sum of diameters", "CEA", "ctDNA", "Free VEGF"),
      Nadir = signif(c(min(d$SLD), min(d$CEAo), min(d$CTDNAo), min(d$VEGFpM)), 3),
      `Time to nadir (months)` = round(c(d$month[which.min(d$SLD)],
        d$month[which.min(d$CEAo)], d$month[which.min(d$CTDNAo)],
        d$month[which.min(d$VEGFpM)]), 2),
      `Fraction of baseline` = signif(c(min(d$SLD) / d$SLD[1],
        min(d$CEAo) / d$CEAo[1], min(d$CTDNAo) / d$CTDNAo[1],
        min(d$VEGFpM) / d$VEGFpM[1]), 3),
      check.names = FALSE), options = list(dom = "t"), rownames = FALSE)
  })

  ## ── Tab 7: toxicity --------------------------------------------------------
  output$tox_anc <- renderPlot({
    d <- sim()
    ggplot(d, aes(month, ANC)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0.5, ymax = 1.0,
               fill = PAL[5], alpha = 0.15) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = 0, ymax = 0.5,
               fill = PAL[2], alpha = 0.15) +
      geom_line(linewidth = 1, colour = PAL[1]) +
      labs(x = "Months", y = "Neutrophils (10⁹/L)") +
      coord_cartesian(ylim = c(0, max(6, max(d$ANC)))) + THEME
  })
  output$tox_tbl <- renderTable({
    n <- min(sim()$ANC)
    g <- if (n < 0.5) "Grade 4" else if (n < 1) "Grade 3" else
         if (n < 1.5) "Grade 2" else if (n < 2) "Grade 1" else "None"
    data.frame(Measure = c("Nadir (10^9/L)", "Worst grade"),
               Value = c(sprintf("%.2f", n), g))
  })

  ## ── Tab 8: virtual population ---------------------------------------------
  pop <- eventReactive(input$runpop, {
    withProgress(message = "Simulating virtual population", {
      s <- crc_simulate(MOD, regimen = input$regimen, params = pars(),
                        n_cycles = input$ncyc,
                        end = 24 * 30.4375 * input$vmonths, delta = 24,
                        nid = input$npop)
      list(sim = s, rec = crc_recist(s, max_months = input$vmonths))
    })
  }, ignoreNULL = FALSE)
  output$pop_wf <- renderPlot({
    r <- pop()$rec
    r <- r[order(-r$best_pct), ]
    r$i <- seq_len(nrow(r))
    ggplot(r, aes(i, best_pct, fill = response)) +
      geom_col(width = 1) +
      geom_hline(yintercept = c(20, -30), linetype = "dashed") +
      scale_fill_manual(values = c("PR/CR" = PAL[3], "SD" = PAL[5],
                                   "PD" = PAL[2]), name = NULL) +
      labs(x = "Subjects ordered by best response",
           y = "Best change from baseline (%)") + THEME
  })
  output$pop_spag <- renderPlot({
    s <- pop()$sim
    keep <- unique(s$ID)[seq_len(min(60, length(unique(s$ID))))]
    ggplot(filter(s, ID %in% keep), aes(month, PCT, group = ID)) +
      geom_line(alpha = 0.3, colour = PAL[1]) +
      geom_hline(yintercept = c(20, -30), linetype = "dashed") +
      coord_cartesian(ylim = c(-100, 150)) +
      labs(x = "Months", y = "Change from baseline (%)") + THEME
  })
  output$pop_tbl <- renderDT({
    r <- pop()$rec
    datatable(data.frame(
      Endpoint = c("Objective response rate", "Disease control rate",
                   "Progression as best response", "Median PFS (months)",
                   "Grade 3/4 neutropenia", "Grade 4 neutropenia"),
      Value = c(sprintf("%.1f %%", mean(r$response == "PR/CR") * 100),
                sprintf("%.1f %%", mean(r$response != "PD") * 100),
                sprintf("%.1f %%", mean(r$response == "PD") * 100),
                sprintf("%.1f", crc_median_pfs(r, input$vmonths)),
                sprintf("%.1f %%", mean(r$nadir_anc < 1.0) * 100),
                sprintf("%.1f %%", mean(r$nadir_anc < 0.5) * 100))),
      options = list(dom = "t"), rownames = FALSE)
  })
}

shinyApp(ui, server)
