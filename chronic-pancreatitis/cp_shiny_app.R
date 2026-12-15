## ============================================================================
##  Chronic Pancreatitis QSP — Shiny dashboard (v2, 2026-12-15)
##  Sources cp_mrgsolve_model.R, so the app always runs the validated model.
##      shiny::runApp("cp_shiny_app.R")
## ============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
if (!exists("mod")) source("cp_mrgsolve_model.R")

pal <- c("#1b6ca8", "#d1495b", "#2e933c", "#edae49", "#7b4f9d", "#00798c",
         "#8d6a4f", "#555555", "#e07a5f", "#3d405b", "#81b29a")
thm <- theme_minimal(base_size = 13) + theme(legend.position = "bottom")

res_csv <- "cp_validation_results.csv"

ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "Chronic pancreatitis QSP v2"),
  dashboardSidebar(
    sidebarMenu(
      menuItem("Patient profile",   tabName = "patient",  icon = icon("user")),
      menuItem("PK",                tabName = "pk",       icon = icon("pills")),
      menuItem("PD: inflammation & fibrosis", tabName = "pd", icon = icon("fire")),
      menuItem("Clinical endpoints", tabName = "clin",    icon = icon("chart-line")),
      menuItem("Scenario comparison", tabName = "scn",    icon = icon("table")),
      menuItem("Biomarkers",        tabName = "bio",      icon = icon("vial")),
      menuItem("Validation",        tabName = "val",      icon = icon("check"))
    ),
    hr(),
    selectInput("aet", "Aetiology", c("Alcohol + smoking" = "as", "Alcohol only" = "a",
                                     "Genetic / idiopathic" = "g")),
    sliderInput("ydx", "Years of disease before treatment", 1, 25, 10),
    sliderInput("drv", "Susceptibility (injury drive x)", 0.5, 2, 1, 0.05),
    sliderInput("aox0", "Baseline antioxidant capacity", 0.4, 1.2, 1, 0.05),
    sliderInput("tend", "Treatment horizon (months)", 3, 60, 24)
  ),
  dashboardBody(
    tabItems(
      tabItem("patient",
        fluidRow(
          box(width = 4, title = "Behaviour from treatment start",
              checkboxInput("qalc", "Stops drinking", FALSE),
              checkboxInput("qsmk", "Stops smoking", FALSE)),
          box(width = 4, title = "Medical therapy",
              numericInput("pert", "PERT lipase units per meal", 0, 0, 120000, 5000),
              checkboxInput("ppi", "with PPI", TRUE),
              selectInput("pgb", "Pregabalin", c("none" = 0, "75 mg bid" = 75,
                                                 "150 mg bid" = 150, "300 mg bid" = 300)),
              selectInput("tra", "Tramadol", c("none" = 0, "50 mg tid" = 50, "100 mg tid" = 100)),
              checkboxInput("aox", "Antioxidant supplement", FALSE),
              numericInput("ins", "Basal insulin (U/kg/d)", 0, 0, 1, 0.05)),
          box(width = 4, title = "Procedures (time 0)",
              radioButtons("proc", NULL, c("none", "Endoscopy: ESWL + stent 1 y" = "endo",
                                           "Surgical drainage (LPJ)" = "surg",
                                           "Distal pancreatectomy (50 %)" = "dp")),
              sliderInput("eaf", "Hypothetical antifibrotic (PSC inhibition)", 0, 0.9, 0, 0.1))
        ),
        fluidRow(box(width = 12, title = "Untreated natural history from a healthy pancreas (25 y)",
                     plotOutput("nh", height = 330), textOutput("nhtxt")))
      ),
      tabItem("pk",
        fluidRow(box(width = 12, title = "Tramadol, O-desmethyltramadol and pregabalin (first 5 days)",
                     plotOutput("pk", height = 380), tableOutput("pktab")))),
      tabItem("pd",
        fluidRow(box(width = 12, title = "Injury, cytokines, stellate cells, collagen, parenchyma",
                     plotOutput("pd", height = 520)))),
      tabItem("clin",
        fluidRow(valueBoxOutput("vb_nrs", 3), valueBoxOutput("vb_cfa", 3),
                 valueBoxOutput("vb_a1c", 3), valueBoxOutput("vb_wt", 3)),
        fluidRow(box(width = 12, title = "Pain (NRS), fat absorption, HbA1c, weight: treatment vs untreated",
                     plotOutput("clin", height = 520)))),
      tabItem("scn",
        fluidRow(box(width = 12, title = "Eleven scenarios from the selected presenting patient",
                     actionButton("runscn", "Run scenarios"), br(), br(),
                     tableOutput("scntab"), plotOutput("scnplot", height = 420)))),
      tabItem("bio",
        fluidRow(box(width = 12, title = "Faecal elastase-1 (PERT-blind), serum lipase, TNF-a, IL-6, vitamin D, duct pressure",
                     plotOutput("bio", height = 520)))),
      tabItem("val",
        fluidRow(box(width = 12, title = "Validation checks (cp_validation_results.csv)",
                     tableOutput("valtab"))))
    )
  )
)

server <- function(input, output, session) {

  base_par <- reactive({
    a <- switch(input$aet, as = list(ALC = 1, SMK = 1, GEN = 0),
                a = list(ALC = 1, SMK = 0, GEN = 0), g = list(ALC = 0, SMK = 0, GEN = 1))
    c(a, list(DRV = input$drv, AOX0 = input$aox0))
  })
  m0 <- reactive(do.call(setp, c(list(mod), base_par())))

  nh <- reactive({
    as.data.frame(mrgsim(m0(), end = 25 * 365, delta = 30, obsonly = TRUE)) %>%
      mutate(year = time / 365)
  })
  st <- reactive(presenting_state(m0(), years = input$ydx))
  days <- reactive(round(input$tend * 30.4))

  tx_events <- reactive({
    d <- days(); e <- list()
    if (as.numeric(input$pgb) > 0) e[[length(e) + 1]] <- dose_pregabalin(as.numeric(input$pgb), 2, days = d)
    if (as.numeric(input$tra) > 0) e[[length(e) + 1]] <- dose_tramadol(as.numeric(input$tra), 3, days = d)
    if (input$proc == "endo") e[[length(e) + 1]] <- endo_protocol()
    if (input$proc == "surg") e[[length(e) + 1]] <- surgery(0)
    if (input$proc == "dp")   e[[length(e) + 1]] <- resection(0, 0.5)
    if (!length(e)) ev_none() else Reduce(c, e)
  })
  tx_par <- reactive(list(TQALC = if (input$qalc) 0 else 1e9, TQSMK = if (input$qsmk) 0 else 1e9,
                          PERTU = input$pert, PPI = as.numeric(input$ppi),
                          AOXON = as.numeric(input$aox), INS = input$ins, EAF = input$eaf))

  sim_tx1 <- reactive({
    m <- do.call(setp, c(list(m0()), tx_par()))
    tx <- as.data.frame(run_scn(m, tx_events(), end = days(), delta = 1, init_state = st()))
    un <- as.data.frame(run_scn(m0(), ev_none(), end = days(), delta = 1, init_state = st()))
    bind_rows(mutate(tx, arm = "treatment"), mutate(un, arm = "untreated")) %>%
      mutate(month = time / 30.4)
  })

  output$nh <- renderPlot({
    d <- nh() %>% transmute(year, `Pain NRS` = NRS, `CFA %` = CFA, `FE-1 /10` = FE1 / 10,
                            `Fibrosis %` = FIBP, `Beta-cell %` = 100 * BETA, `HbA1c x10` = 10 * HBA1C) %>%
      pivot_longer(-year)
    ggplot(d, aes(year, value, colour = name)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = input$ydx, linetype = 2) + scale_colour_manual(values = pal) +
      labs(x = "Years from disease onset", y = NULL, colour = NULL) + thm
  })
  output$nhtxt <- renderText({
    d <- nh(); f <- function(x) { i <- which(x)[1]; if (is.na(i)) "> 25" else sprintf("%.1f", d$year[i]) }
    sprintf("Steatorrhoea (CFA < 93 %%) at %s y; FE-1 < 200 ug/g at %s y; diabetes at %s y; calcification index > 0.3 at %s y.",
            f(d$CFA < 93), f(d$FE1 < 200), f(d$DM > 0.5), f(d$CALC > 0.3))
  })

  output$pk <- renderPlot({
    m <- m0()
    e <- c(dose_tramadol(max(50, as.numeric(input$tra)), 3, days = 5),
           dose_pregabalin(max(75, as.numeric(input$pgb)), 2, days = 5))
    o <- as.data.frame(mrgsim(m, e, end = 5, delta = 0.02)) %>%
      transmute(day = time, `Tramadol (ng/mL)` = CTng, `M1 (ng/mL)` = CMng,
                `Pregabalin (mg/L x100)` = 100 * CPt) %>% pivot_longer(-day)
    ggplot(o, aes(day, value, colour = name)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = pal) + labs(x = "Day", y = NULL, colour = NULL) + thm
  })
  output$pktab <- renderTable({
    m <- m0()
    o <- as.data.frame(mrgsim(m, dose_tramadol(100, 1, days = 1), end = 2, delta = 0.005))
    p <- as.data.frame(mrgsim(m, dose_pregabalin(150, 2, days = 10), end = 10, delta = 0.005))
    p <- p[p$time >= 9, ]
    data.frame(Quantity = c("Tramadol 100 mg single: Cmax (ng/mL)", "M1 Cmax (ng/mL)",
                            "Pregabalin 150 mg bid, steady state: Cmax / Cmin (mg/L)"),
               Model = c(sprintf("%.0f", max(o$CTng)), sprintf("%.0f", max(o$CMng)),
                         sprintf("%.1f / %.1f", max(p$CPt), min(p$CPt))),
               Reference = c("~300 (Grond 2004)", "~55 (Grond 2004)", "~ 5 / 2 (Bockbrader 2010)"))
  })

  output$pd <- renderPlot({
    d <- sim_tx1() %>% transmute(month, arm, `Injury` = INJ, `Cytokines (fold)` = CYT,
                                 `TGF-b (fold)` = TGFB, `Activated PSC %` = PSCP,
                                 `Collagen %` = FIBP, `Acinar %` = 100 * ACI,
                                 `Calcification` = CALC, `Duct obstruction` = OBS,
                                 `Neuropathy` = NEU, `Central sensitisation` = CS) %>%
      pivot_longer(-c(month, arm))
    ggplot(d, aes(month, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 5) + scale_colour_manual(values = pal[c(1, 8)]) +
      labs(x = "Months", y = NULL, colour = NULL) + thm
  })

  last_tx <- reactive({ d <- sim_tx1(); d[d$arm == "treatment", ][sum(d$arm == "treatment"), ] })
  output$vb_nrs <- renderValueBox(valueBox(sprintf("%.1f", last_tx()$NRS), "Pain NRS (end)", color = "red"))
  output$vb_cfa <- renderValueBox(valueBox(sprintf("%.0f %%", last_tx()$CFA), "Fat absorption", color = "yellow"))
  output$vb_a1c <- renderValueBox(valueBox(sprintf("%.1f %%", last_tx()$HBA1C), "HbA1c", color = "purple"))
  output$vb_wt  <- renderValueBox(valueBox(sprintf("%.1f kg", last_tx()$WT), "Body weight", color = "green"))

  output$clin <- renderPlot({
    d <- sim_tx1() %>% transmute(month, arm, `Pain NRS (0-10)` = NRS, `CFA (%)` = CFA,
                                 `Stool fat (g/d)` = STFAT, `Fasting glucose (mmol/L)` = GLU,
                                 `HbA1c (%)` = HBA1C, `Weight (kg)` = WT) %>%
      pivot_longer(-c(month, arm))
    ggplot(d, aes(month, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + scale_colour_manual(values = pal[c(1, 8)]) +
      labs(x = "Months", y = NULL, colour = NULL) + thm
  })

  scn <- eventReactive(input$runscn, {
    s <- st(); sl <- scenario_list(); d <- days()
    bind_rows(lapply(names(sl), function(nm) {
      x <- sl[[nm]]
      m <- do.call(setp, c(list(m0()), x$p))
      as.data.frame(run_scn(m, make_events(x$e, d), end = d, delta = 7, init_state = s)) %>%
        mutate(scenario = nm)
    }))
  })
  output$scntab <- renderTable(summarise_scenarios(scn()))
  output$scnplot <- renderPlot({
    d <- scn() %>% transmute(month = time / 30.4, scenario, `Pain NRS` = NRS, `CFA %` = CFA,
                             `HbA1c %` = HBA1C, `Acinar %` = 100 * ACI) %>%
      pivot_longer(-c(month, scenario))
    ggplot(d, aes(month, value, colour = scenario)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + scale_colour_manual(values = pal) +
      labs(x = "Months", y = NULL, colour = NULL) + thm +
      guides(colour = guide_legend(ncol = 3))
  })

  output$bio <- renderPlot({
    d <- sim_tx1() %>% transmute(month, arm, `FE-1 (ug/g)` = FE1, `Serum lipase (U/L)` = LIPS,
                                 `TNF-a (pg/mL)` = TNF, `IL-6 (pg/mL)` = IL6,
                                 `25-OH vitamin D (ng/mL)` = VITD, `Duct pressure index` = DPt) %>%
      pivot_longer(-c(month, arm))
    ggplot(d, aes(month, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + scale_colour_manual(values = pal[c(1, 8)]) +
      labs(x = "Months", y = NULL, colour = NULL) + thm
  })

  output$valtab <- renderTable({
    if (file.exists(res_csv)) read.csv(res_csv, stringsAsFactors = FALSE)
    else data.frame(note = "Run Rscript cp_validate.R to create cp_validation_results.csv")
  })
}

shinyApp(ui, server)
