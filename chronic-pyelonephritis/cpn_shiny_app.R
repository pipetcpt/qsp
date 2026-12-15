## ============================================================================
##  Chronic pyelonephritis QSP — Shiny dashboard (v2, 2026-12-15)
##  Sources cpn_mrgsolve_model.R, so the app always runs the validated model
##  (v1 embedded a second, divergent copy of the equations).
##      LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cpn_shiny_app.R")'
## ============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})
if (!exists("mod")) source("cpn_mrgsolve_model.R")

pal <- c("#1b6ca8", "#d1495b", "#2e933c", "#edae49", "#7b4f9d", "#00798c",
         "#8d6a4f", "#555555", "#e07a5f", "#3d405b", "#81b29a", "#b5179e")
thm <- theme_minimal(base_size = 13) + theme(legend.position = "bottom")

ui <- dashboardPage(
  skin = "blue",
  dashboardHeader(title = "Chronic pyelonephritis QSP v2"),
  dashboardSidebar(
    sidebarMenu(
      menuItem("Patient profile",  tabName = "patient", icon = icon("user")),
      menuItem("Antibiotic PK",    tabName = "pk",      icon = icon("pills")),
      menuItem("Infection & host", tabName = "pd",      icon = icon("bacterium")),
      menuItem("Kidney endpoints", tabName = "clin",    icon = icon("chart-line")),
      menuItem("Scenario comparison", tabName = "scn",  icon = icon("table")),
      menuItem("Biomarkers",       tabName = "bio",     icon = icon("vial")),
      menuItem("Recurrence & resistance", tabName = "rec", icon = icon("repeat")),
      menuItem("Validation",       tabName = "val",     icon = icon("check"))
    ),
    hr(),
    sliderInput("vurg", "VUR grade", 0, 5, 0, 1),
    sliderInput("delay", "Days from symptom onset to first dose", 0, 7, 2, 0.5),
    selectInput("abx", "Index therapy",
                c("None" = "none", "Ciprofloxacin 500 mg bid x 7 d" = "cip7",
                  "Ciprofloxacin 500 mg bid x 14 d" = "cip14",
                  "TMP-SMX 160/800 bid x 14 d" = "tmp14"), selected = "cip7"),
    selectInput("ppx", "Prophylaxis from day 14",
                c("None" = "none", "Nitrofurantoin 100 mg nightly" = "nitro",
                  "TMP-SMX 40 mg TMP nightly" = "tmp")),
    sliderInput("ppxm", "Prophylaxis duration (months)", 0, 24, 12, 1),
    checkboxInput("resist", "Resistant strain (MIC x 64)", FALSE),
    checkboxInput("obstr", "Obstruction / stone", FALSE),
    checkboxInput("diab", "Diabetes mellitus", FALSE),
    checkboxInput("acei", "ACE inhibitor", FALSE),
    sliderInput("scar0", "Scar already present (% of cortex)", 0, 70, 0, 5),
    sliderInput("tend", "Follow-up (months)", 1, 120, 24, 1),
    actionButton("runscn", "Run the 12 scenarios", icon = icon("play"))
  ),
  dashboardBody(tabItems(
    tabItem("patient",
      fluidRow(
        box(width = 7, title = "Natural history of this patient", status = "primary",
            solidHeader = TRUE, plotOutput("nh", height = "380px")),
        box(width = 5, title = "Presenting state and outcome", status = "primary",
            solidHeader = TRUE, tableOutput("nhtab"))),
      fluidRow(
        valueBoxOutput("vb_gfr", 3), valueBoxOutput("vb_scar", 3),
        valueBoxOutput("vb_crp", 3), valueBoxOutput("vb_rec", 3))),
    tabItem("pk",
      fluidRow(box(width = 12, title = "Plasma and urinary concentrations (first 14 days)",
                   status = "primary", solidHeader = TRUE,
                   plotOutput("pk", height = "420px"))),
      fluidRow(box(width = 12, title = "Exposure summary", tableOutput("pktab")))),
    tabItem("pd",
      fluidRow(box(width = 12, title = "Bacterial burden, reservoir and host response",
                   status = "primary", solidHeader = TRUE,
                   plotOutput("pd", height = "440px"))),
      fluidRow(box(width = 12, title = "Eradication", tableOutput("pdtab")))),
    tabItem("clin",
      fluidRow(box(width = 12, title = "GFR, scar, proteinuria and blood pressure",
                   status = "primary", solidHeader = TRUE,
                   plotOutput("clin", height = "460px"))),
      fluidRow(box(width = 12, title = "Long-term progression (established scar)",
                   plotOutput("prog", height = "320px")))),
    tabItem("scn",
      fluidRow(box(width = 12, title = "Twelve treatment scenarios, 2 years",
                   status = "primary", solidHeader = TRUE,
                   tableOutput("scntab"))),
      fluidRow(box(width = 12, plotOutput("scnplot", height = "420px")))),
    tabItem("bio",
      fluidRow(box(width = 12, title = "Inflammatory and fibrotic biomarkers",
                   status = "primary", solidHeader = TRUE,
                   plotOutput("bio", height = "440px")))),
    tabItem("rec",
      fluidRow(box(width = 12, title = "Recurrence-free probability and selected resistance",
                   status = "primary", solidHeader = TRUE,
                   plotOutput("rec", height = "420px"))),
      fluidRow(box(width = 12, title = "Trial replication (cpn_vp.R)",
                   tableOutput("vptab")))),
    tabItem("val",
      fluidRow(box(width = 12, title = "Validation checks (cpn_validate.R)",
                   status = "primary", solidHeader = TRUE,
                   tableOutput("valtab"))))
  ))
)

server <- function(input, output, session) {

  pars <- reactive({
    list(VURG = input$vurg,
         OBSTR = as.numeric(isTRUE(input$obstr)),
         DIAB  = as.numeric(isTRUE(input$diab)),
         ACEI  = as.numeric(isTRUE(input$acei)),
         RES0  = if (isTRUE(input$resist)) 0.9 else 0.02,
         AGEDEC = 0.9)
  })

  m <- reactive(do.call(setp, c(list(mod), pars())))

  evs <- reactive({
    e <- switch(input$abx,
      none  = ev_none(),
      cip7  = dose_cipro(500, 2, 0, 7),
      cip14 = dose_cipro(500, 2, 0, 14),
      tmp14 = dose_tmp(160, 2, 0, 14))
    d <- max(1, round(input$ppxm * 30))
    if (input$ppx == "nitro" && input$ppxm > 0) e <- c(e, ppx_nitro(100, 14, d))
    if (input$ppx == "tmp"   && input$ppxm > 0) e <- c(e, ppx_tmp(40, 14, d))
    e
  })

  st <- reactive({
    s <- presenting_state(m(), lead = input$delay, logcfu = 5.5)
    if (input$scar0 > 0) {
      s[["SCAR"]] <- s[["SCAR"]] + input$scar0 / 100
      s[["FM"]]   <- s[["FM"]] - input$scar0 / 100
    }
    s
  })

  sim <- reactive({
    end <- max(30, round(input$tend * 30.4))
    as.data.frame(run_scn(m(), evs(), end = end,
                          delta = max(0.25, end / 1500), init_state = st()))
  })

  long <- function(d, vars, labs) {
    d %>% select(time, all_of(vars)) %>%
      pivot_longer(-time) %>%
      mutate(name = factor(name, levels = vars, labels = labs))
  }

  output$nh <- renderPlot({
    ggplot(long(sim(), c("BK", "CRP", "GFR", "DMSA"),
                c("kidney burden (log10 CFU/g)", "CRP (mg/L)",
                  "GFR (mL/min/1.73m2)", "cortical scar (%)")),
           aes(time / 30.4, value)) +
      geom_line(colour = pal[1], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "months", y = NULL) + thm
  })

  output$nhtab <- renderTable({
    d <- sim(); s <- st()
    data.frame(
      quantity = c("burden at presentation (log10 CFU/g)", "peak CRP (mg/L)",
                   "days febrile", "kidney eradicated on day",
                   "cortical scar at end (%)", "GFR at end (mL/min/1.73m2)",
                   "proteinuria at end (g/d)", "MAP at end (mmHg)"),
      value = c(sprintf("%.2f", s[["BK"]]), sprintf("%.0f", max(d$CRP)),
                sprintf("%.1f", sum(d$FEVER) * (d$time[2] - d$time[1])),
                ifelse(any(d$ERAD > 0.5), sprintf("%.1f", min(d$time[d$ERAD > 0.5])), "not eradicated"),
                sprintf("%.1f", 100 * d$SCAR[nrow(d)]), sprintf("%.0f", d$GFR[nrow(d)]),
                sprintf("%.2f", d$UPR[nrow(d)]), sprintf("%.0f", d$MAP[nrow(d)])))
  })

  output$vb_gfr <- renderValueBox({
    d <- sim(); valueBox(sprintf("%.0f", d$GFR[nrow(d)]), "GFR (mL/min/1.73m2)",
                         icon = icon("heart-pulse"), color = "blue") })
  output$vb_scar <- renderValueBox({
    d <- sim(); valueBox(sprintf("%.1f %%", 100 * d$SCAR[nrow(d)]), "cortical scar",
                         icon = icon("circle-notch"), color = "red") })
  output$vb_crp <- renderValueBox({
    valueBox(sprintf("%.0f", max(sim()$CRP)), "peak CRP (mg/L)",
             icon = icon("fire"), color = "orange") })
  output$vb_rec <- renderValueBox({
    valueBox(sprintf("%.0f %%", 100 * (1 - min(sim()$SURV))), "recurrence risk",
             icon = icon("repeat"), color = "purple") })

  output$pk <- renderPlot({
    d <- sim() %>% filter(time <= 14)
    ggplot(long(d, c("PLASC", "PLAST", "URINC", "URINT", "URINN"),
                c("ciprofloxacin plasma", "trimethoprim plasma",
                  "ciprofloxacin urine", "trimethoprim urine",
                  "nitrofurantoin urine")),
           aes(time, value, colour = name)) +
      geom_line(linewidth = 0.8) + scale_colour_manual(values = pal) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "days", y = "mg/L", colour = NULL) + thm +
      theme(legend.position = "none")
  })

  output$pktab <- renderTable({
    d <- sim() %>% filter(time <= 14)
    data.frame(
      compartment = c("ciprofloxacin plasma", "ciprofloxacin kidney tissue (free)",
                      "ciprofloxacin urine", "trimethoprim plasma",
                      "trimethoprim urine", "nitrofurantoin urine"),
      Cmax_mg_L = round(c(max(d$PLASC), max(d$TISSC), max(d$URINC),
                          max(d$PLAST), max(d$URINT), max(d$URINN)), 2))
  })

  output$pd <- renderPlot({
    ggplot(long(sim(), c("BB", "BK", "BIO", "NEU", "MAC", "IMM"),
                c("bladder (log10 CFU/mL)", "kidney (log10 CFU/g)",
                  "intracellular reservoir", "neutrophils", "macrophages",
                  "adaptive immunity")),
           aes(time, value)) + geom_line(colour = pal[2], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      coord_cartesian(xlim = c(0, min(120, max(sim()$time)))) +
      labs(x = "days", y = NULL) + thm
  })

  output$pdtab <- renderTable({
    d <- sim()
    data.frame(quantity = c("kidney sterile on day", "bladder sterile on day",
                            "peak reservoir fraction", "peak pyuria (WBC/HPF)"),
               value = c(ifelse(any(d$BK <= 0), sprintf("%.1f", min(d$time[d$BK <= 0])), "never"),
                         ifelse(any(d$BB <= 0), sprintf("%.1f", min(d$time[d$BB <= 0])), "never"),
                         sprintf("%.2f", max(d$BIO)), sprintf("%.0f", max(d$PYU))))
  })

  output$clin <- renderPlot({
    ggplot(long(sim(), c("GFR", "DMSA", "UPR", "MAP"),
                c("GFR (mL/min/1.73m2)", "cortical scar (%)",
                  "proteinuria (g/d)", "MAP (mmHg)")),
           aes(time / 30.4, value)) +
      geom_line(colour = pal[3], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "months", y = NULL) + thm
  })

  output$prog <- renderPlot({
    s0 <- max(0.1, input$scar0 / 100)
    p <- run_progression(scar = s0, years = 20, delta = 60)
    ggplot(p, aes(time / 365, GFR, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 15, linetype = 2, colour = "grey40") +
      scale_colour_manual(values = pal[c(2, 1)]) +
      labs(x = "years", y = "GFR (mL/min/1.73m2)", colour = NULL,
           caption = "dashed line: ESKD threshold") + thm
  })

  scn <- eventReactive(input$runscn, { run_all(lead = input$delay, end = 730, delta = 1) })

  output$scntab <- renderTable({ as.data.frame(summarise_scenarios(scn())) })

  output$scnplot <- renderPlot({
    ggplot(scn(), aes(time / 30.4, 100 * SCAR, colour = scenario)) +
      geom_line(linewidth = 0.8) + scale_colour_manual(values = rep(pal, 2)) +
      labs(x = "months", y = "cortical scar (%)", colour = NULL) + thm +
      theme(legend.text = element_text(size = 8))
  })

  output$bio <- renderPlot({
    ggplot(long(sim(), c("IL6", "CRP", "TGFB", "MYO", "COL", "TEMP"),
                c("IL-6 (pg/mL)", "CRP (mg/L)", "TGF-beta1", "myofibroblasts",
                  "collagen", "temperature (C)")),
           aes(time, value)) + geom_line(colour = pal[5], linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      coord_cartesian(xlim = c(0, min(90, max(sim()$time)))) +
      labs(x = "days", y = NULL) + thm
  })

  output$rec <- renderPlot({
    ggplot(long(sim(), c("RECUR", "RES"),
                c("cumulative recurrence risk (%)",
                  "resistant fraction of the colonising population")),
           aes(time / 30.4, value)) +
      geom_line(colour = pal[6], linewidth = 1) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "months", y = NULL) + thm
  })

  output$vptab <- renderTable({
    if (!file.exists("cpn_vp_results.csv")) return(data.frame(note = "run Rscript cpn_vp.R"))
    v <- read.csv("cpn_vp_results.csv")
    v$fitted <- ifelse(v$fitted, "fitted", "held out")
    v[, c("trial", "endpoint", "obs", "pred", "ratio", "fitted")]
  })

  output$valtab <- renderTable({
    if (!file.exists("cpn_validation_results.csv"))
      return(data.frame(note = "run Rscript cpn_validate.R"))
    v <- read.csv("cpn_validation_results.csv")
    v$pass <- ifelse(v$pass, "PASS", "FAIL")
    v[, c("id", "area", "check", "target", "value", "pass")]
  })
}

shinyApp(ui, server)
