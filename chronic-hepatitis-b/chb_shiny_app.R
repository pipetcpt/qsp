## Chronic Hepatitis B QSP — Shiny dashboard (v2)
## Sources chb_mrgsolve_model.R (single source of truth for the ODEs).
## Run: shiny::runApp("chb_shiny_app.R")  or  Rscript -e 'shiny::runApp("chronic-hepatitis-b/chb_shiny_app.R")'
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})
app_dir <- if (file.exists("chb_mrgsolve_model.R")) "." else "chronic-hepatitis-b"
source(file.path(app_dir, "chb_mrgsolve_model.R"))

SCEN <- chb_scenarios()
anchors_file <- file.path(app_dir, "chb_validation_anchors.csv")
last_rec <- function(o) o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]

ui <- navbarPage(
  "CHB QSP v2",
  tabPanel("1 · Patient profile",
    sidebarLayout(
      sidebarPanel(
        selectInput("epos", "HBeAg status", c("HBeAg-positive" = 1, "HBeAg-negative" = 0)),
        sliderInput("lv0", "Baseline HBV DNA (log10 IU/mL)", 3, 10, 8.9, 0.1),
        sliderInput("ls0", "Baseline HBsAg (log10 IU/mL)", 1.5, 5.5, 4.2, 0.1),
        sliderInput("kap", "Immune killing rate KAP (/d, x1e-4)", 0.5, 60, 5.7, 0.1),
        sliderInput("lsmax", "NUC log-suppression capacity LSMAX", 2, 10, 8.0, 0.1),
        sliderInput("f0", "Baseline fibrosis (Metavir)", 0, 4, 1.8, 0.1),
        selectInput("scen", "Scenario", names(SCEN), selected = "Entecavir 0.5 mg QD"),
        sliderInput("years", "Simulation length (years)", 1, 10, 3, 1)
      ),
      mainPanel(
        h4("Virtual patient (deterministic, single individual)"),
        tableOutput("profile"),
        p("Untreated, every disease state starts at an exact steady state; fibrosis and the HCC hazard evolve as natural history."),
        plotOutput("p_overview", height = 380)
      )
    )),
  tabPanel("2 · Pharmacokinetics",
    plotOutput("p_pk", height = 520),
    tableOutput("pk_tab")),
  tabPanel("3 · Virology (HBV DNA, cccDNA, RNA)",
    plotOutput("p_viro", height = 520)),
  tabPanel("4 · Clinical endpoints",
    plotOutput("p_clin", height = 520),
    tableOutput("clin_tab")),
  tabPanel("5 · Scenario comparison (population)",
    sidebarLayout(
      sidebarPanel(
        selectInput("cohort", "Virtual cohort", c("HBeAg+ (ETV trial)" = "eplus", "HBeAg- (ETV trial)" = "eminus",
                                                  "HBeAg+ (TDF trial)" = "tdfplus", "HBeAg- (TDF trial)" = "tdfminus")),
        numericInput("npop", "Virtual patients", 120, 30, 400, 10),
        checkboxGroupInput("scens", "Scenarios", names(SCEN),
                           selected = c("Untreated", "Entecavir 0.5 mg QD", "Peg-IFN-a2a 180 ug QW x48", "ETV + bepirovirsen 24 wk")),
        actionButton("go", "Run population")
      ),
      mainPanel(plotOutput("p_pop", height = 420), tableOutput("pop_tab"))
    )),
  tabPanel("6 · Biomarkers (HBsAg, HBeAg, ALT, immune)",
    plotOutput("p_bio", height = 560)),
  tabPanel("7 · Fibrosis & HCC",
    plotOutput("p_fib", height = 460)),
  tabPanel("8 · Validation anchors",
    p("Model vs trial anchors from chb_validate.R (C = calibration target, T = held-out test)."),
    tableOutput("anch"))
)

server <- function(input, output, session) {
  pat <- reactive({
    co <- if (input$epos == "1") CHB_COHORTS$eplus else CHB_COHORTS$eminus
    data.frame(ID = 1, EPOS = as.numeric(input$epos), LV0 = input$lv0, LS0 = input$ls0,
               LE0 = if (input$epos == "1") 2.5 else 0, I0 = co$I0,
               FC = if (input$epos == "1") param(chb_mod)$FC else 0.10,
               F0 = input$f0, KAP = input$kap * 1e-4, LSMAX = input$lsmax,
               ALTB = CHB_POP$ALTBMED, KFRI = 1)
  })
  sim1 <- reactive({
    sc <- SCEN[[input$scen]]
    args <- sc; args$arm <- NULL
    reg <- do.call(chb_regimen, c(list(arm = sc$arm), args))
    last_rec(chb_run(pat(), reg, end = 365 * input$years, delta = 1))
  })
  output$profile <- renderTable({
    o <- sim1(); b <- o[1, ]
    data.frame(Quantity = c("HBV DNA (log10 IU/mL)", "HBsAg (log10 IU/mL)", "ALT (U/L)", "Infected hepatocytes (%)",
                            "cccDNA copies/infected cell", "Exhaustion X", "Fibrosis (Metavir)"),
               Baseline = round(c(b$LOGV, b$LOGS, b$ALT, 100 * b$INFFR, b$CC, b$X, b$FIB), 2))
  })
  output$p_overview <- renderPlot({
    o <- sim1()
    d <- o %>% transmute(year = time / 365, `HBV DNA (log10 IU/mL)` = LOGV, `HBsAg (log10 IU/mL)` = LOGS,
                         `ALT (U/L)` = ALT, `Fibrosis (Metavir)` = FIB) %>%
      pivot_longer(-year)
    ggplot(d, aes(year, value)) + geom_line(colour = "#1E88E5", linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + theme_bw() + labs(x = "Years", y = NULL)
  })
  output$p_pk <- renderPlot({
    o <- sim1() %>% filter(time <= 56)
    d <- o %>% transmute(day = time, `ETV (ng/mL)` = C_ETV, `TFV (ng/mL)` = C_TFV, `Peg-IFN (ng/mL)` = C_IFN,
                         `ASO liver (mg)` = ASOL, `NUC log-suppression` = LSUP) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = "#3949AB") + facet_wrap(~name, scales = "free_y") +
      theme_bw() + labs(x = "Day", y = NULL, title = "First 8 weeks (daily output; see table for steady-state values)")
  })
  output$pk_tab <- renderTable({
    data.frame(Drug = c("Entecavir 0.5 mg QD", "TDF 300 mg QD", "Peg-IFN-a2a 180 ug QW"),
               `Model` = c("SS Cmax 4.2, Cmin 0.30 ng/mL, AUC 14.7 ng.h/mL", "Cmax 300, Cmin 64 ng/mL, AUC 2286 ng.h/mL",
                           "Cmax(1st) 14.1 ng/mL at 3.5 d; SS 24.7/16.2"),
               `Reference` = c("Label/Yan 2006: Cmax 4.2, AUC 14.8, Cmin ~0.3", "Label: Cmax 0.30 ug/mL, AUC 2.29 ug.h/mL",
                               "Label: Cmax 14; SS peak 25, trough 16"), check.names = FALSE)
  })
  output$p_viro <- renderPlot({
    o <- sim1()
    d <- o %>% transmute(year = time / 365, `HBV DNA (log10 IU/mL)` = LOGV,
                         `Total cccDNA (log10 vs baseline)` = LOGCCC, `HBV RNA (log10 vs baseline)` = LOGRNA,
                         `Infected fraction` = INFFR) %>% pivot_longer(-year)
    ggplot(d, aes(year, value)) + geom_line(colour = "#8E24AA", linewidth = 1) +
      geom_hline(data = data.frame(name = "HBV DNA (log10 IU/mL)", y = log10(LLOQ_300c)), aes(yintercept = y), linetype = 2) +
      facet_wrap(~name, scales = "free_y") + theme_bw() + labs(x = "Years", y = NULL)
  })
  output$p_clin <- renderPlot({
    o <- sim1()
    d <- o %>% transmute(year = time / 365, `ALT (U/L)` = ALT, `HBeAg log10 change` = DLOGE,
                         `Cumulative HCC risk (%)` = 100 * CUMHCC, `Fibrosis (Metavir)` = FIB) %>% pivot_longer(-year)
    ggplot(d, aes(year, value)) + geom_line(colour = "#E53935", linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + theme_bw() + labs(x = "Years", y = NULL)
  })
  output$clin_tab <- renderTable({
    o <- sim1(); ts <- intersect(c(168, 336, 365, 730, 1095, 1825), o$time)
    o %>% filter(time %in% ts) %>% transmute(Week = round(time / 7), `HBV DNA <300 copies` = V < LLOQ_300c,
      `HBeAg loss` = if (input$epos == "1") DLOGE < -CHB_POP$THE else NA, `HBsAg <0.05` = S < 0.05,
      `ALT <40` = ALT < 40, `Cum HCC %` = round(100 * CUMHCC, 2))
  })
  popres <- eventReactive(input$go, {
    pop <- chb_pop(input$npop, input$cohort, seed = 7)
    bind_rows(lapply(input$scens, function(s) {
      sc <- SCEN[[s]]; args <- sc; args$arm <- NULL
      reg <- do.call(chb_regimen, c(list(arm = sc$arm), args))
      last_rec(chb_run(pop, reg, end = 504, delta = 28)) %>% mutate(Scenario = s)
    }))
  }, ignoreNULL = FALSE)
  output$p_pop <- renderPlot({
    d <- popres() %>% group_by(Scenario, time) %>%
      summarise(`HBV DNA <300 copies (%)` = 100 * mean(V < LLOQ_300c), `Mean HBsAg (log10)` = mean(LOGS),
                `HBeAg loss (%)` = if (all(EPOS == 1)) 100 * mean(DLOGE < -CHB_POP$THE) else NA_real_,
                `ALT normal (%)` = 100 * mean(ALT < 40), .groups = "drop") %>%
      pivot_longer(-c(Scenario, time))
    ggplot(d, aes(time / 7, value, colour = Scenario)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + theme_bw() + labs(x = "Week", y = NULL)
  })
  output$pop_tab <- renderTable({
    popres() %>% group_by(Scenario) %>% group_modify(~ chb_endpoints(.x, 336)) %>% ungroup() %>%
      transmute(Scenario, `<300 copies wk48 %` = round(100 * und300), `HBeAg loss wk48 %` = round(100 * eloss),
                `HBsAg loss wk48 %` = round(100 * sloss, 1), `ALT normal %` = round(100 * altnorm))
  })
  output$p_bio <- renderPlot({
    o <- sim1()
    d <- o %>% transmute(year = time / 365, `HBsAg (log10 IU/mL)` = LOGS, `HBeAg (log10 PEIU/mL)` = ifelse(EPOS == 1, LOGE, NA),
                         `Integrant-bearing cells (rel.)` = Z, `CD8 exhaustion X` = X,
                         `Effective killing (/d)` = KILL, `Activated HSC` = HSC) %>% pivot_longer(-year)
    ggplot(d, aes(year, value)) + geom_line(colour = "#00897B", linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + theme_bw() + labs(x = "Years", y = NULL)
  })
  output$p_fib <- renderPlot({
    pts <- lapply(c("Untreated", "Entecavir 0.5 mg QD"), function(s) {
      sc <- SCEN[[s]]; p <- pat(); p$F0 <- input$f0
      last_rec(chb_run(p, chb_regimen(sc$arm), end = 3650, delta = 30)) %>% mutate(Scenario = s)
    })
    d <- bind_rows(pts) %>% transmute(Scenario, year = time / 365, `Fibrosis (Metavir)` = FIB,
                                      `Cumulative HCC (%)` = 100 * CUMHCC) %>% pivot_longer(-c(Scenario, year))
    ggplot(d, aes(year, value, colour = Scenario)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + theme_bw() + labs(x = "Years", y = NULL)
  })
  output$anch <- renderTable({
    if (file.exists(anchors_file)) read.csv(anchors_file, check.names = FALSE) else data.frame(note = "run chb_validate.R")
  })
}

shinyApp(ui, server)
