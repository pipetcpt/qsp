## Chronic Hepatitis C QSP — Shiny dashboard (v2)
## Sources HCV_mrgsolve_model.R (single source of truth for the ODEs).
## Run: shiny::runApp("HCV_shiny_app.R")  or  Rscript -e 'shiny::runApp("chronic-hepatitis-c/HCV_shiny_app.R")'
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})
app_dir <- if (file.exists("HCV_mrgsolve_model.R")) "." else "chronic-hepatitis-c"
source(file.path(app_dir, "HCV_mrgsolve_model.R"))
anchors_file <- file.path(app_dir, "HCV_validation_anchors.csv")
SCEN <- HCV_SCENARIOS
last_rec <- function(o) o[!duplicated(o[, c("ID", "time")], fromLast = TRUE), ]

ui <- navbarPage(
  "HCV QSP v2",
  tabPanel("1 · Patient profile",
    sidebarLayout(
      sidebarPanel(
        selectInput("gt", "Genotype", c("GT1" = 1, "GT2" = 2, "GT3" = 3)),
        sliderInput("lv0", "Baseline HCV RNA (log10 IU/mL)", 4, 7.5, 6.4, 0.1),
        sliderInput("delta", "Infected-cell loss delta (/d)", 0.03, 0.6, 0.14, 0.01),
        sliderInput("rhom", "Cure-rate multiplier (individual)", 0.2, 3, 1, 0.05),
        sliderInput("lifni", "IFN-sensitivity multiplier (IL28B-like)", 0.3, 2.5, 1, 0.05),
        sliderInput("f0", "Baseline fibrosis (Metavir)", 0, 4, 1, 0.1),
        checkboxInput("ras", "Baseline NS5A RAS", FALSE),
        checkboxInput("decomp", "Decompensated cirrhosis (CTP B)", FALSE),
        selectInput("scen", "Scenario", names(SCEN), selected = "SOF/VEL 12 wk (pangenotypic)")
      ),
      mainPanel(
        h4("Virtual patient (deterministic, single individual)"),
        tableOutput("profile"),
        p("Untreated, T, I, V, ALT and HSC activation sit at an exact steady state; fibrosis and the HCC/decompensation hazards evolve as natural history."),
        plotOutput("p_overview", height = 380)
      )
    )),
  tabPanel("2 · Pharmacokinetics",
    plotOutput("p_pk", height = 520),
    tableOutput("pk_tab")),
  tabPanel("3 · Viral kinetics",
    plotOutput("p_vk", height = 520),
    p("Serum HCV RNA falls in two phases: release block (first phase, capped at 3 log) and infected-cell loss plus non-cytolytic cure (second phase). SVR requires fewer than one infected hepatocyte in the liver by the end of therapy.")),
  tabPanel("4 · Clinical endpoints",
    plotOutput("p_clin", height = 460),
    tableOutput("clin_tab")),
  tabPanel("5 · Scenario comparison (population)",
    sidebarLayout(
      sidebarPanel(
        selectInput("pgt", "Cohort genotype", c("GT1" = 1, "GT2" = 2, "GT3" = 3)),
        sliderInput("pcirr", "Fraction with compensated cirrhosis", 0, 1, 0.2, 0.05),
        checkboxInput("pdecomp", "Decompensated cohort", FALSE),
        numericInput("npop", "Virtual patients", 100, 30, 400, 10),
        checkboxGroupInput("scens", "Scenarios", names(SCEN)[-1],
                           selected = c("SOF/LDV 8 wk (GT1, VL < 6M)", "SOF/VEL 12 wk (pangenotypic)", "GLE/PIB 8 wk (pangenotypic)",
                                        "Peg-IFN/RBV 48 wk (GT1, historic)")),
        actionButton("go", "Run population")
      ),
      mainPanel(plotOutput("p_pop", height = 420), tableOutput("pop_tab"))
    )),
  tabPanel("6 · Biomarkers (ALT, Hb, HSC)",
    plotOutput("p_bio", height = 520)),
  tabPanel("7 · Fibrosis & outcomes",
    sliderInput("years", "Horizon (years)", 5, 30, 15, 1),
    plotOutput("p_fib", height = 460),
    tableOutput("fib_tab")),
  tabPanel("8 · Validation anchors",
    p("Model vs trial anchors from HCV_validate.R (C = calibration target, T = held-out test, P = PK, N = numerics)."),
    tableOutput("anch"))
)

server <- function(input, output, session) {
  pat <- reactive({
    lv <- input$lv0
    data.frame(ID = 1, LV0 = lv, FI0 = pmin(0.5, HCV_POP$FI_REF * 10^(HCV_POP$FI_SLOPE * (lv - 6.4))),
               GT = as.numeric(input$gt), DELTA = input$delta, RHOM = input$rhom, LIFNI = input$lifni,
               RAS = as.numeric(isTRUE(input$ras)), DECOMP = as.numeric(isTRUE(input$decomp)),
               F0 = if (isTRUE(input$decomp)) 4 else input$f0)
  })
  sc <- reactive(SCEN[[input$scen]])
  sim1 <- reactive({
    s <- sc(); wk <- max(s$weeks, 12)
    last_rec(hcv_run(pat(), s$drugs, s$weeks, end = (wk + 24) * 7, delta = 0.25))
  })
  simlong <- reactive({
    s <- sc()
    last_rec(hcv_run(pat(), s$drugs, s$weeks, end = 365 * input$years, delta = 30))
  })

  output$profile <- renderTable({
    p <- pat()
    data.frame(Item = c("Genotype", "Baseline HCV RNA (IU/mL)", "Infected hepatocytes (fraction)", "delta (/d)",
                        "Cure-rate multiplier", "NS5A RAS", "Decompensated", "Baseline Metavir", "Scenario"),
               Value = c(p$GT, format(10^p$LV0, big.mark = ",", digits = 3), signif(p$FI0, 3), p$DELTA, p$RHOM,
                         p$RAS, p$DECOMP, p$F0, input$scen))
  })
  output$p_overview <- renderPlot({
    o <- sim1()
    ggplot(o, aes(time / 7, LOGV)) + geom_line(colour = "#b03a2e", linewidth = 1) +
      geom_hline(yintercept = log10(15), linetype = 2) +
      annotate("text", x = 0, y = log10(15) + 0.25, label = "LLOQ 15 IU/mL", hjust = 0, size = 3) +
      labs(x = "Weeks", y = "log10 HCV RNA (IU/mL)", title = paste("HCV RNA —", input$scen)) +
      theme_bw(base_size = 13)
  })

  output$p_pk <- renderPlot({
    o <- sim1() %>% filter(time <= 28)
    d <- o %>% select(time, `GS-331007` = C_GS7, LDV = C_LDV, VEL = C_VEL, GLE = C_GLE, PIB = C_PIB,
                      `RBV (ug/mL x100)` = C_RBV, `Peg-IFN (ng/mL x10)` = C_IFN) %>%
      mutate(`RBV (ug/mL x100)` = `RBV (ug/mL x100)` * 100, `Peg-IFN (ng/mL x10)` = `Peg-IFN (ng/mL x10)` * 10) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0) %>% ungroup()
    if (nrow(d) == 0) d <- data.frame(time = 0, name = "no drug", value = 0)
    ggplot(d, aes(time, value, colour = name)) + geom_line(linewidth = 0.9) +
      labs(x = "Day", y = "Plasma concentration (ng/mL)", colour = NULL, title = "First 4 weeks") +
      theme_bw(base_size = 13) + theme(legend.position = "bottom")
  })
  output$pk_tab <- renderTable({
    o <- sim1(); x <- o[o$time >= 20 & o$time < 21, ]
    cols <- c(`GS-331007` = "C_GS7", LDV = "C_LDV", VEL = "C_VEL", GLE = "C_GLE", PIB = "C_PIB", `RBV (ug/mL)` = "C_RBV", `Peg-IFN` = "C_IFN")
    data.frame(Analyte = names(cols), Cmax_day20 = sapply(cols, function(cc) signif(max(x[[cc]]), 3)),
               Cmin_day20 = sapply(cols, function(cc) signif(min(x[[cc]]), 3)))
  })

  output$p_vk <- renderPlot({
    o <- sim1()
    d <- o %>% transmute(time = time / 7, `log10 HCV RNA (IU/mL)` = LOGV, `log10 infected hepatocytes` = LOGI,
                         `Susceptible hepatocytes (fraction)` = T) %>% pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(colour = "#1f618d", linewidth = 1) + facet_wrap(~name, ncol = 1, scales = "free_y") +
      geom_vline(xintercept = sc()$weeks, linetype = 3) + labs(x = "Weeks", y = NULL) + theme_bw(base_size = 13)
  })

  output$p_clin <- renderPlot({
    o <- sim1(); wk <- sc()$weeks
    marks <- data.frame(t = c(4, wk, wk + 12), lab = c("RVR (wk 4)", "End of treatment", "SVR12 visit"))
    ggplot(o, aes(time / 7, LOGV)) + geom_line(linewidth = 1, colour = "#b03a2e") +
      geom_vline(data = marks, aes(xintercept = t), linetype = 2, colour = "grey40") +
      geom_text(data = marks, aes(x = t, y = 7.3, label = lab), angle = 90, vjust = -0.4, size = 3.2, inherit.aes = FALSE) +
      geom_hline(yintercept = log10(15), linetype = 3) + coord_cartesian(ylim = c(-3, 7.6)) +
      labs(x = "Weeks", y = "log10 HCV RNA (IU/mL)", title = "Virological endpoints") + theme_bw(base_size = 13)
  })
  output$clin_tab <- renderTable({
    o <- sim1(); wk <- sc()$weeks
    at <- function(w) o$V[which.min(abs(o$time - w * 7))]
    tI <- o$time[which(o$I < 1)[1]]
    data.frame(Endpoint = c("HCV RNA < 15 IU/mL at week 4 (RVR)", "< 15 IU/mL at end of treatment", "SVR12",
                            "Day infected cells fall below 1", "ALT at week 4 (U/L)"),
               Value = c(if (wk > 0) at(4) < 15 else NA, if (wk > 0) at(wk) < 15 else NA, at(wk + 12) < 15,
                         if (is.na(tI)) "not reached" else round(tI, 1), round(o$ALT[which.min(abs(o$time - 28))], 1)))
  })

  pop_res <- eventReactive(input$go, {
    p <- hcv_pop(input$npop, gt = as.numeric(input$pgt), cirr = input$pcirr, decomp = isTRUE(input$pdecomp), seed = 7)
    do.call(rbind, lapply(input$scens, function(nm) {
      s <- SCEN[[nm]]; r <- hcv_svr(p, s$drugs, s$weeks)
      data.frame(Scenario = nm, SVR12 = mean(r$SVR), n = nrow(r))
    }))
  }, ignoreNULL = FALSE)
  output$p_pop <- renderPlot({
    d <- pop_res(); shiny::req(nrow(d) > 0)
    ggplot(d, aes(reorder(Scenario, SVR12), 100 * SVR12)) + geom_col(fill = "#2e86c1") + coord_flip() +
      geom_text(aes(label = sprintf("%.0f %%", 100 * SVR12)), hjust = 1.1, colour = "white") +
      labs(x = NULL, y = "SVR12 (%)", title = "Virtual-cohort SVR12") + theme_bw(base_size = 13)
  })
  output$pop_tab <- renderTable(pop_res())

  output$p_bio <- renderPlot({
    o <- sim1()
    d <- o %>% transmute(time = time / 7, `ALT (U/L)` = ALT, `Haemoglobin (g/dL)` = HB, `HSC activation (1 = untreated)` = A) %>%
      pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(colour = "#7d3c98", linewidth = 1) + facet_wrap(~name, ncol = 1, scales = "free_y") +
      labs(x = "Weeks", y = NULL) + theme_bw(base_size = 13)
  })

  output$p_fib <- renderPlot({
    o <- simlong()
    d <- o %>% transmute(time = time / 365, `Metavir fibrosis` = F, `P(HCC)` = P_HCC, `P(decompensation)` = P_DEC) %>% pivot_longer(-time)
    ggplot(d, aes(time, value)) + geom_line(colour = "#117a65", linewidth = 1) + facet_wrap(~name, ncol = 1, scales = "free_y") +
      labs(x = "Years", y = NULL) + theme_bw(base_size = 13)
  })
  output$fib_tab <- renderTable({
    o <- simlong(); e <- o[nrow(o), ]
    data.frame(Output = c("Fibrosis at horizon", "Cumulative HCC risk", "Cumulative decompensation risk"),
               Value = c(round(e$F, 2), sprintf("%.1f %%", 100 * e$P_HCC), sprintf("%.1f %%", 100 * e$P_DEC)))
  })

  output$anch <- renderTable({
    if (file.exists(anchors_file)) read.csv(anchors_file) else data.frame(Note = "Run HCV_validate.R first")
  })
}

shinyApp(ui, server)
