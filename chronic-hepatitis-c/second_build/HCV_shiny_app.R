## ============================================================================
## Chronic Hepatitis C QSP v2 — Shiny dashboard
## Sources HCV_mrgsolve_model.R (no ODE copy). Run from this directory:
##   shiny::runApp("HCV_shiny_app.R")
## Tabs: 1 Patient profile · 2 PK · 3 Viral kinetics (PD) · 4 Clinical endpoints
##       5 Scenario comparison (virtual cohorts) · 6 Biomarkers (ALT/fibrosis/HCC)
##       7 Long-term outcomes · 8 Validation anchors
## ============================================================================
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "HCV_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "HCV_mrgsolve_model.R"))
anchors_file <- file.path(app_dir, "HCV_validation_anchors.csv")

ARMS <- c("LDV/SOF", "LDV/SOF+RBV", "SOF/VEL", "SOF/VEL+RBV", "GLE/PIB", "SOF+RBV",
          "PEG+RBV", "PEG", "SOF+PEG+RBV", "none")
GTS <- c("GT1a" = 1, "GT1b" = 2, "GT2" = 3, "GT3" = 4, "GT4-6" = 5)
th <- theme_bw(base_size = 13)

ui <- fluidPage(
  titlePanel("Chronic Hepatitis C — QSP model v2 (validated 2026-12-14)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("gt", "Genotype", names(GTS), "GT1a"),
      checkboxInput("ras", "Baseline NS5A RAS", FALSE),
      sliderInput("lv0", "Baseline HCV RNA (log10 IU/mL)", 4, 7.8, 6.4, 0.1),
      sliderInput("i0f", "Infected hepatocytes (%)", 2, 50, 15, 1),
      sliderInput("mu", "Intracellular RNA degradation mu (/d)", 0.1, 1.5, 0.45, 0.01),
      sliderInput("del", "Infected-cell death delta (/d)", 0.01, 0.7, 0.14, 0.01),
      sliderInput("elog", "IFN responsiveness (logit Emax)", -3, 5, 1, 0.1),
      sliderInput("alt0", "Baseline ALT (U/L)", 26, 250, 65, 1),
      sliderInput("f0", "Baseline Metavir fibrosis", 0, 4, 1.5, 0.1),
      h4("Treatment"),
      selectInput("arm", "Regimen", ARMS, "LDV/SOF"),
      sliderInput("weeks", "Duration (weeks)", 2, 48, 12, 1),
      sliderInput("years", "Follow-up for liver outcomes (years)", 1, 20, 10, 1),
      hr(), h4("Cohort comparison (tab 5)"),
      selectInput("cohort", "Virtual cohort", names(HCV_COHORTS), "ion3"),
      sliderInput("npop", "Patients per arm", 20, 300, 60, 10),
      checkboxGroupInput("scens", "Regimens (duration above)", ARMS[1:9], c("LDV/SOF", "SOF/VEL", "GLE/PIB")),
      actionButton("go", "Run cohort")
    ),
    mainPanel(width = 9,
      tabsetPanel(
        tabPanel("1 Patient profile", br(), tableOutput("profile"), plotOutput("p_overview", height = 380)),
        tabPanel("2 PK", br(), plotOutput("p_pk", height = 520), tableOutput("pk_tab")),
        tabPanel("3 Viral kinetics", br(), plotOutput("p_viro", height = 560)),
        tabPanel("4 Clinical endpoints", br(), tableOutput("clin_tab"), plotOutput("p_clin", height = 360)),
        tabPanel("5 Scenario comparison", br(), plotOutput("p_pop", height = 420), tableOutput("pop_tab")),
        tabPanel("6 Biomarkers", br(), plotOutput("p_bio", height = 520)),
        tabPanel("7 Long-term outcomes", br(), plotOutput("p_fib", height = 460)),
        tabPanel("8 Validation", br(), p("Anchors from HCV_validate.R (C = calibration target, T = held-out test)."),
                 tableOutput("anch"))
      )
    )
  )
)

server <- function(input, output, session) {
  pt <- reactive(data.frame(ID = 1, GT = GTS[[input$gt]], RAS = as.numeric(input$ras), LV0 = input$lv0,
                            I0F = input$i0f / 100, M0 = 10, DEL = input$del, MU = input$mu,
                            ELOG = input$elog, ALT0 = input$alt0, F0 = input$f0, KFPI = 1, KFRI = 1, CIRR = 0))
  eot <- reactive(input$weeks * 7)
  sim <- reactive({
    hcv_run(pt(), hcv_regimen(input$arm, input$weeks), end = eot() + 168, delta = 0.25)
  })
  simlong <- reactive({
    e <- max(input$years * 365, eot() + 168)
    un <- hcv_run(pt(), hcv_regimen("none"), end = e, delta = 30) %>% mutate(arm = "Untreated")
    tr <- hcv_run(pt(), hcv_regimen(input$arm, input$weeks), end = e, delta = 30) %>% mutate(arm = input$arm)
    bind_rows(un, tr)
  })
  output$profile <- renderTable({
    p <- pt()
    data.frame(Item = c("Genotype", "NS5A RAS", "HCV RNA (log10 IU/mL)", "Infected hepatocytes",
                        "Infected cells in liver", "RNA decay mu (/d)", "Cell death delta (/d)",
                        "IFN Emax", "ALT (U/L)", "Metavir F"),
               Value = c(input$gt, ifelse(input$ras, "yes", "no"), p$LV0, sprintf("%.0f %%", 100 * p$I0F),
                         sprintf("%.2g", p$I0F * 2e11), p$MU, p$DEL, sprintf("%.2f", plogis(p$ELOG)),
                         p$ALT0, p$F0))
  })
  output$p_overview <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 7, LOGV)) + geom_line(linewidth = 1, colour = "#1f5aa6") +
      geom_hline(yintercept = log10(15), linetype = 2) + geom_vline(xintercept = input$weeks, linetype = 3) +
      coord_cartesian(ylim = c(-1, 8)) + labs(x = "Week", y = "HCV RNA (log10 IU/mL)",
      title = sprintf("%s for %d weeks — %s", input$arm, input$weeks,
                      ifelse(tail(d$CURED, 1) > 0.5, "cured (cure boundary crossed)", "not cured / relapse"))) + th
  })
  output$p_pk <- renderPlot({
    d <- sim() %>% filter(time <= min(eot(), 28)) %>%
      select(time, `GS-331007` = C_GS, Ledipasvir = C_LDV, Velpatasvir = C_VEL, Glecaprevir = C_GLE,
             Pibrentasvir = C_PIB, `Ribavirin (ug/mL)` = C_RBV, `Peg-IFN` = C_IFN, `SOF-TP (rel.)` = TP) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0)
    if (nrow(d) == 0) return(ggplot() + annotate("text", x = 0, y = 0, label = "Untreated: no drug in this regimen", size = 6) + theme_void())
    ggplot(d, aes(time, value)) + geom_line(colour = "#7b3294") + facet_wrap(~name, scales = "free_y") +
      labs(x = "Day", y = "Concentration (ng/mL unless stated)") + th
  })
  output$pk_tab <- renderTable({
    d <- sim(); d <- d[d$time >= min(eot(), 28) - 1 & d$time < min(eot(), 28), ]
    v <- c(`GS-331007` = "C_GS", Ledipasvir = "C_LDV", Velpatasvir = "C_VEL", Glecaprevir = "C_GLE",
           Pibrentasvir = "C_PIB", Ribavirin = "C_RBV", `Peg-IFN` = "C_IFN")
    r <- do.call(rbind, lapply(names(v), function(n) data.frame(Analyte = n, Cmax = max(d[[v[n]]]), Cmin = min(d[[v[n]]]))))
    r[r$Cmax > 0, ]
  }, digits = 3)
  output$p_viro <- renderPlot({
    d <- sim() %>% transmute(week = time / 7, `log10 HCV RNA (IU/mL)` = LOGV,
                             `log10 infected cells (liver)` = LOGI, `RNA copies per infected cell` = MPC,
                             `Replication block eps_a` = EPSA, `Secretion block eps_s` = EPSS,
                             `Uninfected hepatocyte fraction` = T) %>% pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(colour = "#1f5aa6") + facet_wrap(~name, scales = "free_y", ncol = 2) +
      geom_vline(xintercept = input$weeks, linetype = 3) + labs(x = "Week", y = NULL) + th
  })
  ep <- reactive({
    d <- sim(); at <- function(t) d[which.min(abs(d$time - t)), ]
    data.frame(Endpoint = c("HCV RNA < 15 IU/mL at week 4", "HCV RNA < 15 IU/mL at end of treatment",
                            "Cure boundary crossed by EOT", "SVR12 (cured and < 15 IU/mL at EOT + 12 wk)",
                            "Day cure boundary crossed", "ALT at EOT (U/L)"),
               Value = c(at(28)$V < 15, at(eot())$V < 15, at(eot())$CURED > 0.5,
                         at(eot() + 84)$CURED > 0.5 & at(eot() + 84)$V < 15,
                         ifelse(any(d$CURED > 0.5), sprintf("%.1f", min(d$time[d$CURED > 0.5])), "never"),
                         sprintf("%.0f", at(eot())$ALT)))
  })
  output$clin_tab <- renderTable(ep())
  output$p_clin <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 7, LOGI)) + geom_line(colour = "#ca0020", linewidth = 1) +
      geom_hline(yintercept = 0, linetype = 2) + annotate("text", x = 0, y = 0.4, hjust = 0, label = "cure boundary: 1 infected cell") +
      geom_vline(xintercept = input$weeks, linetype = 3) + labs(x = "Week", y = "log10 infected cells in liver") + th
  })
  pop <- eventReactive(input$go, {
    p <- hcv_pop(input$npop, input$cohort, seed = 21)
    do.call(rbind, lapply(input$scens, function(a) {
      o <- hcv_run(p, hcv_regimen(a, input$weeks), end = eot() + 84, delta = 7)
      o$arm <- a; o
    }))
  }, ignoreNULL = FALSE)
  output$p_pop <- renderPlot({
    d <- pop(); validate(need(!is.null(d) && nrow(d) > 0, "Select at least one regimen."))
    s <- d %>% group_by(arm, time) %>% summarise(med = median(LOGV), lo = quantile(LOGV, .1), hi = quantile(LOGV, .9), .groups = "drop")
    ggplot(s, aes(time / 7, med, colour = arm, fill = arm)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .15, colour = NA) +
      geom_line(linewidth = 1) + geom_hline(yintercept = log10(15), linetype = 2) +
      labs(x = "Week", y = "HCV RNA, median and 10-90 % (log10 IU/mL)", colour = NULL, fill = NULL) + th
  })
  output$pop_tab <- renderTable({
    d <- pop(); validate(need(!is.null(d) && nrow(d) > 0, ""))
    d %>% group_by(arm) %>% group_modify(~ data.frame(N = length(unique(.x$ID)), SVR12 = hcv_svr(.x, eot()),
      `RNA<15 wk4` = mean(hcv_at(.x, 28)$V < 15), check.names = FALSE))
  }, digits = 3)
  output$p_bio <- renderPlot({
    d <- sim() %>% transmute(week = time / 7, `ALT (U/L)` = ALT, `HSC activation` = HSC,
                             `Metavir fibrosis` = FIB, `log10 HCV RNA` = LOGV) %>% pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(colour = "#008837") + facet_wrap(~name, scales = "free_y") +
      geom_vline(xintercept = input$weeks, linetype = 3) + labs(x = "Week", y = NULL) + th
  })
  output$p_fib <- renderPlot({
    d <- simlong() %>% transmute(year = time / 365, arm, `Metavir fibrosis` = FIB, `Cumulative HCC risk` = PHCC) %>%
      pivot_longer(-c(year, arm))
    ggplot(d, aes(year, value, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~name, scales = "free_y") +
      labs(x = "Year", y = NULL, colour = NULL) + th
  })
  output$anch <- renderTable({
    validate(need(file.exists(anchors_file), "Run HCV_validate.R first."))
    read.csv(anchors_file)
  })
}

shinyApp(ui, server)
