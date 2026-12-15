# ============================================================================
# CLL QSP v2 — Shiny dashboard.   shiny::runApp("cll_shiny_app.R")
# Sources cll_mrgsolve_model.R (no private copy of the model) and uses the
# calibrated parameters in cll_calibrated_params.rds.
# Tabs: Patient profile · PK · PD / target engagement · Clinical endpoints ·
#       Scenario comparison · Biomarkers & safety · Virtual population ·
#       Validation
# ============================================================================
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr)
})
app_dir <- local({
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "cll_mrgsolve_model.R"))) {
    d <- if (file.exists("cll_mrgsolve_model.R")) "." else "chronic-lymphocytic-leukemia"
  }
  d
})
CLL_DIR <- app_dir
source(file.path(app_dir, "cll_mrgsolve_model.R"), local = TRUE)
CLL_CAL_FILE <- file.path(app_dir, "cll_calibrated_params.rds")
MOD <- cll_load(cll_mod())
CAL <- readRDS(CLL_CAL_FILE)
POP <- CAL$population
VALID <- tryCatch(read.csv(file.path(app_dir, "cll_validation_results.csv")), error = function(e) NULL)

theme_set(theme_bw(base_size = 13))
pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d")

regimen_events <- function(reg, horizon) {
  switch(reg,
    "Watch & wait"                 = cll_events(1, horizon),
    "Ibrutinib continuous"         = cll_events(2, horizon),
    "Venetoclax continuous"        = cll_events(3, horizon),
    "Obinutuzumab x6"              = cll_events(4, horizon),
    "Venetoclax + obinutuzumab (12 cycles)" = cll_events(5, horizon),
    "Ibrutinib + venetoclax (CAPTIVATE)"    = cll_events(6, horizon),
    "Venetoclax 400 mg, no ramp"   = cll_events(7, horizon))
}
REGIMENS <- c("Watch & wait", "Ibrutinib continuous", "Venetoclax continuous", "Obinutuzumab x6",
              "Venetoclax + obinutuzumab (12 cycles)", "Ibrutinib + venetoclax (CAPTIVATE)",
              "Venetoclax 400 mg, no ramp")

ui <- navbarPage(
  "CLL QSP v2",
  tabPanel("Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("alc0", "Baseline CLL count in blood (x10^9/L)", 5, 300, 50, step = 5),
        sliderInput("fln", "Lymph-node + spleen burden / blood burden", 0.5, 10, 2.4, step = 0.1),
        sliderInput("fbm", "Marrow burden / blood burden", 0.5, 6, 1.6, step = 0.1),
        sliderInput("ldt", "Untreated doubling time (days)", 90, 1500, 365, step = 15),
        sliderInput("kvm", "Venetoclax sensitivity (x population median)", 0.25, 4, 1, step = 0.05),
        selectInput("fr0", "BTKi-resistant subclone at baseline (fraction)",
                    c("none" = "0", "1e-6" = "1e-6", "1e-4" = "1e-4", "1e-2" = "1e-2"), "0"),
        selectInput("reg", "Regimen", REGIMENS, "Venetoclax + obinutuzumab (12 cycles)"),
        sliderInput("years", "Horizon (years)", 1, 10, 4, step = 1)),
      mainPanel(width = 9,
        h4("Baseline disease and derived kinetics"), tableOutput("t_profile"),
        plotOutput("p_burden0", height = 300),
        helpText("Homing rates and untreated tissue death are derived so that the untreated patient",
                 "is on an exact balanced-growth trajectory with the chosen doubling time.")))),
  tabPanel("PK",
    plotOutput("p_pk", height = 520),
    helpText("Ibrutinib 420 mg QD (label AUC 708 ng.h/mL), venetoclax 5-week ramp to 400 mg",
             "(label Cmax 2.1 ug/mL), obinutuzumab 1000 mg (C1 split 100/900 mg) with",
             "tumour-burden-dependent clearance.")),
  tabPanel("PD / target engagement",
    plotOutput("p_pd", height = 520)),
  tabPanel("Clinical endpoints",
    fluidRow(column(6, plotOutput("p_alc", height = 330)), column(6, plotOutput("p_ln", height = 330))),
    fluidRow(column(6, plotOutput("p_mrd", height = 330)), column(6, tableOutput("t_endpoint")))),
  tabPanel("Scenario comparison",
    checkboxGroupInput("cmp", "Regimens", REGIMENS, REGIMENS[c(2, 5, 6)], inline = TRUE),
    plotOutput("p_scen", height = 460), tableOutput("t_scen")),
  tabPanel("Biomarkers & safety",
    fluidRow(column(6, plotOutput("p_anc", height = 320)), column(6, plotOutput("p_ua", height = 320))),
    fluidRow(column(6, plotOutput("p_nb", height = 320)), column(6, plotOutput("p_bm", height = 320)))),
  tabPanel("Virtual population",
    helpText("Patient-level venetoclax potency is log-normal (median and spread fitted to CLL14 blood",
             "uMRD 76 % at <1e-4 and 40 % at <1e-6). Only this source of variability is represented."),
    fluidRow(column(6, plotOutput("p_vp_mrd", height = 360)), column(6, plotOutput("p_vp_pfs", height = 360))),
    tableOutput("t_vp")),
  tabPanel("Validation",
    helpText("Output of Rscript cll_validate.R (cll_validation_results.csv)."),
    plotOutput("p_valid", height = 360), tableOutput("t_valid"))
)

server <- function(input, output, session) {
  pars <- reactive({
    list(ALC0 = input$alc0, FLN0 = input$fln, FBM0 = input$fbm, LDT = input$ldt,
         KV = POP$KV_med * input$kvm, FR0 = as.numeric(input$fr0))
  })
  horizon <- reactive(input$years * 365)
  run <- function(reg, delta = 1) {
    mrgsim(param(MOD, pars()), events = as.ev(regimen_events(reg, horizon())),
           end = horizon(), delta = delta) %>% as.data.frame() %>% mutate(regimen = reg, year = time / 365)
  }
  sim <- reactive(run(input$reg))
  sim_short <- reactive({
    mrgsim(param(MOD, pars()), events = as.ev(regimen_events(input$reg, 60)), end = 60, delta = 1 / 24) %>%
      as.data.frame()
  })

  output$t_profile <- renderTable({
    o <- mrgsim(param(MOD, pars()), end = 1) %>% as.data.frame()
    pb <- input$alc0 * 5
    data.frame(quantity = c("CLL cells in blood (10^9)", "lymph node + spleen (10^9)", "marrow (10^9)",
                            "marrow infiltration (%)", "homing to LN (1/d)", "homing to marrow (1/d)",
                            "untreated tissue death (%/d)", "Rai-like blood stage"),
               value = c(pb, pb * input$fln, pb * input$fbm, round(o$BM_INF[1], 1),
                         signif(o$KH_LN[1], 3), signif(o$KH_BM[1], 3), round(100 * o$DTISS[1], 3),
                         if (input$alc0 >= 5) "lymphocytosis (>= 5)" else "below CLL threshold"))
  })
  output$p_burden0 <- renderPlot({
    o <- run("Watch & wait", 7)
    o %>% select(year, S_PB, S_LN, S_BM) %>% pivot_longer(-year) %>%
      ggplot(aes(year, value, colour = name)) + geom_line(linewidth = 1) +
      labs(x = "years untreated", y = "CLL cells (10^9)", colour = NULL, title = "Untreated growth")
  })
  output$p_pk <- renderPlot({
    s <- sim_short() %>% select(time, `ibrutinib (ng/mL)` = C_IB, `venetoclax (ug/mL)` = C_VEN,
                                `obinutuzumab (ug/mL)` = C_OBI) %>% pivot_longer(-time)
    ggplot(s, aes(time, value)) + geom_line(colour = pal[3]) + facet_wrap(~name, ncol = 1, scales = "free_y") +
      labs(x = "day", y = "plasma concentration", title = paste("First 60 days:", input$reg))
  })
  output$p_pd <- renderPlot({
    s <- sim() %>% transmute(year, `BTK occupancy (%)` = BTK_OCC, `BTKi adaptation (0-1)` = ADP,
                             `ADCC effector capacity (0-1)` = EFF, `redistributed cells (10^9)` = RED) %>%
      pivot_longer(-year)
    ggplot(s, aes(year, value)) + geom_line(colour = pal[2]) + facet_wrap(~name, scales = "free_y") +
      labs(x = "year", y = NULL)
  })
  output$p_alc <- renderPlot({
    ggplot(sim(), aes(year, ALC)) + geom_line(colour = pal[1], linewidth = 1) +
      geom_hline(yintercept = 4, linetype = 2) + scale_y_log10() +
      labs(y = "lymphocyte count (x10^9/L)", x = "year", title = "Absolute lymphocyte count")
  })
  output$p_ln <- renderPlot({
    ggplot(sim(), aes(year, LN_REL)) + geom_line(colour = pal[4], linewidth = 1) +
      geom_hline(yintercept = 0.5, linetype = 2) +
      labs(y = "LN + spleen burden / baseline", x = "year", title = "Nodal burden (PR threshold dashed)")
  })
  output$p_mrd <- renderPlot({
    s <- sim() %>% transmute(year, blood = pmax(MRD_PB, 1e-8), marrow = pmax(MRD_BM, 1e-8)) %>%
      pivot_longer(-year)
    ggplot(s, aes(year, value, colour = name)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(1e-4, 1e-6), linetype = c(2, 3)) + scale_y_log10() +
      labs(y = "MRD (CLL / leukocytes)", x = "year", colour = NULL, title = "MRD (1e-4 and 1e-6 lines)")
  })
  output$t_endpoint <- renderTable({
    o <- sim()
    nad <- which.min(o$BURDEN_REL); i <- seq_len(nrow(o))
    pd <- (o$CLL_PB >= 5 & o$CLL_PB >= 1.5 * min(o$CLL_PB[i >= nad])) | o$BURDEN_REL >= 0.5
    j <- which(pd & i > nad)[1]
    data.frame(endpoint = c("nadir burden (fraction of baseline)", "time of nadir (y)",
                            "best blood MRD (log10)", "uMRD <1e-4 reached in blood", "progression (y)",
                            "lymphocytosis peak (x10^9/L)"),
               value = c(signif(min(o$BURDEN_REL), 3), round(o$year[nad], 2),
                         round(log10(max(min(o$MRD_PB), 1e-12)), 2), if (min(o$MRD_PB) < 1e-4) "yes" else "no",
                         if (is.na(j)) paste(">", input$years) else round(o$year[j], 2), round(max(o$ALC), 1)))
  })
  scen <- reactive({
    shiny::req(length(input$cmp) > 0)
    bind_rows(lapply(input$cmp, function(r) run(r, 7)))
  })
  output$p_scen <- renderPlot({
    ggplot(scen(), aes(year, pmax(BURDEN_REL, 1e-8), colour = regimen)) + geom_line(linewidth = 1) +
      scale_y_log10() + scale_colour_manual(values = pal) +
      labs(y = "total CLL burden / baseline", x = "year", colour = NULL) + theme(legend.position = "bottom")
  })
  output$t_scen <- renderTable({
    scen() %>% group_by(regimen) %>% summarise(
      `nadir burden` = signif(min(BURDEN_REL), 3),
      `best log10 MRD (blood)` = round(log10(max(min(MRD_PB), 1e-12)), 2),
      `burden at end` = signif(last(BURDEN_REL), 3),
      `ANC nadir` = round(min(ANC), 2), `peak urate` = round(max(UA), 2), .groups = "drop")
  })
  output$p_anc <- renderPlot({
    ggplot(sim(), aes(year, ANC)) + geom_line(colour = pal[5], linewidth = 1) +
      geom_hline(yintercept = c(1, 0.5), linetype = c(2, 3)) +
      labs(y = "neutrophils (x10^9/L)", x = "year", title = "Neutropenia (grade 3 and 4 lines)")
  })
  output$p_ua <- renderPlot({
    ggplot(sim_short(), aes(time, UA)) + geom_line(colour = pal[2], linewidth = 1) +
      geom_hline(yintercept = 8, linetype = 2) +
      labs(y = "urate (mg/dL)", x = "day", title = "Tumour-lysis index, first 60 days (qualitative)")
  })
  output$p_nb <- renderPlot({
    ggplot(sim(), aes(year, NB)) + geom_line(colour = pal[3], linewidth = 1) +
      labs(y = "normal B cells (x10^9/L)", x = "year", title = "Normal B-cell depletion / recovery")
  })
  output$p_bm <- renderPlot({
    ggplot(sim(), aes(year, BM_INF)) + geom_line(colour = pal[7], linewidth = 1) +
      labs(y = "marrow infiltration (%)", x = "year", title = "Bone marrow infiltration")
  })
  vp <- reactive({
    g <- CAL$grids
    d <- data.frame(kV = g$kgrid, pb = g$depth[, "pb"], bm = g$depth[, "bm"])
    d$density <- dnorm(log(d$kV), log(POP$KV_med), POP$KV_omega)
    d
  })
  output$p_vp_mrd <- renderPlot({
    ggplot(vp(), aes(kV, pmax(pb, -12))) + geom_line(colour = pal[1], linewidth = 1) +
      geom_area(aes(y = -12 + 10 * density / max(density)), fill = "grey80", alpha = 0.6) +
      geom_hline(yintercept = c(-4, -6), linetype = c(2, 3)) + scale_x_log10() +
      labs(x = "venetoclax potency kV (1/d)", y = "log10 blood MRD at EOT+3 mo",
           title = "CLL14 regimen: depth vs potency (grey: population)")
  })
  output$p_vp_pfs <- renderPlot({
    # population summary from the calibration grid: fraction above each MRD level
    lev <- seq(-8, -1, by = 0.25)
    fr <- sapply(lev, function(l) {
      d <- vp(); i <- which(d$pb <= l)[1]; if (is.na(i)) return(0)
      1 - pnorm((log(d$kV[i]) - log(POP$KV_med)) / POP$KV_omega)
    })
    ggplot(data.frame(lev, fr), aes(lev, 100 * fr)) + geom_step(colour = pal[4], linewidth = 1) +
      geom_vline(xintercept = c(-4, -6), linetype = c(2, 3)) +
      annotate("point", x = c(-4, -6), y = c(76, 40), colour = "black", size = 3) +
      labs(x = "log10 blood MRD threshold", y = "% of patients below threshold",
           title = "CLL14 uMRD: model (line) vs trial (points)")
  })
  output$t_vp <- renderTable({
    data.frame(parameter = c("median kV (1/d)", "omega (log scale)", "BTKi-resistant carriers",
                             "median resistant fraction"),
               value = c(signif(POP$KV_med, 3), signif(POP$KV_omega, 3), signif(POP$PR_CARRY, 3),
                         signif(POP$FR0_med, 3)))
  })
  output$p_valid <- renderPlot({
    shiny::req(VALID)
    VALID %>% count(role, result) %>%
      ggplot(aes(role, n, fill = result)) + geom_col() +
      scale_fill_manual(values = c(MISS = "#d95f02", PASS = "#1b9e77")) + labs(x = NULL, y = "checks")
  })
  output$t_valid <- renderTable({ shiny::req(VALID); VALID })
}

shinyApp(ui, server)
