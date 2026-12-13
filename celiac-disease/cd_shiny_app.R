# ==============================================================================
# Celiac disease QSP v2.0 — Shiny dashboard
# Run from celiac-disease/:  shiny::runApp("cd_shiny_app.R")
# Uses the single model in cd_mrgsolve_model.R (v1 embedded a second copy).
# Packages: shiny, mrgsolve, dplyr, tidyr, ggplot2 (no shinydashboard/plotly).
# ==============================================================================
suppressPackageStartupMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(tidyr); library(ggplot2)
})
.app_dir <- if (file.exists("cd_mrgsolve_model.R")) "." else dirname(sys.frame(1)$ofile)
local({ old <- setwd(.app_dir); on.exit(setwd(old)); source("cd_mrgsolve_model.R", local = FALSE) })
CAL <- tryCatch(read.csv(file.path(.app_dir, "cd_calibration.csv")), error = function(e) NULL)
FIT <- tryCatch(read.csv(file.path(.app_dir, "cd_fit.csv")), error = function(e) NULL)

theme_set(theme_bw(base_size = 13))
arm_cols <- c("#C62828", "#2E7D32", "#EF6C00", "#6A1B9A", "#1565C0", "#00838F", "#5D4037", "#AD1457", "#455A64")

ui <- fluidPage(
  titlePanel("Celiac disease QSP model v2.0 (mrgsolve)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("attg0", "Anti-tTG IgA at diagnosis (x ULN)", 2, 40, 15, 1),
      sliderInput("diet0", "Gluten before diagnosis (g/d)", 2, 20, 10, 1),
      sliderInput("years_gfd", "Years on GFD before a challenge", 1, 10, 5, 1),
      h4("Management"),
      selectInput("plan", "Diet plan", c("Strict GFD" = "strict", "GFD with inadvertent exposure" = "leak",
                                         "Unrestricted diet" = "none", "Gluten challenge (treated patient)" = "challenge")),
      sliderInput("leak", "Inadvertent gluten on GFD (mg/d)", 0, 1000, 10, 5),
      sliderInput("ch_g", "Challenge dose (g/d)", 0.01, 10, 3, 0.01),
      sliderInput("ch_d", "Challenge length (days)", 3, 90, 14, 1),
      selectInput("drug", "Add-on drug", c("None" = "none", "ZED1227 (TG2 inhibitor, QD)" = "zed1227",
                                           "AMG 714 (anti-IL-15, SC q2w)" = "amg714", "Larazotide (TID)" = "larazotide")),
      numericInput("mg", "Drug dose (mg)", 100, min = 0, max = 600),
      sliderInput("months", "Horizon (months)", 1, 60, 24, 1),
      actionButton("go", "Simulate", class = "btn-primary")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), tableOutput("ptab"), plotOutput("p_base", height = 330),
                 helpText("Diagnosis state = drug-free fixed point at the pre-diagnosis diet; treated state = diagnosis followed by the chosen years of strict GFD.")),
        tabPanel("PK", br(), plotOutput("p_pk", height = 330), plotOutput("p_eff", height = 280), tableOutput("pk_tab")),
        tabPanel("Immune PD", br(), plotOutput("p_pd", height = 520)),
        tabPanel("Clinical endpoints", br(), plotOutput("p_clin", height = 420), tableOutput("clin_tab")),
        tabPanel("Scenario comparison", br(), plotOutput("p_cmp", height = 460), tableOutput("cmp_tab")),
        tabPanel("Biomarkers", br(), plotOutput("p_bio", height = 460), tableOutput("bio_tab")),
        tabPanel("Trials & calibration", br(), plotOutput("p_trial", height = 330), tableOutput("trial_tab"),
                 h4("Fitted parameters (cd_fit.csv)"), tableOutput("fit_tab"),
                 h4("Validation checks (cd_calibration.csv)"), tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {
  mod_r <- reactive({ input$go; isolate(param(cd_mod, ATTG_U = input$attg0)) })
  states <- reactive({
    input$go
    isolate({
      m <- mod_r(); dx <- cd_diagnosis(m, input$diet0)
      list(m = m, dx = dx, tr = cd_treated(m, input$years_gfd, 0.005, dx))
    })
  })
  sim <- reactive({
    input$go
    isolate({
      st <- states(); end <- input$months * 30.4
      if (input$plan == "challenge") {
        s0 <- st$tr; glu <- c(input$ch_g, 0.005, 0.005); ts <- c(input$ch_d, 1e9)
      } else {
        s0 <- st$dx; g <- switch(input$plan, strict = 0.005, leak = input$leak / 1000, none = input$diet0)
        glu <- c(g, g, g); ts <- c(1e9, 1e9)
      }
      dd <- if (input$plan == "challenge") input$ch_d else end
      o <- cd_run(s0, glu, ts, end, drug = input$drug, mg = input$mg, drug_days = dd, mod = st$m,
                  delta = if (end > 400) 2 else 0.25)
      ref <- cd_run(s0, glu, ts, end, mod = st$m, delta = if (end > 400) 2 else 0.25)
      list(o = o, ref = ref)
    })
  })
  both <- reactive({ s <- sim(); bind_rows(mutate(s$o, arm = "Selected"), mutate(s$ref, arm = "Diet only")) })

  output$ptab <- renderTable({
    st <- states(); f <- function(s) c(sprintf("%.2f", s$VH / s$CRD), sprintf("%.1f", s$IEL), sprintf("%.1f", s$ATTG),
                                      sprintf("%.1f", s$HB), sprintf("%.1f", s$FE / 8), sprintf("%.2f", s$BMD), sprintf("%.2f", s$RM))
    data.frame(Quantity = c("VH:CrD", "IEL /100 EC", "Anti-tTG (x ULN)", "Hb (g/dL)", "Ferritin (ug/L)", "Lumbar T-score", "Remodelling (0-1)"),
               Diagnosis = f(st$dx), Treated = f(st$tr), Healthy = c("3.00", "20", "0.3", "13.5", "37.5", "0.00", "0"))
  })
  output$p_base <- renderPlot({
    st <- states(); d <- data.frame(state = rep(c("Diagnosis", "Treated"), each = 3),
      what = rep(c("VH (um)", "CrD (um)", "IEL x 5"), 2),
      v = c(st$dx$VH, st$dx$CRD, 5 * st$dx$IEL, st$tr$VH, st$tr$CRD, 5 * st$tr$IEL))
    ggplot(d, aes(what, v, fill = state)) + geom_col(position = "dodge") + labs(x = NULL, y = NULL, fill = NULL) +
      geom_hline(yintercept = c(450, 150), linetype = 2, colour = "grey40")
  })
  output$p_pk <- renderPlot({
    o <- sim()$o
    v <- switch(input$drug, amg714 = "C_AMG", zed1227 = "ZG", larazotide = "LZ", none = "LZ")
    lab <- switch(input$drug, amg714 = "AMG 714 serum (ug/mL)", zed1227 = "ZED1227 mucosal amount (mg)",
                  larazotide = "Larazotide luminal amount (mg)", none = "No drug")
    ggplot(o, aes(time, .data[[v]])) + geom_line(colour = "#1565C0") + labs(x = "Day", y = lab)
  })
  output$p_eff <- renderPlot({
    o <- sim()$o %>% mutate(`TG2 inhibition` = TG2_INH, `Larazotide uptake block` = LZ_E) %>%
      select(time, `TG2 inhibition`, `Larazotide uptake block`) %>% pivot_longer(-time)
    ggplot(o, aes(time, value, colour = name)) + geom_line() + labs(x = "Day", y = "Fraction", colour = NULL) + coord_cartesian(ylim = c(0, 1))
  })
  output$pk_tab <- renderTable({
    o <- sim()$o
    data.frame(Metric = c("AMG 714 Cmax (ug/mL)", "AMG 714 last (ug/mL)", "Mean TG2 inhibition", "Mean larazotide block"),
               Value = c(sprintf("%.1f", max(o$C_AMG)), sprintf("%.1f", tail(o$C_AMG, 1)),
                         sprintf("%.0f %%", 100 * mean(o$TG2_INH)), sprintf("%.0f %%", 100 * mean(o$LZ_E))))
  })
  output$p_pd <- renderPlot({
    d <- both() %>% select(time, arm, ANTIGEN, TM, TE, IL15, TG2, IP) %>%
      rename(`Antigen (g/d-eq)` = ANTIGEN, `Memory CD4` = TM, `Effector CD4` = TE, `IL-15 (rel.)` = IL15,
             `Active TG2` = TG2, `Permeability` = IP) %>% pivot_longer(-c(time, arm))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$p_clin <- renderPlot({
    d <- both() %>% select(time, arm, VHCD, IEL, ATTG, SYM) %>%
      rename(`VH:CrD` = VHCD, `IEL /100 EC` = IEL, `Anti-tTG (x ULN)` = ATTG, `GI symptoms (0-10)` = SYM) %>% pivot_longer(-c(time, arm))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      geom_hline(data = data.frame(name = c("VH:CrD", "Anti-tTG (x ULN)"), y = c(2, 1)), aes(yintercept = y), linetype = 2) +
      labs(x = "Day", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$clin_tab <- renderTable({
    o <- sim()$o; f <- function(v) { i <- which(o[[v]] < if (v == "VHCD") -Inf else 1)[1]; if (is.na(i)) "not reached" else sprintf("%.0f d", o$time[i]) }
    hv <- which(o$VHCD >= 2)[1]
    data.frame(Endpoint = c("VH:CrD at end", "Marsh at end", "Time to VH:CrD >= 2", "Anti-tTG at end (x ULN)", "Time to anti-tTG < ULN"),
               Value = c(sprintf("%.2f", tail(o$VHCD, 1)), tail(o$MARSH, 1), if (is.na(hv)) "not reached" else sprintf("%.0f d", o$time[hv]),
                         sprintf("%.2f", tail(o$ATTG, 1)), f("ATTG")))
  })
  cmp <- reactive({
    input$go
    isolate({
      st <- states(); end <- input$months * 30.4
      arms <- list("Unrestricted" = 10, "Strict GFD (5 mg/d)" = 0.005, "GFD + 50 mg/d" = 0.055,
                   "GFD + 150 mg/d" = 0.15, "GFD + 1 g/d" = 1)
      bind_rows(lapply(names(arms), function(n) {
        g <- arms[[n]]; cd_run(st$dx, c(g, g, g), c(1e9, 1e9), end, mod = st$m, delta = 5) %>% mutate(arm = n) }))
    })
  })
  output$p_cmp <- renderPlot({
    d <- cmp() %>% select(time, arm, VHCD, ATTG, HB, BMD) %>%
      rename(`VH:CrD` = VHCD, `Anti-tTG (x ULN)` = ATTG, `Hb (g/dL)` = HB, `Lumbar T-score` = BMD) %>% pivot_longer(-c(time, arm))
    ggplot(d, aes(time / 30.4, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = arm_cols) + labs(x = "Month", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$cmp_tab <- renderTable({
    cmp() %>% group_by(arm) %>% summarise(`VH:CrD end` = round(last(VHCD), 2), `Anti-tTG end` = round(last(ATTG), 2),
      `Hb end` = round(last(HB), 1), `Ferritin end` = round(last(FERRITIN), 1), `T-score end` = round(last(BMD), 2))
  })
  output$p_bio <- renderPlot({
    d <- both() %>% select(time, arm, HB, FERRITIN, BMD, ABSORB) %>%
      rename(`Hb (g/dL)` = HB, `Ferritin (ug/L)` = FERRITIN, `Lumbar T-score` = BMD, `Absorptive capacity` = ABSORB) %>% pivot_longer(-c(time, arm))
    ggplot(d, aes(time, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      labs(x = "Day", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$bio_tab <- renderTable({
    o <- sim()$o; i6 <- which.min(abs(o$time - 182)); i12 <- which.min(abs(o$time - 365))
    data.frame(Marker = c("Hb", "Ferritin", "T-score"),
               Start = round(c(o$HB[1], o$FERRITIN[1], o$BMD[1]), 2),
               `6 months` = round(c(o$HB[i6], o$FERRITIN[i6], o$BMD[i6]), 2),
               `12 months` = round(c(o$HB[i12], o$FERRITIN[i12], o$BMD[i12]), 2), check.names = FALSE)
  })
  trial <- reactive({
    input$go
    isolate({
      st <- states(); tr <- st$tr
      f <- function(n, glu, ts, end, drug = "none", mg = 0, dd = end)
        cd_run(tr, glu, ts, end, drug = drug, mg = mg, drug_days = dd, mod = st$m, delta = 1) %>% mutate(arm = n)
      bind_rows(f("CEC-3 placebo (3 g/d)", c(3, 0.005, 0.005), c(42, 1e9), 42),
                f("CEC-3 ZED1227 100 mg", c(3, 0.005, 0.005), c(42, 1e9), 42, "zed1227", 100, 42),
                f("Leffler 3 g x 14 d", c(3, 0.005, 0.005), c(14, 1e9), 42),
                f("Catassi 50 mg/d", c(0.055, 0.055, 0.055), c(1e9, 1e9), 90),
                f("AMG 714 300 mg + 3 g", c(0.005, 3, 0.005), c(14, 84), 84, "amg714", 300, 70))
    })
  })
  output$p_trial <- renderPlot({
    ggplot(trial(), aes(time, VHCD, colour = arm)) + geom_line() + labs(x = "Day", y = "VH:CrD", colour = NULL) +
      scale_colour_manual(values = arm_cols) + theme(legend.position = "bottom")
  })
  output$trial_tab <- renderTable({
    trial() %>% group_by(arm) %>% summarise(`VH:CrD start` = round(first(VHCD), 2), `VH:CrD end` = round(last(VHCD), 2),
                                            `IEL end` = round(last(IEL), 1), `Anti-tTG fold` = round(last(ATTG) / first(ATTG), 2))
  })
  output$fit_tab <- renderTable({ if (is.null(FIT)) data.frame(note = "cd_fit.csv not found") else FIT })
  output$cal_tab <- renderTable({ if (is.null(CAL)) data.frame(note = "run cd_validation.R") else CAL[, c("id", "check", "model", "target", "result")] })
}

shinyApp(ui, server)
