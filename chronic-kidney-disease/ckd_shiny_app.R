## =============================================================================
##  CKD QSP dashboard (v2)
##  Sources ckd_mrgsolve_model.R, so the app and the validated model are the
##  same code (v1 carried its own copy of the equations).
##      Rscript -e 'shiny::runApp("ckd_shiny_app.R")'
##  Tabs: 1 환자 프로파일 · 2 PK · 3 신장 PD · 4 임상 엔드포인트 ·
##        5 시나리오 비교 · 6 바이오마커 (CKD-MBD) · 7 빈혈 치료 · 8 임상시험 검증
## =============================================================================
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr); library(mrgsolve)
})

app_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("ckd_code")) source(file.path(app_dir, "ckd_mrgsolve_model.R"), local = FALSE)
if (!exists("trial_arm")) source(file.path(app_dir, "ckd_trials.R"), local = FALSE)

BASE <- ckd_build()
COLS <- c("#4C72B0", "#DD8452", "#55A868", "#C44E52", "#8172B3", "#937860", "#DA8BC3")
theme_set(theme_bw(base_size = 12))

drug_ui <- function(id, label, choices, selected = 0) {
  selectInput(id, label, choices = choices, selected = selected)
}

ui <- navbarPage(
  "CKD QSP v2",
  header = fluidRow(column(12,
    wellPanel(fluidRow(
      column(2, numericInput("egfr", "Untreated eGFR (mL/min/1.73m²)", 50, 15, 90, 1)),
      column(2, numericInput("uacr", "Untreated UACR (mg/g)", 1700, 30, 5000, 10)),
      column(2, numericInput("sbp", "Untreated SBP (mmHg)", 145, 110, 190, 1)),
      column(2, checkboxInput("dm", "Type 2 diabetes", TRUE)),
      column(2, sliderInput("years", "Horizon (years)", 1, 10, 5, 1)),
      column(2, actionButton("go", "Run", class = "btn-primary"))
    ),
    fluidRow(
      column(2, drug_ui("ram", "Ramipril (mg/d)", c(0, 2.5, 5, 10), 10)),
      column(2, drug_ui("los", "Losartan (mg/d)", c(0, 50, 100), 0)),
      column(2, drug_ui("dap", "Dapagliflozin (mg/d)", c(0, 5, 10), 10)),
      column(2, drug_ui("fin", "Finerenone (mg/d)", c(0, 10, 20, 40), 0)),
      column(2, sliderInput("pb", "Phosphate binder (fraction)", 0, 0.5, 0, 0.05)),
      column(2, numericInput("epocap", "Renal EPO capacity (×)", 1, 0.2, 1.5, 0.1))
    )))),
  tabPanel("1 환자 프로파일 Patient",
    fluidRow(column(5, h4("Equilibrated baseline"), tableOutput("t_profile")),
             column(7, h4("eGFR / UACR heat-map position (KDIGO)"), plotOutput("p_kdigo", height = 380)))),
  tabPanel("2 PK",
    fluidRow(column(12, plotOutput("p_pk", height = 420))),
    fluidRow(column(12, plotOutput("p_occ", height = 300)))),
  tabPanel("3 신장 PD Kidney",
    fluidRow(column(6, plotOutput("p_egfr", height = 330)), column(6, plotOutput("p_uacr", height = 330))),
    fluidRow(column(6, plotOutput("p_hemo", height = 330)), column(6, plotOutput("p_infl", height = 330)))),
  tabPanel("4 임상 엔드포인트 Endpoints",
    fluidRow(column(6, plotOutput("p_endpoint", height = 360)), column(6, tableOutput("t_endpoint"))),
    fluidRow(column(6, plotOutput("p_bp", height = 300)), column(6, plotOutput("p_k", height = 300)))),
  tabPanel("5 시나리오 비교 Scenarios",
    fluidRow(column(12, plotOutput("p_scen", height = 420))),
    fluidRow(column(12, tableOutput("t_scen")))),
  tabPanel("6 바이오마커 CKD-MBD",
    fluidRow(column(6, plotOutput("p_mbd", height = 380)), column(6, plotOutput("p_xs", height = 380))),
    fluidRow(column(6, plotOutput("p_cac", height = 280)), column(6, plotOutput("p_lvmi", height = 280)))),
  tabPanel("7 빈혈 치료 Anemia",
    fluidRow(column(3, selectInput("anemia_tx", "Anemia therapy", c("None", "Epoetin alfa SC", "Roxadustat"))),
             column(3, numericInput("epo_dose", "Epoetin IU per dose (3×/week)", 4000, 0, 20000, 500)),
             column(3, numericInput("rox_dose", "Roxadustat mg per dose (3×/week)", 70, 0, 200, 10)),
             column(3, sliderInput("an_weeks", "Weeks", 4, 52, 24, 4))),
    fluidRow(column(6, plotOutput("p_hb", height = 340)), column(6, plotOutput("p_epo", height = 340)))),
  tabPanel("8 임상시험 검증 Trials",
    p("Virtual DKD patient after a 180-day ramipril run-in, randomised to placebo or the drug; ",
      "the model's acute dip, chronic slope, UACR and K effects against the trial values it was calibrated to."),
    fluidRow(column(6, plotOutput("p_trial", height = 380)), column(6, tableOutput("t_trial"))))
)

server <- function(input, output, session) {
  mod <- reactive({
    input$go
    isolate(ckd_equilibrate(ckd_patient(param(BASE, EPOcap = input$epocap), egfr = input$egfr,
                                        uacr = input$uacr, sbp = input$sbp, dm = as.numeric(input$dm),
                                        epocap = input$epocap)))
  })
  drugs <- reactive({
    input$go
    isolate(list(ramipril = list(amt = as.numeric(input$ram)), losartan = list(amt = as.numeric(input$los)),
                 dapagliflozin = list(amt = as.numeric(input$dap)), finerenone = list(amt = as.numeric(input$fin))))
  })
  sim <- reactive({
    ckd_sim(mod(), drugs(), end = isolate(input$years) * 365, delta = 1, PB = isolate(input$pb)) %>%
      mutate(year = time / 365)
  })
  nat <- reactive({
    ckd_sim(mod(), list(), end = isolate(input$years) * 365, delta = 7) %>% mutate(year = time / 365)
  })
  both <- reactive(bind_rows(sim() %>% mutate(arm = "Selected regimen"),
                             nat() %>% mutate(arm = "Untreated")))

  output$t_profile <- renderTable({
    x <- as.list(init(mod()))
    data.frame(Quantity = c("Nephron fraction", "SNGFR (× normal)", "eGFR", "UACR (mg/g)", "SBP", "K (mmol/L)",
                            "Fibrosis fraction", "Phosphate", "FGF23 (RU/mL)", "PTH (pg/mL)", "Calcitriol",
                            "EPO (mIU/mL)", "Hepcidin", "Hb (g/dL)", "LVMI (g/m²)"),
               Value = c(x$N, x$H, 100 * x$N * x$H, x$UACR, x$SBP, x$K, x$FIB, x$PHOS, x$FGF23, x$PTH, x$CALC,
                         x$EPO, x$HEPC, x$HB, x$LVMI))
  }, digits = 2)

  output$p_kdigo <- renderPlot({
    s <- sim()[seq(1, nrow(sim()), by = 30), ]
    gb <- data.frame(g0 = c(90, 60, 45, 30, 15, 0), g1 = c(120, 90, 60, 45, 30, 15))
    ab <- data.frame(a0 = c(3, 30, 300), a1 = c(30, 300, 5000))
    grid <- merge(gb, ab)
    risk <- with(grid, (g1 <= 60) + (g1 <= 45) + (g1 <= 30) + (a0 >= 30) + (a0 >= 300))
    grid$risk <- factor(c("low", "moderate", "high", "very high")[pmin(risk, 3) + 1],
                        levels = c("low", "moderate", "high", "very high"))
    ggplot() + geom_rect(data = grid, aes(xmin = a0, xmax = a1, ymin = g0, ymax = g1, fill = risk), alpha = 0.5) +
      scale_fill_manual(values = c("#9BD39B", "#F5E663", "#F5A35C", "#E35B5B"), drop = FALSE) +
      geom_path(data = s, aes(UACR, eGFRo), linewidth = 1) +
      geom_point(data = s[1, ], aes(UACR, eGFRo), size = 3) +
      scale_x_log10(limits = c(3, 5000)) + labs(x = "UACR (mg/g)", y = "eGFR", fill = "KDIGO risk")
  })

  output$p_pk <- renderPlot({
    s <- sim() %>% filter(time <= 7)
    reg <- ckd_regimen(drugs(), end = 8)
    hr <- if (is.null(reg)) s else ckd_sim(mod(), drugs(), end = 7, delta = 1 / 48)
    hr %>% select(time, `Ramiprilat (ng/mL)` = Cram_ngmL, `EXP3174 (ng/mL)` = Cexp_ngmL,
                  `Finerenone (ng/mL)` = Cfin_ngmL, `Dapagliflozin (ng/mL)` = Cdap_ngmL) %>%
      pivot_longer(-time) %>%
      ggplot(aes(time * 24, value)) + geom_line(colour = COLS[1]) + facet_wrap(~name, scales = "free_y") +
      labs(x = "Hours since first dose", y = NULL, title = "Plasma concentrations, first week")
  })
  output$p_occ <- renderPlot({
    ckd_sim(mod(), drugs(), end = 7, delta = 1 / 48) %>%
      select(time, `ACE inhibition` = ACEinh, `AT1 blockade` = AT1blk, `MR blockade` = MRblk,
             `SGLT2 inhibition` = SGLT2inh) %>% pivot_longer(-time) %>%
      ggplot(aes(time * 24, value, colour = name)) + geom_line() + ylim(0, 1) +
      scale_colour_manual(values = COLS) + labs(x = "Hours", y = "Fractional effect", colour = NULL)
  })

  output$p_egfr <- renderPlot({
    ggplot(both(), aes(year, eGFRo, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(60, 45, 30, 15), linetype = 3) + scale_colour_manual(values = COLS) +
      labs(x = "Year", y = "eGFR (mL/min/1.73m²)", colour = NULL, title = "eGFR: acute dip then chronic slope")
  })
  output$p_uacr <- renderPlot({
    ggplot(both(), aes(year, UACR, colour = arm)) + geom_line(linewidth = 1) + scale_y_log10() +
      scale_colour_manual(values = COLS) + labs(x = "Year", y = "UACR (mg/g)", colour = NULL)
  })
  output$p_hemo <- renderPlot({
    both() %>% select(year, arm, `Nephron fraction` = N, `SNGFR (× normal)` = H, `AT1 signal` = AT1sig) %>%
      pivot_longer(-c(year, arm)) %>%
      ggplot(aes(year, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = COLS) + labs(x = "Year", y = NULL, colour = NULL)
  })
  output$p_infl <- renderPlot({
    both() %>% select(year, arm, Macrophage = MAC, `TGF-β` = TGFB, Fibrosis = FIB) %>%
      pivot_longer(-c(year, arm)) %>%
      ggplot(aes(year, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = COLS) + labs(x = "Year", y = NULL, colour = NULL)
  })

  endpoints <- reactive({
    f <- function(d) {
      e0 <- d$eGFRo[1]
      t40 <- d$year[which(d$eGFRo <= 0.6 * e0)[1]]; t57 <- d$year[which(d$eGFRo <= 0.43 * e0)[1]]
      tk <- d$year[which(d$eGFRo < 15)[1]]
      c(`Years to 40 % eGFR decline` = t40, `Years to 57 % decline (≈ doubling of creatinine)` = t57,
        `Years to eGFR < 15` = tk)
    }
    data.frame(Endpoint = names(f(sim())), `Selected regimen` = f(sim()), Untreated = f(nat()),
               check.names = FALSE)
  })
  output$t_endpoint <- renderTable(endpoints(), na = "> horizon", digits = 1)
  output$p_endpoint <- renderPlot({
    ggplot(both(), aes(year, 100 * eGFRo / eGFRo[1], colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(60, 43), linetype = 2) +
      annotate("text", x = 0.2, y = c(62, 45), label = c("−40 %", "−57 %"), hjust = 0) +
      scale_colour_manual(values = COLS) + labs(x = "Year", y = "eGFR (% of baseline)", colour = NULL)
  })
  output$p_bp <- renderPlot({
    ggplot(both(), aes(year, SBP, colour = arm)) + geom_line() + scale_colour_manual(values = COLS) +
      labs(x = "Year", y = "SBP (mmHg)", colour = NULL)
  })
  output$p_k <- renderPlot({
    ggplot(both(), aes(year, K, colour = arm)) + geom_line() + geom_hline(yintercept = 5.5, linetype = 2) +
      scale_colour_manual(values = COLS) + labs(x = "Year", y = "Serum K (mmol/L)", colour = NULL)
  })

  scen <- reactive({
    input$go
    ckd_run_all(mod(), years = isolate(input$years))
  })
  output$p_scen <- renderPlot({
    ggplot(scen(), aes(time / 365, eGFRo, colour = scenario)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 15, linetype = 2) + scale_colour_manual(values = COLS) +
      labs(x = "Year", y = "eGFR", colour = NULL) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 3))
  })
  output$t_scen <- renderTable(ckd_summary(scen()), na = "—")

  output$p_mbd <- renderPlot({
    both() %>% select(year, arm, `Phosphate (mg/dL)` = PHOS, `FGF23 (RU/mL)` = FGF23, `PTH (pg/mL)` = PTH,
                      `Calcitriol (pg/mL)` = CALC, `Klotho (rel.)` = KL) %>%
      pivot_longer(-c(year, arm)) %>%
      ggplot(aes(year, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = COLS) + labs(x = "Year", y = NULL, colour = NULL)
  })
  output$p_xs <- renderPlot({
    d <- nat()
    d %>% select(eGFRo, FGF23, PTH, CALC, PHOS) %>%
      mutate(across(-eGFRo, ~ .x / first(.x))) %>% pivot_longer(-eGFRo) %>%
      ggplot(aes(eGFRo, value, colour = name)) + geom_line(linewidth = 1) + scale_x_reverse() +
      scale_colour_manual(values = COLS) +
      labs(x = "eGFR (untreated course)", y = "Fold change from baseline", colour = NULL,
           title = "FGF23 rises first, phosphate last (Isakova 2011)")
  })
  output$p_cac <- renderPlot({
    ggplot(both(), aes(year, VC, colour = arm)) + geom_line() + scale_colour_manual(values = COLS) +
      labs(x = "Year", y = "CAC accrued (AU)", colour = NULL)
  })
  output$p_lvmi <- renderPlot({
    ggplot(both(), aes(year, LVMI, colour = arm)) + geom_line() + scale_colour_manual(values = COLS) +
      labs(x = "Year", y = "LV mass index (g/m²)", colour = NULL)
  })

  anemia <- reactive({
    w <- input$an_weeks
    ii <- 7 / 3
    d <- switch(input$anemia_tx,
                "Epoetin alfa SC" = list(epoetin = list(amt = input$epo_dose, ii = ii)),
                "Roxadustat" = list(roxadustat = list(amt = input$rox_dose, ii = ii)),
                list())
    bind_rows(ckd_sim(mod(), c(drugs(), d), end = w * 7, delta = 1 / 4) %>% mutate(arm = input$anemia_tx),
              ckd_sim(mod(), drugs(), end = w * 7, delta = 1 / 4) %>% mutate(arm = "No anemia therapy"))
  })
  output$p_hb <- renderPlot({
    ggplot(anemia(), aes(time / 7, HB, colour = arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(10, 11.5), linetype = 2) + scale_colour_manual(values = COLS) +
      labs(x = "Week", y = "Hb (g/dL)", colour = NULL)
  })
  output$p_epo <- renderPlot({
    anemia() %>% select(time, arm, `EPO (mIU/mL)` = EPO, `Hepcidin (ng/mL)` = HEPC) %>%
      pivot_longer(-c(time, arm)) %>%
      ggplot(aes(time / 7, value, colour = arm)) + geom_line() + facet_wrap(~name, scales = "free_y") +
      scale_colour_manual(values = COLS) + labs(x = "Week", y = NULL, colour = NULL)
  })

  trial <- reactive({
    m <- ckd_trial_patient(BASE, egfr = 50, uacr = 1700, sbp = 145, dm = 1)
    dap <- trial_metrics(m, "dapagliflozin", 10, years = 2.6, acute_day = 14, chronic_from = 14)
    fin <- trial_metrics(m, "finerenone", 20, years = 2.6, acute_day = 120, chronic_from = 120)
    list(dap = dap, fin = fin)
  })
  output$t_trial <- renderTable({
    t <- trial()
    data.frame(
      Quantity = c("DAPA-CKD acute dip (wk 2)", "DAPA-CKD chronic slope diff", "DAPA-CKD UACR ratio (T2D)",
                   "FIDELIO acute dip (mo 4)", "FIDELIO chronic slope diff", "FIDELIO UACR ratio (mo 4)",
                   "FIDELIO ΔK (mo 4)", "Placebo chronic slope (on ramipril)"),
      Trial = c(-2.61, 2.26, 0.649, -2.45, 1.31, 0.69, 0.23, -3.97),
      Model = c(t$dap$acute, t$dap$slope_diff, t$dap$uacr_ratio, t$fin$acute, t$fin$slope_diff,
                t$fin$uacr_ratio, t$fin$dK, t$fin$slope_pl))
  }, digits = 2)
  output$p_trial <- renderPlot({
    t <- trial()
    bind_rows(t$dap$pl %>% mutate(arm = "Placebo"), t$dap$tx %>% mutate(arm = "Dapagliflozin 10 mg"),
              t$fin$tx %>% mutate(arm = "Finerenone 20 mg")) %>%
      filter(tday >= -30) %>%
      ggplot(aes(tday / 365, eGFRo, colour = arm)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = COLS) + labs(x = "Years since randomisation", y = "eGFR", colour = NULL)
  })
}

shinyApp(ui, server)
