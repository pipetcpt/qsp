## Chronic gastritis (H. pylori) QSP model v2 — Shiny dashboard
## 만성 위염 QSP 모델 v2 — Shiny 대시보드
## Sources cgast_mrgsolve_model.R so the app and the validated model cannot diverge.
## Run: shiny::runApp("cgast_shiny_app.R")  (working directory = chronic-gastritis/)

suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr)
})
app_dir <- if (file.exists("cgast_mrgsolve_model.R")) "." else "chronic-gastritis"
source(file.path(app_dir, "cgast_mrgsolve_model.R"))

## custom regimen builder
build_reg <- function(i) {
  reg <- list(days = as.numeric(i$days))
  if (i$acid == "vpz") reg$vpz <- list(dose = 20, ii = 0.5)
  if (i$acid %in% names(PPI_POTENCY)) reg$ppi <- list(drug = i$acid, dose = as.numeric(i$ppi_dose), ii = 0.5)
  if ("amx" %in% i$abx) reg$amx <- list(dose = 1000, ii = if (i$amx_tid) 1/3 else 0.5)
  if ("clr" %in% i$abx) reg$clr <- list(dose = 500, ii = 0.5)
  if ("mtz" %in% i$abx) reg$mtz <- list(dose = 400, ii = 0.25)
  if ("tet" %in% i$abx) reg$tet <- list(dose = 500, ii = 0.25)
  if ("bis" %in% i$abx) reg$bis <- list(dose = 220, ii = 0.5)
  reg
}
geno_freq <- list(western = c(0.70, 0.27, 0.03), eastasian = c(0.35, 0.47, 0.18))
th <- theme_bw(base_size = 13)

ui <- fluidPage(
  titlePanel("Chronic H. pylori gastritis — QSP model v2 (validated 2026-12-14)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient · 환자"),
      sliderInput("age", "Current age (y)", 20, 80, 50),
      sliderInput("ainf", "Age at infection (y)", 1, 30, 5),
      sliderInput("etaa", "Atrophy propensity (x typical)", 0.2, 4, 1, step = 0.1),
      selectInput("geno", "CYP2C19 genotype", c("homEM" = 1, "hetEM" = 2, "PM" = 3)),
      checkboxInput("resc", "Clarithromycin-resistant strain", FALSE),
      checkboxInput("resm", "Metronidazole-resistant strain", FALSE),
      sliderInput("etak", "Individual kill multiplier (tolerance)", 0.3, 3, 1, step = 0.05),
      sliderInput("hrisk", "Cancer-risk multiplier (family history, smoking)", 0.5, 4, 1, step = 0.1),
      h4("Regimen · 제균요법"),
      selectInput("preset", "Preset", c("Custom" = "custom", names(cgast_regimens)),
                  selected = names(cgast_regimens)[1]),
      conditionalPanel("input.preset == 'custom'",
        selectInput("acid", "Acid blocker", c("None" = "none", "Vonoprazan 20 mg bid" = "vpz",
                    "Omeprazole" = "omeprazole", "Esomeprazole" = "esomeprazole",
                    "Lansoprazole" = "lansoprazole", "Rabeprazole" = "rabeprazole", "Pantoprazole" = "pantoprazole")),
        numericInput("ppi_dose", "PPI dose (mg bid)", 20, 5, 80),
        checkboxGroupInput("abx", "Drugs", c("Amoxicillin 1 g" = "amx", "Clarithromycin 500 mg bid" = "clr",
                           "Metronidazole 400 mg qid" = "mtz", "Tetracycline 500 mg qid" = "tet",
                           "Bismuth 220 mg bid" = "bis"), selected = c("amx", "clr")),
        checkboxInput("amx_tid", "Amoxicillin tid (else bid)", FALSE),
        selectInput("days", "Duration (d)", c(7, 10, 14), selected = 14)),
      h4("Population · 인구집단"),
      selectInput("region", "Region (CYP2C19 mix)", c("Western" = "western", "East Asian" = "eastasian")),
      sliderInput("pclr", "Primary CLR resistance (%)", 0, 60, 20),
      sliderInput("pmtz", "Primary MTZ resistance (%)", 0, 80, 35)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), verbatimTextOutput("summary_txt"), plotOutput("p_profile", height = 380)),
        tabPanel("2 PK", br(), plotOutput("p_pk", height = 380), plotOutput("p_acid", height = 300)),
        tabPanel("3 PD", br(), plotOutput("p_load", height = 330), plotOutput("p_inflam", height = 300)),
        tabPanel("4 Clinical endpoints", br(), verbatimTextOutput("endpoint_txt"), plotOutput("p_cancer", height = 360)),
        tabPanel("5 Scenario comparison", br(), actionButton("run_scen", "Run all preset regimens"),
                 plotOutput("p_scen", height = 380), tableOutput("t_scen")),
        tabPanel("6 Biomarkers", br(), plotOutput("p_bio", height = 420)),
        tabPanel("7 Age at eradication", br(), actionButton("run_prev", "Run cancer-prevention analysis"),
                 plotOutput("p_prev", height = 380), tableOutput("t_prev")),
        tabPanel("8 Validation", br(), p("Calibration (fitted) and held-out test anchors; see cgast_validation_report.md."),
                 tableOutput("t_valid"))
      )
    )
  )
)

server <- function(input, output, session) {
  reg <- reactive({ if (input$preset == "custom") build_reg(input) else cgast_regimens[[input$preset]] })
  pars <- reactive(list(GENO = as.numeric(input$geno), RESC = as.numeric(input$resc), RESM = as.numeric(input$resm),
                        ETAK = input$etak, ETAA = input$etaa, HRISK = input$hrisk))
  ## natural history of this patient up to current age
  nat <- reactive({
    validate(need(input$age > input$ainf, "Current age must exceed age at infection"))
    m <- param(cgast_mod, pars())
    cgast_natural(tibble(ID = 1), ages = seq(input$ainf, input$age, length.out = 60), a_inf = input$ainf, mod = m)
  })
  state_now <- reactive({ n <- nat(); n[nrow(n), ] })
  ## treatment course from the patient's current state (fast states at the infected fixed point)
  tx <- reactive({
    r <- reg(); validate(need(length(r) > 1, "No drug selected"))
    s <- state_now()
    cgast_sim(r, end = max(r$days + 42, 60), delta = 1/24, par = pars(),
              init_state = list(ATR0 = s$ATR, IM0 = s$IM))
  })
  cured <- reactive({ o <- tx(); tail(o$LOAD10, 1) < 0 })
  pop_cure <- reactive({
    r <- reg(); validate(need(length(r) > 1, "No drug selected"))
    tb <- cgast_cure_table(r)
    g <- geno_freq[[input$region]]
    list(all = cgast_cure_prob(tb, g, input$pclr / 100, input$pmtz / 100),
         byC = cgast_cure_prob(tb, g, input$pclr / 100, input$pmtz / 100, by = "RESC"),
         byG = cgast_cure_prob(tb, g, input$pclr / 100, input$pmtz / 100, by = "GENO"))
  })
  ## long-term: eradicated now vs persistent infection
  lt <- reactive({
    p <- tibble(ID = 1:2, ETAA = input$etaa, HRISK = input$hrisk, cured = c(1, 0))
    cgast_longterm(p, age_tx = input$age, fu = 20, a_inf = input$ainf, grid = seq(0, 20, 0.25)) %>%
      mutate(arm = ifelse(ID == 1, "Eradicated now", "Persistent infection"))
  })

  output$summary_txt <- renderText({
    s <- state_now()
    sprintf(paste0("Age %d, infected since %d. Corpus glands: normal %.0f %%, atrophic %.0f %%, metaplastic %.0f %%.\n",
                   "Serum PG I %.0f ng/mL, PG II %.1f, PG I/II %.2f (PG-test %s); gastrin %.0f pg/mL.\n",
                   "Lifetime-to-date cumulative gastric-cancer probability %.2f %%."),
            input$age, input$ainf, 100 * (1 - s$ATR - s$IM), 100 * s$ATR, 100 * s$IM, s$PG1, s$PG2, s$PGR,
            ifelse(s$PGPOS == 1, "positive", "negative"), s$GAS, 100 * s$PCAN)
  })
  output$p_profile <- renderPlot({
    nat() %>% select(AGE, Atrophic = ATR, Metaplastic = IM, `Chronic inflammation` = CHR) %>%
      pivot_longer(-AGE) %>% ggplot(aes(AGE, value, colour = name)) + geom_line(linewidth = 1.1) +
      labs(x = "Age (y)", y = "Fraction / activity (0-1)", colour = NULL, title = "Untreated natural history") + th
  })
  output$p_pk <- renderPlot({
    o <- tx() %>% filter(time <= reg()$days + 1)
    o %>% select(time, Amoxicillin = CAMX, Clarithromycin = CCLR, Metronidazole = CMTZ, Tetracycline = CTET,
                 `PPI (omeprazole-eq)` = CPPI, `Vonoprazan (ug/L /10)` = CVPZ) %>%
      mutate(`Vonoprazan (ug/L /10)` = `Vonoprazan (ug/L /10)` / 10) %>%
      pivot_longer(-time) %>% group_by(name) %>% filter(max(value) > 0) %>% ungroup() %>%
      ggplot(aes(time, value)) + geom_line(colour = "#1565C0") + facet_wrap(~name, scales = "free_y") +
      labs(x = "Day", y = "Plasma concentration (mg/L)", title = "Plasma PK") + th
  })
  output$p_acid <- renderPlot({
    tx() %>% filter(time <= reg()$days + 7) %>% mutate(PUMP = PUMP) %>%
      select(time, `Active pumps` = PUMP, `pH>4 holding time` = HTR4) %>% pivot_longer(-time) %>%
      ggplot(aes(time, value, colour = name)) + geom_line(linewidth = 1) + ylim(0, 1) +
      labs(x = "Day", y = "Fraction", colour = NULL, title = "Acid suppression") + th
  })
  output$p_load <- renderPlot({
    tx() %>% mutate(LOAD10 = pmax(LOAD10, -8)) %>% ggplot(aes(time, LOAD10)) + geom_line(linewidth = 1.1, colour = "#2E7D32") +
      geom_hline(yintercept = 0, linetype = 2, colour = "red") + geom_hline(yintercept = 4, linetype = 3) +
      annotate("text", x = 2, y = 0.5, label = "1 CFU: extinction", hjust = 0, colour = "red") +
      annotate("text", x = 2, y = 4.5, label = "UBT detection", hjust = 0) +
      labs(x = "Day", y = "log10 CFU per stomach", title = sprintf("H. pylori load — %s", ifelse(cured(), "CURED", "NOT cured"))) + th
  })
  output$p_inflam <- renderPlot({
    tx() %>% select(time, `Neutrophilic activity` = ACT, `Mononuclear (chronic)` = CHR) %>% pivot_longer(-time) %>%
      ggplot(aes(time, value, colour = name)) + geom_line(linewidth = 1) +
      labs(x = "Day", y = "Activity (0-1)", colour = NULL, title = "Mucosal inflammation") + th
  })
  output$endpoint_txt <- renderText({
    pc <- pop_cure(); l <- lt(); e <- l %>% filter(fu == max(fu))
    sprintf(paste0("This patient: %s at test of cure (4 weeks after therapy).\n",
                   "Population cure (%s, CLR-R %d %%, MTZ-R %d %%): %.1f %% (CLR-S %.1f %%, CLR-R %.1f %%).\n",
                   "By CYP2C19: homEM %.1f %%, hetEM %.1f %%, PM %.1f %%.\n",
                   "20-y gastric-cancer risk from age %d: eradicated %.2f %% vs persistent %.2f %% (RR %.2f)."),
            ifelse(cured(), "cured", "not cured"), input$region, input$pclr, input$pmtz, 100 * pc$all,
            100 * pc$byC[1], 100 * pc$byC[2], 100 * pc$byG[1], 100 * pc$byG[2], 100 * pc$byG[3], input$age,
            100 * e$pcan_fu[e$ID == 1], 100 * e$pcan_fu[e$ID == 2], e$pcan_fu[e$ID == 1] / e$pcan_fu[e$ID == 2])
  })
  output$p_cancer <- renderPlot({
    lt() %>% ggplot(aes(fu, 100 * pcan_fu, colour = arm)) + geom_line(linewidth = 1.2) +
      labs(x = "Years after decision", y = "Cumulative gastric cancer (%)", colour = NULL) + th
  })
  scen <- eventReactive(input$run_scen, {
    g <- geno_freq[[input$region]]
    bind_rows(lapply(names(cgast_regimens), function(nm) {
      tb <- cgast_cure_table(cgast_regimens[[nm]])
      b <- cgast_cure_prob(tb, g, input$pclr / 100, input$pmtz / 100, by = "RESC")
      tibble(Regimen = nm, `Cure %` = 100 * cgast_cure_prob(tb, g, input$pclr / 100, input$pmtz / 100),
             `CLR-S %` = 100 * b[1], `CLR-R %` = 100 * b[2])
    }))
  })
  output$p_scen <- renderPlot({
    scen() %>% ggplot(aes(reorder(Regimen, `Cure %`), `Cure %`)) + geom_col(fill = "#00796B") + coord_flip() +
      geom_hline(yintercept = 90, linetype = 2) + labs(x = NULL, y = "Population cure (%)") + th
  })
  output$t_scen <- renderTable(scen(), digits = 1)
  output$p_bio <- renderPlot({
    s <- state_now()
    a <- cgast_sim(NULL, end = 730, delta = 5, par = pars(), init_state = list(ATR0 = s$ATR, IM0 = s$IM))
    b <- cgast_sim(NULL, end = 730, delta = 5, par = pars(), init_state = list(ATR0 = s$ATR, IM0 = s$IM, LH0 = -40))
    bind_rows(mutate(a, arm = "Persistent infection"), mutate(b, arm = "Eradicated at day 0")) %>%
      select(time, arm, `PG I (ng/mL)` = PG1, `PG II (ng/mL)` = PG2, `PG I/II` = PGR, `Gastrin (pg/mL)` = GAS) %>%
      pivot_longer(-c(time, arm)) %>% ggplot(aes(time / 30.44, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + labs(x = "Months", y = NULL, colour = NULL,
      caption = "Hp-negative reference (Ohkusa 2004): PG I 52.6, PG II 9.2, ratio 6.0, gastrin 53.5") + th
  })
  prev <- eventReactive(input$run_prev, {
    hp <- cgast_hostpop(300) %>% mutate(HRISK = input$hrisk)
    bind_rows(lapply(c(20, 30, 40, 50, 60, 70), function(a) {
      r1 <- cgast_longterm(mutate(hp, cured = 1), age_tx = a, fu = 85 - a, a_inf = input$ainf)
      r0 <- cgast_longterm(mutate(hp, cured = 0), age_tx = a, fu = 85 - a, a_inf = input$ainf)
      tibble(`Age at eradication` = a, `Risk to 85, eradicated %` = 100 * mean(r1$pcan_fu[r1$fu > 0]),
             `Risk to 85, persistent %` = 100 * mean(r0$pcan_fu[r0$fu > 0]))
    })) %>% mutate(`Relative risk` = `Risk to 85, eradicated %` / `Risk to 85, persistent %`)
  })
  output$p_prev <- renderPlot({
    prev() %>% ggplot(aes(`Age at eradication`, `Relative risk`)) + geom_line(linewidth = 1.2) + geom_point(size = 3) +
      ylim(0, 1) + labs(y = "Relative risk of gastric cancer to age 85", title = "Earlier eradication prevents more cancer") + th
  })
  output$t_prev <- renderTable(prev(), digits = 2)
  output$t_valid <- renderTable({
    f <- file.path(app_dir, "cgast_validation_anchors.csv")
    validate(need(file.exists(f), "Run cgast_validate.R first")); read.csv(f, check.names = FALSE)
  })
}

shinyApp(ui, server)
