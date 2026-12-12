# =============================================================================
#  aa_shiny_app.R — Aplastic anemia QSP dashboard (v2)
#  재생불량성 빈혈 QSP 대시보드
#
#  Tabs
#    1  Patient profile       환자 프로파일 (presenting counts, severity)
#    2  Pharmacokinetics      약동학 (ATG, cyclosporine, eltrombopag, danazol)
#    3  Immunity & stem cells 면역·조혈모세포 (effector/Treg/IFN-γ, HSC, KILL vs r)
#    4  Blood counts          혈구 수치 (Hgb, ANC, platelets, reticulocytes)
#    5  Response & survival   반응·생존 (CR/PR, transfusion independence, survival)
#    6  Scenario comparison   시나리오 비교 (the 17-scenario library)
#    7  Virtual trial         가상 임상시험 (RACE-style arms in a virtual cohort)
#    8  Model notes           모델 설명 · 가정 · 한계
#
#  Run with:  shiny::runApp("aplastic-anemia/aa_shiny_app.R")
#  The app sources aa_sim.R, so it runs the same compiled model as the
#  validation suite - there is no second copy of the equations.
# =============================================================================

library(shiny)
library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

AA_DIR <- if (dir.exists("aplastic-anemia")) "aplastic-anemia" else "."
source(file.path(AA_DIR, "aa_sim.R"), local = TRUE)
invisible(aa_model())

THEME <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold"))

sev_label <- function(anc, plt, arc) {
  if (anc < 0.2) return("Very severe (VSAA)")
  if (anc < 0.5 && (plt < 20 || arc < 20)) return("Severe (SAA)")
  "Non-severe (nSAA)"
}

REGIMENS <- c("Supportive care only" = "S01",
              "Horse ATG alone" = "S03",
              "Horse ATG + cyclosporine" = "S04",
              "Horse ATG + cyclosporine, 18-month taper" = "S05",
              "Rabbit ATG + cyclosporine" = "S06",
              "hATG + cyclosporine + eltrombopag (day 14)" = "S07",
              "hATG + cyclosporine + eltrombopag (day 1)" = "S08",
              "Eltrombopag monotherapy" = "S09",
              "Danazol" = "S10",
              "Cyclosporine alone" = "S11",
              "East Asian, eltrombopag 75 mg" = "S15",
              "IST + eltrombopag + danazol" = "S16")

ui <- fluidPage(
  titlePanel("Acquired aplastic anemia — QSP simulator (v2)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("age", "Age (y)", 10, 80, 30),
      sliderInput("wt", "Weight (kg)", 35, 110, 70),
      sliderInput("hsc", "Stem-cell pool at presentation (% of normal)", 2, 40, 13.5, step = 0.5),
      sliderInput("teff", "Immune activity (1 = average untreated SAA)", 0.3, 1.5, 1.0, step = 0.05),
      sliderInput("rself", "Stem-cell reserve: self-renewal rate (1/day)",
                  0.001, 0.012, 0.0045, step = 0.0005),
      sliderInput("krd", "Treg reconstitution rate (1/day)", 0.004, 0.06, 0.02, step = 0.002),
      checkboxInput("support", "Modern transfusion and antimicrobial support", TRUE),
      hr(),
      h4("Treatment"),
      selectInput("reg", "Regimen", REGIMENS, selected = "S07"),
      sliderInput("years", "Horizon (years)", 1, 8, 3),
      hr(),
      helpText("Every panel is produced by the compiled mrgsolve model in",
               tags$code("aa_mrgsolve_model.R"), "through", tags$code("aa_sim.R"), ".")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 Patient profile",
                 h4("Presenting state (an exact steady state of the model)"),
                 tableOutput("profile"),
                 plotOutput("profile_plot", height = 300),
                 helpText("Severity follows the Camitta criteria. The transfusion controller holds",
                          "haemoglobin near 7.5 g/dL and platelets near 10 x10^9/L, so a response",
                          "means the patient's own marrow has taken over.")),
        tabPanel("2 Pharmacokinetics",
                 plotOutput("pk_plot", height = 520),
                 tableOutput("pk_table")),
        tabPanel("3 Immunity & stem cells",
                 plotOutput("imm_plot", height = 330),
                 plotOutput("hsc_plot", height = 300),
                 helpText("The marrow settles at HSC* = 100 x (1 - KILL/r).",
                          "Immunosuppression lowers KILL; eltrombopag and danazol raise r.")),
        tabPanel("4 Blood counts",
                 plotOutput("counts_plot", height = 520),
                 tableOutput("counts_table")),
        tabPanel("5 Response & survival",
                 plotOutput("resp_plot", height = 300),
                 plotOutput("surv_plot", height = 280),
                 tableOutput("resp_table")),
        tabPanel("6 Scenario comparison",
                 checkboxGroupInput("cmp", "Scenarios",
                                    choices = REGIMENS,
                                    selected = c("S01", "S04", "S07"), inline = TRUE),
                 plotOutput("cmp_plot", height = 520)),
        tabPanel("7 Virtual trial",
                 fluidRow(
                   column(4, sliderInput("n", "Virtual patients per arm", 20, 150, 40, step = 10)),
                   column(4, selectInput("armA", "Arm A", REGIMENS, selected = "S04")),
                   column(4, selectInput("armB", "Arm B", REGIMENS, selected = "S07"))),
                 actionButton("run_trial", "Run virtual trial"),
                 helpText("Each arm runs the whole virtual cohort; 40 patients per arm takes a few seconds."),
                 plotOutput("trial_plot", height = 330),
                 tableOutput("trial_table")),
        tabPanel("8 Model notes", uiOutput("notes"))
      )
    )
  )
)

server <- function(input, output, session) {

  pars <- reactive(list(AGE = input$age, WT = input$wt,
                        HSC_PRES = input$hsc, TEFF0 = input$teff,
                        R_SELF = input$rself, KR_D = input$krd,
                        KR_P = input$krd / 5,
                        SUPPORT = as.numeric(input$support)))

  sim <- reactive({
    shiny::req(input$reg, input$years)
    aa_run(input$reg, years = input$years, wt = input$wt, p = pars(), delta = 1)
  })

  base <- reactive(as.data.frame(mrgsim(aa_model_p(pars()), end = 1, delta = 1))[1, ])

  output$profile <- renderTable({
    b <- base()
    data.frame(
      Quantity = c("Stem-cell pool (% of normal)", "Marrow cellularity (%)",
                   "Haemoglobin (g/dL)", "ANC (x10^9/L)", "Platelets (x10^9/L)",
                   "Reticulocytes (x10^9/L)", "IFN-gamma (pg/mL)", "Severity"),
      Value = c(sprintf("%.1f", b$HSC), sprintf("%.0f", b$CELL),
                sprintf("%.1f", b$HGB), sprintf("%.2f", b$ANC),
                sprintf("%.0f", b$PLTC), sprintf("%.0f", b$ARC),
                sprintf("%.0f", b$IFNGC), sev_label(b$ANC, b$PLTC, b$ARC)),
      stringsAsFactors = FALSE)
  })

  output$profile_plot <- renderPlot({
    b <- base()
    df <- data.frame(
      measure = factor(c("Haemoglobin", "ANC", "Platelets", "Reticulocytes", "Cellularity"),
                       levels = c("Haemoglobin", "ANC", "Platelets", "Reticulocytes", "Cellularity")),
      pct = c(b$HGB / 15, b$ANC / 3, b$PLTC / 250, b$ARC / 60, b$CELL / 50) * 100)
    ggplot(df, aes(measure, pct)) +
      geom_col(fill = "#3B6EA5") +
      geom_hline(yintercept = 100, linetype = 2, colour = "grey40") +
      labs(x = NULL, y = "% of normal", title = "Presenting state relative to normal") + THEME
  })

  output$pk_plot <- renderPlot({
    d <- sim()
    long <- d %>%
      select(time, `ATG (ug/mL)` = CATG, `Cyclosporine (ng/mL)` = CCSA,
             `Eltrombopag (ug/mL)` = CEPG, `Danazol (ng/mL)` = CDAN) %>%
      pivot_longer(-time)
    if (all(long$value < 1e-9)) long$value <- long$value + 0
    ggplot(long, aes(time / 30.4375, value)) +
      geom_line(colour = "#B3472F", linewidth = 0.7) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Months", y = NULL, title = "Drug concentrations") + THEME
  })

  output$pk_table <- renderTable({
    d <- sim()
    data.frame(
      Drug = c("ATG", "Cyclosporine", "Eltrombopag", "Danazol"),
      Peak = sprintf("%.1f", c(max(d$CATG), max(d$CCSA), max(d$CEPG), max(d$CDAN))),
      Unit = c("ug/mL", "ng/mL", "ug/mL", "ng/mL"),
      `Days above half-maximal effect` = c(
        sum(d$CATG > 20), sum(d$CCSA > 120), sum(d$CEPG > 5), sum(d$CDAN > 300)),
      check.names = FALSE, stringsAsFactors = FALSE)
  })

  output$imm_plot <- renderPlot({
    d <- sim()
    long <- d %>%
      select(time, `Effector T-cell activity` = TEFF, `Treg activity` = TREG,
             `IFN-gamma (pg/mL)` = IFNGC) %>%
      pivot_longer(-time)
    ggplot(long, aes(time / 30.4375, value, colour = name)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = c("#B3472F", "#3B6EA5", "#8E6AAE"), guide = "none") +
      labs(x = "Months", y = NULL, title = "Autoreactive effector cells, Treg and IFN-gamma") + THEME
  })

  output$hsc_plot <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 30.4375, HSC)) +
      geom_line(colour = "#2E7D32", linewidth = 0.9) +
      geom_hline(yintercept = c(30, 55), linetype = 2, colour = "grey50") +
      annotate("text", x = 0, y = 32, hjust = 0, size = 3,
               label = "about the pool needed for a partial response") +
      annotate("text", x = 0, y = 57, hjust = 0, size = 3,
               label = "about the pool needed for a complete response") +
      labs(x = "Months", y = "Stem-cell pool (% of normal)",
           title = "Stem-cell pool") + THEME
  })

  output$counts_plot <- renderPlot({
    d <- sim()
    long <- d %>%
      select(time, `Haemoglobin (g/dL)` = HGB, `ANC (x10^9/L)` = ANC,
             `Platelets (x10^9/L)` = PLTC, `Reticulocytes (x10^9/L)` = ARC) %>%
      pivot_longer(-time)
    thr <- data.frame(name = c("Haemoglobin (g/dL)", "ANC (x10^9/L)",
                               "Platelets (x10^9/L)", "Reticulocytes (x10^9/L)"),
                      y = c(10, 1, 100, 60))
    ggplot(long, aes(time / 30.4375, value)) +
      geom_line(colour = "#3B6EA5", linewidth = 0.8) +
      geom_hline(data = thr, aes(yintercept = y), linetype = 2, colour = "#2E7D32") +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Months", y = NULL,
           title = "Blood counts (dashed line = complete-response threshold)") + THEME
  })

  output$counts_table <- renderTable(aa_summary(sim(), c(3, 6, 12, 24)))

  output$resp_plot <- renderPlot({
    d <- sim()
    long <- d %>%
      mutate(`Complete response` = CR, `Any response` = OR,
             `Still severe (Camitta)` = SAAF,
             `Transfusion dependent` = TXDEP) %>%
      select(time, `Complete response`, `Any response`, `Still severe (Camitta)`,
             `Transfusion dependent`) %>%
      pivot_longer(-time)
    ggplot(long, aes(time / 30.4375, value, colour = name)) +
      geom_step(linewidth = 0.8) +
      facet_wrap(~name, ncol = 4) +
      scale_colour_manual(values = c("#2E7D32", "#3B6EA5", "#B3472F", "#8E6AAE"),
                          guide = "none") +
      scale_y_continuous(breaks = c(0, 1), labels = c("no", "yes")) +
      labs(x = "Months", y = NULL, title = "Response status over time") + THEME
  })

  output$surv_plot <- renderPlot({
    d <- sim()
    ggplot(d, aes(time / 365.25, SURV * 100)) +
      geom_line(colour = "#B3472F", linewidth = 0.9) +
      ylim(0, 100) +
      labs(x = "Years", y = "Probability alive (%)",
           title = "Survival, driven by the simulated neutrophil and platelet counts") + THEME
  })

  output$resp_table <- renderTable({
    d <- sim()
    mos <- c(3, 6, 12, 24)
    mos <- mos[mos <= input$years * 12]
    do.call(rbind, lapply(mos, function(mo) {
      r <- aa_resp(d, mo * MO)
      data.frame(Month = mo,
                 `Complete response` = ifelse(r$CR > 0.5, "yes", "no"),
                 `Any response (strict)` = ifelse(r$OR_strict > 0.5, "yes", "no"),
                 `No longer severe (NIH)` = ifelse(r$OR_nih > 0.5, "yes", "no"),
                 `Red-cell units to date` = round(aa_at(d, mo * MO, "CUMRBC")),
                 `Platelet units to date` = round(aa_at(d, mo * MO, "CUMPLT")),
                 check.names = FALSE)
    }))
  })

  output$cmp_plot <- renderPlot({
    shiny::req(length(input$cmp) > 0)
    d <- bind_rows(lapply(input$cmp, function(s)
      aa_run(s, years = input$years, wt = input$wt, p = pars(), delta = 5)))
    long <- d %>%
      select(time, label, `Haemoglobin (g/dL)` = HGB, `ANC (x10^9/L)` = ANC,
             `Platelets (x10^9/L)` = PLTC, `Stem-cell pool (%)` = HSC) %>%
      pivot_longer(-c(time, label))
    ggplot(long, aes(time / 30.4375, value, colour = label)) +
      geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      labs(x = "Months", y = NULL, colour = NULL, title = "Scenario comparison") +
      THEME + theme(legend.position = "bottom", legend.direction = "vertical")
  })

  trial <- eventReactive(input$run_trial, {
    v <- aa_vpop(input$n)
    a <- aa_trial(v, input$armA, months = c(3, 6, 12), wt = input$wt)
    b <- aa_trial(v, input$armB, months = c(3, 6, 12), wt = input$wt)
    bind_rows(mutate(aa_rates(a), arm = names(REGIMENS)[REGIMENS == input$armA]),
              mutate(aa_rates(b), arm = names(REGIMENS)[REGIMENS == input$armB]))
  })

  output$trial_plot <- renderPlot({
    r <- trial()
    long <- r %>%
      select(month, arm, `Complete response` = CR,
             `Overall response (strict)` = OR_strict,
             `No longer severe (NIH)` = OR_nih) %>%
      pivot_longer(-c(month, arm))
    ggplot(long, aes(factor(month), 100 * value, fill = arm)) +
      geom_col(position = "dodge") +
      facet_wrap(~name) +
      labs(x = "Months", y = "Patients (%)", fill = NULL,
           title = "Virtual trial: response rates") +
      THEME + theme(legend.direction = "vertical")
  })

  output$trial_table <- renderTable({
    r <- trial()
    data.frame(Arm = r$arm, Month = r$month, n = r$n,
               `Complete response (%)` = round(100 * r$CR),
               `Overall response, strict (%)` = round(100 * r$OR_strict),
               `No longer severe, NIH (%)` = round(100 * r$OR_nih),
               check.names = FALSE)
  })

  output$notes <- renderUI(HTML('
<h4>What this model is</h4>
<p>A 26-state ODE model of acquired aplastic anemia in <b>days</b>. The stem-cell pool is logistic
with an immune death term, so an untreated patient sits at the exact fixed point
<code>HSC* = 100 x (1 - KILL/r)</code>. Immunosuppression (ATG, cyclosporine) lowers KILL;
eltrombopag raises r, because it engages c-MPL at a site IFN-gamma does not occlude
(Alvarado 2019); danazol raises r slightly. Response, refractory disease and relapse all
follow from that one relation rather than from hard-coded response rates.</p>

<h4>What it is calibrated to</h4>
<ul>
<li>PK: Gibiansky 2011 (eltrombopag), the cyclosporine trough target, the ATGAM and
Thymoglobulin labels with Regan 2001 and Pool 2026.</li>
<li>Platelet kinetics: Hanson &amp; Slichter 1985 (lifespan 10.5 days plus a fixed
requirement of 7.1 x10^9/L/day).</li>
<li>Trials: Champlin 1983, Rosenfeld 2003, Scheinberg 2011 and 2014, Olnes 2012,
Townsley 2016 and 2017, Winkler 2019, RACE (Peffault de Latour 2022).</li>
</ul>

<h4>What it does not do (recorded in the validation report)</h4>
<ul>
<li>It does not reproduce the superiority of horse over rabbit ATG (68 % vs 37 % at six
months). No quantified mechanism for that difference exists, and the model does not
encode a fitted penalty.</li>
<li>It under-predicts <i>complete</i> responses at three and six months, because haemoglobin
can only rise as fast as the 120-day red-cell lifespan allows; overall response rates
are reproduced.</li>
<li>It predicts more protection from prolonged cyclosporine than Scheinberg 2014 found.</li>
<li>Transplantation is represented only crudely; there is no GVHD, graft failure or
conditioning toxicity.</li>
<li>Every arm is a deterministic trajectory; variability lives in the virtual population,
not in a random-effects model.</li>
</ul>
<p>Full detail: <code>aa_validation_report.md</code> and <code>aa_validation_output.txt</code>.</p>'))
}

shinyApp(ui, server)
