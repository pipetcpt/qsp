# =============================================================================
#  as_shiny_app.R — Calcific aortic stenosis QSP dashboard (v2)
#  석회화 대동맥판 협착증 QSP 대시보드
#
#  Tabs
#    1  Patient profile        환자 프로파일 (presenting valve, LV, grade)
#    2  Pharmacokinetics       약동학 (6 drugs, concentration-time)
#    3  Valve biology (PD)     판막 생물학 (lipids -> OxPL -> inflammation ->
#                              RANKL / MGP -> osteogenic programme -> calcium)
#    4  Clinical endpoints     임상 종말점 (Vmax, MPG, AVA, LV, cohort survival)
#    5  Scenario comparison    시나리오 비교 (the 17-scenario library)
#    6  Biomarkers             바이오마커 (NT-proBNP, CTX, dp-ucMGP, LDL, Lp(a))
#    7  Virtual trials         가상 임상시험 (SALTIRE/ASTRONOMER, SALTIRE2,
#                              BASIK2, Lp(a) tertiles, PARTNER B)
#    8  Model notes            모델 설명 · 가정 · 한계
#
#  Run with:  shiny::runApp("aortic-stenosis/as_shiny_app.R")
#  The app sources as_sim.R, so it runs the same compiled model as the
#  validation suite.
# =============================================================================

library(shiny)
library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

AS_DIR <- if (dir.exists("aortic-stenosis")) "aortic-stenosis" else "."
source(file.path(AS_DIR, "as_sim.R"), local = TRUE)
invisible(as_model())

THEME <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.text = element_text(face = "bold"))

grade_lab <- function(v) ifelse(v < 3, "Mild", ifelse(v < 4, "Moderate", ifelse(v < 5, "Severe", "Very severe")))

ui <- fluidPage(
  titlePanel("Calcific aortic stenosis — QSP simulator (v2)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("age", "Age (y)", 45, 90, 72),
      radioButtons("sex", "Sex", c("Male" = 0, "Female" = 1), inline = TRUE),
      checkboxInput("bav", "Bicuspid valve", FALSE),
      sliderInput("cs0", "Aortic valve calcium score (AU)", 100, 5000, 1200, step = 50),
      sliderInput("lpa0", "Lp(a) (mg/dL)", 2, 200, 30),
      sliderInput("ldl0", "LDL-C (mmol/L)", 1.5, 6, 3.2, step = 0.1),
      sliderInput("sbp", "Systolic BP (mmHg)", 100, 180, 140),
      sliderInput("years", "Horizon (y)", 1, 15, 10),
      h4("Drugs"),
      selectInput("rosu", "Rosuvastatin (mg/d)", c(0, 5, 10, 20, 40), 0),
      checkboxInput("evo", "Evolocumab 140 mg Q2W", FALSE),
      checkboxInput("dmab", "Denosumab 60 mg Q6M", FALSE),
      selectInput("mk7", "MK-7 (ug/d)", c(0, 180, 360, 720), 0),
      selectInput("ram", "Ramipril (mg/d)", c(0, 2.5, 5, 10), 0),
      checkboxInput("aso", "Lp(a) ASO 80 mg monthly (hypothetical)", FALSE),
      h4("Valve intervention"),
      radioButtons("avr", "Index patient",
                   c("None" = "none", "TAVR when Vmax reaches 4 m/s" = "v4", "TAVR at year..." = "year")),
      conditionalPanel("input.avr == 'year'", sliderInput("avr_y", "TAVR year", 0, 10, 2, step = 0.5)),
      sliderInput("kref", "Cohort: referral rate once symptomatic (1/y; 0 = no AVR)", 0, 12, 4, step = 0.5)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
                 br(), tableOutput("profile"), plotOutput("prof_plot", height = 320),
                 helpText("Grades use the native peak velocity (ACC/AHA 2020/ESC 2021): <3 mild, 3-4 moderate, >=4 severe, >=5 very severe m/s. CT thresholds for severe AS: about 2,000 AU in men and 1,200-1,300 AU in women.")),
        tabPanel("2 Pharmacokinetics",
                 br(), plotOutput("pk_plot", height = 520), tableOutput("pk_tab")),
        tabPanel("3 Valve biology (PD)",
                 br(), plotOutput("pd_plot", height = 560),
                 helpText("Indices are 1 at the reference patient (LDL 3.2 mmol/L, Lp(a) 30 mg/dL). The weights of RANKL and MGP on the osteogenic programme were fitted to the null SALTIRE2 and BASIK2 trials.")),
        tabPanel("4 Clinical endpoints",
                 br(), plotOutput("clin_plot", height = 560), plotOutput("cohort_plot", height = 300)),
        tabPanel("5 Scenario comparison",
                 br(), checkboxGroupInput("scen", NULL, choices = setNames(names(AS_SCENARIOS),
                          paste(names(AS_SCENARIOS), sapply(AS_SCENARIOS, `[[`, "label"))),
                          selected = c("S01", "S02", "S03", "S07", "S10"), inline = TRUE),
                 plotOutput("scen_plot", height = 480), tableOutput("scen_tab")),
        tabPanel("6 Biomarkers",
                 br(), plotOutput("bio_plot", height = 520)),
        tabPanel("7 Virtual trials",
                 br(), actionButton("run_trials", "Run virtual trials (about 30 s)"),
                 br(), br(), tableOutput("trial_tab"), plotOutput("trial_plot", height = 340)),
        tabPanel("8 Model notes",
                 br(), htmlOutput("notes"))
      )
    )
  )
)

server <- function(input, output, session) {

  pars <- reactive({
    list(AGE = input$age, SEX = as.numeric(input$sex), BAV = as.numeric(input$bav),
         CS0 = input$cs0, LPA0 = input$lpa0, LDL0 = input$ldl0, SBP = input$sbp,
         KREF = input$kref, BSA = if (input$sex == "1") 1.70 else 1.90,
         LVMI_N = if (input$sex == "1") 78 else 88)
  })
  regimen <- reactive({
    r <- list()
    if (as.numeric(input$rosu) > 0) r$rosu <- c(as.numeric(input$rosu), 1)
    if (isTRUE(input$evo)) r$evo <- c(140, 14)
    if (isTRUE(input$dmab)) r$dmab <- c(60, 182.625)
    if (as.numeric(input$mk7) > 0) r$mk7 <- c(as.numeric(input$mk7) / 1000, 1)
    if (as.numeric(input$ram) > 0) r$ram <- c(as.numeric(input$ram), 1)
    if (isTRUE(input$aso)) r$aso <- c(80, 28)
    r
  })
  avr <- reactive({
    switch(input$avr, none = NULL, v4 = "v4", year = input$avr_y * YR)
  })
  sim <- reactive({
    p <- pars()
    if (identical(input$avr, "v4")) p$KEARLY <- 26
    as_run(params = p, regimen = regimen(), end = input$years * YR, delta = 7, avr = avr())
  })
  ref <- reactive({
    as_run(params = pars(), regimen = list(), end = input$years * YR, delta = 7)
  })

  output$profile <- renderTable({
    d <- sim(); r0 <- d[1, ]
    data.frame(
      Quantity = c("Aortic valve area (cm2)", "Mean gradient (mmHg)", "Peak velocity (m/s)", "Grade",
                   "Stroke volume index (mL/m2)", "Valvulo-arterial impedance (mmHg/mL/m2)",
                   "LV mass index (g/m2)", "ECV (%)", "LGE (% LV)", "LVEF (%)", "NT-proBNP (pg/mL)",
                   "Projected time to Vmax 4 m/s, untreated (y)"),
      Value = c(sprintf("%.2f", r0$AVA_NAT), sprintf("%.1f", r0$MPG_NAT), sprintf("%.2f", r0$VMAX_NAT),
                grade_lab(r0$VMAX_NAT), sprintf("%.1f", r0$SVI), sprintf("%.2f", r0$ZVA),
                sprintf("%.0f", r0$LVMI), sprintf("%.1f", r0$ECV), sprintf("%.1f", r0$LGE),
                sprintf("%.1f", r0$LVEF), sprintf("%.0f", r0$NTPRO),
                { t <- ref()$YEAR[ref()$VMAX_NAT >= 4]; if (length(t)) sprintf("%.1f", t[1]) else "> horizon" }))
  })
  output$prof_plot <- renderPlot({
    d <- sim()
    ggplot(d, aes(YEAR, VMAX_NAT)) +
      annotate("rect", xmin = -Inf, xmax = Inf, ymin = c(0, 3, 4, 5), ymax = c(3, 4, 5, Inf),
               fill = c("#d8eed8", "#fbeec2", "#f6cfc4", "#e8a8a8"), alpha = 0.6) +
      geom_line(linewidth = 1.1) + labs(x = "Year", y = "Native peak velocity (m/s)",
      title = "Native valve trajectory with the selected drugs") + THEME
  })

  output$pk_plot <- renderPlot({
    shiny::req(length(regimen()) > 0)
    d <- as_run(params = pars(), regimen = regimen(), end = 182, delta = 0.05)
    long <- d %>% select(time, C_ROS, C_EVO, C_DMB, C_MK7, C_RAM) %>%
      pivot_longer(-time) %>% filter(value > 0)
    lab <- c(C_ROS = "Rosuvastatin (ng/mL)", C_EVO = "Evolocumab (ug/mL)", C_DMB = "Denosumab (ug/mL)",
             C_MK7 = "MK-7 (ng/mL)", C_RAM = "Ramiprilat (ng/mL)")
    long$name <- lab[long$name]
    ggplot(long, aes(time, value)) + geom_line(colour = "#1f5f8b") +
      facet_wrap(~name, scales = "free_y") + labs(x = "Day", y = NULL, title = "First 6 months") + THEME
  })
  output$pk_tab <- renderTable({
    data.frame(Drug = c("Rosuvastatin", "Evolocumab", "Denosumab", "MK-7", "Ramipril", "Lp(a) ASO"),
               Model = c("2-cmt oral, F 0.20, CL 48.9 L/h", "1-cmt SC + target-mediated (MM) elimination",
                         "1-cmt SC + target-mediated (MM) elimination", "1-cmt oral, t1/2 ~2.8 d",
                         "ramiprilat 1-cmt (effective t1/2 ~9 h)", "SC depot -> liver, t1/2 ~25 d"),
               `Main effect` = c("LDL production inhibition", "LDL and Lp(a) clearance", "Free RANKL (bone and valve)",
                                 "MGP carboxylation", "AngII suppression", "Lp(a) production inhibition"),
               check.names = FALSE)
  })

  output$pd_plot <- renderPlot({
    d <- sim(); r <- ref()
    pick <- c(LDL = "LDL-C (mmol/L)", LPA = "Lp(a) (mg/dL)", OXPL = "Valvular OxPL (index)",
              INFL = "Valve inflammation (index)", RANKL = "Free valve RANKL (index)",
              MGPC = "Carboxylated MGP fraction", OSTEO = "Osteogenic programme (index)",
              CS = "Calcium score (AU)")
    f <- function(x, lab) x %>% select(YEAR, all_of(names(pick))) %>% pivot_longer(-YEAR) %>% mutate(arm = lab)
    long <- bind_rows(f(r, "No drug"), f(d, "Selected regimen")); long$name <- factor(pick[long$name], pick)
    ggplot(long, aes(YEAR, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = 4) + scale_colour_manual(values = c("grey50", "#c0392b")) +
      labs(x = "Year", y = NULL, colour = NULL) + THEME
  })

  output$clin_plot <- renderPlot({
    d <- sim()
    pick <- c(VMAX = "Peak velocity, effective (m/s)", MPG = "Mean gradient, effective (mmHg)",
              AVA_EFF = "Valve / prosthesis area (cm2)", LVMI = "LV mass index (g/m2)",
              ECV = "ECV (%)", LGE = "LGE (% LV mass)", LVEF = "LVEF (%)", ZVA = "Zva (mmHg/mL/m2)")
    long <- d %>% select(YEAR, all_of(names(pick))) %>% pivot_longer(-YEAR)
    long$name <- factor(pick[long$name], pick)
    ggplot(long, aes(YEAR, value)) + geom_line(colour = "#1f5f8b", linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 4) + labs(x = "Year", y = NULL) + THEME
  })
  output$cohort_plot <- renderPlot({
    d <- sim()
    long <- d %>% transmute(YEAR, `Asymptomatic, native` = C_AS, `Symptomatic, native` = C_SS,
                            `Alive after AVR` = C_AVR, Dead = C_D) %>% pivot_longer(-YEAR)
    ggplot(long, aes(YEAR, value, fill = name)) + geom_area() +
      scale_fill_manual(values = c("#7fb77e", "#3b7dd8", "#444444", "#f2b134")) +
      labs(x = "Year", y = "Fraction of cohort", fill = NULL,
           title = "Cohort of identical patients: symptoms, AVR and death") + THEME
  })

  scen_runs <- reactive({
    shiny::req(length(input$scen) > 0)
    bind_rows(lapply(input$scen, function(id) as_run(id, delta = 14)))
  })
  output$scen_plot <- renderPlot({
    d <- scen_runs()
    long <- d %>% select(YEAR, label, VMAX_NAT, CS, LVMI, ALIVE) %>% pivot_longer(c(VMAX_NAT, CS, LVMI, ALIVE))
    long$name <- factor(c(VMAX_NAT = "Native peak velocity (m/s)", CS = "Calcium score (AU)",
                          LVMI = "LV mass index (g/m2)", ALIVE = "Cohort alive")[long$name])
    ggplot(long, aes(YEAR, value, colour = label)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + labs(x = "Year", y = NULL, colour = NULL) +
      guides(colour = guide_legend(ncol = 2)) + THEME
  })
  output$scen_tab <- renderTable({
    d <- scen_runs()
    bind_rows(lapply(split(d, d$scenario), function(x) {
      y <- min(5, floor(max(x$YEAR)))
      cbind(Scenario = x$label[1], as_summary(x, y))
    })) %>% mutate(across(where(is.numeric), ~ signif(.x, 3)))
  })

  output$bio_plot <- renderPlot({
    d <- sim()
    pick <- c(NTPRO = "NT-proBNP (pg/mL)", CTX = "Serum CTX (ng/mL)", DPUCMGP = "dp-ucMGP (pmol/L)",
              LDL = "LDL-C (mmol/L)", LPA = "Lp(a) (mg/dL)", ANG = "Angiotensin II (index)")
    long <- d %>% select(YEAR, all_of(names(pick))) %>% pivot_longer(-YEAR)
    long$name <- factor(pick[long$name], pick)
    ggplot(long, aes(YEAR, value)) + geom_line(colour = "#7d3c98", linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 3) + labs(x = "Year", y = NULL) + THEME
  })

  trials <- eventReactive(input$run_trials, {
    vp <- as_vpop(n = 150)
    arms <- list(Placebo = list(), `Rosuvastatin 40` = list(rosu = c(40, 1)),
                 `Denosumab 60 Q6M` = list(dmab = c(60, 182.625)), `MK-7 720 ug` = list(mk7 = c(0.72, 1)),
                 `Evolocumab + rosuva 20` = list(rosu = c(20, 1), evo = c(140, 14)),
                 `Lp(a) ASO 80 monthly` = list(aso = c(80, 28)))
    bind_rows(lapply(names(arms), function(a) {
      as_pop_rates(as_run_pop(vp, arms[[a]], end = 2 * YR, delta = 2 * YR)) %>% mutate(arm = a)
    }))
  })
  output$trial_tab <- renderTable({
    trials() %>% group_by(arm) %>%
      summarise(`Calcium score, %/y (median)` = median(rCS), `Calcium score, AU/y (median)` = median(dCS),
                `Peak velocity, m/s/y (mean)` = mean(dV), `Mean gradient, mmHg/y (mean)` = mean(dMPG),
                .groups = "drop") %>% mutate(across(where(is.numeric), ~ round(.x, 3)))
  })
  output$trial_plot <- renderPlot({
    ggplot(trials(), aes(arm, rCS)) + geom_boxplot(fill = "#d6e4f0") +
      labs(x = NULL, y = "Calcium score progression (%/y)",
           title = "2-year virtual trial, 150 patients per arm (same virtual patients in every arm)") +
      THEME + theme(axis.text.x = element_text(angle = 20, hjust = 1))
  })

  output$notes <- renderUI(HTML(paste0(
    "<h4>What the model is</h4><p>33 ODE states in days: 13 PK, 2 lipid, 7 valve, 6 LV, 1 AVR switch and a 4-state cohort.",
    " Calcification grows in proportion to existing calcium (calcification begets calcification) at a rate set by an",
    " osteogenic programme driven by valvular OxPL (mostly carried by Lp(a)), inflammation, RANKL and MGP carboxylation.</p>",
    "<h4>What is fitted and what is assumed</h4><ul>",
    "<li>Progression rate: SALTIRE placebo calcium progression; Otto 1997 haemodynamic progression.</li>",
    "<li>Lp(a) weight: Capoulade 2015 (faster progression with high Lp(a)/OxPL).</li>",
    "<li>RANKL and MGP weights: fitted so that denosumab (SALTIRE2) and MK-7 (BASIK2) are null, as observed.</li>",
    "<li>Symptom and death hazards: Otto 1997, Rosenhek 2000, Pellikka 2005, PARTNER B.</li>",
    "<li>The Lp(a)-lowering and maximal-therapy scenarios are hypotheses: no outcome trial has reported.</li></ul>",
    "<h4>Limitations</h4><ul><li>One deterministic patient type per run; the cohort layer converts its trajectory into",
    " probabilities but does not carry between-patient variability (the virtual-trial tab does).</li>",
    "<li>No explicit surgical risk model, no paravalvular leak, no valve thrombosis or durability.</li>",
    "<li>Flow is fixed by LVEF; paradoxical low-flow, low-gradient AS is not represented.</li></ul>")))
}

shinyApp(ui, server)
