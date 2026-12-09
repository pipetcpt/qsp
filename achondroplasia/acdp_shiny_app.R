## ============================================================================
## Achondroplasia QSP Shiny application (v2, validated 2026-12-09)
## Run from the repository root or from this directory:
##   shiny::runApp("achondroplasia/acdp_shiny_app.R")
## The app sources acdp_mrgsolve_model.R, so the dashboard and the script use
## the identical ODE system. Dependencies: shiny, mrgsolve, dplyr, ggplot2, tidyr.
## Tabs: Patient profile · PK · PD (growth plate) · Clinical endpoints ·
##       Scenario comparison · Biomarkers & safety · Trial validation · About
## ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(ggplot2)
  library(tidyr)
})

ACDP_NO_RUN <- TRUE
.model_file <- c("acdp_mrgsolve_model.R", file.path("achondroplasia", "acdp_mrgsolve_model.R"))
.model_file <- .model_file[file.exists(.model_file)][1]
if (is.na(.model_file)) stop("acdp_mrgsolve_model.R not found next to the app")
source(.model_file, local = TRUE)

theme_set(theme_bw(base_size = 13))

drug_choices <- c("Untreated" = "none",
                  "Vosoritide SC once daily (ug/kg)" = "vos",
                  "Navepegritide SC once weekly (ug CNP/kg)" = "tcnp",
                  "Infigratinib PO once daily (mg/kg)" = "inf",
                  "Somatropin SC once daily (mg/kg)" = "gh")
default_dose <- c(none = 0, vos = 15, tcnp = 100, inf = 0.25, gh = 0.05)
dose_unit    <- c(none = "", vos = "ug/kg", tcnp = "ug/kg/week", inf = "mg/kg", gh = "mg/kg")

trial_defs <- list(
  "Vosoritide phase 3 (15 ug/kg, 5-14 y)" = list(drug = "vos", dose = 15, lo = 5, hi = 12.4,
                                                obs = 1.57, lci = 1.22, uci = 1.93, oz = 0.28),
  "Vosoritide infants (30/15 ug/kg, 0-5 y)" = list(drug = "vos", dose = -1, lo = 0.25, hi = 4.9,
                                                  obs = 0.92, lci = 0.24, uci = 1.59, oz = 0.25),
  "Navepegritide ApproaCH (100 ug/kg/wk, 2-11 y)" = list(drug = "tcnp", dose = 100, lo = 2, hi = 10,
                                                       obs = 1.49, lci = 1.05, uci = 1.93, oz = NA),
  "Infigratinib PROPEL 3 (0.25 mg/kg, 3-17 y)" = list(drug = "inf", dose = 0.25, lo = 3, hi = 13,
                                                    obs = 1.74, lci = 1.31, uci = 2.17, oz = 0.32)
)

ui <- fluidPage(
  titlePanel("Achondroplasia (연골무형성증) — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("age0", "Age at start (years)", 0.25, 14, 8, 0.25),
      checkboxInput("wt_auto", "Weight from ACH weight-for-age", TRUE),
      conditionalPanel("!input.wt_auto",
        sliderInput("wt", "Body weight (kg)", 4, 60, 22, 0.5)),
      sliderInput("hscale", "Untreated growth velocity (x typical)", 0.7, 1.3, 1, 0.01),
      sliderInput("gind", "Responsiveness of growth plate (x typical)", 0.3, 2, 1, 0.05),
      h4("Treatment"),
      selectInput("drug", "Regimen", drug_choices, selected = "vos"),
      uiOutput("dose_ui"),
      sliderInput("adh", "Adherence (fraction of doses taken)", 0.3, 1, 1, 0.05),
      sliderInput("years", "Horizon (years)", 0.5, 10, 2, 0.5),
      sliderInput("stop", "Stop treatment after (years; = horizon for no stop)", 0.5, 10, 10, 0.5)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
          h4("Untreated achondroplasia at the chosen age"),
          tableOutput("tbl_base"),
          plotOutput("p_nat", height = 380),
          helpText("Height curve: untreated ACH reference built into the model (sex-averaged).",
                   "Grey band: average-stature median ± 2 SD (CDC 2000, sex-averaged).")),
        tabPanel("PK",
          plotOutput("p_pk", height = 330),
          tableOutput("tbl_pk"),
          helpText("First week after the first dose, 6-minute resolution.",
                   "Vosoritide: Cmax 4.75-5.8 ng/mL, Tmax 15 min, t1/2 24-28 min at 15 ug/kg (Chan 2022).")),
        tabPanel("PD (growth plate)",
          plotOutput("p_pd", height = 520),
          helpText("PKG: cGMP-PKGII signal (fraction of max NPR-B activation). pERK: 1 = untreated ACH,",
                   "0.40 = normal FGFR3. Deficits: 1 = untreated ACH growth plate, 0 = normal.")),
        tabPanel("Clinical endpoints",
          fluidRow(column(12, tableOutput("tbl_clin"))),
          plotOutput("p_clin", height = 560)),
        tabPanel("Scenario comparison",
          helpText("All ten predefined scenarios from the model file, at the patient's age, for the horizon (max 3 y here)."),
          actionButton("run_scn", "Run all scenarios"),
          plotOutput("p_scn", height = 420),
          tableOutput("tbl_scn")),
        tabPanel("Biomarkers & safety",
          plotOutput("p_bio", height = 520),
          helpText("Urinary cGMP (target engagement; Chan 2022 Emax 18,160 pmol/mg at EC50 5.0 ng/mL),",
                   "transient blood-pressure fall with CNP analogues, serum phosphate with infigratinib (FGFR1),",
                   "IGF-1 and desensitisation with somatropin. Day 1-7 shown at 6-minute resolution.")),
        tabPanel("Trial validation",
          selectInput("trial", "Trial to replay", names(trial_defs)),
          sliderInput("ntrial", "Virtual patients per arm", 10, 80, 30, 10),
          actionButton("run_trial", "Run virtual trial"),
          tableOutput("tbl_trial"),
          plotOutput("p_trial", height = 360)),
        tabPanel("About",
          h4("Model structure"),
          p("21 ODE compartments in hours: vosoritide (2), navepegritide prodrug and released CNP (3),",
            "infigratinib (2), somatropin (2), IGF-1 and desensitisation (2), PKGII signal, pERK,",
            "proliferative and hypertrophic growth-plate deficits, urinary cGMP, mean arterial pressure,",
            "serum phosphate, standing height, sitting height and foramen magnum diameter."),
          p("AGV = untreated ACH velocity(age) + rescue gain(age) x (1 - hypertrophic deficit) + GH term."),
          h4("Calibrated to"),
          tags$ul(
            tags$li("Vosoritide phase 3: +1.57 cm/y vs placebo, height z +0.28 (Savarirayan 2020)."),
            tags$li("Vosoritide dose response 2.5-30 ug/kg and PK (Savarirayan 2019; Chan 2022)."),
            tags$li("Vosoritide in infants: +0.92 cm/y (Savarirayan 2024)."),
            tags$li("Navepegritide ApproaCH: +1.49 cm/y (Savarirayan 2026, JAMA Pediatr)."),
            tags$li("Infigratinib PROPEL 2/3: dose cohorts and +1.74 cm/y, z +0.32 (Savarirayan 2025, 2026)."),
            tags$li("Somatropin: +0.74 SDS in year 1 waning thereafter (Miccoli 2016).")),
          h4("Limits"),
          p("Foramen magnum, U/L ratio partition and blood-pressure parameters are illustrative and not",
            "calibrated. Adult-height predictions are extrapolations; no trial has reported final height",
            "with CNP analogues or infigratinib. See acdp_validation_report.md."))
      )
    )
  )
)

server <- function(input, output, session) {

  output$dose_ui <- renderUI({
    d <- input$drug
    if (d == "none") return(NULL)
    rng <- switch(d, vos = c(1, 60, 0.5), tcnp = c(10, 300, 5), inf = c(0.01, 0.5, 0.002),
                  gh = c(0.01, 0.1, 0.005))
    numericInput("dose", paste0("Dose (", dose_unit[[d]], ")"), default_dose[[d]],
                 min = rng[1], max = rng[2], step = rng[3])
  })

  wt0 <- reactive(if (isTRUE(input$wt_auto)) ach_weight(input$age0) else input$wt)
  dose <- reactive({
    if (input$drug == "none") 0 else { d <- input$dose; if (is.null(d)) default_dose[[input$drug]] else d }
  })

  sim_trt <- reactive({
    acdp_sim(input$drug, dose(), age0 = input$age0, years = input$years,
             wt = if (isTRUE(input$wt_auto)) NULL else input$wt,
             hscale = input$hscale, gind = input$gind, adherence = input$adh,
             stop_after = input$stop, delta = 24)
  })
  sim_ref <- reactive({
    acdp_sim("none", 0, age0 = input$age0, years = input$years,
             hscale = input$hscale, gind = input$gind, delta = 24)
  })
  sim_fine <- reactive({
    acdp_sim(input$drug, dose(), age0 = input$age0, years = 7 / 365.25,
             wt = if (isTRUE(input$wt_auto)) NULL else input$wt,
             hscale = input$hscale, gind = input$gind, delta = 0.1)
  })

  ## ---------------- Patient profile
  output$tbl_base <- renderTable({
    st <- acdp_start(input$age0, input$hscale)
    data.frame(
      Quantity = c("Age (y)", "Weight (kg)", "Height (cm)", "Height z (average stature)",
                   "Untreated AGV (cm/y)", "Upper/lower segment ratio", "FM transverse diameter (mm, illustrative)"),
      Value = c(sprintf("%.2f", input$age0), sprintf("%.1f", wt0()), sprintf("%.1f", st$HT),
                sprintf("%.2f", height_z(input$age0, st$HT)),
                sprintf("%.2f", sim_ref()$AGV_I[1]),
                sprintf("%.2f", st$SH / (st$HT - st$SH)), sprintf("%.1f", st$FMD)))
  })
  output$p_nat <- renderPlot({
    nh <- acdp_sim("none", 0, age0 = 0, years = 18, hscale = input$hscale, delta = 24 * 30)
    ref <- data.frame(age = seq(0, 18, 0.1)) %>%
      mutate(med = approx(cdc_ref$age, cdc_ref$med, age)$y, sd = approx(cdc_ref$age, cdc_ref$sd, age)$y)
    ggplot() +
      geom_ribbon(data = ref, aes(age, ymin = med - 2 * sd, ymax = med + 2 * sd), fill = "grey85") +
      geom_line(data = ref, aes(age, med), colour = "grey40") +
      geom_line(data = nh, aes(AGE_T, HT), colour = "#B03A2E", linewidth = 1.1) +
      geom_vline(xintercept = input$age0, linetype = 2) +
      labs(x = "Age (years)", y = "Height (cm)", title = "Untreated ACH vs average stature")
  })

  ## ---------------- PK
  output$p_pk <- renderPlot({
    f <- sim_fine()
    if (input$drug == "none") return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    y <- switch(input$drug, vos = "C_CNP", tcnp = "C_CNP", inf = "C_INF", gh = "C_GH")
    lab <- switch(input$drug, vos = "Vosoritide (ng/mL)", tcnp = "Released CNP (ng/mL)",
                  inf = "Infigratinib (ng/mL)", gh = "Somatropin (ng/mL)")
    ggplot(f, aes(time / 24, .data[[y]])) + geom_line(colour = "#1F618D", linewidth = 1) +
      labs(x = "Day", y = lab)
  })
  output$tbl_pk <- renderTable({
    if (input$drug == "none") return(NULL)
    f <- sim_fine()
    y <- switch(input$drug, vos = "C_CNP", tcnp = "C_CNP", inf = "C_INF", gh = "C_GH")
    d1 <- f[f$time <= 24, ]
    data.frame(Metric = c("Cmax day 1", "Tmax day 1 (h)", "AUC day 1 (conc x h)", "Mean conc days 6-7"),
               Value = signif(c(max(d1[[y]]), d1$time[which.max(d1[[y]])],
                                sum(diff(d1$time) * head(d1[[y]], -1)),
                                mean(f[[y]][f$time > 120])), 3))
  })

  ## ---------------- PD
  output$p_pd <- renderPlot({
    o <- sim_trt()
    o %>% select(time, PKG, PERK, RESCUE, DPROL, DHYP) %>%
      pivot_longer(-time) %>%
      mutate(name = factor(name, c("PKG", "PERK", "RESCUE", "DPROL", "DHYP"),
                           c("PKGII signal (at daily sample)", "pERK (1 = ACH)", "Rescue of excess pERK",
                             "Proliferative-zone deficit", "Hypertrophic-zone deficit"))) %>%
      ggplot(aes(time / 8766, value)) + geom_line(colour = "#6C3483") +
      facet_wrap(~name, scales = "free_y", ncol = 2) + labs(x = "Years on study", y = NULL)
  })

  ## ---------------- Clinical
  output$tbl_clin <- renderTable({
    o <- sim_trt(); r <- sim_ref()
    yrs <- input$years; t1 <- min(1, yrs)
    data.frame(
      Endpoint = c("AGV first year, treated (cm/y)", "AGV first year, untreated (cm/y)",
                   "Height gain vs untreated at end (cm)", "Change in height z vs untreated",
                   "Change in U/L ratio vs untreated", "FM diameter gain vs untreated (mm, illustrative)"),
      Value = sprintf("%.2f", c(agv_between(o, 0, t1), agv_between(r, 0, t1),
                                tail(o$HT, 1) - tail(r$HT, 1),
                                (tail(o$HTZ, 1) - o$HTZ[1]) - (tail(r$HTZ, 1) - r$HTZ[1]),
                                (tail(o$ULR, 1) - o$ULR[1]) - (tail(r$ULR, 1) - r$ULR[1]),
                                tail(o$FMD, 1) - tail(r$FMD, 1))))
  })
  output$p_clin <- renderPlot({
    d <- bind_rows(mutate(sim_trt(), arm = "Treated"), mutate(sim_ref(), arm = "Untreated"))
    d %>% select(AGE_T, arm, `Height (cm)` = HT, `Instantaneous AGV (cm/y)` = AGV_I,
                 `Height z (average stature)` = HTZ, `Upper/lower segment ratio` = ULR) %>%
      pivot_longer(-c(AGE_T, arm)) %>%
      ggplot(aes(AGE_T, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y", ncol = 2) +
      scale_colour_manual(values = c(Treated = "#1E8449", Untreated = "#7F8C8D")) +
      labs(x = "Age (years)", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })

  ## ---------------- Scenarios
  scn <- eventReactive(input$run_scn, {
    yrs <- min(input$years, 3)
    bind_rows(lapply(names(acdp_scenarios), function(nm) {
      s <- acdp_scenarios[[nm]]
      o <- acdp_sim(s$drug, s$dose, age0 = input$age0, years = yrs, delta = 24 * 7,
                    hscale = input$hscale, gind = input$gind,
                    adherence = if (is.null(s$adherence)) 1 else s$adherence)
      o$scenario <- nm; o
    }))
  }, ignoreNULL = FALSE)
  output$p_scn <- renderPlot({
    s <- scn(); s0 <- s %>% filter(scenario == names(acdp_scenarios)[1]) %>% select(time, HT0 = HT)
    s %>% left_join(s0, by = "time") %>%
      ggplot(aes(time / 8766, HT - HT0, colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Years", y = "Height gain vs untreated (cm)", colour = NULL)
  })
  output$tbl_scn <- renderTable({
    s <- scn()
    s %>% group_by(scenario) %>%
      summarise(`AGV year 1 (cm/y)` = agv_between(data.frame(time = time, HT = HT), 0, min(1, max(time) / 8766)),
                `Height at end (cm)` = last(HT), `Height z change` = last(HTZ) - first(HTZ),
                `Peak phosphate (mg/dL)` = max(PHOS), .groups = "drop") %>%
      arrange(as.integer(sub(" .*", "", scenario)))
  }, digits = 2)

  ## ---------------- Biomarkers
  output$p_bio <- renderPlot({
    f <- sim_fine(); o <- sim_trt()
    a <- f %>% transmute(t = time / 24, `Urinary cGMP/Cr (pmol/mg)` = UCGMP, `MAP (mmHg)` = MAP) %>%
      pivot_longer(-t) %>% mutate(scale = "Days 0-7")
    b <- o %>% transmute(t = time / 24, `Serum phosphate (mg/dL)` = PHOS, `IGF-1 (x baseline)` = IGF1,
                         `GH desensitisation` = GHDES) %>%
      pivot_longer(-t) %>% mutate(scale = "Whole horizon (daily)")
    ggplot(bind_rows(a, b), aes(t, value)) + geom_line(colour = "#A04000") +
      facet_wrap(~name, scales = "free", ncol = 2) + labs(x = "Day", y = NULL)
  })

  ## ---------------- Trial validation
  tri <- eventReactive(input$run_trial, {
    td <- trial_defs[[input$trial]]
    r <- acdp_trial(td$drug, td$dose, td$lo, td$hi, n = input$ntrial)
    list(td = td, r = r)
  })
  output$tbl_trial <- renderTable({
    x <- tri(); r <- x$r; td <- x$td
    data.frame(
      Quantity = c("Mean age (y)", "Placebo-arm AGV (cm/y)", "Treatment - placebo AGV (cm/y)",
                   "Observed difference [95% CI]", "Height z change vs placebo", "Observed z difference"),
      Value = c(sprintf("%.1f", mean(r$age0)), sprintf("%.2f", mean(r$agv_pbo)),
                sprintf("%+.2f", mean(r$agv_trt - r$agv_pbo)),
                sprintf("%+.2f [%.2f, %.2f]", td$obs, td$lci, td$uci),
                sprintf("%+.2f", mean(r$dz_trt - r$dz_pbo)),
                ifelse(is.na(td$oz), "not reported", sprintf("%+.2f", td$oz))))
  })
  output$p_trial <- renderPlot({
    x <- tri(); r <- x$r
    r %>% select(id, Placebo = agv_pbo, Treated = agv_trt) %>% pivot_longer(-id) %>%
      ggplot(aes(name, value, fill = name)) + geom_boxplot(alpha = 0.6) +
      geom_jitter(width = 0.1, size = 1) +
      labs(x = NULL, y = "AGV over 52 weeks (cm/y)") + theme(legend.position = "none")
  })
}

shinyApp(ui, server)
