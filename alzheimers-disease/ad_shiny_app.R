## ============================================================================
## Alzheimer's disease QSP explorer (Shiny) — v2.0, 2026-12-11
## Sources ad_mrgsolve_model.R so the app always runs the validated model.
## Requires: shiny, mrgsolve, dplyr, ggplot2
## Run: shiny::runApp("ad_shiny_app.R")  (from the alzheimers-disease directory)
## ============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "ad_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "ad_mrgsolve_model.R"))
MOD <- ad_mod()

DRUGS <- c(donepezil = "Donepezil 10 mg/day (5 mg x 4 wk first)",
           memantine = "Memantine 10 mg bid (weekly titration)",
           lecanemab = "Lecanemab 10 mg/kg IV q2w",
           lecanemab_maint = "Lecanemab q2w 18 mo, then q4w",
           donanemab = "Donanemab 700 mg x3 -> 1400 mg IV q4w (stop when < 11 CL)",
           donanemab_mod = "Donanemab modified titration 350/700/1050 -> 1400 mg")
ANTIBODY <- c("lecanemab", "lecanemab_maint", "donanemab", "donanemab_mod")
SCEN <- ad_scenarios()
SCEN_CHOICES <- setNames(vapply(SCEN, `[[`, "", "key"), vapply(SCEN, `[[`, "", "label"))

theme_set(theme_minimal(base_size = 13))
pal2 <- c(Untreated = "grey45", Treated = "#2166ac")

ui <- navbarPage(
  "Alzheimer's disease QSP explorer v2",
  header = tags$p(style = "margin:0 15px;color:#555",
    "Mechanistic amyloid-tau-neurodegeneration model; outputs are model predictions, not clinical advice. ",
    "Validation: 45/48 checks (ad_validation_report.md)."),

  tabPanel("1. Patient profile",
    sidebarLayout(
      sidebarPanel(width = 4,
        selectInput("apoe", "APOE e4 alleles", c("0 (e3/e3)" = 0, "1 (e3/e4)" = 1, "2 (e4/e4)" = 2), 1),
        sliderInput("eta_clr", "Abeta clearance (log random effect; lower = earlier amyloid)",
                    -1.2, 0.8, -0.42, 0.02),
        sliderInput("eta_tau", "Tau spread speed (log random effect)", -1, 1, 0, 0.05),
        sliderInput("eta_neu", "Neuronal vulnerability (log random effect)", -0.6, 0.6, 0, 0.05),
        checkboxInput("fad", "PSEN1/APP mutation carrier (Abeta42 production x2.2)", FALSE),
        sliderInput("start_cdr", "Start treatment at CDR-SB", 0.5, 12, 3.2, 0.1),
        sliderInput("years", "Years of treatment / follow-up", 1, 8, 4, 0.5),
        checkboxGroupInput("drugs", "Treatment", setNames(names(DRUGS), DRUGS), selected = "lecanemab")
      ),
      mainPanel(width = 8,
        h4("Predicted milestones"),
        tableOutput("milestones"),
        plotOutput("profile_plot", height = 380),
        p("Grey: untreated course of the same patient. Antibody regimens are mutually exclusive; ",
          "if more than one is ticked only the first is used.")
      )
    )
  ),

  tabPanel("2. PK",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("pk_drug", "Drug", setNames(names(DRUGS), DRUGS)),
        numericInput("pk_wt", "Body weight (kg)", 70, 40, 120),
        sliderInput("pk_weeks", "Weeks", 2, 52, 12, 1)
      ),
      mainPanel(width = 9,
        plotOutput("pk_plot", height = 330),
        plotOutput("pk_eff_plot", height = 260),
        tableOutput("pk_table")
      )
    )
  ),

  tabPanel("3. Pathology PD",
    plotOutput("pd_amyloid", height = 330),
    plotOutput("pd_tau", height = 330)
  ),

  tabPanel("4. Clinical endpoints",
    plotOutput("clin_plot", height = 420),
    tableOutput("clin_table")
  ),

  tabPanel("5. Scenario comparison",
    sidebarLayout(
      sidebarPanel(width = 3,
        checkboxGroupInput("sc_pick", "Scenarios", SCEN_CHOICES,
                           selected = SCEN_CHOICES[c(1, 2, 5, 7, 8)]),
        sliderInput("sc_years", "Years", 1, 6, 4, 0.5)
      ),
      mainPanel(width = 9,
        plotOutput("sc_plot", height = 420),
        tableOutput("sc_table")
      )
    )
  ),

  tabPanel("6. Biomarkers",
    plotOutput("bio_plot", height = 520),
    p("CSF Abeta42 and GFAP are scaled to typical assay ranges; plasma p-tau217 is a fold change ",
      "from the amyloid-negative baseline; tau-PET is a meta-temporal SUVR.")
  ),

  tabPanel("7. ARIA-E risk",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("aria_drug", "Antibody regimen", setNames(ANTIBODY, DRUGS[ANTIBODY])),
        numericInput("aria_n", "Virtual patients per genotype", 80, 20, 300)
      ),
      mainPanel(width = 9,
        plotOutput("aria_plot", height = 380),
        tableOutput("aria_table"),
        p("Hazard rises with the rate at which antibody strips vascular amyloid (power 2) and with ",
          "APOE e4 dose; fitted to CLARITY AD, TRAILBLAZER-ALZ 6 and Honig 2024.")
      )
    )
  ),

  tabPanel("8. Natural history",
    plotOutput("nh_plot", height = 520),
    tableOutput("nh_table")
  ),

  tabPanel("9. Validation",
    p("Checks written by main_ad() to ad_calibration.csv (fitted = used to set parameters; ",
      "held-out = not used in fitting; structural = steady state, mass balance, bounds)."),
    tableOutput("val_table")
  )
)

server <- function(input, output, session) {

  pars <- reactive(list(ETA_CLR = input$eta_clr, ETA_TAU = input$eta_tau, ETA_NEU = input$eta_neu,
                        APOE4 = as.numeric(input$apoe), FAD = as.numeric(input$fad)))

  regimen <- reactive({
    d <- input$drugs
    ab <- intersect(d, ANTIBODY)
    c(setdiff(d, ANTIBODY), head(ab, 1))
  })

  nat <- reactive(do.call(ad_natural, c(list(MOD, end_age = 100, delta = AD_Y / 26), pars())))

  start <- reactive({
    nh <- nat()
    i <- which(nh$CDRSB >= input$start_cdr)[1]
    validate(need(!is.na(i), "This patient does not reach that CDR-SB before age 100."))
    list(age = nh$AGE[i], state = ad_state_at(nh, nh$AGE[i]))
  })

  run <- function(drugs) {
    s <- start()
    out <- do.call(ad_treat, c(list(drugs = drugs, start_age = s$age, weeks = input$years * 52,
                                    mod = MOD, state = s$state, delta = 7), pars()))
    out$years <- out$time / AD_Y
    out
  }
  sim  <- reactive(run(regimen()))
  sim0 <- reactive(run(character(0)))
  both <- reactive(rbind(transform(sim0(), arm = "Untreated"), transform(sim(), arm = "Treated")))

  at <- function(df, yr, v) df[[v]][which.min(abs(df$years - yr))]

  output$milestones <- renderTable({
    nh <- nat(); s <- start(); a <- sim(); u <- sim0()
    ap <- nh$AGE[which(nh$CL >= 24)[1]]
    yrs <- c(1.5, input$years)
    data.frame(
      item = c("Amyloid PET positive (24 CL) at age", "Treatment start age",
               "Amyloid at start (CL)", "Tau-PET SUVR at start",
               sprintf("CDR-SB change at %.1f y: untreated / treated", yrs[1]),
               sprintf("CDR-SB change at %.1f y: untreated / treated", yrs[2]),
               sprintf("MMSE at %.1f y: untreated / treated", yrs[2]),
               sprintf("Amyloid at %.1f y: untreated / treated (CL)", yrs[2]),
               "ARIA-E probability (treated)"),
      value = c(sprintf("%.1f", ap), sprintf("%.1f", s$age), sprintf("%.0f", a$CL[1]),
                sprintf("%.2f", a$TAU_SUVR[1]),
                sprintf("%.2f / %.2f", at(u, yrs[1], "CDRSB") - u$CDRSB[1], at(a, yrs[1], "CDRSB") - a$CDRSB[1]),
                sprintf("%.2f / %.2f", at(u, yrs[2], "CDRSB") - u$CDRSB[1], at(a, yrs[2], "CDRSB") - a$CDRSB[1]),
                sprintf("%.1f / %.1f", at(u, yrs[2], "MMSE"), at(a, yrs[2], "MMSE")),
                sprintf("%.0f / %.0f", at(u, yrs[2], "CL"), at(a, yrs[2], "CL")),
                sprintf("%.1f %%", 100 * max(a$P_ARIA))))
  })

  output$profile_plot <- renderPlot({
    ggplot(both(), aes(years, CDRSB, colour = arm)) + geom_line(linewidth = 1.1) +
      scale_colour_manual(values = pal2) +
      labs(x = "Years from treatment start", y = "CDR-SB (0-18)", colour = NULL,
           title = "Clinical Dementia Rating - Sum of Boxes")
  })

  pk_sim <- reactive({
    out <- ad_treat(input$pk_drug, start_age = 40, weeks = input$pk_weeks, mod = MOD,
                    delta = if (input$pk_drug %in% ANTIBODY) 0.25 else 1 / 24, ETA_CLR = 2,
                    wt = input$pk_wt)
    out$days <- out$time
    out
  })
  pk_col <- reactive(switch(input$pk_drug, donepezil = "C_DON", memantine = "C_MEM",
                            lecanemab = "C_LEC", lecanemab_maint = "C_LEC", "C_DNM"))
  output$pk_plot <- renderPlot({
    d <- pk_sim(); unit <- if (input$pk_drug %in% ANTIBODY) "ug/mL" else "ng/mL"
    ggplot(d, aes(days, .data[[pk_col()]])) + geom_line(colour = "#2166ac", linewidth = 1) +
      labs(x = "Day", y = paste0("Plasma concentration (", unit, ")"), title = DRUGS[[input$pk_drug]])
  })
  output$pk_eff_plot <- renderPlot({
    d <- pk_sim()
    v <- switch(input$pk_drug, donepezil = "AChE_INH", memantine = "NMDA_OCC", "SYM")
    if (input$pk_drug %in% ANTIBODY) {
      ggplot(d, aes(days, VASC * 100)) + geom_line(colour = "#b2182b", linewidth = 1) +
        labs(x = "Day", y = "Vascular amyloid (% of plaque-matched level)",
             title = "Vascular amyloid stripping (drives ARIA-E hazard)")
    } else {
      ggplot(d, aes(days, .data[[v]])) + geom_line(colour = "#b2182b", linewidth = 1) +
        labs(x = "Day", y = if (v == "AChE_INH") "Cortical AChE inhibition (%)" else "NMDA receptor occupancy (%)",
             title = "Target engagement")
    }
  })
  output$pk_table <- renderTable({
    d <- pk_sim(); col <- pk_col(); last <- d[d$days >= max(d$days) - 14, ]
    data.frame(metric = c("Cmax over run", "Mean over last 2 weeks", "Trough over last 2 weeks"),
               value = signif(c(max(d[[col]]), mean(last[[col]]), min(last[[col]])), 3))
  })

  output$pd_amyloid <- renderPlot({
    d <- both()
    long <- rbind(data.frame(years = d$years, arm = d$arm, v = d$CL, what = "Amyloid plaque (Centiloids)"),
                  data.frame(years = d$years, arm = d$arm, v = d$ABO, what = "Soluble aggregates (oligomers/protofibrils)"),
                  data.frame(years = d$years, arm = d$arm, v = d$MIC, what = "Microglial activation (1 = resting)"))
    ggplot(long, aes(years, v, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~what, scales = "free_y") + scale_colour_manual(values = pal2) +
      labs(x = "Years", y = NULL, colour = NULL)
  })
  output$pd_tau <- renderPlot({
    d <- both()
    long <- rbind(data.frame(years = d$years, arm = d$arm, v = d$TAU_SUVR, what = "Tau-PET SUVR"),
                  data.frame(years = d$years, arm = d$arm, v = 100 * d$NEU, what = "Neuronal/synaptic integrity (%)"),
                  data.frame(years = d$years, arm = d$arm, v = 100 * d$BFCN, what = "Basal forebrain cholinergic neurons (%)"))
    ggplot(long, aes(years, v, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~what, scales = "free_y") + scale_colour_manual(values = pal2) +
      labs(x = "Years", y = NULL, colour = NULL)
  })

  output$clin_plot <- renderPlot({
    d <- both()
    long <- rbind(data.frame(years = d$years, arm = d$arm, v = d$CDRSB, what = "CDR-SB"),
                  data.frame(years = d$years, arm = d$arm, v = d$MMSE, what = "MMSE"),
                  data.frame(years = d$years, arm = d$arm, v = d$ADAS14, what = "ADAS-cog14"))
    ggplot(long, aes(years, v, colour = arm)) + geom_line(linewidth = 1.1) +
      facet_wrap(~what, scales = "free_y", nrow = 1) + scale_colour_manual(values = pal2) +
      labs(x = "Years", y = NULL, colour = NULL)
  })
  output$clin_table <- renderTable({
    u <- sim0(); a <- sim(); yrs <- unique(c(0.5, 1, 1.5, input$years))
    do.call(rbind, lapply(yrs, function(y) data.frame(
      year = y, CDRSB_untreated = at(u, y, "CDRSB"), CDRSB_treated = at(a, y, "CDRSB"),
      MMSE_untreated = at(u, y, "MMSE"), MMSE_treated = at(a, y, "MMSE"),
      ADAS14_untreated = at(u, y, "ADAS14"), ADAS14_treated = at(a, y, "ADAS14"))))
  }, digits = 2)

  sc_sim <- reactive({
    validate(need(length(input$sc_pick) > 0, "Pick at least one scenario."))
    ad_run_scenarios(input$sc_years, MOD, which = input$sc_pick)
  })
  output$sc_plot <- renderPlot({
    d <- sc_sim()
    long <- rbind(data.frame(years = d$years, scenario = d$scenario, v = d$CDRSB, what = "CDR-SB"),
                  data.frame(years = d$years, scenario = d$scenario, v = d$CL, what = "Amyloid (CL)"))
    ggplot(long, aes(years, v, colour = scenario)) + geom_line(linewidth = 1) +
      facet_wrap(~what, scales = "free_y") + labs(x = "Years", y = NULL, colour = NULL) +
      theme(legend.position = "bottom", legend.direction = "vertical")
  })
  output$sc_table <- renderTable(ad_scenario_summary(sc_sim())[, -1], digits = 2)

  output$bio_plot <- renderPlot({
    d <- both()
    long <- rbind(data.frame(years = d$years, arm = d$arm, v = d$CSF_AB42, what = "CSF Abeta42 (pg/mL)"),
                  data.frame(years = d$years, arm = d$arm, v = d$PTAU217, what = "Plasma p-tau217 (fold)"),
                  data.frame(years = d$years, arm = d$arm, v = d$GFAP, what = "Plasma GFAP (pg/mL)"),
                  data.frame(years = d$years, arm = d$arm, v = d$TAU_SUVR, what = "Tau-PET SUVR"),
                  data.frame(years = d$years, arm = d$arm, v = d$ACH, what = "Cortical ACh (relative)"),
                  data.frame(years = d$years, arm = d$arm, v = 100 * d$SYM, what = "Symptomatic relief (% of deficit)"))
    ggplot(long, aes(years, v, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~what, scales = "free_y", ncol = 3) + scale_colour_manual(values = pal2) +
      labs(x = "Years", y = NULL, colour = NULL)
  })

  aria_sim <- reactive({
    n <- input$aria_n
    pop <- ad_pop(); sim <- ad_pop_sim(pop, MOD)
    co <- ad_enroll(sim, pop, n = 3 * n, cdr = c(1.5, 6.0), age = c(50, 85), seed = 7,
                    apoe_mix = c(1, 1, 1) / 3)
    o <- ad_trial(co, input$aria_drug, 78, MOD, stop_rule = FALSE)
    o$weeks <- o$time / 7
    o %>% group_by(weeks, APOE4) %>% summarise(p = 100 * mean(P_ARIA), .groups = "drop")
  })
  output$aria_plot <- renderPlot({
    ggplot(aria_sim(), aes(weeks, p, colour = factor(APOE4))) + geom_line(linewidth = 1.1) +
      labs(x = "Weeks", y = "Cumulative ARIA-E probability (%)", colour = "APOE e4 alleles")
  })
  output$aria_table <- renderTable({
    a <- aria_sim(); w <- c(12, 24, 52, 78)
    do.call(rbind, lapply(w, function(x) {
      r <- a[abs(a$weeks - x) < 0.6, ]
      data.frame(week = x, e3e3 = r$p[r$APOE4 == 0], e3e4 = r$p[r$APOE4 == 1], e4e4 = r$p[r$APOE4 == 2])
    }))
  }, digits = 1)

  output$nh_plot <- renderPlot({
    nh <- nat()
    long <- rbind(data.frame(age = nh$AGE, v = nh$CL, what = "Amyloid (CL)"),
                  data.frame(age = nh$AGE, v = nh$TAU_SUVR, what = "Tau-PET SUVR"),
                  data.frame(age = nh$AGE, v = nh$CDRSB, what = "CDR-SB"),
                  data.frame(age = nh$AGE, v = nh$PTAU217, what = "Plasma p-tau217 (fold)"))
    ggplot(long, aes(age, v)) + geom_line(linewidth = 1, colour = "#2166ac") +
      facet_wrap(~what, scales = "free_y") + labs(x = "Age (y)", y = NULL,
      title = "Untreated natural history from age 30")
  })
  output$nh_table <- renderTable({
    nh <- nat(); f <- function(v, x) { i <- which(v >= x)[1]; if (is.na(i)) NA else nh$AGE[i] }
    data.frame(milestone = c("Amyloid 24 CL", "Amyloid 46 CL (PiB SUVR 1.5)", "Tau-PET SUVR 1.25",
                             "CDR-SB 1 (MCI)", "CDR-SB 4.5 (mild dementia)", "CDR-SB 9 (moderate)",
                             "CDR-SB 16 (severe)"),
               age = c(f(nh$CL, 24), f(nh$CL, 46), f(nh$TAU_SUVR, 1.25), f(nh$CDRSB, 1),
                       f(nh$CDRSB, 4.5), f(nh$CDRSB, 9), f(nh$CDRSB, 16)))
  }, digits = 1)

  output$val_table <- renderTable({
    f <- file.path(app_dir, "ad_calibration.csv")
    validate(need(file.exists(f), "Run main_ad() to create ad_calibration.csv"))
    v <- read.csv(f)
    v[, c("check", "observed", "model", "lower", "upper", "pass", "source", "kind")]
  }, digits = 3)
}

shinyApp(ui, server)
