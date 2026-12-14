## =============================================================================
##  hypo_shiny_app.R -- Chronic hypothyroidism QSP dashboard (v2)
##
##      shiny::runApp("hypo_shiny_app.R")      # from this directory
##
##  The app SOURCES hypo_mrgsolve_model.R (mread) -- it does not carry its own
##  copy of the equations (v1 did, and the copy had drifted from the model).
##  Tabs: 1 patient profile · 2 PK · 3 HPT axis · 4 PD markers · 5 clinical
##  endpoints · 6 scenario comparison · 7 biomarkers · 8 titration · 9 validation
## =============================================================================
suppressMessages({
  library(shiny); library(mrgsolve); library(dplyr); library(tidyr)
  library(ggplot2); library(DT)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "hypo_mrgsolve_model.R"))) app_dir <- getwd()
MODEL_FILE <- file.path(app_dir, "hypo_mrgsolve_model.R")
ANCHOR_FILE <- file.path(app_dir, "hypo_validation_anchors.csv")

mod <- mread(MODEL_FILE, quiet = TRUE)
E   <- mod@envir

ETIOLOGY <- c("Euthyroid (reference)"                = "eu",
              "Athyreotic (thyroidectomy / RAI)"     = "ath",
              "Overt Hashimoto (residual mass 8 %)"  = "overt",
              "Subclinical (choose untreated TSH)"   = "sch")
ABSORB <- c("Fasting, alone (F x1)" = 1,
            "Taken with breakfast (x0.81, Wenzel 1977)" = 0.806,
            "With calcium carbonate (fitted x0.96)" = 0.9575,
            "Atrophic gastritis / PPI (x0.78)" = 0.78,
            "Coeliac disease, untreated (x0.70)" = 0.70)
REGIMENS <- list(
  "LT4 1.6 ug/kg"              = list(lt4 = function(bw) 1.6 * bw),
  "LT4 1.2 ug/kg"              = list(lt4 = function(bw) 1.2 * bw),
  "LT4 2.3 ug/kg (suppressive)"= list(lt4 = function(bw) 2.3 * bw),
  "LT4 -50 + LT3 12.5 once"    = list(lt4 = function(bw) 1.6 * bw - 50, lt3 = 12.5),
  "LT4 -50 + LT3 6.25 bid"     = list(lt4 = function(bw) 1.6 * bw - 50, lt3 = 12.5, split = TRUE),
  "LT4 1.6 ug/kg once weekly"  = list(lt4 = function(bw) 1.6 * bw, weekly = TRUE),
  "untreated"                  = list(lt4 = function(bw) 0))

theme_set(theme_minimal(base_size = 13))
ref_band <- function(lo, hi) annotate("rect", xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi,
                                      fill = "#2b8cbe", alpha = 0.08)

ui <- navbarPage(
  "Chronic hypothyroidism QSP v2",
  tabPanel("1 Patient",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("etio", "Aetiology", ETIOLOGY, selected = "ath"),
        conditionalPanel("input.etio == 'sch'",
          sliderInput("sch_tsh", "Untreated TSH (mIU/L)", 4.6, 19.9, 6.4, 0.1)),
        numericInput("bw", "Body weight (kg)", 70, 35, 160),
        selectInput("fabs", "LT4 absorption", ABSORB),
        sliderInput("tbg", "TBG (x normal; oral estrogen ~1.5)", 0.5, 2.5, 1, 0.05),
        sliderInput("clm", "T4 conjugation (x; enzyme inducers > 1)", 0.5, 3, 1, 0.1),
        sliderInput("d2cap", "Peripheral D2 capacity (Thr92Ala / Se deficiency < 1)", 0.4, 1.2, 1, 0.05),
        hr(),
        numericInput("lt4", "Levothyroxine (ug/day)", 112.5, 0, 400, 12.5),
        numericInput("lt3", "Liothyronine (ug/day)", 0, 0, 100, 2.5),
        checkboxInput("lt3split", "LT3 split twice daily", FALSE),
        checkboxInput("weekly", "LT4 as one weekly dose (7x)", FALSE),
        sliderInput("days", "Treatment duration (days)", 28, 730, 180, 7)),
      mainPanel(width = 9,
        h4("Untreated steady state of this patient"), tableOutput("tbl_profile"),
        h4("On the chosen regimen (mean of the last day)"), tableOutput("tbl_ontx"),
        p("Reference ranges: TSH 0.4-4.0 mIU/L · FT4 12-22 pmol/L · FT3 3.1-6.8 pmol/L.",
          "The model is calibrated to group means; it is a research tool, not a dosing calculator.")))),
  tabPanel("2 PK", plotOutput("p_pk", height = 520),
           p("Total T4 and T3 over the first and the last three days of the regimen.",
             "LT4 joins the endogenous T4 pool (same molecule); oral F 0.81 (Fish 1987).")),
  tabPanel("3 HPT axis", plotOutput("p_axis", height = 560)),
  tabPanel("4 PD markers", plotOutput("p_pd", height = 560)),
  tabPanel("5 Clinical endpoints", plotOutput("p_clin", height = 560),
           p("Symptom score is ThyPRO-like (0-100); BMD and AF risk use assumption-labelled gains",
             "except the AF hazard gain (Sawin 1994).")),
  tabPanel("6 Scenarios",
    fluidRow(column(3, checkboxGroupInput("scen", "Regimens", names(REGIMENS),
                                          selected = names(REGIMENS)[c(1, 4, 6, 7)])),
             column(9, plotOutput("p_scen", height = 520))),
    DTOutput("dt_scen")),
  tabPanel("7 Biomarkers",
    fluidRow(column(6, plotOutput("p_dr", height = 420)),
             column(6, plotOutput("p_tshft4", height = 420))),
    p("Left: steady-state LT4 dose-response in this patient. Right: untreated TSH-FT4 relation",
      "across functional thyroid mass (the log-linear-looking curve the clinic sees).")),
  tabPanel("8 Titration",
    sidebarLayout(
      sidebarPanel(width = 3,
        numericInput("t_start", "Starting LT4 (ug/day)", 50, 12.5, 200, 12.5),
        sliderInput("t_win", "TSH target window (mIU/L)", 0.1, 6, c(0.5, 2.5), 0.1),
        sliderInput("t_every", "Check TSH every (days)", 21, 84, 42, 7),
        sliderInput("t_visits", "Visits", 3, 12, 8, 1)),
      mainPanel(width = 9, plotOutput("p_titr", height = 520)))),
  tabPanel("9 Validation", DTOutput("dt_valid"),
           p("Rscript hypo_validate.R regenerates this table; see hypo_validation_report.md."))
)

server <- function(input, output, session) {
  pars <- reactive({
    list(BW = input$bw, FABS = as.numeric(input$fabs), TBG_REL = input$tbg,
         CLMULT = input$clm, D2CAP = input$d2cap)
  })
  hmass <- reactive({
    switch(input$etio, eu = 1, ath = 0, overt = 0.08,
           sch = E$h_for_tsh(mod, input$sch_tsh, list(BW = input$bw)))
  })
  patient <- reactive({
    p <- pars(); p$FABS <- 1
    E$sim_patient(mod, c(list(HTHY0 = hmass()), p))
  })
  regimen <- reactive({
    E$run_regimen(mod, E$state_of(patient()), pars(), lt4 = input$lt4, lt3 = input$lt3,
                  days = input$days, delta = 1, lt3_split = input$lt3split, weekly = input$weekly)
  })
  labs_of <- function(r) data.frame(
    `TSH (mIU/L)` = r$TSH, `FT4 (pmol/L)` = r$FT4, `FT3 (pmol/L)` = r$FT3,
    `TT4 (nmol/L)` = r$TT4n, `TT3 (nmol/L)` = r$TT3n, `rT3 (nmol/L)` = r$RT3n,
    `HR (bpm)` = r$HR, `LDL (mmol/L)` = r$LDL, `REE (x)` = r$REE, `Symptoms` = r$SYM,
    check.names = FALSE)

  output$tbl_profile <- renderTable(labs_of(patient()), digits = 2)
  output$tbl_ontx <- renderTable({
    d <- regimen(); labs_of(E$day_mean(d, max(floor(max(d$day)) - 1, 0)))
  }, digits = 2)

  output$p_pk <- renderPlot({
    d <- regimen(); last <- max(d$day)
    x <- d |> filter(day <= 3 | day >= last - 3) |>
      mutate(window = ifelse(day <= 3, "first 3 days", "last 3 days")) |>
      select(day, window, `Total T4 (nmol/L)` = TT4n, `Total T3 (nmol/L)` = TT3n) |>
      pivot_longer(-c(day, window))
    ggplot(x, aes(day, value)) + geom_line(colour = "#08519c", linewidth = 0.9) +
      facet_grid(name ~ window, scales = "free") + labs(x = "day", y = NULL)
  })

  output$p_axis <- renderPlot({
    d <- regimen()
    x <- d |> select(day, `TSH (mIU/L)` = TSH, `FT4 (pmol/L)` = FT4, `FT3 (pmol/L)` = FT3,
                     `thyrotroph capacity (x)` = CAPT) |> pivot_longer(-day)
    rb <- data.frame(name = c("TSH (mIU/L)", "FT4 (pmol/L)", "FT3 (pmol/L)"),
                     lo = c(0.4, 12, 3.1), hi = c(4.0, 22, 6.8))
    ggplot(x, aes(day, value)) +
      geom_rect(data = rb, aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), inherit.aes = FALSE,
                fill = "#2b8cbe", alpha = 0.10) +
      geom_line(colour = "#08519c", linewidth = 0.9) + facet_wrap(~name, scales = "free_y") +
      labs(x = "day", y = NULL, caption = "shaded: reference range")
  })

  output$p_pd <- renderPlot({
    d <- regimen()
    x <- d |> select(day, `heart rate (bpm)` = HR, `LDL-C (mmol/L)` = LDL,
                     `resting energy expenditure (x)` = REE, `tissue occupancy (x)` = OCCT) |>
      pivot_longer(-day)
    ggplot(x, aes(day, value)) + geom_line(colour = "#a50f15", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + labs(x = "day", y = NULL)
  })

  output$p_clin <- renderPlot({
    d <- regimen()
    x <- d |> transmute(day, `symptom score (0-100)` = SYM, `BMD change (%)` = BMD,
                        `cumulative AF risk (%)` = 100 * AFRISK, `weight change (kg)` = WT) |>
      pivot_longer(-day)
    ggplot(x, aes(day, value)) + geom_line(colour = "#54278f", linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") + labs(x = "day", y = NULL)
  })

  scen <- reactive({
    shiny::req(length(input$scen) > 0)   # mrgsolve masks req()
    st <- E$state_of(patient()); bw <- input$bw
    do.call(rbind, lapply(input$scen, function(nm) {
      r <- REGIMENS[[nm]]
      E$run_regimen(mod, st, pars(), lt4 = max(0, r$lt4(bw)),
                    lt3 = if (is.null(r$lt3)) 0 else r$lt3, days = input$days, delta = 6,
                    lt3_split = isTRUE(r$split), weekly = isTRUE(r$weekly), label = nm)
    }))
  })
  output$p_scen <- renderPlot({
    x <- scen() |> select(day, arm, `TSH (mIU/L)` = TSH, `FT4 (pmol/L)` = FT4,
                          `FT3 (pmol/L)` = FT3, `heart rate (bpm)` = HR) |> pivot_longer(-c(day, arm))
    ggplot(x, aes(day, value, colour = arm)) + geom_line(linewidth = 0.8) +
      facet_wrap(~name, scales = "free_y") + labs(x = "day", y = NULL, colour = NULL) +
      theme(legend.position = "bottom") + guides(colour = guide_legend(nrow = 2))
  })
  output$dt_scen <- renderDT({
    s <- scen(); last <- max(s$day)
    t <- s |> filter(day > last - 7) |> group_by(arm) |>   # 7-day mean: fair to weekly dosing
      summarise(TSH = mean(TSH), FT4 = mean(FT4), FT3 = mean(FT3), `FT3/FT4` = mean(T3T4),
                HR = mean(HR), LDL = mean(LDL), REE = mean(REE), Symptoms = mean(SYM),
                `AF risk %` = 100 * mean(AFRISK), .groups = "drop") |>
      mutate(across(where(is.numeric), ~ round(.x, 2)))
    datatable(t, options = list(dom = "t", pageLength = 10), rownames = FALSE)
  })

  output$p_dr <- renderPlot({
    st <- E$state_of(patient()); doses <- seq(0, 3 * input$bw, length.out = 9)
    x <- do.call(rbind, lapply(doses, function(dd) {
      r <- E$steady_on(mod, st, pars(), lt4 = dd, days = 300)
      data.frame(dose = dd, TSH = r$TSH, FT4 = r$FT4, FT3 = r$FT3)
    }))
    ggplot(x, aes(dose, TSH)) + geom_line(colour = "#08519c", linewidth = 1) + geom_point() +
      scale_y_log10() + ref_band(0.4, 4.0) +
      labs(x = "LT4 dose (ug/day)", y = "steady-state TSH (mIU/L, log)",
           title = sprintf("Dose-response, %s kg", input$bw))
  })
  output$p_tshft4 <- renderPlot({
    hs <- c(1.3, 1.1, 1, 0.8, 0.6, 0.45, 0.35, 0.28, 0.22, 0.18, 0.15, 0.12, 0.09)
    x <- do.call(rbind, lapply(hs, function(h) {
      r <- E$sim_patient(mod, list(HTHY0 = h, BW = input$bw)); data.frame(h = h, TSH = r$TSH, FT4 = r$FT4)
    }))
    ggplot(x, aes(FT4, TSH)) + geom_path(colour = "#a50f15", linewidth = 1) + geom_point() +
      scale_y_log10() + labs(x = "FT4 (pmol/L)", y = "TSH (mIU/L, log)",
                             title = "Untreated TSH-FT4 relation across thyroid mass")
  })

  output$p_titr <- renderPlot({
    st <- E$state_of(patient())
    d <- E$titrate(mod, st, pars(), start = input$t_start, lo = input$t_win[1], hi = input$t_win[2],
                   every = input$t_every, visits = input$t_visits)
    x <- d |> select(day, `TSH (mIU/L)` = TSH, `FT4 (pmol/L)` = FT4, `LT4 dose (ug/day)` = dose) |>
      pivot_longer(-day)
    ggplot(x, aes(day, value)) + geom_line(colour = "#006d2c", linewidth = 0.9) +
      facet_wrap(~name, ncol = 1, scales = "free_y") + labs(x = "day", y = NULL)
  })

  output$dt_valid <- renderDT({
    a <- if (file.exists(ANCHOR_FILE)) read.csv(ANCHOR_FILE) else
      data.frame(note = "run Rscript hypo_validate.R to create hypo_validation_anchors.csv")
    datatable(a, options = list(pageLength = 50), rownames = FALSE)
  })
}

shinyApp(ui, server)
