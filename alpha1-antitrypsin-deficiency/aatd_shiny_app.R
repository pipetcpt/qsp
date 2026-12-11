## ============================================================================
## Alpha-1 Antitrypsin Deficiency (PI*ZZ) — QSP Shiny dashboard
## ============================================================================
## Rebuilt 2026-12-11 during scheduled validation. The app sources
## aatd_mrgsolve_model.R, so the dashboard and the ODE model can never drift
## apart (v1 embedded a second, different copy of the model).
##
## Run with:  shiny::runApp("aatd_shiny_app.R")
##
## Tabs
##   1 Patient profile      baseline genotype, lung and liver status
##   2 Serum / ELF AAT      augmentation PK, anti-NE capacity, 11 uM threshold
##   3 Lung proteases       neutrophils, IL-8, free NE, MMP-12, Aa-Val360
##   4 Lung structure       CT lung density (PD15), FEV1, GOLD, exacerbations
##   5 Liver                Z-AAT polymer, globule score, ER stress, ALT, METAVIR
##   6 Scenario comparison  the nine treatment scenarios side by side
##   7 Virtual trial        RAPID-style two-arm trial in a virtual population
##   8 Calibration          the 30 calibration / held-out checks
## ============================================================================

library(shiny)

## shiny::runApp() sets the working directory to the app folder
source("aatd_mrgsolve_model.R", chdir = TRUE, local = FALSE)

PAL <- c(untreated = "#C62828", treated = "#1565C0", second = "#2E7D32",
         grey = "#757575")

## ---------------------------------------------------------------------------
## UI
## ---------------------------------------------------------------------------

ui <- fluidPage(
  titlePanel("Alpha-1 antitrypsin deficiency (PI*ZZ) — QSP model v2.0"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("dens0", "Baseline CT lung density PD15 (g/L)",
                  20, 60, 45, step = 1),
      sliderInput("fev10", "Baseline FEV1 (L)", 0.8, 3.2, 1.70, step = 0.05),
      sliderInput("fib0", "Baseline METAVIR fibrosis stage", 0, 4, 2, step = 1),
      selectInput("smoke", "Smoking status",
                  c("Never / ex-smoker" = 1, "Current smoker" = 2.5)),
      sliderInput("synz", "Endogenous Z-AAT secretion (umol/d)",
                  1.0, 5.0, 2.55, step = 0.05),
      hr(),
      h4("Treatment"),
      checkboxInput("aug_on", "A1PI augmentation (IV)", TRUE),
      sliderInput("aug_dose", "A1PI dose (mg/kg)", 30, 250, 60, step = 10),
      selectInput("aug_int", "A1PI interval",
                  c("weekly" = 7, "every 2 weeks" = 14, "every 4 weeks" = 28)),
      checkboxInput("sir_on", "Fazirsiran 200 mg SC (siRNA)", FALSE),
      checkboxInput("nei_on", "Alvelestat (oral NE inhibitor)", FALSE),
      sliderInput("nei_dose", "Alvelestat dose (mg bid)", 60, 240, 240,
                  step = 60),
      hr(),
      sliderInput("years", "Simulation horizon (years)", 1, 10, 5, step = 1),
      helpText("The treated arm uses the options above; the untreated arm is",
               "the same patient with no therapy.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1 Patient profile",
                 br(), verbatimTextOutput("profile"),
                 plotOutput("profile_plot", height = "330px")),
        tabPanel("2 Serum / ELF AAT",
                 br(), plotOutput("pk_plot", height = "560px"),
                 verbatimTextOutput("pk_txt")),
        tabPanel("3 Lung proteases",
                 br(), plotOutput("prot_plot", height = "560px"),
                 verbatimTextOutput("prot_txt")),
        tabPanel("4 Lung structure",
                 br(), plotOutput("lung_plot", height = "560px"),
                 verbatimTextOutput("lung_txt")),
        tabPanel("5 Liver",
                 br(), plotOutput("liver_plot", height = "560px"),
                 verbatimTextOutput("liver_txt")),
        tabPanel("6 Scenario comparison",
                 br(), plotOutput("scen_plot", height = "520px"),
                 tableOutput("scen_tab")),
        tabPanel("7 Virtual trial",
                 br(),
                 fluidRow(
                   column(4, sliderInput("n_pop", "Patients per arm", 20, 200,
                                         60, step = 20)),
                   column(4, sliderInput("trial_yr", "Trial duration (years)",
                                         1, 4, 2, step = 1)),
                   column(4, actionButton("run_trial", "Run virtual trial",
                                          class = "btn-primary"))),
                 plotOutput("trial_plot", height = "420px"),
                 verbatimTextOutput("trial_txt")),
        tabPanel("8 Calibration",
                 br(), tableOutput("calib"))
      )
    )
  )
)

## ---------------------------------------------------------------------------
## Server
## ---------------------------------------------------------------------------

server <- function(input, output, session) {

  pars <- reactive(list(
    DENS0 = input$dens0, FEV10 = input$fev10, FIB0 = input$fib0,
    SMOKE = as.numeric(input$smoke), SYN_Z = input$synz))

  horizon <- reactive(365 * input$years)

  tx_events <- reactive({
    e <- NULL
    add <- function(x) if (is.null(e)) x else e + x
    if (isTRUE(input$aug_on))
      e <- add(aatd_augment(input$aug_dose, as.numeric(input$aug_int),
                            end = horizon()))
    if (isTRUE(input$sir_on)) e <- add(aatd_fazirsiran(200, end = horizon()))
    if (isTRUE(input$nei_on))
      e <- add(aatd_alvelestat(input$nei_dose, end = horizon()))
    e
  })

  untreated <- reactive(aatd_run(end = horizon(), delta = 7, param = pars()))
  treated   <- reactive({
    ev <- tx_events()
    d  <- aatd_run(events = ev, end = horizon(), delta = 7, param = pars())
    d[!duplicated(d$time), ]
  })
  has_tx <- reactive(!is.null(tx_events()))

  two <- function(col, ylab, main, hline = NULL, logy = FALSE) {
    u <- untreated(); t <- treated()
    yr_u <- u$time / 365; yr_t <- t$time / 365
    rng <- range(c(u[[col]], t[[col]], hline), na.rm = TRUE)
    plot(yr_u, u[[col]], type = "l", lwd = 2, col = PAL["untreated"],
         ylim = rng, xlab = "Years", ylab = ylab, main = main,
         log = if (logy) "y" else "")
    if (has_tx()) lines(yr_t, t[[col]], lwd = 2, col = PAL["treated"])
    if (!is.null(hline))
      abline(h = hline, lty = 2, col = PAL["grey"])
    legend("topright", bty = "n", lwd = 2,
           col = c(PAL["untreated"], PAL["treated"]),
           legend = c("untreated", "treated"))
  }

  ## -- 1 patient profile ----------------------------------------------------
  output$profile <- renderPrint({
    u <- untreated()[1, ]
    cat("PI*ZZ patient at baseline\n")
    cat(sprintf("  serum AAT            %6.1f mg/dL (%.2f uM antigenic)\n",
                u$SERUM_MGDL, u$SERUM_UM))
    cat(sprintf("  anti-NE capacity     %6.2f uM   (protective threshold 11 uM)\n",
                u$ANTINE_UM))
    cat(sprintf("  ELF AAT              %6.2f uM   free NE %6.1f nM\n",
                u$ELF_UM, u$NE))
    cat(sprintf("  CT density PD15      %6.1f g/L  emphysema index %.0f %%\n",
                u$DENS, u$EMPH))
    cat(sprintf("  FEV1                 %6.2f L    (%.0f %% predicted, GOLD %d)\n",
                u$FEV1, u$FEV1_PCT, u$GOLD))
    cat(sprintf("  liver globule score  %6.2f /9   ALT %.0f U/L  METAVIR F%.1f\n",
                u$GLOBULE, u$ALT, u$FIB))
    cat(sprintf("\nTreatment arm: %s\n",
                if (has_tx()) paste(c(
                  if (input$aug_on) sprintf("A1PI %g mg/kg q%sd", input$aug_dose,
                                            input$aug_int),
                  if (input$sir_on) "fazirsiran 200 mg SC",
                  if (input$nei_on) sprintf("alvelestat %g mg bid",
                                            input$nei_dose)),
                  collapse = " + ") else "none"))
  })

  output$profile_plot <- renderPlot({
    par(mfrow = c(1, 3), mar = c(4, 4, 3, 1))
    two("SERUM_MGDL", "mg/dL", "Serum AAT", hline = 57)
    two("DENS", "g/L", "CT lung density (PD15)")
    two("FIB", "stage", "METAVIR fibrosis")
  })

  ## -- 2 PK -----------------------------------------------------------------
  output$pk_plot <- renderPlot({
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    two("SERUM_UM", "uM", "Serum AAT (antigenic)")
    two("ANTINE_UM", "uM", "Serum anti-NE capacity", hline = 11)
    two("ELF_UM", "uM", "ELF AAT (total)")
    two("ELF_ACT", "uM", "ELF AAT (anti-NE active)")
  })
  output$pk_txt <- renderPrint({
    t <- treated(); u <- untreated()
    cat(sprintf("Treated arm, final year: serum AAT %.1f-%.1f uM, ",
                min(tail(t$SERUM_UM, 52)), max(tail(t$SERUM_UM, 52))))
    cat(sprintf("anti-NE trough %.1f uM (threshold 11 uM: %s)\n",
                min(tail(t$ANTINE_UM, 52)),
                ifelse(min(tail(t$ANTINE_UM, 52)) >= 11, "met", "not met")))
    cat(sprintf("Untreated: serum AAT %.1f uM, anti-NE %.1f uM, ELF %.2f uM\n",
                u$SERUM_UM[1], u$ANTINE_UM[1], u$ELF_UM[1]))
    cat("Calibration: Wewers 1987 NEJM — PI*ZZ 30 mg/dL and 5.4 uM anti-NE;",
        "on 60 mg/kg weekly, trough 126 mg/dL and 13.3 uM.\n")
  })

  ## -- 3 proteases ----------------------------------------------------------
  output$prot_plot <- renderPlot({
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    two("NE", "nM", "Free neutrophil elastase (ELF)")
    two("PMN", "relative", "Lung neutrophils")
    two("MMP12", "relative", "MMP-12")
    two("VAL360", "nM", "Plasma Aa-Val360 (NE activity)")
  })
  output$prot_txt <- renderPrint({
    u <- untreated(); t <- treated()
    cat(sprintf("Free NE: untreated %.0f nM; treated %.0f nM (%.0f %% lower)\n",
                u$NE[1], tail(t$NE, 1),
                100 * (1 - tail(t$NE, 1) / u$NE[1])))
    cat(sprintf("Aa-Val360: untreated %.0f nM; treated %.0f nM\n",
                u$VAL360[1], tail(t$VAL360, 1)))
    cat("Note: fazirsiran lowers endogenous Z-AAT, so ELF anti-NE capacity",
        "falls and free NE rises unless A1PI is co-administered.\n")
  })

  ## -- 4 lung structure ------------------------------------------------------
  output$lung_plot <- renderPlot({
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    two("DENS", "g/L", "CT lung density PD15 (TLC)")
    two("FEV1", "L", "FEV1")
    two("FEV1_PCT", "% predicted", "FEV1 % predicted", hline = c(80, 50, 30))
    two("EXAC", "per year", "Exacerbation rate")
  })
  output$lung_txt <- renderPrint({
    u <- untreated(); t <- treated()
    su <- aatd_slope(u, "DENS"); st <- aatd_slope(t, "DENS")
    fu <- -1000 * aatd_slope(u, "FEV1"); ft <- -1000 * aatd_slope(t, "FEV1")
    cat(sprintf("Lung density slope: untreated %+.2f g/L/yr, treated %+.2f g/L/yr (difference %.2f)\n",
                su, st, st - su))
    cat(sprintf("FEV1 decline: untreated %.0f mL/yr, treated %.0f mL/yr\n",
                fu, ft))
    cat("Calibration: RAPID (Chapman 2015) -2.19 vs -1.45 g/L/yr;",
        "NHLBI Registry FEV1 decline 54 mL/yr.\n")
  })

  ## -- 5 liver ---------------------------------------------------------------
  output$liver_plot <- renderPlot({
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    two("GLOBULE", "score 0-9", "Hepatic globule burden (PAS-D)")
    two("LIVER_Z", "% of untreated", "Liver Z-AAT")
    two("ALT", "U/L", "Serum ALT", hline = 40)
    two("FIB", "stage", "METAVIR fibrosis stage")
  })
  output$liver_txt <- renderPrint({
    u <- untreated(); t <- treated()
    cat(sprintf("Globule score: %.2f -> %.2f (untreated %.2f)\n",
                t$GLOBULE[1], tail(t$GLOBULE, 1), tail(u$GLOBULE, 1)))
    cat(sprintf("ALT: %.0f -> %.0f U/L; METAVIR %.2f -> %.2f (untreated %.2f)\n",
                t$ALT[1], tail(t$ALT, 1), t$FIB[1], tail(t$FIB, 1),
                tail(u$FIB, 1)))
    cat("Calibration: fazirsiran (Strnad 2022 NEJM) — liver Z-AAT -83 %,",
        "globule score 7.4 -> 2.3, ALT normalised.\n")
    cat("A fraction IRR_FRAC of established fibrosis is treated as scar that",
        "does not regress.\n")
  })

  ## -- 6 scenarios -----------------------------------------------------------
  scen <- reactive({
    d <- aatd_run_scenarios(end = horizon(), delta = 28)
    d[!duplicated(d[, c("Scenario", "time")]), ]
  })
  output$scen_plot <- renderPlot({
    d <- scen(); sc <- unique(d$Scenario)
    cols <- hcl.colors(length(sc), "Dark 3")
    par(mfrow = c(2, 2), mar = c(4, 4, 3, 1))
    for (v in c("DENS", "FEV1", "NE", "FIB")) {
      plot(NA, xlim = c(0, input$years), ylim = range(d[[v]]),
           xlab = "Years", ylab = v,
           main = c(DENS = "CT lung density (g/L)", FEV1 = "FEV1 (L)",
                    NE = "Free NE (nM)", FIB = "METAVIR stage")[v])
      for (i in seq_along(sc)) {
        s <- d[d$Scenario == sc[i], ]
        lines(s$time / 365, s[[v]], col = cols[i], lwd = 2)
      }
      if (v == "DENS")
        legend("bottomleft", legend = sc, col = cols, lwd = 2, bty = "n",
               cex = 0.65)
    }
  })
  output$scen_tab <- renderTable({
    d <- scen()
    e <- d[d$time == max(d$time), ]
    e <- e[!duplicated(e$Scenario), ]
    data.frame(Scenario = e$Scenario,
               `Serum AAT (uM)` = round(e$SERUM_UM, 1),
               `ELF AAT (uM)` = round(e$ELF_UM, 2),
               `Free NE (nM)` = round(e$NE, 0),
               `PD15 (g/L)` = round(e$DENS, 1),
               `FEV1 (L)` = round(e$FEV1, 2),
               `Globule (0-9)` = round(e$GLOBULE, 2),
               `ALT (U/L)` = round(e$ALT, 0),
               METAVIR = round(e$FIB, 2), check.names = FALSE)
  })

  ## -- 7 virtual trial -------------------------------------------------------
  trial <- eventReactive(input$run_trial, {
    end <- 365 * input$trial_yr
    pop <- aatd_pop(n = input$n_pop)
    pl  <- aatd_trial(pop, NULL, end = end, delta = 28)
    tr  <- aatd_trial(pop, aatd_augment(60, 7, end = end), end = end,
                      delta = 28)
    list(pl = aatd_slopes(pl, "DENS"), tr = aatd_slopes(tr, "DENS"),
         pl_raw = pl, tr_raw = tr)
  }, ignoreNULL = FALSE)

  output$trial_plot <- renderPlot({
    tt <- trial()
    par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    boxplot(list(placebo = tt$pl, `A1PI 60 mg/kg/wk` = tt$tr),
            ylab = "CT density slope (g/L/yr)",
            main = "Virtual RAPID-style trial", col = c("#EF9A9A", "#90CAF9"))
    abline(h = c(-2.19, -1.45), lty = 2, col = c(PAL["untreated"],
                                                 PAL["treated"]))
    legend("bottomright", legend = c("RAPID placebo -2.19",
                                     "RAPID A1PI -1.45"),
           lty = 2, col = c(PAL["untreated"], PAL["treated"]), bty = "n",
           cex = 0.8)
    plot(density(tt$tr - tt$pl), main = "Per-patient treatment difference",
         xlab = "g/L/yr", lwd = 2, col = PAL["second"])
    abline(v = 0.74, lty = 2)
  })
  output$trial_txt <- renderPrint({
    tt <- trial()
    cat(sprintf("n = %d per arm, %d years\n", length(tt$pl), input$trial_yr))
    cat(sprintf("placebo  %+.2f g/L/yr (SD %.2f)   [RAPID -2.19]\n",
                mean(tt$pl), sd(tt$pl)))
    cat(sprintf("A1PI     %+.2f g/L/yr (SD %.2f)   [RAPID -1.45]\n",
                mean(tt$tr), sd(tt$tr)))
    d <- tt$tr - tt$pl
    cat(sprintf("difference %.2f g/L/yr (95 %% CI %.2f to %.2f)   [RAPID 0.74, 0.06-1.42]\n",
                mean(d), mean(d) - 1.96 * sd(d) / sqrt(length(d)),
                mean(d) + 1.96 * sd(d) / sqrt(length(d))))
  })

  ## -- 8 calibration ---------------------------------------------------------
  output$calib <- renderTable({
    f <- "aatd_calibration.csv"
    if (!file.exists(f)) return(data.frame(
      note = "Run main_aatd('.') to generate aatd_calibration.csv"))
    d <- read.csv(f, stringsAsFactors = FALSE)
    d$pass <- ifelse(d$pass == "TRUE" | d$pass == TRUE, "PASS", "FAIL")
    d[, c("check", "observed", "model", "tolerance", "pass", "kind", "source")]
  })
}

shinyApp(ui, server)
