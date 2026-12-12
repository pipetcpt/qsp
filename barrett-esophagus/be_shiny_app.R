## ============================================================================
## Barrett's Esophagus QSP — Shiny dashboard (v2, 2026-12-12)
## Tabs: Patient profile · PK & acid PD · Reflux & mucosal PD · Clinical
##       endpoints · Scenario comparison · Biomarkers · Virtual population ·
##       Calibration
## Run:  shiny::runApp("be_shiny_app.R")   (be_mrgsolve_model.R alongside)
## Needs: shiny, mrgsolve, dplyr, ggplot2 (base shiny only; no extra UI packages)
## ============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "be_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "be_mrgsolve_model.R"), local = FALSE)

ACID_CHOICES <- c("None", "Esomeprazole 20 mg QD", "Esomeprazole 40 mg QD",
                  "Esomeprazole 20 mg BID", "Esomeprazole 40 mg BID",
                  "Vonoprazan 20 mg QD", "Vonoprazan 40 mg QD")
ASA_CHOICES  <- c("None", "Aspirin 81 mg QD", "Aspirin 300 mg QD", "Aspirin 325 mg QD")
CYP_CHOICES  <- c("Normal (NM)" = 1, "Rapid/ultrarapid (RM/UM)" = 1.6,
                  "Intermediate (IM)" = 0.55, "Poor (PM)" = 0.2)
STATE_COLS <- c(NDBE = "#7fb3d5", LGD = "#f7dc6f", HGD = "#eb984e",
                EAC = "#c0392b", "Remission (CE-IM)" = "#58d68d")

make_reg <- function(acid, asa) {
  nm <- c(acid, asa); nm <- nm[nm != "None"]
  if (length(nm) == 0) list() else do.call(be_reg, as.list(nm))
}

ui <- fluidPage(
  titlePanel("Barrett's esophagus QSP model (v2)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("histo", "Histology at start",
                  c("NDBE", "Confirmed LGD", "HGD", "HGD with intramucosal cancer")),
      numericInput("len", "Segment length, Prague M (cm)", 3, min = 1, max = 15, step = 0.5),
      radioButtons("sex", "Sex", c(Male = 1, Female = 0), inline = TRUE),
      numericInput("age", "Age (y)", 60, min = 30, max = 85),
      checkboxInput("smk", "Current or former smoker", FALSE),
      numericInput("aet0", "Off-therapy oesophageal AET (% time pH<4)", 12, min = 1, max = 50),
      numericInput("dger0", "Off-therapy bile reflux (% time)", 30, min = 1, max = 80),
      selectInput("cyp", "CYP2C19 phenotype", CYP_CHOICES),
      sliderInput("frail", "Individual risk multiplier (frailty)", 0.2, 5, 1, step = 0.1),
      h4("Treatment"),
      selectInput("acid", "Acid suppression", ACID_CHOICES, selected = "Esomeprazole 40 mg QD"),
      selectInput("asa", "Aspirin", ASA_CHOICES),
      checkboxInput("surg", "Antireflux surgery (fundoplication)", FALSE),
      conditionalPanel("input.surg", numericInput("tsurg", "Surgery at year", 1, min = 0, max = 10, step = 0.5)),
      checkboxInput("emr", "EMR of visible lesion at day 0", FALSE),
      numericInput("nrfa", "RFA sessions (0, 2, 4, 9, 12 months ...)", 0, min = 0, max = 5),
      sliderInput("years", "Horizon (years)", 1, 15, 10),
      checkboxInput("gastrin", "Hypothesis: trophic gastrin effect on progression", FALSE)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1. Patient profile",
          br(), tableOutput("profile_tab"),
          plotOutput("profile_plot", height = 300),
          helpText("Drive D = floor + PHI x inflammation + PSI x PGE2 (1 = untreated reference patient).",
                   "Risk multipliers per Krishnamoorthi 2018: male OR 2.16, smoking 1.47, +3 %/year of age, 1.25 per cm.")),
        tabPanel("2. PK & acid PD",
          br(), plotOutput("pk_plot", height = 520), tableOutput("pk_tab")),
        tabPanel("3. Reflux & mucosal PD",
          br(), plotOutput("pd_plot", height = 520)),
        tabPanel("4. Clinical endpoints",
          br(), plotOutput("state_plot", height = 320), plotOutput("cum_plot", height = 280),
          tableOutput("end_tab")),
        tabPanel("5. Scenario comparison",
          br(), actionButton("run_sc", "Run the 11 reference scenarios"),
          plotOutput("sc_plot", height = 440), tableOutput("sc_tab")),
        tabPanel("6. Biomarkers",
          br(), plotOutput("bio_plot", height = 520)),
        tabPanel("7. Virtual population",
          br(), numericInput("npop", "Patients", 100, min = 20, max = 500),
          actionButton("run_pop", "Simulate population with the selected treatment"),
          plotOutput("pop_plot", height = 380), tableOutput("pop_tab")),
        tabPanel("8. Calibration",
          br(), helpText("Checks from be_validate() (be_calibration.csv). Rerun with Rscript be_mrgsolve_model.R."),
          tableOutput("cal_tab"))
      )
    )
  )
)

server <- function(input, output, session) {

  pat <- reactive({
    h <- switch(input$histo, "NDBE" = c(0, 0, 0), "Confirmed LGD" = c(1, 0, 0),
                "HGD" = c(0, 1, 0), "HGD with intramucosal cancer" = c(0, 0.6, 0.4))
    data.frame(ID = 1, SEXM = as.numeric(input$sex), AGE0 = input$age, SMK = as.numeric(input$smk),
               LEN0 = input$len, AET0 = input$aet0, DGER0 = input$dger0, FRAIL = input$frail,
               CYP = as.numeric(input$cyp), KMULT = 1, P0L = h[1], P0H = h[2], P0C = h[3])
  })
  reg <- reactive(make_reg(input$acid, input$asa))
  extra <- reactive({
    p <- list(KAPG = if (isTRUE(input$gastrin)) 0.1 else 0)
    if (isTRUE(input$surg)) p <- c(p, list(SURG = 1, TSURG = 365.25 * input$tsurg))
    p
  })
  abl_days <- reactive({
    n <- input$nrfa; if (is.na(n) || n <= 0) return(numeric(0))
    c(0, 60, 120, 270, 365)[seq_len(min(n, 5))] + if (isTRUE(input$emr)) 60 else 0
  })

  sim <- reactive({
    be_sim(reg(), idata = pat(), years = input$years, delta = 14, par = extra(),
           abl = abl_days(), emr = if (isTRUE(input$emr)) 0 else numeric(0))
  })
  sim0 <- reactive({   # same patient, no treatment at all
    be_sim(list(), idata = pat(), years = input$years, delta = 14, par = list(KAPG = extra()$KAPG))
  })

  ## ---- 1 profile ------------------------------------------------------------
  output$profile_tab <- renderTable({
    p <- pat(); s <- sim(); s0 <- sim0()
    prm <- p$FRAIL * 2.16^(p$SEXM - 1) * 1.03^(p$AGE0 - 60) * 1.47^p$SMK
    data.frame(
      Quantity = c("Risk multiplier vs 60-y male non-smoker", "Segment-length multiplier",
                   "Drive D untreated", "Drive D on selected treatment (year 1)",
                   paste0(input$years, "-y HGD/EAC risk untreated (%)"),
                   paste0(input$years, "-y HGD/EAC risk on treatment (%)")),
      Value = c(round(prm, 2), round(1.25^(p$LEN0 - 3), 2), round(s0$DRIVE[1], 3),
                round(s$DRIVE[which.min(abs(s$time - 365))], 3),
                round(100 * tail(s0$CUM_HE, 1), 2), round(100 * tail(s$CUM_HE, 1), 2)))
  })
  output$profile_plot <- renderPlot({
    s <- sim(); s0 <- sim0()
    d <- rbind(data.frame(t = s0$time / 365.25, v = 100 * s0$CUM_HE, arm = "Untreated"),
               data.frame(t = s$time / 365.25, v = 100 * s$CUM_HE, arm = "Selected treatment"))
    ggplot(d, aes(t, v, colour = arm)) + geom_line(linewidth = 1) +
      labs(x = "Years", y = "Cumulative HGD/EAC (%)", colour = NULL) + theme_minimal(13)
  })

  ## ---- 2 PK -----------------------------------------------------------------
  pk <- reactive({
    r <- reg(); validate(need(length(r) > 0, "Select a drug to see PK."))
    p <- pat()
    be_mod %>% param(PKMODE = 1, CYP = p$CYP, AET0 = p$AET0, DGER0 = p$DGER0) %>%
      mrgsim_e(be_dose_ev(r, 7), end = 7, delta = 1 / 96, obsonly = TRUE) %>% as.data.frame()
  })
  output$pk_plot <- renderPlot({
    o <- pk()
    d <- rbind(data.frame(t = o$time * 24, v = o$ESO_ngmL, k = "Esomeprazole (ng/mL)"),
               data.frame(t = o$time * 24, v = o$VPZ_ngmL, k = "Vonoprazan (ng/mL)"),
               data.frame(t = o$time * 24, v = 1000 * o$ASA_mgL, k = "Aspirin (ng/mL)"),
               data.frame(t = o$time * 24, v = 100 * o$PUMPf, k = "Functional proton pumps (%)"),
               data.frame(t = o$time * 24, v = 100 * o$HTRinst, k = "Intragastric pH>4 (instantaneous, %)"),
               data.frame(t = o$time * 24, v = 100 * o$COXinh, k = "Mucosal COX inhibition (%)"))
    ggplot(d, aes(t, v)) + geom_line(colour = "#2471a3") + facet_wrap(~k, scales = "free_y", ncol = 2) +
      labs(x = "Hours", y = NULL) + theme_minimal(12)
  })
  output$pk_tab <- renderTable({
    o <- pk(); day <- function(d) o[o$time > d - 1 & o$time <= d, ]
    data.frame(Day = 1:7, `pH>4 holding (%)` = sapply(1:7, function(d) round(100 * mean(day(d)$HTRinst), 1)),
               `COX inhibition (%)` = sapply(1:7, function(d) round(100 * mean(day(d)$COXinh), 1)),
               check.names = FALSE)
  })

  ## ---- 3 PD -------------------------------------------------------------------
  output$pd_plot <- renderPlot({
    s <- sim(); s <- s[s$time <= 730, ]
    d <- rbind(data.frame(t = s$time, v = s$AET, k = "Oesophageal acid exposure (% time pH<4)"),
               data.frame(t = s$time, v = s$DGER, k = "Bile reflux (% time)"),
               data.frame(t = s$time, v = s$INJ, k = "Epithelial injury (rel.)"),
               data.frame(t = s$time, v = s$INFL, k = "Mucosal inflammation (rel.)"),
               data.frame(t = s$time, v = s$PGE2rel, k = "Tissue PGE2 (rel.)"),
               data.frame(t = s$time, v = s$DRIVE, k = "Progression drive D"))
    ggplot(d, aes(t, v)) + geom_line(colour = "#7d3c98", linewidth = 1) +
      facet_wrap(~k, scales = "free_y", ncol = 2) + expand_limits(y = 0) +
      labs(x = "Days", y = NULL) + theme_minimal(12)
  })

  ## ---- 4 endpoints -------------------------------------------------------------
  output$state_plot <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(t = s$time / 365.25, p = s$P_NDBE, st = "NDBE"),
               data.frame(t = s$time / 365.25, p = s$P_LGD, st = "LGD"),
               data.frame(t = s$time / 365.25, p = s$P_HGD, st = "HGD"),
               data.frame(t = s$time / 365.25, p = s$P_EAC, st = "EAC"),
               data.frame(t = s$time / 365.25, p = s$P_CEIM, st = "Remission (CE-IM)"))
    d$st <- factor(d$st, names(STATE_COLS))
    ggplot(d, aes(t, 100 * p, fill = st)) + geom_area() + scale_fill_manual(values = STATE_COLS) +
      labs(x = "Years", y = "Probability (%)", fill = NULL, title = "Histological state") + theme_minimal(12)
  })
  output$cum_plot <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(t = s$time / 365.25, v = 100 * s$CUM_HE, k = "HGD or EAC"),
               data.frame(t = s$time / 365.25, v = 100 * s$CUM_EAC, k = "EAC"),
               data.frame(t = s$time / 365.25, v = 100 * s$CUM_STR, k = "Stricture after RFA"))
    ggplot(d, aes(t, v, colour = k)) + geom_line(linewidth = 1) +
      labs(x = "Years", y = "Cumulative incidence (%)", colour = NULL) + theme_minimal(12)
  })
  output$end_tab <- renderTable({
    s <- sim(); pick <- function(y) s[which.min(abs(s$time - 365.25 * y)), ]
    yy <- unique(pmin(c(1, 3, 5, 10), input$years))
    data.frame(Year = yy,
               `HGD/EAC (%)` = sapply(yy, function(y) round(100 * pick(y)$CUM_HE, 2)),
               `EAC (%)` = sapply(yy, function(y) round(100 * pick(y)$CUM_EAC, 2)),
               `Free of dysplasia (%)` = sapply(yy, function(y) round(100 * pick(y)$P_CED, 1)),
               `CE-IM (%)` = sapply(yy, function(y) round(100 * pick(y)$P_CEIM, 1)),
               `Expected Prague M (cm)` = sapply(yy, function(y) round(pick(y)$LEN_exp, 2)),
               check.names = FALSE)
  })

  ## ---- 5 scenarios -----------------------------------------------------------
  sc <- eventReactive(input$run_sc, be_scenarios(10, 30), ignoreNULL = FALSE)
  output$sc_plot <- renderPlot({
    d <- sc()
    ggplot(d, aes(time / 365.25, 100 * CUM_HE, colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Years", y = "Cumulative HGD/EAC (%)", colour = NULL) + theme_minimal(12) +
      theme(legend.position = "bottom", legend.text = element_text(size = 9)) +
      guides(colour = guide_legend(ncol = 2))
  })
  output$sc_tab <- renderTable({
    d <- sc(); d <- d[d$time == max(d$time), ]
    data.frame(Scenario = d$scenario, `AET (%)` = round(d$AET, 2), `Drive D` = round(d$DRIVE, 3),
               `10-y HGD/EAC (%)` = round(100 * d$CUM_HE, 2), `10-y EAC (%)` = round(100 * d$CUM_EAC, 2),
               `CE-IM (%)` = round(100 * d$P_CEIM, 1), check.names = FALSE)
  })

  ## ---- 6 biomarkers ----------------------------------------------------------
  output$bio_plot <- renderPlot({
    s <- sim()
    d <- rbind(data.frame(t = s$time / 365.25, v = s$GASTRIN, k = "Fasting gastrin (pg/mL)"),
               data.frame(t = s$time / 365.25, v = s$PGE2rel, k = "Tissue PGE2 (rel. to untreated)"),
               data.frame(t = s$time / 365.25, v = s$AET, k = "AET (% time pH<4)"),
               data.frame(t = s$time / 365.25, v = s$LEN_exp, k = "Expected Prague M (cm)"),
               data.frame(t = s$time / 365.25, v = s$SYMPT, k = "Reflux symptom index (0-10)"),
               data.frame(t = s$time / 365.25, v = 100 * (s$P_LGD + s$P_HGD + s$P_EAC), k = "Any dysplasia or cancer (%)"))
    ggplot(d, aes(t, v)) + geom_line(colour = "#117864", linewidth = 1) +
      facet_wrap(~k, scales = "free_y", ncol = 2) + expand_limits(y = 0) +
      labs(x = "Years", y = NULL) + theme_minimal(12)
  })

  ## ---- 7 population ------------------------------------------------------------
  popsim <- eventReactive(input$run_pop, {
    p <- pat()
    pop <- be_population(input$npop, seed = 42, len_med = p$LEN0, p0l = p$P0L, p0h = p$P0H)
    pop$P0C <- p$P0C
    rbind(cbind(arm = "Selected treatment", be_sim(reg(), idata = pop, years = input$years, delta = 180,
                     par = extra(), abl = abl_days(), emr = if (isTRUE(input$emr)) 0 else numeric(0))),
          cbind(arm = "Untreated", be_sim(list(), idata = pop, years = input$years, delta = 180,
                     par = list(KAPG = extra()$KAPG))))
  })
  output$pop_plot <- renderPlot({
    d <- popsim(); d <- d[d$time == max(d$time), ]
    ggplot(d, aes(100 * CUM_HE, fill = arm)) + geom_histogram(bins = 30, alpha = 0.6, position = "identity") +
      labs(x = paste0(input$years, "-y HGD/EAC risk per patient (%)"), y = "Patients", fill = NULL) + theme_minimal(12)
  })
  output$pop_tab <- renderTable({
    d <- popsim(); d <- d[d$time == max(d$time), ]
    do.call(rbind, lapply(split(d, d$arm), function(x) data.frame(
      Arm = x$arm[1], `Mean risk (%)` = round(100 * mean(x$CUM_HE), 2),
      `Median (%)` = round(100 * median(x$CUM_HE), 2), `90th percentile (%)` = round(100 * quantile(x$CUM_HE, 0.9), 2),
      check.names = FALSE)))
  })

  ## ---- 8 calibration -----------------------------------------------------------
  output$cal_tab <- renderTable({
    f <- file.path(app_dir, "be_calibration.csv")
    validate(need(file.exists(f), "Run Rscript be_mrgsolve_model.R to create be_calibration.csv"))
    read.csv(f)
  })
}

shinyApp(ui, server)
