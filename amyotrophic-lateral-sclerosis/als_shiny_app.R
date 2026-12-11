## =============================================================================
## ALS QSP model v2.0 — Shiny dashboard
## Sources als_mrgsolve_model.R (same directory); no second copy of the model.
## Run:  shiny::runApp("amyotrophic-lateral-sclerosis/als_shiny_app.R")
##   or  Rscript -e 'shiny::runApp("als_shiny_app.R", port = 3838)'
## Packages: shiny, mrgsolve, dplyr, ggplot2
## =============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
mf <- file.path(app_dir, "als_mrgsolve_model.R")
if (!file.exists(mf)) mf <- "als_mrgsolve_model.R"
if (!file.exists(mf)) mf <- file.path("amyotrophic-lateral-sclerosis", "als_mrgsolve_model.R")
source(mf)
cal_file <- file.path(dirname(mf), "als_calibration.csv")

regimens <- c("Riluzole 50 mg BID" = "riluzole",
              "Edaravone IV cycles" = "edaravone",
              "Edaravone oral daily" = "edaravone_oral",
              "PB-TURSO 3 g/1 g BID" = "pbturso",
              "Tofersen 100 mg IT (SOD1-ALS only)" = "tofersen")

theme_set(theme_bw(base_size = 13))

## patient parameters from inputs -------------------------------------------------
patient_pars <- function(input) {
  bul <- input$onset == "bulbar"
  sod1 <- input$genotype != "tdp"
  p <- list(SOD1ALS = as.numeric(sod1),
            KSPR = als_pop_base$kspr * input$spread,
            KINJ = als_pop_base$kinj * input$inj * (if (bul) als_pop_base$bulbar_inj else 1),
            FC = input$reserve,
            FRC = input$reserve + (if (bul) als_pop_base$frc_off[2] else als_pop_base$frc_off[1]),
            FR0 = if (bul) als_pop_base$fr0[2] else als_pop_base$fr0[1],
            GAM_A = als_pop_base$gam, GAM_F = als_pop_base$gamf)
  if (input$genotype == "sod1_fast") { p$KSPR <- p$KSPR * 1.6; p$KINJ <- p$KINJ * 1.0 }
  if (input$genotype == "sod1_slow") { p$KSPR <- p$KSPR * 0.5; p$KINJ <- p$KINJ * 0.35 }
  p
}

ui <- fluidPage(
  titlePanel("ALS QSP model v2.0 — motor-unit loss, biomarkers and drug effects"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      selectInput("genotype", "Genotype",
                  c("Sporadic / TDP-43 ALS" = "tdp", "SOD1-ALS, fast variant (A4V-like)" = "sod1_fast",
                    "SOD1-ALS, slower variant" = "sod1_slow")),
      radioButtons("onset", "Site of onset", c("Limb" = "limb", "Bulbar" = "bulbar"), inline = TRUE),
      sliderInput("spread", "Proteinopathy spread rate (x typical)", 0.4, 2.5, 1, 0.1),
      sliderInput("inj", "Motor-unit injury rate (x typical)", 0.4, 2.5, 1, 0.1),
      sliderInput("reserve", "Reinnervation reserve threshold (FC)", 0.45, 0.80, 0.62, 0.01),
      sliderInput("fvc_death", "FVC at death / tracheostomy / PAV (%)", 15, 40, 28, 1),
      h4("Treatment"),
      sliderInput("start", "Treatment start (months after onset)", 0, 30, 12, 1),
      sliderInput("years", "Follow-up after start (years)", 0.5, 4, 2, 0.5),
      checkboxGroupInput("reg", "Regimen", regimens, selected = "riluzole"),
      radioButtons("hyp", "Edaravone / PB-TURSO effect size",
                   c("Consensus (negative trials)" = "consensus", "Pivotal (MCI186-19, CENTAUR)" = "pivotal")),
      helpText("Tofersen acts only through SOD1; it has no effect in TDP-43 ALS.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile",
                 br(), tableOutput("profile"), plotOutput("nat_plot", height = 380),
                 helpText("Untreated natural history from the model start: proteinopathy spreads, healthy motor units are injured and degenerate; symptoms begin when the reinnervation reserve is spent.")),
        tabPanel("Pharmacokinetics",
                 br(), selectInput("pkdrug", "Drug", c("Riluzole (ng/mL)" = "C_RIL", "Edaravone (ng/mL)" = "C_EDA",
                                                       "Phenylbutyrate (ug/mL)" = "C_PB", "Tofersen CNS tissue (mg)" = "T_CNS")),
                 sliderInput("pkdays", "Days shown from treatment start", 1, 120, 14, 1),
                 plotOutput("pk_plot", height = 380), tableOutput("pk_table")),
        tabPanel("PD: stress pathways",
                 br(), plotOutput("pd_plot", height = 460),
                 helpText("GLU, OX and ER are 1 in an untreated patient; drugs lower them. MIC follows the degeneration flux. CSF SOD1 is the tofersen target.")),
        tabPanel("Clinical endpoints",
                 br(), plotOutput("clin_plot", height = 460), tableOutput("clin_table")),
        tabPanel("Scenario comparison",
                 br(), plotOutput("sc_plot", height = 440), tableOutput("sc_table")),
        tabPanel("Biomarkers",
                 br(), plotOutput("bio_plot", height = 460),
                 helpText("Serum NfL ~4x controls in symptomatic ALS (Lu 2015); rises ~12 months before onset (Benatar 2018).")),
        tabPanel("Virtual trial",
                 br(), fluidRow(column(4, selectInput("trial", "Trial", c(
                   "MCI186-19 (IV edaravone, 24 wk)" = "m19", "CENTAUR (PB-TURSO, 24 wk)" = "cen",
                   "VALOR faster subgroup (tofersen, 28 wk)" = "valor"))),
                   column(3, numericInput("ntrial", "Patients per arm", 60, 20, 200, 10)),
                   column(3, br(), actionButton("go", "Run virtual trial"))),
                 plotOutput("trial_plot", height = 380), tableOutput("trial_table")),
        tabPanel("Validation",
                 br(), htmlOutput("val_summary"), tableOutput("val_table"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive(patient_pars(input))
  nat <- reactive({
    o <- als_run(pars = pars(), end = 365 * 25, delta = 14)
    o$t_onset <- o$time[which(o$ALSFRS < 47.5)[1]]
    o
  })
  t0 <- reactive({
    n <- nat()
    validate(need(!is.na(n$t_onset[1]),
                  "This patient does not reach symptom onset within 25 years; increase the spread or injury rate."))
    n$t_onset[1] + input$start * 30.44
  })
  sim <- reactive({
    reg <- input$reg
    if (input$genotype == "tdp") reg <- setdiff(reg, "tofersen")
    o <- als_run(reg, t_start = t0(), days = input$years * 365, pars = pars(), hyp = input$hyp, delta = 3)
    u <- als_run(character(0), t_start = t0(), days = input$years * 365, pars = pars(), delta = 3)
    o$arm <- "Treated"; u$arm <- "Untreated"
    b <- rbind(o, u); b <- b[b$time >= t0(), ]
    b$months <- (b$time - t0()) / 30.44; b
  })

  output$profile <- renderTable({
    n <- nat(); on <- n$t_onset[1]; d <- n$time[which(n$FVC < input$fvc_death)[1]]
    g <- function(v, t) n[[v]][which.min(abs(n$time - t))]
    data.frame(Item = c("Model years from first pathology to symptom onset",
                        "Survival from onset to death/tracheostomy/PAV (months)",
                        "ALSFRS-R 12 months after onset", "FVC % 12 months after onset",
                        "Serum NfL at onset (pg/mL; controls ~11)",
                        "Pre-slope at treatment start (ALSFRS-R points/month since onset)"),
               Value = c(round(on / 365, 1), round((d - on) / 30.44, 1),
                         round(g("ALSFRS", on + 365), 1), round(g("FVC", on + 365), 1),
                         round(g("NFLS", on), 1),
                         round((48 - g("ALSFRS", t0())) / max(input$start, 0.5), 2)))
  })
  output$nat_plot <- renderPlot({
    n <- nat(); on <- n$t_onset[1]; n$m <- (n$time - on) / 30.44
    n <- n[n$m > -60 & n$m < 72, ]
    df <- rbind(data.frame(m = n$m, v = 100 * n$MN_H, s = "Healthy motor units (%)"),
                data.frame(m = n$m, v = 100 * n$PATH, s = "Proteinopathy extent (%)"),
                data.frame(m = n$m, v = n$ALSFRS * 100 / 48, s = "ALSFRS-R (% of 48)"),
                data.frame(m = n$m, v = n$FVC, s = "FVC (% predicted)"))
    ggplot(df, aes(m, v, colour = s)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = 0, linetype = 2) + geom_hline(yintercept = input$fvc_death, linetype = 3) +
      labs(x = "Months from symptom onset", y = "%", colour = NULL) + theme(legend.position = "bottom")
  })

  output$pk_plot <- renderPlot({
    reg <- input$reg; if (input$genotype == "tdp") reg <- setdiff(reg, "tofersen")
    s <- als_run(reg, t_start = 0, days = input$pkdays, pars = pars(), hyp = input$hyp,
                 delta = if (input$pkdays <= 14) 1 / 48 else 0.25)
    ggplot(s, aes(time, .data[[input$pkdrug]])) + geom_line(colour = "#1565C0", linewidth = 0.9) +
      labs(x = "Days from first dose", y = names(which(c("Riluzole (ng/mL)" = "C_RIL", "Edaravone (ng/mL)" = "C_EDA",
            "Phenylbutyrate (ug/mL)" = "C_PB", "Tofersen CNS tissue (mg)" = "T_CNS") == input$pkdrug)))
  })
  output$pk_table <- renderTable({
    data.frame(Drug = c("Riluzole", "Edaravone", "Tofersen", "Sodium phenylbutyrate"),
               Route = c("oral 50 mg BID", "IV 60 mg / 60 min, 10-of-14-day cycles", "intrathecal 100 mg, d1/15/29 then q28d", "oral 3 g BID (+TURSO 1 g)"),
               `Key PK` = c("CL/F 45 L/h, t1/2 ~11 h, F ~60 %", "CL 35.9 L/h, Vss 63 L", "CNS tissue t1/2 ~28 d (assumed)", "CL/F 8.5 L/h, t1/2 ~0.8 h"),
               Target = c("excitotoxic drive", "oxidative damage", "SOD1 mRNA", "ER / mitochondrial stress"),
               check.names = FALSE)
  })

  output$pd_plot <- renderPlot({
    s <- sim()
    df <- bind_rows(lapply(c("GLU", "OX", "ER", "MIC", "SOD1P", "STRESS"), function(v)
      data.frame(months = s$months, arm = s$arm, v = s[[v]], var = v)))
    df$var <- factor(df$var, c("GLU", "OX", "ER", "MIC", "SOD1P", "STRESS"),
                     c("Excitotoxic drive", "Oxidative damage", "ER/mito stress", "Microglial activation",
                       "SOD1 protein (CSF)", "Total injury stress"))
    ggplot(df, aes(months, v, colour = arm)) + geom_line(linewidth = 0.8) +
      facet_wrap(~var, scales = "free_y") + labs(x = "Months from treatment start", y = NULL, colour = NULL) +
      scale_colour_manual(values = c(Treated = "#1565C0", Untreated = "#C62828"))
  })

  output$clin_plot <- renderPlot({
    s <- sim()
    df <- rbind(data.frame(months = s$months, arm = s$arm, v = s$ALSFRS, var = "ALSFRS-R (0-48)"),
                data.frame(months = s$months, arm = s$arm, v = s$FVC, var = "FVC (% predicted)"),
                data.frame(months = s$months, arm = s$arm, v = 100 * s$MN_H, var = "Healthy motor units (%)"),
                data.frame(months = s$months, arm = s$arm, v = 100 * s$FUN, var = "Motor-unit function (%)"))
    ggplot(df, aes(months, v, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~var, scales = "free_y") + labs(x = "Months from treatment start", y = NULL, colour = NULL) +
      scale_colour_manual(values = c(Treated = "#1565C0", Untreated = "#C62828"))
  })
  output$clin_table <- renderTable({
    s <- sim()
    f <- function(a, m) { x <- s[s$arm == a, ]; x[which.min(abs(x$months - m)), ] }
    dt <- function(a) { x <- s[s$arm == a, ]; k <- which(x$FVC < input$fvc_death)[1]; if (is.na(k)) NA else round(x$months[k], 1) }
    data.frame(Arm = c("Treated", "Untreated"),
               `ALSFRS-R start` = round(c(f("Treated", 0)$ALSFRS, f("Untreated", 0)$ALSFRS), 1),
               `ALSFRS-R 6 mo` = round(c(f("Treated", 6)$ALSFRS, f("Untreated", 6)$ALSFRS), 1),
               `ALSFRS-R 12 mo` = round(c(f("Treated", 12)$ALSFRS, f("Untreated", 12)$ALSFRS), 1),
               `FVC 12 mo` = round(c(f("Treated", 12)$FVC, f("Untreated", 12)$FVC), 1),
               `Months to DTP` = c(dt("Treated"), dt("Untreated")), check.names = FALSE)
  })

  scen <- reactive({
    base <- list("Untreated" = character(0), "Riluzole" = "riluzole", "Edaravone IV" = "edaravone",
                 "PB-TURSO" = "pbturso", "Riluzole + edaravone + PB-TURSO" = c("riluzole", "edaravone", "pbturso"))
    if (input$genotype != "tdp") base <- c(base, list("Tofersen" = "tofersen", "Tofersen + riluzole" = c("tofersen", "riluzole")))
    bind_rows(lapply(names(base), function(nm) {
      o <- als_run(base[[nm]], t_start = t0(), days = input$years * 365, pars = pars(), hyp = input$hyp, delta = 7)
      o <- o[o$time >= t0(), ]; o$months <- (o$time - t0()) / 30.44; o$scenario <- nm; o }))
  })
  output$sc_plot <- renderPlot({
    ggplot(scen(), aes(months, ALSFRS, colour = scenario)) + geom_line(linewidth = 0.9) +
      labs(x = "Months from treatment start", y = "ALSFRS-R", colour = NULL) + theme(legend.position = "bottom")
  })
  output$sc_table <- renderTable({
    scen() %>% group_by(scenario) %>%
      summarise(`ALSFRS-R 12 mo` = round(ALSFRS[which.min(abs(months - 12))], 1),
                `FVC 12 mo` = round(FVC[which.min(abs(months - 12))], 1),
                `Serum NfL 6 mo` = round(NFLS[which.min(abs(months - 6))], 1),
                `Months to FVC < death threshold` = round(ifelse(any(FVC < input$fvc_death), months[which(FVC < input$fvc_death)[1]], NA), 1),
                .groups = "drop")
  })

  output$bio_plot <- renderPlot({
    s <- sim()
    df <- rbind(data.frame(months = s$months, arm = s$arm, v = s$NFLS, var = "Serum NfL (pg/mL)"),
                data.frame(months = s$months, arm = s$arm, v = s$NFLC, var = "CSF NfL (pg/mL)"),
                data.frame(months = s$months, arm = s$arm, v = 100 * s$SOD1P, var = "CSF SOD1 (% baseline)"),
                data.frame(months = s$months, arm = s$arm, v = 1e4 * s$DEGF, var = "Degeneration flux (x1e-4 /d)"))
    ggplot(df, aes(months, v, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~var, scales = "free_y") + labs(x = "Months from treatment start", y = NULL, colour = NULL) +
      scale_colour_manual(values = c(Treated = "#1565C0", Untreated = "#C62828"))
  })

  trial_res <- eventReactive(input$go, {
    withProgress(message = "Simulating virtual trial", value = 0.3, {
      if (input$trial == "valor") {
        pop <- als_pop(500, seed = 31, sod1 = TRUE, fast_sod1 = 1)
        crit <- list(dur = c(3, 36), fvc_min = 50); reg <- "tofersen"; days <- 196; bg <- 0.6
      } else {
        pop <- als_pop(1200, seed = 21)
        if (input$trial == "m19") {
          crit <- list(dur = c(3, 24), fvc_min = 80, alsfrs_min = 38, leadin = c(12, 1, 4)); reg <- "edaravone"; days <- 168; bg <- 0.9
        } else {
          crit <- list(dur = c(3, 18), fvc_min = 60); reg <- "pbturso"; days <- 168; bg <- 0.75
        }
      }
      nat <- als_nat(pop)
      e <- als_enroll(nat, pop, input$ntrial, crit, seed = 5)
      pl <- als_arm(e, pop, character(0), days, hyp = input$hyp, bg_ril = bg, seed = 5)
      ac <- als_arm(e, pop, reg, days, hyp = input$hyp, bg_ril = bg, seed = 5)
      pl$arm <- "Placebo"; ac$arm <- "Active"
      list(d = rbind(pl, ac), days = days, pl = pl, ac = ac)
    })
  })
  output$trial_plot <- renderPlot({
    r <- trial_res()
    m <- r$d %>% group_by(ID, arm) %>% mutate(dA = ALSFRS - ALSFRS[1]) %>% ungroup() %>%
      mutate(wk = round(t_rel / 7)) %>% group_by(arm, wk) %>% summarise(dA = mean(dA), .groups = "drop")
    ggplot(m, aes(wk, dA, colour = arm)) + geom_line(linewidth = 1) + geom_point() +
      labs(x = "Week", y = "Mean change in ALSFRS-R", colour = NULL)
  })
  output$trial_table <- renderTable({
    r <- trial_res()
    a <- arm_change(r$ac, r$days); p <- arm_change(r$pl, r$days)
    data.frame(Measure = c("ALSFRS-R change, placebo", "ALSFRS-R change, active", "Difference (active - placebo)",
                           "Serum NfL ratio active/placebo", "CSF SOD1 ratio active/placebo"),
               Model = round(c(p$dA, a$dA, a$dA - p$dA, a$nfl_ratio / p$nfl_ratio, a$sod1_ratio / p$sod1_ratio), 2),
               Observed = switch(input$trial,
                 m19 = c("-7.50", "-5.01", "2.49", "n/a", "n/a"),
                 cen = c("-1.66/mo", "-1.24/mo", "0.42/mo", "n/a", "n/a"),
                 valor = c("-8.14", "-6.98", "1.2", "~0.33 (full text)", "~0.61 (full text)")))
  })

  output$val_summary <- renderUI({
    if (!file.exists(cal_file)) return(HTML("<p>Run <code>als_validate()</code> to create als_calibration.csv.</p>"))
    v <- read.csv(cal_file)
    HTML(sprintf("<p><b>%d / %d</b> calibration, held-out and structural checks pass (als_calibration.csv, produced by <code>als_validate()</code>).</p>",
                 sum(v$pass), nrow(v)))
  })
  output$val_table <- renderTable({
    if (!file.exists(cal_file)) return(NULL)
    v <- read.csv(cal_file)
    v[, c("id", "quantity", "observed", "model", "low", "high", "kind", "hypothesis", "pass", "source")]
  })
}

shinyApp(ui, server)
