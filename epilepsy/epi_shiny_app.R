################################################################################
## Epilepsy QSP — interactive Shiny app (v2.0, 2026-12-18)
## Sources epi_mrgsolve_model.R so the app runs exactly the validated model.
## Run: shiny::runApp("epi_shiny_app.R")
################################################################################
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})
app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "epi_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "epi_mrgsolve_model.R"), local = FALSE)

theme_set(theme_bw(base_size = 13))
TDM <- data.frame(drug = c("CBZ", "LTG", "LEV", "VPA"), lo = c(4, 2.5, 12, 50), hi = c(12, 15, 46, 100))
OBS <- list(
  cereghino = data.frame(arm = c("placebo", "LEV 1000", "LEV 3000"), observed = c(10.8, 33.0, 39.8)),
  matsuo    = data.frame(arm = c("placebo", "LTG 300", "LTG 500"), observed = c(8, 20, 36)),
  exist3    = data.frame(arm = c("placebo", "EVE low", "EVE high"), observed = c(15.1, 28.2, 40.0)))

ui <- fluidPage(
  titlePanel("Epilepsy QSP model v2.0 — antiseizure drug PK/PD, seizure hazard and status epilepticus"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("lam0", "Untreated seizures per 28 days", 0.5, 40, 4, step = 0.5),
      sliderInput("sig", "Intrinsic severity (1 = typical; >3 = drug-resistant)", 0.2, 8, 1, step = 0.1),
      sliderInput("mnav", "Sensitivity to Na-channel blockers", 0.2, 3, 1, step = 0.1),
      sliderInput("msv", "Sensitivity to SV2A (levetiracetam)", 0.2, 3, 1, step = 0.1),
      sliderInput("mgaba", "Sensitivity to valproate", 0.2, 3, 1, step = 0.1),
      sliderInput("pgp0", "BBB P-glycoprotein (relative)", 0.5, 3, 1, step = 0.1),
      sliderInput("crcl", "Creatinine clearance (mL/min)", 15, 150, 100, step = 5),
      checkboxInput("tsc", "Tuberous sclerosis complex", FALSE),
      conditionalPanel("input.tsc", sliderInput("fmt", "mTORC1-dependent fraction of seizure drive", 0, 1, 0.4, step = 0.05)),
      h4("Regimen (mg/day)"),
      numericInput("cbz", "Carbamazepine", 600, 0, 1600, 100),
      numericInput("ltg", "Lamotrigine (titrated per label)", 0, 0, 600, 25),
      numericInput("lev", "Levetiracetam", 0, 0, 4000, 250),
      numericInput("vpa", "Valproate", 0, 0, 3000, 250),
      numericInput("eve", "Everolimus (once daily)", 0, 0, 10, 0.5),
      sliderInput("days", "Duration (days)", 60, 730, 365, step = 15)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile", br(), htmlOutput("profile"), br(), tableOutput("profile_tab")),
        tabPanel("PK", br(), plotOutput("pk_plot", height = 520), tableOutput("pk_tab")),
        tabPanel("Target engagement", br(), plotOutput("te_plot", height = 560)),
        tabPanel("Clinical endpoints", br(), plotOutput("sz_plot", height = 380), tableOutput("end_tab")),
        tabPanel("Scenario comparison", br(), plotOutput("cmp_plot", height = 420), tableOutput("cmp_tab")),
        tabPanel("Biomarkers & TDM", br(), plotOutput("bio_plot", height = 520), tableOutput("bio_tab")),
        tabPanel("Virtual trial", br(),
                 fluidRow(column(4, selectInput("trial", "Trial", c("Cereghino 2000 (LEV add-on)" = "cereghino",
                                                                   "Matsuo 1993 (LTG add-on)" = "matsuo",
                                                                   "EXIST-3 (everolimus, TSC)" = "exist3"))),
                          column(3, numericInput("nvt", "Patients per arm", 120, 40, 400, 20)),
                          column(3, br(), actionButton("runvt", "Run trial"))),
                 plotOutput("vt_plot", height = 360), tableOutput("vt_tab")),
        tabPanel("Status epilepticus", br(),
                 fluidRow(column(3, numericInput("lzp", "Lorazepam IV (mg)", 4, 0, 10, 1)),
                          column(3, numericInput("tlzp", "Lorazepam at (min after onset)", 30, 5, 180, 5)),
                          column(3, numericInput("levse", "Levetiracetam IV (mg/kg)", 60, 0, 60, 5)),
                          column(3, numericInput("tlev", "Levetiracetam at (min)", 60, 10, 240, 5))),
                 plotOutput("se_plot", height = 460), tableOutput("se_tab")),
        tabPanel("About", br(), htmlOutput("about"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive(list(LAM0 = input$lam0, SIG = input$sig, M_NAV = input$mnav, M_SV2A = input$msv,
                        M_GABA = input$mgaba, PGP0 = input$pgp0, CRCL = input$crcl,
                        FMT = if (isTRUE(input$tsc)) input$fmt else 0))
  ev_reg <- reactive({
    d <- input$days
    ctx <- if (input$vpa > 0) "vpa" else if (input$cbz > 0) "ind" else "mono"
    regimen(if (input$cbz > 0) cbz_titration(input$cbz, days = d),
            if (input$ltg > 0) ltg_titration(input$ltg, ctx, days = d),
            oral("LEV", input$lev, days = d), oral("VPA", input$vpa, days = d),
            oral("EVE", input$eve, days = d, per_day = 1))
  })
  sim <- reactive(sim1(ev_reg(), days = input$days, delta = 2, param = pars()))
  untreated <- reactive(sim1(NULL, days = input$days, delta = 24, param = pars()))
  drugs_on <- reactive(c(CBZ = input$cbz, LTG = input$ltg, LEV = input$lev, VPA = input$vpa, EVE = input$eve) > 0)

  sf12 <- function(o) {   # P(no seizure in the last 12 months), negative binomial
    t2 <- max(o$day); t1 <- max(0, t2 - 365)
    mu <- o$CUMSZ[which.min(abs(o$day - t2))] - o$CUMSZ[which.min(abs(o$day - t1))]
    mu <- mu * 365 / max(1, t2 - t1)
    (1 + mu / POP$knb)^(-POP$knb)
  }

  output$profile <- renderUI({
    p <- pars(); o <- sim(); u <- untreated()
    last <- tail(o, 1)
    HTML(sprintf(paste0("<p><b>Untreated</b>: %.1f seizures / 28 days (%.0f per year; %.0f%% tonic-clonic).",
                        " Probability of a seizure-free year untreated: %.1f%%.</p>",
                        "<p><b>On the selected regimen</b> (day %d): %.2f seizures / 28 days, a %.0f%% reduction;",
                        " probability of a seizure-free final year %.1f%%. Illustrative SUDEP rate %.1f vs %.1f per 1000 patient-years untreated.</p>",
                        "<p>Intrinsic severity %.1f: %s</p>"),
                 p$LAM0, p$LAM0 * 365.25 / 28, 100 * 0.2, 100 * sf12(u), round(max(o$day)), last$SZ28, last$PCT_RED,
                 100 * sf12(o), last$SUDEP_1000PY, tail(u$SUDEP_1000PY, 1), p$SIG,
                 ifelse(p$SIG < 1.5, "most patients like this become seizure-free on the first or second drug.",
                        ifelse(p$SIG < 3.5, "partial response expected; consider a second mechanism.",
                               "drug-resistant range (ILAE 2010: failure of two adequate trials)."))))
  })
  output$profile_tab <- renderTable({
    p <- pars()
    data.frame(Parameter = c("LAM0 (per 28 d)", "Intrinsic severity", "Na-channel sensitivity", "SV2A sensitivity",
                             "VPA sensitivity", "P-gp (relative)", "CrCl (mL/min)", "mTORC1 fraction"),
               Value = unlist(p[c("LAM0", "SIG", "M_NAV", "M_SV2A", "M_GABA", "PGP0", "CRCL", "FMT")]))
  }, digits = 2)

  pk_long <- reactive({
    o <- sim(); on <- drugs_on()
    cols <- c(CBZ = "C_CBZ", LTG = "C_LTG", LEV = "C_LEV", VPA = "C_VPA")
    keep <- names(cols)[on[names(cols)]]
    validate(need(length(keep) > 0, "No oral antiseizure drug selected (everolimus is shown under Biomarkers)."))
    o %>% select(day, all_of(unname(cols[keep]))) %>% pivot_longer(-day, names_to = "drug", values_to = "conc") %>%
      mutate(drug = sub("C_", "", drug))
  })
  output$pk_plot <- renderPlot({
    d <- pk_long()
    ggplot(d, aes(day, conc)) + geom_line(colour = "#1f5f8b") +
      geom_rect(data = subset(TDM, drug %in% unique(d$drug)), inherit.aes = FALSE,
                aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi), fill = "#2a9d8f", alpha = 0.12) +
      facet_wrap(~drug, scales = "free_y") + labs(x = "Day", y = "Plasma concentration (mg/L)",
                                                 subtitle = "Shaded band: ILAE reference range (Patsalos 2008)")
  })
  output$pk_tab <- renderTable({
    d <- pk_long(); tmax <- max(d$day)
    d %>% filter(day > tmax - 7) %>% group_by(Drug = drug) %>%
      summarise(`Trough (mg/L)` = min(conc), `Peak (mg/L)` = max(conc), .groups = "drop") %>%
      left_join(TDM, by = c("Drug" = "drug")) %>% rename(`Ref low` = lo, `Ref high` = hi)
  }, digits = 1)

  output$te_plot <- renderPlot({
    o <- sim()
    d <- o %>% select(day, `Na-channel block` = E_NAV, `SV2A occupancy` = E_SV2A, `VPA effect` = E_VPA,
                      `mTORC1 activity` = MTOR, `BBB P-gp` = PGP, `Threshold shift (DTH)` = DTHR) %>%
      pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = "#7b2cbf") + facet_wrap(~name, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL, subtitle = "Seizure rate = LAM0 x exp(-DTH / severity) x mTOR term x (1 - placebo)")
  })

  output$sz_plot <- renderPlot({
    o <- sim(); u <- untreated()
    d <- bind_rows(data.frame(day = u$day, SZ28 = u$SZ28, arm = "Untreated"),
                   data.frame(day = o$day, SZ28 = o$SZ28, arm = "Selected regimen"))
    ggplot(d, aes(day, SZ28, colour = arm)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c("Untreated" = "grey45", "Selected regimen" = "#d1495b")) +
      labs(x = "Day", y = "Expected seizures per 28 days", colour = NULL) + theme(legend.position = "top")
  })
  output$end_tab <- renderTable({
    o <- sim(); u <- untreated(); last <- tail(o, 1)
    data.frame(Endpoint = c("Seizures / 28 d (end)", "Reduction vs untreated (%)", "Responder (>=50% reduction)",
                            "P(seizure-free final 12 months, %)", "Expected seizures over the period",
                            "SUDEP, illustrative (per 1000 patient-years)"),
               Value = c(sprintf("%.2f", last$SZ28), sprintf("%.0f", last$PCT_RED), ifelse(last$PCT_RED >= 50, "yes", "no"),
                         sprintf("%.1f", 100 * sf12(o)), sprintf("%.1f vs %.1f untreated", last$CUMSZ, tail(u$CUMSZ, 1)),
                         sprintf("%.2f vs %.2f untreated", last$SUDEP_1000PY, tail(u$SUDEP_1000PY, 1))))
  })

  cmp <- reactive({
    p <- pars(); d <- 365
    sc <- list("Untreated" = NULL,
               "CBZ 600" = regimen(cbz_titration(600, days = d)),
               "LTG 200" = regimen(ltg_titration(200, "mono", days = d)),
               "LEV 2000" = regimen(oral("LEV", 2000, days = d)),
               "VPA 1000" = regimen(oral("VPA", 1000, days = d)),
               "VPA 1000 + LTG 100" = regimen(oral("VPA", 1000, days = d), ltg_titration(100, "vpa", days = d)),
               "CBZ 800 + LTG 400" = regimen(cbz_titration(800, days = d), ltg_titration(400, "ind", days = d)),
               "CBZ 800 + LEV 3000" = regimen(cbz_titration(800, days = d), oral("LEV", 3000, days = d)),
               "CBZ 800 + EVE 5" = regimen(cbz_titration(800, days = d), oral("EVE", 5, days = d, per_day = 1)),
               "Current regimen" = ev_reg())
    do.call(rbind, lapply(names(sc), function(nm) {
      o <- sim1(sc[[nm]], days = d, delta = 24, param = p); l <- tail(o, 1)
      data.frame(Scenario = nm, `Seizures/28d` = l$SZ28, `Reduction %` = l$PCT_RED, `P(SF 12 mo) %` = 100 * sf12(o),
                 check.names = FALSE)
    }))
  })
  output$cmp_plot <- renderPlot({
    d <- cmp(); d$Scenario <- factor(d$Scenario, levels = rev(d$Scenario))
    ggplot(d, aes(Scenario, `P(SF 12 mo) %`)) + geom_col(fill = "#2a9d8f") + coord_flip() +
      labs(x = NULL, y = "Probability of a seizure-free year (%)", subtitle = "Same patient, 10 regimens, 1 year")
  })
  output$cmp_tab <- renderTable(cmp(), digits = 2)

  output$bio_plot <- renderPlot({
    o <- sim()
    d <- o %>% transmute(day, `CYP3A4/UGT induction (fold)` = ENZ, `CBZ-E / CBZ` = ifelse(C_CBZ > 1e-6, C_CBZE / C_CBZ, NA),
                         `VPA free fraction` = ifelse(C_VPA > 1e-6, FU_VPA, NA), `LTG clearance (L/h)` = CLLTG,
                         `Everolimus (ug/L)` = C_EVE, `Placebo effect` = PLAC) %>% pivot_longer(-day)
    ggplot(d, aes(day, value)) + geom_line(colour = "#e76f51", na.rm = TRUE) + facet_wrap(~name, scales = "free_y", ncol = 3) +
      labs(x = "Day", y = NULL)
  })
  output$bio_tab <- renderTable({
    o <- sim(); l <- tail(o, 1)
    data.frame(Biomarker = c("Enzyme induction (fold)", "CBZ clearance (L/h)", "LTG clearance (L/h)",
                             "VPA total / free (mg/L)", "Everolimus trough target", "Everolimus (ug/L, end)"),
               Value = c(sprintf("%.2f", l$ENZ), sprintf("%.2f", l$CLCBZ), sprintf("%.2f", l$CLLTG),
                         sprintf("%.1f / %.1f", l$C_VPA, l$CU_VPA), "5-15 ug/L (EXIST-3)", sprintf("%.1f", l$C_EVE)))
  })

  vt <- eventReactive(input$runvt, {
    A <- function(ev) list(events = ev, param = list())
    n <- input$nvt
    tr <- switch(input$trial,
      cereghino = epi_trial(list("placebo" = A(function(t) NULL), "LEV 1000" = A(function(t) oral("LEV", 1000, start = t, days = 130)),
                                 "LEV 3000" = A(function(t) oral("LEV", 3000, start = t, days = 130))), n_screen = 8000, n_max = n),
      matsuo = epi_trial(list("placebo" = A(function(t) NULL), "LTG 300" = A(function(t) ltg_titration(300, "ind", start = t, days = 170)),
                              "LTG 500" = A(function(t) ltg_titration(500, "ind", start = t, days = 170))), n_screen = 8000, n_max = n,
                         treat_days = 168, seed = 14),
      exist3 = epi_trial(list("placebo" = A(function(t) NULL), "EVE low" = A(function(t) oral("EVE", 2, start = t, days = 130, per_day = 1)),
                              "EVE high" = A(function(t) oral("EVE", 5, start = t, days = 130, per_day = 1))), n_screen = 8000, n_max = n,
                         base_wk = 8, min_base = 16, eval_from = 42, tsc = TRUE, seed = 15))
    s <- trial_summary(tr)
    metric <- if (input$trial == "matsuo") "median_red" else "responder"
    s$model <- s[[metric]]
    left_join(s, OBS[[input$trial]], by = "arm") %>% mutate(metric = ifelse(metric == "median_red", "median reduction %", "responders %"))
  }, ignoreNULL = FALSE)
  output$vt_plot <- renderPlot({
    d <- vt() %>% select(arm, model, observed, metric) %>% pivot_longer(c(model, observed))
    ggplot(d, aes(arm, value, fill = name)) + geom_col(position = "dodge") +
      scale_fill_manual(values = c(model = "#1f5f8b", observed = "#f4a261")) +
      labs(x = NULL, y = unique(d$metric), fill = NULL)
  })
  output$vt_tab <- renderTable(vt() %>% select(arm, n, responder, median_red, seizure_free, observed), digits = 1)

  se <- reactive({
    validate(need(input$lzp > 0 || input$levse > 0, "Select lorazepam and/or levetiracetam."))
    ev <- regimen(if (input$lzp > 0) iv("LZP", input$lzp, input$tlzp / 60) else NULL,
                  if (input$levse > 0) iv("LEV", min(4500, input$levse * 70), input$tlev / 60, dur_h = 10/60) else NULL)
    end_h <- max(input$tlzp, input$tlev) / 60 + 1.5
    list(tx = epi_se(ev, n = 200, end_h = end_h), none = epi_se(NULL, n = 200, end_h = end_h))
  })
  output$se_plot <- renderPlot({
    s <- se()
    d <- bind_rows(transmute(s$tx, min = time * 60, value = 100 * p_term, what = "SE terminated (%) - treated"),
                   transmute(s$none, min = time * 60, value = 100 * p_term, what = "SE terminated (%) - no drug"),
                   transmute(s$tx, min = time * 60, value = 100 * gabaa, what = "Synaptic GABA-A receptors (%)"))
    ggplot(d, aes(min, value, colour = what)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = c(input$tlzp, input$tlev), linetype = 2, colour = "grey50") +
      labs(x = "Minutes from SE onset", y = "%", colour = NULL) + theme(legend.position = "top")
  })
  output$se_tab <- renderTable({
    s <- se()$tx
    data.frame(Measure = c("Stopped within 30 min of lorazepam (of those seizing at dose)",
                           "Stopped within 60 min of levetiracetam (of those seizing at dose)",
                           "Synaptic GABA-A fraction at lorazepam time"),
               Value = c(if (input$lzp > 0) sprintf("%.0f%%", 100 * se_cond(s, input$tlzp / 60, input$tlzp / 60 + 0.5)) else "-",
                         if (input$levse > 0) sprintf("%.0f%%", 100 * se_cond(s, input$tlev / 60, min(max(s$time), input$tlev / 60 + 1))) else "-",
                         sprintf("%.0f%%", 100 * s$gabaa[which.min(abs(s$time - input$tlzp / 60))])))
  })

  output$about <- renderUI({
    f <- file.path(app_dir, "epi_validation_results.txt")
    hdr <- if (file.exists(f)) paste(readLines(f, n = 3), collapse = "<br>") else "Run epi_validation_checks.R to create the results file."
    HTML(paste0(
      "<h4>Model</h4><p>25-ODE mrgsolve model (hours). PK: valproate (saturable albumin binding), levetiracetam (2-compartment, brain effect site),",
      " carbamazepine with CBZ-epoxide and an enzyme-induction state (autoinduction and DDI with lamotrigine/valproate), lamotrigine",
      " (valproate inhibition, induction), IV lorazepam, everolimus. PD: Na-channel block, SV2A occupancy, slow valproate effect,",
      " mTORC1 activity, BBB P-glycoprotein, placebo, expected seizure count, illustrative SUDEP hazard, and a status epilepticus module",
      " with GABA-A receptor internalisation.</p>",
      "<p>Seizure rate = LAM0 x exp(-DTH / intrinsic severity). One severity factor shared by all drugs reproduces the falling chance of",
      " seizure freedom with each new drug (Kwan & Brodie 2000).</p>",
      "<h4>Validation</h4><p>", hdr, "</p><p>See epi_validation_report.md for fitted vs predicted checks and documented misses.</p>",
      "<h4>Limits</h4><ul><li>Focal epilepsy only; no generalised-epilepsy pharmacology (e.g. Na-channel blockers worsening absence).</li>",
      "<li>No adverse-event or tolerability model; clinical seizure-freedom rates that count withdrawals are lower than model rates.</li>",
      "<li>P-gp substrate coefficients and the SUDEP hazard are assumptions.</li><li>Research and teaching use only, not for dosing.</li></ul>"))
  })
}

shinyApp(ui, server)
