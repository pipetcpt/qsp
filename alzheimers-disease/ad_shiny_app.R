## ============================================================================
## Alzheimer's disease QSP explorer (Shiny) — v2.0, 2026-12-11
## Sources ad_mrgsolve_model.R so the app always runs the validated model.
## Requires: shiny, mrgsolve, ggplot2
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

REGIMENS <- list(
  "None (placebo)"                  = list(),
  "Donepezil 10 mg qd"              = list(list("donepezil", 10)),
  "Donepezil 5 mg qd"               = list(list("donepezil", 5)),
  "Memantine 10 mg bid"             = list(list("memantine")),
  "Donepezil + memantine"           = list(list("donepezil", 10), list("memantine")),
  "Lecanemab 10 mg/kg q2w"          = list(list("lecanemab")),
  "Lecanemab + donepezil"           = list(list("lecanemab"), list("donepezil", 10)),
  "Donanemab (700 x3, then 1400 q4w)" = list(list("donanemab")),
  "Verubecestat 40 mg qd"           = list(list("verubecestat", 40)),
  "Verubecestat 12 mg qd"           = list(list("verubecestat", 12))
)
PAL <- c("#1b6ca8", "#d1495b", "#00798c", "#edae49", "#66a182", "#8d6a9f", "#2e4057", "#b56576",
         "#6c757d", "#e07a5f")

## Natural history for one virtual person, entry when disease CDR-SB first
## reaches the chosen stage (or amyloid >= 30 CL for preclinical, stage 0)
ad_person <- function(apoe, eta_cl, eta_tau, eta_n, eta_mab, stage) {
  pop <- data.frame(ID = 1, APOE = apoe, ETA_CL = eta_cl, ETA_TAU = eta_tau, ETA_N = eta_n,
                    ETA_PMAX = 0, ETA_MAB = eta_mab)
  nat <- ad_nat(pop, mod = MOD, delta = YR / 4)
  j <- if (stage <= 0) which(nat$CL >= 30)[1] else which(nat$CDR_DIS >= stage)[1]
  ent <- NULL
  if (!is.na(j)) {
    r <- nat[j, ]
    ent <- data.frame(ID = 1, AGE0 = r$AGE_T, INIT_SS = 0, APOE = apoe, ETA_CL = eta_cl,
                      ETA_TAU = eta_tau, ETA_N = eta_n, ETA_PMAX = 0, ETA_MAB = eta_mab,
                      TAU_GROUP = ifelse(r$TAU_PET <= 1.46, "low/medium", "high"))
    for (s in AD_STATES) ent[[paste0(s, "_0")]] <- r[[s]]
  }
  list(nat = nat, entry = ent, entry_age = if (is.na(j)) NA else nat$AGE_T[j])
}

run_regimen <- function(ent, regimen, weeks) {
  s <- ad_trial(ent, regimen, weeks = weeks, mod = MOD, delta = 3)
  s
}

theme_set(theme_minimal(base_size = 13))

ui <- navbarPage(
  title = "Alzheimer's disease QSP v2.0",
  id = "tabs",
  header = tags$div(style = "padding:0 15px; color:#555; font-size:12px;",
    "Research and teaching tool. Not for clinical decisions. Model: ad_mrgsolve_model.R (validated 2026-12-11)."),

  tabPanel("1. Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("apoe", "APOE e4 alleles", c("0 (e3/e3)" = 0, "1 (e3/e4)" = 1, "2 (e4/e4)" = 2), 1),
        sliderInput("stage", "Start treatment at disease CDR-SB (0 = preclinical, amyloid >= 30 CL)",
                    0, 9, 3.2, step = 0.1),
        sliderInput("eta_cl", "Abeta clearance (log deviation, SD 0.34)", -0.68, 0.68, 0, step = 0.02),
        sliderInput("eta_tau", "Tau propagation (log deviation, SD 0.30)", -0.6, 0.6, 0, step = 0.02),
        sliderInput("eta_n", "Neuronal vulnerability (log deviation, SD 0.30)", -0.6, 0.6, 0, step = 0.02),
        sliderInput("eta_mab", "Antibody response (log deviation, SD 0.9)", -1.8, 1.8, 0, step = 0.05),
        selectInput("regimen", "Treatment", names(REGIMENS), "Lecanemab 10 mg/kg q2w"),
        sliderInput("weeks", "Treatment duration (weeks)", 12, 260, 78, step = 2)
      ),
      mainPanel(width = 9,
        h4("Natural history of this virtual person (untreated, from age 20)"),
        plotOutput("nat_plot", height = 380),
        h4("State at treatment start"),
        tableOutput("entry_tbl")
      ))),

  tabPanel("2. Pharmacokinetics",
    fluidRow(column(12, h4("Plasma concentrations and target engagement for the selected treatment"),
                    plotOutput("pk_plot", height = 520)))),

  tabPanel("3. Amyloid and tau PD",
    fluidRow(column(12, h4("Treated (colour) vs untreated (grey) disease states"),
                    plotOutput("pd_plot", height = 560)))),

  tabPanel("4. Clinical endpoints",
    fluidRow(column(12, h4("CDR-SB, MMSE and ADAS-Cog, treated vs untreated"),
                    plotOutput("clin_plot", height = 480),
                    tableOutput("clin_tbl")))),

  tabPanel("5. Scenario comparison",
    sidebarLayout(
      sidebarPanel(width = 3,
        checkboxGroupInput("cmp", "Treatments to compare (same virtual person)", names(REGIMENS),
                           c("None (placebo)", "Donepezil 10 mg qd", "Lecanemab 10 mg/kg q2w",
                             "Donanemab (700 x3, then 1400 q4w)", "Verubecestat 40 mg qd"))),
      mainPanel(width = 9, plotOutput("cmp_plot", height = 480), tableOutput("cmp_tbl")))),

  tabPanel("6. Biomarkers",
    fluidRow(column(12, h4("Fluid and imaging biomarkers, treated vs untreated"),
                    plotOutput("bm_plot", height = 520),
                    h4("ARIA-E risk (antibodies)"), tableOutput("aria_tbl")))),

  tabPanel("7. Virtual trial",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("trial", "Entry criteria", c("Clarity AD (early AD)" = "clarity",
          "TRAILBLAZER-ALZ 2 (early AD, tau+)" = "trailblazer", "EPOCH (mild-moderate)" = "epoch",
          "Moderate AD (MMSE 10-19)" = "moderate")),
        selectInput("trial_reg", "Active arm", names(REGIMENS)[-1], "Lecanemab 10 mg/kg q2w"),
        sliderInput("trial_n", "Participants per arm", 30, 200, 80, step = 10),
        actionButton("run_trial", "Run virtual trial", class = "btn-primary"),
        helpText("Takes ~10-30 s. Each participant is enrolled from a simulated natural history.")),
      mainPanel(width = 9, plotOutput("trial_plot", height = 460), tableOutput("trial_tbl")))),

  tabPanel("8. Validation",
    fluidRow(column(12, h4("Calibration and held-out checks (ad_calibration.csv)"),
                    tableOutput("val_tbl"))))
)

server <- function(input, output, session) {
  person <- reactive({
    ad_person(as.integer(input$apoe), input$eta_cl, input$eta_tau, input$eta_n, input$eta_mab,
              input$stage)
  })
  sims <- reactive({
    p <- person()
    validate(need(!is.null(p$entry), "This virtual person never reaches the chosen stage by age 100. Lower the stage or raise the risk sliders."))
    list(trt = run_regimen(p$entry, REGIMENS[[input$regimen]], input$weeks),
         ctl = run_regimen(p$entry, list(), input$weeks))
  })
  both <- function(cols) {
    s <- sims()
    a <- s$trt[, c("WEEK", cols)]; a$arm <- input$regimen
    b <- s$ctl[, c("WEEK", cols)]; b$arm <- "Untreated"
    rbind(a, b)
  }
  long <- function(d, cols, labels) {
    do.call(rbind, lapply(seq_along(cols), function(i)
      data.frame(WEEK = d$WEEK, arm = d$arm, var = labels[i], value = d[[cols[i]]])))
  }

  output$nat_plot <- renderPlot({
    p <- person(); n <- p$nat
    d <- rbind(data.frame(age = n$AGE_T, var = "Amyloid PET (CL)", value = n$CL),
               data.frame(age = n$AGE_T, var = "Tau-PET SUVR", value = n$TAU_PET),
               data.frame(age = n$AGE_T, var = "CDR-SB", value = n$CDRSB),
               data.frame(age = n$AGE_T, var = "Plasma p-tau217 (pg/mL)", value = n$PTAU217))
    g <- ggplot(d, aes(age, value)) + geom_line(colour = PAL[1], linewidth = 1) +
      facet_wrap(~var, scales = "free_y") + labs(x = "Age (years)", y = NULL)
    if (!is.na(p$entry_age)) g <- g + geom_vline(xintercept = p$entry_age, linetype = 2, colour = PAL[2])
    g
  })
  output$entry_tbl <- renderTable({
    p <- person()
    validate(need(!is.null(p$entry), "Stage not reached by age 100."))
    e <- p$entry; n <- p$nat; j <- which.min(abs(n$AGE_T - p$entry_age))
    data.frame(Quantity = c("Age (y)", "Amyloid PET (CL)", "Tau-PET SUVR", "Tau group (TRAILBLAZER cut-off 1.46)",
                            "CDR-SB", "MMSE", "ADAS-Cog11", "CSF Abeta42 (pg/mL)", "Plasma p-tau217 (pg/mL)",
                            "Plasma NfL (pg/mL)"),
               Value = c(sprintf("%.1f", e$AGE0), sprintf("%.0f", n$CL[j]), sprintf("%.2f", n$TAU_PET[j]),
                         e$TAU_GROUP, sprintf("%.1f", n$CDRSB[j]), sprintf("%.1f", n$MMSE[j]),
                         sprintf("%.1f", n$ADAS11[j]), sprintf("%.0f", n$CSF_AB42[j]),
                         sprintf("%.2f", n$PTAU217[j]), sprintf("%.1f", n$NFL[j])))
  })

  output$pk_plot <- renderPlot({
    s <- sims()$trt
    cols <- c("CP_DON", "CP_MEM", "CP_LEC", "CP_DNM", "CP_VER", "AChE", "NMDA", "BACE", "CB_LEC", "CB_DNM")
    labs_ <- c("Donepezil (ng/mL)", "Memantine (ng/mL)", "Lecanemab serum (ug/mL)", "Donanemab serum (ug/mL)",
               "Verubecestat (ng/mL)", "RBC-AChE inhibition (%)", "NMDA channel block (%)",
               "BACE1 inhibition (%)", "Lecanemab brain ISF (ug/L)", "Donanemab brain ISF (ug/L)")
    keep <- sapply(cols, function(c) max(abs(s[[c]])) > 0)
    validate(need(any(keep), "No drug in the selected treatment."))
    d <- do.call(rbind, lapply(which(keep), function(i) data.frame(WEEK = s$WEEK, var = labs_[i], value = s[[cols[i]]])))
    ggplot(d, aes(WEEK, value)) + geom_line(colour = PAL[1]) + facet_wrap(~var, scales = "free_y") +
      labs(x = "Week", y = NULL)
  })

  output$pd_plot <- renderPlot({
    cols <- c("AB_M", "AB_P", "AB_O", "MG", "TAU_P", "TAU_T", "NEUR", "MAB_FLUX")
    labs_ <- c("Soluble Abeta42 monomer (rel.)", "Plaque (CL)", "Soluble aggregates (rel.)",
               "Microglial activation (rel.)", "Soluble p-tau (rel.)", "Tangles (tau-PET SUVR above base)",
               "Neuronal loss (fraction)", "Antibody plaque removal (CL/y)")
    d <- long(both(cols), cols, labs_)
    ggplot(d, aes(WEEK, value, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~var, scales = "free_y", ncol = 4) +
      scale_colour_manual(values = c(PAL[2], "grey55")) + labs(x = "Week", y = NULL, colour = NULL) +
      theme(legend.position = "bottom")
  })

  output$clin_plot <- renderPlot({
    cols <- c("CDRSB", "MMSE", "ADAS11", "ADAS14")
    d <- long(both(cols), cols, c("CDR-SB", "MMSE", "ADAS-Cog11", "ADAS-Cog14"))
    ggplot(d, aes(WEEK, value, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = c(PAL[2], "grey55")) + labs(x = "Week", y = NULL, colour = NULL) +
      theme(legend.position = "bottom")
  })
  output$clin_tbl <- renderTable({
    s <- sims(); w <- max(s$trt$WEEK)
    f <- function(d, c) d[[c]][d$WEEK == w][1] - d[[c]][1]
    data.frame(Endpoint = c("CDR-SB", "MMSE", "ADAS-Cog11", "ADAS-Cog14"),
               Untreated = sapply(c("CDRSB", "MMSE", "ADAS11", "ADAS14"), function(c) f(s$ctl, c)),
               Treated = sapply(c("CDRSB", "MMSE", "ADAS11", "ADAS14"), function(c) f(s$trt, c)),
               check.names = FALSE) |> transform(Difference = Treated - Untreated)
  }, digits = 2)

  cmp <- reactive({
    p <- person()
    validate(need(!is.null(p$entry), "Stage not reached by age 100."),
             need(length(input$cmp) > 0, "Select at least one treatment."))
    do.call(rbind, lapply(input$cmp, function(r) {
      s <- run_regimen(p$entry, REGIMENS[[r]], input$weeks); s$arm <- r; s }))
  })
  output$cmp_plot <- renderPlot({
    d <- cmp()
    l <- rbind(data.frame(WEEK = d$WEEK, arm = d$arm, var = "CDR-SB", value = d$CDRSB),
               data.frame(WEEK = d$WEEK, arm = d$arm, var = "Amyloid PET (CL)", value = d$CL),
               data.frame(WEEK = d$WEEK, arm = d$arm, var = "ADAS-Cog11", value = d$ADAS11),
               data.frame(WEEK = d$WEEK, arm = d$arm, var = "Plasma p-tau217 (pg/mL)", value = d$PTAU217))
    ggplot(l, aes(WEEK, value, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = PAL) + labs(x = "Week", y = NULL, colour = NULL) + theme(legend.position = "bottom")
  })
  output$cmp_tbl <- renderTable({
    d <- cmp(); w <- max(d$WEEK)
    do.call(rbind, lapply(split(d, d$arm), function(x) {
      e <- x[x$WEEK == w, ][1, ]; b <- x[1, ]
      data.frame(Treatment = x$arm[1], `dCDR-SB` = e$CDRSB - b$CDRSB, `dADAS-Cog11` = e$ADAS11 - b$ADAS11,
                 `CL end` = e$CL, `p-tau217 change %` = 100 * (e$PTAU217 / b$PTAU217 - 1),
                 `ARIA-E risk %` = 100 * ad_aria_prob(max(x$MAB_FLUX[x$WEEK <= 26]), x$APOE[1]),
                 check.names = FALSE)
    }))
  }, digits = 2)

  output$bm_plot <- renderPlot({
    cols <- c("CSF_AB42", "PTAU217", "TAU_PET", "NFL", "CL", "ND_RATE")
    labs_ <- c("CSF Abeta42 (pg/mL)", "Plasma p-tau217 (pg/mL)", "Tau-PET SUVR", "Plasma NfL (pg/mL)",
               "Amyloid PET (CL)", "Neurodegeneration rate (1/y)")
    d <- long(both(cols), cols, labs_)
    ggplot(d, aes(WEEK, value, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~var, scales = "free_y", ncol = 3) +
      scale_colour_manual(values = c(PAL[2], "grey55")) + labs(x = "Week", y = NULL, colour = NULL) +
      theme(legend.position = "bottom")
  })
  output$aria_tbl <- renderTable({
    s <- sims()$trt
    fl <- max(s$MAB_FLUX[s$WEEK <= 26])
    data.frame(`Peak antibody plaque removal, weeks 0-26 (CL/y)` = fl,
               `ARIA-E probability, this patient (%)` = 100 * ad_aria_prob(fl, s$APOE[1]),
               `Same flux, e4 non-carrier / heterozygote / homozygote (%)` =
                 paste(sprintf("%.1f", 100 * ad_aria_prob(rep(fl, 3), 0:2)), collapse = " / "),
               check.names = FALSE)
  }, digits = 1)

  trial <- eventReactive(input$run_trial, {
    withProgress(message = "Enrolling and simulating", value = 0.2, {
      tr <- input$trial; wk <- AD_TRIALS[[tr]]$weeks
      en <- ad_enroll(tr, n = input$trial_n, seed = 42, mod = MOD)
      incProgress(0.4)
      a <- ad_trial(en, list(), wk, mod = MOD, delta = 14); a$arm <- "Placebo"
      b <- ad_trial(en, REGIMENS[[input$trial_reg]], wk, mod = MOD, delta = 14); b$arm <- input$trial_reg
      rbind(a, b)
    })
  })
  output$trial_plot <- renderPlot({
    d <- trial()
    m <- aggregate(cbind(CDRSB, CL, ADAS11, PTAU217) ~ WEEK + arm, data = d, FUN = mean)
    b <- m[m$WEEK == 0, ]
    for (c in c("CDRSB", "CL", "ADAS11", "PTAU217")) m[[c]] <- m[[c]] - b[[c]][match(m$arm, b$arm)]
    l <- rbind(data.frame(m[, c("WEEK", "arm")], var = "CDR-SB change", value = m$CDRSB),
               data.frame(m[, c("WEEK", "arm")], var = "Amyloid change (CL)", value = m$CL),
               data.frame(m[, c("WEEK", "arm")], var = "ADAS-Cog11 change", value = m$ADAS11),
               data.frame(m[, c("WEEK", "arm")], var = "p-tau217 change (pg/mL)", value = m$PTAU217))
    ggplot(l, aes(WEEK, value, colour = arm)) + geom_line(linewidth = 1) + facet_wrap(~var, scales = "free_y") +
      scale_colour_manual(values = c(PAL[2], "grey45")) + labs(x = "Week", y = NULL, colour = NULL) +
      theme(legend.position = "bottom")
  })
  output$trial_tbl <- renderTable({
    d <- trial(); w <- max(d$WEEK)
    r <- lapply(split(d, d$arm), function(x) {
      ch <- function(c) mean(x[[c]][x$WEEK == w]) - mean(x[[c]][x$time == 0])
      data.frame(Arm = x$arm[1], n = length(unique(x$ID)), `Baseline CDR-SB` = mean(x$CDRSB[x$time == 0]),
                 `dCDR-SB` = ch("CDRSB"), `dADAS-Cog11` = ch("ADAS11"), `dCL` = ch("CL"),
                 `ARIA-E %` = if (max(x$MAB_FLUX) > 0) 100 * mean(ad_aria_prob(ad_peak_flux(x),
                   x$APOE[x$time == 0][order(x$ID[x$time == 0])])) else 0, check.names = FALSE)
    })
    do.call(rbind, r)
  }, digits = 2)

  output$val_tbl <- renderTable({
    f <- file.path(app_dir, "ad_calibration.csv")
    validate(need(file.exists(f), "Run main_ad() to create ad_calibration.csv."))
    v <- read.csv(f)
    v$pass <- ifelse(v$pass, "PASS", "FAIL")
    v[, c("check", "observed", "model", "lower", "upper", "pass", "kind", "source")]
  }, digits = 3)
}

shinyApp(ui, server)
