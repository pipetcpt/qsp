## =============================================================================
## AMD QSP model v2.0 - Shiny dashboard
## Sources amd_mrgsolve_model.R, so the app and the validated model are the same
## code. Run:  shiny::runApp("age-related-macular-degeneration/amd_shiny_app.R")
## =============================================================================
suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

.amd_dir <- local({
  d <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "amd_mrgsolve_model.R"))) {
    d <- if (file.exists("amd_mrgsolve_model.R")) "." else "age-related-macular-degeneration"
  }
  d
})
AMD_DIR <- .amd_dir
source(file.path(.amd_dir, "amd_mrgsolve_model.R"), local = FALSE)

drug_choices <- setNames(AMD_DRUGS$key, AMD_DRUGS$name)
reg_choices <- c("No treatment" = 0, "Fixed interval (loading, then every N weeks)" = 1,
                 "PRN, monthly visits (CATT)" = 2, "q12w, switch to q8w on activity (HAWK)" = 3,
                 "q8w-q16w assignment at weeks 20/24 (TENAYA)" = 4,
                 "q12w/q16w, shortened on DRM (PULSAR)" = 5, "Treat-and-extend (4-16 wk)" = 6)
TRIALS <- list(
  marina = list(label = "MARINA: ranibizumab q4w vs sham (2 y)", va = 53.7, weeks = 104,
                arms = list(list("Sham", "rnb", 0, 0, 4), list("Ranibizumab q4w", "rnb", 1, 3, 4))),
  pier   = list(label = "PIER: ranibizumab q4w x 3 then q12w (1 y)", va = 53.7, weeks = 52,
                arms = list(list("Ranibizumab q12w", "rnb", 1, 3, 12), list("Sham", "rnb", 0, 0, 4))),
  catt   = list(label = "CATT: ranibizumab vs bevacizumab, monthly vs PRN (1 y)", va = 60.5, weeks = 52,
                arms = list(list("Ranibizumab monthly", "rnb", 1, 3, 4), list("Bevacizumab monthly", "bev", 1, 3, 4),
                            list("Ranibizumab PRN", "rnb", 2, 0, 4), list("Bevacizumab PRN", "bev", 2, 0, 4))),
  hawk   = list(label = "HAWK: brolucizumab q12w/q8w vs aflibercept q8w (48 wk)", va = 60.8, weeks = 48,
                arms = list(list("Brolucizumab", "bro", 3, 3, 12), list("Aflibercept 2 mg q8w", "afl2", 1, 3, 8))),
  tenaya = list(label = "TENAYA/LUCERNE: faricimab up to q16w vs aflibercept q8w (48 wk)", va = 61.3, weeks = 48,
                arms = list(list("Faricimab", "far", 4, 4, 16), list("Aflibercept 2 mg q8w", "afl2", 1, 3, 8))),
  pulsar = list(label = "PULSAR: aflibercept 8 mg q12w / q16w vs 2 mg q8w (48 wk)", va = 59.9, weeks = 48,
                arms = list(list("Aflibercept 8 mg q12w", "afl8", 5, 3, 12), list("Aflibercept 8 mg q16w", "afl8", 5, 3, 16),
                            list("Aflibercept 2 mg q8w", "afl2", 1, 3, 8))))

theme_amd <- theme_bw(base_size = 13)

ui <- navbarPage(
  "AMD QSP v2.0",
  tabPanel("Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("drug", "Anti-VEGF agent", drug_choices, selected = "afl2"),
        selectInput("reg", "Regimen", reg_choices, selected = 1),
        sliderInput("nload", "Monthly loading doses", 0, 6, 3, 1),
        sliderInput("int", "Maintenance interval (weeks)", 4, 16, 8, 4),
        sliderInput("weeks", "Simulation length (weeks)", 24, 208, 104, 4),
        hr(), h5("Patient"),
        sliderInput("va0", "Baseline BCVA (ETDRS letters)", 20, 80, 55, 1),
        sliderInput("fmax", "Baseline excess CST (um)", 0, 400, 150, 10),
        sliderInput("drv", "VEGF drive (1 = typical nAMD; 0 = no nAMD)", 0, 3, 1, 0.1),
        sliderInput("fr", "VEGF-refractory share of fluid", 0, 0.6, 0.1, 0.05),
        sliderInput("fkv", "Vitreous clearance multiplier", 0.5, 1.8, 1, 0.05),
        sliderInput("kdam", "Outer-retina damage rate (x typical)", 0.2, 3, 1, 0.1),
        checkboxInput("noise", "Noisy OCT/BCVA at visits (as in trials)", FALSE)),
      mainPanel(width = 9,
        h4("Summary at end of simulation"), tableOutput("summary_tbl"),
        plotOutput("profile_plot", height = 360),
        helpText("The regimen engine runs inside the ODE model at 4-weekly visits: doses are given",
                 "or withheld according to the selected rule using the simulated OCT and BCVA.")))),
  tabPanel("PK", fluidRow(column(6, plotOutput("pk_vit", height = 380)), column(6, plotOutput("pk_plasma", height = 380))),
           helpText("Vitreous half-lives: ranibizumab 7.19 d, bevacizumab 9.82 d, aflibercept 11 d, faricimab 7.5 d,",
                    "brolucizumab 5.0 d (assumed). Plasma: apparent 1-compartment, absorption = vitreous elimination.")),
  tabPanel("PD markers", fluidRow(column(6, plotOutput("pd_vegf", height = 360)), column(6, plotOutput("pd_ang2", height = 360))),
           fluidRow(column(6, plotOutput("pd_act", height = 300)), column(6, plotOutput("pd_pvegf", height = 300)))),
  tabPanel("Clinical endpoints", fluidRow(column(6, plotOutput("ce_bcva", height = 360)), column(6, plotOutput("ce_cst", height = 360))),
           fluidRow(column(6, plotOutput("ce_dose", height = 300)), column(6, tableOutput("ce_visits")))),
  tabPanel("Scenario comparison",
           helpText("All named scenarios for the patient set on the first tab (noiseless visits)."),
           plotOutput("sc_plot", height = 420), tableOutput("sc_tbl")),
  tabPanel("Virtual trial",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("trial", "Trial", setNames(names(TRIALS), sapply(TRIALS, `[[`, "label"))),
        sliderInput("ntr", "Patients per arm", 50, 300, 100, 50),
        actionButton("run_trial", "Run virtual trial", class = "btn-primary"),
        helpText("Between-patient variability in VEGF drive, vitreous clearance, fluid, damage, fibrosis,",
                 "atrophy and refractory fluid; noisy visit assessments drive the dosing rules.")),
      mainPanel(width = 9, plotOutput("tr_plot", height = 380), tableOutput("tr_tbl")))),
  tabPanel("Geographic atrophy & AREDS",
    sidebarLayout(
      sidebarPanel(width = 3,
        selectInput("cdrug", "Complement inhibitor", c("Sham" = 0, "Pegcetacoplan 15 mg (C3)" = 1, "Avacincaptad pegol 2 mg (C5)" = 2), selected = 1),
        radioButtons("cevery", "Dosing", c("Monthly" = 28, "Every other month" = 56), selected = 28),
        sliderInput("ga0", "Baseline GA area (mm^2)", 1, 20, 8.2, 0.2),
        sliderInput("grate", "Untreated sqrt-area growth (mm/yr)", 0.15, 0.6, 0.33, 0.01),
        sliderInput("cdrv", "Complement drive (e.g. CFH risk genotype)", 0.5, 2, 1, 0.1),
        sliderInput("gamo", "Months", 6, 36, 24, 6)),
      mainPanel(width = 9, plotOutput("ga_plot", height = 340), tableOutput("ga_tbl"),
                plotOutput("areds_plot", height = 280)))),
  tabPanel("Biomarkers", fluidRow(column(6, plotOutput("bm_lesion", height = 340)), column(6, plotOutput("bm_damage", height = 340))),
           helpText("Lesion area, fibrosis (scar if > 0.5), macular atrophy (incident if > 0.25 mm^2),",
                    "outer-retina integrity and cumulative free-VEGF exposure.")),
  tabPanel("Calibration", tableOutput("cal_tbl"),
           helpText("From amd_calibration.csv, written by `Rscript amd_mrgsolve_model.R`. See amd_validation_report.md."))
)

server <- function(input, output, session) {
  pars <- reactive({
    list(DRUG = amd_drug_code(input$drug), REG = as.numeric(input$reg), NLOAD = input$nload,
         INT = input$int, VA0 = input$va0, FMAX = input$fmax, DRV = input$drv, FR = input$fr,
         FKV = input$fkv, KDAM = mod$KDAM * input$kdam, NOISE = as.numeric(input$noise),
         TXEND = input$weeks * 7 - 1)
  })
  sim <- reactive({
    set.seed(7)
    mod %>% param(pars()) %>% mrgsim(end = input$weeks * 7, delta = 1) %>% as.data.frame() %>%
      mutate(week = time / 7)
  })
  lab <- reactive(AMD_DRUGS$name[match(input$drug, AMD_DRUGS$key)])

  output$summary_tbl <- renderTable({
    o <- sim(); b <- o[1, ]; e <- o[nrow(o), ]
    data.frame(Metric = c("Agent", "Injections", "BCVA baseline -> end (letters)", "Change in BCVA",
                          "CST baseline -> end (um)", "Final interval (weeks)", "Free VEGF at end (relative)",
                          "Scar (fibrosis > 0.5)", "Macular atrophy (mm^2)"),
               Value = c(lab(), e$NDOSE, sprintf("%.1f -> %.1f", b$BCVA, e$BCVA), sprintf("%+.1f", e$BCVA - b$BCVA),
                         sprintf("%.0f -> %.0f", b$CSTUM, e$CSTUM), e$INTV, signif(e$VEGFFREE, 2),
                         ifelse(e$FIB > 0.5, "yes", "no"), sprintf("%.2f", e$MA)))
  })
  output$profile_plot <- renderPlot({
    o <- sim()
    d <- o %>% select(week, BCVA, CSTUM) %>% pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 1, colour = "#1f6fb2") +
      geom_vline(xintercept = o$week[o$DOSED > 0], colour = "grey70", linetype = 3) +
      facet_wrap(~name, scales = "free_y", labeller = as_labeller(c(BCVA = "BCVA (letters)", CSTUM = "CST (um)"))) +
      labs(x = "Week", y = NULL, subtitle = "Dotted lines = injections") + theme_amd
  })
  output$pk_vit <- renderPlot({
    o <- sim() %>% filter(CVIT > 1e-3)
    validate(need(nrow(o) > 0, "No drug given with this regimen."))
    ggplot(o, aes(week, CVIT)) + geom_line(linewidth = 1, colour = "#7b3294") + scale_y_log10() +
      labs(x = "Week", y = "Vitreous drug (nM, log)", title = paste(lab(), "- vitreous")) + theme_amd
  })
  output$pk_plasma <- renderPlot({
    o <- sim() %>% filter(CPLAS > 1e-4)
    validate(need(nrow(o) > 0, "No drug given with this regimen."))
    ggplot(o, aes(week, CPLAS)) + geom_line(linewidth = 1, colour = "#c2a5cf") + scale_y_log10() +
      labs(x = "Week", y = "Plasma free drug (ng/mL, log)", title = "Systemic exposure") + theme_amd
  })
  output$pd_vegf <- renderPlot({
    d <- sim() %>% select(week, Free = VEGFFREE, Total = VEGFTOT) %>% pivot_longer(-week) %>% filter(value > 0)
    validate(need(nrow(d) > 0, "No intra-ocular VEGF excess in this eye (VEGF drive = 0)."))
    ggplot(d, aes(week, value, colour = name)) + geom_line(linewidth = 1) + scale_y_log10() +
      geom_hline(yintercept = 0.044 * input$drv, linetype = 2, colour = "grey50") +
      labs(x = "Week", y = "Intra-ocular VEGF (relative, log)", colour = NULL,
           subtitle = "Dashed: aqueous assay LLOQ (4/90 pg/mL of baseline)") + theme_amd
  })
  output$pd_ang2 <- renderPlot({
    ggplot(sim(), aes(week, ANG2FREE)) + geom_line(linewidth = 1, colour = "#d95f02") +
      labs(x = "Week", y = "Free Ang-2 (relative)", subtitle = "Lowered only by faricimab") + theme_amd
  })
  output$pd_act <- renderPlot({
    ggplot(sim(), aes(week, ACT)) + geom_line(linewidth = 1, colour = "#1b9e77") +
      labs(x = "Week", y = "Lesion activity (1 = untreated)") + theme_amd
  })
  output$pd_pvegf <- renderPlot({
    ggplot(sim(), aes(week, PVEGFREL)) + geom_line(linewidth = 1, colour = "#666666") + ylim(0, 1.05) +
      labs(x = "Week", y = "Plasma free VEGF (fraction)", subtitle = "Calibrated for ranibizumab, aflibercept, bevacizumab only") + theme_amd
  })
  output$ce_bcva <- renderPlot({
    o <- sim()
    ggplot(o, aes(week, BCVA - BCVA[1])) + geom_hline(yintercept = c(-15, 0, 15), colour = "grey80") +
      geom_line(linewidth = 1.1, colour = "#1f6fb2") + labs(x = "Week", y = "Change in BCVA (letters)") + theme_amd
  })
  output$ce_cst <- renderPlot({
    o <- sim()
    ggplot(o, aes(week, CSTUM)) + geom_line(linewidth = 1.1, colour = "#e7298a") +
      geom_hline(yintercept = o$CSTUM[1] - o$FLUID[1], linetype = 2, colour = "grey50") +
      labs(x = "Week", y = "CST (um)", subtitle = "Dashed: dry-retina CST") + theme_amd
  })
  output$ce_dose <- renderPlot({
    o <- sim()
    ggplot(o, aes(week, NDOSE)) + geom_step(linewidth = 1, colour = "#444444") +
      labs(x = "Week", y = "Cumulative injections") + theme_amd
  })
  output$ce_visits <- renderTable({
    o <- sim(); v <- o[o$time %% 28 == 0, ]
    data.frame(Week = v$week, Injected = ifelse(v$DOSED > 0, "yes", ""), Interval = v$INTV,
               CST = round(v$CSTUM), BCVA = round(v$BCVA, 1))
  })
  scen <- reactive({
    base <- list(VA0 = input$va0, FMAX = input$fmax, DRV = input$drv, FR = input$fr, FKV = input$fkv,
                 KDAM = mod$KDAM * input$kdam)
    bind_rows(lapply(names(AMD_SCENARIOS), function(k) amd_run_scenario(k, weeks = input$weeks, par = base, delta = 7)))
  })
  output$sc_plot <- renderPlot({
    ggplot(scen(), aes(time / 7, BCVA, colour = scenario)) + geom_line(linewidth = 1) +
      labs(x = "Week", y = "BCVA (letters)", colour = NULL) + theme_amd + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$sc_tbl <- renderTable({
    scen() %>% group_by(scenario) %>% summarise(Injections = last(NDOSE), `dBCVA` = round(last(BCVA) - first(BCVA), 1),
      `CST end` = round(last(CSTUM)), `Free VEGF end` = signif(last(VEGFFREE), 2), `Scar` = last(FIB) > 0.5, .groups = "drop")
  })
  trial <- eventReactive(input$run_trial, {
    tr <- TRIALS[[input$trial]]
    pop <- amd_vpop(input$ntr, va_mean = tr$va, va_sd = 13, va_rng = c(23, 78), seed = 1)
    withProgress(message = "Simulating arms", value = 0, {
      res <- lapply(tr$arms, function(a) {
        incProgress(1 / length(tr$arms))
        o <- amd_arm(pop, a[[2]], a[[3]], a[[4]], a[[5]], tr$weeks)
        o$arm <- a[[1]]; o
      })
    })
    list(tr = tr, out = bind_rows(res))
  }, ignoreNULL = FALSE)
  output$tr_plot <- renderPlot({
    t <- trial(); o <- t$out
    m <- o %>% group_by(arm, ID) %>% mutate(d = BCVA - BCVA[1]) %>% group_by(arm, time) %>%
      summarise(mean = mean(d), lo = quantile(d, .25), hi = quantile(d, .75), .groups = "drop")
    ggplot(m, aes(time / 7, mean, colour = arm, fill = arm)) + geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .12, colour = NA) +
      geom_line(linewidth = 1.1) + labs(x = "Week", y = "Change in BCVA (letters), mean and IQR", colour = NULL, fill = NULL,
                                        title = t$tr$label) + theme_amd + theme(legend.position = "bottom")
  })
  output$tr_tbl <- renderTable({
    t <- trial()
    bind_rows(lapply(split(t$out, t$out$arm), function(o) cbind(Arm = o$arm[1], round(amd_arm_summary(o, t$tr$weeks), 1))))
  })
  ga <- reactive({
    p <- list(CDRV = input$cdrv)
    s0 <- amd_ga_sim(0, months = input$gamo, ga0 = input$ga0, grate = input$grate, par = p)
    t1 <- amd_ga_sim(as.numeric(input$cdrug), as.numeric(input$cevery), input$gamo, input$ga0, input$grate, par = p)
    bind_rows(mutate(s0, arm = "Sham"), mutate(t1, arm = "Selected"))
  })
  output$ga_plot <- renderPlot({
    d <- ga() %>% group_by(arm) %>% mutate(growth = GAAREA - first(GAAREA)) %>% ungroup()
    ggplot(d, aes(time / 30.44, growth, colour = arm)) + geom_line(linewidth = 1.1) +
      labs(x = "Month", y = "GA growth from baseline (mm^2)", colour = NULL) + theme_amd
  })
  output$ga_tbl <- renderTable({
    g <- ga() %>% group_by(arm) %>% summarise(growth = last(GAAREA) - first(GAAREA), sqrt_growth = last(SQGA) - first(SQGA),
                                               C3 = last(C3A), C5 = last(C5A), .groups = "drop")
    s <- g$growth[g$arm == "Sham"]
    mutate(g, `Reduction vs sham (%)` = round(100 * (1 - growth / s), 1), growth = round(growth, 2),
           sqrt_growth = round(sqrt_growth, 3), C3 = round(C3, 2), C5 = round(C5, 2))
  })
  output$areds_plot <- renderPlot({
    d <- bind_rows(mutate(amd_areds_sim(0, par = list(CDRV = input$cdrv)), arm = "Placebo"),
                   mutate(amd_areds_sim(1, par = list(CDRV = input$cdrv)), arm = "AREDS antioxidants + zinc"))
    ggplot(d, aes(time / 365, 100 * PADV, colour = arm)) + geom_line(linewidth = 1.1) +
      labs(x = "Year", y = "Progression to late AMD (%)", colour = NULL, title = "Intermediate AMD (AREDS categories 3-4)") + theme_amd
  })
  output$bm_lesion <- renderPlot({
    d <- sim() %>% select(week, `Lesion area (mm^2)` = CNV, `Fibrosis (0-1)` = FIB, `Macular atrophy (mm^2)` = MA) %>% pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 1, colour = "#386cb0") + facet_wrap(~name, scales = "free_y", ncol = 1) +
      labs(x = "Week", y = NULL) + theme_amd
  })
  output$bm_damage <- renderPlot({
    d <- sim() %>% select(week, `Outer-retina integrity` = PR, `Cumulative free VEGF (relative x day)` = AUCV) %>% pivot_longer(-week)
    ggplot(d, aes(week, value)) + geom_line(linewidth = 1, colour = "#bf5b17") + facet_wrap(~name, scales = "free_y", ncol = 1) +
      labs(x = "Week", y = NULL) + theme_amd
  })
  output$cal_tbl <- renderTable({
    f <- file.path(.amd_dir, "amd_calibration.csv")
    validate(need(file.exists(f), "Run `Rscript amd_mrgsolve_model.R` to create amd_calibration.csv."))
    read.csv(f)[, c("group", "target", "model", "observed", "within", "use", "source")]
  })
}

shinyApp(ui, server)
