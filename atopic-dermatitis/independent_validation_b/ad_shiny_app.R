## =============================================================================
## Atopic Dermatitis QSP — Shiny app (independent validation B, 2026-12-12)
## 아토피 피부염 QSP 대시보드
##
## Sources ad_mrgsolve_model.R (single source of truth; v1 embedded a second,
## different copy of the model and needed shinydashboard, plotly and DT).
## Needs only shiny, ggplot2, dplyr and mrgsolve.
##
## Run:  shiny::runApp("ad_shiny_app.R")
##       Rscript -e 'shiny::runApp("atopic-dermatitis/independent_validation_b/ad_shiny_app.R", port = 8080)'
## =============================================================================

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
  library(dplyr)
})

.ad_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(f)) getwd() else dirname(f)
})
if (!exists("ad_run")) {
  mf <- file.path(.ad_dir, "ad_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "ad_mrgsolve_model.R"
  if (!file.exists(mf)) mf <- file.path("atopic-dermatitis", "independent_validation_b", "ad_mrgsolve_model.R")
  source(mf, local = FALSE)
}

drug_choices <- c("None" = "none",
                  "Dupilumab 300 mg Q2W (600 mg load)" = "DUP_q2w",
                  "Dupilumab 300 mg QW (600 mg load)" = "DUP_qw",
                  "Tralokinumab 300 mg Q2W (600 mg load)" = "TRA_q2w",
                  "Lebrikizumab 250 mg Q2W (500 mg wk 0, 2)" = "LEB_q2w",
                  "Nemolizumab 30 mg Q4W (60 mg load)" = "NEM_q4w",
                  "Upadacitinib 15 mg QD" = "UPA_15",
                  "Upadacitinib 30 mg QD" = "UPA_30",
                  "Abrocitinib 100 mg QD" = "ABR_100",
                  "Abrocitinib 200 mg QD" = "ABR_200")

to_drugs <- function(code) {
  if (is.null(code) || code == "none") return(list())
  p <- strsplit(code, "_")[[1]]
  v <- if (p[1] %in% c("UPA", "ABR")) as.numeric(p[2]) else p[2]
  setNames(list(v), p[1])
}

theme_ad <- theme_bw(base_size = 13) + theme(legend.position = "bottom")

ui <- fluidPage(
  titlePanel("Atopic dermatitis QSP model — independent validation B · 아토피 피부염"),
  tags$p(style = "color:#555",
    "Every output is simulated by ad_mrgsolve_model.R (validated 2026-12-12). ",
    "Trial targets marked 'fitted' set a parameter; all others are held out. See ad_validation_report.md."),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("easi0", "Baseline EASI", 16, 72, 32),
      sliderInput("nrs0", "Baseline peak-pruritus NRS", 4, 10, 7.5, step = 0.5),
      sliderInput("a2", "Type-2 share of lesion drive (endotype)", 0.1, 0.95, 0.70, step = 0.05),
      checkboxInput("tcs", "Background medium-potency TCS", FALSE),
      sliderInput("plb", "Placebo / emollient response", 0, 0.6, 0.15, step = 0.05),
      h4("Treatment"),
      selectInput("drug", "Systemic drug", drug_choices, selected = "DUP_q2w"),
      selectInput("drug2", "Second systemic drug (exploratory)", drug_choices, selected = "none"),
      sliderInput("weeks", "Duration (weeks)", 4, 52, 16),
      sliderInput("stopwk", "Stop drug at week (52 = never)", 4, 52, 52)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile",
          br(), tableOutput("profile"),
          plotOutput("p_profile", height = 340),
          helpText("Untreated, every state equals 1 (exact fixed point). The bars show the state at the end of the run relative to that baseline.")),
        tabPanel("2 PK & target engagement",
          plotOutput("p_pk", height = 330), plotOutput("p_te", height = 330)),
        tabPanel("3 Disease mechanism",
          plotOutput("p_mech", height = 420),
          helpText("T2: IL-4Ra signalling; Th2/Th22: effector pools; BAR: barrier deficit; ITCH: itch drive; LES: lesion activity (EASI / baseline).")),
        tabPanel("4 Clinical endpoints",
          plotOutput("p_easi", height = 320), plotOutput("p_nrs", height = 300), tableOutput("t_end")),
        tabPanel("5 Scenario comparison",
          br(), actionButton("run_sc", "Run 11 scenarios (virtual population, n = 200)"),
          plotOutput("p_sc", height = 380), tableOutput("t_sc")),
        tabPanel("6 Biomarkers",
          plotOutput("p_bio", height = 420),
          helpText("Serum TARC/CCL17 tracks STAT6 signalling and lesion size; total IgE falls slowly (plasma-cell turnover); eosinophils rise transiently under IL-4Ra or IL-13 blockade because eotaxin-3-dependent tissue homing falls before IL-5-driven production does.")),
        tabPanel("7 Virtual trial",
          br(),
          selectInput("trial", "Trial", names(ad_trials()), selected = "SOLO1"),
          sliderInput("ntr", "Patients per arm", 100, 400, 200, step = 50),
          actionButton("run_tr", "Simulate trial"),
          plotOutput("p_tr", height = 360), tableOutput("t_tr")),
        tabPanel("8 Validation",
          br(), tableOutput("t_val")),
        tabPanel("9 About",
          br(),
          tags$ul(
            tags$li("24 ODEs in hours: 14 PK states (dupilumab, tralokinumab, lebrikizumab, nemolizumab, upadacitinib, abrocitinib) and 10 disease states."),
            tags$li("Endpoints are counted per virtual patient with measurement noise, as in the trials; IGA 0/1 is read from absolute EASI with an individual threshold."),
            tags$li("Known misses and limits are listed in ad_validation_report.md, section 5.")))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive(list(A2 = input$a2))
  sim <- reactive({
    d1 <- to_drugs(input$drug); d2 <- to_drugs(input$drug2)
    drugs <- c(d1, d2[setdiff(names(d2), names(d1))])
    days <- input$weeks * 7
    stopd <- min(input$stopwk * 7, days)
    m <- param(ad_mod, c(list(TCS_ON = as.numeric(input$tcs), PLB_MAX = input$plb), pars()))
    ev <- ad_events(drugs, days = stopd)
    out <- if (is.null(ev)) mrgsim(m, end = days * 24, delta = 12)
           else mrgsim(m, events = ev, end = days * 24, delta = 12)
    d <- as.data.frame(out); d$day <- d$time / 24; d$week <- d$day / 7
    d$EASI <- input$easi0 * d$LES; d$NRS <- pmin(10, input$nrs0 * d$ITCH)
    d
  })
  untreated <- reactive({
    m <- param(ad_mod, c(list(TCS_ON = 0, PLB_MAX = 0), pars()))
    d <- as.data.frame(mrgsim(m, end = input$weeks * 7 * 24, delta = 24)); d$week <- d$time / 168; d
  })
  last <- function(d) d[nrow(d), ]

  output$profile <- renderTable({
    d <- last(sim())
    data.frame(Quantity = c("EASI (baseline -> end)", "Peak-pruritus NRS", "EASI % change", "IGA category (EASI-based)",
                            "Serum TARC (% of baseline)", "Total IgE (% of baseline)", "Blood eosinophils (% of baseline)"),
               Value = c(sprintf("%.1f -> %.1f", input$easi0, d$EASI), sprintf("%.1f -> %.1f", input$nrs0, d$NRS),
                         sprintf("%.0f %%", 100 * (d$LES - 1)),
                         cut(d$EASI, c(-Inf, 1, 7, 21, 50, Inf), labels = c("clear/almost clear", "mild", "moderate", "severe", "very severe")) |> as.character(),
                         sprintf("%.0f", 100 * d$TARC), sprintf("%.0f", 100 * d$IGE), sprintf("%.0f", 100 * d$EOS)))
  })
  output$p_profile <- renderPlot({
    d <- last(sim())
    s <- c(TH2 = d$TH2, TH22 = d$TH22, T2_signal = d$T2SIG, Barrier_deficit = d$BAR, Itch = d$ITCH, Lesion = d$LES)
    ggplot(data.frame(state = names(s), v = s), aes(state, v)) + geom_col(fill = "#3b6ea5") +
      geom_hline(yintercept = 1, linetype = 2) + labs(x = NULL, y = "Relative to untreated baseline") + theme_ad
  })
  output$p_pk <- renderPlot({
    d <- sim()
    cols <- c(C_DUP = "Dupilumab (ug/mL)", C_TRA = "Tralokinumab (ug/mL)", C_LEB = "Lebrikizumab (ug/mL)",
              C_NEM = "Nemolizumab (ug/mL)", C_UPA = "Upadacitinib (ng/mL)", C_ABR = "Abrocitinib (ng/mL)")
    l <- do.call(rbind, lapply(names(cols), function(k) data.frame(week = d$week, v = d[[k]], drug = cols[[k]])))
    l <- l[l$drug %in% l$drug[l$v > 1e-6], ]
    if (!nrow(l)) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    ggplot(l, aes(week, v, colour = drug)) + geom_line(linewidth = 1) + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Week", y = "Plasma concentration") + theme_ad + theme(legend.position = "none")
  })
  output$p_te <- renderPlot({
    d <- sim()
    l <- rbind(data.frame(week = d$week, v = d$RO_IL4R, k = "IL-4Ra signal block (%)"),
               data.frame(week = d$week, v = d$IL13_NEUT, k = "IL-13 neutralised (%)"),
               data.frame(week = d$week, v = d$RO_IL31R, k = "IL-31RA block (%)"),
               data.frame(week = d$week, v = d$JAK1_INH, k = "JAK1 signal block (%)"))
    ggplot(l, aes(week, v, colour = k)) + geom_line(linewidth = 1) + ylim(0, 100) +
      labs(x = "Week", y = "%", colour = NULL) + theme_ad
  })
  output$p_mech <- renderPlot({
    d <- sim()
    st <- c("T2SIG", "TH2", "TH22", "BAR", "ITCH", "LES", "PLB", "TCS")
    l <- do.call(rbind, lapply(st, function(k) data.frame(week = d$week, v = d[[k]], state = k)))
    ggplot(l, aes(week, v, colour = state)) + geom_line(linewidth = 1) +
      labs(x = "Week", y = "Relative level", colour = NULL) + theme_ad
  })
  output$p_easi <- renderPlot({
    d <- sim(); u <- untreated()
    ggplot() + geom_line(data = d, aes(week, EASI, colour = "Treated"), linewidth = 1.2) +
      geom_line(data = u, aes(week, input$easi0 * LES, colour = "Untreated"), linetype = 2) +
      geom_hline(yintercept = input$easi0 * c(0.5, 0.25, 0.1), colour = "grey50", linetype = 3) +
      annotate("text", x = 0.3, y = input$easi0 * c(0.5, 0.25, 0.1), label = c("EASI-50", "EASI-75", "EASI-90"),
               vjust = -0.3, hjust = 0, size = 3.5) +
      labs(x = "Week", y = "EASI (typical patient)", colour = NULL) + theme_ad
  })
  output$p_nrs <- renderPlot({
    d <- sim()
    ggplot(d, aes(week, NRS)) + geom_line(colour = "#b5473a", linewidth = 1.2) +
      geom_hline(yintercept = input$nrs0 - 4, linetype = 3) + ylim(0, 10) +
      labs(x = "Week", y = "Peak-pruritus NRS") + theme_ad
  })
  output$t_end <- renderTable({
    d <- sim(); w <- c(1, 2, 4, 8, 12, 16, 24, 36, 52); w <- w[w <= input$weeks]
    x <- d[match(w * 7 * 24, d$time), ]
    data.frame(Week = w, EASI = round(x$EASI, 1), `EASI % change` = round(100 * (x$LES - 1)),
               NRS = round(x$NRS, 1), check.names = FALSE)
  })
  sc <- eventReactive(input$run_sc, ad_scenarios(n = 200, weeks = 52), ignoreNULL = FALSE)
  output$p_sc <- renderPlot({
    s <- sc()
    ggplot(s, aes(week, EASI75, colour = scenario)) + geom_line(linewidth = 1) + geom_point() +
      labs(x = "Week", y = "EASI-75 responders (%)", colour = NULL) + theme_ad +
      guides(colour = guide_legend(ncol = 3))
  })
  output$t_sc <- renderTable({
    s <- sc(); s <- s[s$week == 16, ]
    data.frame(Scenario = s$scenario, `EASI-75 %` = round(s$EASI75, 1), `IGA 0/1 %` = round(s$IGA01, 1),
               `Itch >=4-pt %` = round(s$ITCH4, 1), `EASI % change` = round(s$PCT_EASI, 1), check.names = FALSE)
  })
  output$p_bio <- renderPlot({
    d <- sim()
    l <- rbind(data.frame(week = d$week, v = 100 * d$TARC, k = "Serum TARC/CCL17 (% baseline)"),
               data.frame(week = d$week, v = 100 * d$IGE, k = "Total IgE (% baseline)"),
               data.frame(week = d$week, v = 100 * d$EOS, k = "Blood eosinophils (% baseline)"),
               data.frame(week = d$week, v = 100 * (1 - d$BAR) / 1, k = "Barrier recovery (% of deficit removed)"))
    ggplot(l, aes(week, v)) + geom_line(colour = "#3b6ea5", linewidth = 1.1) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Week", y = NULL) + theme_ad
  })
  trial_obs <- list(
    SOLO1 = c(PBO = 15, DUP_Q2W = 51, DUP_QW = 52), SOLO2 = c(PBO = 12, DUP_Q2W = 44, DUP_QW = 48),
    CHRONOS = c(PBO = 23, DUP_Q2W = 69, DUP_QW = 64), MU1 = c(PBO = 16, UPA15 = 70, UPA30 = 80),
    MU2 = c(PBO = 13, UPA15 = 60, UPA30 = 73), HEADSUP = c(UPA30 = 71, DUP_Q2W = 61.1),
    MONO1 = c(PBO = 12, ABR100 = 40, ABR200 = 63), MONO2 = c(PBO = 10.4, ABR100 = 44.5, ABR200 = 61),
    COMPARE = c(PBO = 27.1, ABR100 = 58.7, ABR200 = 70.3, DUP_Q2W = 58.1),
    ECZTRA1 = c(PBO = 12.7, TRA = 25), ECZTRA2 = c(PBO = 11.4, TRA = 33.2), ECZTRA3 = c(PBO = 35.7, TRA = 56),
    ADV1 = c(PBO = 16.2, LEB = 58.8), ADV2 = c(PBO = 18.1, LEB = 52.1),
    ARCADIA1 = c(PBO = 29, NEM = 44), ARCADIA2 = c(PBO = 30, NEM = 42))
  tr <- eventReactive(input$run_tr, {
    t <- ad_trial(input$trial, n = input$ntr)
    wk <- attr(t, "wk")
    days <- sort(unique(c(7, 14, 28, wk * 7)))
    do.call(rbind, lapply(names(t), function(a) do.call(rbind, lapply(days, function(dd)
      data.frame(arm = a, week = dd / 7, t(ad_sum(t[[a]], dd)))))))
  }, ignoreNULL = FALSE)
  output$p_tr <- renderPlot({
    x <- tr()
    ggplot(x, aes(week, EASI75, colour = arm)) + geom_line(linewidth = 1.1) + geom_point(size = 2) +
      labs(x = "Week", y = "EASI-75 (%)", colour = NULL, title = isolate(input$trial)) + theme_ad
  })
  output$t_tr <- renderTable({
    x <- tr(); x <- x[x$week == max(x$week), ]
    ob <- trial_obs[[isolate(input$trial)]]
    data.frame(Arm = x$arm, `Model EASI-75 %` = round(x$EASI75, 1),
               `Observed EASI-75 %` = if (is.null(ob)) NA else unname(ob[x$arm]),
               `Model IGA 0/1 %` = round(x$IGA01, 1), `Model itch >=4 %` = round(x$ITCH4, 1),
               `Model EASI % change` = round(x$PCT_EASI, 1), check.names = FALSE)
  })
  output$t_val <- renderTable({
    f <- file.path(.ad_dir, "ad_calibration.csv")
    if (!file.exists(f)) f <- "ad_calibration.csv"
    if (!file.exists(f)) f <- file.path("atopic-dermatitis", "independent_validation_b", "ad_calibration.csv")
    if (!file.exists(f)) return(data.frame(note = "Run Rscript ad_mrgsolve_model.R to create ad_calibration.csv"))
    read.csv(f)
  })
}

shinyApp(ui, server)
