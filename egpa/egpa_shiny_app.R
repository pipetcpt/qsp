## ============================================================================
## EGPA QSP Dashboard  (Shiny)
## Eosinophilic Granulomatosis with Polyangiitis — model v2.0
## ============================================================================
## Run with:  shiny::runApp("egpa_shiny_app.R")
##
## The app does NOT carry its own copy of the ODE system.  v1.0 did, and the
## two copies had already drifted apart by the time anyone looked.  Instead the
## `code` string is lifted out of egpa_mrgsolve_model.R at start-up, so the
## dashboard and the model file cannot disagree.
##
## Tabs
##   1. Patient profile      phenotype sliders and the resulting baseline
##   2. Pharmacokinetics     all five drugs, observed vs model
##   3. Eosinophil axis      IL-5 (total and free), marrow, blood, tissue
##   4. Humoral axis         B cells, plasmablasts, anti-MPO, IgE
##   5. Disease activity     BVAS and its two item blocks, steroid dose
##   6. Organ endpoints      FEV1, LVEF, eGFR, damage accrual
##   7. Scenario comparison  the eight treatment scenarios side by side
##   8. Virtual trial        response-adaptive taper, MIRRA-style readouts
##   9. Model & calibration  equations, parameters, trial anchors
## ============================================================================

`%||%` <- function(a, b) if (is.null(a)) b else a

## NOTE: mrgsolve exports its own req(), which masks shiny::req() whenever
## mrgsolve is attached after shiny.  Every req() below is therefore qualified.
suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

## ---------------------------------------------------------------------------
## Load the single source of truth for the model code
## ---------------------------------------------------------------------------
.model_file <- local({
  cands <- c("egpa_mrgsolve_model.R",
             file.path("egpa", "egpa_mrgsolve_model.R"),
             file.path("..", "egpa", "egpa_mrgsolve_model.R"))
  hit <- Find(file.exists, cands)
  if (is.null(hit))
    stop("egpa_mrgsolve_model.R not found; run the app from the egpa/ directory.")
  hit
})

egpa_code <- local({
  src <- readLines(.model_file, warn = FALSE)
  a <- grep("^code <- '", src)[1]
  b <- grep("^mod <- mcode_cache", src)[1]
  if (is.na(a) || is.na(b))
    stop("Could not locate the model code block in ", .model_file)
  txt <- paste(src[a:(b - 1)], collapse = "\n")
  eval(parse(text = txt))
})

mod <- mcode_cache("egpa_qsp_v2_app", egpa_code)
CMTS <- names(init(mod))

## ---------------------------------------------------------------------------
## Dosing helpers (mirrors of the ones in the model script)
## ---------------------------------------------------------------------------
ev_pred <- function(mg, start, days) {
  if (mg <= 0 || days <= 0) return(NULL)
  ev(cmt = "PRED_GUT", amt = mg, ii = 1, addl = days - 1, time = start)
}
pred_taper_events <- function(start_mg = 12, end_day = 364,
                              taper_to = 4, taper_days = 140,
                              withdraw = FALSE, withdraw_day = 224) {
  steps <- seq(0, taper_days, by = 28)
  doses <- seq(start_mg, taper_to, length.out = length(steps))
  evs <- lapply(seq_along(steps), function(i) ev_pred(doses[i], steps[i], 28))
  tail_start <- taper_days + 28
  if (withdraw && withdraw_day < end_day) {
    evs <- c(evs, list(ev_pred(taper_to, tail_start, withdraw_day - tail_start)),
             list(ev_pred(1e-4, withdraw_day, end_day - withdraw_day)))
  } else {
    evs <- c(evs, list(ev_pred(taper_to, tail_start, end_day - tail_start)))
  }
  Reduce(`+`, Filter(Negate(is.null), evs))
}
ev_mepo  <- function(n = 13, dose = 300)
  ev(cmt = "MEPO_SC", amt = dose, ii = 28, addl = n - 1, time = 0)
ev_benra <- function(end_day = 364, dose = 30) {
  ind <- ev(cmt = "BENRA_SC", amt = dose, ii = 28, addl = 2, time = 0)
  n_m <- max(1, floor((end_day - 84) / 56) + 1)
  ind + ev(cmt = "BENRA_SC", amt = dose, ii = 56, addl = n_m - 1, time = 84)
}
ev_rtx <- function(dose = 1000)
  ev(cmt = "RTX_C", amt = dose, time = 0) + ev(cmt = "RTX_C", amt = dose, time = 14) +
  ev(cmt = "RTX_C", amt = dose, time = 182) + ev(cmt = "RTX_C", amt = dose, time = 196)
ev_cyc <- function(wt = 70, mgkg = 15)
  Reduce(`+`, lapply(c(0, 14, 28, 49, 70, 91),
                     function(t) ev(cmt = "CYC_C", amt = mgkg * wt, time = t)))

SCEN <- c("Prednisolone alone",
          "Mepolizumab 300 mg + taper",
          "Benralizumab 30 mg + taper",
          "Rituximab 1 g x2 + taper",
          "Pulse cyclophosphamide + steroid",
          "No treatment",
          "Steroid withdrawal on mepolizumab")

build_events <- function(scen, start_mg) {
  switch(scen,
    "Prednisolone alone"               = pred_taper_events(start_mg),
    "Mepolizumab 300 mg + taper"       = pred_taper_events(start_mg) + ev_mepo(),
    "Benralizumab 30 mg + taper"       = pred_taper_events(start_mg) + ev_benra(),
    "Rituximab 1 g x2 + taper"         = pred_taper_events(start_mg) + ev_rtx(),
    "Pulse cyclophosphamide + steroid" = pred_taper_events(start_mg, taper_to = 7.5) + ev_cyc(),
    "No treatment"                     = NULL,
    "Steroid withdrawal on mepolizumab"= pred_taper_events(start_mg, withdraw = TRUE) + ev_mepo())
}

simulate <- function(scen, pars, end = 364, delta = 1) {
  ev <- build_events(scen, pars$start_mg)
  m  <- mod %>% param(TRIG = pars$TRIG, ANCA_POS = pars$ANCA_POS,
                      EC50_p_v = pars$EC50, EC50_p_th2 = pars$EC50,
                      EC50_p_a = pars$EC50, F_IL5IND = pars$F_IL5IND,
                      w_th2 = pars$w_th2)
  out <- if (is.null(ev)) mrgsim(m, end = end, delta = delta)
         else mrgsim(m, events = ev, end = end, delta = delta)
  as_tibble(out) %>% mutate(Week = time / 7)
}

gg <- function(d, ycol, ylab, title, hline = NA, colour = "#1f6f8b") {
  p <- ggplot(d, aes(x = Week, y = .data[[ycol]])) +
    geom_line(linewidth = 1, colour = colour) +
    labs(x = "Week", y = ylab, title = title) +
    theme_bw(base_size = 12)
  if (!is.na(hline))
    p <- p + geom_hline(yintercept = hline, linetype = "dashed", colour = "grey40")
  p
}
ggm <- function(d, cols, ylab, title) {
  d %>% select(Week, all_of(cols)) %>%
    pivot_longer(-Week, names_to = "Series", values_to = "Value") %>%
    ggplot(aes(Week, Value, colour = Series)) +
    geom_line(linewidth = 1) +
    labs(x = "Week", y = ylab, title = title, colour = NULL) +
    theme_bw(base_size = 12) + theme(legend.position = "bottom")
}

## ============================================================================
## UI
## ============================================================================
ui <- fluidPage(
  titlePanel("EGPA QSP Dashboard — eosinophilic granulomatosis with polyangiitis (model v2.0)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient phenotype"),
      sliderInput("TRIG", "Disease trigger intensity (1 = typical active EGPA)",
                  min = 0.3, max = 3.0, value = 1.0, step = 0.1),
      radioButtons("ANCA", "Anti-MPO (ANCA) status",
                   choices = c("Negative" = 0, "Positive" = 1), selected = 0,
                   inline = TRUE),
      sliderInput("EC50", "Prednisolone EC50 (mg/L) — lower = more steroid-sensitive",
                  min = 0.010, max = 0.120, value = 0.035, step = 0.005),
      sliderInput("F_IL5IND", "IL-5-independent share of eosinopoiesis",
                  min = 0.02, max = 0.45, value = 0.12, step = 0.01),
      sliderInput("w_th2", "Weight of the non-eosinophil (Th2) vasculitic arm",
                  min = 0.03, max = 0.30, value = 0.10, step = 0.01),
      hr(),
      h4("Treatment"),
      selectInput("scen", "Scenario", choices = SCEN, selected = SCEN[2]),
      sliderInput("start_mg", "Starting prednisolone dose (mg/day)",
                  min = 0, max = 60, value = 12, step = 1),
      hr(),
      helpText("Every curve is produced by the same 31-state ODE system",
               "defined in egpa_mrgsolve_model.R; this app holds no",
               "separate copy of the equations.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1. Patient profile",
                 br(), verbatimTextOutput("profile"),
                 plotOutput("p_profile", height = "330px")),
        tabPanel("2. Pharmacokinetics",
                 br(), plotOutput("p_pk_mab", height = "300px"),
                 plotOutput("p_pk_small", height = "300px")),
        tabPanel("3. Eosinophil axis",
                 br(), plotOutput("p_eos", height = "300px"),
                 plotOutput("p_il5", height = "300px")),
        tabPanel("4. Humoral axis",
                 br(), plotOutput("p_bcell", height = "300px"),
                 plotOutput("p_anca", height = "300px")),
        tabPanel("5. Disease activity",
                 br(), plotOutput("p_bvas", height = "320px"),
                 plotOutput("p_act", height = "300px")),
        tabPanel("6. Organ endpoints",
                 br(), plotOutput("p_organ", height = "320px"),
                 plotOutput("p_damage", height = "280px")),
        tabPanel("7. Scenario comparison",
                 br(), plotOutput("p_cmp_bvas", height = "320px"),
                 plotOutput("p_cmp_eos", height = "300px"),
                 tableOutput("t_cmp")),
        tabPanel("8. Virtual trial",
                 br(),
                 fluidRow(
                   column(4, sliderInput("ntrial", "Patients per arm",
                                         min = 40, max = 300, value = 120, step = 20)),
                   column(4, sliderInput("screen_mg",
                                         "Eligibility: active below (mg/day)",
                                         min = 0, max = 6, value = 2, step = 1)),
                   column(4, br(), actionButton("run_trial", "Run virtual trial",
                                                class = "btn-primary"))),
                 helpText("Placebo, mepolizumab and benralizumab arms, each on a",
                          "response-adaptive steroid taper, as in MIRRA/MANDARA."),
                 tableOutput("t_trial"),
                 plotOutput("p_trial", height = "300px")),
        tabPanel("9. Model & calibration",
                 br(), htmlOutput("doc"),
                 tableOutput("t_par"))
      )
    )
  )
)

## ============================================================================
## SERVER
## ============================================================================
server <- function(input, output, session) {

  pars <- reactive(list(TRIG = input$TRIG,
                        ANCA_POS = as.numeric(input$ANCA),
                        EC50 = input$EC50,
                        F_IL5IND = input$F_IL5IND,
                        w_th2 = input$w_th2,
                        start_mg = input$start_mg))

  sim <- reactive(simulate(input$scen, pars()))

  base <- reactive(simulate("No treatment", pars(), end = 1, delta = 1))

  ## ---- 1. Patient profile -------------------------------------------------
  output$profile <- renderPrint({
    b <- base(); s <- sim()
    cat(sprintf(
"Untreated baseline for this phenotype (the model's active-disease fixed point)
  Blood eosinophils      %8.0f cells/uL
  Tissue eosinophil load %8.2f  (1 = reference active disease)
  Total serum IL-5       %8.1f pg/mL
  Total IgE              %8.0f kU/L
  Anti-MPO               %8.1f IU/mL
  Vasculitis activity    %8.2f  (0-10)
  Airway/ENT activity    %8.2f
  BVAS                   %8.1f
  FEV1                   %8.1f %% predicted

Selected scenario: %s
  BVAS at week 52        %8.1f
  Blood eosinophils      %8.0f cells/uL
  Prednisolone           %8.2f mg/day
  In remission           %8s
  Damage accrued (VDI)   %8.2f\n",
      b$EOS_B[1], b$EOS_T[1], b$IL5[1], b$IGE[1], b$ANCA[1],
      b$VASC[1], b$AIRWAY[1], b$BVAS[1], b$FEV1[1],
      input$scen,
      tail(s$BVAS, 1), tail(s$EOS_B, 1), tail(s$PREDMGD, 1),
      ifelse(tail(s$REMIS, 1) > 0, "yes", "no"), tail(s$VDI, 1)))
  })

  output$p_profile <- renderPlot({
    s <- sim()
    ggm(s, c("VASC", "AIRWAY"), "Activity (normalised / 0-10)",
        "Disease activity components over 52 weeks")
  })

  ## ---- 2. Pharmacokinetics ------------------------------------------------
  output$p_pk_mab <- renderPlot(
    ggm(sim(), c("Cmepo_t", "Cbenra_t", "Crtx_t"), "ug/mL",
        "Monoclonal antibody concentrations"))
  output$p_pk_small <- renderPlot(
    ggm(sim(), c("Cpred_t", "C4oh_t"), "mg/L",
        "Prednisolone and 4-OH-cyclophosphamide"))

  ## ---- 3. Eosinophil axis -------------------------------------------------
  output$p_eos <- renderPlot(
    gg(sim(), "EOS_B", "cells/uL", "Blood eosinophils", hline = 500,
       colour = "#8B008B"))
  output$p_il5 <- renderPlot(
    ggm(sim(), c("IL5", "IL5free_t"), "pg/mL",
        "Total vs free serum IL-5 (mepolizumab raises total while free collapses)"))

  ## ---- 4. Humoral axis ----------------------------------------------------
  output$p_bcell <- renderPlot(
    gg(sim(), "BCELL", "cells/uL", "Circulating CD19+ B cells",
       colour = "#1f6f8b"))
  output$p_anca <- renderPlot(
    ggm(sim(), c("ANCA", "IGE"), "IU/mL (anti-MPO) / kU/L (IgE)",
        "Anti-MPO titre and total IgE"))

  ## ---- 5. Disease activity ------------------------------------------------
  output$p_bvas <- renderPlot(
    ggm(sim(), c("BVAS", "BVASv", "BVASa"), "BVAS points",
        "BVAS and its vascular / airway item blocks"))
  output$p_act <- renderPlot(
    gg(sim(), "PREDMGD", "mg/day", "Prednisolone-equivalent daily dose",
       hline = 4, colour = "#b35806"))

  ## ---- 6. Organ endpoints -------------------------------------------------
  output$p_organ <- renderPlot(
    ggm(sim(), c("FEV1", "LVEF", "EGFR"), "% predicted / % / mL/min/1.73m2",
        "Pulmonary, cardiac and renal endpoints"))
  output$p_damage <- renderPlot(
    ggm(sim(), c("CARD", "NERV", "RENAL", "VDI"), "Score",
        "Organ dysfunction and irreversible damage"))

  ## ---- 7. Scenario comparison ---------------------------------------------
  cmp <- reactive({
    bind_rows(lapply(SCEN, function(s)
      simulate(s, pars()) %>% mutate(Scenario = s)))
  })
  output$p_cmp_bvas <- renderPlot({
    ggplot(cmp(), aes(Week, BVAS, colour = Scenario)) + geom_line(linewidth = 1) +
      labs(y = "BVAS", title = "Disease activity by scenario", colour = NULL) +
      theme_bw(base_size = 12) + theme(legend.position = "bottom")
  })
  output$p_cmp_eos <- renderPlot({
    ggplot(cmp(), aes(Week, EOS_B, colour = Scenario)) + geom_line(linewidth = 1) +
      scale_y_log10() +
      labs(y = "Blood eosinophils (cells/uL, log)",
           title = "Blood eosinophils by scenario", colour = NULL) +
      theme_bw(base_size = 12) + theme(legend.position = "bottom")
  })
  output$t_cmp <- renderTable({
    cmp() %>% filter(time == max(time)) %>%
      transmute(Scenario, BVAS = round(BVAS, 2),
                `Blood eos` = round(EOS_B),
                `Anti-MPO` = round(ANCA, 1),
                `FEV1 %` = round(FEV1, 1), `LVEF %` = round(LVEF, 1),
                `eGFR` = round(EGFR, 1), VDI = round(VDI, 2),
                `Pred mg/d` = round(PREDMGD, 2),
                Remission = ifelse(REMIS > 0, "yes", "no"))
  })

  ## ---- 8. Virtual trial ---------------------------------------------------
  LADDER <- c(0, 1, 2, 3, 4, 5, 7.5, 10, 12.5, 15, 20, 25, 30, 40)
  TARGET_RUNG <- which(LADDER == 4)
  PARCOLS <- c("TRIG", "ANCA_POS", "EC50_p_v", "EC50_p_th2", "EC50_p_a",
               "F_IL5IND", "w_th2")

  adaptive_trial <- function(vpop, drug = "none", start_mg = 12,
                             nblock = 13, blockdays = 28) {
    rung <- rep(which.min(abs(LADDER - start_mg)), nrow(vpop))
    streak <- rep(0L, nrow(vpop)); state <- NULL; out <- list()
    for (b in seq_len(nblock)) {
      dose <- LADDER[rung]
      idat <- vpop %>% select(ID, all_of(PARCOLS)) %>%
        mutate(PRED_MGD = dose, ICDATA = if (is.null(state)) 0 else 1)
      if (!is.null(state)) idat <- bind_cols(idat, state)
      evs <- NULL
      if (drug == "mepo") evs <- ev(cmt = "MEPO_SC", amt = 300, time = 0)
      if (drug == "benra" && (b <= 3 || (b - 4) %% 2 == 0))
        evs <- ev(cmt = "BENRA_SC", amt = 30, time = 0)
      sm <- mod %>% idata_set(idat)
      sm <- if (is.null(evs)) mrgsim(sm, end = blockdays, delta = 7)
            else mrgsim(sm, events = evs, end = blockdays, delta = 7, obsonly = TRUE)
      sm <- as_tibble(sm)
      out[[b]] <- sm %>% filter(time > 0 | b == 1) %>%
        mutate(time = time + (b - 1) * blockdays,
               PRED_MG = dose[match(ID, vpop$ID)])
      last <- sm %>% group_by(ID) %>% slice_tail(n = 1) %>% ungroup() %>%
        arrange(match(ID, vpop$ID))
      state <- last %>% select(all_of(CMTS)) %>% rename_with(~ paste0(.x, "_0"))
      ok <- last$BVAS <= 0
      streak <- ifelse(ok, streak + 1L, 0L)
      step <- ifelse(!ok, 2L, ifelse(rung > TARGET_RUNG, -1L,
                                     ifelse(streak >= 2L, -1L, 0L)))
      rung <- pmin(pmax(rung + step, 1), length(LADDER))
    }
    bind_rows(out) %>% distinct(ID, time, .keep_all = TRUE) %>% arrange(ID, time)
  }

  trial <- eventReactive(input$run_trial, {
    withProgress(message = "Simulating virtual trial", value = 0, {
      set.seed(20261218)
      np <- input$ntrial * 12
      pool <- tibble(ID = seq_len(np),
                     TRIG = exp(rnorm(np, log(1), 0.55)),
                     ANCA_POS = rbinom(np, 1, 0.35),
                     EC50_p_v = exp(rnorm(np, log(0.035), 0.40)),
                     F_IL5IND = pmin(.45, pmax(.02, exp(rnorm(np, log(.12), .45)))),
                     w_th2 = pmin(.30, pmax(.03, exp(rnorm(np, log(.10), .40))))) %>%
        mutate(EC50_p_th2 = EC50_p_v, EC50_p_a = EC50_p_v)
      incProgress(0.1, detail = "screening for eligibility")
      sc <- mod %>% idata_set(pool) %>%
        mrgsim(events = ev_pred(max(input$screen_mg, 1e-4), 0, 168),
               end = 168, delta = 28, obsonly = TRUE) %>% as_tibble() %>%
        filter(time == 168) %>% select(ID, bs = BVAS)
      el <- pool %>% inner_join(sc, by = "ID") %>% filter(bs > 0)
      validate(need(nrow(el) >= 20,
                    "Too few eligible patients; raise the eligibility dose."))
      N <- min(input$ntrial, nrow(el))
      vp <- el %>% slice_head(n = N) %>% mutate(ID = seq_len(N))
      res <- list()
      for (i in seq_along(c("none", "mepo", "benra"))) {
        d <- c("none", "mepo", "benra")[i]
        incProgress(0.3, detail = paste("arm:", d))
        res[[d]] <- adaptive_trial(vp, d)
      }
      list(vp = vp, res = res)
    })
  })

  trial_stats <- reactive({
    tr <- trial()
    f <- function(d, lab) {
      w <- d %>% mutate(wk = time / 7)
      r36 <- w %>% filter(wk == 36) %>% select(ID, b36 = BVAS, p36 = PRED_MG)
      r48 <- w %>% filter(wk == 48) %>% select(ID, b48 = BVAS, p48 = PRED_MG)
      both <- inner_join(r36, r48, by = "ID") %>%
        summarise(p = mean(b36 <= 0 & p36 <= 4 & b48 <= 0 & p48 <= 4)) %>% pull(p)
      acc <- w %>% filter(wk >= 4) %>% group_by(ID) %>%
        summarise(n = sum(BVAS <= 0 & PRED_MG <= 4), .groups = "drop")
      ocs0 <- w %>% filter(wk >= 48, wk <= 52) %>% group_by(ID) %>%
        summarise(z = all(PRED_MG <= 0 & BVAS <= 0), .groups = "drop") %>%
        summarise(p = mean(z)) %>% pull(p)
      tibble(Arm = lab,
             `Remission wk36+48 (%)` = round(100 * both, 1),
             `Accrued remission >=24 wk (%)` = round(100 * mean(acc$n >= 24), 1),
             `Zero remission weeks (%)` = round(100 * mean(acc$n == 0), 1),
             `OCS 0 mg wk48-52 (%)` = round(100 * ocs0, 1),
             `Mean OCS wk48-52 (mg/d)` =
               round(mean(w %>% filter(wk >= 48, wk <= 52) %>% pull(PRED_MG)), 2),
             `Annualised relapse rate` =
               round(mean(w %>% filter(wk == 52) %>% pull(CUMHAZ)), 2),
             `Median eos wk52 (/uL)` =
               round(median(w %>% filter(wk == 52) %>% pull(EOS_B))))
    }
    out <- bind_rows(f(tr$res$none, "Placebo + adaptive taper"),
                     f(tr$res$mepo, "Mepolizumab 300 mg"),
                     f(tr$res$benra, "Benralizumab 30 mg"))
    out <- out %>% mutate(across(-Arm, ~ format(.x, trim = TRUE)))
    bind_rows(out,
      tibble(Arm = "MIRRA published (placebo / mepolizumab)",
             `Remission wk36+48 (%)` = "3 / 32",
             `Accrued remission >=24 wk (%)` = "3 / 28",
             `Zero remission weeks (%)` = "81 / 47",
             `OCS 0 mg wk48-52 (%)` = "3 / 18",
             `Mean OCS wk48-52 (mg/d)` = "-",
             `Annualised relapse rate` = "2.27 / 1.14",
             `Median eos wk52 (/uL)` = "-"))
  })

  output$t_trial <- renderTable({
    shiny::req(input$run_trial)
    trial_stats()
  })

  output$p_trial <- renderPlot({
    shiny::req(input$run_trial)
    tr <- trial()
    bind_rows(lapply(names(tr$res), function(k)
      tr$res[[k]] %>% mutate(Arm = k))) %>%
      group_by(Arm, Week = time / 7) %>%
      summarise(OCS = mean(PRED_MG), .groups = "drop") %>%
      ggplot(aes(Week, OCS, colour = Arm)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 4, linetype = "dashed", colour = "grey40") +
      labs(y = "Mean prednisolone dose (mg/day)",
           title = "Steroid-sparing under a response-adaptive taper", colour = NULL) +
      theme_bw(base_size = 12) + theme(legend.position = "bottom")
  })

  ## ---- 9. Documentation ---------------------------------------------------
  output$doc <- renderUI(HTML(
"<h4>What this model is</h4>
<p>A 31-state ODE system for eosinophilic granulomatosis with polyangiitis,
written in <code>mrgsolve</code>, with time in <b>days</b> and drug amounts in
<b>mg</b>.  Five drugs are represented with their own pharmacokinetics
(mepolizumab, benralizumab, prednisolone, cyclophosphamide, rituximab) and act
on a disease model built around three separable drivers of vasculitic
activity.</p>

<h4>The three vasculitic arms</h4>
<p>Vasculitis activity is driven by a weighted sum of (i) tissue eosinophil
burden through a Hill function, (ii) ANCA-mediated neutrophil activation in
anti-MPO-positive patients only, and (iii) a residual Th2/lymphocytic arm.
Anti-IL-5 therapy acts almost entirely on the first.  This is why mepolizumab
and benralizumab put only a minority of patients into remission even though
they nearly abolish the eosinophil count, and it is the single structural
feature that lets the model reproduce MIRRA rather than predicting a cure.</p>

<h4>The IL-5-independent floor</h4>
<p>Eosinophilopoiesis retains a floor (<code>F_IL5IND</code>, default 0.12)
that no amount of IL-5 neutralisation can remove, standing for GM-CSF and IL-3
signalling.  Mepolizumab therefore plateaus at roughly an 85 % reduction in
blood eosinophils, while benralizumab &mdash; which kills the IL-5R&alpha;-bearing
cell by ADCC instead of removing its growth factor &mdash; exceeds 95 %.  Move the
slider in the sidebar to see the two drugs separate.</p>

<h4>Steady state</h4>
<p>Every immunological state is written in k<sub>in</sub>/k<sub>out</sub> form
with k<sub>in</sub> = k<sub>out</sub> &times; baseline, so an untreated patient
sits on an exact algebraic fixed point (drift below 1e-6 over a simulated
year).  Only the damage integrals move, which is what untreated EGPA does.</p>

<h4>Calibration anchors</h4>
<ul>
<li>MIRRA (mepolizumab): remission at weeks 36 and 48, accrued remission,
relapse rate, steroid withdrawal</li>
<li>MANDARA (benralizumab vs mepolizumab): non-inferiority, greater steroid
sparing</li>
<li>REOVAS (rituximab): remission at 6 months in the ANCA-positive subgroup</li>
<li>Published population PK for all five drugs</li>
</ul>
<p>Full detail, including what the model does <i>not</i> fit, is in
<code>egpa_validation_report.md</code>; every PMID is in
<code>egpa_references.md</code>.</p>"))

  output$t_par <- renderTable({
    p <- as.list(param(mod))
    keep <- c("TRIG", "ANCA_POS", "F_IL5IND", "w_eos", "w_anca", "w_th2",
              "EOSB_ACT", "IL5_ACT", "IGE_ACT", "ANCA_ACT", "VASC_ACT",
              "EC50_p_v", "EC50_p_eos", "kmax_benra", "kmax_rtx", "EC50_rtx",
              "CL_mepo", "CL_benra", "CL_pred", "CL_rtx", "CL_cyc")
    tibble(Parameter = keep, Value = unlist(p[keep]))
  })
}

shinyApp(ui, server)
