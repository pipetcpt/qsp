## =====================================================================
##  ANDROGENETIC ALOPECIA QSP — Shiny dashboard (v2.0, 2026-12-11)
##  11 tabs.  Sources aga_mrgsolve_model.R from the same directory.
##  Run:  shiny::runApp("aga_shiny_app.R")  or  Rscript -e 'shiny::runApp("aga_shiny_app.R")'
## =====================================================================

library(shiny)
library(mrgsolve)
library(dplyr)
library(tidyr)
library(ggplot2)

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
model_file <- if (file.exists(file.path(app_dir, "aga_mrgsolve_model.R")))
  file.path(app_dir, "aga_mrgsolve_model.R") else "aga_mrgsolve_model.R"
source(model_file)   # defines mod, aga_intact, burn_in, run_arm, ev_*, mx_pop, aga_female
cal_file <- file.path(dirname(model_file), "aga_calibration.csv")

theme_set(theme_bw(base_size = 12) +
          theme(panel.grid.minor = element_blank(),
                strip.background = element_rect(fill = "grey95")))

ARMS <- c("none", "finasteride 1 mg", "finasteride 0.2 mg", "finasteride 5 mg",
          "dutasteride 0.5 mg", "topical finasteride 0.25% spray",
          "topical minoxidil 5% BID", "topical minoxidil 2% BID",
          "oral minoxidil 1 mg", "oral minoxidil 5 mg", "spironolactone 100 mg",
          "finasteride 1 mg + minoxidil 5%", "dutasteride + minoxidil 5%")

make_ev <- function(lab, days, adh = 7) {
  e <- switch(lab,
    "none" = NULL,
    "finasteride 1 mg"    = ev_fin(1, days),
    "finasteride 0.2 mg"  = ev_fin(0.2, days),
    "finasteride 5 mg"    = ev_fin(5, days),
    "dutasteride 0.5 mg"  = ev_dut(0.5, days),
    "topical finasteride 0.25% spray" = ev_topfin(days = days),
    "topical minoxidil 5% BID" = ev_mxt(50, days),
    "topical minoxidil 2% BID" = ev_mxt(20, days),
    "oral minoxidil 1 mg" = ev_mxo(1, days),
    "oral minoxidil 5 mg" = ev_mxo(5, days),
    "spironolactone 100 mg" = ev_spi(100, days),
    "finasteride 1 mg + minoxidil 5%" = c(ev_fin(1, days), ev_mxt(50, days)),
    "dutasteride + minoxidil 5%"      = c(ev_dut(0.5, days), ev_mxt(50, days)))
  if (!is.null(e) && adh < 7 && grepl("^(finasteride|dutasteride|spirono)", lab) && !grepl("\\+", lab))
    e <- ev_thin(e, adh)
  e
}

## ------------------------------------------------------------------ UI
ui <- fluidPage(
  titlePanel("Androgenetic alopecia \u2014 QSP model v2.0 (50 ODE states)"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      radioButtons("sex", "Phenotype",
                   c("Male pattern" = "M", "Female pattern (post-menopausal)" = "F")),
      sliderInput("gs", "Genetic susceptibility GS (men)", 0.9, 1.4, 1.10, 0.05),
      conditionalPanel("input.sex == 'F'",
        sliderInput("arind", "Androgen-independent drive ARIND (women)", 0.6, 0.9, 0.75, 0.01)),
      sliderInput("target", "Presenting hair count (per 5.07 cm2)", 600, 1200, 876, 25),
      helpText("The presenting patient is grown: the untreated model runs from an intact ",
               "18-year-old scalp until it reaches this count."),
      hr(),
      selectInput("d1", "Arm 1", ARMS, selected = "finasteride 1 mg"),
      selectInput("d2", "Arm 2", ARMS, selected = "topical minoxidil 5% BID"),
      radioButtons("sultsel", "Follicular SULT1A1 (minoxidil activation)",
                   c("population mix (40 % responders)" = "pop",
                     "responder (2.0)" = "R", "non-responder (0.05)" = "N")),
      sliderInput("adh", "Adherence, oral 5ARI / spironolactone (doses per 7 days)", 1, 7, 7, 1),
      sliderInput("stopm", "Stop treatment at (months, 0 = never)", 0, 48, 0, 6),
      sliderInput("years", "Follow-up (years)", 1, 5, 2, 1),
      checkboxInput("seti", "Add full CRTH2 blockade (setipiprant) to both arms", FALSE),
      actionButton("go", "Run", class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("1 \u00b7 Patient",        plotOutput("p_pat", height = 480), tableOutput("t_pat")),
        tabPanel("2 \u00b7 Drug PK",        plotOutput("p_pk",  height = 540)),
        tabPanel("3 \u00b7 Target & DHT",   plotOutput("p_dht", height = 540), tableOutput("t_dht")),
        tabPanel("4 \u00b7 Hair cycle",     plotOutput("p_cyc", height = 520)),
        tabPanel("5 \u00b7 Miniaturisation",plotOutput("p_min", height = 540)),
        tabPanel("6 \u00b7 Clinical endpoints", plotOutput("p_end", height = 520), tableOutput("t_end")),
        tabPanel("7 \u00b7 Shedding",       plotOutput("p_shed", height = 460), htmlOutput("x_shed")),
        tabPanel("8 \u00b7 Scenario comparison", tableOutput("t_scen")),
        tabPanel("9 \u00b7 Systemic effects / biomarkers", plotOutput("p_sys", height = 540), tableOutput("t_sys")),
        tabPanel("10 \u00b7 Dose\u2013response", plotOutput("p_dr", height = 480), tableOutput("t_dr")),
        tabPanel("11 \u00b7 Validation",    htmlOutput("x_val"), tableOutput("t_val"))
      )
    )
  )
)

## -------------------------------------------------------------- server
server <- function(input, output, session) {

  patient <- eventReactive(input$go, {
    m <- mod %>% param(SETI = as.numeric(input$seti))
    m <- if (input$sex == "F") aga_female(m, input$arind) else param(m, GS = input$gs)
    b <- burn_in(m, target = input$target, maxy = 70)
    list(mod = m, y0 = b)
  }, ignoreNULL = FALSE)

  run_lab <- function(P, lab, end, days) {
    e <- make_ev(lab, days, input$adh)
    mx <- grepl("minoxidil", lab)
    if (mx && input$sultsel == "pop") {
      as_tibble(mx_pop(P$y0, e, end, P$mod))
    } else {
      s <- switch(input$sultsel, R = SULT_R, N = SULT_NR, pop = SULT_R)
      as_tibble(as.data.frame(run_arm(P$mod, P$y0, e, end = end, SULT = s)))
    }
  }

  sims <- eventReactive(input$go, {
    P <- patient(); end <- input$years*365
    days <- if (input$stopm > 0) min(round(input$stopm*30.44), end) else end
    labs <- unique(c("none", input$d1, input$d2))
    bind_rows(lapply(labs, function(l)
      run_lab(P, l, end, days) %>% mutate(arm = if (l == "none") "placebo" else l))) %>%
      mutate(arm = factor(arm, levels = unique(arm)), year = time/365)
  }, ignoreNULL = FALSE)

  delta <- reactive({
    b <- sims() %>% group_by(arm) %>% slice(1) %>% ungroup() %>% select(arm, TAHC0 = TAHC, HMI0 = HMI)
    sims() %>% left_join(b, by = "arm") %>% mutate(dTAHC = TAHC - TAHC0, dHMI = HMI - HMI0)
  })
  pick <- function(d, t) d %>% group_by(arm) %>% slice(which.min(abs(time - t))) %>% ungroup()

  ## --- 1 patient -----------------------------------------------------
  output$p_pat <- renderPlot({
    b <- patient()$y0
    b$out %>% mutate(age = 18 + time/365) %>% filter(age <= b$age + 10) %>%
      transmute(age, `target-area count (non-vellus)` = TAHC, `hair mass index` = HMI,
                `vellus follicles` = VELL, `follicles lost` = LOST) %>%
      pivot_longer(-age) %>%
      ggplot(aes(age, value)) + geom_line(linewidth = 1, colour = "#1f77b4") +
      geom_vline(xintercept = b$age, linetype = 2, colour = "#d62728") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "age (years)", y = NULL, title = "Untreated natural history from an intact 18-year-old scalp",
           subtitle = if (b$reached) sprintf("Reaches %d hairs / 5.07 cm2 at age %.1f y", input$target, b$age)
                      else sprintf("Does not reach %d hairs within 70 years: the trial would start from the last state", input$target))
  })
  output$t_pat <- renderTable({
    b <- patient()$y0; s <- setNames(as.list(b$state), AGA_CMT)
    data.frame(quantity = c("presenting age (y)", "target-area hair count", "terminal", "intermediate",
                            "small intermediate", "vellus, recent (recoverable)", "vellus, established",
                            "follicles lost", "terminal:vellus ratio"),
      value = c(sprintf("%.1f", b$age), sprintf("%.0f", b$tahc),
                sprintf("%.0f", s$A1+s$C1+s$T1), sprintf("%.0f", s$A2+s$C2+s$T2),
                sprintf("%.0f", s$A3+s$C3+s$T3), sprintf("%.0f", s$A4A+s$C4A+s$T4A),
                sprintf("%.0f", s$A4B+s$C4B+s$T4B), sprintf("%.0f", s$LOST),
                sprintf("%.1f", b$tahc/(s$A4A+s$C4A+s$T4A+s$A4B+s$C4B+s$T4B))))
  })

  ## --- 2 PK ----------------------------------------------------------
  output$p_pk <- renderPlot({
    P <- patient(); labs <- setdiff(unique(c(input$d1, input$d2)), "none")
    validate(need(length(labs) > 0, "Choose a drug arm."))
    d <- bind_rows(lapply(labs, function(l) {
      e <- make_ev(l, 30, input$adh)
      s <- switch(input$sultsel, N = SULT_NR, SULT_R)
      as_tibble(as.data.frame(run_arm(P$mod, P$y0, e, end = 21, delta = 0.02, SULT = s))) %>% mutate(arm = l)
    }))
    d %>% transmute(time, arm, `finasteride plasma (ng/mL)` = FINC, `finasteride scalp (ng/mL)` = FINT,
                    `dutasteride plasma (ng/mL)` = DUTC, `minoxidil plasma (ng/mL)` = MXDC,
                    `follicular minoxidil sulfate` = MXSF, `canrenone (ng/mL)` = SPIC) %>%
      pivot_longer(-c(time, arm)) %>% group_by(name) %>% filter(max(value) > 1e-6) %>% ungroup() %>%
      ggplot(aes(time, value, colour = arm)) + geom_line(linewidth = 0.7) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "days", y = NULL, title = "Drug pharmacokinetics, first 3 weeks")
  })

  ## --- 3 target and DHT ----------------------------------------------
  output$p_dht <- renderPlot({
    sims() %>% filter(time <= 120) %>%
      transmute(time, arm, `free scalp 5AR-II` = E2S, `free scalp 5AR-I` = E1S,
                `scalp DHT` = DHTC, `serum DHT` = DHTS, `AR signal` = ARN, `DKK-1` = DKK1) %>%
      pivot_longer(-c(time, arm)) %>%
      ggplot(aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "days", y = "fraction of baseline",
           title = "Free enzyme follows the average drug level; DHT and AR signal follow the enzyme")
  })
  output$t_dht <- renderTable({
    d <- sims() %>% filter(time >= 35, time < 70) %>% group_by(arm) %>%
      summarise(`scalp DHT %` = sprintf("%+.1f", 100*(mean(DHTC) - 1)),
                `serum DHT %` = sprintf("%+.1f", 100*(mean(DHTS) - 1)),
                `free scalp 5AR-II` = sprintf("%.3f", mean(E2S)),
                `free scalp 5AR-I` = sprintf("%.3f", mean(E1S)),
                `testosterone %` = sprintf("%+.1f", 100*(mean(TST) - 1)), .groups = "drop")
    d
  }, caption = "Mean of days 35-70")

  ## --- 4 hair cycle ---------------------------------------------------
  output$p_cyc <- renderPlot({
    sims() %>%
      transmute(time, arm, `anagen follicles` = A1+A2+A3+A4A+A4B,
                `catagen follicles` = C1+C2+C3+C4A+C4B,
                `telogen follicles` = T1+T2+T3+T4A+T4B, `telogen %` = TELPC) %>%
      pivot_longer(-c(time, arm)) %>%
      ggplot(aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "days", y = "per 5.07 cm2", title = "Cycle-phase populations")
  })

  ## --- 5 miniaturisation ----------------------------------------------
  output$p_min <- renderPlot({
    sims() %>%
      transmute(time, arm, terminal = N1, intermediate = N2, `small intermediate` = N3,
                `vellus (recent)` = N4A, `vellus (established)` = N4B, lost = LOST) %>%
      pivot_longer(-c(time, arm)) %>%
      mutate(name = factor(name, c("terminal","intermediate","small intermediate",
                                   "vellus (recent)","vellus (established)","lost"))) %>%
      ggplot(aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "days", y = "follicles per 5.07 cm2", title = "Miniaturisation, class by class")
  })

  ## --- 6 clinical endpoints -------------------------------------------
  output$p_end <- renderPlot({
    delta() %>% transmute(year, arm, `change in target-area count` = dTAHC, `change in hair mass index` = dHMI,
                          `mean shaft diameter (um)` = MDIA, `vellus follicles` = VELL) %>%
      pivot_longer(-c(year, arm)) %>%
      ggplot(aes(year, value, colour = arm)) + geom_hline(yintercept = 0, colour = "grey60") +
      geom_line(linewidth = 1) + facet_wrap(~name, scales = "free_y") +
      labs(x = "years", y = NULL, title = "Clinical endpoints")
  })
  output$t_end <- renderTable({
    a <- pick(delta(), 168); b <- pick(delta(), 365); cc <- pick(delta(), min(730, input$years*365))
    pb <- b$TAHC[b$arm == "placebo"]
    data.frame(arm = as.character(b$arm),
      `change 24 wk` = sprintf("%+.1f", a$dTAHC), `change 1 y` = sprintf("%+.1f", b$dTAHC),
      `change 2 y (or end)` = sprintf("%+.1f", cc$dTAHC),
      `vs placebo 1 y` = sprintf("%+.1f", b$TAHC - pb),
      `hair mass change 1 y (%)` = sprintf("%+.1f", 100*b$dHMI/b$HMI0), check.names = FALSE)
  })

  ## --- 7 shedding ------------------------------------------------------
  output$p_shed <- renderPlot({
    sims() %>% filter(time <= 400) %>%
      ggplot(aes(time, SHEDSC, colour = arm)) + geom_line(linewidth = 1) +
      labs(x = "days", y = "whole-scalp-equivalent shed (hairs/day)",
           title = "Daily shedding",
           subtitle = "Minoxidil shortens telogen, so club hairs are released early: a transient shed")
  })
  output$x_shed <- renderUI(HTML(paste0(
    "<p>Daily shed = N \u00d7 f<sub>telogen</sub> / T<sub>telogen</sub>. On an intact scalp: ",
    "100&nbsp;000 \u00d7 0.090 / 100&nbsp;d \u2248 90 hairs/day. In AGA the telogen fraction rises ",
    "because anagen is shorter in the smaller follicle classes.</p>")))

  ## --- 8 scenario comparison --------------------------------------------
  output$t_scen <- renderTable({
    P <- patient(); end <- input$years*365
    labs <- c("finasteride 1 mg","finasteride 0.2 mg","finasteride 5 mg","dutasteride 0.5 mg",
              "topical finasteride 0.25% spray","topical minoxidil 5% BID","topical minoxidil 2% BID",
              "oral minoxidil 5 mg","finasteride 1 mg + minoxidil 5%")
    p0 <- run_lab(P, "none", end, end)
    do.call(rbind, lapply(labs, function(l) {
      r <- run_lab(P, l, end, end)
      data.frame(arm = l,
        `vs placebo 24 wk` = sprintf("%+.1f", at(r,168) - at(p0,168)),
        `vs placebo 1 y`   = sprintf("%+.1f", at(r,365) - at(p0,365)),
        `vs placebo, end`  = sprintf("%+.1f", at(r,end) - at(p0,end)),
        `hair mass vs placebo, end (%)` = sprintf("%+.1f", at(r,end,"HMI") - at(p0,end,"HMI")),
        check.names = FALSE)
    }))
  }, caption = "Target-area hairs (5.07 cm2) vs placebo for the current patient and SULT1A1 setting")

  ## --- 9 systemic / biomarkers -----------------------------------------
  output$p_sys <- renderPlot({
    sims() %>% transmute(time, arm, PSA, testosterone = TST, estradiol = EST, sebum = SEB,
                         `MAP (mmHg)` = MAP, hypertrichosis = HTR) %>%
      pivot_longer(-c(time, arm)) %>%
      ggplot(aes(time, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "days", y = "normalised (MAP in mmHg)", title = "Systemic biomarkers and off-target effects")
  })
  output$t_sys <- renderTable({
    d <- pick(sims(), 336)
    data.frame(arm = as.character(d$arm),
      `PSA (x baseline)` = sprintf("%.2f", d$PSA), `PSA x 2` = sprintf("%.2f", d$PSAADJ),
      testosterone = sprintf("%.2f", d$TST), estradiol = sprintf("%.2f", d$EST),
      sebum = sprintf("%.2f", d$SEB), `MAP (mmHg)` = sprintf("%.1f", d$MAP),
      hypertrichosis = sprintf("%.1f", d$HTR), `sexual AE model (%)` = sprintf("%.1f", d$SEXPCT),
      check.names = FALSE)
  }, caption = "Week 48")

  ## --- 10 dose-response --------------------------------------------------
  dr <- eventReactive(input$go, {
    P <- patient(); doses <- c(0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5)
    do.call(rbind, lapply(doses, function(d) {
      r <- as.data.frame(run_arm(P$mod, P$y0, ev_fin(d, 60), end = 45, delta = 1))
      data.frame(dose = d, scalp = 100*(at(r,42,"DHTC") - 1), serum = 100*(at(r,42,"DHTS") - 1))
    }))
  }, ignoreNULL = FALSE)
  drake <- data.frame(dose = c(0.01, 0.05, 0.2, 1, 5),
                      scalp_raw = c(-14.9, -61.6, -56.5, -64.1, -69.4),
                      serum = c(NA, -49.5, -68.6, -71.4, -72.2)) %>%
    mutate(scalp = 100*((1 + scalp_raw/100)/0.87 - 1))
  output$p_dr <- renderPlot({
    ggplot(dr(), aes(dose)) +
      geom_line(aes(y = scalp, colour = "scalp DHT"), linewidth = 1) +
      geom_line(aes(y = serum, colour = "serum DHT"), linewidth = 1) +
      geom_point(data = drake, aes(y = scalp, colour = "scalp DHT"), size = 3, shape = 21, fill = "white") +
      geom_point(data = drake %>% filter(!is.na(serum)), aes(y = serum, colour = "serum DHT"), size = 3) +
      scale_x_log10(breaks = c(0.01, 0.05, 0.2, 1, 5)) +
      labs(x = "finasteride dose (mg/day, log scale)", y = "change at day 42 (%)", colour = NULL,
           title = "Finasteride dose-response: lines = model, points = Drake 1999",
           subtitle = "Scalp points corrected for the 13% fall in the placebo arm")
  })
  output$t_dr <- renderTable({
    m <- dr() %>% filter(dose %in% drake$dose)
    data.frame(`dose (mg)` = drake$dose,
      `scalp DHT obs (placebo-corrected)` = sprintf("%.1f", drake$scalp),
      `scalp DHT model` = sprintf("%.1f", m$scalp),
      `serum DHT obs` = ifelse(is.na(drake$serum), "n/a", sprintf("%.1f", drake$serum)),
      `serum DHT model` = sprintf("%.1f", m$serum), check.names = FALSE)
  })

  ## --- 11 validation -----------------------------------------------------
  output$x_val <- renderUI(HTML(paste0(
    "<p>Checks from <code>aga_validate()</code> (written by <code>main_aga()</code> to ",
    "<code>aga_calibration.csv</code>). <b>fitted</b> = used to set a parameter; ",
    "<b>held-out</b> = not used in fitting. See <code>aga_validation_report.md</code>.</p>")))
  output$t_val <- renderTable({
    validate(need(file.exists(cal_file), "aga_calibration.csv not found: run main_aga() first."))
    x <- read.csv(cal_file)
    x %>% transmute(pass = ifelse(pass, "PASS", "miss"), kind, check,
                    observed = signif(observed, 3), model = signif(model, 3),
                    range = sprintf("%.3g to %.3g", lower, upper),
                    PMID = source)
  })
}

shinyApp(ui, server)
