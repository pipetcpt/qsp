## =============================================================================
## C3 glomerulopathy QSP v2 — Shiny dashboard · C3 사구체병증 QSP 대시보드
## Sources c3g_mrgsolve_model.R (single source of truth) and c3g_trials.R.
## Run from the repository root or from c3-glomerulopathy/:
##   shiny::runApp("c3-glomerulopathy/c3g_shiny_app.R")
## Needs only shiny, ggplot2, mrgsolve and dplyr.
## =============================================================================
library(shiny)
library(ggplot2)
app_dir <- if (file.exists("c3g_mrgsolve_model.R")) "." else "c3-glomerulopathy"
local({ owd <- setwd(app_dir); on.exit(setwd(owd)); source("c3g_trials.R", local = FALSE) })
calib_file <- file.path(app_dir, "c3g_calibration.csv")

regimens <- c("Supportive care (RAASi)", "MMF 1 g bid + prednisone taper", "Iptacopan 200 mg bid",
              "Pegcetacoplan 1080 mg twice weekly", "Eculizumab (aHUS regimen)", "Ravulizumab q8w",
              "Danicopan 150 mg tid", "Avacopan 30 mg bid", "Iptacopan, stopped at 2 years",
              "MMF + steroid, then iptacopan add-on at 1 year")

build_ev <- function(reg, days, wt, bg) {
  e <- switch(reg,
    "Supportive care (RAASi)" = NULL,
    "MMF 1 g bid + prednisone taper" = mmf_cs_ev(days, wt = wt),
    "Iptacopan 200 mg bid" = ipt_ev(days),
    "Pegcetacoplan 1080 mg twice weekly" = peg_ev(days),
    "Eculizumab (aHUS regimen)" = ecu_ev(days),
    "Ravulizumab q8w" = rav_ev(days, wt = wt),
    "Danicopan 150 mg tid" = dan_ev(days),
    "Avacopan 30 mg bid" = ava_ev(days),
    "Iptacopan, stopped at 2 years" = ipt_ev(min(730, days)),
    "MMF + steroid, then iptacopan add-on at 1 year" =
      if (days > 365) c(mmf_cs_ev(days, wt = wt), ipt_ev(days - 365, start = 365)) else mmf_cs_ev(days, wt = wt))
  if (bg && !grepl("MMF", reg)) { b <- mmf_cs_ev(days, wt = wt); e <- if (is.null(e)) b else c(e, b) }
  e
}

ui <- fluidPage(
  titlePanel("C3 glomerulopathy QSP model v2 · C3 사구체병증"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient · 환자"),
      sliderInput("NEF0", "C3NeF / acquired drive (x tick-over)", 0, 25, 6, 0.5),
      sliderInput("GGEN", "Genetic AP gain (CFH/CFI/C3/CFB)", 0, 15, 0, 0.5),
      sliderInput("KWY", "Acquired-drive half-life (years; 50 = persistent)", 0.5, 50, 50, 0.5),
      sliderInput("WTRM", "Terminal (C5a/MAC) injury weight", 0, 2, 0.3, 0.05),
      sliderInput("FCP", "Immune-complex share of C3 cleavage (IC-MPGN ~0.5)", 0, 0.8, 0.1, 0.05),
      sliderInput("BS", "Podocyte susceptibility (proteinuria multiplier)", 0.3, 3, 1, 0.1),
      sliderInput("EGFR0", "eGFR at start (mL/min/1.73 m2)", 15, 120, 80, 1),
      numericInput("WTKG", "Weight (kg)", 70, 30, 150),
      h4("Treatment · 치료"),
      selectInput("reg", "Regimen", regimens, "Iptacopan 200 mg bid"),
      checkboxInput("bg", "Background MMF + prednisone", FALSE),
      checkboxInput("raas", "RAAS inhibitor", TRUE),
      sliderInput("years", "Horizon (years)", 1, 15, 5, 1)),
    mainPanel(width = 9, tabsetPanel(id = "tabs",
      tabPanel("Patient profile", tableOutput("profile"), plotOutput("p_drive", height = 300)),
      tabPanel("Pharmacokinetics", plotOutput("p_pk", height = 520), tableOutput("t_pk")),
      tabPanel("Complement PD", plotOutput("p_comp", height = 520)),
      tabPanel("Clinical endpoints", plotOutput("p_clin", height = 520), tableOutput("t_clin")),
      tabPanel("Scenario comparison", checkboxGroupInput("cmp", NULL, regimens, regimens[c(1, 2, 3, 4, 5)], inline = TRUE),
               plotOutput("p_cmp", height = 480), tableOutput("t_cmp")),
      tabPanel("Biomarkers", plotOutput("p_bio", height = 460), textOutput("bio_note")),
      tabPanel("Virtual trials", p("Runs a small virtual trial (about 60 patients per arm) on the fitted parameters."),
               selectInput("trial", "Trial", c("APPEAR-C3G (iptacopan vs placebo)", "VALIANT (pegcetacoplan vs placebo)",
                                               "ACCOLADE (avacopan vs placebo)", "Danicopan vs iptacopan (phase 2 logic)")),
               actionButton("run_trial", "Run"), tableOutput("t_trial")),
      tabPanel("Calibration", p("Validation checks from c3g_validation.R (seeds the fit never saw)."),
               tableOutput("t_calib"))
    )))
)

server <- function(input, output, session) {
  pars <- reactive({
    gmax <- 115
    neph <- min(0.98, (input$EGFR0/(gmax*0.85))^(1/0.75))
    list(NEF0 = input$NEF0, GGEN = input$GGEN, KW = if (input$KWY >= 50) 0 else log(2)/(input$KWY*365),
         WTRM = input$WTRM, FCP = input$FCP, BS = input$BS, GFRMAX = gmax, NEPH00 = neph,
         FIB00 = min(0.7, max(0.02, 0.6*(1 - neph))), RAAS = as.numeric(input$raas),
         RAAS0 = as.numeric(input$raas), WTKG = input$WTKG)
  })
  days <- reactive(365*input$years)
  sim1 <- function(reg, bg = input$bg, delta = 7) {
    m <- param(mod, pars())
    e <- build_ev(reg, days(), input$WTKG, bg)
    run_c3g(e, end = days(), delta = delta, m = m)
  }
  out <- reactive(sim1(input$reg))

  output$profile <- renderTable({
    o <- out(); b <- o[1, ]
    G <- 1 + input$NEF0 + input$GGEN
    data.frame(Quantity = c("AP gain (x healthy)", "Serum C3 (mg/dL)", "sC5b-9 (ng/mL)", "Glomerular C3 deposit (1 = typical)",
                            "UPCR (g/g)", "eGFR (mL/min/1.73 m2)", "Phenotype hint"),
               Value = c(sprintf("%.1f", G), sprintf("%.0f", b$C3), sprintf("%.0f", b$SC5), sprintf("%.2f", b$GDEP),
                         sprintf("%.2f", b$UPCR), sprintf("%.0f", b$EGFR),
                         if (input$FCP >= 0.35) "IC-MPGN-like" else if (input$NEF0 > 8) "C3NeF-high (DDD-like)" else "C3GN"))
  })
  output$p_drive <- renderPlot({
    g <- seq(1, 25, 0.25); fap <- param(mod)$FAP0
    c3 <- 120/((1 - fap) + fap*g)
    ggplot(data.frame(G = g, C3 = c3), aes(G, C3)) + geom_line(linewidth = 1) +
      geom_vline(xintercept = 1 + input$NEF0 + input$GGEN, linetype = 2, colour = "firebrick") +
      labs(x = "AP gain (x healthy tick-over)", y = "Steady-state serum C3 (mg/dL)",
           title = "Fluid-phase AP gain sets serum C3 consumption") + theme_minimal(13)
  })
  output$p_pk <- renderPlot({
    o <- sim1(input$reg, delta = 0.05)
    o <- o[o$time <= min(days(), 120), ]
    long <- rbind(data.frame(time = o$time, value = o$IPT, drug = "Iptacopan (mg/L)"),
                  data.frame(time = o$time, value = o$PEG, drug = "Pegcetacoplan (mg/L)"),
                  data.frame(time = o$time, value = o$ECU + o$RAV, drug = "Anti-C5 mAb (mg/L)"),
                  data.frame(time = o$time, value = o$DAN, drug = "Danicopan (ng/mL)"),
                  data.frame(time = o$time, value = o$AVA, drug = "Avacopan (ng/mL)"),
                  data.frame(time = o$time, value = o$MPA, drug = "MPA (mg/L)"))
    long <- long[ave(long$value, long$drug, FUN = max) > 0, ]
    if (!nrow(long)) return(ggplot() + annotate("text", 0, 0, label = "No drug in this regimen") + theme_void())
    ggplot(long, aes(time, value)) + geom_line(colour = "steelblue4") + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Day", y = NULL, title = "Plasma concentrations (first 120 days)") + theme_minimal(13)
  })
  output$t_pk <- renderTable({
    o <- sim1(input$reg, delta = 0.05); o <- o[o$time > 60 & o$time <= 120, ]
    data.frame(Metric = c("Mean AP (proximal) inhibition", "Minimum AP inhibition", "Mean C5 blockade"),
               Value = sprintf("%.1f %%", 100*c(mean(o$APINH), min(o$APINH), mean(o$C5BLK))))
  })
  output$p_comp <- renderPlot({
    o <- out()
    long <- rbind(data.frame(time = o$time/365, v = o$C3, k = "Serum C3 (mg/dL)"),
                  data.frame(time = o$time/365, v = o$SC5, k = "sC5b-9 (ng/mL)"),
                  data.frame(time = o$time/365, v = o$APACT, k = "AP C3b generation (x healthy)"),
                  data.frame(time = o$time/365, v = o$GDEP, k = "Glomerular C3 deposit"))
    ggplot(long, aes(time, v)) + geom_line(linewidth = 1, colour = "darkorange3") + facet_wrap(~k, scales = "free_y") +
      labs(x = "Years", y = NULL, title = input$reg) + theme_minimal(13)
  })
  output$p_clin <- renderPlot({
    o <- out()
    long <- rbind(data.frame(time = o$time/365, v = o$UPCR, k = "UPCR (g/g)"),
                  data.frame(time = o$time/365, v = o$EGFR, k = "eGFR (mL/min/1.73 m2)"),
                  data.frame(time = o$time/365, v = o$GINF, k = "Glomerular inflammation (activity)"),
                  data.frame(time = o$time/365, v = o$FIB, k = "Interstitial fibrosis (chronicity)"))
    ggplot(long, aes(time, v)) + geom_line(linewidth = 1, colour = "darkred") + facet_wrap(~k, scales = "free_y") +
      geom_hline(data = data.frame(k = "eGFR (mL/min/1.73 m2)", y = 15), aes(yintercept = y), linetype = 2) +
      labs(x = "Years", y = NULL) + theme_minimal(13)
  })
  endpoints <- function(o) {
    t6 <- which.min(abs(o$time - 182)); t12 <- which.min(abs(o$time - 365))
    tE <- o$time[o$EGFR < 15]
    c(`UPCR change 6 mo` = sprintf("%+.0f %%", 100*(o$UPCR[t6]/o$UPCR[1] - 1)),
      `UPCR change 12 mo` = sprintf("%+.0f %%", 100*(o$UPCR[t12]/o$UPCR[1] - 1)),
      `eGFR change 12 mo` = sprintf("%+.1f", o$EGFR[t12] - o$EGFR[1]),
      `eGFR at end` = sprintf("%.0f", tail(o$EGFR, 1)),
      `ESKD (eGFR < 15)` = if (length(tE)) sprintf("year %.1f", tE[1]/365) else "not reached")
  }
  output$t_clin <- renderTable(data.frame(Endpoint = names(endpoints(out())), Value = endpoints(out())))
  cmp <- reactive({
    shiny::req(length(input$cmp) > 0)
    do.call(rbind, lapply(input$cmp, function(r) { o <- sim1(r, bg = FALSE, delta = 14); o$regimen <- r; o }))
  })
  output$p_cmp <- renderPlot({
    o <- cmp()
    long <- rbind(data.frame(time = o$time/365, v = o$UPCR, k = "UPCR (g/g)", regimen = o$regimen),
                  data.frame(time = o$time/365, v = o$EGFR, k = "eGFR", regimen = o$regimen),
                  data.frame(time = o$time/365, v = o$C3, k = "Serum C3 (mg/dL)", regimen = o$regimen),
                  data.frame(time = o$time/365, v = o$GDEP, k = "Glomerular C3 deposit", regimen = o$regimen))
    ggplot(long, aes(time, v, colour = regimen)) + geom_line(linewidth = 0.9) + facet_wrap(~k, scales = "free_y") +
      labs(x = "Years", y = NULL, colour = NULL) + theme_minimal(12) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$t_cmp <- renderTable({
    o <- cmp()
    do.call(rbind, lapply(split(o, o$regimen), function(d) data.frame(Regimen = d$regimen[1], t(endpoints(d)),
                                                                     check.names = FALSE)))
  })
  output$p_bio <- renderPlot({
    o <- out()
    long <- rbind(data.frame(time = o$time/365, v = o$C3/120, k = "C3 / normal"),
                  data.frame(time = o$time/365, v = o$SC5/244, k = "sC5b-9 / ULN"),
                  data.frame(time = o$time/365, v = o$NEF/max(1e-9, o$NEF[1]), k = "C3NeF drive / baseline"),
                  data.frame(time = o$time/365, v = o$UPCR/o$UPCR[1], k = "UPCR / baseline"))
    ggplot(long, aes(time, v, colour = k)) + geom_line(linewidth = 1) + geom_hline(yintercept = 1, linetype = 3) +
      labs(x = "Years", y = "Ratio", colour = NULL) + theme_minimal(13) + theme(legend.position = "bottom")
  })
  output$bio_note <- renderText({
    "Serum C3 rises with proximal inhibitors (iptacopan, pegcetacoplan, danicopan) but not with anti-C5 or avacopan; sC5b-9 falls with every complement inhibitor. Pegcetacoplan raises measured C3 most because C3 bound to the drug is not catabolised."
  })
  trial_res <- eventReactive(input$run_trial, {
    withProgress(message = "Simulating", {
      switch(input$trial,
        "APPEAR-C3G (iptacopan vs placebo)" = { r <- trial_appear(250, seed = 7, nmax = 60)
          data.frame(Endpoint = c("UPCR change 6 mo: iptacopan", "UPCR change 6 mo: placebo", "C3 ratio 12 mo"),
                     Observed = c("-30.2 %", "+7.6 %", "3.53"),
                     Model = c(sprintf("%+.1f %%", 100*r$ipt6), sprintf("%+.1f %%", 100*r$pla6), sprintf("%.2f", r$c3ratio12))) },
        "VALIANT (pegcetacoplan vs placebo)" = { r <- trial_valiant(250, seed = 7, nmax = 60)
          data.frame(Endpoint = c("UPCR change 26 wk: peg", "UPCR change 26 wk: placebo", ">= 50 % reduction: peg / placebo"),
                     Observed = c("-67.2 %", "+2.9 %", "60 / 5 %"),
                     Model = c(sprintf("%+.1f %%", 100*r$peg), sprintf("%+.1f %%", 100*r$pla),
                               sprintf("%.0f / %.0f %%", 100*r$r50peg, 100*r$r50pla))) },
        "ACCOLADE (avacopan vs placebo)" = { r <- trial_accolade(200, seed = 7)
          data.frame(Endpoint = c("UPCR change 26 wk: avacopan", "UPCR change 26 wk: placebo"),
                     Observed = c("no difference", "no difference"),
                     Model = c(sprintf("%+.1f %%", 100*r$ava), sprintf("%+.1f %%", 100*r$pla))) },
        "Danicopan vs iptacopan (phase 2 logic)" = { r <- trial_danicopan(200, seed = 7)
          data.frame(Endpoint = c("UPCR change 6 mo: danicopan 200 mg tid", "UPCR change 6 mo: iptacopan", "Danicopan trough AP inhibition"),
                     Observed = c("limited response", "-30 to -45 %", "incomplete"),
                     Model = c(sprintf("%+.1f %%", 100*r$dan), sprintf("%+.1f %%", 100*r$ipt), sprintf("%.0f %%", 100*r$inh_trough))) })
    })
  })
  output$t_trial <- renderTable(trial_res())
  output$t_calib <- renderTable({
    if (!file.exists(calib_file)) return(data.frame(note = "Run c3g_validation.R to create c3g_calibration.csv"))
    d <- read.csv(calib_file, stringsAsFactors = FALSE); d$pass <- ifelse(d$pass, "PASS", "miss"); d
  })
}

shinyApp(ui, server)
