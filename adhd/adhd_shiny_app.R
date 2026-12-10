## =============================================================================
## ADHD — QSP dashboard (v2)
## -----------------------------------------------------------------------------
## Sources adhd_mrgsolve_model.R (v2, 25 ODE states, hours), so the app and the
## validation script run exactly the same model.
##
## Tabs
##   1 Patient profile      archetype / phenotype, genotypes, end-of-run summary
##   2 PK                   plasma concentrations over the run and on the last day
##   3 PD key indicators    DAT/NET occupancy, alpha2A activation, striatal / PFC DA and NE
##   4 Clinical endpoints   rated ADHD-RS, CGI-S, % improvement, responder status
##   5 Day profile          within-day drug effect, acute tolerance, waking hours
##   6 Scenario comparison  the prebuilt scenarios side by side
##   7 Biomarkers & safety  HR, SBP, PFC function index, consolidation state
##   8 Virtual trial        drug vs placebo in a small virtual population
##   9 Validation           adhd_calibration.csv written by adhd_validate()
##
## Run:  shiny::runApp("adhd/adhd_shiny_app.R")
## Educational / research use only — not for clinical decision-making.
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)

.adhd_dir <- if (file.exists("adhd_mrgsolve_model.R")) "." else "adhd"
source(file.path(.adhd_dir, "adhd_mrgsolve_model.R"), local = FALSE)
mod <- adhd_load()
CAL_FILE <- file.path(.adhd_dir, "adhd_calibration.csv")

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = NA))
PAL <- c("#2c6fbb", "#c0392b", "#27884a", "#8e44ad", "#d98a00", "#16a085", "#7f8c8d", "#c2185b")

long <- function(d, vars, labels = vars, x = d$time / 168) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(x = x, value = d[[vars[i]]], var = labels[i])))
}
lineplot <- function(d, vars, labels, ylab, hl = NULL, title = NULL, xlab = "Week", x = d$time / 168) {
  dd <- long(d, vars, labels, x); dd$var <- factor(dd$var, levels = labels)
  p <- ggplot(dd, aes(x, value, colour = var)) + geom_line(linewidth = 0.7) +
    scale_colour_manual(values = PAL, name = NULL) + labs(x = xlab, y = ylab, title = title) + THEME
  for (h in hl) p <- p + geom_hline(yintercept = h, linetype = 2, colour = "grey45", linewidth = 0.4)
  p
}

DRUGS <- c("None", "Methylphenidate IR (TID)", "OROS methylphenidate", "Lisdexamfetamine",
           "Atomoxetine", "Guanfacine ER", "Viloxazine ER")
DOSE_RANGE <- list(
  "Methylphenidate IR (TID)" = c(2.5, 20, 10, 2.5), "OROS methylphenidate" = c(18, 72, 36, 9),
  "Lisdexamfetamine" = c(10, 70, 50, 10), "Atomoxetine" = c(0.3, 1.8, 1.2, 0.1),
  "Guanfacine ER" = c(1, 7, 4, 1), "Viloxazine ER" = c(100, 600, 400, 100))
DOSE_UNIT <- c("Methylphenidate IR (TID)" = "mg per dose", "OROS methylphenidate" = "mg/day",
               "Lisdexamfetamine" = "mg/day", "Atomoxetine" = "mg/kg/day", "Guanfacine ER" = "mg/day",
               "Viloxazine ER" = "mg/day")

drug_reg <- function(drug, dose, start = 0, titrate = FALSE) {
  if (drug == "None" || is.null(dose)) return(list())
  mg <- dose
  if (titrate) mg <- switch(drug,
    "OROS methylphenidate" = unique(pmin(dose, c(18, 36, 54, 72))),
    "Lisdexamfetamine" = unique(pmin(dose, c(30, 50, 70))),
    "Atomoxetine" = unique(c(min(0.5, dose), dose)),
    "Guanfacine ER" = seq_len(max(1, round(dose))),
    "Viloxazine ER" = unique(pmin(dose, c(100, 200, 400, 600))),
    dose)
  switch(drug,
    "Methylphenidate IR (TID)" = list(mph_ir = list(mg = mg, start = start)),
    "OROS methylphenidate" = list(oros = list(mg = mg, start = start)),
    "Lisdexamfetamine" = list(ldx = list(mg = mg, start = start)),
    "Atomoxetine" = list(atx = list(mgkg = mg, start = start)),
    "Guanfacine ER" = list(gxr = list(mg = mg, start = start)),
    "Viloxazine ER" = list(vlx = list(mg = mg, start = start)))
}

build_par <- function(input) {
  list(WT = input$wt, BASE = input$base, SENS = input$sens, PBOMAX = input$pbo,
       PBO_ON = as.numeric(input$pbo_on), AS2D6 = as.numeric(input$cyp), COMT = as.numeric(input$comt),
       HR0 = input$hr0, SBP0 = input$sbp0)
}

run_user <- function(input) {
  par <- build_par(input)
  reg <- drug_reg(input$drug, input$dose, 0, input$titrate)
  if (input$drug2 != "None") reg <- c(reg, drug_reg(input$drug2, input$dose2, input$start2, FALSE))
  days <- input$weeks * 7
  out <- adhd_run(mod, par, reg, days, delta = 1)
  last <- adhd_run(mod, par, reg, days, delta = 0.1, tgrid = c(0, seq(24 * (days - 1), 24 * days, 0.1)), end = 24 * days)
  last <- last[last$time >= 24 * (days - 1), ]
  last$h <- last$time - 24 * (days - 1)
  list(out = out, last = last, par = par, reg = reg, days = days)
}

archetype_defaults <- function(key) {
  p <- adhd_patients[[key]]$par
  list(wt = p$WT, base = p$BASE, hr0 = p$HR0, sbp0 = p$SBP0,
       cyp = if (is.null(p$AS2D6)) 1 else p$AS2D6, comt = if (is.null(p$COMT)) 1 else p$COMT)
}

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("ADHD — QSP model v2 (catecholamine transporter PK/PD)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      actionButton("go", "Run simulation", class = "btn-primary", width = "100%"), hr(),
      h4("Patient"),
      selectInput("arch", "Archetype", setNames(names(adhd_patients), sapply(adhd_patients, `[[`, "label"))),
      sliderInput("wt", "Body weight (kg)", 18, 120, 32),
      sliderInput("base", "Untreated ADHD-RS total (0-54)", 20, 54, 40),
      sliderInput("sens", "Drug-response multiplier", 0.2, 2.5, 1, step = 0.05),
      sliderInput("pbo", "Placebo/expectation response (fraction)", -0.2, 0.6, 0.21, step = 0.01),
      checkboxInput("pbo_on", "Expectation context (trial / new prescription)", TRUE),
      selectInput("cyp", "CYP2D6 phenotype", c("Extensive (EM)" = 1, "Intermediate (IM)" = 0.5, "Poor (PM)" = 0)),
      selectInput("comt", "COMT Val158Met", c("Val/Val" = 1, "Val/Met" = 0.75, "Met/Met" = 0.5)),
      sliderInput("hr0", "Resting HR (bpm)", 55, 110, 88),
      sliderInput("sbp0", "SBP (mmHg)", 90, 140, 105),
      h4("Treatment"),
      selectInput("drug", "Drug", DRUGS, selected = "OROS methylphenidate"),
      uiOutput("dose_ui"),
      checkboxInput("titrate", "Weekly forced titration up to the dose", TRUE),
      selectInput("drug2", "Add-on drug", DRUGS, selected = "None"),
      conditionalPanel("input.drug2 != 'None'", uiOutput("dose2_ui"),
                       sliderInput("start2", "Add-on starts on day", 0, 56, 0)),
      sliderInput("weeks", "Simulated weeks", 1, 16, 8)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(),
                 fluidRow(column(6, h4("Patient and genotype"), tableOutput("t_present")),
                          column(6, h4("End-of-run summary"), tableOutput("t_summary"))),
                 plotOutput("p_overview", height = 280)),
        tabPanel("2 PK", br(), plotOutput("p_pk", height = 330), plotOutput("p_pk_day", height = 300)),
        tabPanel("3 PD key indicators", br(), plotOutput("p_occ", height = 300), plotOutput("p_nt", height = 300)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_rs", height = 320), plotOutput("p_cgi", height = 250),
                 tableOutput("t_resp")),
        tabPanel("5 Day profile", br(), plotOutput("p_day", height = 330), plotOutput("p_comp", height = 300)),
        tabPanel("6 Scenario comparison", br(),
                 fluidRow(column(8, checkboxGroupInput("scen", NULL, inline = FALSE,
                                    choiceNames = unname(sapply(adhd_scenarios, `[[`, "label")),
                                    choiceValues = names(adhd_scenarios),
                                    selected = c("placebo", "oros", "ldx", "atx", "gxr", "vlx"))),
                          column(4, selectInput("scen_pt", "Patient", setNames(names(adhd_patients), sapply(adhd_patients, `[[`, "label"))),
                                 actionButton("go_cmp", "Compare (8 weeks each)"))),
                 plotOutput("p_cmp", height = 380), tableOutput("t_cmp")),
        tabPanel("7 Biomarkers & safety", br(), tableOutput("t_bio"), plotOutput("p_cv", height = 300),
                 plotOutput("p_pfc", height = 260)),
        tabPanel("8 Virtual trial", br(),
                 p("Runs the selected drug (with the titration setting) against placebo in a virtual population with the drug-response, placebo,",
                   "CYP2D6, COMT and baseline variability used for validation. Endpoint ADHD-RS includes rating noise (SD 7)."),
                 fluidRow(column(4, selectInput("vt_pop", "Population", c("child", "adult"))),
                          column(4, sliderInput("vt_n", "Patients per arm", 20, 150, 60, step = 10)),
                          column(4, br(), actionButton("go_vt", "Run virtual trial"))),
                 plotOutput("p_vt", height = 320), tableOutput("t_vt")),
        tabPanel("9 Validation", br(), uiOutput("cal_head"), tableOutput("t_cal"))
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {
  observeEvent(input$arch, {
    a <- archetype_defaults(input$arch)
    updateSliderInput(session, "wt", value = a$wt); updateSliderInput(session, "base", value = a$base)
    updateSliderInput(session, "hr0", value = a$hr0); updateSliderInput(session, "sbp0", value = a$sbp0)
    updateSelectInput(session, "cyp", selected = a$cyp); updateSelectInput(session, "comt", selected = a$comt)
  }, ignoreInit = TRUE)
  dose_slider <- function(id, drug) {
    r <- DOSE_RANGE[[drug]]
    if (is.null(r)) return(NULL)
    sliderInput(id, paste0("Dose (", DOSE_UNIT[[drug]], ")"), r[1], r[2], r[3], step = r[4])
  }
  output$dose_ui  <- renderUI(dose_slider("dose", input$drug))
  output$dose2_ui <- renderUI(dose_slider("dose2", input$drug2))

  sim <- eventReactive(input$go, {
    inp <- reactiveValuesToList(input)
    if (is.null(inp$dose) && input$drug != "None") inp$dose <- DOSE_RANGE[[input$drug]][3]
    if (is.null(inp$dose2) && input$drug2 != "None") inp$dose2 <- DOSE_RANGE[[input$drug2]][3]
    run_user(inp)
  }, ignoreNULL = FALSE)

  output$t_present <- renderTable({
    s <- sim(); p <- s$par
    data.frame(Item = c("Body weight", "Untreated ADHD-RS", "CGI-S (derived)", "CYP2D6 activity", "COMT activity",
                        "Untreated PFC DA (x Val/Val)", "Drug-response multiplier", "Placebo response (max)"),
               Value = c(sprintf("%.0f kg", p$WT), sprintf("%.0f", p$BASE), sprintf("%.1f", 1.5 + 0.09 * p$BASE),
                         p$AS2D6, p$COMT, sprintf("%.2f", s$out$PFC_DA[1]), p$SENS,
                         if (p$PBO_ON > 0) sprintf("%.0f %%", 100 * p$PBOMAX) else "off"))
  })
  output$t_summary <- renderTable({
    s <- sim(); o <- s$out; f <- o[nrow(o), ]; l <- s$last
    data.frame(Item = c("ADHD-RS at end", "Change from baseline", "% improvement", "CGI-S", "Peak DAT occupancy (last day)",
                        "Peak NET occupancy (last day)", "Mean HR change", "Mean SBP change"),
               Value = c(sprintf("%.1f", f$ADHDRS), sprintf("%+.1f", f$ADHDRS - o$ADHDRS[1]),
                         sprintf("%.0f %%", 100 * (1 - f$ADHDRS / o$ADHDRS[1])), sprintf("%.1f", f$CGIS),
                         sprintf("%.0f %%", 100 * max(l$DAT_occ)), sprintf("%.0f %%", 100 * max(l$NET_occ)),
                         sprintf("%+.1f bpm", mean(l$HR_bpm) - o$HR_bpm[1]), sprintf("%+.1f mmHg", mean(l$SBP_mmHg) - o$SBP_mmHg[1])))
  })
  output$p_overview <- renderPlot(lineplot(sim()$out, c("ADHDRS", "SYMPT"), c("Rated ADHD-RS", "Momentary symptom level"),
                                           "ADHD-RS (0-54)", title = "Symptoms over the run"))

  output$p_pk <- renderPlot({
    o <- sim()$out
    dd <- rbind(data.frame(x = o$time / 168, v = o$MPH_ngmL, d = "Methylphenidate (ng/mL)"),
                data.frame(x = o$time / 168, v = o$DAMP_ngmL, d = "d-Amphetamine (ng/mL)"),
                data.frame(x = o$time / 168, v = o$ATX_ngmL, d = "Atomoxetine (ng/mL)"),
                data.frame(x = o$time / 168, v = o$GXR_ngmL, d = "Guanfacine (ng/mL)"),
                data.frame(x = o$time / 168, v = o$VLX_ugmL, d = "Viloxazine (ug/mL)"))
    dd <- dd[dd$d %in% unique(dd$d[dd$v > 1e-6]), ]
    if (!nrow(dd)) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    ggplot(dd, aes(x, v)) + geom_line(colour = PAL[1]) + facet_wrap(~d, scales = "free_y") +
      labs(x = "Week", y = "Plasma concentration (sampled daily at 08:00 = trough)", title = "Daily trough concentrations") + THEME
  })
  output$p_pk_day <- renderPlot({
    l <- sim()$last
    dd <- rbind(data.frame(h = l$h, v = l$MPH_ngmL, d = "Methylphenidate (ng/mL)"),
                data.frame(h = l$h, v = l$DAMP_ngmL, d = "d-Amphetamine (ng/mL)"),
                data.frame(h = l$h, v = l$ATX_ngmL, d = "Atomoxetine (ng/mL)"),
                data.frame(h = l$h, v = l$GXR_ngmL, d = "Guanfacine (ng/mL)"),
                data.frame(h = l$h, v = l$VLX_ugmL, d = "Viloxazine (ug/mL)"))
    dd <- dd[dd$d %in% unique(dd$d[dd$v > 1e-6]), ]
    if (!nrow(dd)) return(ggplot() + annotate("text", 0, 0, label = "No drug selected") + theme_void())
    ggplot(dd, aes(h, v)) + geom_line(colour = PAL[2], linewidth = 0.8) + facet_wrap(~d, scales = "free_y") +
      scale_x_continuous(breaks = seq(0, 24, 4), labels = sprintf("%02d:00", (8 + seq(0, 24, 4)) %% 24)) +
      labs(x = "Clock time (last simulated day)", y = "Concentration", title = "Steady-state profile on the last day") + THEME
  })

  output$p_occ <- renderPlot({
    l <- sim()$last
    lineplot(l, c("DAT_occ", "NET_occ", "A2A_occ"), c("DAT occupancy", "NET occupancy", "alpha2A activation by guanfacine"),
             "fraction", xlab = "Hours after 08:00 dose (last day)", x = l$h, title = "Transporter and receptor engagement") + ylim(0, 1)
  })
  output$p_nt <- renderPlot({
    l <- sim()$last
    lineplot(l, c("STR_DA", "PFC_DA", "PFC_NE"), c("Striatal DA", "PFC DA", "PFC NE"), "x untreated reference",
             xlab = "Hours after 08:00 dose (last day)", x = l$h, hl = 1, title = "Synaptic catecholamines")
  })

  output$p_rs <- renderPlot({
    o <- sim()$out; b <- o$ADHDRS[1]
    lineplot(o, c("ADHDRS"), c("Rated ADHD-RS"), "ADHD-RS total (0-54)", hl = c(b, 0.6 * b, 18),
             title = "ADHD-RS (dashed: baseline, 40 % reduction, symptomatic remission <= 18)")
  })
  output$p_cgi <- renderPlot(lineplot(sim()$out, "CGIS", "CGI-S (derived from ADHD-RS)", "CGI-S (1-7)", hl = c(3, 4)))
  output$t_resp <- renderTable({
    o <- sim()$out; b <- o$ADHDRS[1]
    wk <- seq(1, floor(max(o$time) / 168))
    rs <- sapply(wk, function(w) o$ADHDRS[which.min(abs(o$time - 168 * w))])
    data.frame(Week = wk, ADHD_RS = round(rs, 1), Change = sprintf("%+.1f", rs - b),
               Reduction = sprintf("%.0f %%", 100 * (1 - rs / b)),
               Response_30 = ifelse(rs <= 0.7 * b, "yes", "no"), Response_40 = ifelse(rs <= 0.6 * b, "yes", "no"),
               Remission_18 = ifelse(rs <= 18, "yes", "no"))
  })

  output$p_day <- renderPlot({
    l <- sim()$last
    ggplot(l, aes(h)) +
      annotate("rect", xmin = 14, xmax = 24, ymin = -Inf, ymax = Inf, alpha = 0.12, fill = "grey30") +
      geom_line(aes(y = E_drug, colour = "Instantaneous drug effect (fraction)"), linewidth = 0.9) +
      geom_line(aes(y = TOLER, colour = "Acute tolerance state"), linewidth = 0.7) +
      scale_colour_manual(values = PAL[c(2, 4)], name = NULL) +
      scale_x_continuous(breaks = seq(0, 24, 2), labels = sprintf("%02d:00", (8 + seq(0, 24, 2)) %% 24)) +
      labs(x = "Clock time (shaded: asleep)", y = NULL, title = "Within-day effect on the last day") + THEME
  })
  output$p_comp <- renderPlot({
    l <- sim()$last
    lineplot(l, c("G_D1", "G_A2", "G_ST", "ADAPT"), c("PFC D1 gain", "PFC alpha2A gain (net of alpha1)", "Striatal DA gain", "PFC consolidation"),
             "gain", xlab = "Hours after 08:00", x = l$h, hl = 0, title = "Effect components")
  })

  cmp <- eventReactive(input$go_cmp, {
    shiny::req(length(input$scen) > 0)
    do.call(rbind, lapply(input$scen, function(k) adhd_scenario(mod, k, days = 56, patient = input$scen_pt, delta = 6)))
  })
  output$p_cmp <- renderPlot({
    d <- cmp(); d <- d[abs(d$time / 24 - round(d$time / 24)) < 1e-6, ]
    dd <- rbind(data.frame(week = d$time / 168, value = d$ADHDRS, label = d$label, what = "ADHD-RS (08:00)"),
                data.frame(week = d$time / 168, value = d$HR_bpm, label = d$label, what = "Heart rate (bpm, 08:00)"))
    ggplot(dd, aes(week, value, colour = label)) + geom_line(linewidth = 0.8) + facet_wrap(~what, scales = "free_y") +
      scale_colour_manual(values = rep(PAL, 3), name = NULL) + labs(x = "Week", y = NULL) +
      THEME + guides(colour = guide_legend(ncol = 2))
  })
  output$t_cmp <- renderTable({
    d <- cmp()
    do.call(rbind, lapply(split(d, d$scenario), function(o) {
      b <- o$ADHDRS[1]; e <- adhd_at_day(o, 56)
      last <- o[o$time >= 24 * 55, ]
      data.frame(Scenario = o$label[1], Week1 = round(adhd_at_day(o, 7), 1), Week4 = round(adhd_at_day(o, 28), 1),
                 Week8 = round(e, 1), Reduction = sprintf("%.0f %%", 100 * (1 - e / b)),
                 HR_change = sprintf("%+.1f", mean(last$HR_bpm) - o$HR_bpm[1]),
                 SBP_change = sprintf("%+.1f", mean(last$SBP_mmHg) - o$SBP_mmHg[1]))
    }))
  })

  output$t_bio <- renderTable({
    s <- sim(); l <- s$last; o <- s$out
    data.frame(Marker = c("Peak DAT occupancy (PET)", "Peak NET occupancy (PET)", "Peak striatal DA (x ref)",
                          "Peak PFC DA (x ref)", "Peak PFC NE (x ref)", "PFC function index (mean, 0-1)",
                          "Resting HR, day mean", "SBP, day mean"),
               Value = c(sprintf("%.0f %%", 100 * max(l$DAT_occ)), sprintf("%.0f %%", 100 * max(l$NET_occ)),
                         sprintf("%.2f", max(l$STR_DA)), sprintf("%.2f", max(l$PFC_DA)), sprintf("%.2f", max(l$PFC_NE)),
                         sprintf("%.2f", mean(l$PFC_fun)), sprintf("%.0f bpm (%+.1f)", mean(l$HR_bpm), mean(l$HR_bpm) - o$HR_bpm[1]),
                         sprintf("%.0f mmHg (%+.1f)", mean(l$SBP_mmHg), mean(l$SBP_mmHg) - o$SBP_mmHg[1])),
               Reference = c("~50 % at 0.25 mg/kg MPH (Volkow 1998)", "ED50 0.14 mg/kg MPH (Hannestad 2010); >90 % ATX (Ding 2014)",
                             "", "", "", "", "stimulants/ATX +2-5 bpm; GXR -5 bpm", "+1-3 mmHg; GXR -3 mmHg"))
  })
  output$p_cv <- renderPlot({
    o <- sim()$out
    dd <- rbind(data.frame(x = o$time / 168, v = o$HR_bpm - o$HR_bpm[1], m = "Heart rate change (bpm)"),
                data.frame(x = o$time / 168, v = o$SBP_mmHg - o$SBP_mmHg[1], m = "SBP change (mmHg)"))
    ggplot(dd, aes(x, v)) + geom_line(colour = PAL[2]) + facet_wrap(~m, scales = "free_y") +
      geom_hline(yintercept = 0, linetype = 2, colour = "grey45") + labs(x = "Week", y = NULL, title = "Cardiovascular (hourly)") + THEME
  })
  output$p_pfc <- renderPlot(lineplot(sim()$out, c("PFC_fun", "ADAPT"), c("PFC function index", "PFC consolidation state"), "",
                                      title = "Prefrontal function"))

  vt <- eventReactive(input$go_vt, {
    vp <- adhd_vpop(input$vt_n, input$vt_pop, seed = 99)
    reg <- drug_reg(input$drug, if (is.null(input$dose)) DOSE_RANGE[[input$drug]][3] else input$dose, 0, input$titrate)
    days <- input$weeks * 7
    rbind(cbind(adhd_trial(mod, vp, list(), days), arm = "Placebo"),
          cbind(adhd_trial(mod, vp, reg, days), arm = input$drug))
  })
  output$p_vt <- renderPlot({
    d <- vt()
    ggplot(d, aes(arm, chg, fill = arm)) + geom_boxplot(alpha = 0.5, outlier.shape = NA) +
      geom_jitter(width = 0.15, size = 1, alpha = 0.5) + scale_fill_manual(values = PAL[c(1, 2)], guide = "none") +
      labs(x = NULL, y = "Change in ADHD-RS at endpoint", title = "Virtual trial") + THEME
  })
  output$t_vt <- renderTable({
    d <- vt()
    s <- do.call(rbind, lapply(split(d, d$arm), function(x) data.frame(Arm = x$arm[1], N = nrow(x),
      Mean_change = round(mean(x$chg), 1), SD = round(sd(x$chg), 1), Responders_40 = sprintf("%.0f %%", 100 * mean(x$pct >= 40)),
      dHR = round(mean(x$dHR), 1), dSBP = round(mean(x$dSBP), 1))))
    pl <- d$chg[d$arm == "Placebo"]; ac <- d$chg[d$arm != "Placebo"]
    smd <- round((mean(pl) - mean(ac)) / sqrt((var(pl) + var(ac)) / 2), 2)
    s$SMD_vs_placebo <- ifelse(s$Arm == "Placebo", "", format(smd))
    s
  })

  output$cal_head <- renderUI({
    if (!file.exists(CAL_FILE)) return(p("Run Rscript adhd_mrgsolve_model.R to create adhd_calibration.csv."))
    t <- read.csv(CAL_FILE); p(sprintf("%d of %d targets within range (use = calibration / prediction / structural).", sum(t$pass), nrow(t)))
  })
  output$t_cal <- renderTable({ if (file.exists(CAL_FILE)) read.csv(CAL_FILE) })
}

shinyApp(ui, server)
