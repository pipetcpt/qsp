## =============================================================================
## Addison's disease (autoimmune primary adrenal insufficiency) — QSP dashboard
## -----------------------------------------------------------------------------
## Sources add_mrgsolve_model.R (v2, 35 ODE states, hours, t = 0 midnight), so
## the app and the validation script run exactly the same model.
##
## Tabs
##   1 Patient profile      presenting state, diagnostic criteria, inputs
##   2 PK                   total/free cortisol vs healthy, fludrocortisone, DHEA(S)
##   3 PD key indicators    ACTH, GR effect, MR effect, renin, aldosterone
##   4 Electrolytes & BP    Na, K, MAP/SBP, ECF volume, AVP
##   5 Clinical endpoints   crisis risk vs demand, glucose/HbA1c, bone, pigmentation
##   6 Scenario comparison  the prebuilt scenarios side by side
##   7 Biomarkers           end-of-run biomarker panel with reference ranges
##   8 Autoimmunity         cortex mass, effector T cells, B cells, 21-OH antibody
##   9 Validation           add_calibration.csv written by add_validate()
##
## Run:  shiny::runApp("addisons-disease/add_shiny_app.R")
## Educational / research use only — not for clinical decision-making.
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)

.add_dir <- if (file.exists("add_mrgsolve_model.R")) "." else "addisons-disease"
source(file.path(.add_dir, "add_mrgsolve_model.R"), local = FALSE)
mod <- add_load()
CAL_FILE <- file.path(.add_dir, "add_calibration.csv")

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = NA))
PAL <- c("#2c6fbb", "#c0392b", "#27884a", "#8e44ad", "#d98a00", "#16a085", "#7f8c8d", "#c2185b")

# healthy reference day (for overlays)
HREF <- local({
  o <- add_run(mod, HEALTHY, list(), days = 8, delta = 0.25)
  d <- add_day(o, 7); d$clock <- d$CLOCK; d
})

long <- function(d, vars, labels = vars, x = "day") {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(x = d[[x]], value = d[[vars[i]]], var = labels[i])))
}
lineplot <- function(d, vars, labels, ylab, hl = NULL, x = "day", xlab = "Day") {
  dd <- long(d, vars, labels, x); dd$var <- factor(dd$var, levels = labels)
  p <- ggplot(dd, aes(x, value, colour = var)) + geom_line(linewidth = 0.8) +
    scale_colour_manual(values = PAL, name = NULL) + labs(x = xlab, y = ylab) + THEME
  for (h in hl) p <- p + geom_hline(yintercept = h, linetype = 2, colour = "grey45", linewidth = 0.4)
  p
}

# ---------------------------------------------------------------------------
# Inputs -> parameters / regimen
# ---------------------------------------------------------------------------
build_par <- function(input) {
  list(WT = input$wt, FEMALE = as.numeric(input$sex == "Female"),
       ZF0 = input$zf / 100, ZG0 = input$zg / 100, NAI = input$nai,
       VOMIT = as.numeric(isTRUE(input$ill) && isTRUE(input$vomit)))
}
build_reg <- function(input) {
  reg <- list()
  if (input$gc == "Hydrocortisone thrice daily")
    reg$hc <- list(t = c(7, 12, 17), d = c(input$hc1, input$hc2, input$hc3))
  if (input$gc == "Hydrocortisone twice daily")
    reg$hc <- list(t = c(7, 15), d = c(input$hc1, input$hc2))
  if (input$gc == "Dual-release once daily") reg$dr <- input$dr
  if (input$gc == "Circadian s.c. pump") reg$pump <- input$pump
  if (input$fc > 0) reg$fc <- input$fc
  dh <- as.numeric(input$dhea); if (dh > 0) reg$dhea <- dh
  if (isTRUE(input$ill)) {
    t_ill <- 24 * input$ill_day + 7
    reg$ill <- c(t_ill, input$ill_sev)
    if (input$sick > 1) { reg$sick <- input$sick; reg$sick_days <- input$sick_days }
    if (isTRUE(input$im)) reg$im <- data.frame(time = t_ill + input$im_h, mg = 100)
  }
  if (input$surgery != "None") {
    ts <- 24 * input$surg_day + 8
    reg$ill <- c(ts, 2.5)
    if (input$surgery == "100 mg i.v. + 200 mg/24 h infusion") {
      reg$ivbolus <- data.frame(time = ts, mg = 100); reg$ivinf <- c(ts, 24, 200)
    } else reg$ivbolus <- data.frame(time = ts + 6 * (0:4), mg = 50)
  }
  if (isTRUE(input$rtx)) reg$rtx <- 24
  if (input$tcs_wk > 0) reg$tcs_depot <- c(24, input$tcs_wk)
  reg
}
run_user <- function(input) {
  par <- build_par(input); reg <- build_reg(input)
  init <- if (input$start == "Untreated, at diagnosis") add_burnin(mod, par, list(), 60)
          else add_burnin(mod, par, STD, 30)
  if (input$gc == "Circadian s.c. pump") par$PUMP_TDD <- input$pump
  o <- add_run(mod, par, reg, days = input$days, init = init,
               delta = if (input$days > 60) 1 else 0.25)
  o <- o[!duplicated(o$time, fromLast = TRUE), ]
  o$day <- o$time / 24
  list(out = o, init = init, par = par, reg = reg)
}

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Addison's disease — QSP simulator (v2)"),
  helpText(HTML("35-ODE model of autoimmune primary adrenal insufficiency: hydrocortisone PK with saturable CBG binding, ",
                "circadian HPA axis with feedback, adrenal cortex destroyed by 21-hydroxylase-specific T cells, ",
                "renin-aldosterone-fludrocortisone and body sodium/water/potassium, DHEA(S), illness and adrenal-crisis hazard. ",
                "<b>Educational / research use only — not for clinical decision-making.</b>")),
  sidebarLayout(
    sidebarPanel(width = 3,
      actionButton("go", "Run simulation", class = "btn-primary", width = "100%"), hr(),
      h4("Patient"),
      selectInput("start", "Starting state", c("Treated steady state (HC 10/5/5 + FC 0.1)", "Untreated, at diagnosis")),
      sliderInput("wt", "Body weight (kg)", 40, 120, 70),
      radioButtons("sex", "Sex", c("Female", "Male"), inline = TRUE),
      sliderInput("zf", "Residual zona fasciculata (% of normal)", 0, 30, 3, step = 0.5),
      sliderInput("zg", "Residual zona glomerulosa (% of normal)", 0, 30, 0.5, step = 0.5),
      sliderInput("nai", "Salt intake (mmol/day)", 50, 300, 150, step = 10),
      h4("Glucocorticoid"),
      selectInput("gc", NULL, c("Hydrocortisone thrice daily", "Hydrocortisone twice daily",
                                "Dual-release once daily", "Circadian s.c. pump", "None")),
      conditionalPanel("input.gc.indexOf('Hydrocortisone') == 0",
        fluidRow(column(4, numericInput("hc1", "07:00 mg", 10, 0, 60)),
                 column(4, numericInput("hc2", "2nd mg", 5, 0, 40)),
                 column(4, numericInput("hc3", "17:00 mg", 5, 0, 40)))),
      conditionalPanel("input.gc == 'Dual-release once daily'", numericInput("dr", "Dose at 07:00 (mg)", 20, 5, 60)),
      conditionalPanel("input.gc == 'Circadian s.c. pump'", numericInput("pump", "Total daily dose (mg)", 20, 5, 60)),
      sliderInput("fc", "Fludrocortisone (ug/day)", 0, 300, 100, step = 25),
      selectInput("dhea", "DHEA (mg/day)", c(0, 25, 50, 100), selected = 0),
      h4("Illness and surgery"),
      checkboxInput("ill", "Intercurrent illness"),
      conditionalPanel("input.ill",
        sliderInput("ill_day", "Start (day)", 1, 20, 5), sliderInput("ill_sev", "Severity (1 = febrile illness)", 0.5, 3, 1, step = 0.25),
        checkboxInput("vomit", "Vomiting (oral doses partly lost)"),
        sliderInput("sick", "Sick-day oral dose multiplier", 1, 3, 2, step = 0.5),
        sliderInput("sick_days", "for (days)", 1, 7, 3),
        checkboxInput("im", "100 mg i.m. emergency injection"),
        conditionalPanel("input.im", sliderInput("im_h", "hours after onset", 0, 24, 6))),
      selectInput("surgery", "Major surgery", c("None", "100 mg i.v. + 200 mg/24 h infusion", "50 mg i.v. every 6 h")),
      conditionalPanel("input.surgery != 'None'", sliderInput("surg_day", "Surgery day", 1, 20, 5)),
      h4("Immunotherapy"),
      checkboxInput("rtx", "Rituximab 1 g x2 (days 1 and 15)"),
      sliderInput("tcs_wk", "Depot tetracosactide 1 mg alt. days (weeks)", 0, 24, 0),
      sliderInput("days", "Simulated days", 3, 365, 21)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), fluidRow(column(6, h4("Presenting / starting state"), tableOutput("t_present")),
                                                     column(6, h4("Diagnostic criteria (Endocrine Society 2016)"), tableOutput("t_dx"))),
                 h4("End-of-run summary"), tableOutput("t_summary")),
        tabPanel("2 PK", br(), plotOutput("p_cort", height = 330), plotOutput("p_free", height = 260),
                 fluidRow(column(6, plotOutput("p_fc", height = 260)), column(6, plotOutput("p_dhea", height = 260)))),
        tabPanel("3 PD key indicators", br(), plotOutput("p_acth", height = 280), plotOutput("p_gr", height = 260),
                 plotOutput("p_raas", height = 280)),
        tabPanel("4 Electrolytes & BP", br(), plotOutput("p_na", height = 260), plotOutput("p_k", height = 240),
                 plotOutput("p_bp", height = 260)),
        tabPanel("5 Clinical endpoints", br(), plotOutput("p_crisis", height = 300), plotOutput("p_metab", height = 260),
                 plotOutput("p_long", height = 260)),
        tabPanel("6 Scenario comparison", br(),
                 checkboxGroupInput("scen", NULL, choiceNames = unname(sapply(add_scenarios, `[[`, "label")),
                                    choiceValues = names(add_scenarios), selected = c("S02", "S04", "S05", "S08"), inline = FALSE),
                 actionButton("go_cmp", "Compare (14 days each)"), br(), br(),
                 plotOutput("p_cmp", height = 340), tableOutput("t_cmp")),
        tabPanel("7 Biomarkers", br(), tableOutput("t_bio")),
        tabPanel("8 Autoimmunity", br(), plotOutput("p_cortex", height = 280), plotOutput("p_immune", height = 280)),
        tabPanel("9 Validation", br(), uiOutput("cal_head"), tableOutput("t_cal"))
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {
  sim <- eventReactive(input$go, run_user(input), ignoreNULL = FALSE)
  last2 <- reactive({ o <- sim()$out; o[o$time >= max(o$time) - 48, ] })

  output$t_present <- renderTable({
    s <- sim()$init
    data.frame(Quantity = c("Starting state", "Residual ZF / ZG (%)", "Serum Na (mmol/L)", "Serum K (mmol/L)",
                            "Renin (mU/L)", "Aldosterone (pmol/L)", "Pigmentation index", "21-OH antibody (U/mL)"),
               Value = c(input$start, sprintf("%.1f / %.1f", input$zf, input$zg),
                         sprintf("%.1f", 1.11 * (s$NAE + 45 * input$wt) / s$TBW - 25.6), sprintf("%.2f", s$KS),
                         sprintf("%.0f", s$PRC), sprintf("%.0f", s$ALDO), sprintf("%.2f", s$MEL), sprintf("%.0f", s$AB)))
  })
  output$t_dx <- renderTable({
    o <- add_run(mod, c(FROZEN, build_par(input)), list(synacthen = 24 + 9), days = 2,
                 init = add_burnin(mod, build_par(input), list(), 60), delta = 0.05)
    d <- add_day(o, 0); c8 <- d$CORT_T[which.min(abs(d$CLOCK - 8))]; a8 <- d$ACTH_P[which.min(abs(d$CLOCK - 8))]
    s30 <- o$CORT_T[which.min(abs(o$time - 33.5))]
    data.frame(Test = c("08:00 cortisol, untreated (nmol/L)", "08:00 ACTH, untreated (pg/mL)", "Synacthen 30-min cortisol (nmol/L)"),
               Model = round(c(c8, a8, s30)), Criterion = c("< 140", "> 2 x ULN (> 92)", "< 500"),
               Met = c(c8 < 140, a8 > 92, s30 < 500))
  })
  output$t_summary <- renderTable({
    d <- last2(); dl <- d[d$time >= max(d$time) - 24, ]
    data.frame(Metric = c("08:00 total cortisol (nmol/L)", "24-h GR exposure vs healthy", "Mean Na / K (mmol/L)",
                          "Mean MAP (mmHg)", "Mean renin (mU/L)", "Mean DHEAS (umol/L)", "Cumulative crisis probability",
                          "BMD Z-score attributable to GC"),
               Value = c(round(dl$CORT_T[which.min(abs(dl$CLOCK - 8))]), round(mean(dl$GR_EFF), 2),
                         sprintf("%.1f / %.2f", mean(dl$SNA_P), mean(dl$K_P)), round(mean(dl$MAP_P)), round(mean(dl$PRC)),
                         round(mean(dl$DHEAS_C), 2), sprintf("%.2f %%", 100 * max(sim()$out$P_CRISIS)), round(tail(dl$BMDZ, 1), 2)))
  })

  output$p_cort <- renderPlot({
    d <- last2(); h <- HREF; h <- rbind(transform(h, time = time - min(h$time) + min(d$time) - min(d$time) %% 24),
                                        transform(h, time = time - min(h$time) + min(d$time) - min(d$time) %% 24 + 24))
    ggplot() + geom_line(data = h, aes(time / 24, CORT_T, colour = "Healthy"), linetype = 2) +
      geom_line(data = d, aes(day, CORT_T, colour = "Patient"), linewidth = 0.9) +
      scale_colour_manual(values = c(Healthy = "grey40", Patient = PAL[1]), name = NULL) +
      geom_hline(yintercept = c(140, 500), linetype = 3, colour = "grey55") +
      labs(x = "Day", y = "Total serum cortisol (nmol/L)", title = "Cortisol, last 48 h") + THEME
  })
  output$p_free <- renderPlot(lineplot(last2(), c("CORT_F"), "Free cortisol", "Free cortisol (nmol/L)") +
                                ggtitle(sprintf("Free fraction %.0f-%.0f %%", 100 * min(last2()$FU), 100 * max(last2()$FU))))
  output$p_fc <- renderPlot(lineplot(last2(), "FC_PG", "Fludrocortisone", "pg/mL"))
  output$p_dhea <- renderPlot(lineplot(sim()$out, c("DHEAS_C"), "DHEAS", "DHEAS (umol/L)", hl = c(2, 10)))
  output$p_acth <- renderPlot(lineplot(sim()$out, "ACTH_P", "ACTH (+ tetracosactide)", "pg/mL", hl = c(46, 92)) + scale_y_log10())
  output$p_gr <- renderPlot(lineplot(sim()$out, c("GR_EFF", "GAVG"), c("GR effect (x healthy mean)", "12-h protection (x healthy)"), "relative", hl = 1))
  output$p_raas <- renderPlot(lineplot(transform(sim()$out, PRC = pmax(PRC, 0.1), ALDO = pmax(ALDO, 0.1)), c("PRC", "ALDO"), c("Renin (mU/L)", "Aldosterone (pmol/L)"), "", hl = 20) + scale_y_log10())
  output$p_na <- renderPlot(lineplot(sim()$out, "SNA_P", "Serum sodium", "mmol/L", hl = c(135, 145)))
  output$p_k <- renderPlot(lineplot(sim()$out, "K_P", "Serum potassium", "mmol/L", hl = c(3.5, 5.0)))
  output$p_bp <- renderPlot(lineplot(sim()$out, c("MAP_P", "SBP"), c("MAP", "Systolic BP"), "mmHg", hl = 65))
  output$p_crisis <- renderPlot({
    d <- sim()$out
    p1 <- lineplot(d, c("GAVG", "DEMAND"), c("Glucocorticoid protection (12-h, x healthy)", "Demand (illness)"), "relative")
    p1 + geom_line(aes(x = day, y = 10 * P_CRISIS), data = d, colour = PAL[2], linetype = 2) +
      scale_y_continuous(sec.axis = sec_axis(~ . * 10, name = "Cumulative crisis probability (%, dashed)"))
  })
  output$p_metab <- renderPlot(lineplot(sim()$out, c("GLU"), "Mean glucose", "mg/dL") +
                                 ggtitle(sprintf("HbA1c %.2f -> %.2f %%", sim()$out$HBA1C[1], tail(sim()$out$HBA1C, 1))))
  output$p_long <- renderPlot(lineplot(sim()$out, c("BMDZ", "MEL"), c("BMD Z-score attributable to GC", "Pigmentation index"), ""))
  output$p_cortex <- renderPlot(lineplot(sim()$out, c("ZF", "ZG"), c("Zona fasciculata", "Zona glomerulosa"), "fraction of normal mass"))
  output$p_immune <- renderPlot(lineplot(sim()$out, c("TEFF", "BC", "AB"), c("Effector T cells", "B cells", "21-OH Ab / 100"), "") +
                                  geom_blank())
  output$t_bio <- renderTable({
    d <- last2(); dl <- d[d$time >= max(d$time) - 24, ]
    a <- function(h, v) dl[[v]][which.min(abs(dl$CLOCK - h))]
    data.frame(Biomarker = c("Cortisol 08:00 (nmol/L)", "Cortisol 16:00 (nmol/L)", "ACTH 07:00 pre-dose (pg/mL)",
                             "Renin (mU/L)", "Aldosterone (pmol/L)", "Na (mmol/L)", "K (mmol/L)", "DHEAS (umol/L)",
                             "21-OH antibody (U/mL)", "HbA1c (%)", "Pigmentation index"),
               Model = c(round(a(8, "CORT_T")), round(a(16, "CORT_T")), round(a(6.9, "ACTH_P")), round(mean(dl$PRC), 1),
                         round(mean(dl$ALDO)), round(mean(dl$SNA_P), 1), round(mean(dl$K_P), 2), round(mean(dl$DHEAS_C), 2),
                         round(tail(dl$AB, 1)), round(tail(dl$HBA1C, 1), 2), round(tail(dl$MEL, 1), 2)),
               Healthy_reference = c("250-500", "100-250", "7-63", "5-40 (upper-normal on FC)", "100-400", "135-145",
                                     "3.5-5.0", "2-10 (women)", "< 1", "4.8-5.6", "1.0"))
  })
  cmp <- eventReactive(input$go_cmp, {
    shiny::req(length(input$scen) > 0)
    do.call(rbind, lapply(input$scen, function(k) { o <- add_scenario(mod, k, days = 14); o$day <- o$time / 24; o }))
  })
  output$p_cmp <- renderPlot({
    d <- cmp(); d <- d[d$time >= 12 * 24 & d$time < 14 * 24, ]
    ggplot(d, aes(day, CORT_T, colour = label)) + geom_line(linewidth = 0.8) +
      scale_colour_manual(values = rep(PAL, 3), name = NULL) + labs(x = "Day", y = "Total cortisol (nmol/L)") +
      THEME + guides(colour = guide_legend(ncol = 1))
  })
  output$t_cmp <- renderTable({
    d <- cmp()
    do.call(rbind, lapply(split(d, d$scenario), function(o) {
      dl <- o[o$time >= 13 * 24 & o$time < 14 * 24, ]
      data.frame(Scenario = o$label[1], GR_exposure = round(mean(dl$GR_EFF), 2), Na = round(mean(dl$SNA_P), 1),
                 K = round(mean(dl$K_P), 2), MAP = round(mean(dl$MAP_P)), Renin = round(mean(dl$PRC)),
                 ACTH_07 = round(dl$ACTH_P[which.min(abs(dl$CLOCK - 6.9))]), P_crisis = sprintf("%.2f %%", 100 * max(o$P_CRISIS)))
    }))
  })
  output$cal_head <- renderUI({
    if (!file.exists(CAL_FILE)) return(p("Run Rscript add_mrgsolve_model.R to create add_calibration.csv."))
    t <- read.csv(CAL_FILE); p(sprintf("%d of %d targets within range ('cal' = used to set a parameter).", sum(t$pass), nrow(t)))
  })
  output$t_cal <- renderTable({ if (file.exists(CAL_FILE)) read.csv(CAL_FILE) })
}

shinyApp(ui, server)
