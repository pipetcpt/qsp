##############################################################################
# CML QSP v2 — Shiny dashboard
#   LC_ALL=C.UTF-8 Rscript -e 'shiny::runApp("cml_shiny_app.R")'
# Sources cml_mrgsolve_model.R + cml_vp.R and the calibrated parameters, so the
# app always shows the validated model (v1 embedded a private, different copy).
##############################################################################
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(mrgsolve); library(dplyr)
})
app_dir <- if (file.exists("cml_mrgsolve_model.R")) "." else "chronic-myeloid-leukemia"
source(file.path(app_dir, "cml_mrgsolve_model.R"), local = TRUE)
source(file.path(app_dir, "cml_vp.R"), local = TRUE)
MOD <- cml_load_params(cml_model("cml_shiny_v2"), file.path(app_dir, "cml_calibrated_params.rds"))
OMEGA <- attr(MOD, "vp_omega")
VALID <- file.path(app_dir, "cml_validation_results.csv")

REG <- names(cml_regimens)
ms <- c(EMR = 10, MMR = 0.1, MR4 = 0.01, MR4.5 = 0.0032)
is_axis <- function(p) p + scale_y_log10(breaks = c(100, 10, 1, 0.1, 0.01, 0.001, 1e-4),
                                         labels = c("100", "10", "1", "0.1", "0.01", "0.001", "1e-4")) +
  geom_hline(yintercept = ms, linetype = "dashed", colour = "grey55") +
  annotate("text", x = 0, y = ms * 1.35, label = names(ms), hjust = 0, size = 3, colour = "grey35")

ui <- navbarPage(
  "CML QSP v2",
  header = fluidRow(column(12,
    wellPanel(fluidRow(
      column(3, selectInput("reg", "Regimen", REG, "Nilotinib 300 mg BID")),
      column(2, numericInput("years", "Years", 5, 1, 12)),
      column(2, numericInput("wbc0", "WBC at diagnosis (10^9/L)", 80, 12, 400)),
      column(2, selectInput("sens", "Patient TKI sensitivity", c("high (EC50 x0.3)" = 0.3, "typical" = 1,
                                                                   "low (EC50 x3)" = 3), 1)),
      column(2, selectInput("fr0", "T315I fraction of LSC at diagnosis", c("none" = 0, "1e-6" = 1e-6,
                                                                           "1e-4" = 1e-4, "1e-2" = 1e-2), 0)),
      column(1, numericInput("rzm", "Immune x", 1, 0.05, 20, 0.25))
    )))),
  tabPanel("Patient profile",
    fluidRow(column(5, h4("Derived untreated chronic-phase state"), tableOutput("t_profile")),
             column(7, plotOutput("p_untreated", height = 330)))),
  tabPanel("Pharmacokinetics",
    fluidRow(column(8, plotOutput("p_pk", height = 380)), column(4, h4("Steady-state exposure (last dosing day)"), tableOutput("t_pk")))),
  tabPanel("PD / target engagement",
    fluidRow(column(6, plotOutput("p_inh", height = 340)), column(6, plotOutput("p_er", height = 340)))),
  tabPanel("Clinical endpoints",
    fluidRow(column(8, plotOutput("p_is", height = 380)), column(4, h4("ELN milestones"), tableOutput("t_endpoint")))),
  tabPanel("Scenario comparison",
    fluidRow(column(3, checkboxGroupInput("cmp", "Regimens", REG,
      c("Imatinib 400 mg QD", "Nilotinib 300 mg BID", "Dasatinib 100 mg QD", "Asciminib 80 mg QD"))),
      column(9, plotOutput("p_scen", height = 380), tableOutput("t_scen")))),
  tabPanel("Biomarkers & cells",
    fluidRow(column(6, plotOutput("p_wbc", height = 300)), column(6, plotOutput("p_ph", height = 300))),
    fluidRow(column(6, plotOutput("p_lsc", height = 300)), column(6, plotOutput("p_imm", height = 300)))),
  tabPanel("Virtual population / TFR",
    fluidRow(column(3, numericInput("nvp", "Virtual patients", 120, 40, 600, 20),
                    selectInput("vpdrug", "First-line TKI", c("Imatinib 400 mg QD" = "IM",
                      "Nilotinib 300 mg BID" = "NIL", "Dasatinib 100 mg QD" = "DAS", "Asciminib 80 mg QD" = "ASC")),
                    numericInput("yon", "Years on TKI before stop", 7, 3, 10),
                    numericInput("halfy", "Half-dose years before stop", 0, 0, 2),
                    actionButton("go", "Run virtual population")),
             column(9, plotOutput("p_vp_is", height = 300), plotOutput("p_vp_tfr", height = 260), tableOutput("t_vp")))),
  tabPanel("Validation",
    fluidRow(column(12, plotOutput("p_valid", height = 300), tableOutput("t_valid"))))
)

server <- function(input, output, session) {
  pars <- reactive({
    shiny::req(input$wbc0, input$sens, input$fr0, input$rzm)
    list(WBC0 = input$wbc0, SENS = as.numeric(input$sens), FR0 = as.numeric(input$fr0),
         RZ = param(MOD)$RZ * input$rzm)
  })
  sim <- reactive({
    shiny::req(input$reg, input$years)
    run_cml(MOD, input$reg, input$years, pars(), delta = 1)
  })
  sim_pk <- reactive({
    shiny::req(input$reg)
    run_cml(MOD, input$reg, min(input$years, 0.25), pars(), delta = 1 / 24)
  })

  output$t_profile <- renderTable({
    o <- sim()[1, ]
    data.frame(Quantity = c("WBC (10^9/L)", "BCR-ABL IS %", "Ph+ marrow progenitors %", "LSC (niche units)",
                            "quiescent LSC fraction", "T315I fraction", "immune effector (x baseline)"),
               Value = signif(c(o$WBC, o$IS, o$PHPOS, o$LSC, o$QFRAC, o$RFRAC, o$Z), 3))
  })
  output$p_untreated <- renderPlot({
    o <- run_cml(MOD, "Untreated", 3, pars(), delta = 7)
    ggplot(o, aes(time / 365, WBC)) + geom_line(colour = "firebrick", linewidth = 1) +
      labs(x = "Years", y = "WBC (10^9/L)", title = "Untreated chronic phase is a fixed point (no drift)") +
      expand_limits(y = 0) + theme_bw()
  })

  output$p_pk <- renderPlot({
    o <- sim_pk()
    d <- rbind(data.frame(time = o$time, C = o$CIM, drug = "imatinib"),
               data.frame(time = o$time, C = o$CNIL, drug = "nilotinib"),
               data.frame(time = o$time, C = o$CDAS, drug = "dasatinib"),
               data.frame(time = o$time, C = o$CASC, drug = "asciminib"))
    d <- d[d$C > 1e-6, ]
    if (!nrow(d)) d <- data.frame(time = 0, C = NA, drug = "none")
    ggplot(d, aes(time * 24, C * 1000, colour = drug)) + geom_line() +
      coord_cartesian(xlim = c(0, 24 * min(14, max(o$time)))) +
      labs(x = "Hours", y = "Plasma concentration (ng/mL)", title = "PK, first 2 weeks") + theme_bw()
  })
  output$t_pk <- renderTable({
    o <- sim_pk(); last <- o[o$time > max(o$time) - 1, ]
    f <- function(x) c(Cmax = max(x), Cmin = min(x), Cavg = mean(x)) * 1000
    m <- rbind(imatinib = f(last$CIM), nilotinib = f(last$CNIL), dasatinib = f(last$CDAS), asciminib = f(last$CASC))
    m <- m[m[, "Cmax"] > 0.01, , drop = FALSE]
    if (!nrow(m)) return(data.frame(note = "no drug in this regimen"))
    data.frame(drug = rownames(m), `Cmax ng/mL` = signif(m[, 1], 3), `Cmin ng/mL` = signif(m[, 2], 3),
               `Cavg ng/mL` = signif(m[, 3], 3), check.names = FALSE)
  }, rownames = FALSE)

  output$p_inh <- renderPlot({
    o <- sim_pk()
    ggplot(o, aes(time * 24, INH)) + geom_line(colour = "navy") + ylim(0, 1) +
      labs(x = "Hours", y = "BCR-ABL inhibition I(t) (Bliss, WT)", title = "Target engagement") + theme_bw()
  })
  output$p_er <- renderPlot({
    p <- as.list(param(MOD))
    rel <- 10^seq(-2, 2, length.out = 200)
    d <- rbind(
      data.frame(C = rel * p$EC50_IM,  I = rel / (rel + 1), drug = "imatinib"),
      data.frame(C = rel * p$EC50_NIL, I = rel / (rel + 1), drug = "nilotinib"),
      data.frame(C = rel * p$EC50_DAS, I = rel / (rel + 1), drug = "dasatinib"),
      data.frame(C = rel * p$EC50_ASC, I = rel / (rel + 1), drug = "asciminib"))
    d$C <- d$C * as.numeric(input$sens)
    ggplot(d, aes(C * 1000, I, colour = drug)) + geom_line() + scale_x_log10() +
      labs(x = "Total plasma concentration (ng/mL)", y = "Inhibition", title = "Fitted in-vivo concentration-effect") + theme_bw()
  })

  output$p_is <- renderPlot({
    o <- sim(); o <- o[o$time > 0, ]
    is_axis(ggplot(o, aes(time / 30.4, pmax(IS, 1e-5))) + geom_line(colour = "darkred", linewidth = 1)) +
      labs(x = "Months", y = "BCR-ABL1 IS (%)", title = input$reg) + theme_bw()
  })
  output$t_endpoint <- renderTable({
    o <- sim()
    first <- function(thr) { t <- o$time[o$IS <= thr & o$time > 0]; if (length(t)) round(min(t) / 30.4, 1) else NA }
    at <- function(d) signif(o$IS[which.min(abs(o$time - d))], 3)
    data.frame(Milestone = c("IS at 3 mo (%)", "IS at 6 mo (%)", "IS at 12 mo (%)", "first EMR (mo)",
                             "first MMR (mo)", "first MR4 (mo)", "first MR4.5 (mo)", "CHR: WBC<10 (mo)"),
               Value = c(at(91), at(182), at(365), first(10), first(0.1), first(0.01), first(0.0032),
                         { t <- o$time[o$WBC < 10]; if (length(t)) round(min(t) / 30.4, 1) else NA }))
  })

  scen <- reactive({
    shiny::req(input$cmp)
    bind_rows(lapply(input$cmp, function(r) run_cml(MOD, r, input$years, pars(), delta = 7)))
  })
  output$p_scen <- renderPlot({
    d <- scen(); d <- d[d$time > 0, ]
    is_axis(ggplot(d, aes(time / 30.4, pmax(IS, 1e-5), colour = regimen)) + geom_line(linewidth = 0.9)) +
      labs(x = "Months", y = "BCR-ABL1 IS (%)") + theme_bw() + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$t_scen <- renderTable({
    d <- scen()
    d %>% group_by(regimen) %>% summarise(
      `IS 3 mo` = signif(IS[which.min(abs(time - 91))], 3),
      `IS 12 mo` = signif(IS[which.min(abs(time - 364))], 3),
      `IS end` = signif(IS[n()], 3),
      `MMR by end` = any(IS[time > 0] <= 0.1), .groups = "drop")
  })

  output$p_wbc <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(t = o$time, v = o$WBC, k = "WBC"), data.frame(t = o$time, v = o$ANC, k = "ANC"))
    ggplot(d, aes(t / 30.4, v, colour = k)) + geom_line() + scale_y_log10() +
      geom_hline(yintercept = c(1.5, 10), linetype = "dotted") +
      labs(x = "Months", y = "10^9/L", colour = NULL, title = "Blood counts (CHR: WBC < 10)") + theme_bw()
  })
  output$p_ph <- renderPlot({
    o <- sim()
    ggplot(o, aes(time / 30.4, PHPOS)) + geom_line(colour = "purple") +
      geom_hline(yintercept = c(0.5, 35), linetype = "dotted") +
      labs(x = "Months", y = "Ph+ marrow progenitors (%)", title = "Cytogenetic proxy (CCyR ~ 0 %)") + theme_bw()
  })
  output$p_lsc <- renderPlot({
    o <- sim()
    d <- rbind(data.frame(t = o$time, v = o$LQ + o$RQ, k = "quiescent LSC"),
               data.frame(t = o$time, v = o$LA + o$RA, k = "cycling LSC"),
               data.frame(t = o$time, v = o$RQ + o$RA, k = "T315I LSC"),
               data.frame(t = o$time, v = o$H, k = "normal HSC"))
    ggplot(d[d$v > 1e-12, ], aes(t / 30.4, v, colour = k)) + geom_line() + scale_y_log10() +
      labs(x = "Months", y = "Niche units", colour = NULL, title = "Stem-cell compartments") + theme_bw()
  })
  output$p_imm <- renderPlot({
    o <- sim()
    ggplot(o, aes(time / 30.4, Z)) + geom_line(colour = "darkgreen") + scale_y_log10() +
      labs(x = "Months", y = "Effector (x baseline)", title = "Anti-leukaemic immune window") + theme_bw()
  })

  vp <- eventReactive(input$go, {
    drug <- input$vpdrug
    dose <- c(IM = 400, NIL = 300, DAS = 100, ASC = 80)[[drug]]
    ii <- c(IM = 1, NIL = 0.5, DAS = 1, ASC = 1)[[drug]]
    m <- param(MOD, list(WBC0 = input$wbc0))
    pop <- make_vp(m, input$nvp, omega = OMEGA)
    withProgress(message = "Simulating virtual population", {
      d <- vp_run(m, pop, tki(drug, dose, ii, 0, 5 * 365), 5, delta = 14)
      incProgress(0.5)
      tf <- vp_tfr(m, pop, drug, dose, ii, years_on = input$yon, years_off = 2,
                   half_dose_years = input$halfy)
    })
    list(d = d, met = vp_metrics(d, setNames(disc_time(pop$UDISC, drug), pop$ID)), tf = tf)
  }, ignoreNULL = FALSE)
  output$p_vp_is <- renderPlot({
    d <- vp()$d; d <- d[d$time > 0, ]
    q <- d %>% group_by(time) %>% summarise(lo = quantile(IS, .1), mid = median(IS), hi = quantile(IS, .9))
    is_axis(ggplot(q, aes(time / 30.4)) + geom_ribbon(aes(ymin = pmax(lo, 1e-5), ymax = pmax(hi, 1e-5)), fill = "grey80") +
              geom_line(aes(y = pmax(mid, 1e-5)))) +
      labs(x = "Months", y = "BCR-ABL1 IS (%)", title = "Virtual population: median and 10-90 %") + theme_bw()
  })
  output$p_vp_tfr <- renderPlot({
    pp <- vp()$tf$per_patient; pp <- pp[pp$eligible, ]
    shiny::validate(shiny::need(nrow(pp) > 0, "No patient met the stop criterion (MR4 for 1 y)."))
    mo <- 0:24
    km <- data.frame(m = mo, s = sapply(mo, function(x) mean(pp$t_relapse > x * 30.4)))
    ggplot(km, aes(m, s)) + geom_step() + ylim(0, 1) +
      geom_point(data = data.frame(m = c(6, 24), s = c(0.61, 0.50)), colour = "red", size = 3) +
      labs(x = "Months after TKI stop", y = "Molecular relapse-free", title = "TFR (red: EURO-SKI)") + theme_bw()
  })
  output$t_vp <- renderTable({
    v <- vp(); m <- v$met
    data.frame(Endpoint = c("EMR at 3 mo", "IS<=1 % at 12 mo (CCyR proxy)", "MMR at 12 mo", "MMR by 5 y", "MR4.5 by 5 y",
                            "eligible to stop", "MRFS 6 mo", "MRFS 24 mo"),
               Value = sprintf("%.0f %%", 100 * c(mean(m$EMR3), mean(m$CCyR12), mean(m$MMR12), mean(m$MMRby5),
                                                 mean(m$MR45by5), v$tf$frac_eligible, v$tf$MRFS6, v$tf$MRFS24)))
  })

  vres <- reactive(if (file.exists(VALID)) read.csv(VALID) else NULL)
  output$p_valid <- renderPlot({
    v <- vres(); shiny::validate(shiny::need(!is.null(v), "Run cml_validate.R first."))
    s <- v %>% group_by(group) %>% summarise(pass = sum(pass), n = n())
    ggplot(s, aes(group, pass / n)) + geom_col(fill = "steelblue") +
      geom_text(aes(label = paste0(pass, "/", n)), vjust = -0.3) + ylim(0, 1.1) +
      labs(x = NULL, y = "Fraction passed", title = "Validation scorecard") + theme_bw()
  })
  output$t_valid <- renderTable({ v <- vres(); shiny::req(v); v })
}

shinyApp(ui, server)
