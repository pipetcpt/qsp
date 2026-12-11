# =====================================================================
# Alagille syndrome (ALGS) QSP — Shiny app (v2, 2026-12-11 validation)
#
# Front end for algs_mrgsolve_model.R (34 ODEs, days).  The app sources
# the model file and runs the same functions the calibration uses, so
# every number on screen comes from the validated model.
#
# Tabs: 1 Patient profile · 2 PK / ASBT blockade · 3 Bile acids (PD) ·
#       4 Clinical endpoints · 5 Scenario comparison · 6 Biomarkers ·
#       7 Natural history (virtual population) · 8 Virtual trial ·
#       9 Calibration · 10 About
#
# Run:  shiny::runApp("alagille-syndrome/algs_shiny_app.R")
# Needs: shiny, ggplot2, dplyr, tidyr, mrgsolve
# =====================================================================

library(shiny)
library(ggplot2)
library(dplyr)
library(tidyr)

.find_model <- function() {
  cands <- c("algs_mrgsolve_model.R",
             file.path("alagille-syndrome", "algs_mrgsolve_model.R"))
  of <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
  if (!is.null(of)) cands <- c(file.path(dirname(of), "algs_mrgsolve_model.R"), cands)
  for (f in cands) if (file.exists(f)) return(f)
  stop("algs_mrgsolve_model.R not found")
}
.model_file <- .find_model()
source(.model_file, local = FALSE)
.cal_file <- file.path(dirname(.model_file), "algs_calibration.csv")

THEME <- theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        plot.title = element_text(face = "bold"))
ARMCOL <- c("Untreated" = "grey45", "Treated" = "#1565c0")

agent_par <- function(agent) {
  switch(agent,
    "None" = list(par = list(), drug = NULL),
    "Odevixibat 120 ug/kg/d" = list(par = list(POT = 1), drug = "odevixibat"),
    "Maralixibat 380 ug/kg/d" = list(par = list(POT = 0.25), drug = "maralixibat"),
    "Maralixibat 380 ug/kg BID" = list(par = list(POT = 0.25), drug = "maralixibat_bid"),
    "UDCA 20 mg/kg/d" = list(par = list(UDCA = 1), drug = NULL),
    "Cholestyramine" = list(par = list(CHOLB = 0.20), drug = NULL),
    "Rifampicin" = list(par = list(RIF = 1), drug = NULL),
    "Naltrexone" = list(par = list(NALT = 1), drug = NULL),
    "PEBD (surgical diversion)" = list(par = list(FPEBD = 0.5), drug = NULL))
}
AGENTS <- c("None", "Odevixibat 120 ug/kg/d", "Maralixibat 380 ug/kg/d",
            "Maralixibat 380 ug/kg BID", "UDCA 20 mg/kg/d", "Cholestyramine",
            "Rifampicin", "Naltrexone", "PEBD (surgical diversion)")

ui <- fluidPage(
  titlePanel("Alagille syndrome — QSP model v2"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("age", "Age at start (y)", 0.5, 16, 5.5, 0.5),
      sliderInput("dpr", "Bile duct : portal tract ratio (normal 0.9-1.8)",
                  0.08, 1.2, 0.35, 0.01),
      sliderInput("dprm", "Duct maturation ceiling (x current DPR)", 1, 4, 1, 0.1),
      sliderInput("fib", "Fibrosis stage at start (0-4)", 0, 3.5, 1.5, 0.1),
      sliderInput("renf", "Renal BA clearance multiplier", 0.4, 2.5, 1, 0.05),
      hr(),
      h4("Therapy"),
      selectInput("agent", "Agent", AGENTS, "Odevixibat 120 ug/kg/d"),
      checkboxInput("mct", "MCT formula + fat-soluble vitamins", FALSE),
      sliderInput("tstart", "Treatment start (day)", 0, 365, 0, 7),
      sliderInput("years", "Horizon (y)", 0.25, 10, 1, 0.25),
      sliderInput("pbo", "Placebo/observer effect on reported itch (points)",
                  0, 1.2, 0, 0.1),
      helpText("Typical trial patient: age 5.5 y, DPR 0.35 (bilirubin ~3), F1.5.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(), tableOutput("t_profile"),
                 helpText("Baseline is the quasi-steady state of this duct capacity",
                          "(fast states equilibrated, slow states as set).")),
        tabPanel("2 PK / ASBT", br(), plotOutput("p_pk", height = 300),
                 plotOutput("p_block", height = 260),
                 helpText("IBAT inhibitors act in the terminal ileal lumen; systemic",
                          "absorption is minimal and the plasma curve is illustrative.")),
        tabPanel("3 Bile acids (PD)", br(), plotOutput("p_ba", height = 330),
                 plotOutput("p_flux", height = 300)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_clin", height = 330),
                 plotOutput("p_surv", height = 280)),
        tabPanel("5 Scenario comparison", br(),
                 actionButton("go_sc", "Run all agents (24 weeks)", class = "btn-primary"),
                 br(), br(), tableOutput("t_sc"), plotOutput("p_sc", height = 330)),
        tabPanel("6 Biomarkers", br(), plotOutput("p_bio", height = 460)),
        tabPanel("7 Natural history", br(),
                 actionButton("go_nh", "Simulate 300 virtual children to age 18",
                              class = "btn-primary"),
                 br(), br(), plotOutput("p_nh", height = 320), tableOutput("t_nh")),
        tabPanel("8 Virtual trial", br(),
                 actionButton("go_tr", "Run ASSERT-like trial (odevixibat vs placebo)",
                              class = "btn-primary"),
                 br(), br(), tableOutput("t_tr"), plotOutput("p_tr", height = 320),
                 plotOutput("p_sweep", height = 300)),
        tabPanel("9 Calibration", br(), tableOutput("t_cal")),
        tabPanel("10 About", br(), uiOutput("about"))
      )
    )
  )
)

server <- function(input, output, session) {

  base_par <- reactive({
    list(AGE0 = input$age, DPR0 = input$dpr,
         DPRM = min(1.2, input$dpr * input$dprm),
         KDR = if (input$dprm > 1) 0.00077 else 0, RENF = input$renf)
  })

  init_state <- reactive(algs_init(base_par(), fib = input$fib))

  sim_arm <- function(treated) {
    end <- yr(input$years)
    a <- agent_par(if (treated) input$agent else "None")
    par <- modifyList(base_par(), a$par)
    par$PBOMAX <- input$pbo
    if (treated && isTRUE(input$mct)) par$MCT <- 1
    # non-drug agents act from the start time onwards: implement as a
    # two-stage simulation so they respect the start slider
    dose <- NULL
    if (treated && !is.null(a$drug)) {
      d <- DRUGS[[a$drug]]
      dose <- ibat_ev(d$dose, input$tstart, max(1, end - input$tstart), bid = d$bid)
    }
    if (treated && is.null(a$drug) && input$tstart > 0 &&
        (length(a$par) || isTRUE(input$mct))) {
      p0 <- modifyList(base_par(), list(PBOMAX = input$pbo))
      o1 <- algs_sim(p0, end = input$tstart, delta = 1, init = init_state())
      st <- as.list(o1[nrow(o1), names(init(mod_algs))])
      o2 <- algs_sim(par, end = end - input$tstart, delta = max(1, end / 400),
                     init = st)
      o2$time <- o2$time + input$tstart
      o <- bind_rows(o1[-nrow(o1), ], o2)
    } else {
      o <- algs_sim(par, end = end, delta = max(0.25, end / 500), dose = dose,
                    init = init_state())
    }
    o$arm <- if (treated) "Treated" else "Untreated"
    o
  }
  sims <- reactive(bind_rows(sim_arm(FALSE), sim_arm(TRUE)))

  long_plot <- function(d, vars, labels, title, xyears = FALSE, ncol = 2) {
    d <- d %>% select(time, arm, all_of(vars)) %>%
      pivot_longer(-c(time, arm)) %>%
      mutate(name = factor(name, vars, labels),
             x = if (xyears) input$age + time / 365.25 else time)
    ggplot(d, aes(x, value, colour = arm)) + geom_line(linewidth = 0.9) +
      facet_wrap(~name, scales = "free_y", ncol = ncol) +
      scale_colour_manual(values = ARMCOL) +
      labs(x = if (xyears) "age (y)" else "day", y = NULL, colour = NULL,
           title = title) + THEME
  }

  output$t_profile <- renderTable({
    o <- sims() %>% filter(arm == "Untreated", time == 0)
    data.frame(
      Quantity = c("Duct capacity (umol/kg/d; normal 800)", "Duct capacity / basal synthesis",
                   "Hepatocyte BA load (x normal)", "Enterohepatic share of hepatocyte input",
                   "Serum bile acid (umol/L)", "Total bilirubin (mg/dL)", "GGT (U/L)",
                   "ALT (U/L)", "Cholesterol (mg/dL)", "Pruritus (0-4)",
                   "Fat absorption coefficient", "Vitamin D status (normal 1)",
                   "Height z-score", "Fibrosis stage"),
      Model = c(o$JCAPT, o$JCAPT / 12, o$LD, o$PHI, o$sBA, o$BILI, o$GGTX, o$ALTX,
                o$TCH, o$ITCH, o$FATA, o$VITD, o$HTZ, o$FIB),
      Healthy = c("800", "67", "1", "0.97", "2.7", "0.5", "20", "25", "160", "0",
                  "0.93", "1", "0", "0"))
  }, digits = 2)

  output$p_pk <- renderPlot({
    d <- sims() %>% filter(arm == "Treated")
    long_plot(d %>% mutate(arm = "Treated"), c("DPROX", "DILE", "DSYSC"),
              c("upper gut (ug/kg)", "terminal ileal lumen (ug/kg)",
                "plasma (ng/mL, illustrative)"), "IBAT inhibitor disposition", ncol = 3)
  })
  output$p_block <- renderPlot({
    ggplot(sims(), aes(time, BLOCK, colour = arm)) + geom_line(linewidth = 0.9) +
      scale_colour_manual(values = ARMCOL) + ylim(0, 1) +
      labs(x = "day", y = "fractional ASBT blockade", colour = NULL,
           title = "Target engagement") + THEME
  })
  output$p_ba <- renderPlot(long_plot(sims(), c("sBA", "LD", "FEC", "URN"),
    c("serum bile acid (umol/L)", "hepatocyte load (x normal)",
      "faecal BA (umol/kg/d)", "urinary BA (umol/kg/d)"), "Bile acid system"))
  output$p_flux <- renderPlot(long_plot(sims(), c("SYNT", "C4", "FGFS", "PHI"),
    c("BA synthesis (umol/kg/d)", "serum C4 surrogate (ng/mL)",
      "serum FGF19 surrogate (pg/mL)", "enterohepatic share of input"),
    "Synthesis and the enterohepatic circulation"))
  output$p_clin <- renderPlot(long_plot(sims(), c("ITCHR", "ITCH", "XAN", "FATA"),
    c("pruritus as reported", "pruritus, drug-attributable", "xanthoma (0-4)",
      "fat absorption"), "Clinical endpoints", xyears = TRUE))
  output$p_surv <- renderPlot({
    d <- sims() %>% select(time, arm, NLS, EFS, ALEFS) %>%
      pivot_longer(-c(time, arm)) %>%
      mutate(name = recode(name, NLS = "native liver survival",
                           EFS = "event-free survival (Hansen definition)",
                           ALEFS = "free of CEPH / LT / death (GALA)"))
    ggplot(d, aes(input$age + time / 365.25, 100 * value, colour = arm)) +
      geom_line(linewidth = 0.9) + facet_wrap(~name) +
      scale_colour_manual(values = ARMCOL) +
      labs(x = "age (y)", y = "% (individual expected value)", colour = NULL) + THEME
  })
  output$p_bio <- renderPlot(long_plot(sims(),
    c("BILI", "GGTX", "ALTX", "TCH", "VITD", "INR", "PLT", "HTZ", "FIB"),
    c("bilirubin (mg/dL)", "GGT (U/L)", "ALT (U/L)", "cholesterol (mg/dL)",
      "vitamin D status", "INR", "platelets (10^9/L)", "height z", "fibrosis stage"),
    "Biomarker panel", xyears = TRUE, ncol = 3))

  sc <- eventReactive(input$go_sc, {
    withProgress(message = "Simulating 10 scenarios", value = 0.5,
                 scenario_table(168, base = list(AGE0 = input$age, DPR0 = input$dpr,
                                                 DPRM = input$dpr, KDR = 0,
                                                 RENF = input$renf)))
  })
  output$t_sc <- renderTable(sc() %>% select(scenario, sBA_0, sBA_end, sBA_pct,
    itch_end, bili_end, ALT_end, chol_end, fat_abs, vitD, C4_fold), digits = 2)
  output$p_sc <- renderPlot({
    sc() %>% select(scenario, sBA_pct, itch_end, fat_abs, vitD) %>%
      pivot_longer(-scenario) %>%
      ggplot(aes(reorder(scenario, -as.numeric(scenario)), value)) +
      geom_col(fill = "#1565c0") + coord_flip() + facet_wrap(~name, scales = "free_x") +
      labs(x = NULL, y = NULL, title = "24 weeks, same patient") + THEME
  })

  nh <- eventReactive(input$go_nh, {
    withProgress(message = "Natural history", value = 0.5, {
      d <- natural_history(make_vp(300))
      list(d = d, g = gala_summary(d))
    })
  })
  output$p_nh <- renderPlot({
    d <- nh()$d %>% group_by(AGEY = round(AGEY, 1)) %>%
      summarise(NLS = 100 * mean(NLS), ALE = 100 * mean(ALEFS),
                TB = median(BILI), .groups = "drop")
    ggplot(d, aes(AGEY)) + geom_line(aes(y = NLS, colour = "native liver survival")) +
      geom_line(aes(y = ALE, colour = "free of adverse liver event")) +
      geom_point(data = data.frame(AGEY = c(10, 18), y = c(54.4, 40.3)),
                 aes(AGEY, y), colour = "firebrick", size = 3) +
      geom_point(data = data.frame(AGEY = c(10, 18), y = c(48.5, 34.0)),
                 aes(AGEY, y), colour = "darkorange", size = 3) +
      labs(x = "age (y)", y = "%", colour = NULL,
           title = "Virtual population vs GALA (points)") + THEME
  })
  output$t_nh <- renderTable({
    g <- nh()$g
    data.frame(Quantity = c("NLS 10 y (%)", "NLS 18 y (%)", "LT HR TB 5-10 vs <5",
                            "LT HR TB >=10 vs <5", "Median TB <1 y", "Median TB >=13 y"),
               Model = c(g$NLS[2], g$NLS[3], g$HR_LT[2], g$HR_LT[3], g$TB_med_lt1,
                         g$TB_med_ge13),
               Observed = c("54.4", "40.3", "4.8", "15.6", "6.9", "1.3"))
  }, digits = 2)

  tr <- eventReactive(input$go_tr, {
    withProgress(message = "Virtual ASSERT", value = 0.5, {
      a <- trial_assert(trial_population(n_screen = 500))
      a
    })
  })
  output$t_tr <- renderTable({
    a <- tr()
    data.frame(Endpoint = c("n", "baseline sBA", "sBA change wk 20-24",
                            "itch change wk 21-24"),
               Odevixibat = c(a$n[1], a$sBA_base[1], a$sBA_chg[1], a$itch_chg[1]),
               Placebo = c(a$n[2], a$sBA_base[2], a$sBA_chg[2], a$itch_chg[2]),
               Observed = c("35 / 17", "237 / 246", "-90 / +22", "-1.7 / -0.8"))
  }, digits = 2)
  output$p_tr <- renderPlot({
    a <- tr()
    d <- bind_rows(a$od %>% mutate(arm = "Odevixibat"),
                   a$op %>% mutate(arm = "Placebo")) %>%
      group_by(arm, time) %>% summarise(sBA = mean(sBA), itch = mean(ITCHR),
                                        .groups = "drop") %>%
      pivot_longer(c(sBA, itch))
    ggplot(d, aes(time / 7, value, colour = arm)) + geom_line(linewidth = 1) +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "week", y = NULL, colour = NULL, title = "Arm means") + THEME
  })
  output$p_sweep <- renderPlot({
    s <- duct_sweep()
    ggplot(s, aes(bili, pct)) + geom_line(colour = "#1565c0", linewidth = 1) +
      geom_point(colour = "#1565c0") + scale_x_log10() +
      labs(x = "baseline bilirubin (mg/dL, log scale)",
           y = "24-week sBA change on odevixibat (%)",
           title = "Response is bounded by duct capacity") + THEME
  })

  output$t_cal <- renderTable({
    if (file.exists(.cal_file)) read.csv(.cal_file)[, c("group", "target", "model",
                                                       "observed", "within", "use", "source")]
    else data.frame(note = "Run Rscript algs_mrgsolve_model.R to write algs_calibration.csv")
  })

  output$about <- renderUI(HTML(paste0(
    "<p>v2 model, validated 2026-12-11. Healthy liver is an exact steady state ",
    "(sBA 2.7 umol/L, bilirubin 0.5 mg/dL). Duct capacity scales with DPR^3 and ",
    "bounds both bile acid export and bilirubin clearance; whatever the ducts cannot ",
    "carry leaves in urine. IBAT inhibitors convert enterohepatic return into faecal ",
    "loss, so their effect is bounded by how much bile reaches the gut.</p>",
    "<p>See <code>algs_validation_report.md</code> for the calibration targets, the ",
    "misses and the limitations. Research and teaching model, not for clinical use.</p>")))
}

shinyApp(ui, server)
