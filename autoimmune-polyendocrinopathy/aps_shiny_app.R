## =============================================================================
## APS-1 / APECED — Shiny dashboard, v2
## 자가면역 다발성 내분비병증 1형 (APECED) 인터랙티브 QSP 대시보드
##
## Sources aps_mrgsolve_model.R (single source of truth). v1 embedded its own
## copy of the equations (which did not compile: compartments declared in both
## $CMT and $INIT, rate = -2 doses) and needed shinydashboard, plotly, DT and
## deSolve. This app uses base shiny + ggplot2.
##
## Run:  shiny::runApp("aps_shiny_app.R")
##       Rscript -e 'shiny::runApp("aps_shiny_app.R", port = 8080)'
##
## Tabs: Patient · PK · Immunology (PD) · Endocrine · Clinical endpoints ·
##       Scenario comparison · Biomarkers · Cohort & calibration · About
## =============================================================================

library(shiny)
library(ggplot2)

.aps_app_dir <- local({
  f <- tryCatch(normalizePath(sys.frame(1)$ofile), error = function(e) NULL)
  if (!is.null(f)) dirname(f) else getwd()
})
if (!exists("aps_run")) {
  options(aps.no_main = TRUE)
  mf <- file.path(.aps_app_dir, "aps_mrgsolve_model.R")
  if (!file.exists(mf)) mf <- "aps_mrgsolve_model.R"
  source(mf, local = FALSE)
}

theme_aps <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", size = 12))
pal <- c("Untreated" = "#B0413E", "Treated" = "#1F6FB2")
long <- function(d, vars, labels = vars, extra = "arm") {
  do.call(rbind, lapply(seq_along(vars), function(i) {
    x <- data.frame(AGE = d$AGE, var = labels[i], value = d[[vars[i]]])
    if (extra %in% names(d)) x[[extra]] <- d[[extra]]
    x }))
}
COMP <- c(DXC = "CMC", DXP = "Hypoparathyroidism", DXA = "Adrenal insufficiency",
          DXT = "Hypothyroidism", DXB = "Type 1 diabetes")

ui <- fluidPage(
  titlePanel("APS-1 / APECED — QSP model v2 (자가면역 다발성 내분비병증 1형)"),
  sidebarLayout(
    sidebarPanel(width = 3,
      h4("Patient"),
      sliderInput("aire", "Residual AIRE function (0 = biallelic null)", 0, 1, 0, 0.05),
      sliderInput("gen", "Overall severity (shared expansion multiplier)", 0.3, 3, 1, 0.05),
      sliderInput("gm", "Mucosal type-1 response (CMC)", 0.1, 5, 1, 0.05),
      sliderInput("gp", "Parathyroid-reactive expansion", 0.1, 5, 1, 0.05),
      sliderInput("ga", "Adrenal-reactive expansion", 0.1, 5, 1, 0.05),
      sliderInput("gt", "Thyroid-reactive expansion", 0.1, 5, 1, 0.05),
      sliderInput("gb", "Beta-cell-reactive expansion", 0.1, 5, 1, 0.05),
      sliderInput("p22", "Anti-IL-22 antibody propensity (0 = none)", 0, 2, 1, 0.05),
      h4("Standard of care on diagnosis"),
      checkboxInput("soc", "Replace each hormone when its deficiency is diagnosed", TRUE),
      selectInput("pthmode", "Hypoparathyroidism therapy",
                  c("Calcitriol + calcium (conventional)" = 0, "rhPTH(1-84) 100 ug/day" = 1,
                    "Palopegteriparatide 18 ug/day" = 2)),
      sliderInput("hc", "Hydrocortisone (mg/day)", 10, 30, 20, 2.5),
      sliderInput("fc", "Fludrocortisone (mg/day)", 0, 0.2, 0.1, 0.025),
      sliderInput("ctr", "Calcitriol (ug/day, conventional)", 0.25, 1.5, 0.5, 0.125),
      sliderInput("casup", "Elemental calcium (mg/day, conventional)", 0, 3000, 1500, 250),
      sliderInput("lt4", "Levothyroxine (ug/kg/day)", 0.8, 2.2, 1.6, 0.1),
      sliderInput("ins", "Insulin (U/kg/day)", 0.2, 1.2, 0.6, 0.05),
      h4("Immunomodulation / antifungal"),
      sliderInput("rx", "Ruxolitinib (mg/day; 20 = 10 mg BID; 0 = none)", 0, 40, 0, 5),
      sliderInput("rx_age", "Ruxolitinib from / to age (y)", 0, 60, c(20, 60), 0.5),
      sliderInput("fl", "Fluconazole (mg/day; 0 = none)", 0, 400, 0, 50),
      sliderInput("fl_age", "Fluconazole from / to age (y)", 0, 60, c(5, 10), 0.5),
      sliderInput("rtx_age", "Rituximab 1 g x2 at age (y; 0 = none)", 0, 50, 0, 0.5),
      sliderInput("horizon", "Follow-up to age (y)", 10, 60, 40, 1)
    ),
    mainPanel(width = 9,
      tabsetPanel(
        tabPanel("Patient",
          fluidRow(column(5, h4("Components and onset ages"), tableOutput("profile")),
                   column(7, plotOutput("p_overview", height = 380))),
          p("Untreated arm: same patient without hormone replacement or immunomodulation.")),
        tabPanel("PK",
          selectInput("pkdrug", "Drug (7 days of discrete dosing in an adult with destroyed adrenal and parathyroid glands)",
                      c("Hydrocortisone 10/5/5 mg" = "hc", "rhPTH(1-84) 100 ug SC daily" = "rhpth",
                        "Palopegteriparatide 18 ug SC daily" = "palo", "Ruxolitinib 10 mg BID" = "rux",
                        "Fluconazole 100 mg daily" = "fluc", "Levothyroxine 112 ug daily" = "lt4",
                        "Rituximab 1 g x2" = "rtx")),
          plotOutput("p_pk", height = 420), tableOutput("pk_tab")),
        tabPanel("Immunology (PD)",
          plotOutput("p_imm", height = 420), plotOutput("p_ifn", height = 280)),
        tabPanel("Endocrine",
          plotOutput("p_glands", height = 300), plotOutput("p_endo", height = 520)),
        tabPanel("Clinical endpoints",
          p("Diagnosis: adrenal insufficiency when daily mean cortisol < 5 ug/dL; hypoparathyroidism when calcium < 8.4 mg/dL; ",
            "hypothyroidism when TSH > 10 mIU/L; type 1 diabetes when HbA1c >= 6.5 %; CMC when oral Candida burden > 0.5."),
          tableOutput("clin_tab"), plotOutput("p_comp", height = 300)),
        tabPanel("Scenario comparison",
          actionButton("run_sc", "Run the 9 reference scenarios (birth to age 40)"),
          plotOutput("p_sc", height = 460), tableOutput("sc_tab")),
        tabPanel("Biomarkers",
          plotOutput("p_bio", height = 420),
          sliderInput("bio_age", "Screening panel at age (y)", 0, 60, 10, 0.5),
          tableOutput("bio_tab")),
        tabPanel("Cohort & calibration",
          p("Runs the full calibration suite (virtual population of 500 patients followed from birth, ~ 20 s)."),
          actionButton("run_cal", "Run calibration"),
          tableOutput("cal_sum"), plotOutput("p_cal", height = 380), tableOutput("cal_tab")),
        tabPanel("About",
          h4("Model"),
          p("44 ODE states in days from birth. Under AIRE deficiency, escaped autoreactive T-cell clones against the adrenal cortex, ",
            "parathyroid, beta cells and thyroid, and a mucosal type-1 (IFN-gamma) response, expand logistically at patient-specific rates. ",
            "Their IFN-gamma-dependent activity destroys each gland (thyroid: also reversible inflammatory hypofunction). ",
            "Cortisol-ACTH feedback with CBG-saturable clearance, renin-aldosterone, PTH-calcium-phosphate-calcitriol with ",
            "PTH-dependent renal calcium handling, thyroid T4-TSH feedback and HbA1c follow. Oral candidiasis grows when IFN-gamma ",
            "barrier damage and IL-22-neutralising autoantibodies make the mucosa susceptible. Drugs: hydrocortisone, fludrocortisone, ",
            "calcitriol + calcium, rhPTH(1-84), palopegteriparatide, levothyroxine, insulin, ruxolitinib, fluconazole, rituximab."),
          p("See README.md, aps_validation_report.md and aps_calibration.csv for sources, checks and limitations. ",
            "Research and teaching use only; not for clinical decisions.")))
    )
  )
)

server <- function(input, output, session) {

  par_r <- reactive({
    p <- c(aps_ref_par(), AIRE = input$aire, GEN = input$gen, GM = input$gm, GP = input$gp, GA = input$ga,
           GT = input$gt, GB = input$gb, P22 = input$p22)
    p
  })
  treat_r <- reactive({
    t <- list(SOC = as.numeric(input$soc), PTHMODE = as.numeric(input$pthmode),
              SOC_HC = input$hc, SOC_FC = input$fc, SOC_CTR = input$ctr, SOC_CA = input$casup,
              SOC_LT4 = input$lt4, SOC_INS = input$ins)
    if (input$rx > 0) t <- c(t, RXD = input$rx, RX_ON = input$rx_age[1] * YR, RX_OFF = input$rx_age[2] * YR)
    if (input$fl > 0) t <- c(t, FLD = input$fl, FL_ON = input$fl_age[1] * YR, FL_OFF = input$fl_age[2] * YR)
    t
  })
  ev_r <- reactive(if (input$rtx_age > 0) aps_rtx(input$rtx_age * YR) else NULL)
  sim_r <- reactive({
    end <- input$horizon * YR
    tr <- aps_run(par = c(par_r(), treat_r()), events = ev_r(), end = end, delta = 30)
    un <- aps_run(par = c(par_r(), SOC = 0), end = end, delta = 30)
    tr$arm <- "Treated"; un$arm <- "Untreated"
    rbind(tr, un)
  })
  tr_r <- reactive({ s <- sim_r(); s[s$arm == "Treated", ] })

  onset_tab <- function(d) {
    e <- d[nrow(d), ]; T <- max(d$time)
    data.frame(Component = unname(COMP),
               `Onset age (y)` = sapply(names(COMP), function(k) if (e[[k]] > 1e-8) sprintf("%.1f", (T - e[[k]]) / YR) else "not by end"),
               check.names = FALSE)
  }
  output$profile <- renderTable({
    d <- tr_r(); e <- d[nrow(d), ]
    rbind(onset_tab(d),
          data.frame(Component = c("Components at end of follow-up", "Anti-IFN-omega (index)", "Anti-IL-22 (index)"),
                     `Onset age (y)` = c(e$NCOMP, sprintf("%.0f", e$AIFN), sprintf("%.0f", e$AI22)), check.names = FALSE))
  })
  output$p_overview <- renderPlot({
    d <- tr_r()
    x <- long(d, c("ADR","PTG","THY","BET","CAN"), c("Adrenal cortex","Parathyroid","Thyroid","Beta cells","Oral Candida burden"))
    ggplot(x, aes(AGE, value, colour = var)) + geom_line(linewidth = 0.9) +
      labs(x = "Age (y)", y = "Fraction of normal / burden", colour = NULL, title = "Gland mass and Candida burden") + theme_aps
  })

  output$p_pk <- renderPlot({
    ini <- aps_adult_state(25)
    reg <- list(HC = 20, FC = 0.1, CTR = 0.5, CASUP = 1500, LT4 = 112, INS = 42)
    dr <- input$pkdrug
    if (dr == "hc") reg$HC <- 0
    if (dr %in% c("rhpth", "palo")) { reg$CTR <- 0; reg$CASUP <- 0 }
    if (dr == "lt4") reg$LT4 <- 0
    days <- if (dr %in% c("rtx")) 180 else if (dr %in% c("lt4", "palo", "fluc")) 28 else 7
    o <- aps_adult_run(ini, reg, days = days, delta = if (days > 30) 1 else 1 / 48, events = aps_pk_events(dr, days))
    v <- switch(dr, hc = c("COR","ACTH"), rhpth = c("PTH","CA"), palo = c("P34","CA"), rux = c("RUXC","IFNG"),
                fluc = c("FLUC","CAN"), lt4 = c("FT4","TSH"), rtx = c("RTXC","BC"))
    lab <- switch(dr, hc = c("Cortisol (ug/dL)","ACTH (pg/mL)"), rhpth = c("Intact PTH (pg/mL)","Calcium (mg/dL)"),
                  palo = c("PTH(1-34), PTH(1-84)-equivalent (pg/mL)","Calcium (mg/dL)"), rux = c("Ruxolitinib (ng/mL)","IFN-gamma activity (% max)"),
                  fluc = c("Fluconazole (mg/L)","Oral Candida burden"), lt4 = c("Free T4 (ng/dL)","TSH (mIU/L)"),
                  rtx = c("Rituximab (mg/L)","B cells (% normal)"))
    o$AGE <- o$time
    x <- long(o, v, lab)
    ggplot(x, aes(AGE, value)) + geom_line(colour = "#1F6FB2", linewidth = 0.8) + facet_wrap(~var, scales = "free_y", ncol = 1) +
      labs(x = "Days", y = NULL) + theme_aps
  })
  output$pk_tab <- renderTable({
    data.frame(Drug = c("Hydrocortisone", "rhPTH(1-84)", "Palopegteriparatide", "Ruxolitinib", "Fluconazole", "Levothyroxine", "Rituximab"),
               Parameters = c("ka 40/day, F 0.96, V 30 L, CBG-saturable CL (13.5 mg/day endogenous at 9 ug/dL)",
                              "SC F 0.53, absorption t1/2 3 h, CL ~ 61 L/h",
                              "prodrug depot t1/2 60 h, PTH(1-34) CL ~ 62 L/h, x2.3 molar equivalence to PTH(1-84)",
                              "F 0.95, V 72 L, t1/2 ~ 3 h, IC50 for IFN-gamma signalling 30 ng/mL (assumption)",
                              "F 0.9, V 0.7 L/kg, t1/2 30 h, kill EC50 1 mg/L",
                              "F 0.75, FT4 t1/2 7 days",
                              "V 5 L, t1/2 20 days; B-cell kill EC50 1 mg/L, repletion t1/2 60 days"))
  })

  output$p_imm <- renderPlot({
    d <- tr_r()
    x <- long(d, c("EM","EP","EA","ET","EB"), c("Mucosal type-1","Parathyroid","Adrenal","Thyroid","Beta cell"))
    ggplot(x, aes(AGE, value, colour = var)) + geom_line(linewidth = 0.9) + scale_y_log10(limits = c(1e-4, 1.2)) +
      labs(x = "Age (y)", y = "Autoreactive effector pool (fraction of maximum, log)", colour = NULL,
           title = "Expansion of escaped autoreactive clones (AIRE deficiency)") + theme_aps
  })
  output$p_ifn <- renderPlot({
    d <- sim_r()
    x <- long(d, c("IFNG","BC","RUXC"), c("IFN-gamma activity (% of maximum)","B cells (% normal)","Ruxolitinib (ng/mL, daily mean)"))
    ggplot(x, aes(AGE, value, colour = arm)) + geom_line(linewidth = 0.8) + facet_wrap(~var, scales = "free_y", nrow = 1) +
      scale_colour_manual(values = pal) + labs(x = "Age (y)", y = NULL, colour = NULL) + theme_aps
  })

  output$p_glands <- renderPlot({
    d <- sim_r()
    x <- long(d, c("ADR","PTG","THY","BET"), c("Adrenal cortex","Parathyroid","Thyroid","Beta cells"))
    ggplot(x, aes(AGE, value, colour = arm)) + geom_line(linewidth = 0.8) + facet_wrap(~var, nrow = 1) +
      scale_colour_manual(values = pal) + labs(x = "Age (y)", y = "Fraction of normal", colour = NULL) + theme_aps
  })
  output$p_endo <- renderPlot({
    d <- sim_r()
    v <- c("COR","ACTH","REN","CA","PTH","PHO","UCA24","D3","FT4","TSH","HBA")
    lab <- c("Cortisol (ug/dL)","ACTH (pg/mL)","Renin activity (ng/mL/h)","Calcium (mg/dL)","Intact PTH (pg/mL)",
             "Phosphate (mg/dL)","Urine calcium (mg/day)","1,25(OH)2D (pg/mL)","Free T4 (ng/dL)","TSH (mIU/L)","HbA1c (%)")
    x <- long(d, v, lab); x$var <- factor(x$var, levels = lab)
    ggplot(x, aes(AGE, value, colour = arm)) + geom_line(linewidth = 0.7) + facet_wrap(~var, scales = "free_y", ncol = 4) +
      scale_colour_manual(values = pal) + labs(x = "Age (y)", y = NULL, colour = NULL) + theme_aps
  })

  output$clin_tab <- renderTable({
    s <- sim_r()
    a <- onset_tab(s[s$arm == "Treated", ]); b <- onset_tab(s[s$arm == "Untreated", ])
    e1 <- s[s$arm == "Treated", ]; e1 <- e1[nrow(e1), ]; e2 <- s[s$arm == "Untreated", ]; e2 <- e2[nrow(e2), ]
    out <- data.frame(Endpoint = a$Component, Treated = a$`Onset age (y)`, Untreated = b$`Onset age (y)`)
    rbind(out, data.frame(Endpoint = c("Cortisol at end (ug/dL)", "Calcium at end (mg/dL)", "Urine calcium (mg/day)",
                                       "TSH at end (mIU/L)", "HbA1c at end (%)", "Oral candidiasis active"),
                          Treated = c(sprintf("%.1f", e1$COR), sprintf("%.2f", e1$CA), sprintf("%.0f", e1$UCA24), sprintf("%.2f", e1$TSH), sprintf("%.2f", e1$HBA), ifelse(e1$CMC == 1, "yes", "no")),
                          Untreated = c(sprintf("%.1f", e2$COR), sprintf("%.2f", e2$CA), sprintf("%.0f", e2$UCA24), sprintf("%.2f", e2$TSH), sprintf("%.2f", e2$HBA), ifelse(e2$CMC == 1, "yes", "no"))))
  })
  output$p_comp <- renderPlot({
    d <- sim_r()
    ggplot(d, aes(AGE, NCOMP, colour = arm)) + geom_step(linewidth = 0.9) + scale_colour_manual(values = pal) +
      labs(x = "Age (y)", y = "Active / diagnosed components (of 5)", colour = NULL) + theme_aps
  })

  sc <- eventReactive(input$run_sc, aps_scenarios(end = 40 * YR, delta = 60))
  output$p_sc <- renderPlot({
    s <- sc(); s$AGE <- s$time / YR
    x <- long(s, c("ADR","PTG","CA","COR","CAN","NCOMP"), c("Adrenal cortex","Parathyroid","Calcium (mg/dL)","Cortisol (ug/dL)","Oral Candida burden","Components"), extra = "scenario")
    ggplot(x, aes(AGE, value, colour = scenario)) + geom_line(linewidth = 0.7) + facet_wrap(~var, scales = "free_y", ncol = 3) +
      labs(x = "Age (y)", y = NULL, colour = NULL) + theme_aps + guides(colour = guide_legend(nrow = 3))
  })
  output$sc_tab <- renderTable(aps_scenario_summary(sc())[, c("scenario","label","CMC_onset_y","HPT_onset_y","PAI_onset_y",
                                                               "components_age40","cortisol_40","Ca_40","uCa_40","phos_40","TSH_40","HbA1c_40")])

  output$p_bio <- renderPlot({
    d <- tr_r()
    x <- long(d, c("AIFN","AI22","ANL","A21","AGD","ATPO"), c("Anti-IFN-omega","Anti-IL-22","Anti-NALP5","Anti-21-hydroxylase","Anti-GAD65","Anti-TPO"))
    ggplot(x, aes(AGE, value, colour = var)) + geom_line(linewidth = 0.9) + geom_hline(yintercept = 10, linetype = 2, colour = "grey50") +
      labs(x = "Age (y)", y = "Autoantibody index (positive > 10)", colour = NULL, title = "Autoantibodies") + theme_aps
  })
  output$bio_tab <- renderTable({
    d <- tr_r(); r <- d[which.min(abs(d$AGE - input$bio_age)), ]
    pos <- function(v) ifelse(v > 10, "positive", "negative")
    data.frame(Marker = c("Anti-IFN-omega", "Anti-IL-22", "Anti-NALP5", "Anti-21-hydroxylase", "Anti-GAD65", "Anti-TPO",
                          "Cortisol (ug/dL)", "ACTH (pg/mL)", "Renin (ng/mL/h)", "Calcium (mg/dL)", "PTH (pg/mL)", "Phosphate (mg/dL)",
                          "TSH (mIU/L)", "Free T4 (ng/dL)", "HbA1c (%)"),
               Value = c(sprintf("%.0f (%s)", r$AIFN, pos(r$AIFN)), sprintf("%.0f (%s)", r$AI22, pos(r$AI22)),
                         sprintf("%.0f (%s)", r$ANL, pos(r$ANL)), sprintf("%.0f (%s)", r$A21, pos(r$A21)),
                         sprintf("%.0f (%s)", r$AGD, pos(r$AGD)), sprintf("%.0f (%s)", r$ATPO, pos(r$ATPO)),
                         sprintf("%.1f", r$COR), sprintf("%.0f", r$ACTH), sprintf("%.2f", r$REN), sprintf("%.2f", r$CA), sprintf("%.1f", r$PTH),
                         sprintf("%.2f", r$PHO), sprintf("%.2f", r$TSH), sprintf("%.2f", r$FT4), sprintf("%.2f", r$HBA)),
               Meaning = c("APS-1 screening marker (~ 97 %)", "CMC susceptibility", "Hypoparathyroidism (~ half)", "Adrenal insufficiency risk",
                           "Mainly intestinal dysfunction in APS-1", "Thyroiditis", "< 5 = adrenal insufficiency", "> 46 = compensated or overt failure",
                           "raised = mineralocorticoid deficiency", "< 8.4 = hypoparathyroidism", "inappropriately low = hypoparathyroidism",
                           "> 4.5 = hypoparathyroidism", "> 10 = overt hypothyroidism", "0.9-1.7 normal", ">= 6.5 = diabetes"))
  })

  cal <- eventReactive(input$run_cal, { v <- aps_validate(write = FALSE); list(checks = v, onsets = attr(v, "onsets")) })
  output$cal_sum <- renderTable({
    v <- cal()$checks
    s <- aggregate(pass ~ type, v, function(x) sprintf("%d/%d", sum(x), length(x)))
    rbind(s, data.frame(type = "all", pass = sprintf("%d/%d", sum(v$pass), nrow(v))))
  })
  output$p_cal <- renderPlot({
    on <- cal()$onsets
    ages <- seq(0, 40, 0.5)
    x <- do.call(rbind, lapply(c("CMC","HPT","PAI","HYPOT","T1D"), function(k)
      data.frame(age = ages, comp = k, inc = sapply(ages, function(a) mean(on[[k]] <= a) * 100))))
    obs <- data.frame(comp = c("CMC","HPT","PAI","HYPOT","T1D"), age = 40, inc = c(77, 73, 63, 19, 8))
    ggplot(x, aes(age, inc, colour = comp)) + geom_line(linewidth = 1) +
      geom_point(data = obs, shape = 4, size = 3, stroke = 1.3) +
      labs(x = "Age (y)", y = "Cumulative incidence (%)", colour = NULL,
           title = "Virtual cohort (n = 500); crosses: Bruserud 2016 prevalence at end of follow-up") + theme_aps
  })
  output$cal_tab <- renderTable(cal()$checks[, c("id","type","target","source","model","low","high","unit","pass")])
}

shinyApp(ui, server)
