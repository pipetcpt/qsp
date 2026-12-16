## =============================================================================
## Congenital Adrenal Hyperplasia (21-hydroxylase deficiency) QSP dashboard
## 선천성 부신증식증 QSP 모델 인터랙티브 대시보드
##
##   library(shiny); shiny::runApp("cah_shiny_app.R")
##
## The app LOADS cah_mrgsolve_model.R from the same directory with mread() and
## uses the helper functions in that file's $ENV block.  Version 1 of this app
## carried a second, different and much smaller model pasted into the app file
## itself, so nothing the dashboard showed came from the published model.
##
## Tabs (8):
##   1. 환자 프로파일        genotype -> phenotype, steady state, targets
##   2. 약물 PK              cortisol / prednisolone / dexamethasone /
##                           fludrocortisone / CRF1 antagonist concentrations
##   3. 스테로이드 바이오마커 17-OHP, androstenedione, ACTH, cortisol over 24 h
##   4. 염손실 축            aldosterone, renin, potassium, ECF deficit, crisis
##   5. 임상 엔드포인트      growth, bone age, BMD, glucocorticoid exposure
##   6. 시나리오 비교        seven treatment strategies side by side
##   7. 용량 감량 (CAHtalyst) glucocorticoid dose vs androstenedione control
##   8. 가상 집단            virtual population and the CAHtalyst week-4 endpoint
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)
library(dplyr)
library(tidyr)

## Korean labels below are written as \uXXXX escapes.  R reads a source file in
## the session's native encoding, so in the C/POSIX locale that most containers
## default to, literal Korean bytes would be stored unflagged and Shiny would
## render them as <U+C8FC>.  Escapes are locale-proof.  (A non-ASCII string
## used as an ARGUMENT TAG inside c() is stored unflagged even when escaped,
## so every such list is built with setNames() instead.)
if (!grepl("UTF-8", Sys.getlocale("LC_CTYPE"), fixed = TRUE)) {
  for (lc in c("C.UTF-8", "en_US.UTF-8", "ko_KR.UTF-8")) {
    if (!inherits(try(Sys.setlocale("LC_CTYPE", lc), silent = TRUE), "try-error") &&
        grepl("UTF-8", Sys.getlocale("LC_CTYPE"), fixed = TRUE)) break
  }
}

MODEL_FILE <- "cah_mrgsolve_model.R"
APP_DIR <- tryCatch({
  d <- dirname(sys.frame(1)$ofile)
  if (is.null(d) || !nzchar(d)) getwd() else d
}, error = function(e) getwd())
if (!file.exists(file.path(APP_DIR, MODEL_FILE)) && file.exists(MODEL_FILE))
  APP_DIR <- getwd()

mod <- mrgsolve::mread(file.path(APP_DIR, MODEL_FILE))
E   <- mod@envir
DAY <- 24

## ---------------------------------------------------------------------------
## labels
## ---------------------------------------------------------------------------
L <- list(
  title     = "선천성 부신증식증 (CAH) QSP 모델",
  subtitle  = "21-hydroxylase deficiency (21-OHD)",
  pheno     = "표현형 (CYP21A2 잔존 활성)",
  sex       = "성별",
  male      = "남성", female = "여성",
  age       = "나이 (세)",
  salt      = "염분 섭취 (1 = 정상)",
  gc        = "글루코코르티코이드",
  gcdose    = "일일 용량",
  fc        = "Fludrocortisone (mcg/일)",
  crf       = "CRF1 길항제",
  crfdose   = "1회 용량 (mg)",
  days      = "시뮬레이션 기간 (일)",
  run       = "시뮬레이션 실행",
  t1 = "1. 환자 프로파일",
  t2 = "2. 약물 PK",
  t3 = "3. 스테로이드 바이오마커",
  t4 = "4. 염손실 축",
  t5 = "5. 임상 엔드포인트",
  t6 = "6. 시나리오 비교",
  t7 = "7. 용량 감량 (CAHtalyst)",
  t8 = "8. 가상 집단")

PHENO_CHOICES <- setNames(
  c("normal", "NC", "SV", "SW"),
  c("정상 (f21 = 1.0)",
    "비전형 NC (f21 = 0.30)",
    "단순 남성화 SV (f21 = 0.02)",
    "염손실형 SW (f21 = 0.001)"))

GC_CHOICES <- setNames(
  c("hydrocortisone", "prednisolone", "dexamethasone", "none"),
  c("Hydrocortisone (TID)", "Prednisolone (BID)", "Dexamethasone (QD)",
    "무치료"))

CRF_CHOICES <- setNames(
  c("none", "crinecerfont", "tildacerfont"),
  c("없음", "Crinecerfont (BID)", "Tildacerfont (QD)"))

theme_cah <- function() {
  theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          legend.position = "bottom",
          plot.title = element_text(face = "bold", size = 12))
}

## ---------------------------------------------------------------------------
## UI
## ---------------------------------------------------------------------------
ui <- fluidPage(
  tags$head(tags$meta(charset = "utf-8")),
  titlePanel(L$title),
  tags$p(L$subtitle),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      selectInput("pheno", L$pheno, choices = PHENO_CHOICES, selected = "SW"),
      radioButtons("sex", L$sex, choices = setNames(c(1, 0), c(L$male, L$female)),
                   selected = 1, inline = TRUE),
      sliderInput("age", L$age, min = 2, max = 50, value = 25, step = 1),
      hr(),
      selectInput("gc", L$gc, choices = GC_CHOICES, selected = "hydrocortisone"),
      sliderInput("gcdose", L$gcdose, min = 0, max = 40, value = 20, step = 1),
      helpText("mg/day: hydrocortisone 10-40, prednisolone 2-10, dexamethasone 0.1-1"),
      sliderInput("fcdose", L$fc, min = 0, max = 300, value = 100, step = 25),
      hr(),
      selectInput("crf", L$crf, choices = CRF_CHOICES, selected = "none"),
      sliderInput("crfdose", L$crfdose, min = 0, max = 400, value = 100, step = 25),
      sliderInput("salt", L$salt, min = 0.5, max = 3, value = 1, step = 0.25),
      hr(),
      sliderInput("days", L$days, min = 14, max = 180, value = 60, step = 7),
      actionButton("run", L$run, class = "btn-primary")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel(L$t1, br(), verbatimTextOutput("profile"),
                 tableOutput("pheno_tab"), plotOutput("pheno_plot", height = "330px")),
        tabPanel(L$t2, br(), plotOutput("pk_plot", height = "420px"),
                 tableOutput("pk_tab")),
        tabPanel(L$t3, br(), plotOutput("bio_plot", height = "470px"),
                 tableOutput("bio_tab")),
        tabPanel(L$t4, br(), plotOutput("salt_plot", height = "420px"),
                 tableOutput("salt_tab")),
        tabPanel(L$t5, br(), plotOutput("growth_plot", height = "380px"),
                 tableOutput("growth_tab")),
        tabPanel(L$t6, br(), tableOutput("scen_tab"),
                 plotOutput("scen_plot", height = "360px")),
        tabPanel(L$t7, br(), plotOutput("dose_plot", height = "380px"),
                 tableOutput("dose_tab")),
        tabPanel(L$t8, br(), tableOutput("vpop_tab"),
                 plotOutput("vpop_plot", height = "360px"))
      )
    )
  )
)

## ---------------------------------------------------------------------------
## server
## ---------------------------------------------------------------------------
server <- function(input, output, session) {

  ## steady-state model for the chosen genotype -----------------------------
  base_mod <- reactive({
    m <- E$cah_steady(mod, pheno = input$pheno, SEX = as.numeric(input$sex))
    mrgsolve::param(m, AGE = input$age, SALT = input$salt)
  })

  ## event table for the chosen regimen -------------------------------------
  regimen <- reactive({
    nd <- input$days + 2
    ev_gc <- switch(input$gc,
      hydrocortisone = if (input$gcdose > 0) E$ev_HC(input$gcdose, days = nd),
      prednisolone   = if (input$gcdose > 0) E$ev_PRED(input$gcdose, days = nd),
      dexamethasone  = if (input$gcdose > 0) E$ev_DEX(input$gcdose, days = nd),
      none           = NULL)
    ev_fc <- if (input$fcdose > 0) E$ev_FC(input$fcdose, days = nd) else NULL
    ev_cr <- switch(input$crf,
      crinecerfont = if (input$crfdose > 0) E$ev_CRINE(input$crfdose, days = nd),
      tildacerfont = if (input$crfdose > 0) E$ev_TILD(input$crfdose, days = nd),
      none         = NULL)
    E$comb_ev(ev_gc, ev_fc, ev_cr)
  })

  out <- eventReactive(input$run, {
    E$sim(base_mod(), events = regimen(), days = input$days, delta = 0.5)
  }, ignoreNULL = FALSE)

  last_day <- reactive({
    d <- out()
    d[d$time >= max(d$time) - DAY, ]
  })

  ## --- tab 1 ---------------------------------------------------------------
  output$profile <- renderText({
    d <- out(); ld <- last_day()
    f21 <- E$PHENOTYPE[[input$pheno]]$f21
    paste0(
      "CYP21A2 residual activity (f21) : ", format(f21, scientific = FALSE), "\n",
      "Phenotype                       : ", E$PHENOTYPE[[input$pheno]]$label, "\n",
      "Morning (06:30) 17-OHP          : ", sprintf("%.1f nmol/L  (%.0f ng/dL)",
          E$morning(d, "OHP_nmol"), E$morning(d, "OHP_ngdL")), "\n",
      "Morning androstenedione         : ", sprintf("%.1f nmol/L  (%.0f ng/dL)",
          E$morning(d, "A4_nmol"), E$morning(d, "A4_ngdL")), "\n",
      "Morning ACTH                    : ", sprintf("%.0f pg/mL", E$morning(d, "ACTH_pgmL")), "\n",
      "24 h mean cortisol              : ", sprintf("%.0f nmol/L", mean(ld$cortisol)), "\n",
      "Glucocorticoid exposure index   : ", sprintf("%.2f  (1.0 = physiological)",
          E$tail_mean(d, "GC_index", 3)), "\n",
      "Aldosterone / PRA / K+          : ", sprintf("%.0f pmol/L  /  %.2f ng/mL/h  /  %.2f mmol/L",
          mean(ld$aldo_pmol), mean(ld$PRA_ngmLh), mean(ld$K_mmol)), "\n",
      "Adrenal capacity (1 = normal)   : ", sprintf("%.2f", mean(ld$adrenal_cap)), "\n",
      "Hours flagged as adrenal crisis : ", sum(d$crisis > 0) * 0.5)
  })

  output$pheno_tab <- renderTable({
    d <- out(); ld <- last_day()
    data.frame(
      target = c("17-OHP (nmol/L)", "androstenedione (ng/dL)", "ACTH (pg/mL)",
                 "PRA (ng/mL/h)", "potassium (mmol/L)"),
      model = c(E$morning(d, "OHP_nmol"), E$morning(d, "A4_ngdL"),
                E$morning(d, "ACTH_pgmL"), mean(ld$PRA_ngmLh), mean(ld$K_mmol)),
      treatment_goal = c("12-36 (not fully normal)", "< 250 or <= 120% baseline",
                         "no target", "0.5-3", "3.5-5.0"))
  }, digits = 2)

  output$pheno_plot <- renderPlot({
    ld <- last_day()
    df <- data.frame(hour = ld$time %% 24,
                     ACTH = ld$ACTH_pgmL / max(ld$ACTH_pgmL, na.rm = TRUE),
                     cortisol = ld$cortisol / max(ld$cortisol, na.rm = TRUE),
                     `17-OHP` = ld$OHP_nmol / max(ld$OHP_nmol, na.rm = TRUE),
                     check.names = FALSE) |>
      pivot_longer(-hour, names_to = "series", values_to = "value")
    ggplot(df, aes(hour, value, colour = series)) +
      geom_line(linewidth = 0.9) +
      scale_x_continuous(breaks = seq(0, 24, 4)) +
      labs(title = "Last simulated day, each series scaled to its own maximum",
           x = "clock hour", y = "relative") + theme_cah()
  })

  ## --- tab 2 ---------------------------------------------------------------
  output$pk_plot <- renderPlot({
    ld <- last_day()
    df <- data.frame(hour = ld$time %% 24,
                     `cortisol (nmol/L)` = ld$cortisol,
                     `free cortisol (nmol/L)` = ld$free_cort,
                     `prednisolone (ng/mL)` = ld$pred_ngmL,
                     `dexamethasone (ng/mL)` = ld$dex_ngmL,
                     `fludrocortisone (ng/mL)` = ld$fc_ngmL,
                     `crinecerfont (ng/mL)` = ld$crine_ngmL,
                     `tildacerfont (ng/mL)` = ld$tilda_ngmL,
                     check.names = FALSE) |>
      pivot_longer(-hour, names_to = "series", values_to = "value")
    df <- df[ave(df$value, df$series, FUN = function(x) max(abs(x))) > 1e-8, ]
    ggplot(df, aes(hour, value, colour = series)) +
      geom_line(linewidth = 0.9) + facet_wrap(~series, scales = "free_y") +
      scale_x_continuous(breaks = seq(0, 24, 6)) +
      labs(title = "Drug concentrations over the last simulated day",
           x = "clock hour", y = NULL) +
      theme_cah() + theme(legend.position = "none")
  })

  output$pk_tab <- renderTable({
    ld <- last_day()
    data.frame(
      analyte = c("total cortisol", "free cortisol", "prednisolone",
                  "dexamethasone", "fludrocortisone", "crinecerfont",
                  "tildacerfont"),
      peak = c(max(ld$cortisol), max(ld$free_cort), max(ld$pred_ngmL),
               max(ld$dex_ngmL), max(ld$fc_ngmL), max(ld$crine_ngmL),
               max(ld$tilda_ngmL)),
      trough = c(min(ld$cortisol), min(ld$free_cort), min(ld$pred_ngmL),
                 min(ld$dex_ngmL), min(ld$fc_ngmL), min(ld$crine_ngmL),
                 min(ld$tilda_ngmL)),
      unit = c("nmol/L", "nmol/L", rep("ng/mL", 5)))
  }, digits = 2)

  ## --- tab 3 ---------------------------------------------------------------
  output$bio_plot <- renderPlot({
    d <- out()
    df <- data.frame(day = d$time / 24,
                     `17-OHP (nmol/L)` = d$OHP_nmol,
                     `androstenedione (ng/dL)` = d$A4_ngdL,
                     `11-ketotestosterone (nmol/L)` = d$KT11_nmol,
                     `testosterone (nmol/L)` = d$T_nmol,
                     `ACTH (pg/mL)` = d$ACTH_pgmL,
                     `cortisol (nmol/L)` = d$cortisol,
                     check.names = FALSE) |>
      pivot_longer(-day, names_to = "series", values_to = "value")
    ggplot(df, aes(day, value)) + geom_line(colour = "#2171B5", linewidth = 0.7) +
      facet_wrap(~series, scales = "free_y") +
      labs(title = "Steroid biomarkers over the whole simulation",
           x = "day", y = NULL) + theme_cah()
  })

  output$bio_tab <- renderTable({
    d <- out()
    data.frame(
      biomarker = c("17-OHP (nmol/L)", "androstenedione (ng/dL)",
                    "11-ketotestosterone (nmol/L)", "testosterone (ng/dL)",
                    "DHEAS (umol/L)", "A4 / T ratio"),
      morning = c(E$morning(d, "OHP_nmol"), E$morning(d, "A4_ngdL"),
                  E$morning(d, "KT11_nmol"), E$morning(d, "T_ngdL"),
                  E$morning(d, "DHEAS_umol"), E$morning(d, "A4_T_ratio")),
      daily_mean = c(E$tail_mean(d, "OHP_nmol", 1), E$tail_mean(d, "A4_ngdL", 1),
                     E$tail_mean(d, "KT11_nmol", 1), E$tail_mean(d, "T_ngdL", 1),
                     E$tail_mean(d, "DHEAS_umol", 1), E$tail_mean(d, "A4_T_ratio", 1)))
  }, digits = 2)

  ## --- tab 4 ---------------------------------------------------------------
  output$salt_plot <- renderPlot({
    d <- out()
    df <- data.frame(day = d$time / 24,
                     `aldosterone (pmol/L)` = d$aldo_pmol,
                     `plasma renin activity` = d$PRA_ngmLh,
                     `potassium (mmol/L)` = d$K_mmol,
                     `ECF deficit (%)` = d$ECF_deficit,
                     check.names = FALSE) |>
      pivot_longer(-day, names_to = "series", values_to = "value")
    ggplot(df, aes(day, value)) + geom_line(colour = "#CB181D", linewidth = 0.8) +
      facet_wrap(~series, scales = "free_y") +
      labs(title = "Mineralocorticoid axis and volume state",
           x = "day", y = NULL) + theme_cah()
  })

  output$salt_tab <- renderTable({
    ld <- last_day(); d <- out()
    data.frame(
      variable = c("aldosterone (pmol/L)", "PRA (ng/mL/h)", "potassium (mmol/L)",
                   "ECF deficit (%)", "crisis hours"),
      value = c(mean(ld$aldo_pmol), mean(ld$PRA_ngmLh), mean(ld$K_mmol),
                mean(ld$ECF_deficit), sum(d$crisis > 0) * 0.5),
      normal = c("100-400", "0.5-3", "3.5-5.0", "0", "0"))
  }, digits = 2)

  ## --- tab 5 ---------------------------------------------------------------
  growth_run <- eventReactive(input$run, {
    nd <- 14 * 365
    m <- mrgsolve::param(E$cah_steady(mod, pheno = input$pheno,
                                      SEX = as.numeric(input$sex)),
                         AGE = 4, BSA = 1.0, SALT = input$salt)
    doses <- c(8, 11, 13, 15, 18, 25)
    do.call(rbind, lapply(doses, function(mgm2) {
      ev <- E$comb_ev(E$ev_HC(mgm2, days = nd), E$ev_FC(100, days = nd),
                      if (input$crf == "crinecerfont" && input$crfdose > 0)
                        E$ev_CRINE(input$crfdose, days = nd) else NULL)
      d <- E$sim(m, events = ev, days = 14 * 365, delta = 24 * 14)
      data.frame(HC_mgm2 = mgm2, GC_index = E$tail_mean(d, "GC_index", 60),
                 bone_age_advance = d$boneage_adv[nrow(d)],
                 height_SDS = d$height_sds[nrow(d)],
                 BMD_Z = d$BMD_Z[nrow(d)])
    }))
  }, ignoreNULL = FALSE)

  output$growth_plot <- renderPlot({
    g <- growth_run()
    ggplot(g, aes(HC_mgm2, height_SDS)) +
      geom_line(colour = "#238B45", linewidth = 1) + geom_point(size = 2.5) +
      geom_hline(yintercept = c(-1.0, -1.4), linetype = "dashed", colour = "grey50") +
      annotate("text", x = min(g$HC_mgm2), y = -1.2, hjust = 0, size = 3.4,
               colour = "grey35", label = "observed adult height in classic CAH") +
      labs(title = "Final height from age 4 to 18: too little and too much glucocorticoid both cost height",
           x = "hydrocortisone dose (mg/m2/day)", y = "height SDS at 18 y") +
      theme_cah()
  })

  output$growth_tab <- renderTable(growth_run(), digits = 3)

  ## --- tab 6 ---------------------------------------------------------------
  scen <- eventReactive(input$run, {
    nd <- input$days + 2
    m <- base_mod()
    fc <- E$ev_FC(100, days = nd)
    lst <- list(
      "untreated" = NULL,
      "HC 20 mg/d + FC" = E$comb_ev(E$ev_HC(20, days = nd), fc),
      "HC 30 mg/d + FC" = E$comb_ev(E$ev_HC(30, days = nd), fc),
      "prednisolone 5 mg/d + FC" = E$comb_ev(E$ev_PRED(5, days = nd), fc),
      "dexamethasone 0.5 mg/d + FC" = E$comb_ev(E$ev_DEX(0.5, days = nd), fc),
      "crinecerfont 100 BID + HC 13 + FC" =
        E$comb_ev(E$ev_CRINE(100, days = nd), E$ev_HC(13, days = nd), fc),
      "tildacerfont 400 QD + HC 13 + FC" =
        E$comb_ev(E$ev_TILD(400, days = nd), E$ev_HC(13, days = nd), fc))
    do.call(rbind, lapply(names(lst), function(nm) {
      d <- E$sim(m, events = lst[[nm]], days = input$days, delta = 1)
      data.frame(scenario = nm, OHP_nmol = E$morning(d, "OHP_nmol"),
                 A4_ngdL = E$morning(d, "A4_ngdL"),
                 ACTH_pgmL = E$morning(d, "ACTH_pgmL"),
                 GC_index = E$tail_mean(d, "GC_index", 3),
                 PRA = E$tail_mean(d, "PRA_ngmLh", 3),
                 K = E$tail_mean(d, "K_mmol", 3))
    }))
  }, ignoreNULL = FALSE)

  output$scen_tab <- renderTable(scen(), digits = 2)

  output$scen_plot <- renderPlot({
    s <- scen()
    s$scenario <- factor(s$scenario, levels = rev(s$scenario))
    ggplot(s, aes(A4_ngdL, scenario)) +
      geom_col(fill = "#2171B5") +
      geom_vline(xintercept = 250, linetype = "dashed", colour = "#CB181D") +
      annotate("text", x = 250, y = 0.7, label = " control threshold",
               hjust = 0, size = 3.4, colour = "#CB181D") +
      labs(title = "Morning androstenedione by treatment strategy",
           x = "androstenedione (ng/dL)", y = NULL) + theme_cah()
  })

  ## --- tab 7 ---------------------------------------------------------------
  dose_run <- eventReactive(input$run, {
    E$cah_dose_reduction(mod)
  }, ignoreNULL = FALSE)

  output$dose_tab <- renderTable(dose_run(), digits = 3)

  output$dose_plot <- renderPlot({
    t <- dose_run()
    df <- data.frame(HC_mgm2 = rep(t$HC_mgm2, 2),
                     A4 = c(t$A4_ngdL_noDrug, t$A4_ngdL_crine),
                     arm = rep(c("glucocorticoid alone", "+ crinecerfont 100 mg BID"),
                               each = nrow(t)))
    ggplot(df, aes(HC_mgm2, A4, colour = arm)) +
      geom_line(linewidth = 1) + geom_point(size = 2) +
      geom_hline(yintercept = 250, linetype = "dashed", colour = "grey40") +
      labs(title = "How low can the glucocorticoid dose go while androstenedione stays controlled?",
           x = "hydrocortisone (mg/m2/day)", y = "androstenedione (ng/dL)") +
      theme_cah()
  })

  ## --- tab 8 ---------------------------------------------------------------
  vpop_run <- eventReactive(input$run, {
    E$cah_vpop(mod, n = 24, quiet = TRUE)
  }, ignoreNULL = FALSE)

  output$vpop_tab <- renderTable({
    v <- vpop_run()
    v$observed_base <- 620
    v$observed_change <- c(45.5, -299)[seq_len(nrow(v))]
    v
  }, digits = 1)

  output$vpop_plot <- renderPlot({
    p <- attr(vpop_run(), "patients")
    df <- data.frame(base = rep(p$base_ngdL, 2),
                     week4 = c(p$placebo, p$crinecerfont),
                     arm = rep(c("placebo", "crinecerfont"), each = nrow(p)))
    ggplot(df, aes(base, week4, colour = arm)) +
      geom_abline(slope = 1, intercept = 0, colour = "grey70") +
      geom_point(size = 2, alpha = 0.8) +
      labs(title = "Virtual CAHtalyst Adult: week-4 androstenedione against baseline",
           x = "baseline (ng/dL)", y = "week 4 (ng/dL)") + theme_cah()
  })
}

shinyApp(ui, server)
