###############################################################################
# Chronic Pyelonephritis / Reflux Nephropathy (CPN) — Shiny dashboard (v2)
# 만성 신우신염 · 역류성 신병증 인터랙티브 QSP 대시보드
#
# Run from this directory:   Rscript -e "shiny::runApp('cpn_shiny_app.R')"
#
# Tabs: ① 환자 프로파일 ② 항생제 PK ③ 세균 동태 ④ 신기능·반흔
#       ⑤ 시나리오 비교 ⑥ 바이오마커 ⑦ 참고문헌
#
# v2 note: v1 of this app carried its own inline copy of the ODE system, which
# drifted from the analysis script and shared all of its defects.  This version
# sources `cpn_model_code.R`, so the app and the analysis script are guaranteed
# to run the same equations.
###############################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(DT)
})

source("cpn_model_code.R")

MOD_FULL <- cpn_model()
MOD      <- zero_re(MOD_FULL)   # deterministic for the single-patient tabs

THEME <- theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        legend.text = element_text(size = 9),
        strip.background = element_rect(fill = "#eef3f8"),
        panel.grid.minor = element_blank())

REGIMENS <- c("No antibiotic"                        = "none",
              "Ciprofloxacin 500 mg BID"             = "cip",
              "TMP-SMX 160/800 mg BID"               = "tmp",
              "Nitrofurantoin 100 mg QD (treatment)" = "nit")

# --------------------------------------------------------------------------- #
# Simulation driver shared by every tab
# --------------------------------------------------------------------------- #
simulate <- function(regimen, ndays, start_day, ppx, ppx_dose, reinfect_every,
                     vur, gfr0, scar0, mic_cip, res_cip, res_tmp,
                     horizon_days, delta = 6, mod = MOD) {
  pars <- list(VUR = vur, GFR0 = gfr0, SCAR0 = scar0 / 100,
               MIC_CIP = mic_cip, RES_CIP = res_cip, RES_TMP = res_tmp,
               ON_CIP = 0, ON_TMP = 0, ON_NIT = 0)
  evs <- list()

  if (regimen == "cip") { pars$ON_CIP <- 1
    evs <- c(evs, list(ev_cipro(500, ndays, start_day))) }
  if (regimen == "tmp") { pars$ON_TMP <- 1
    evs <- c(evs, list(ev_tmp(160, ndays, start_day))) }
  if (regimen == "nit") { pars$ON_NIT <- 1
    evs <- c(evs, list(ev_nitro(100, ndays, start_day))) }

  if (ppx) { pars$ON_NIT <- 1
    evs <- c(evs, list(ev_nitro(ppx_dose, horizon_days,
                                start_day = start_day + ndays))) }

  if (reinfect_every > 0) {
    d <- seq(reinfect_every, horizon_days, by = reinfect_every)
    if (length(d)) evs <- c(evs, list(ev_reinfect(d, 1e2)))
  }

  m <- param(mod, pars)
  out <- if (length(evs)) {
    mrgsim(m, events = Reduce(c, evs), end = horizon_days * 24, delta = delta)
  } else {
    mrgsim(m, end = horizon_days * 24, delta = delta)
  }
  as.data.frame(out) |> mutate(Day = time / 24)
}

###############################################################################
# UI
###############################################################################
ui <- fluidPage(
  titlePanel("만성 신우신염 QSP 모델 · Chronic Pyelonephritis QSP Model (v2)"),
  tags$p(style = "color:#555;margin-top:-8px;",
         "23-compartment mrgsolve model of uropathogenic E. coli infection, ",
         "vesicoureteric reflux, post-pyelonephritic scarring and antibiotic PK/PD."),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("환자 · Patient"),
      sliderInput("vur",   "VUR 등급 · Reflux grade", 0, 5, 3, step = 1),
      sliderInput("gfr0",  "기저 GFR · Baseline GFR (mL/min/1.73m²)",
                  40, 130, 100, step = 5),
      sliderInput("scar0", "기존 반흔 · Pre-existing scar (%)", 0, 60, 0, step = 5),
      hr(),
      h4("균주 · Organism"),
      sliderInput("mic", "Ciprofloxacin MIC (mg/L)", 0.008, 0.5, 0.03, step = 0.004),
      sliderInput("rescip", "Cipro 내성 배수 · MIC multiplier", 1, 64, 1, step = 1),
      sliderInput("restmp", "TMP 내성 배수 · MIC multiplier", 1, 64, 1, step = 1),
      hr(),
      h4("치료 · Treatment"),
      selectInput("regimen", "항생제 · Regimen", REGIMENS, selected = "cip"),
      sliderInput("ndays", "치료 기간 · Duration (days)", 0, 28, 14, step = 1),
      sliderInput("startday", "치료 지연 · Delay to start (days)", 0, 14, 0, step = 1),
      checkboxInput("ppx", "이후 nitrofurantoin 예방요법 · then prophylaxis", FALSE),
      conditionalPanel("input.ppx",
        sliderInput("ppxdose", "예방 용량 · Prophylaxis dose (mg nocte)",
                    25, 100, 50, step = 25)),
      sliderInput("reinf", "재노출 간격 · Re-exposure every (days, 0 = none)",
                  0, 180, 0, step = 30),
      sliderInput("horizon", "관찰 기간 · Horizon (days)", 90, 1825, 730, step = 30)
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        type = "tabs",
        tabPanel("① 환자 프로파일",
                 br(), htmlOutput("profile"), hr(),
                 h4("요약 지표 · Key outcomes"), tableOutput("outcomes")),
        tabPanel("② 항생제 PK",  br(), plotOutput("pk", height = "560px"),
                 hr(), h4("PK/PD 지표 · Exposure indices"), tableOutput("pkpd")),
        tabPanel("③ 세균 동태",  br(), plotOutput("bact", height = "560px"),
                 hr(), htmlOutput("bactnote")),
        tabPanel("④ 신기능·반흔", br(), plotOutput("renal", height = "560px")),
        tabPanel("⑤ 시나리오 비교", br(), plotOutput("scen", height = "620px"),
                 hr(), DTOutput("scentab")),
        tabPanel("⑥ 바이오마커",  br(), plotOutput("bio", height = "560px")),
        tabPanel("⑦ 참고문헌",    br(), htmlOutput("refs"))
      )
    )
  )
)

###############################################################################
# SERVER
###############################################################################
server <- function(input, output, session) {

  sim <- reactive({
    simulate(input$regimen, input$ndays, input$startday,
             input$ppx, input$ppxdose, input$reinf,
             input$vur, input$gfr0, input$scar0,
             input$mic, input$rescip, input$restmp, input$horizon)
  })

  # NB: named final_row(), not last() -- a reactive called last() masks
  # dplyr::last() inside summarise() and breaks the scenario table.
  final_row <- reactive(sim()[nrow(sim()), ])

  # --- ① patient profile ---------------------------------------------------
  output$profile <- renderUI({
    d <- sim(); e <- final_row()
    cured <- e$CURED == 1
    HTML(sprintf(
      "<p>성인 급성 신우신염 환자, <b>VUR 등급 %d</b>, 기저 GFR <b>%.0f</b> mL/min/1.73m&sup2;,
       기존 반흔 <b>%.0f %%</b>.<br>
       Presenting renal burden 10<sup>6</sup> CFU/g, bacteriuria 10<sup>6</sup> CFU/mL.</p>
       <p>관찰 %d일 후 · after %d days:
       <b style='color:%s'>%s</b> (renal burden %.2f log<sub>10</sub> CFU/g)</p>",
      input$vur, input$gfr0, input$scar0, input$horizon, input$horizon,
      if (cured) "#1b7837" else "#b2182b",
      if (cured) "세균학적 완치 · bacteriologically cured"
                 else "감염 지속 · persistent infection",
      e$LOG10_KIDNEY))
  })

  output$outcomes <- renderTable({
    d <- sim(); e <- final_row()
    data.frame(
      `지표 Metric` = c("Renal burden (log10 CFU/g)", "Urine (log10 CFU/mL)",
                        "Scarred parenchyma (%)", "GFR (mL/min/1.73m2)",
                        "CKD stage", "Systolic BP (mmHg)",
                        "Days with renal burden > 1e5",
                        "Febrile episodes (neutrophil surges)"),
      `최종값 Final` = c(sprintf("%.2f", e$LOG10_KIDNEY),
                         sprintf("%.2f", e$LOG10_URINE),
                         sprintf("%.2f", e$SCAR_PCT),
                         sprintf("%.1f", e$GFR),
                         sprintf("%.1f", e$CKD_STAGE),
                         sprintf("%.1f", e$SBP),
                         sprintf("%.0f", sum(d$LOG10_KIDNEY > 5) *
                                   (d$time[2] - d$time[1]) / 24),
                         sprintf("%d", sum(diff(as.integer(d$NEU > 4)) > 0))),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")

  # --- ② PK ----------------------------------------------------------------
  output$pk <- renderPlot({
    hi <- max(28, input$startday + input$ndays + 7)
    d <- simulate(input$regimen, input$ndays, input$startday,
                  input$ppx, input$ppxdose, 0,
                  input$vur, input$gfr0, input$scar0,
                  input$mic, input$rescip, input$restmp, hi, delta = 0.25)
    d |> select(Day,
                `Ciprofloxacin plasma (mg/L)`    = CIP_PLASMA,
                `Ciprofloxacin renal tissue (mg/L)` = CIP_TISSUE,
                `Ciprofloxacin urine (mg/L)`     = CIP_URINE,
                `Trimethoprim plasma (mg/L)`     = TMP_PLASMA,
                `Nitrofurantoin plasma (mg/L)`   = NIT_PLASMA,
                `Nitrofurantoin urine (mg/L)`    = NIT_URINE) |>
      pivot_longer(-Day, names_to = "Analyte", values_to = "Conc") |>
      ggplot(aes(Day, Conc)) +
      geom_line(colour = "#2166ac", linewidth = 0.6) +
      facet_wrap(~Analyte, scales = "free_y", ncol = 2) +
      labs(x = "Time (days)", y = "Concentration (mg/L)",
           title = "항생제 농도 시간 곡선 · Antibiotic concentration-time profiles") +
      THEME
  })

  output$pkpd <- renderTable({
    hi <- max(14, input$startday + input$ndays)
    d <- simulate(input$regimen, input$ndays, input$startday,
                  input$ppx, input$ppxdose, 0,
                  input$vur, input$gfr0, input$scar0,
                  input$mic, input$rescip, input$restmp, hi, delta = 0.25)
    # on-therapy daily index over the last 24 h of dosing
    t2 <- (input$startday + input$ndays) * 24
    t1 <- t2 - 24
    if (input$ndays == 0 || t1 < 0) {
      return(data.frame(Note = "No treatment course selected."))
    }
    gi <- function(v, t) v[which.min(abs(d$time - t))]
    mic_c <- input$mic * input$rescip
    data.frame(
      `지표 Index` = c("fAUC24/MIC, ciprofloxacin (target > 125)",
                       "fAUC24/MIC, trimethoprim",
                       "% time trimethoprim above MIC"),
      `값 Value` = c(
        sprintf("%.0f", (gi(d$AUCCIP, t2) - gi(d$AUCCIP, t1)) / mic_c),
        sprintf("%.0f", (gi(d$AUCTMP, t2) - gi(d$AUCTMP, t1)) /
                  (0.5 * input$restmp)),
        sprintf("%.1f %%", gi(d$PCT_TgtMIC, t2))),
      check.names = FALSE)
  }, striped = TRUE, width = "100%")

  # --- ③ bacteriology ------------------------------------------------------
  output$bact <- renderPlot({
    sim() |> select(Day,
                    `Renal parenchyma (log10 CFU/g)` = LOG10_KIDNEY,
                    `Tolerant reservoir (log10 CFU/g)` = LOG10_RES,
                    `Bladder urine (log10 CFU/mL)` = LOG10_URINE) |>
      pivot_longer(-Day, names_to = "Compartment", values_to = "Load") |>
      ggplot(aes(Day, Load, colour = Compartment)) +
      geom_line(linewidth = 0.7) +
      geom_hline(yintercept = 5, linetype = "dashed", colour = "grey40") +
      geom_hline(yintercept = 3, linetype = "dotted", colour = "grey40") +
      annotate("text", x = 0, y = 5.3, hjust = 0, size = 3, colour = "grey30",
               label = "significant bacteriuria 1e5") +
      annotate("text", x = 0, y = 3.3, hjust = 0, size = 3, colour = "grey30",
               label = "bacteriological cure 1e3") +
      scale_colour_manual(values = c("#b2182b", "#762a83", "#2166ac")) +
      labs(x = "Time (days)", y = expression(log[10]~CFU),
           title = "세균 부하 · Bacterial burden by compartment") +
      THEME
  })

  output$bactnote <- renderUI(HTML(
    "<p style='color:#555'>The <b>tolerant reservoir</b> is the intracellular /
     biofilm population (Mulvey 2001; Rosen 2007). Antibiotics reach it only
     partially, and it is what re-seeds the parenchyma after a course that is
     too short. <b>Nitrofurantoin</b> acts only in urine: it cannot treat
     pyelonephritis, but it prevents the bacteriuria that refluxes into the
     kidney, which is why it works as prophylaxis.</p>"))

  # --- ④ renal function ----------------------------------------------------
  output$renal <- renderPlot({
    sim() |> select(Day,
                    `GFR (mL/min/1.73m2)` = GFR,
                    `Scarred parenchyma (%)` = SCAR_PCT,
                    `Systolic BP (mmHg)` = SBP,
                    `KDIGO CKD stage` = CKD_STAGE) |>
      pivot_longer(-Day, names_to = "Variable", values_to = "Value") |>
      ggplot(aes(Day, Value)) +
      geom_line(colour = "#1b7837", linewidth = 0.7) +
      facet_wrap(~Variable, scales = "free_y", ncol = 2) +
      labs(x = "Time (days)", y = NULL,
           title = "신기능과 반흔 · Renal function and scarring") +
      THEME
  })

  # --- ⑤ scenario comparison ----------------------------------------------
  scen_data <- reactive({
    base <- list(vur = input$vur, gfr0 = input$gfr0, scar0 = input$scar0,
                 mic = input$mic, h = input$horizon)
    defs <- list(
      list("Untreated",                "none", 0,  0, FALSE, 1),
      list("Cipro 7 d",                "cip",  7,  0, FALSE, 1),
      list("Cipro 14 d",               "cip", 14,  0, FALSE, 1),
      list("Cipro 14 d, 4-day delay",  "cip", 14,  4, FALSE, 1),
      list("TMP-SMX 14 d",             "tmp", 14,  0, FALSE, 1),
      list("TMP-SMX 14 d, MIC x16",    "tmp", 14,  0, FALSE, 16),
      list("Cipro 14 d + prophylaxis", "cip", 14,  0, TRUE,  1))
    bind_rows(lapply(defs, function(x) {
      simulate(x[[2]], x[[3]], x[[4]], x[[5]], 50, input$reinf,
               base$vur, base$gfr0, base$scar0, base$mic, 1, x[[6]], base$h) |>
        mutate(Scenario = factor(x[[1]], levels = vapply(defs, `[[`, "", 1)))
    }))
  })

  output$scen <- renderPlot({
    scen_data() |>
      select(Day, Scenario,
             `Renal burden (log10 CFU/g)` = LOG10_KIDNEY,
             `Scarred parenchyma (%)` = SCAR_PCT,
             `GFR (mL/min/1.73m2)` = GFR,
             `Systolic BP (mmHg)` = SBP) |>
      pivot_longer(-c(Day, Scenario), names_to = "Variable", values_to = "Value") |>
      ggplot(aes(Day, Value, colour = Scenario)) +
      geom_line(linewidth = 0.6) +
      facet_wrap(~Variable, scales = "free_y", ncol = 2) +
      scale_colour_brewer(palette = "Dark2") +
      guides(colour = guide_legend(nrow = 3)) +
      labs(x = "Time (days)", y = NULL,
           title = "치료 전략 비교 · Treatment strategy comparison") +
      THEME
  })

  output$scentab <- renderDT({
    scen_data() |> group_by(Scenario) |>
      summarise(
        `Renal burden, final (log10)` = round(dplyr::last(LOG10_KIDNEY), 2),
        `Cured`            = ifelse(dplyr::last(CURED) == 1, "yes", "no"),
        `Days burden >1e5` = round(sum(LOG10_KIDNEY > 5) *
                                     (time[2] - time[1]) / 24),
        `Scar (%)`         = round(dplyr::last(SCAR_PCT), 2),
        `GFR`              = round(dplyr::last(GFR), 1),
        `Systolic BP`      = round(dplyr::last(SBP), 1), .groups = "drop") |>
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  # --- ⑥ biomarkers --------------------------------------------------------
  output$bio <- renderPlot({
    sim() |> select(Day,
                    `IL-6 (x baseline)` = IL6,
                    `Neutrophil infiltrate (x baseline)` = NEU,
                    `Macrophage pool (x baseline)` = MAC,
                    `TGF-beta1 (x baseline)` = TGFB,
                    `Interstitial collagen (x baseline)` = COL,
                    `Innate tolerance (0-1)` = TOL) |>
      pivot_longer(-Day, names_to = "Marker", values_to = "Level") |>
      ggplot(aes(Day, Level)) +
      geom_line(colour = "#762a83", linewidth = 0.7) +
      facet_wrap(~Marker, scales = "free_y", ncol = 2) +
      labs(x = "Time (days)", y = "Normalised level",
           title = "염증·섬유화 바이오마커 · Inflammatory and fibrotic markers") +
      THEME
  })

  # --- ⑦ references --------------------------------------------------------
  output$refs <- renderUI({
    f <- "cpn_references.md"
    if (!file.exists(f)) return(HTML("<p>cpn_references.md not found.</p>"))
    txt <- readLines(f, warn = FALSE)
    txt <- gsub("<(https://pubmed[^>]+)>", "<a href='\\1' target='_blank'>\\1</a>", txt)
    txt <- gsub("^## (.*)$", "<h4>\\1</h4>", txt)
    txt <- gsub("^# (.*)$",  "<h3>\\1</h3>", txt)
    txt <- gsub("\\*(.+?)\\*", "<i>\\1</i>", txt)
    HTML(paste(txt, collapse = "<br>"))
  })
}

shinyApp(ui, server)
