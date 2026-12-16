################################################################################
# Cushing's Syndrome QSP - Shiny dashboard (v2, 2026-12-16)
# 쿠싱 증후군 QSP 인터랙티브 대시보드
#
# 8 tabs: 환자 프로파일 · HPA 축/일주기 · 약물 PK · 생화학 반응 ·
#         임상 엔드포인트 · 시나리오 비교 · 수술과 관해 · 가상 집단
#
# The app does NOT redefine the model.  It sources cs_mrgsolve_model.R, so the
# dashboard and the published model can never drift apart (in v1 the app
# carried its own copy of the ODEs).
#
#   Rscript -e "shiny::runApp('cs_shiny_app.R', port = 8080)"
################################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(dplyr)
  library(tidyr)
  library(plotly)
  library(DT)
})

app_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) getwd())
if (!file.exists(file.path(app_dir, "cs_mrgsolve_model.R"))) app_dir <- getwd()
source(file.path(app_dir, "cs_mrgsolve_model.R"), local = TRUE)

UFC_ULN <- 50      # ug/24 h, upper limit of normal

AETIOLOGY <- c("쿠싱병 (뇌하수체 ACTH 선종)" = 1,
               "이소성 ACTH 증후군" = 2,
               "부신 선종 (ACTH 비의존성)" = 3,
               "정상 (대조군)" = 0)

DRUGS <- list(
  none         = list(label = "무치료 (no drug)",            drug = NA,    dose = 0,   ii = 24,  unit = ""),
  osilodrostat = list(label = "오실로드로스탯 (osilodrostat)", drug = "osi", dose = 2,   ii = 12,  unit = "mg"),
  metyrapone   = list(label = "메티라폰 (metyrapone)",        drug = "met", dose = 500, ii = 6,   unit = "mg"),
  ketoconazole = list(label = "케토코나졸 (ketoconazole)",    drug = "ket", dose = 400, ii = 8,   unit = "mg"),
  pasireotide  = list(label = "파시레오티드 SC (pasireotide)", drug = "pas", dose = 0.6, ii = 12,  unit = "mg"),
  mifepristone = list(label = "미페프리스톤 (mifepristone)",  drug = "mif", dose = 600, ii = 24,  unit = "mg"),
  cabergoline  = list(label = "카베르골린 (cabergoline)",     drug = "cab", dose = 3,   ii = 168, unit = "mg")
)

PK_COL <- c(osilodrostat = "C_osi_ngmL", metyrapone = "C_met_ugmL",
            ketoconazole = "C_ket_ugmL", pasireotide = "C_pas_ngmL",
            mifepristone = "C_mif_ugmL", cabergoline = "C_cab_ngmL")
PK_UNIT <- c(osilodrostat = "ng/mL", metyrapone = "ug/mL", ketoconazole = "ug/mL",
             pasireotide = "ng/mL", mifepristone = "ug/mL", cabergoline = "ng/mL")

# cache baselines: the 500-day run only depends on the aetiology parameters
.base_cache <- new.env(parent = emptyenv())
baseline_for <- function(pars, days = 500) {
  key <- paste(c(names(pars), days), c(unlist(pars), ""), collapse = "|")
  if (is.null(.base_cache[[key]])) .base_cache[[key]] <- cs_baseline(pars = pars, days = days)
  .base_cache[[key]]
}

pars_from <- function(ct, severity) {
  p <- list(CS_type = ct)
  if (ct == 1) p$k_tum <- 448 * severity
  if (ct == 2) p$k_ect <- 800 * severity
  if (ct == 3) p$AUTO <- 9 * severity
  p
}

run_case <- function(ct, severity, drug_key, dose, days) {
  p <- pars_from(ct, severity)
  st <- baseline_for(p)
  d <- DRUGS[[drug_key]]
  cs_treat(state = st, pars = p, drug = d$drug, dose = dose, ii = d$ii,
           days = days, delta = 1)
}

ref_band <- function(p, lo, hi, col = "rgba(76,175,80,0.12)") {
  layout(p, shapes = list(list(type = "rect", xref = "paper", x0 = 0, x1 = 1,
                               y0 = lo, y1 = hi, fillcolor = col,
                               line = list(width = 0), layer = "below")))
}

# =============================================================================
# UI
# =============================================================================
ui <- fluidPage(
  title = "Cushing's Syndrome QSP",
  tags$head(tags$style(HTML("
    body {font-family: system-ui, 'Noto Sans KR', sans-serif;}
    .kpi {border:1px solid #dde; border-radius:8px; padding:10px; margin-bottom:8px;
          background:#f7f9fc;}
    .kpi .v {font-size:20px; font-weight:700;}
    .kpi .l {font-size:12px; color:#567;}
    h4 {margin-top:4px;}
  "))),
  titlePanel("쿠싱 증후군 QSP 대시보드 · Cushing's Syndrome QSP Dashboard"),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      selectInput("aetiology", "병인 (aetiology)", choices = AETIOLOGY, selected = 1),
      sliderInput("severity", "종양 활성도 배율 (tumour activity)", 0.2, 2.5, 1.0, 0.1),
      hr(),
      selectInput("drug", "약물 (drug)", choices = setNames(names(DRUGS), sapply(DRUGS, `[[`, "label")),
                  selected = "osilodrostat"),
      uiOutput("dose_ui"),
      sliderInput("days", "치료 기간 (일)", 7, 365, 84, 7),
      hr(),
      checkboxGroupInput("compare", "시나리오 비교에 포함할 약물",
                         choices = setNames(names(DRUGS)[-1], sapply(DRUGS[-1], `[[`, "label")),
                         selected = c("osilodrostat", "metyrapone", "pasireotide", "mifepristone")),
      hr(),
      sliderInput("npop", "가상 집단 크기 (n)", 20, 200, 40, 20),
      sliderInput("cv", "개체간 변동 CV (%)", 5, 60, 30, 5),
      actionButton("run_pop", "가상 집단 실행", class = "btn-primary btn-sm"),
      hr(),
      helpText("UFC 정상 상한 50 µg/24h. 모든 수치는 시뮬레이션 결과이며 진료에 사용할 수 없습니다.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("환자 프로파일",
                 br(), fluidRow(
                   column(3, div(class = "kpi", div(class = "l", "mUFC (µg/24h)"), div(class = "v", textOutput("kpi_ufc", inline = TRUE)))),
                   column(3, div(class = "kpi", div(class = "l", "혈청 코르티솔 08:00 (µg/dL)"), div(class = "v", textOutput("kpi_cort", inline = TRUE)))),
                   column(3, div(class = "kpi", div(class = "l", "ACTH (pg/mL)"), div(class = "v", textOutput("kpi_acth", inline = TRUE)))),
                   column(3, div(class = "kpi", div(class = "l", "심야 타액 코르티솔 (nmol/L)"), div(class = "v", textOutput("kpi_lnsc", inline = TRUE))))
                 ),
                 h4("기저 상태 vs 치료 후 (baseline vs end of therapy)"),
                 DTOutput("tbl_profile"),
                 br(), plotlyOutput("p_profile", height = "320px")),
        tabPanel("HPA 축 · 일주기", br(), plotlyOutput("p_circ", height = "360px"),
                 plotlyOutput("p_acth", height = "320px")),
        tabPanel("약물 PK", br(), plotlyOutput("p_pk", height = "380px"),
                 h4("약동학 요약"), DTOutput("tbl_pk")),
        tabPanel("생화학 반응", br(), plotlyOutput("p_ufc", height = "340px"),
                 plotlyOutput("p_steroids", height = "340px")),
        tabPanel("임상 엔드포인트", br(), plotlyOutput("p_metab", height = "340px"),
                 plotlyOutput("p_body", height = "340px")),
        tabPanel("시나리오 비교", br(), plotlyOutput("p_cmp", height = "360px"),
                 h4("84일(또는 설정 기간) 시점 비교"), DTOutput("tbl_cmp")),
        tabPanel("수술과 관해", br(),
                 fluidRow(column(4, sliderInput("hc_dose", "히드로코르티손 1일 용량 (mg)", 0, 30, 15, 5)),
                          column(4, sliderInput("hc_months", "보충 기간 (개월)", 0, 12, 4, 1)),
                          column(4, sliderInput("surg_days", "추적 기간 (일)", 90, 720, 540, 30))),
                 plotlyOutput("p_surg", height = "340px"),
                 plotlyOutput("p_surg2", height = "320px")),
        tabPanel("가상 집단", br(), plotlyOutput("p_pop", height = "360px"),
                 h4("생화학적 관해율 (mUFC ≤ 정상 상한)"), DTOutput("tbl_pop"))
      )
    )
  )
)

# =============================================================================
# server
# =============================================================================
server <- function(input, output, session) {

  output$dose_ui <- renderUI({
    d <- DRUGS[[input$drug]]
    if (is.na(d$drug)) return(helpText("무치료 시나리오입니다."))
    rng <- switch(input$drug,
                  osilodrostat = c(1, 30, 1), metyrapone = c(125, 1500, 125),
                  ketoconazole = c(100, 600, 100), pasireotide = c(0.3, 1.2, 0.3),
                  mifepristone = c(300, 1200, 150), cabergoline = c(0.5, 7, 0.5))
    sliderInput("dose", sprintf("1회 용량 (%s, %s시간마다)", d$unit, d$ii),
                rng[1], rng[2], d$dose, rng[3])
  })

  dose_val <- reactive({
    d <- DRUGS[[input$drug]]
    if (is.na(d$drug)) return(0)
    if (is.null(input$dose)) d$dose else input$dose
  })

  ct <- reactive(as.numeric(input$aetiology))

  sim <- reactive({
    run_case(ct(), input$severity, input$drug, dose_val(), input$days)
  })

  base_sim <- reactive({
    p <- pars_from(ct(), input$severity)
    cs_treat(state = baseline_for(p), pars = p, days = 2, delta = 1)
  })

  d_base <- reactive(cs_day_summary(base_sim(), 0))
  d_end  <- reactive(cs_day_summary(sim(), input$days - 1))

  # ---- tab 1: profile ------------------------------------------------------
  output$kpi_ufc  <- renderText(sprintf("%.0f", d_end()$UFC))
  output$kpi_cort <- renderText(sprintf("%.1f", d_end()$cort_0800))
  output$kpi_acth <- renderText(sprintf("%.0f", d_end()$ACTH))
  output$kpi_lnsc <- renderText(sprintf("%.1f", d_end()$LNSC))

  output$tbl_profile <- renderDT({
    b <- d_base(); e <- d_end()
    tibble::tibble(
      지표 = c("mUFC (µg/24h)", "혈청 코르티솔 24h 평균 (µg/dL)", "08:00 코르티솔 (µg/dL)",
               "자정 코르티솔 (µg/dL)", "심야 타액 코르티솔 (nmol/L)", "ACTH (pg/mL)",
               "11-데옥시코르티솔 (µg/dL)", "DHEAS (µg/dL)", "공복혈당 (mmol/L)",
               "공복 인슐린 (µU/mL)", "수축기 혈압 (mmHg)", "칼륨 (mmol/L)",
               "내장지방 (kg)", "근육량 (kg)", "요추 T-score"),
      기저 = c(b$UFC, b$cortisol, b$cort_0800, b$midnight, b$LNSC, b$ACTH, b$S11D,
               b$DHEAS, b$glucose, b$insulin, b$SBP, b$K, b$VAT, b$muscle, b$Tscore),
      치료후 = c(e$UFC, e$cortisol, e$cort_0800, e$midnight, e$LNSC, e$ACTH, e$S11D,
                 e$DHEAS, e$glucose, e$insulin, e$SBP, e$K, e$VAT, e$muscle, e$Tscore)
    ) %>%
      mutate(변화 = 치료후 - 기저) %>%
      mutate(across(where(is.numeric), ~ round(.x, 2))) %>%
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 20))
  })

  output$p_profile <- renderPlotly({
    s <- sim()
    plot_ly(s, x = ~time / 24) %>%
      add_lines(y = ~UFC_rate, name = "UFC 배설률 (µg/24h)") %>%
      add_lines(y = ~cortisol * 10, name = "혈청 코르티솔 ×10 (µg/dL)") %>%
      layout(xaxis = list(title = "시간 (일)"), yaxis = list(title = "값"),
             legend = list(orientation = "h"),
             shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                y0 = UFC_ULN, y1 = UFC_ULN,
                                line = list(dash = "dash", color = "#c62828"))))
  })

  # ---- tab 2: circadian ----------------------------------------------------
  output$p_circ <- renderPlotly({
    s <- sim(); b <- base_sim()
    last_day <- (input$days - 1) * 24
    sl <- s[s$time >= last_day & s$time <= last_day + 24, ]
    bl <- b[b$time <= 24, ]
    plot_ly() %>%
      add_lines(x = bl$time, y = bl$cortisol, name = "기저 (치료 전)") %>%
      add_lines(x = sl$time - last_day, y = sl$cortisol, name = "치료 후") %>%
      ref_band(2, 18) %>%
      layout(title = "24시간 혈청 코르티솔 (정상 참고 구간 음영)",
             xaxis = list(title = "시각 (h)", dtick = 4),
             yaxis = list(title = "코르티솔 (µg/dL)"), legend = list(orientation = "h"))
  })

  output$p_acth <- renderPlotly({
    s <- sim(); b <- base_sim()
    last_day <- (input$days - 1) * 24
    sl <- s[s$time >= last_day & s$time <= last_day + 24, ]
    bl <- b[b$time <= 24, ]
    plot_ly() %>%
      add_lines(x = bl$time, y = bl$ACTH_pg, name = "ACTH 기저") %>%
      add_lines(x = sl$time - last_day, y = sl$ACTH_pg, name = "ACTH 치료 후") %>%
      ref_band(10, 46) %>%
      layout(xaxis = list(title = "시각 (h)", dtick = 4),
             yaxis = list(title = "ACTH (pg/mL)"), legend = list(orientation = "h"))
  })

  # ---- tab 3: PK -----------------------------------------------------------
  output$p_pk <- renderPlotly({
    if (input$drug == "none") {
      return(plotly_empty(type = "scatter", mode = "lines") %>%
               layout(title = "무치료 시나리오 - 약물 농도 없음"))
    }
    s <- sim(); col <- PK_COL[[input$drug]]
    w <- s[s$time <= min(14 * 24, max(s$time)), ]
    plot_ly(x = w$time / 24, y = w[[col]], type = "scatter", mode = "lines") %>%
      layout(title = sprintf("%s 혈중 농도 (첫 2주)", DRUGS[[input$drug]]$label),
             xaxis = list(title = "시간 (일)"),
             yaxis = list(title = sprintf("농도 (%s)", PK_UNIT[[input$drug]])))
  })

  output$tbl_pk <- renderDT({
    if (input$drug == "none") {
      return(datatable(data.frame(정보 = "무치료 시나리오"), rownames = FALSE,
                       options = list(dom = "t")))
    }
    s <- sim(); col <- PK_COL[[input$drug]]
    d <- DRUGS[[input$drug]]
    tail_w <- s[s$time >= max(s$time) - d$ii, ]
    tibble::tibble(
      항목 = c("용량", "투여간격 (h)", "정상상태 Cmax", "정상상태 Cmin", "정상상태 평균"),
      값 = c(sprintf("%g %s", dose_val(), d$unit), d$ii,
             sprintf("%.3f %s", max(tail_w[[col]]), PK_UNIT[[input$drug]]),
             sprintf("%.3f %s", min(tail_w[[col]]), PK_UNIT[[input$drug]]),
             sprintf("%.3f %s", mean(tail_w[[col]]), PK_UNIT[[input$drug]]))
    ) %>% datatable(rownames = FALSE, options = list(dom = "t"))
  })

  # ---- tab 4: biochemistry -------------------------------------------------
  output$p_ufc <- renderPlotly({
    s <- sim()
    days <- 0:(input$days - 1)
    ufc <- vapply(days, function(d) cs_daily_ufc(s, d), numeric(1))
    plot_ly(x = days, y = ufc, type = "scatter", mode = "lines", name = "mUFC") %>%
      layout(title = "일별 요중 유리 코르티솔 (mUFC)",
             xaxis = list(title = "치료일"), yaxis = list(title = "µg/24h"),
             shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                y0 = UFC_ULN, y1 = UFC_ULN,
                                line = list(dash = "dash", color = "#c62828"))))
  })

  output$p_steroids <- renderPlotly({
    s <- sim()
    plot_ly(s, x = ~time / 24) %>%
      add_lines(y = ~S11D_ugdL, name = "11-데옥시코르티솔 (µg/dL)") %>%
      add_lines(y = ~DHEAS_ugdL / 100, name = "DHEAS / 100 (µg/dL)") %>%
      add_lines(y = ~LNSC_nmol / 10, name = "타액 코르티솔 / 10 (nmol/L)") %>%
      layout(xaxis = list(title = "시간 (일)"), yaxis = list(title = "값"),
             legend = list(orientation = "h"))
  })

  # ---- tab 5: clinical endpoints ------------------------------------------
  output$p_metab <- renderPlotly({
    s <- sim()
    plot_ly(s, x = ~time / 24) %>%
      add_lines(y = ~glucose, name = "공복혈당 (mmol/L)") %>%
      add_lines(y = ~HOMA_IR, name = "HOMA-IR") %>%
      add_lines(y = ~K_mmol, name = "칼륨 (mmol/L)") %>%
      layout(xaxis = list(title = "시간 (일)"), yaxis = list(title = "값"),
             legend = list(orientation = "h"))
  })

  output$p_body <- renderPlotly({
    s <- sim()
    plot_ly(s, x = ~time / 24) %>%
      add_lines(y = ~SBP_mmHg, name = "수축기 혈압 (mmHg)", yaxis = "y") %>%
      add_lines(y = ~VAT_kg * 10, name = "내장지방 ×10 (kg)") %>%
      add_lines(y = ~muscle_kg, name = "근육량 (kg)") %>%
      add_lines(y = ~Tscore * 10 + 100, name = "T-score ×10 + 100") %>%
      layout(xaxis = list(title = "시간 (일)"), yaxis = list(title = "값"),
             legend = list(orientation = "h"))
  })

  # ---- tab 6: scenario comparison -----------------------------------------
  cmp <- reactive({
    keys <- c("none", input$compare)
    out <- lapply(keys, function(k) {
      s <- run_case(ct(), input$severity, k, DRUGS[[k]]$dose, input$days)
      d <- cs_day_summary(s, input$days - 1)
      d$regimen <- DRUGS[[k]]$label
      d$daily <- list(vapply(0:(input$days - 1), function(x) cs_daily_ufc(s, x), numeric(1)))
      d
    })
    bind_rows(out)
  })

  output$p_cmp <- renderPlotly({
    cc <- cmp()
    p <- plot_ly()
    for (i in seq_len(nrow(cc))) {
      y <- cc$daily[[i]]
      p <- add_lines(p, x = seq_along(y) - 1, y = y, name = cc$regimen[i])
    }
    p %>% layout(title = "요법별 mUFC 경과",
                 xaxis = list(title = "치료일"), yaxis = list(title = "mUFC (µg/24h)"),
                 legend = list(orientation = "h"),
                 shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                    y0 = UFC_ULN, y1 = UFC_ULN,
                                    line = list(dash = "dash", color = "#c62828"))))
  })

  output$tbl_cmp <- renderDT({
    cc <- cmp()
    base <- cc$UFC[1]
    cc %>%
      transmute(요법 = regimen, `mUFC (µg/24h)` = round(UFC, 1),
                `기저 대비 (%)` = round((UFC / base - 1) * 100, 1),
                `정상화` = ifelse(UFC <= UFC_ULN, "예", "아니오"),
                `코르티솔 (µg/dL)` = round(cortisol, 1), `ACTH (pg/mL)` = round(ACTH, 1),
                `혈당 (mmol/L)` = round(glucose, 2), `K (mmol/L)` = round(K, 2),
                `SBP (mmHg)` = round(SBP, 1)) %>%
      datatable(rownames = FALSE, options = list(dom = "t", pageLength = 10))
  })

  # ---- tab 7: surgery ------------------------------------------------------
  surg <- reactive({
    p <- pars_from(ct(), input$severity)
    st <- baseline_for(p); st[["TUMOR"]] <- 0
    evs <- NULL
    if (input$hc_dose > 0 && input$hc_months > 0) {
      n <- input$hc_months * 30
      evs <- c(ev(time = 7, amt = input$hc_dose * 2 / 3, cmt = "HC_D", ii = 24, addl = n - 1),
               ev(time = 13, amt = input$hc_dose / 3, cmt = "HC_D", ii = 24, addl = n - 1))
    }
    cs_treat(state = st, pars = p, days = input$surg_days, delta = 6, extra_events = evs)
  })

  output$p_surg <- renderPlotly({
    s <- surg()
    plot_ly(s, x = ~time / 24) %>%
      add_lines(y = ~cortisol, name = "혈청 코르티솔 (µg/dL)") %>%
      add_lines(y = ~ACTH_pg, name = "ACTH (pg/mL)") %>%
      add_lines(y = ~pit_capacity * 20, name = "코르티코트로프 기능 ×20") %>%
      layout(title = "경접형동 수술 후 HPA 축 회복",
             xaxis = list(title = "수술 후 일수"), yaxis = list(title = "값"),
             legend = list(orientation = "h"))
  })

  output$p_surg2 <- renderPlotly({
    s <- surg()
    plot_ly(s, x = ~time / 24) %>%
      add_lines(y = ~SBP_mmHg, name = "수축기 혈압 (mmHg)") %>%
      add_lines(y = ~glucose * 20, name = "혈당 ×20 (mmol/L)") %>%
      add_lines(y = ~Tscore * 10 + 100, name = "T-score ×10 + 100") %>%
      add_lines(y = ~VAT_kg * 10, name = "내장지방 ×10 (kg)") %>%
      layout(title = "관해 후 합병증 회복", xaxis = list(title = "수술 후 일수"),
             yaxis = list(title = "값"), legend = list(orientation = "h"))
  })

  # ---- tab 8: virtual population -------------------------------------------
  pop <- eventReactive(input$run_pop, {
    set.seed(20261216)
    n <- input$npop; cv <- input$cv / 100
    keys <- c("none", input$compare)
    sev <- input$severity * exp(rnorm(n, 0, cv))
    pot <- exp(rnorm(n, 0, cv))        # between-subject drug sensitivity
    ec_of <- c(osi = "EC50_osi", met = "EC50_met", ket = "EC50_ket",
               pas = "EC50_pas", mif = "Ki_mife", cab = "EC50_cab")
    p0 <- as.list(param(mod_cs))
    rows <- vector("list", n * length(keys))
    k <- 0
    withProgress(message = "가상 집단 시뮬레이션", value = 0, {
      for (i in seq_len(n)) {
        # the untreated baseline depends only on the subject, not on the drug;
        # a 150-day burn-in is enough for the HPA states that set mUFC
        pb <- pars_from(ct(), sev[i])
        st <- baseline_for(pb, days = 150)
        u0 <- cs_daily_ufc(cs_treat(state = st, pars = pb, days = 2, delta = 1), 0)
        for (key in keys) {
          d <- DRUGS[[key]]
          pp <- pb
          if (!is.na(d$drug)) pp[[ec_of[[d$drug]]]] <- p0[[ec_of[[d$drug]]]] * pot[i]
          s <- cs_treat(state = st, pars = pp, drug = d$drug, dose = d$dose,
                        ii = d$ii, days = input$days, delta = 6)
          k <- k + 1
          rows[[k]] <- tibble::tibble(regimen = d$label, subject = i,
                                      ufc0 = u0, ufc = cs_daily_ufc(s, input$days - 1))
        }
        incProgress(1 / n)
      }
    })
    bind_rows(rows)
  })

  output$p_pop <- renderPlotly({
    pp <- pop()
    plot_ly(pp, x = ~regimen, y = ~ufc, type = "box", color = ~regimen) %>%
      layout(title = sprintf("가상 집단 mUFC 분포 (%d일 치료)", input$days),
             yaxis = list(title = "mUFC (µg/24h)", type = "log"),
             xaxis = list(title = ""), showlegend = FALSE,
             shapes = list(list(type = "line", xref = "paper", x0 = 0, x1 = 1,
                                y0 = log10(UFC_ULN), y1 = log10(UFC_ULN),
                                line = list(dash = "dash", color = "#c62828"))))
  })

  output$tbl_pop <- renderDT({
    pp <- pop()
    pp %>% group_by(요법 = regimen) %>%
      summarise(n = n(),
                `기저 mUFC 중앙값` = round(median(ufc0), 1),
                `치료 후 중앙값` = round(median(ufc), 1),
                `변화 중앙값 (%)` = round(median((ufc / ufc0 - 1) * 100), 1),
                `정상화율 (%)` = round(mean(ufc <= UFC_ULN) * 100, 1), .groups = "drop") %>%
      datatable(rownames = FALSE, options = list(dom = "t"))
  })
}

shinyApp(ui, server)
