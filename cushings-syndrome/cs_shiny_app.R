################################################################################
# Cushing's Syndrome QSP Model (v2) - Shiny dashboard
#
# 쿠싱 증후군 QSP 모델 대시보드 (8 tabs)
#
# The app SOURCES cs_mrgsolve_model.R; it does not embed a second copy of the
# model.  (The v1 app carried its own duplicate of the model text, so the two
# could - and did - disagree.)  It uses only the project stack:
# shiny, mrgsolve, dplyr, tidyr, ggplot2.
#
#   Rscript -e 'shiny::runApp("cushings-syndrome", port = 8080)'
#   or   Rscript cs_shiny_app.R
################################################################################

try(Sys.setlocale("LC_ALL", "C.UTF-8"), silent = TRUE)

suppressPackageStartupMessages({
  library(shiny)
  library(mrgsolve)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

# ---- load the model without running its report block -------------------------
options(cs.report = FALSE)
.cs_file <- local({
  f <- "cs_mrgsolve_model.R"
  if (!file.exists(f)) f <- file.path("cushings-syndrome", "cs_mrgsolve_model.R")
  normalizePath(f)
})
local({
  src <- readLines(.cs_file)
  stop_at <- grep("^if \\(identical\\(environment", src)[1] - 1
  eval(parse(text = paste(src[seq_len(stop_at)], collapse = "\n")),
       envir = globalenv())
})

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.title = element_blank(),
        plot.title = element_text(face = "bold"))

AETIOLOGY <- c("쿠싱병 (pituitary, CD)" = "CD",
               "이소성 ACTH (ectopic)"   = "ectopic",
               "부신 선종 (adrenal adenoma)" = "adenoma",
               "부신암 (adrenocortical carcinoma)" = "carcinoma",
               "정상 (healthy control)"  = "normal")

DRUG_LABEL <- c("없음 (untreated)" = "none",
                "파시레오티드 SC (pasireotide)" = "pasireotide",
                "케토코나졸 (ketoconazole)"     = "ketoconazole",
                "메티라폰 (metyrapone)"         = "metyrapone",
                "오실로드로스탯 (osilodrostat)" = "osilodrostat",
                "미페프리스톤 (mifepristone)"   = "mifepristone",
                "카버골린 (cabergoline)"        = "cabergoline")

DRUG_DOSES <- list(
  pasireotide  = c(600, 900),
  ketoconazole = c(200, 400, 600),
  metyrapone   = c(250, 500, 750, 1000, 1500),
  osilodrostat = c(2, 5, 10, 20, 30),
  mifepristone = c(300, 600, 900, 1200),
  cabergoline  = c(0.5, 1.0, 1.5)
)
DRUG_UNIT <- c(pasireotide = "ug SC BID", ketoconazole = "mg PO BID",
               metyrapone = "mg PO q6h", osilodrostat = "mg PO BID",
               mifepristone = "mg PO QD", cabergoline = "mg PO QD")

# ==============================================================================
# UI
# ==============================================================================

ui <- fluidPage(
  titlePanel("쿠싱 증후군 QSP 모델 · Cushing's Syndrome QSP Dashboard (v2)"),
  tags$p(style = "color:#555;margin-top:-8px;",
         "39-compartment mrgsolve model: HPA axis, adrenal steroidogenesis, ",
         "glucocorticoid-receptor dynamics, metabolic / cardiovascular / bone ",
         "complications, and the PK/PD of seven drugs."),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("환자 프로파일"),
      selectInput("aetiology", "병인 (aetiology)", choices = AETIOLOGY,
                  selected = "CD"),
      sliderInput("tumor", "종양 부담 (tumour burden, relative)",
                  min = 0.2, max = 3, value = 1, step = 0.1),
      sliderInput("resist", "피드백 저항 (feedback resistance, fold)",
                  min = 4, max = 300, value = 45, step = 1),
      sliderInput("clfree", "유리 코르티솔 청소율 CL (L/h)",
                  min = 70, max = 180, value = 118, step = 2),
      sliderInput("cbg", "CBG 결합 용량 (ug/dL)",
                  min = 15, max = 35, value = 25.4, step = 0.5),
      sliderInput("icsi", "인슐린 감수성 취약도 IC50_SI",
                  min = 0.4, max = 2.0, value = 0.9, step = 0.05),
      hr(),
      h4("치료"),
      selectInput("drug", "약물", choices = DRUG_LABEL, selected = "osilodrostat"),
      uiOutput("dose_ui"),
      checkboxInput("titrate", "용량 적정 (titrate to UFC <= ULN)", TRUE),
      sliderInput("weeks", "치료 기간 (weeks)", min = 4, max = 52, value = 24,
                  step = 2),
      checkboxInput("surgery", "경접형동 수술 (TSS) 시행", FALSE),
      conditionalPanel(
        "input.surgery == true",
        sliderInput("resect", "절제율 (resection fraction)", min = 0.5,
                    max = 1, value = 1, step = 0.01),
        sliderInput("tsurg_day", "수술 시점 (day)", min = 0, max = 60,
                    value = 7, step = 1)),
      hr(),
      actionButton("run", "시뮬레이션 실행", class = "btn-primary",
                   width = "100%"),
      tags$p(style = "font-size:11px;color:#777;margin-top:8px;",
             "모든 시나리오는 해당 파라미터 집합의 실제 정상상태(한계주기)에서",
             " 출발합니다.")
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        id = "tabs",
        tabPanel("1. 환자 프로파일", br(),
                 h4("기저 상태 (baseline attractor)"),
                 tableOutput("tbl_baseline"),
                 h4("진단 기준 판정"),
                 tableOutput("tbl_dx"),
                 plotOutput("p_profile", height = "330px")),
        tabPanel("2. HPA 축 / PK", br(),
                 plotOutput("p_hpa", height = "380px"),
                 plotOutput("p_pk", height = "300px")),
        tabPanel("3. 스테로이드 생합성", br(),
                 plotOutput("p_steroid", height = "400px"),
                 tableOutput("tbl_steroid")),
        tabPanel("4. 임상 지표", br(),
                 plotOutput("p_ufc", height = "330px"),
                 tableOutput("tbl_endpoints")),
        tabPanel("5. 시나리오 비교", br(),
                 tags$p("현재 환자에게 6가지 약물을 각각 투여했을 때의 비교",
                        " (적정 없이 중간 용량 고정)."),
                 plotOutput("p_compare", height = "380px"),
                 tableOutput("tbl_compare")),
        tabPanel("6. 바이오마커 패널", br(),
                 plotOutput("p_biomarker", height = "420px"),
                 h4("덱사메타손 억제 검사"),
                 tableOutput("tbl_dst")),
        tabPanel("7. 대사·심혈관 합병증", br(),
                 plotOutput("p_metab", height = "440px")),
        tabPanel("8. 가상 집단", br(),
                 sliderInput("npat", "가상 환자 수", min = 10, max = 120,
                             value = 30, step = 10),
                 actionButton("run_pop", "가상 시험 실행", class = "btn-info"),
                 br(), br(),
                 tableOutput("tbl_pop"),
                 plotOutput("p_pop", height = "340px"))
      )
    )
  )
)

# ==============================================================================
# SERVER
# ==============================================================================

server <- function(input, output, session) {

  output$dose_ui <- renderUI({
    d <- input$drug
    if (is.null(d) || d == "none") return(NULL)
    selectInput("dose", paste0("용량 (", DRUG_UNIT[[d]], ")"),
                choices = DRUG_DOSES[[d]],
                selected = DRUG_DOSES[[d]][min(2, length(DRUG_DOSES[[d]]))])
  })

  pars <- reactive({
    a <- input$aetiology
    p <- CS_PAR[[a]]
    p$TUMOR0 <- if (a == "normal") 0 else input$tumor
    if (a %in% c("CD")) p$RESIST <- input$resist
    p$CL_FREE <- input$clfree
    p$CBG_TOT <- input$cbg
    p$IC50_SI <- input$icsi
    if (isTRUE(input$surgery) && a == "CD") {
      p$TSURG <- input$tsurg_day * 24
      p$RESECT <- input$resect
    }
    p
  })

  baseline <- reactive({
    withProgress(message = "정상상태 계산 중 ...", value = 0.4,
                 cs_baseline(pars()))
  })

  sim <- eventReactive(input$run, {
    p <- pars(); bl <- baseline(); wk <- input$weeks
    drug <- input$drug
    withProgress(message = "시뮬레이션 실행 중 ...", value = 0.5, {
      if (drug == "none") {
        o <- cs_run(p, bl, NULL, days = wk * 7, delta = 1)
        attr(o, "final_dose") <- 0
      } else if (isTRUE(input$titrate)) {
        rung <- match(as.numeric(input$dose), CS_DRUGS[[drug]]$ladder)
        if (is.na(rung)) rung <- 1
        o <- cs_titrate(p, bl, drug, weeks = wk, start_rung = rung)
      } else {
        spec <- CS_DRUGS[[drug]]
        o <- cs_run(p, bl, cs_dose(as.numeric(input$dose), spec$cmt, spec$ii,
                                   wk * 7), days = wk * 7, delta = 1)
        attr(o, "final_dose") <- as.numeric(input$dose)
      }
      o
    })
  }, ignoreNULL = FALSE)

  base_sim <- reactive(cs_run(pars(), baseline(), NULL, days = 4, delta = 0.25))

  # ---------------------------------------------------------------- tab 1 ----
  output$tbl_baseline <- renderTable({
    o <- base_sim(); last <- o %>% filter(time >= 48)
    tibble(
      `지표` = c("평균 혈청 코르티솔 (ug/dL)", "08:00 코르티솔 (ug/dL)",
                 "자정 코르티솔 (ug/dL)", "자정 타액 코르티솔 (nmol/L)",
                 "혈장 ACTH (pg/mL)", "24 h UFC (ug/24h)",
                 "유리분율 (%)", "부신 질량 (상대)",
                 "공복 혈당 (mmol/L)", "HbA1c (%)", "수축기 혈압 (mmHg)",
                 "혈청 칼륨 (mmol/L)", "요추 T-score", "림프구 (10^9/L)"),
      `값` = c(mean(last$cortisol_total),
               o$cortisol_total[which.min(abs(o$time - 56))],
               o$cortisol_total[which.min(abs(o$time - 72))],
               o$LNSC_nmol[which.min(abs(o$time - 72))],
               mean(last$ACTH_pg), tail(cs_ufc(o)$UFC, 1),
               100 * mean(last$free_fraction), mean(last$adrenal_mass),
               mean(last$glucose), mean(last$hba1c), mean(last$sbp),
               mean(last$potassium), mean(last$bmd_T), mean(last$lymph)))
  }, digits = 2)

  output$tbl_dx <- renderTable({
    o <- base_sim()
    ufc <- tail(cs_ufc(o)$UFC, 1)
    ln <- o$LNSC_nmol[which.min(abs(o$time - 72))]
    d1 <- cs_dst(pars(), baseline(), 1)
    acth <- mean(o$ACTH_pg[o$time >= 48])
    tibble(
      `검사` = c("24 h UFC", "자정 타액 코르티솔", "1 mg 야간 DST",
                 "혈장 ACTH"),
      `결과` = c(sprintf("%.1f ug/24h", ufc), sprintf("%.1f nmol/L", ln),
                 sprintf("%.2f ug/dL", d1$cortisol_post),
                 sprintf("%.1f pg/mL", acth)),
      `기준` = c("< 50", "< 4.0", "< 1.8", "10-46"),
      `판정` = c(ifelse(ufc > 50, "양성 (비정상)", "정상"),
                 ifelse(ln > 4, "양성 (비정상)", "정상"),
                 ifelse(d1$cortisol_post > 1.8, "비억제 (양성)", "억제 (정상)"),
                 ifelse(acth < 5, "ACTH 비의존성",
                        ifelse(acth > 46, "ACTH 의존성 (상승)", "범위 내"))))
  })

  output$p_profile <- renderPlot({
    o <- base_sim()
    d <- o %>% select(time, `혈청 코르티솔 (ug/dL)` = cortisol_total,
                      `ACTH (pg/mL)` = ACTH_pg,
                      `타액 코르티솔 (nmol/L)` = LNSC_nmol) %>%
      pivot_longer(-time)
    ggplot(d, aes(time %% 24, value, group = floor(time / 24))) +
      geom_line(colour = "#1565C0") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "시각 (clock hour)", y = NULL,
           title = "기저 일주기 프로파일 (baseline circadian profile)") + THEME
  })

  # ---------------------------------------------------------------- tab 2 ----
  output$p_hpa <- renderPlot({
    o <- sim()
    d <- o %>% select(time, `혈청 코르티솔 (ug/dL)` = cortisol_total,
                      `유리 코르티솔 (ug/dL)` = cortisol_free,
                      `ACTH (pg/mL)` = ACTH_pg,
                      `부신 질량 (상대)` = adrenal_mass,
                      `정상 코르티코트로프` = corticotrophs,
                      `핵 GR` = GR_nuclear) %>%
      pivot_longer(-time)
    ggplot(d, aes(time / 24, value)) + geom_line(colour = "#C62828") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "치료 경과 (일)", y = NULL, title = "A. HPA 축 동역학") + THEME
  })

  output$p_pk <- renderPlot({
    o <- sim()
    v <- c(pasireotide = "pas_ngmL", ketoconazole = "keto_ugmL",
           metyrapone = "mety_ugmL", osilodrostat = "osi_ugmL",
           mifepristone = "mife_ugmL", cabergoline = "cab_ngmL")
    if (input$drug == "none") {
      return(ggplot() + annotate("text", 0, 0, label = "약물 없음") +
               theme_void())
    }
    ggplot(o %>% filter(time <= 14 * 24),
           aes(time / 24, .data[[v[[input$drug]]]])) +
      geom_line(colour = "#2E7D32") +
      labs(x = "일", y = "혈장 농도",
           title = paste0("B. ", input$drug, " PK (처음 14일)")) + THEME
  })

  # ---------------------------------------------------------------- tab 3 ----
  output$p_steroid <- renderPlot({
    o <- sim()
    d <- o %>% select(time, `코르티솔 (ug/dL)` = cortisol_total,
                      `11-데옥시코르티솔 (ug/dL)` = S11D_ugdL,
                      `DOC (ng/dL)` = DOC_ngdL,
                      `DHEAS (ug/dL)` = DHEAS_ugdL,
                      `CYP11B1 차단율` = E_11b_block,
                      `상류(CYP17/11A1) 차단율` = E_up_block) %>%
      pivot_longer(-time)
    ggplot(d, aes(time / 24, value)) + geom_line(colour = "#6A1B9A") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "일", y = NULL,
           title = "부신 스테로이드 생합성과 효소 차단") + THEME
  })

  output$tbl_steroid <- renderTable({
    o <- sim()
    tibble(`지표` = c("CYP11B1 차단율 (말기)", "상류 효소 차단율 (말기)",
                      "11-데옥시코르티솔 (ug/dL)", "DOC (ng/dL)",
                      "DHEAS (ug/dL)", "MR 활성 초과분"),
           `값` = c(cs_tail(o, "E_11b_block"), cs_tail(o, "E_up_block"),
                    cs_tail(o, "S11D_ugdL"), cs_tail(o, "DOC_ngdL"),
                    cs_tail(o, "DHEAS_ugdL"), cs_tail(o, "mr_excess")))
  }, digits = 3)

  # ---------------------------------------------------------------- tab 4 ----
  output$p_ufc <- renderPlot({
    u <- cs_ufc(sim())
    ggplot(u, aes(day, UFC)) + geom_line(colour = "#1565C0", linewidth = 1) +
      geom_hline(yintercept = CS_ULN_UFC, linetype = "dashed",
                 colour = "firebrick") +
      annotate("text", x = 1, y = CS_ULN_UFC * 1.08, hjust = 0, size = 3.5,
               label = "정상 상한 50 ug/24h") +
      labs(x = "일", y = "24시간 요중 유리 코르티솔 (ug/24h)",
           title = "치료 중 UFC 추이") + THEME
  })

  output$tbl_endpoints <- renderTable({
    o <- sim(); b <- base_sim(); u <- cs_ufc(o)
    ue <- mean(tail(u$UFC, 7)); ub <- tail(cs_ufc(b)$UFC, 1)
    tibble(`엔드포인트` = c("기저 UFC (ug/24h)", "말기 UFC (ug/24h)",
                            "UFC 변화 (%)", "생화학적 관해 (UFC <= ULN)",
                            "도달 용량", "말기 혈청 코르티솔 (ug/dL)",
                            "말기 ACTH (pg/mL)", "말기 공복 혈당 (mmol/L)",
                            "말기 수축기 혈압 (mmHg)", "말기 혈청 칼륨 (mmol/L)",
                            "케토코나졸 간독성 지수"),
           `값` = c(sprintf("%.1f", ub), sprintf("%.1f", ue),
                    sprintf("%+.1f", 100 * (ue - ub) / ub),
                    ifelse(ue <= CS_ULN_UFC, "예 (controlled)", "아니오"),
                    sprintf("%g", attr(o, "final_dose") %||% 0),
                    sprintf("%.2f", cs_tail(o, "cortisol_total")),
                    sprintf("%.1f", cs_tail(o, "ACTH_pg")),
                    sprintf("%.2f", cs_tail(o, "glucose")),
                    sprintf("%.1f", cs_tail(o, "sbp")),
                    sprintf("%.2f", cs_tail(o, "potassium")),
                    sprintf("%.3f", cs_tail(o, "hep_index"))))
  })

  # ---------------------------------------------------------------- tab 5 ----
  compare <- eventReactive(input$run, {
    p <- pars(); bl <- baseline(); wk <- min(input$weeks, 24)
    mid <- list(pasireotide = 600, ketoconazole = 400, metyrapone = 750,
                osilodrostat = 5, mifepristone = 600, cabergoline = 1.0)
    withProgress(message = "시나리오 비교 계산 중 ...", value = 0.5, {
      out <- lapply(names(mid), function(d) {
        spec <- CS_DRUGS[[d]]
        cs_run(p, bl, cs_dose(mid[[d]], spec$cmt, spec$ii, wk * 7),
               days = wk * 7, delta = 2, label = d)
      })
      names(out) <- names(mid)
      out
    })
  }, ignoreNULL = FALSE)

  output$p_compare <- renderPlot({
    cmp <- compare()
    d <- bind_rows(lapply(names(cmp), function(n)
      cs_ufc(cmp[[n]]) %>% mutate(drug = n)))
    ggplot(d, aes(day, UFC, colour = drug)) + geom_line(linewidth = 0.9) +
      geom_hline(yintercept = CS_ULN_UFC, linetype = "dashed") +
      labs(x = "일", y = "UFC (ug/24h)",
           title = "약물별 UFC 반응 (고정 중간 용량)") + THEME
  })

  output$tbl_compare <- renderTable({
    cmp <- compare()
    bind_rows(lapply(names(cmp), function(n) {
      o <- cmp[[n]]; u <- cs_ufc(o)
      tibble(`약물` = n,
             `말기 UFC` = mean(tail(u$UFC, 5)),
             `코르티솔` = cs_tail(o, "cortisol_total", 48),
             `ACTH` = cs_tail(o, "ACTH_pg", 48),
             `혈당` = cs_tail(o, "glucose", 48),
             `수축기 BP` = cs_tail(o, "sbp", 48),
             `칼륨` = cs_tail(o, "potassium", 48),
             `관해` = ifelse(mean(tail(u$UFC, 5)) <= CS_ULN_UFC, "O", "X"))
    }))
  }, digits = 2)

  # ---------------------------------------------------------------- tab 6 ----
  output$p_biomarker <- renderPlot({
    o <- sim()
    d <- o %>% select(time, `핵 GR (relative)` = GR_nuclear,
                      `GR 전사 산물` = GR_output,
                      `유리분율 (%)` = free_fraction,
                      `타액 코르티솔 (nmol/L)` = LNSC_nmol,
                      `MR 활성 초과` = mr_excess,
                      `림프구 (10^9/L)` = lymph) %>%
      mutate(`유리분율 (%)` = 100 * `유리분율 (%)`) %>%
      pivot_longer(-time)
    ggplot(d, aes(time / 24, value)) + geom_line(colour = "#00695C") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "일", y = NULL, title = "바이오마커 패널") + THEME
  })

  output$tbl_dst <- renderTable({
    p <- pars(); bl <- baseline()
    bind_rows(cs_dst(p, bl, 1) %>% mutate(`검사` = "1 mg 야간 DST"),
              cs_dst(p, bl, 8) %>% mutate(`검사` = "8 mg 고용량 DST")) %>%
      transmute(`검사` = `검사`,
                `기저 08:00 코르티솔` = cortisol_base,
                `투여 후 08:00 코르티솔` = cortisol_post,
                `억제율 (%)` = suppression_pct,
                `판정` = ifelse(non_suppressed, "비억제", "억제"))
  }, digits = 2)

  # ---------------------------------------------------------------- tab 7 ----
  output$p_metab <- renderPlot({
    o <- sim()
    d <- o %>% select(time, `혈당 (mmol/L)` = glucose,
                      `인슐린 (uU/mL)` = insulin,
                      `인슐린 감수성 (상대)` = insulin_sens,
                      `HbA1c (%)` = hba1c,
                      `내장지방 (kg)` = vat_kg,
                      `제지방량 (kg)` = lbm_kg,
                      `요추 T-score` = bmd_T,
                      `수축기 혈압 (mmHg)` = sbp,
                      `혈청 칼륨 (mmol/L)` = potassium) %>%
      pivot_longer(-time)
    ggplot(d, aes(time / 24, value)) + geom_line(colour = "#EF6C00") +
      facet_wrap(~name, scales = "free_y") +
      labs(x = "일", y = NULL, title = "대사·심혈관·골 합병증") + THEME
  })

  # ---------------------------------------------------------------- tab 8 ----
  pop <- eventReactive(input$run_pop, {
    drug <- input$drug
    drug_arg <- NULL
    if (drug != "none") drug_arg <- drug
    dose_arg <- NULL
    if (!isTRUE(input$titrate) && drug != "none") {
      dose_arg <- as.numeric(input$dose)
    }
    withProgress(message = "가상 시험 실행 중 (수 분 소요) ...", value = 0.3, {
      cs_vtrial(n = input$npat, drug = drug_arg,
                weeks = min(input$weeks, 24), fixed_dose = dose_arg)
    })
  })

  output$tbl_pop <- renderTable({
    v <- pop()
    tibble(`지표` = c("환자 수", "기저 UFC 중앙값 (ug/24h)",
                      "기저 UFC 중앙값 (x ULN)", "말기 UFC 중앙값 (ug/24h)",
                      "UFC 변화 중앙값 (%)", "생화학적 관해율 (%)",
                      "부분 반응률 (%)", "혈당 반응률 (%)",
                      "혈압 반응률 (%)", "저칼륨혈증 (K<3.5, %)"),
           `값` = c(nrow(v), median(v$UFC_base),
                    median(v$UFC_base) / CS_ULN_UFC, median(v$UFC_end),
                    median(v$pct_change), 100 * mean(v$controlled),
                    100 * mean(v$partial), 100 * mean(v$glu_resp),
                    100 * mean(v$sbp_resp), 100 * mean(v$k_end < 3.5)))
  }, digits = 1)

  output$p_pop <- renderPlot({
    v <- pop()
    d <- v %>% select(ID, `기저` = UFC_base, `말기` = UFC_end) %>%
      pivot_longer(-ID, names_to = "tp", values_to = "UFC") %>%
      mutate(tp = factor(tp, levels = c("기저", "말기")))
    ggplot(d, aes(tp, UFC, group = ID)) +
      geom_line(alpha = 0.35, colour = "grey30") +
      geom_point(aes(colour = UFC <= CS_ULN_UFC), size = 1.8) +
      scale_y_log10() +
      scale_colour_manual(values = c(`TRUE` = "#2E7D32", `FALSE` = "#C62828"),
                          labels = c("ULN 초과", "ULN 이하")) +
      geom_hline(yintercept = CS_ULN_UFC, linetype = "dashed") +
      labs(x = NULL, y = "UFC (ug/24h, log scale)",
           title = "가상 집단의 개별 UFC 반응") + THEME
  })
}

`%||%` <- function(a, b) if (is.null(a)) b else a

shinyApp(ui, server)
