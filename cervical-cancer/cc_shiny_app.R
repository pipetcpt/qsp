## =============================================================================
## Cervical Cancer QSP — Shiny dashboard (v2, 2026-12-14)
## Sources cc_mrgsolve_model.R (single source of truth for the ODE model).
## Run from the cervical-cancer/ directory:  shiny::runApp("cc_shiny_app.R")
## =============================================================================
library(shiny)
library(shinydashboard)

app_dir <- if (file.exists("cc_mrgsolve_model.R")) "." else "cervical-cancer"
CC_DIR <- app_dir
source(file.path(app_dir, "cc_mrgsolve_model.R"), local = FALSE)
calib_file <- file.path(app_dir, "cc_calibration.csv")

arm_choices <- c(
  "LACC: RT alone" = "rt_alone",
  "LACC: cisplatin CCRT" = "ccrt",
  "LACC: CCRT + pembrolizumab (KEYNOTE-A18)" = "ccrt_pembro",
  "R/M 1L: cisplatin-paclitaxel (GOG-240)" = "chemo",
  "R/M 1L: + bevacizumab (GOG-240)" = "chemo_bev",
  "R/M 1L: + pembrolizumab + bev (KEYNOTE-826)" = "chemo_pembro",
  "R/M 2L: tisotumab vedotin (innovaTV 301)" = "tv",
  "R/M 2L: investigator-choice chemo" = "ic_chemo",
  "R/M 2L: pembrolizumab (KEYNOTE-158)" = "pembro",
  "Untreated" = "untreated")
lacc_arms <- c("rt_alone", "ccrt", "ccrt_pembro")
pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666", "#1f78b4", "#000000")

ui <- dashboardPage(
  skin = "red",
  dashboardHeader(title = "자궁경부암 QSP v2"),
  dashboardSidebar(
    width = 290,
    sidebarMenu(
      menuItem("① 환자 프로파일", tabName = "patient", icon = icon("user")),
      menuItem("② 약물 PK", tabName = "pk", icon = icon("pills")),
      menuItem("③ PD 주요지표", tabName = "pd", icon = icon("flask")),
      menuItem("④ 임상 엔드포인트", tabName = "clinical", icon = icon("chart-line")),
      menuItem("⑤ 시나리오 비교 (가상 임상)", tabName = "scenario", icon = icon("layer-group")),
      menuItem("⑥ 바이오마커", tabName = "biomarker", icon = icon("microscope")),
      menuItem("⑦ 검증 결과", tabName = "valid", icon = icon("check"))
    ),
    selectInput("arm", "치료 (typical patient)", arm_choices, selected = "ccrt"),
    sliderInput("V0", "종양 부피 V0 (cm³)", 5, 200, 40, step = 5),
    sliderInput("G", "성장 속도 G (1/d, 50 cm³ 기준)", 0.003, 0.04, round(cc_pop$G_med, 4), step = 0.001),
    sliderInput("RFR", "화학요법 내성 분획", 0, 0.9, round(cc_pop$R1L, 2), step = 0.01),
    sliderInput("ALPHA", "방사선 감수성 α (1/Gy)", 0.1, 0.6, round(cc_pop$ALPHA_mu, 2), step = 0.01),
    sliderInput("KICI", "면역 살해능 K_ICI (1/d)", 0, 0.05, round(cc_pop$KICI_med, 4), step = 0.001),
    selectInput("CPS", "PD-L1 CPS", c("CPS ≥ 1" = 1, "CPS < 1" = 0.35)),
    sliderInput("OB0", "잠재 원격 미세전이 log10(cm³)", -9, -1, -7, step = 0.5),
    sliderInput("days", "시뮬레이션 기간 (일)", 120, 1460, 730, step = 30)
  ),
  dashboardBody(
    tabItems(
      tabItem("patient",
        fluidRow(valueBoxOutput("vb_setting"), valueBoxOutput("vb_v0"), valueBoxOutput("vb_tcp")),
        fluidRow(box(width = 6, title = "환자 및 치료 요약", tableOutput("tbl_patient")),
                 box(width = 6, title = "치료 일정 (투여 이벤트)", tableOutput("tbl_doses")))),
      tabItem("pk",
        fluidRow(box(width = 6, title = "시스플라틴 (유리형) / Pt-DNA 부가물", plotOutput("pk_cis", height = 280)),
                 box(width = 6, title = "파클리탁셀", plotOutput("pk_pac", height = 280))),
        fluidRow(box(width = 6, title = "단클론항체: 베바시주맙 · 펨브롤리주맙 · 티소투맙 베도틴", plotOutput("pk_mab", height = 280)),
                 box(width = 6, title = "방사선: 누적 선량과 재증식 신호", plotOutput("pk_rt", height = 280)))),
      tabItem("pd",
        fluidRow(box(width = 6, title = "종양 구획 (감수성 · 내성 · 사멸 중)", plotOutput("pd_tumor", height = 300)),
                 box(width = 6, title = "내성 클론 분획", plotOutput("pd_frac", height = 300))),
        fluidRow(box(width = 6, title = "PD-1 수용체 점유율 · CD8 효과기", plotOutput("pd_immune", height = 260)),
                 box(width = 6, title = "PD 요약", tableOutput("tbl_pd")))),
      tabItem("clinical",
        fluidRow(box(width = 7, title = "RECIST 직경비 (구 등가)", plotOutput("cl_recist", height = 320)),
                 box(width = 5, title = "Typical-patient 엔드포인트", tableOutput("tbl_endpoints"))),
        fluidRow(box(width = 12, title = "부피 (전체 · 생존세포 · 잠재 전이)", plotOutput("cl_volume", height = 260)))),
      tabItem("scenario",
        fluidRow(box(width = 12,
          checkboxGroupInput("sc_arms", "비교할 치료군", arm_choices[arm_choices != "untreated"],
                             selected = c("chemo", "chemo_bev", "chemo_pembro"), inline = TRUE),
          sliderInput("sc_n", "가상 환자 수 / 군", 50, 400, 100, step = 50),
          actionButton("sc_run", "가상 임상시험 실행", icon = icon("play")))),
        fluidRow(box(width = 6, title = "무진행생존 (Kaplan-Meier)", plotOutput("sc_pfs", height = 320)),
                 box(width = 6, title = "전체생존 (Kaplan-Meier)", plotOutput("sc_os", height = 320))),
        fluidRow(box(width = 12, title = "요약", tableOutput("tbl_scenario")))),
      tabItem("biomarker",
        fluidRow(box(width = 6, title = "혈청 SCC-Ag (반감기 2.2 h)", plotOutput("bm_scc", height = 280)),
                 box(width = 6, title = "순환 HPV DNA (ctHPV)", plotOutput("bm_ct", height = 280))),
        fluidRow(box(width = 6, title = "혈장 VEGF-A (유리형 · 총량)", plotOutput("bm_vegf", height = 280)),
                 box(width = 6, title = "바이오마커 요약", tableOutput("tbl_bm")))),
      tabItem("valid",
        fluidRow(box(width = 12, title = "cc_validation.R 결과 (cc_calibration.csv)", tableOutput("tbl_valid"))))
    )
  )
)

server <- function(input, output, session) {
  setting <- reactive(if (input$arm %in% lacc_arms) "LACC" else if (input$arm %in% c("tv", "ic_chemo", "pembro")) "R/M 2L" else if (input$arm == "untreated") "untreated" else "R/M 1L")

  sim <- reactive({
    ob <- if (input$arm %in% lacc_arms) 10^input$OB0 else 0
    vp <- data.frame(ID = 1, G = input$G, RFR = input$RFR, K_ICI = input$KICI, K_CLR = cc_pop$KCLR_med,
                     SCC_P = 0.125, V0 = input$V0, ALPHA = input$ALPHA, OB0 = ob)
    run_arm(vp, input$arm, end = input$days, delta = 1, CPSF = as.numeric(input$CPS))
  })
  doses <- reactive({ d <- regimen(input$arm); if (is.null(d)) data.frame() else d })

  lplot <- function(x, ys, cols, ylab, log = "", legend = NULL, ...) {
    d <- sim(); yl <- range(unlist(d[ys]), na.rm = TRUE)
    if (log == "y") { pos <- unlist(d[ys]); pos <- pos[is.finite(pos) & pos > 0]; yl <- c(max(min(pos), max(pos) * 1e-12), max(pos)) }
    plot(d$time, d[[ys[1]]], type = "l", col = cols[1], lwd = 2, xlab = "Day", ylab = ylab, ylim = yl, log = log, ...)
    if (length(ys) > 1) for (k in 2:length(ys)) lines(d$time, d[[ys[k]]], col = cols[k], lwd = 2)
    if (!is.null(legend)) legend("topright", legend, col = cols, lwd = 2, bty = "n", cex = 0.85)
  }

  output$vb_setting <- renderValueBox(valueBox(setting(), "치료 상황", icon = icon("hospital"), color = "red"))
  output$vb_v0 <- renderValueBox(valueBox(sprintf("%.0f cm³", input$V0), "기저 종양 부피", icon = icon("circle"), color = "purple"))
  output$vb_tcp <- renderValueBox({
    d <- sim(); v <- if (input$arm %in% lacc_arms) sprintf("%.1f %%", 100 * exp(-RHO * min(d$VA_VIA))) else "—"
    valueBox(v, "국소 종양 조절 확률 (Poisson TCP)", icon = icon("bullseye"), color = "green")
  })
  output$tbl_patient <- renderTable(data.frame(
    `항목` = c("치료", "V0 (cm³)", "G (1/d)", "배가시간 (50 cm³, d)", "내성 분획", "α (1/Gy)", "α/β (Gy)", "K_ICI", "PD-L1"),
    `값` = c(names(arm_choices)[arm_choices == input$arm], input$V0, input$G, round(log(2) / input$G),
          input$RFR, input$ALPHA, 10, input$KICI, ifelse(input$CPS == "1", "CPS ≥ 1", "CPS < 1"))))
  output$tbl_doses <- renderTable({
    d <- doses(); if (!nrow(d)) return(data.frame(note = "투여 없음"))
    d %>% group_by(cmt) %>% summarise(n = n(), first_day = min(time), last_day = max(time), amount = paste(unique(round(amt, 1)), collapse = "/"), .groups = "drop") %>% as.data.frame()
  })

  output$pk_cis <- renderPlot({ lplot(, c("C_CIS", "ADD"), pal[1:2], "mg/L | adduct units", legend = c("free cisplatin", "Pt-DNA adducts")) })
  output$pk_pac <- renderPlot({ lplot(, "C_PAC", pal[3], "mg/L"); abline(h = 0.0427, lty = 2) })
  output$pk_mab <- renderPlot({ lplot(, c("C_BEV", "C_PEM", "C_ADC"), pal[4:6], "mg/L", legend = c("bevacizumab", "pembrolizumab", "tisotumab vedotin")) })
  output$pk_rt <- renderPlot({ lplot(, c("CUMD", "REG"), pal[7:8], "Gy | signal", legend = c("cumulative dose", "repopulation signal")) })

  output$pd_tumor <- renderPlot({ lplot(, c("AS", "AR", "AD"), pal[1:3], "cm³", log = "y", legend = c("sensitive", "resistant", "dying")) })
  output$pd_frac <- renderPlot({ lplot(, "FRAC_R", pal[4], "resistant / viable") })
  output$pd_immune <- renderPlot({ lplot(, c("PD1_RO", "EFF"), pal[5:6], "fraction | relative", legend = c("PD-1 occupancy", "CD8 effector")) })
  output$tbl_pd <- renderTable({
    d <- sim(); data.frame(`지표` = c("최저 생존세포 (cm³)", "최대 Pt-DNA 부가물", "최대 PD-1 점유율", "최소 유리 VEGF (pg/mL)", "누적 방사선량 (Gy)"),
      `값` = signif(c(min(d$VA_VIA), max(d$ADD), max(d$PD1_RO), min(d$VEGF_FREE), max(d$CUMD)), 3))
  })

  output$cl_recist <- renderPlot({
    lplot(, "D_RATIO", pal[1], "D / D0"); abline(h = c(0.7, 1), lty = c(2, 3), col = c("darkgreen", "grey"))
    legend("topright", c("PR threshold 0.7", "baseline"), lty = c(2, 3), col = c("darkgreen", "grey"), bty = "n")
  })
  output$tbl_endpoints <- renderTable({
    d <- sim(); dr <- d$D_RATIO; nad <- cummin(dr)
    pd <- d$time[which(dr >= 1.2 * c(1, head(nad, -1)) & d$time > 0)[1]]
    data.frame(`지표` = c("최대 직경 감소 (%)", "RECIST 반응", "진행 시점 (일, 연속 평가)", "생존세포 최저치 (cm³)", "국소 조절 확률 TCP"),
      `값` = c(round(100 * (1 - min(dr)), 1), ifelse(min(dr) <= 0.7, "PR/CR", ifelse(is.na(pd) || pd > 60, "SD", "PD")),
            ifelse(is.na(pd), "> horizon", pd), signif(min(d$VA_VIA), 3),
            ifelse(input$arm %in% lacc_arms, sprintf("%.3f", exp(-RHO * min(d$VA_VIA))), "—")))
  })
  output$cl_volume <- renderPlot({ lplot(, c("VA_TOT", "VA_VIA", "OB"), pal[1:3], "cm³", log = "y", legend = c("site A total", "site A viable", "occult distant")) })

  trial <- eventReactive(input$sc_run, {
    n <- input$sc_n; res <- list()
    withProgress(message = "가상 임상시험", value = 0, {
      for (a in input$sc_arms) {
        incProgress(1 / length(input$sc_arms), detail = a)
        if (a %in% lacc_arms) {
          r <- trial_lacc(make_vpop(n, "LACC", seed = 7), a)
        } else {
          vp <- make_vpop(n, if (a %in% c("tv", "ic_chemo", "pembro")) "RM2L" else "RM1L", seed = 7)
          bf <- if (a == "chemo_pembro") rep(TRUE, n) else NULL
          r <- trial_rm(vp, a, q = 42, confirm = a %in% c("tv", "ic_chemo", "pembro", "chemo_pembro"), bev = bf)
        }
        res[[a]] <- r
      }
    })
    res
  }, ignoreNULL = FALSE)
  kmplot <- function(v) {
    res <- trial(); if (!length(res)) return(invisible())
    plot(NA, xlim = c(0, 36), ylim = c(0, 1), xlab = "Months", ylab = toupper(v))
    i <- 0
    for (a in names(res)) { i <- i + 1; r <- res[[a]]
      f <- survfit(Surv(r[[v]] / 30.4375, r[[paste0(v, "_ev")]]) ~ 1); lines(f, col = pal[i], lwd = 2, conf.int = FALSE) }
    legend("topright", names(arm_choices)[match(names(res), arm_choices)], col = pal[seq_along(res)], lwd = 2, bty = "n", cex = 0.8)
  }
  output$sc_pfs <- renderPlot(kmplot("pfs"))
  output$sc_os <- renderPlot(kmplot("os"))
  output$tbl_scenario <- renderTable({
    res <- trial(); if (!length(res)) return(data.frame(note = "실행 버튼을 누르세요"))
    bind_rows(lapply(names(res), function(a) { r <- res[[a]]
      data.frame(arm = names(arm_choices)[arm_choices == a],
                 ORR_pct = if ("resp" %in% names(r)) round(100 * mean(r$resp), 1) else NA,
                 mPFS_mo = round(km_median(r$pfs, r$pfs_ev) / 30.4375, 1),
                 PFS24_pct = round(100 * km_at(r$pfs, r$pfs_ev, 730), 1),
                 mOS_mo = round(km_median(r$os, r$os_ev) / 30.4375, 1)) }))
  })

  output$bm_scc <- renderPlot({ lplot(, "SCC", pal[1], "ng/mL", log = "y"); abline(h = 1.5, lty = 2) })
  output$bm_ct <- renderPlot({ lplot(, "CTH", pal[2], "copies/mL", log = "y") })
  output$bm_vegf <- renderPlot({ lplot(, c("VEGF_FREE", "VEGFT"), pal[3:4], "pg/mL", log = "y", legend = c("free", "total")) })
  output$tbl_bm <- renderTable({
    d <- sim(); data.frame(`지표` = c("SCC-Ag 기저 (ng/mL)", "SCC-Ag 최저", "ctHPV 기저 (copies/mL)", "ctHPV 최고", "ctHPV 최고 시점 (일)", "유리 VEGF 최저 (pg/mL)"),
      `값` = signif(c(d$SCC[1], min(d$SCC), d$CTH[1], max(d$CTH), d$time[which.max(d$CTH)], min(d$VEGF_FREE)), 3))
  })
  output$tbl_valid <- renderTable({
    if (!file.exists(calib_file)) return(data.frame(note = "cc_calibration.csv 없음 — Rscript cc_validation.R 실행"))
    read.csv(calib_file)[, c("id", "group", "check", "model", "target", "role", "source", "pass")]
  })
}

shinyApp(ui, server)
