## =============================================================================
## C3 Glomerulopathy QSP v2 — Shiny dashboard
## C3 신병증 QSP v2 — 대시보드
## Independent second build. Run from c3-glomerulopathy/second_build/:  shiny::runApp("c3g_shiny_app.R")
## Requires only shiny, mrgsolve and dplyr. The app sources the model file, so
## the dashboard and the validated model are the same code.
## =============================================================================
library(shiny)
app_dir <- if (file.exists("c3g_mrgsolve_model.R")) "." else "c3-glomerulopathy/second_build"
source(file.path(app_dir, "c3g_mrgsolve_model.R"), chdir = TRUE)
source(file.path(app_dir, "c3g_trials.R"), chdir = TRUE)

presets <- list(
  "C3GN, C3NeF-positive (typical trial patient)" = list(DAUT = 1.0, DGEN = 0.1, SURF = 0.5, IC = 0.1, W3 = 0.65),
  "DDD-like, high-titre C3NeF, very low C3"      = list(DAUT = 3.0, DGEN = 0.2, SURF = 0.6, IC = 0.05, W3 = 0.75),
  "C3GN, CFH/CFHR genetic, normal C3"            = list(DAUT = 0, DGEN = 0.06, SURF = 0.9, IC = 0.1, W3 = 0.65),
  "C3GN with high terminal activity (C5NeF)"     = list(DAUT = 1.0, DGEN = 0.1, SURF = 0.5, IC = 0.1, W3 = 0.45),
  "Primary IC-MPGN"                              = list(DAUT = 0.2, DGEN = 0.05, SURF = 0.25, IC = 1.0, W3 = 0.65)
)
cols <- c("#1b6ca8", "#d1495b", "#2e933c", "#edae49", "#7b2cbf", "#00798c", "#6c757d", "#a44a3f")

ui <- fluidPage(
  titlePanel("C3 Glomerulopathy QSP model v2 (second build) · C3 신병증 QSP 모델"),
  sidebarLayout(
    sidebarPanel(width = 3,
      selectInput("preset", "Phenotype / 표현형", names(presets)),
      selectInput("reg", "Regimen / 치료", c3g_regimens, selected = "Iptacopan 200 mg BID"),
      sliderInput("horizon", "Horizon (days)", 90, 3650, 730, step = 30),
      sliderInput("start", "Treatment start (day)", 0, 365, 0, step = 7),
      numericInput("stopat", "Stop treatment at day (0 = never)", 0, min = 0, step = 30),
      sliderInput("egfr0", "Nephron fraction at start (sets eGFR)", 0.2, 1, 0.65, step = 0.05),
      sliderInput("knm", "Progression multiplier", 0.3, 3, 1, step = 0.1),
      checkboxInput("bgis", "On stable background MMF/steroid", FALSE),
      checkboxInput("tx", "New kidney allograft (recurrence)", FALSE),
      numericInput("wt", "Weight (kg)", 70, 30, 150),
      helpText("Time unit: day. See c3g_validation_report.md for what is and is not calibrated.")
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("Patient profile · 환자", br(), tableOutput("profile"), plotOutput("p_drive", height = 300)),
        tabPanel("PK · 약동학", plotOutput("p_pk", height = 520)),
        tabPanel("Complement · 보체", plotOutput("p_comp", height = 520)),
        tabPanel("Kidney PD · 신장", plotOutput("p_kid", height = 520)),
        tabPanel("Clinical endpoints · 임상", plotOutput("p_clin", height = 380), tableOutput("t_clin")),
        tabPanel("Scenario comparison · 시나리오",
                 checkboxGroupInput("cmp", NULL, c3g_regimens, inline = TRUE,
                   selected = c("Supportive care (RAASi)", "Iptacopan 200 mg BID",
                                "Pegcetacoplan 1080 mg twice weekly", "Eculizumab (900 mg qw x4, 1200 mg q2w)")),
                 plotOutput("p_cmp", height = 420), tableOutput("t_cmp")),
        tabPanel("Biomarkers · 바이오마커", plotOutput("p_bio", height = 380), tableOutput("t_bio")),
        tabPanel("Virtual trials · 가상임상",
                 selectInput("trial", NULL, c("APPEAR-C3G (iptacopan vs placebo)", "VALIANT (pegcetacoplan vs placebo)",
                                              "ACCOLADE (avacopan vs placebo)")),
                 numericInput("ntrial", "Patients per arm", 60, 20, 300),
                 actionButton("run_trial", "Run"), br(), br(), tableOutput("t_trial")),
        tabPanel("Calibration · 보정", tableOutput("t_calib"))
      )
    )
  )
)

server <- function(input, output, session) {
  pars <- reactive({
    p <- presets[[input$preset]]
    c(p, list(NEPH0 = input$egfr0, FIB0 = 0.5 * (1 - input$egfr0), KNM = input$knm, WT = input$wt,
              BG_B = if (isTRUE(input$bgis)) 0.5 else 0, BG_I = if (isTRUE(input$bgis)) 0.2 else 0,
              TX = as.numeric(isTRUE(input$tx)), GFRM = if (isTRUE(input$tx)) 75 else 110))
  })
  run1 <- function(reg) {
    stp <- if (is.null(input$stopat) || input$stopat <= 0) input$horizon else input$stopat
    c3g_sim(pars(), reg, days = input$horizon, delta = if (input$horizon > 800) 2 else 0.5,
            t0 = min(input$start, input$horizon - 1), stop_at = max(stp, input$start + 1))
  }
  sim <- reactive(run1(input$reg))
  untr <- reactive(run1("Supportive care (RAASi)"))

  output$profile <- renderTable({
    o <- sim()[1, ]
    data.frame(Quantity = c("Fluid-phase AP dysregulation D", "Serum C3 (mg/dL)", "sC5b-9 (ng/mL)",
                            "C3 deposit score (0-12)", "Glomerular activity (rel.)", "UPCR (g/g)",
                            "eGFR (mL/min/1.73m2)", "IF/TA fraction"),
               Value = c(o$DRIVE, o$C3, o$SC5B9, o$SCORE, o$INF, o$UP, o$EGFR, o$FIB))
  }, digits = 2)
  output$p_drive <- renderPlot({
    o <- sim(); par(mar = c(4, 4, 1, 1))
    plot(o$time, o$DRIVE, type = "l", lwd = 2, col = cols[1], ylim = c(0, max(o$DRIVE, o$NEF, 0.1) * 1.1),
         xlab = "Day", ylab = "Relative")
    lines(o$time, o$NEF, col = cols[2], lwd = 2); lines(o$time, o$PB, col = cols[3], lty = 2)
    legend("topright", c("AP dysregulation D", "C3NeF titre", "Autoreactive B/plasmablast"), col = cols[1:3],
           lwd = 2, lty = c(1, 1, 2), bty = "n")
  })
  output$p_pk <- renderPlot({
    o <- sim(); par(mfrow = c(2, 1), mar = c(4, 4, 1, 1))
    cc <- c(CIPT = "iptacopan", CPEG = "pegcetacoplan", CECU = "eculizumab", CRAV = "ravulizumab",
            CAVA = "avacopan", CMPA = "MPA", CPRD = "prednisolone")
    on <- names(cc)[sapply(names(cc), function(k) max(o[[k]]) > 0)]
    if (!length(on)) { plot.new(); text(0.5, 0.5, "No study drug in this regimen") } else {
      plot(NA, xlim = range(o$time), ylim = c(1e-3, max(sapply(on, function(k) max(o[[k]]))) * 2), log = "y",
           xlab = "Day", ylab = "Plasma concentration (mg/L)")
      for (i in seq_along(on)) lines(o$time, pmax(o[[on[i]]], 1e-3), col = cols[i], lwd = 2)
      legend("bottomright", cc[on], col = cols[seq_along(on)], lwd = 2, bty = "n")
    }
    plot(o$time, o$IFB, type = "l", ylim = c(0, 1), col = cols[1], lwd = 2, xlab = "Day", ylab = "Target blockade")
    lines(o$time, o$IC3, col = cols[2], lwd = 2); lines(o$time, o$IC5, col = cols[3], lwd = 2)
    lines(o$time, o$IC5AR, col = cols[4], lwd = 2); lines(o$time, o$ISB, col = cols[5], lwd = 2, lty = 2)
    legend("right", c("factor B", "C3", "C5", "C5aR1", "B-cell suppression"), col = cols[1:5], lwd = 2,
           lty = c(1, 1, 1, 1, 2), bty = "n")
  })
  output$p_comp <- renderPlot({
    o <- sim(); u <- untr(); par(mfrow = c(2, 1), mar = c(4, 4, 1, 1))
    plot(o$time, o$C3, type = "l", lwd = 2, col = cols[1], ylim = c(0, 140), xlab = "Day", ylab = "Serum C3 (mg/dL)")
    lines(u$time, u$C3, col = "grey50", lty = 2); abline(h = 90, col = "grey80")
    plot(o$time, o$SC5B9, type = "l", lwd = 2, col = cols[2], ylim = c(0, max(o$SC5B9, u$SC5B9) * 1.1),
         xlab = "Day", ylab = "sC5b-9 (ng/mL)")
    lines(u$time, u$SC5B9, col = "grey50", lty = 2); abline(h = 244, col = "grey80")
    legend("topright", c(input$reg, "supportive care"), col = c(cols[2], "grey50"), lty = 1:2, bty = "n")
  })
  output$p_kid <- renderPlot({
    o <- sim(); u <- untr(); par(mfrow = c(3, 1), mar = c(4, 4, 1, 1))
    plot(o$time, o$SCORE, type = "l", lwd = 2, col = cols[1], ylim = c(0, 12), xlab = "", ylab = "C3 deposit score")
    lines(u$time, u$SCORE, col = "grey50", lty = 2)
    plot(o$time, o$INF, type = "l", lwd = 2, col = cols[2], ylim = c(0, max(o$INF, u$INF) * 1.1), xlab = "", ylab = "Activity")
    lines(u$time, u$INF, col = "grey50", lty = 2)
    plot(o$time, o$UP, type = "l", lwd = 2, col = cols[3], ylim = c(0, max(o$UP, u$UP) * 1.1), xlab = "Day", ylab = "UPCR (g/g)")
    lines(u$time, u$UP, col = "grey50", lty = 2)
  })
  output$p_clin <- renderPlot({
    o <- sim(); u <- untr(); par(mar = c(4, 4, 1, 1))
    plot(o$time, o$EGFR, type = "l", lwd = 2, col = cols[1], ylim = c(0, max(o$EGFR, u$EGFR) * 1.1),
         xlab = "Day", ylab = "eGFR (mL/min/1.73m2)")
    lines(u$time, u$EGFR, col = "grey50", lty = 2); abline(h = c(15, 30), col = "grey80")
    legend("topright", c(input$reg, "supportive care"), col = c(cols[1], "grey50"), lty = 1:2, bty = "n")
  })
  output$t_clin <- renderTable({
    o <- sim(); e <- o[nrow(o), ]; b <- o[1, ]
    t15 <- o$time[which(o$EGFR < 15)[1]]
    data.frame(Endpoint = c("UPCR change (%)", "eGFR change (mL/min)", "eGFR slope (mL/min/yr)",
                            "Day eGFR < 15", "Partial remission (>=50 % UPCR fall, <3.5 g/g)", "Complete remission (UPCR < 0.5)"),
               Value = c(sprintf("%.0f", 100 * (e$UP / b$UP - 1)), sprintf("%.1f", e$EGFR - b$EGFR),
                         sprintf("%.1f", 365 * (e$EGFR - b$EGFR) / max(1, e$time)),
                         if (is.na(t15)) "not reached" else sprintf("%.0f", t15),
                         ifelse(e$UP <= 0.5 * b$UP & e$UP < 3.5, "yes", "no"), ifelse(e$UP < 0.5, "yes", "no")))
  })
  cmp <- reactive({
    shiny::req(length(input$cmp) > 0)   # mrgsolve also exports req()
    lapply(setNames(input$cmp, input$cmp), run1)
  })
  output$p_cmp <- renderPlot({
    r <- cmp(); par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
    plot(NA, xlim = c(0, input$horizon), ylim = c(0, max(sapply(r, function(o) max(o$UP))) * 1.1), xlab = "Day", ylab = "UPCR (g/g)")
    for (i in seq_along(r)) lines(r[[i]]$time, r[[i]]$UP, col = cols[i], lwd = 2)
    plot(NA, xlim = c(0, input$horizon), ylim = c(0, 120), xlab = "Day", ylab = "eGFR")
    for (i in seq_along(r)) lines(r[[i]]$time, r[[i]]$EGFR, col = cols[i], lwd = 2)
    legend("bottomleft", names(r), col = cols[seq_along(r)], lwd = 2, bty = "n", cex = 0.8)
  })
  output$t_cmp <- renderTable({
    r <- cmp()
    do.call(rbind, lapply(names(r), function(nm) { o <- r[[nm]]; b <- o[1, ]; e <- o[nrow(o), ]
      i6 <- which.min(abs(o$time - 182))
      data.frame(Regimen = nm, `UPCR 6 mo (% change)` = 100 * (o$UP[i6] / b$UP - 1),
                 `UPCR end (% change)` = 100 * (e$UP / b$UP - 1), `C3 end` = e$C3,
                 `Deposit score end` = e$SCORE, `eGFR end` = e$EGFR, check.names = FALSE) }))
  }, digits = 1)
  output$p_bio <- renderPlot({
    o <- sim(); par(mfrow = c(1, 2), mar = c(4, 4, 1, 1))
    plot(o$C3, o$UP, type = "l", lwd = 2, col = cols[1], xlab = "Serum C3 (mg/dL)", ylab = "UPCR (g/g)")
    points(o$C3[1], o$UP[1], pch = 19); points(o$C3[nrow(o)], o$UP[nrow(o)], pch = 17)
    plot(o$time, 100 * o$JN, type = "l", lwd = 2, col = cols[2], ylim = c(0, max(100 * o$JN) * 1.1),
         xlab = "Day", ylab = "Glomerular C3 activation (% of reference)")
  })
  output$t_bio <- renderTable({
    o <- sim(); idx <- unique(sapply(c(0, 28, 91, 182, 365, input$horizon), function(t) which.min(abs(o$time - t))))
    data.frame(Day = o$time[idx], C3 = o$C3[idx], sC5b9 = o$SC5B9[idx], C3NeF = o$NEF[idx],
               `Deposit score` = o$SCORE[idx], UPCR = o$UP[idx], eGFR = o$EGFR[idx], check.names = FALSE)
  }, digits = 2)
  trial_res <- eventReactive(input$run_trial, {
    n <- input$ntrial
    if (grepl("APPEAR", input$trial)) { r <- trial_appear(n, 901)
      data.frame(Endpoint = c("UPCR GM ratio, iptacopan (6 mo)", "UPCR GM ratio, placebo (6 mo)", "Relative reduction (%)", "C3 GM ratio, iptacopan"),
                 Model = c(r$ipta$gmr, r$plac$gmr, 100 * (1 - r$rel), r$ipta$c3_gmr), Observed = c(0.698, 1.076, 35.1, NA))
    } else if (grepl("VALIANT", input$trial)) { r <- trial_valiant(n, 902)
      data.frame(Endpoint = c("UPCR GM ratio, pegcetacoplan (wk 26)", "UPCR GM ratio, placebo", "Relative reduction (%)",
                              ">=50 % UPCR fall, pegcetacoplan (%)", ">=50 % UPCR fall, placebo (%)"),
                 Model = c(r$peg$gmr, r$plac$gmr, 100 * (1 - r$rel), 100 * r$peg$resp50, 100 * r$plac$resp50),
                 Observed = c(0.328, 1.029, 68.1, 60, 5))
    } else { r <- trial_accolade(n, 903)
      data.frame(Endpoint = c("UPCR ratio avacopan/placebo (wk 26)", "Activity change difference (points of %)"),
                 Model = c(r$rel, 100 * r$dinf), Observed = c(NA, NA))
    }
  })
  output$t_trial <- renderTable(trial_res(), digits = 3)
  output$t_calib <- renderTable({
    f <- file.path(app_dir, "c3g_calibration.csv")
    if (file.exists(f)) read.csv(f, check.names = FALSE) else data.frame(Note = "Run c3g_validation.R first")
  })
}

shinyApp(ui, server)
