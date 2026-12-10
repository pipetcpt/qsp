## =============================================================================
## Adenomyosis — QSP dashboard (v2)
## -----------------------------------------------------------------------------
## Sources adeno_mrgsolve_model.R (v2, 40 ODE states, days), so the app and the
## validation script run exactly the same model.
##
## Tabs
##   1 Patient profile      presenting phenotype, derived Hb/iron, end-of-run summary
##   2 PK                   drug concentrations
##   3 PD key indicators    gonadotropins, serum and intralesional E2, ovulation, aromatase/PGE2
##   4 Clinical endpoints   dysmenorrhoea, pelvic pain, menstrual blood loss/PBAC, EHP-30
##   5 Uterus & lesion      uterine / adenomyotic volume, junctional zone, nerve fibres
##   6 Scenario comparison  the prebuilt scenarios side by side
##   7 Biomarkers           Hb, iron, CA125, BMD with reference ranges
##   8 Validation           adeno_calibration.csv written by adeno_validate()
##
## Run:  shiny::runApp("adenomyosis/adeno_shiny_app.R")
## Educational / research use only — not for clinical decision-making.
## =============================================================================

library(shiny)
library(mrgsolve)
library(ggplot2)

.adeno_dir <- if (file.exists("adeno_mrgsolve_model.R")) "." else "adenomyosis"
source(file.path(.adeno_dir, "adeno_mrgsolve_model.R"), local = FALSE)
mod <- adeno_load()
CAL_FILE <- file.path(.adeno_dir, "adeno_calibration.csv")

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(), legend.position = "bottom",
        strip.background = element_rect(fill = "grey92", colour = NA))
PAL <- c("#2c6fbb", "#c0392b", "#27884a", "#8e44ad", "#d98a00", "#16a085", "#7f8c8d", "#c2185b")

long <- function(d, vars, labels = vars) {
  do.call(rbind, lapply(seq_along(vars), function(i)
    data.frame(x = d$time / 7, value = d[[vars[i]]], var = labels[i])))
}
lineplot <- function(d, vars, labels, ylab, hl = NULL, title = NULL) {
  dd <- long(d, vars, labels); dd$var <- factor(dd$var, levels = labels)
  p <- ggplot(dd, aes(x, value, colour = var)) + geom_line(linewidth = 0.8) +
    scale_colour_manual(values = PAL, name = NULL) + labs(x = "Week", y = ylab, title = title) + THEME
  for (h in hl) p <- p + geom_hline(yintercept = h, linetype = 2, colour = "grey45", linewidth = 0.4)
  p
}

TREATMENTS <- c("None (natural history)", "NSAID + tranexamic acid on menses days", "Cyclic combined oral contraceptive",
                "Dienogest 2 mg", "LNG-IUS 52 mg", "Leuprolide 3.75 mg depot q4w", "Relugolix 40 mg",
                "Relugolix-CT (40 mg + E2 1 mg + NETA 0.5 mg)", "Elagolix 150 mg QD", "Elagolix 200 mg BID",
                "Linzagolix 200 mg -> 100 mg at wk 12", "Linzagolix 100 mg", "Letrozole 2.5 mg", "Mifepristone 10 mg")

# ---------------------------------------------------------------------------
# Inputs -> parameters / regimen
# ---------------------------------------------------------------------------
build_par <- function(input) {
  list(WT = input$wt, UV0 = input$uv0, MBL0 = input$mbl0, DYS0 = input$dys0, NMPP0 = input$nmpp0,
       PRRES = input$prres, IRON = input$iron)
}
build_reg <- function(input) {
  reg <- switch(input$tx,
    "None (natural history)" = list(),
    "NSAID + tranexamic acid on menses days" = list(ibu = list(), txa = list()),
    "Cyclic combined oral contraceptive" = list(coc = list()),
    "Dienogest 2 mg" = list(dng = list()),
    "LNG-IUS 52 mg" = list(ius = list()),
    "Leuprolide 3.75 mg depot q4w" = list(leu = list()),
    "Relugolix 40 mg" = list(rel = list()),
    "Relugolix-CT (40 mg + E2 1 mg + NETA 0.5 mg)" = list(rel_ct = list()),
    "Elagolix 150 mg QD" = list(ela = list(mg = 150, ii = 1)),
    "Elagolix 200 mg BID" = list(ela = list(mg = 200, ii = 0.5)),
    "Linzagolix 200 mg -> 100 mg at wk 12" = list(lnz = list(mg = 200, switch = c(84, 100))),
    "Linzagolix 100 mg" = list(lnz = list(mg = 100)),
    "Letrozole 2.5 mg" = list(let = list()),
    "Mifepristone 10 mg" = list(mif = list()))
  tw <- input$tx_weeks * 7
  for (k in names(reg)) if (is.null(reg[[k]]$days) && k != "ius") reg[[k]]$days <- tw
  if (input$tx == "Leuprolide 3.75 mg depot q4w") reg$leu$n <- ceiling(tw / 28)
  if (input$addback != "None" && !input$tx %in% c("None (natural history)")) {
    reg$addback <- switch(input$addback,
      "NETA 5 mg" = list(neta = 5, days = tw),
      "E2 1 mg + NETA 0.5 mg" = list(e2 = 1, neta = 0.5, days = tw))
  }
  if (isTRUE(input$nsaid_add) && input$tx != "NSAID + tranexamic acid on menses days") reg$ibu <- list()
  reg
}
build_surg <- function(input) {
  switch(input$surg, "None" = NULL,
         "Uterine artery embolisation" = list(day = 7 * input$surg_wk + 0.01, type = "uae"),
         "HIFU ablation" = list(day = 7 * input$surg_wk + 0.01, type = "hifu"),
         "Hysterectomy (ovaries conserved)" = list(day = 7 * input$surg_wk + 0.01, type = "hyst"))
}
run_user <- function(input) {
  par <- build_par(input); reg <- build_reg(input); surg <- build_surg(input)
  days <- 7 * input$weeks
  o <- adeno_run(mod, par, reg, days = days, delta = 0.5, surg = surg)
  o <- o[!duplicated(o$time, fromLast = TRUE), ]
  list(out = o, par = par, reg = reg, days = days)
}
cyc_stats <- function(o) {
  d <- max(o$time); w <- o[o$time > d - 28, ]
  list(mbl = adeno_cycle_mbl(o, d), dys = max(w$DYS_VAS), nmpp = mean(w$NMPP_VAS), e2 = mean(w$E2_tot))
}
cycle_table <- function(o) {
  ends <- seq(28, max(o$time), by = 28)
  data.frame(cycle = seq_along(ends), week = ends / 7,
             MBL = sapply(ends, function(e) adeno_cycle_mbl(o, e)),
             DYS = sapply(ends, function(e) max(o$DYS_VAS[o$time > e - 28 & o$time <= e])))
}

# ---------------------------------------------------------------------------
# UI
# ---------------------------------------------------------------------------
ui <- fluidPage(
  titlePanel("Adenomyosis — QSP simulator (v2)"),
  helpText(HTML("40-ODE model: GnRH antagonist/agonist, progestin, aromatase-inhibitor, antiprogestin and haemostatic PK; ",
                "hypothalamic-pituitary-ovarian axis with E2 feedback; eutopic endometrium; adenomyotic lesion growth under ",
                "intralesional E2 (serum + local aromatase) with progesterone resistance; PGE2 and nerve fibres; central sensitisation; ",
                "menstrual blood loss, iron and haemoglobin; lumbar BMD. ",
                "<b>Educational / research use only — not for clinical decision-making.</b>")),
  sidebarLayout(
    sidebarPanel(width = 3,
      actionButton("go", "Run simulation", class = "btn-primary", width = "100%"), hr(),
      h4("Patient"),
      sliderInput("wt", "Body weight (kg)", 40, 110, 65),
      sliderInput("uv0", "Uterine volume (mL)", 90, 500, 150, step = 10),
      sliderInput("mbl0", "Menstrual blood loss (mL/cycle)", 40, 300, 140, step = 10),
      sliderInput("dys0", "Dysmenorrhoea VAS (0-10)", 2, 10, 7.2, step = 0.1),
      sliderInput("nmpp0", "Non-menstrual pelvic pain (0-10)", 0, 9, 3.5, step = 0.5),
      sliderInput("prres", "Lesional progesterone resistance", 0, 0.9, 0.5, step = 0.05),
      sliderInput("iron", "Oral iron supplement, absorbed (mg/day)", 0, 15, 0, step = 1),
      h4("Medical treatment"),
      selectInput("tx", NULL, TREATMENTS, selected = "Dienogest 2 mg"),
      selectInput("addback", "Add-back", c("None", "NETA 5 mg", "E2 1 mg + NETA 0.5 mg")),
      checkboxInput("nsaid_add", "Add ibuprofen 400 mg tid on menses days"),
      sliderInput("tx_weeks", "Treatment duration (weeks)", 4, 104, 24, step = 4),
      h4("Procedure"),
      selectInput("surg", NULL, c("None", "Uterine artery embolisation", "HIFU ablation", "Hysterectomy (ovaries conserved)")),
      conditionalPanel("input.surg != 'None'", sliderInput("surg_wk", "Procedure at week", 0, 52, 0)),
      sliderInput("weeks", "Simulated weeks", 8, 156, 36, step = 4)
    ),
    mainPanel(width = 9,
      tabsetPanel(id = "tabs",
        tabPanel("1 Patient profile", br(),
                 fluidRow(column(6, h4("Presenting state"), tableOutput("t_present")),
                          column(6, h4("End-of-run summary"), tableOutput("t_summary"))),
                 plotOutput("p_cycles", height = 280)),
        tabPanel("2 PK", br(), plotOutput("p_pk", height = 360), plotOutput("p_pk_day", height = 300)),
        tabPanel("3 PD key indicators", br(), plotOutput("p_e2", height = 300), plotOutput("p_gn", height = 260),
                 plotOutput("p_lesbio", height = 260)),
        tabPanel("4 Clinical endpoints", br(), plotOutput("p_pain", height = 300), plotOutput("p_mbl", height = 280),
                 plotOutput("p_ehp", height = 240)),
        tabPanel("5 Uterus & lesion", br(), plotOutput("p_vol", height = 300), plotOutput("p_jz", height = 260)),
        tabPanel("6 Scenario comparison", br(),
                 checkboxGroupInput("scen", NULL, choiceNames = unname(sapply(adeno_scenarios, `[[`, "label")),
                                    choiceValues = names(adeno_scenarios), selected = c("S01", "S04", "S05", "S09", "S14")),
                 actionButton("go_cmp", "Compare (24 weeks each)"), br(), br(),
                 plotOutput("p_cmp", height = 380), tableOutput("t_cmp")),
        tabPanel("7 Biomarkers", br(), tableOutput("t_bio"), plotOutput("p_hb", height = 280), plotOutput("p_bmd", height = 240)),
        tabPanel("8 Validation", br(), uiOutput("cal_head"), tableOutput("t_cal"))
      )
    )
  )
)

# ---------------------------------------------------------------------------
# Server
# ---------------------------------------------------------------------------
server <- function(input, output, session) {
  sim <- eventReactive(input$go, run_user(input), ignoreNULL = FALSE)

  output$t_present <- renderTable({
    o <- sim()$out; b <- o[1, ]
    data.frame(Quantity = c("Uterine volume (mL)", "Adenomyotic volume, lesion + hypertrophy (mL)", "Junctional zone (mm)",
                            "Menstrual blood loss (mL/cycle) / PBAC", "Dysmenorrhoea / pelvic pain (VAS)",
                            "Haemoglobin (g/dL)", "Iron stores (mg)", "Serum E2, cycle mean (pg/mL)", "CA125 (U/mL)", "EHP-30"),
               Value = c(round(b$UV_mL), round(b$ADV_mL), round(b$JZ_mm, 1),
                         sprintf("%.0f / %.0f", b$MBL_cycle, b$PBAC), sprintf("%.1f / %.1f", b$DYS_VAS, b$NMPP_VAS),
                         round(b$HB_gdL, 1), round(b$FERR_mg), round(b$E2_pg), round(b$CA125_U), round(b$EHP30)))
  })
  output$t_summary <- renderTable({
    o <- sim()$out; f <- o[nrow(o), ]; cs <- cyc_stats(o)
    data.frame(Metric = c("Uterine volume (mL, % change)", "Last-cycle blood loss (mL) / PBAC", "Worst dysmenorrhoea, last cycle",
                          "Pelvic pain, last cycle mean", "Haemoglobin (g/dL)", "Serum E2 incl. add-back (pg/mL)",
                          "Lumbar BMD change (%)", "EHP-30", "Ovulatory fraction"),
               Value = c(sprintf("%.0f (%+.0f %%)", f$UV_mL, 100 * (f$UV_mL / o$UV_mL[1] - 1)),
                         sprintf("%.0f / %.0f", cs$mbl, 1.25 * cs$mbl), round(cs$dys, 1), round(cs$nmpp, 1),
                         round(f$HB_gdL, 1), round(cs$e2), round(f$BMD_pct, 2), round(f$EHP30), round(f$OVU_f, 2)))
  })
  output$p_cycles <- renderPlot({
    ct <- cycle_table(sim()$out)
    ggplot(ct, aes(week, MBL)) + geom_col(fill = PAL[2], alpha = 0.7) +
      geom_hline(yintercept = 80, linetype = 2, colour = "grey40") +
      labs(x = "Week (end of 28-day cycle)", y = "Blood loss per cycle (mL)", title = "Menstrual blood loss per cycle (dashed: HMB threshold 80 mL)") + THEME
  })

  output$p_pk <- renderPlot({
    o <- sim()$out
    v <- c(CREL_ng = "Relugolix (ng/mL)", CELA_ng = "Elagolix (ng/mL)", CLNZ_ug = "Linzagolix (ug/mL)", CLEU_ng = "Leuprolide (ng/mL)",
           CDNG_ng = "Dienogest (ng/mL)", CLNG_pgmL = "Plasma LNG (pg/mL)", CLET_ng = "Letrozole (ng/mL)", CMIF_ng = "Mifepristone (ng/mL)",
           CIBU_mg = "Ibuprofen (mg/L)", CTXA_mg = "Tranexamic acid (mg/L)")
    keep <- names(v)[sapply(names(v), function(k) max(o[[k]]) > 1e-6)]
    if (!length(keep)) return(ggplot() + annotate("text", 0, 0, label = "No drug in this regimen") + theme_void())
    d <- do.call(rbind, lapply(keep, function(k) data.frame(week = o$time / 7, value = o[[k]], drug = v[[k]])))
    ggplot(d, aes(week, value)) + geom_line(colour = PAL[1]) + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Week", y = NULL, title = "Plasma concentrations (sampled every 12 h)") + THEME
  })
  output$p_pk_day <- renderPlot({
    reg <- sim()$reg
    if (!length(reg)) return(ggplot() + annotate("text", 0, 0, label = "No drug in this regimen") + theme_void())
    o <- adeno_run(mod, sim()$par, reg, days = 3, delta = 1 / 48)
    v <- c(CREL_ng = "Relugolix (ng/mL)", CELA_ng = "Elagolix (ng/mL)", CLNZ_ug = "Linzagolix (ug/mL)", CLEU_ng = "Leuprolide (ng/mL)",
           CDNG_ng = "Dienogest (ng/mL)", CLET_ng = "Letrozole (ng/mL)", CMIF_ng = "Mifepristone (ng/mL)",
           CIBU_mg = "Ibuprofen (mg/L)", CTXA_mg = "Tranexamic acid (mg/L)", IUS_rel_ug = "LNG-IUS release (ug/d)")
    keep <- names(v)[sapply(names(v), function(k) max(o[[k]]) > 1e-6)]
    if (!length(keep)) return(ggplot() + theme_void())
    d <- do.call(rbind, lapply(keep, function(k) data.frame(h = 24 * o$time, value = o[[k]], drug = v[[k]])))
    ggplot(d, aes(h, value)) + geom_line(colour = PAL[2]) + facet_wrap(~drug, scales = "free_y") +
      labs(x = "Hour", y = NULL, title = "First 72 h at 30-min resolution") + THEME
  })
  output$p_e2 <- renderPlot(lineplot(sim()$out, c("E2_pg", "E2_tot", "LE2_pg"),
                                     c("Endogenous serum E2", "Serum E2 incl. add-back", "Intralesional E2"), "pg/mL",
                                     hl = c(20, 50), title = "Estradiol (dashed: 20-50 pg/mL therapeutic window)"))
  output$p_gn <- renderPlot(lineplot(sim()$out, c("LH_rel", "FSH_rel", "OVU_f", "GNRH_INH"),
                                     c("LH (x baseline)", "FSH (x baseline)", "Ovulatory fraction", "GnRH-receptor inhibition"), "relative"))
  output$p_lesbio <- renderPlot(lineplot(sim()$out, c("AROM", "PG", "NFD", "CS"),
                                         c("Lesional aromatase", "COX-2/PGE2", "Nerve fibre density", "Central sensitisation"), "x presenting"))
  output$p_pain <- renderPlot(lineplot(sim()$out, c("DYS_VAS", "NMPP_VAS"), c("Dysmenorrhoea VAS", "Non-menstrual pelvic pain"),
                                       "VAS (0-10)", hl = c(3)))
  output$p_mbl <- renderPlot({
    o <- sim()$out
    lineplot(o, c("MBL_cycle", "PBAC"), c("Menstrual blood loss capacity (mL/cycle)", "PBAC score"), "", hl = c(80, 100),
             title = "Bleeding (dashed: 80 mL / PBAC 100)")
  })
  output$p_ehp <- renderPlot(lineplot(sim()$out, "EHP30", "EHP-30 (lower = better)", "score"))
  output$p_vol <- renderPlot(lineplot(sim()$out, c("UV_mL", "ADV_mL", "LES", "HYP", "UTN"),
                                      c("Uterine volume", "Adenomyotic volume", "Glandular-stromal lesion", "Myometrial hypertrophy",
                                        "Normal uterine body"), "mL"))
  output$p_jz <- renderPlot(lineplot(sim()$out, c("JZ_mm", "ENDO"), c("Junctional zone (mm)", "Endometrium (x presenting)"), "", hl = 12))
  output$t_bio <- renderTable({
    o <- sim()$out; f <- o[nrow(o), ]
    data.frame(Biomarker = c("Haemoglobin (g/dL)", "Iron stores (mg)", "CA125 (U/mL)", "Serum E2 (pg/mL)", "Lumbar BMD (% change)",
                             "Junctional zone (mm)", "Uterine volume (mL)"),
               Start = c(round(o$HB_gdL[1], 1), round(o$FERR_mg[1]), round(o$CA125_U[1]), round(o$E2_pg[1]), 0, round(o$JZ_mm[1], 1), round(o$UV_mL[1])),
               End = c(round(f$HB_gdL, 1), round(f$FERR_mg), round(f$CA125_U), round(f$E2_tot), round(f$BMD_pct, 2), round(f$JZ_mm, 1), round(f$UV_mL)),
               Reference = c("12-15.5", "~300 (healthy woman)", "< 35", "20-50 on GnRH antagonist therapy", "loss < 1 % per 6 mo",
                             "< 8 normal, > 12 adenomyosis", "60-90 normal"))
  })
  output$p_hb <- renderPlot(lineplot(sim()$out, "HB_gdL", "Haemoglobin", "g/dL", hl = 12))
  output$p_bmd <- renderPlot(lineplot(sim()$out, "BMD_pct", "Lumbar spine BMD", "% change from baseline", hl = c(0, -2)))

  cmp <- eventReactive(input$go_cmp, {
    shiny::req(length(input$scen) > 0)
    do.call(rbind, lapply(input$scen, function(k) adeno_scenario(mod, k, days = 168, delta = 1)))
  })
  output$p_cmp <- renderPlot({
    d <- cmp()
    dd <- rbind(data.frame(week = d$time / 7, value = d$UV_mL, label = d$label, what = "Uterine volume (mL)"),
                data.frame(week = d$time / 7, value = d$DYS_VAS, label = d$label, what = "Dysmenorrhoea VAS"),
                data.frame(week = d$time / 7, value = d$HB_gdL, label = d$label, what = "Haemoglobin (g/dL)"),
                data.frame(week = d$time / 7, value = d$BMD_pct, label = d$label, what = "BMD change (%)"))
    ggplot(dd, aes(week, value, colour = label)) + geom_line(linewidth = 0.8) + facet_wrap(~what, scales = "free_y") +
      scale_colour_manual(values = rep(PAL, 3), name = NULL) + labs(x = "Week", y = NULL) +
      THEME + guides(colour = guide_legend(ncol = 2))
  })
  output$t_cmp <- renderTable({
    d <- cmp()
    do.call(rbind, lapply(split(d, d$scenario), function(o) {
      cs <- cyc_stats(o); f <- o[nrow(o), ]
      data.frame(Scenario = o$label[1], E2 = round(cs$e2), UV_change = sprintf("%+.0f %%", 100 * (f$UV_mL / o$UV_mL[1] - 1)),
                 MBL = round(cs$mbl), DYS = round(cs$dys, 1), Pelvic_pain = round(cs$nmpp, 1), Hb = round(f$HB_gdL, 1),
                 BMD = round(f$BMD_pct, 2), EHP30 = round(f$EHP30))
    }))
  })
  output$cal_head <- renderUI({
    if (!file.exists(CAL_FILE)) return(p("Run Rscript adeno_mrgsolve_model.R to create adeno_calibration.csv."))
    t <- read.csv(CAL_FILE); p(sprintf("%d of %d targets within range ('cal' = used to set a parameter).", sum(t$pass), nrow(t)))
  })
  output$t_cal <- renderTable({ if (file.exists(CAL_FILE)) read.csv(CAL_FILE) })
}

shinyApp(ui, server)
