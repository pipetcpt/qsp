# ============================================================================
# CML QSP v2 — Shiny dashboard.   shiny::runApp("cml_shiny_app.R")
# Sources cml_mrgsolve_model.R (no private copy of the model) and uses the
# calibrated parameters in cml_calibrated_params.rds.
# Tabs: Patient profile · PK · PD / target engagement · Clinical endpoints ·
#       Scenario comparison · Biomarkers · Virtual population · TFR ·
#       Validation
# ============================================================================
suppressPackageStartupMessages({
  library(shiny); library(ggplot2); library(dplyr); library(tidyr)
})
app_dir <- local({
  d <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) NULL)
  if (is.null(d) || !file.exists(file.path(d, "cml_mrgsolve_model.R"))) {
    d <- if (file.exists("cml_mrgsolve_model.R")) "." else "chronic-myeloid-leukemia/second_build"
  }
  d
})
source(file.path(app_dir, "cml_mrgsolve_model.R"), local = TRUE)
CML_DIR <- app_dir
MOD <- cml_load(cml_mod())
CAL <- readRDS(file.path(app_dir, "cml_calibrated_params.rds"))
VALID <- tryCatch(read.csv(file.path(app_dir, "cml_validation_results.csv")), error = function(e) NULL)

theme_set(theme_bw(base_size = 13))
pal <- c("#1b9e77", "#d95f02", "#7570b3", "#e7298a", "#66a61e", "#e6ab02", "#a6761d", "#666666")
SCN <- names(CML_SCENARIOS)
MILESTONES <- data.frame(y = c(10, 1, 0.1, 0.01, 0.0032), lab = c("10 %", "CCyR ~1 %", "MMR", "MR4", "MR4.5"))
DRUGS <- list(
  "Imatinib 400 mg QD"   = list(drug = "imatinib",  mg = 400, ii = 1),
  "Imatinib 400 mg BID"  = list(drug = "imatinib",  mg = 400, ii = 0.5),
  "Nilotinib 300 mg BID" = list(drug = "nilotinib", mg = 300, ii = 0.5),
  "Dasatinib 100 mg QD"  = list(drug = "dasatinib", mg = 100, ii = 1),
  "Asciminib 40 mg BID"  = list(drug = "asciminib", mg = 40,  ii = 0.5),
  "Asciminib 200 mg BID" = list(drug = "asciminib", mg = 200, ii = 0.5))
# trial values used in calibration / held-out checks (per drug: EMR, MMR12, MMR5y, MR4.5 5y)
TRIAL <- data.frame(
  regimen = c("Imatinib 400 mg QD", "Nilotinib 300 mg BID", "Dasatinib 100 mg QD", "Asciminib 40 mg BID"),
  EMR = c(64, 90, 84, NA), MMR12 = c(22, 44, 46, 67.7), MMR5y = c(60, 77, 76, NA), MR45_5y = c(31, 54, 42, NA))

ui <- navbarPage(
  "CML QSP v2",
  tabPanel("Patient profile",
    sidebarLayout(
      sidebarPanel(width = 3,
        sliderInput("wbc0", "WBC at diagnosis (x10^9/L)", 20, 400, 100, step = 10),
        sliderInput("pot", "Drug potency multiplier (EC50 x; >1 = less sensitive)", 0.1, 20, 1, step = 0.1),
        sliderInput("imm", "Immune strength (x population median)", 0.1, 5, 1, step = 0.1),
        selectInput("fr0", "T315I fraction of LSCs at diagnosis",
                    c("none" = "0", "1e-6" = "1e-6", "1e-4" = "1e-4", "1e-2" = "1e-2"), "0"),
        selectInput("scn", "Scenario", SCN, SCN[2]),
        sliderInput("years", "Horizon (years)", 1, 12, 6, step = 1)),
      mainPanel(width = 9,
        h4("Diagnosis state and derived quantities"), tableOutput("t_profile"),
        plotOutput("p_untreated", height = 300),
        helpText("Rates that close the diagnosis steady state (LSC niche feedback, progenitor production,",
                 "suppression of normal haematopoiesis, immune production) are derived, so the untreated",
                 "patient starts at an exact fixed point; transformation risk accrues at a constant hazard.")))),
  tabPanel("PK",
    plotOutput("p_pk", height = 540),
    helpText("Steady state day 28-30 for each regimen. Imatinib 400 mg QD Cmin ~980 ng/mL (IRIS),",
             "asciminib 40 mg BID daily AUC ~12,600 ng.h/mL (popPK), dasatinib t1/2 ~3.6 h.")),
  tabPanel("PD / target engagement",
    plotOutput("p_pd", height = 520),
    helpText("BCR-ABL inhibition (1 = full) for the wild-type clone and T315I, and the leukaemic hierarchy.")),
  tabPanel("Clinical endpoints",
    fluidRow(column(7, plotOutput("p_is", height = 380)), column(5, tableOutput("t_endpoint"))),
    fluidRow(column(6, plotOutput("p_wbc", height = 300)), column(6, plotOutput("p_pfs", height = 300)))),
  tabPanel("Scenario comparison",
    checkboxGroupInput("cmp", "Scenarios", SCN, SCN[c(2, 4, 5, 6)], inline = TRUE),
    plotOutput("p_scen", height = 440), tableOutput("t_scen")),
  tabPanel("Biomarkers",
    fluidRow(column(6, plotOutput("p_lsc", height = 320)), column(6, plotOutput("p_imm", height = 320))),
    fluidRow(column(6, plotOutput("p_res", height = 320)), column(6, plotOutput("p_norm", height = 320)))),
  tabPanel("Virtual population",
    helpText("Patient EC50 multiplier POT ~ log-normal (omega fitted to the imatinib arm of IRIS/ENESTnd/DASISION);",
             "immune strength ~ log-normal (omega 1). Same virtual patients in every arm."),
    fluidRow(column(4, selectInput("vpreg", "Regimen", names(DRUGS), names(DRUGS)[1])),
             column(4, sliderInput("vpn", "Patients", 50, 500, 200, step = 50))),
    fluidRow(column(6, plotOutput("p_vp_is", height = 360)), column(6, plotOutput("p_vp_cum", height = 360))),
    tableOutput("t_vp")),
  tabPanel("TFR",
    helpText("EURO-SKI design: TKI for N years, eligible if BCR-ABL <= 0.01 % (MR4) throughout the last year;",
             "molecular relapse = loss of MMR. Trial: 61 % relapse-free at 6 months, 50 % at 24 months."),
    fluidRow(column(4, selectInput("tfrreg", "TKI before stopping", names(DRUGS)[1:5], names(DRUGS)[1])),
             column(4, sliderInput("tfry", "Years on TKI before stopping", 3, 12, 7.5, step = 0.5)),
             column(4, sliderInput("tfrn", "Patients", 100, 500, 300, step = 50))),
    fluidRow(column(6, plotOutput("p_tfr_km", height = 360)), column(6, plotOutput("p_tfr_is", height = 360))),
    tableOutput("t_tfr")),
  tabPanel("Validation",
    helpText("Output of Rscript cml_validate.R (cml_validation_results.csv)."),
    plotOutput("p_valid", height = 340), tableOutput("t_valid"))
)

server <- function(input, output, session) {
  pars <- reactive(list(WBC0 = input$wbc0, POT = input$pot, IMM = input$imm, FR0 = as.numeric(input$fr0)))
  horizon <- reactive(input$years * 365)
  run <- function(scn, delta = 7) {
    cml_sim(MOD, scn, end = horizon(), delta = delta, par = pars()) %>% mutate(scenario = scn, year = time / 365)
  }
  sim <- reactive(run(input$scn, 7))

  output$t_profile <- renderTable({
    o <- cml_sim(MOD, 1, end = 1, delta = 1, par = pars())
    data.frame(quantity = c("WBC (x10^9/L)", "BCR-ABL1 IS (%)", "normal (Ph-) mature cells (x10^9/L)",
                            "quiescent fraction of LSCs", "T315I fraction of LSCs",
                            "untreated median time to AP/BC (months)", "immune effector (x baseline)"),
               value = c(round(o$WBC[1], 1), round(o$IS[1], 1), round(o$Y3[1], 2), round(o$QFRAC[1], 2),
                         signif(as.numeric(input$fr0), 2), round(log(2) / CAL$typical$HBC / 30.44, 1),
                         round(o$E[1], 2)))
  })
  output$p_untreated <- renderPlot({
    o <- run(SCN[1], 30)
    o %>% transmute(year, `WBC (x10^9/L)` = WBC, `BCR-ABL IS (%)` = IS, `AP/BC-free probability (%)` = 100 * PFS) %>%
      pivot_longer(-year) %>%
      ggplot(aes(year, value, colour = name)) + geom_line(linewidth = 1) +
      labs(x = "years untreated", y = NULL, colour = NULL, title = "Untreated chronic phase") +
      theme(legend.position = "bottom")
  })
  output$p_pk <- renderPlot({
    d <- bind_rows(lapply(names(DRUGS), function(nm) {
      g <- DRUGS[[nm]]
      o <- mrgsim(param(MOD, POT = input$pot), events = cml_events(list(blk(g$drug, g$mg, g$ii, 0, 30))),
                  end = 30, delta = 1 / 48) %>% as.data.frame() %>% filter(time >= 28)
      cn <- c(imatinib = "C_IM", nilotinib = "C_NI", dasatinib = "C_DA", asciminib = "C_AS")[[g$drug]]
      data.frame(hour = (o$time - 28) * 24, conc = o[[cn]], regimen = nm)
    }))
    ggplot(d, aes(hour, conc)) + geom_line(colour = pal[3], linewidth = 1) +
      facet_wrap(~regimen, scales = "free_y", ncol = 2) +
      labs(x = "hours (steady state, day 28-30)", y = "plasma concentration (ng/mL)")
  })
  output$p_pd <- renderPlot({
    s <- sim() %>% transmute(year, `BCR-ABL inhibition, WT` = INHIB, `BCR-ABL inhibition, T315I` = INHIBR,
                             `cycling LSC P` = P, `quiescent LSC Q` = Q, `progenitors L1` = L1,
                             `precursors L2` = L2) %>% pivot_longer(-year)
    ggplot(s, aes(year, pmax(value, 1e-9))) + geom_line(colour = pal[2], linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + labs(x = "year", y = NULL)
  })
  output$p_is <- renderPlot({
    ggplot(sim(), aes(year, pmax(IS, 1e-5))) + geom_line(colour = pal[1], linewidth = 1.1) +
      geom_hline(data = MILESTONES, aes(yintercept = y), linetype = 2, colour = "grey50") +
      geom_text(data = MILESTONES, aes(x = 0, y = y, label = lab), hjust = 0, vjust = -0.3, size = 3,
                inherit.aes = FALSE) +
      scale_y_log10(limits = c(1e-5, 200)) +
      labs(x = "year", y = "BCR-ABL1 IS (%)", title = paste("BCR-ABL1 —", input$scn))
  })
  output$t_endpoint <- renderTable({
    o <- sim()
    tfirst <- function(thr) { k <- which(o$IS <= thr)[1]; if (is.na(k)) "not reached" else sprintf("%.1f mo", o$time[k] / 30.44) }
    at <- function(t) o$IS[which.min(abs(o$time - t))]
    data.frame(endpoint = c("IS at 3 months (%)", "EMR (<=10 % at 3 mo)", "IS at 12 months (%)",
                            "time to CCyR-equivalent (1 %)", "time to MMR", "time to MR4", "time to MR4.5",
                            "IS at end (%)", "AP/BC-free at end (%)"),
               value = c(signif(at(91), 3), if (at(91) <= 10) "yes" else "no", signif(at(365), 3),
                         tfirst(1), tfirst(0.1), tfirst(0.01), tfirst(0.0032),
                         signif(tail(o$IS, 1), 3), round(100 * tail(o$PFS, 1), 1)))
  })
  output$p_wbc <- renderPlot({
    o <- cml_sim(MOD, input$scn, end = 120, delta = 1, par = pars())
    ggplot(o, aes(time, WBC)) + geom_line(colour = pal[4], linewidth = 1) +
      geom_hline(yintercept = 10, linetype = 2) + scale_y_log10() +
      labs(x = "day", y = "WBC (x10^9/L)", title = "WBC, first 120 days (CHR threshold dashed)")
  })
  output$p_pfs <- renderPlot({
    ggplot(sim(), aes(year, 100 * PFS)) + geom_line(colour = pal[7], linewidth = 1) + ylim(0, 100) +
      labs(x = "year", y = "%", title = "Freedom from AP/BC (expected, this patient)")
  })
  scen <- reactive({
    shiny::req(length(input$cmp) > 0)
    bind_rows(lapply(input$cmp, function(s) run(s, 7)))
  })
  output$p_scen <- renderPlot({
    ggplot(scen(), aes(year, pmax(IS, 1e-5), colour = scenario)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = c(0.1, 0.0032), linetype = c(2, 3)) + scale_y_log10() +
      scale_colour_manual(values = rep(pal, 2)) +
      labs(y = "BCR-ABL1 IS (%)", x = "year", colour = NULL) + theme(legend.position = "bottom") +
      guides(colour = guide_legend(ncol = 2))
  })
  output$t_scen <- renderTable({
    scen() %>% group_by(scenario) %>% summarise(
      `IS 3 mo` = signif(IS[which.min(abs(time - 91))], 3),
      `IS 12 mo` = signif(IS[which.min(abs(time - 365))], 3),
      `best IS` = signif(min(IS), 3), `IS at end` = signif(last(IS), 3),
      `LSC at end` = signif(last(LSC), 3), `AP/BC-free at end (%)` = round(100 * last(PFS), 1), .groups = "drop")
  })
  output$p_lsc <- renderPlot({
    s <- sim() %>% transmute(year, `total LSC` = LSC, `quiescent fraction` = QFRAC) %>% pivot_longer(-year)
    ggplot(s, aes(year, pmax(value, 1e-9))) + geom_line(colour = pal[3], linewidth = 1) +
      facet_wrap(~name, scales = "free_y") + labs(x = "year", y = NULL, title = "Leukaemic stem cells")
  })
  output$p_imm <- renderPlot({
    ggplot(sim(), aes(year, E)) + geom_line(colour = pal[5], linewidth = 1) +
      labs(x = "year", y = "effector activity (x diagnosis)", title = "Immune window (peaks near MR4)")
  })
  output$p_res <- renderPlot({
    ggplot(sim(), aes(year, 100 * RFRAC)) + geom_line(colour = pal[2], linewidth = 1) +
      labs(x = "year", y = "% of leukaemic cells", title = "T315I fraction of BCR-ABL+ mature cells")
  })
  output$p_norm <- renderPlot({
    s <- sim() %>% transmute(year, `normal mature (Y3)` = Y3, `leukaemic mature (L3+R3)` = L3 + R3) %>%
      pivot_longer(-year)
    ggplot(s, aes(year, pmax(value, 1e-6), colour = name)) + geom_line(linewidth = 1) + scale_y_log10() +
      labs(x = "year", y = "x10^9/L", colour = NULL, title = "Normal vs leukaemic haematopoiesis") +
      theme(legend.position = "bottom")
  })
  vp <- reactive({
    id <- cml_vp_idata(input$vpn, CAL$omega)
    cml_vp(MOD, id, DRUGS[[input$vpreg]], end = 1830)
  })
  output$p_vp_is <- renderPlot({
    o <- vp() %>% group_by(time) %>% summarise(q10 = quantile(IS, .1), q50 = median(IS), q90 = quantile(IS, .9), .groups = "drop")
    ggplot(o, aes(time / 365)) + geom_ribbon(aes(ymin = pmax(q10, 1e-5), ymax = pmax(q90, 1e-5)), fill = "grey80") +
      geom_line(aes(y = pmax(q50, 1e-5)), colour = pal[1], linewidth = 1) + scale_y_log10() +
      geom_hline(yintercept = c(10, 0.1, 0.0032), linetype = 2, colour = "grey40") +
      labs(x = "year", y = "BCR-ABL1 IS (%)", title = "Median and 10-90 % band")
  })
  output$p_vp_cum <- renderPlot({
    o <- vp()
    tt <- seq(0, 1826, by = 28)
    d <- bind_rows(lapply(c(MMR = 0.1, MR4 = 0.01, `MR4.5` = 0.0032), function(thr)
      data.frame(time = tt, frac = sapply(tt, function(t) frac_by(o, t, thr)))), .id = "response")
    tr <- TRIAL[TRIAL$regimen == input$vpreg, ]
    p <- ggplot(d, aes(time / 365, 100 * frac, colour = response)) + geom_step(linewidth = 1) +
      labs(x = "year", y = "% with response (cumulative)", colour = NULL, title = "Cumulative molecular response")
    if (nrow(tr)) p <- p + annotate("point", x = c(5, 5), y = c(tr$MMR5y, tr$MR45_5y), size = 3) +
      labs(caption = "points: trial MMR and MR4.5 by 5 y")
    p
  })
  output$t_vp <- renderTable({
    o <- vp()
    data.frame(endpoint = c("EMR (<=10 % at 3 mo)", "MMR at 12 mo", "CCyR (<=1 %) by 12 mo", "MMR by 5 y",
                            "MR4.5 by 5 y", "AP/BC-free at 5 y (mean)"),
               model_pct = round(100 * c(frac_at(o, 91, 10), frac_at(o, 365, 0.1), frac_by(o, 365, 1),
                                         frac_by(o, 1826, 0.1), frac_by(o, 1826, 0.0032),
                                         mean(o$PFS[o$time == max(o$time)])), 1))
  })
  tfr <- reactive({
    cml_tfr(MOD, cml_vp_idata(input$tfrn, CAL$omega), DRUGS[[input$tfrreg]], years = input$tfry, follow = 36 * 30.44)
  })
  output$p_tfr_km <- renderPlot({
    r <- tfr(); shiny::req(r$n_elig > 0)
    mo <- 0:36
    ggplot(data.frame(mo, s = sapply(mo, r$mrfs) * 100), aes(mo, s)) + geom_step(colour = pal[1], linewidth = 1) +
      annotate("point", x = c(6, 24), y = c(61, 50), size = 3) + ylim(0, 100) +
      labs(x = "months after stopping", y = "% in MMR", title = sprintf("Molecular relapse-free (n = %d eligible)", r$n_elig),
           caption = "points: EURO-SKI 6 and 24 months")
  })
  output$p_tfr_is <- renderPlot({
    r <- tfr(); shiny::req(r$n_elig > 0)
    ids <- head(r$elig, 30)
    r$out %>% filter(ID %in% ids, time >= r$stop_t - 365) %>%
      ggplot(aes((time - r$stop_t) / 30.44, pmax(IS, 1e-5), group = ID)) + geom_line(alpha = 0.5, colour = pal[3]) +
      geom_hline(yintercept = 0.1, linetype = 2) + geom_vline(xintercept = 0, linetype = 3) + scale_y_log10() +
      labs(x = "months from stop", y = "BCR-ABL1 IS (%)", title = "Individual courses (up to 30 eligible patients)")
  })
  output$t_tfr <- renderTable({
    r <- tfr()
    data.frame(quantity = c("eligible for TFR (% of all patients)", "MMR retained at 6 mo (%)", "at 12 mo (%)",
                            "at 24 mo (%)", "at 36 mo (%)"),
               value = round(c(100 * r$frac_elig, 100 * sapply(c(6, 12, 24, 36), r$mrfs)), 1))
  })
  output$p_valid <- renderPlot({
    shiny::req(VALID)
    VALID %>% count(role, result) %>%
      ggplot(aes(role, n, fill = result)) + geom_col() +
      scale_fill_manual(values = c(MISS = "#d95f02", PASS = "#1b9e77")) + labs(x = NULL, y = "checks")
  })
  output$t_valid <- renderTable({ shiny::req(VALID); VALID })
}

shinyApp(ui, server)
