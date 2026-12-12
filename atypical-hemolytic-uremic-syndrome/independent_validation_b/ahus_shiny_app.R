################################################################################
# aHUS QSP model — interactive dashboard (v2)
#
# Runs the model in ahus_mrgsolve_model.R; it does not keep its own copy.
# Only base shiny + ggplot2 are required.
#
#   R -e 'shiny::runApp("ahus_shiny_app.R", port = 8080)'
################################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(ggplot2)
})

.app_dir <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) ".")
if (is.null(.app_dir) || !nzchar(.app_dir)) .app_dir <- "."
if (!file.exists(file.path(.app_dir, "ahus_mrgsolve_model.R"))) .app_dir <- "."
source(file.path(.app_dir, "ahus_mrgsolve_model.R"))

AHUS_MOD <- ahus_model()

THEME <- theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom",
        plot.title = element_text(face = "bold", size = 12))

REGIMENS <- c("No complement inhibitor" = "none",
              "Plasma exchange only" = "pex",
              "Eculizumab (adult label)" = "ecu",
              "Eculizumab + plasma exchange first" = "ecu_pex",
              "Eculizumab (paediatric label)" = "ecu_ped",
              "Ravulizumab" = "rav",
              "Iptacopan (oral factor B)" = "ipt",
              "Eculizumab + danicopan" = "ecu_dan")

build_events <- function(input) {
  weeks <- ceiling(input$horizon / 7) + 2
  e <- ev_trigger(0, input$trigger)
  s <- input$start
  if (input$regimen %in% c("pex", "ecu_pex")) {
    e <- e + ev_pex(1, n_daily = 5, weeks = max(1, floor((s - 1) / 7)))
  }
  e <- switch(input$regimen,
    none    = e,
    pex     = e,
    ecu     = e + ev_eculizumab(s, weeks),
    ecu_pex = e + ev_eculizumab(s, weeks),
    ecu_ped = e + ev_eculizumab_ped(input$weight, s, weeks),
    rav     = e + ev_ravulizumab(s, weeks, input$weight),
    ipt     = e + ev_iptacopan(s, weeks),
    ecu_dan = e + ev_eculizumab(s, weeks) + ev_danicopan(s, weeks)
  )
  if (!is.null(input$stop_day) && input$stop_day > 0) {
    d <- as.data.frame(e)
    d <- d[!(d$cmt == AHUS_CMT[["AB"]] & d$time > input$stop_day), ]
    return(d)
  }
  e
}

patient_model <- function(input) {
  m <- param(AHUS_MOD,
             FH_ACT  = input$fh,
             FI_ACT  = input$fi,
             MCP_ACT = input$mcp,
             C3GOF   = input$gof,
             CKDBASE = input$ckd,
             CD59    = input$cd59)
  if (input$regimen == "rav") m <- do.call(param, c(list(m), ravulizumab_param))
  if (input$regimen == "ecu_ped") {
    w <- input$weight
    m <- param(m, CL = 0.31 * (w / 70)^0.75, V1 = 3.60 * (w / 70),
               V2 = 2.90 * (w / 70), Q = 0.22 * (w / 70)^0.75,
               CRGEN = 1150 * (w / 70)^0.75, VCR = 42 * (w / 70))
  }
  m
}

run_sim <- function(input) {
  o <- mrgsim(patient_model(input), events = build_events(input),
              end = input$horizon, delta = 0.5) |> as.data.frame()
  o[!duplicated(o$time), ]
}

lineplot <- function(d, y, title, ylab, hline = NULL, hlab = NULL,
                     logy = FALSE) {
  p <- ggplot(d, aes(x = .data$time, y = .data[[y]])) +
    geom_line(linewidth = 1.0, colour = "#1F6FB4") +
    labs(title = title, x = "Day", y = ylab) + THEME
  if (!is.null(hline)) {
    p <- p + geom_hline(yintercept = hline, linetype = "dashed",
                        colour = "#B03A2E")
    if (!is.null(hlab)) {
      p <- p + annotate("text", x = max(d$time), y = hline[1], label = hlab,
                        hjust = 1, vjust = -0.5, size = 3.2,
                        colour = "#B03A2E")
    }
  }
  if (logy) p <- p + scale_y_log10()
  p
}

ui <- fluidPage(
  titlePanel("Atypical haemolytic uraemic syndrome — QSP model (v2)"),
  tags$p(style = "color:#555;margin-top:-8px",
         "26-state mechanistic model: complement alternative pathway → ",
         "terminal pathway → endothelial injury → thrombotic microangiopathy ",
         "→ organ damage, with anti-C5, proximal inhibitor and plasma-exchange ",
         "therapy. Research and teaching use only."),
  sidebarLayout(
    sidebarPanel(
      width = 3,
      h4("Patient"),
      sliderInput("fh", "Factor H activity (1 = normal)", 0.10, 1.00, 0.35, 0.05),
      sliderInput("fi", "Factor I activity", 0.10, 1.00, 1.00, 0.05),
      sliderInput("mcp", "MCP / CD46 activity", 0.10, 1.00, 1.00, 0.05),
      sliderInput("gof", "C3 / factor B gain of function", 1.0, 2.0, 1.0, 0.05),
      sliderInput("cd59", "CD59 protection", 0.5, 1.0, 1.0, 0.05),
      sliderInput("ckd", "Pre-existing nephron loss (fraction)", 0, 0.6, 0, 0.05),
      sliderInput("weight", "Body weight (kg)", 5, 110, 70, 1),
      h4("Episode and therapy"),
      sliderInput("trigger", "Trigger size", 0, 3, 1, 0.1),
      selectInput("regimen", "Regimen", REGIMENS, selected = "ecu"),
      sliderInput("start", "Therapy starts on day", 1, 90, 5, 1),
      sliderInput("stop_day", "Stop the C5 inhibitor on day (0 = never)",
                  0, 720, 0, 10),
      sliderInput("horizon", "Simulate for (days)", 60, 730, 365, 5)
    ),
    mainPanel(
      width = 9,
      tabsetPanel(
        tabPanel("Patient profile",
                 br(), htmlOutput("profile"), hr(),
                 plotOutput("p_overview", height = "420px")),
        tabPanel("Drug PK",
                 br(), plotOutput("p_pk", height = "300px"),
                 plotOutput("p_pk2", height = "300px"),
                 htmlOutput("pk_text")),
        tabPanel("Complement PD",
                 br(), plotOutput("p_c3", height = "280px"),
                 plotOutput("p_c5", height = "280px"),
                 plotOutput("p_mac", height = "280px")),
        tabPanel("Haematology",
                 br(), plotOutput("p_plt", height = "270px"),
                 plotOutput("p_hgb", height = "270px"),
                 plotOutput("p_hem", height = "270px")),
        tabPanel("Kidney",
                 br(), plotOutput("p_gfr", height = "300px"),
                 plotOutput("p_scr", height = "300px"),
                 htmlOutput("renal_text")),
        tabPanel("Clinical endpoints",
                 br(), htmlOutput("endpoints"), hr(),
                 plotOutput("p_tma", height = "300px")),
        tabPanel("Biomarkers",
                 br(), plotOutput("p_sc5b9", height = "280px"),
                 plotOutput("p_ch50", height = "280px"),
                 plotOutput("p_schis", height = "280px")),
        tabPanel("Compare regimens",
                 br(),
                 checkboxGroupInput("cmp", "Regimens to compare",
                                    choices = REGIMENS,
                                    selected = c("none", "pex", "ecu", "rav"),
                                    inline = TRUE),
                 plotOutput("p_cmp", height = "620px")),
        tabPanel("Calibration",
                 br(),
                 p("Every check run by ahus_validate() against the published",
                   "trials. See ahus_validation_report.md for the full",
                   "discussion of the misses."),
                 tableOutput("t_cal"))
      )
    )
  )
)

server <- function(input, output, session) {

  sim <- reactive(run_sim(input))

  output$profile <- renderUI({
    d <- sim(); last <- d[nrow(d), ]
    reg <- names(REGIMENS)[match(input$regimen, REGIMENS)]
    nadir <- d[which.min(d$PLT), ]
    HTML(sprintf(
      "<b>Regimen:</b> %s &nbsp;|&nbsp; <b>Regulator activity:</b> FH %.2f,
       FI %.2f, MCP %.2f &nbsp;|&nbsp; <b>Trigger:</b> %.1f<br>
       <b>Platelet nadir:</b> %.0f x10<sup>9</sup>/L on day %.0f &nbsp;|&nbsp;
       <b>Peak LDH:</b> %.0f U/L (%.1f x ULN) &nbsp;|&nbsp;
       <b>eGFR nadir:</b> %.0f mL/min/1.73m<sup>2</sup><br>
       <b>At day %.0f:</b> platelets %.0f, haemoglobin %.1f g/dL,
       LDH %.0f U/L, eGFR %.0f, creatinine %.2f mg/dL,
       sC5b-9 %.0f ng/mL, CH50 %.0f %%<br>
       <b>Days with active TMA:</b> %.0f of %.0f",
      reg, input$fh, input$fi, input$mcp, input$trigger,
      min(d$PLT), nadir$time, max(d$LDH), max(d$LDHuln), min(d$eGFR),
      last$time, last$PLT, last$HGB, last$LDH, last$eGFR, last$SCR,
      last$SC5B9, last$CH50, last$CUMTMA, max(d$time)))
  })

  output$p_overview <- renderPlot({
    d <- sim()
    long <- rbind(
      data.frame(time = d$time, value = d$PLT / 250 * 100, var = "Platelets (% of normal)"),
      data.frame(time = d$time, value = d$HGB / 14 * 100, var = "Haemoglobin (% of normal)"),
      data.frame(time = d$time, value = d$eGFR / 95 * 100, var = "eGFR (% of normal)"),
      data.frame(time = d$time, value = pmin(400, d$LDHuln * 100), var = "LDH (% of ULN, capped)"))
    ggplot(long, aes(time, value, colour = var)) +
      geom_line(linewidth = 1) +
      scale_colour_manual(values = c("#1F6FB4", "#C0392B", "#117A65", "#B9770E")) +
      labs(title = "Disease course, all key readouts on one scale",
           x = "Day", y = "% of normal", colour = NULL) + THEME
  })

  output$p_pk <- renderPlot({
    d <- sim()
    long <- rbind(
      data.frame(time = d$time, value = d$ABug, var = "Free anti-C5 antibody"),
      data.frame(time = d$time, value = d$ABtot, var = "Total anti-C5 antibody"))
    ggplot(long, aes(time, value, colour = var)) + geom_line(linewidth = 1) +
      geom_hline(yintercept = 50, linetype = "dashed", colour = "#B03A2E") +
      annotate("text", x = max(d$time), y = 50, hjust = 1, vjust = -0.4,
               size = 3.2, colour = "#B03A2E",
               label = "50 ug/mL: free drug needed to suppress CH50") +
      scale_colour_manual(values = c("#1F6FB4", "#7D3C98")) +
      labs(title = "Anti-C5 antibody concentration", x = "Day",
           y = "ug/mL", colour = NULL) + THEME
  })

  output$p_pk2 <- renderPlot({
    d <- sim()
    long <- rbind(
      data.frame(time = d$time, value = d$IPTmg, var = "Iptacopan (mg/L)"),
      data.frame(time = d$time, value = d$DANmg, var = "Danicopan (mg/L)"))
    ggplot(long, aes(time, value, colour = var)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c("#117A65", "#B9770E")) +
      labs(title = "Oral proximal inhibitors", x = "Day", y = "mg/L",
           colour = NULL) + THEME
  })

  output$pk_text <- renderUI({
    d <- sim()
    tail14 <- d[d$time > max(d$time) - 14, ]
    HTML(sprintf("<p>Over the last 14 simulated days the free antibody ranged
                  %.1f-%.1f ug/mL and free C5 %.3f-%.3f ug/mL. Complete
                  terminal blockade is conventionally defined as free C5 below
                  0.5 ug/mL with CH50 at or below 10 %% of normal.</p>",
                 min(tail14$ABug), max(tail14$ABug),
                 min(tail14$C5ug), max(tail14$C5ug)))
  })

  output$p_c3 <- renderPlot({
    d <- sim()
    lineplot(d, "C3gL", "Plasma C3 — consumed by alternative-pathway activation",
             "C3 (g/L)", hline = c(0.9, 1.8), hlab = "reference range")
  })
  output$p_c5 <- renderPlot({
    d <- sim()
    long <- rbind(
      data.frame(time = d$time, value = d$C5ug, var = "Free C5"),
      data.frame(time = d$time, value = d$C5tot, var = "Total C5 (free + bound)"))
    ggplot(long, aes(time, value, colour = var)) + geom_line(linewidth = 1) +
      scale_y_log10() +
      scale_colour_manual(values = c("#1F6FB4", "#7D3C98")) +
      labs(title = "C5: the antibody retains C5 in the circulation, so total C5 rises while free C5 collapses",
           x = "Day", y = "ug/mL (log scale)", colour = NULL) + THEME
  })
  output$p_mac <- renderPlot({
    d <- sim()
    lineplot(d, "MACrel",
             "Endothelial membrane attack complex (multiples of the healthy load)",
             "MAC (x healthy)", logy = TRUE)
  })

  output$p_plt <- renderPlot({
    d <- sim()
    lineplot(d, "PLT", "Platelet count", "10^9/L", hline = 150,
             hlab = "thrombocytopenia threshold")
  })
  output$p_hgb <- renderPlot({
    d <- sim()
    lineplot(d, "HGB", "Haemoglobin (with transfusion support below 7 g/dL)",
             "g/dL", hline = c(7, 12), hlab = "transfusion threshold")
  })
  output$p_hem <- renderPlot({
    d <- sim()
    long <- rbind(
      data.frame(time = d$time, value = d$LDH / 180, var = "LDH (x ULN)"),
      data.frame(time = d$time, value = d$HPT / 1.2, var = "Haptoglobin (x normal)"),
      data.frame(time = d$time, value = d$FHB / 10, var = "Free plasma haemoglobin (x10 mg/dL)"))
    ggplot(long, aes(time, value, colour = var)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c("#B9770E", "#1F6FB4", "#C0392B")) +
      labs(title = "Intravascular haemolysis", x = "Day",
           y = "relative units", colour = NULL) + THEME
  })

  output$p_gfr <- renderPlot({
    d <- sim()
    lineplot(d, "eGFR", "Estimated glomerular filtration rate",
             "mL/min/1.73m2", hline = c(15, 60),
             hlab = "dialysis / CKD stage 3")
  })
  output$p_scr <- renderPlot({
    d <- sim()
    long <- rbind(
      data.frame(time = d$time, value = d$SCR, var = "Serum creatinine (mg/dL)"),
      data.frame(time = d$time, value = d$SCAR * 10, var = "Irreversible nephron loss (x10 fraction)"),
      data.frame(time = d$time, value = d$KINJA * 10, var = "Acute glomerular injury (x10 fraction)"))
    ggplot(long, aes(time, value, colour = var)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c("#1F6FB4", "#C0392B", "#B9770E")) +
      labs(title = "Creatinine, acute injury and permanent nephron loss",
           x = "Day", y = "value", colour = NULL) + THEME
  })
  output$renal_text <- renderUI({
    d <- sim(); last <- d[nrow(d), ]
    HTML(sprintf("<p>Permanent nephron loss at the end of the simulation:
                  <b>%.0f %%</b>. Acute injury still present: %.0f %%.
                  Starting therapy later leaves more of the acute injury time
                  to convert into scarring, which is what sets the final
                  eGFR.</p>", 100 * last$SCAR, 100 * last$KINJA))
  })

  output$endpoints <- renderUI({
    d <- sim()
    w26 <- d[which.min(abs(d$time - 182)), ]
    HTML(sprintf(
      "<table class='table table-condensed' style='width:auto'>
       <tr><th>Endpoint</th><th>Value</th></tr>
       <tr><td>Haematologic normalisation at week 26 (platelets >= 150 and LDH <= ULN)</td><td><b>%s</b></td></tr>
       <tr><td>eGFR at week 26</td><td><b>%.0f mL/min/1.73m<sup>2</sup></b></td></tr>
       <tr><td>Dialysis range (eGFR &lt; 15) at week 26</td><td><b>%s</b></td></tr>
       <tr><td>Days spent with active TMA</td><td><b>%.0f</b></td></tr>
       <tr><td>Permanent nephron loss</td><td><b>%.0f %%</b></td></tr>
       </table>",
      ifelse(w26$PLT >= 150 && w26$LDH <= 180, "yes", "no"),
      w26$eGFR, ifelse(w26$eGFR < 15, "yes", "no"),
      max(d$CUMTMA), 100 * max(d$SCAR)))
  })
  output$p_tma <- renderPlot({
    d <- sim()
    ggplot(d, aes(time, MT)) +
      geom_area(fill = "#C0392B", alpha = 0.35) +
      geom_line(linewidth = 1, colour = "#922B21") +
      labs(title = "Microvascular thrombotic burden",
           x = "Day", y = "fraction of the microvasculature") +
      ylim(0, 1) + THEME
  })

  output$p_sc5b9 <- renderPlot({
    d <- sim()
    lineplot(d, "SC5B9", "Soluble C5b-9 — terminal pathway activation",
             "ng/mL", hline = 244, hlab = "upper limit of normal")
  })
  output$p_ch50 <- renderPlot({
    d <- sim()
    lineplot(d, "CH50", "CH50 — residual haemolytic complement activity",
             "% of normal", hline = 10, hlab = "complete blockade")
  })
  output$p_schis <- renderPlot({
    d <- sim()
    lineplot(d, "SCHIS", "Schistocytes on the blood film", "%",
             hline = 1, hlab = "diagnostic threshold")
  })

  output$p_cmp <- renderPlot({
    validate(need(length(input$cmp) > 0, "Pick at least one regimen."))
    d <- do.call(rbind, lapply(input$cmp, function(r) {
      inp <- reactiveValuesToList(input)
      inp$regimen <- r
      o <- run_sim(inp)
      o$regimen <- names(REGIMENS)[match(r, REGIMENS)]
      o
    }))
    long <- rbind(
      data.frame(time = d$time, regimen = d$regimen, value = d$PLT, var = "Platelets (10^9/L)"),
      data.frame(time = d$time, regimen = d$regimen, value = d$eGFR, var = "eGFR (mL/min/1.73m2)"),
      data.frame(time = d$time, regimen = d$regimen, value = d$LDHuln, var = "LDH (x ULN)"),
      data.frame(time = d$time, regimen = d$regimen, value = d$SC5B9, var = "sC5b-9 (ng/mL)"),
      data.frame(time = d$time, regimen = d$regimen, value = d$HGB, var = "Haemoglobin (g/dL)"),
      data.frame(time = d$time, regimen = d$regimen, value = d$SCAR * 100, var = "Permanent nephron loss (%)"))
    ggplot(long, aes(time, value, colour = regimen)) +
      geom_line(linewidth = 0.9) +
      facet_wrap(~var, scales = "free_y", ncol = 2) +
      labs(x = "Day", y = NULL, colour = NULL) + THEME
  })

  output$t_cal <- renderTable({
    f <- file.path(.app_dir, "ahus_calibration.csv")
    if (!file.exists(f)) {
      return(data.frame(note = "Run Rscript ahus_mrgsolve_model.R to generate ahus_calibration.csv"))
    }
    read.csv(f, stringsAsFactors = FALSE)
  }, striped = TRUE, hover = TRUE, width = "100%")
}

shinyApp(ui, server)
