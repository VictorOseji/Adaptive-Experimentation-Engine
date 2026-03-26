# ── AEE: Shiny Dashboard ──────────────────────────────────────────────────────
# 7 tabs:
#   1. Portfolio       — all experiments, decisions, ROI
#   2. Live Monitor    — sequential posteriors + stopping rule
#   3. Bayesian Deep   — posterior distributions, expected loss, ROPE
#   4. Causal Methods  — CUPED, CATE, HTE heatmap, novelty
#   5. Subgroups       — HTE by segment/platform/country
#   6. Meta-Learning   — historical archive + domain priors
#   7. Sample Size     — power calculator

library(shiny)
library(bslib)
library(dplyr)
library(ggplot2)
library(plotly)
library(DT)
library(glue)
library(scales)
library(here)

lapply(list.files(here("R"), "\\.R$", recursive=TRUE, full.names=TRUE), source)

# Pre-build
sys <- local({
  message("[AEE] Building pipeline…")
  orch <- AEEOrchestrator$new()
  orch$run_all(seed=42, framework="both")
  orch
})

exp_choices <- setNames(
  names(sys$get_all()),
  map_chr(sys$get_all(), ~ .x$spec$name)
)

ui <- page_navbar(
  title = "AEE — Adaptive Experimentation Engine",
  theme = bs_theme(bootswatch="flatly", primary="#1B3A6B",
                   base_font=font_google("Inter"),
                   heading_font=font_google("IBM Plex Sans")),

  # ── 1. Portfolio ──────────────────────────────────────────────────────────
  nav_panel("Portfolio", icon=icon("briefcase"),
    layout_columns(col_widths=c(3,3,3,3),
      value_box("Total Experiments", length(sys$get_all()),
                showcase=icon("flask"), theme="primary"),
      value_box("SHIP decisions",
                sum(sys$get_portfolio()$bayes_decision=="SHIP",na.rm=TRUE),
                showcase=icon("rocket"), theme="success"),
      value_box("NO_SHIP decisions",
                sum(sys$get_portfolio()$bayes_decision=="NO_SHIP",na.rm=TRUE),
                showcase=icon("ban"), theme="danger"),
      value_box("Projected Annual Value",
                paste0("£", comma(sum(sys$get_portfolio()$annual_value,na.rm=TRUE)/1e3),"k"),
                showcase=icon("sterling-sign"), theme="info")
    ),
    layout_columns(col_widths=c(7,5),
      card(card_header("Portfolio ROI"), plotlyOutput("port_roi",height="320px")),
      card(card_header("Decision Summary"), DTOutput("port_dt"))
    )
  ),

  # ── 2. Live Monitor ──────────────────────────────────────────────────────
  nav_panel("Live Monitor", icon=icon("chart-line"),
    layout_sidebar(
      sidebar=sidebar(
        selectInput("mon_exp","Experiment",choices=exp_choices),
        hr(),
        h6("O'Brien-Fleming Design"),
        DTOutput("gs_design")
      ),
      layout_columns(col_widths=c(6,6),
        card(card_header("Sequential Posteriors"),
             plotlyOutput("seq_post",height="360px")),
        card(card_header("P(Best Arm) Timeline"),
             plotlyOutput("prob_best_tl",height="360px"))
      )
    )
  ),

  # ── 3. Bayesian Deep ────────────────────────────────────────────────────
  nav_panel("Bayesian Analysis", icon=icon("infinity"),
    layout_columns(col_widths=c(4,8),
      card(
        card_header("Select experiment"),
        selectInput("bay_exp","",choices=exp_choices),
        hr(),
        h6("Posterior summary"),
        DTOutput("bay_post"),
        hr(),
        h6("Expected loss"),
        DTOutput("bay_loss"),
        hr(),
        h6("Decision"),
        verbatimTextOutput("bay_decision")
      ),
      card(
        card_header("Posterior distributions (simulated)"),
        plotlyOutput("bay_hist",height="350px"),
        card_header("ROPE analysis"),
        plotlyOutput("bay_rope",height="200px")
      )
    )
  ),

  # ── 4. Causal Methods ────────────────────────────────────────────────────
  nav_panel("Causal Methods", icon=icon("diagram-project"),
    layout_sidebar(
      sidebar=sidebar(selectInput("caus_exp","Experiment",choices=exp_choices)),
      layout_columns(col_widths=c(6,6),
        card(card_header("CUPED Variance Reduction"),
             verbatimTextOutput("cuped_res")),
        card(card_header("Novelty Effect (time-since-exposure)"),
             plotlyOutput("novelty_plot",height="280px"))
      ),
      card(card_header("CATE — S-learner by segment"),
           plotlyOutput("cate_heatmap",height="200px"))
    )
  ),

  # ── 5. Subgroups ─────────────────────────────────────────────────────────
  nav_panel("Subgroups", icon=icon("people-group"),
    layout_sidebar(
      sidebar=sidebar(
        selectInput("sg_exp","Experiment",choices=exp_choices),
        selectInput("sg_var","Subgroup by",
                    c("segment","platform","country"))
      ),
      card(card_header("HTE by subgroup"),
           plotlyOutput("sg_plot",height="380px")),
      card(card_header("Subgroup table"), DTOutput("sg_dt"))
    )
  ),

  # ── 6. Meta-Learning ─────────────────────────────────────────────────────
  nav_panel("Meta-Learning", icon=icon("brain"),
    layout_columns(col_widths=c(5,7),
      card(card_header("Historical experiment archive"),
           DTOutput("arch_dt")),
      card(
        card_header("Domain priors"),
        DTOutput("prior_dt"),
        card_header("Shrinkage estimate"),
        selectInput("shr_exp","Experiment",choices=exp_choices),
        verbatimTextOutput("shrink_out")
      )
    )
  ),

  # ── 7. Sample Size ───────────────────────────────────────────────────────
  nav_panel("Sample Size", icon=icon("calculator"),
    layout_columns(col_widths=c(4,8),
      card(
        card_header("Power calculator"),
        sliderInput("ss_base","Baseline rate",0.01,0.50,0.15,0.005),
        sliderInput("ss_mde","MDE (pp)",0.001,0.10,0.02,0.001),
        sliderInput("ss_alpha","Alpha",0.01,0.10,0.05,0.005),
        sliderInput("ss_power","Target power",0.70,0.99,0.80,0.05),
        checkboxInput("ss_seq","Apply sequential correction (+20%)",TRUE),
        hr(),
        verbatimTextOutput("ss_result")
      ),
      card(
        card_header("Power curve"),
        plotlyOutput("power_curve",height="380px")
      )
    )
  )
)

server <- function(input, output, session) {

  # ── Portfolio ──────────────────────────────────────────────────────────────
  output$port_roi <- renderPlotly({
    p <- sys$plot_portfolio_roi()
    ggplotly(p)
  })

  output$port_dt <- renderDT({
    sys$get_portfolio() |>
      mutate(annual_value=paste0("£",comma(round(annual_value,0))),
             ate_estimate=round(ate_estimate,4),
             roi_multiple=round(roi_multiple,1)) |>
      datatable(options=list(pageLength=8,dom="t"),rownames=FALSE) |>
      formatStyle("bayes_decision",
                  backgroundColor=styleEqual(
                    c("SHIP","NO_SHIP","EXTEND"),
                    c("#d5e8d4","#f8cecc","#fff2cc")))
  })

  # ── Live Monitor ────────────────────────────────────────────────────────────
  output$seq_post <- renderPlotly({
    ggplotly(sys$plot_sequential_posteriors(input$mon_exp))
  })

  output$prob_best_tl <- renderPlotly({
    ggplotly(sys$plot_prob_best_timeline(input$mon_exp))
  })

  output$gs_design <- renderDT({
    r  <- sys$get_result(input$mon_exp)
    gs <- build_gsdesign(r$spec$target_n, 5)
    gs |> mutate(across(where(is.numeric),~round(.x,4))) |>
      datatable(options=list(dom="t",pageLength=5),rownames=FALSE)
  })

  # ── Bayesian Deep ──────────────────────────────────────────────────────────
  bay_res <- reactive({
    r   <- sys$get_result(input$bay_exp)
    bay <- BayesianExperiment$new(r$spec)
    bay$run_sequential(r$data)
    list(exp=r, bay=bay, sm=bay$get_summary(), loss=bay$get_expected_loss())
  })

  output$bay_post <- renderDT({
    sm <- bay_res()$sm |>
      mutate(across(where(is.numeric),~round(.x,4)))
    datatable(sm, options=list(dom="t"),rownames=FALSE)
  })

  output$bay_loss <- renderDT({
    bay_res()$loss |>
      mutate(expected_loss=round(expected_loss,5)) |>
      datatable(options=list(dom="t"),rownames=FALSE)
  })

  output$bay_decision <- renderText({
    d <- make_decision_bayes(bay_res()$sm, bay_res()$loss)
    glue("Decision: {d$decision}\n{d$reasoning}")
  })

  output$bay_hist <- renderPlotly({
    sm <- bay_res()$sm
    n_sim <- 40000
    samps <- bind_rows(
      tibble(arm="control",
             x=rbeta(n_sim, sm$n[sm$arm=="control"]*sm$posterior_mean[sm$arm=="control"]+1,
                     sm$n[sm$arm=="control"]*(1-sm$posterior_mean[sm$arm=="control"])+1)),
      tibble(arm="treatment",
             x=rbeta(n_sim, sm$n[sm$arm!="control"][1]*sm$posterior_mean[sm$arm!="control"][1]+1,
                     sm$n[sm$arm!="control"][1]*(1-sm$posterior_mean[sm$arm!="control"][1])+1))
    )
    p <- ggplot(samps,aes(x,fill=arm,colour=arm))+
      geom_density(alpha=0.35)+
      scale_fill_manual(values=c(control="#1B3A6B",treatment="#C0392B"))+
      scale_colour_manual(values=c(control="#1B3A6B",treatment="#C0392B"))+
      labs(x="Conversion rate",y="Density",colour=NULL,fill=NULL)+
      theme_minimal(base_size=10)+theme(legend.position="bottom")
    ggplotly(p)
  })

  output$bay_rope <- renderPlotly({
    sm <- bay_res()$sm
    n_sim <- 30000
    p_ctrl <- sm$posterior_mean[sm$arm=="control"][1]
    p_trt  <- sm$posterior_mean[sm$arm!="control"][1]
    n_ctrl <- sm$n[sm$arm=="control"][1]
    n_trt  <- sm$n[sm$arm!="control"][1]
    d <- rbeta(n_sim,p_trt*n_trt+1,(1-p_trt)*n_trt+1) -
         rbeta(n_sim,p_ctrl*n_ctrl+1,(1-p_ctrl)*n_ctrl+1)
    df <- tibble(diff=d,
                 region=case_when(d<(-0.005)~"Negative",
                                  d>0.005~"Positive",
                                  TRUE~"ROPE"))
    p <- ggplot(df,aes(diff,fill=region))+
      geom_histogram(bins=60,alpha=0.8)+
      scale_fill_manual(values=c(Positive="#27AE60",ROPE="#F39C12",Negative="#C0392B"))+
      geom_vline(xintercept=c(-0.005,0.005),linetype="dashed")+
      labs(x="Treatment − Control",y="Count",fill=NULL)+
      theme_minimal(base_size=9)+theme(legend.position="bottom")
    ggplotly(p)
  })

  # ── Causal Methods ──────────────────────────────────────────────────────────
  causal_res <- reactive({
    sys$run_causal_analysis(input$caus_exp)
  })

  output$cuped_res <- renderText({
    cr <- causal_res()$cuped
    raw_ate  <- cr$raw$ate[1]
    cup_ate  <- cr$cuped$ate[1]
    glue(
      "CUPED Analysis\n{strrep('─',40)}\n",
      "Theta (covariate coefficient): {round(cr$theta,4)}\n",
      "Variance reduction: {round(cr$variance_reduction*100,1)}%\n",
      "Power improvement: +{round(cr$power_improvement*100,1)}%\n\n",
      "ATE (raw)  : {round(raw_ate,4)}\n",
      "ATE (CUPED): {round(cup_ate,4)}\n",
      "Relative precision gain: {round(cr$variance_reduction*100,1)}%"
    )
  })

  output$novelty_plot <- renderPlotly({
    nov <- causal_res()$novelty
    if (!nrow(nov)) return(plotly_empty())
    p <- ggplot(nov,aes(window,ate_window,fill=novelty_ratio>0.8))+
      geom_col(alpha=0.8)+
      scale_fill_manual(values=c("TRUE"="#1B3A6B","FALSE"="#E67E22"),
                        labels=c("FALSE"="Novelty decay","TRUE"="Stable"),name=NULL)+
      geom_hline(yintercept=nov$ate_window[1],linetype="dashed",colour="grey50")+
      labs(x="Exposure window",y="ATE by window")+
      theme_minimal(base_size=9)+theme(legend.position="bottom")
    ggplotly(p)
  })

  output$cate_heatmap <- renderPlotly({
    cate <- causal_res()$cate
    p <- ggplot(cate,aes(segment,"CATE",fill=mean_cate,
                         text=glue("CATE: {round(mean_cate,4)}")))+
      geom_tile(colour="white")+
      geom_text(aes(label=sprintf("%+.4f",mean_cate)),size=3.5)+
      scale_fill_gradient2(low="#C0392B",mid="white",high="#1B3A6B",midpoint=0)+
      labs(x=NULL,y=NULL)+
      theme_minimal(base_size=10)+theme(panel.grid=element_blank())
    ggplotly(p,tooltip="text")
  })

  # ── Subgroups ───────────────────────────────────────────────────────────────
  sg_res <- reactive({
    r <- sys$get_result(input$sg_exp)
    analyse_subgroups(r$data, subgroup_vars=input$sg_var)
  })

  output$sg_plot <- renderPlotly({
    df <- sg_res()
    if (!nrow(df)) return(plotly_empty())
    p <- ggplot(df,aes(subgroup_value,ate,
                        fill=significant_05,ymin=ci_lo,ymax=ci_hi))+
      geom_col(alpha=0.8)+
      geom_errorbar(width=0.3)+
      geom_hline(yintercept=0,linetype="dashed")+
      scale_fill_manual(values=c("TRUE"="#27AE60","FALSE"="#BDC3C7"),
                        name="p<0.05")+
      coord_flip()+
      labs(x=NULL,y="ATE")+
      theme_minimal(base_size=10)+theme(legend.position="bottom")
    ggplotly(p)
  })

  output$sg_dt <- renderDT({
    sg_res() |>
      select(subgroup_var,subgroup_value,n_ctrl,n_trt,mean_ctrl,mean_trt,
             ate,p_value,significant_05,relative_lift) |>
      mutate(across(where(is.numeric),~round(.x,4))) |>
      datatable(options=list(pageLength=10,scrollX=TRUE),rownames=FALSE) |>
      formatStyle("significant_05",
                  backgroundColor=styleEqual(c(TRUE,FALSE),c("#d5e8d4","white")))
  })

  # ── Meta-Learning ───────────────────────────────────────────────────────────
  output$arch_dt <- renderDT({
    sys$get_archive() |>
      mutate(across(where(is.numeric),~round(.x,4))) |>
      datatable(options=list(pageLength=8,scrollX=TRUE),rownames=FALSE)
  })

  output$prior_dt <- renderDT({
    sys$get_meta()$domain_summary() |>
      mutate(across(where(is.numeric),~round(.x,4))) |>
      datatable(options=list(dom="t"),rownames=FALSE)
  })

  output$shrink_out <- renderText({
    r  <- sys$get_result(input$shr_exp)
    d  <- r$decisions
    ate<- d$bayes$ate_estimate %||% d$freq$ate %||% 0
    sh <- sys$get_meta()$shrinkage_estimate(r$spec$domain, ate, abs(ate)*0.2)
    glue(
      "Domain: {sh$domain}\n",
      "Observed ATE  : {round(sh$observed,4)}\n",
      "Prior mean    : {round(sh$prior_mean,4)}\n",
      "Shrinkage λ   : {round(sh$shrinkage_factor,3)}\n",
      "Shrunken ATE  : {round(sh$shrunken,4)}\n",
      "(Closer to prior when evidence is weak)"
    )
  })

  # ── Sample Size ─────────────────────────────────────────────────────────────
  output$ss_result <- renderText({
    n <- required_n(input$ss_base, input$ss_mde, input$ss_alpha, input$ss_power)
    if (input$ss_seq) n <- ceiling(n * 1.20)
    glue(
      "Required n per arm: {comma(n)}\n",
      "Total sample size : {comma(2*n)}\n",
      "At {comma(round(n/28,0))}/day → {ceiling(n*2/(n/28))} days at 50/50 split\n",
      "{if(input$ss_seq) '(+20% sequential correction applied)' else ''}"
    )
  })

  output$power_curve <- renderPlotly({
    mdes <- seq(0.005, 0.05, by=0.001)
    ns   <- map_dbl(mdes, ~ required_n(input$ss_base,.x,input$ss_alpha,input$ss_power))
    if (input$ss_seq) ns <- ns * 1.20
    df <- tibble(mde=mdes*100, n_per_arm=ns)
    p  <- ggplot(df,aes(mde,n_per_arm))+
      geom_line(colour="#1B3A6B",linewidth=1)+
      geom_point(data=tibble(mde=input$ss_mde*100,
                             n_per_arm=required_n(input$ss_base,input$ss_mde,
                                                   input$ss_alpha,input$ss_power)*
                               (1+0.20*input$ss_seq)),
                 colour="#C0392B",size=4)+
      scale_y_continuous(labels=comma)+
      labs(x="MDE (%)",y="N per arm",
           title="Sample size vs minimum detectable effect")+
      theme_minimal(base_size=10)
    ggplotly(p)
  })
}

shinyApp(ui, server)
