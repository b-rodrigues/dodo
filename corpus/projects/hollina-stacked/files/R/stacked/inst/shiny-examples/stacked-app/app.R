#### -----------------------------------------------------------------------------
## stacked-app.R
## Written by Coady Wing and Alex Hollingsworth.
##
## A focused interactive explainer for the "sign flip" that stacked
## difference-in-differences can produce -- and the corrective (Q) weights that
## fix it. The display mirrors Panel A of the paper's main simulated figure
## (exhibits/main-figure/code/05-simulated-figure.R) and the paper's main-table
## Panel A (exhibits/main-table). All numbers update live with the sliders at
## the bottom; the app opens on the paper's sign-flip parameterization.
## -----------------------------------------------------------------------------

library(shiny)
library(data.table)
library(ggplot2)
library(fixest)
library(stacked)

# WASM/webR builds of fixest are single-threaded; setting this explicitly also
# avoids thread auto-detection overhead on regular machines.
fixest::setFixest_nthreads(1)

## =============================================================================
## Style constants (ported from the exhibit's style.R). NOTE: the exhibit uses
## Roboto via showtext/font_add_google; that download fails in webR/shinylive,
## so this app deliberately uses the default sans font instead. Everything else
## -- colors, fillable shapes, sizes -- matches the paper figure.
## =============================================================================
highlight_color <- "#E64173"   # corrective (Q) series: the preferred estimate
grey_fill       <- "grey60"
grey_line       <- "grey55"
border_color    <- "black"

LAB_Q <- "Stacked TWFE, corrective weights"
LAB_N <- "Stacked TWFE"

shp_primary <- 21   # circle -> corrective series (fillable)
shp_grey    <- 22   # square -> non-corrective series (fillable)

pt_size <- 3.0; pt_stroke <- 0.7
ci_w <- 0.6; ref_w <- 0.6; zero_w <- 0.4; att_w <- 0.7
lab_size <- 3.2; ann_size <- 3.0

base_theme <- theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", size = 15, hjust = 0,
                                 margin = margin(b = 2)),
    plot.subtitle = element_text(size = 12, hjust = 0, margin = margin(b = 6)),
    axis.title    = element_text(size = 12),
    axis.text     = element_text(size = 11),
    axis.text.y   = element_text(hjust = 1),
    plot.margin   = margin(t = 5, r = 10, b = 5, l = 6, unit = "pt"),
    legend.position = "bottom",
    legend.text   = element_text(size = 11)
  )

## =============================================================================
## Data-generating process (verbatim logic from the paper's Shiny presets;
## the seed is fixed so identical inputs always produce the identical draw).
## =============================================================================
make_group <- function(group_id, n_units, years, year_fe, avg, slope, g, te, te_m,
                       unit_noise, group_noise, obs_noise, panel_start) {
  grp <- data.table(group = as.integer(rep(group_id, n_units)))
  grp[, unit := .I]
  grp <- grp[rep(seq_len(.N), each = length(years))]
  grp[, year := rep(years, times = n_units)]
  grp[, group_unit := as.integer(group * 1000 + unit)]
  
  grp[, value := avg + slope * (year - (panel_start + length(years) / 2))]
  
  # FE noise: one draw per group, one per unit, one per year. Unit, group, and
  # year effects are fully absorbed by two-way fixed effects, so they never
  # reach the estimates' standard errors -- only the idiosyncratic
  # unit-by-period term below propagates to inference.
  grp[, group_fe := group_noise * rnorm(1)]
  grp[, unit_fe := unit_noise * rnorm(1), by = "unit"]
  grp[, idio := obs_noise * rnorm(.N)]
  grp <- merge(grp, year_fe, by = "year", all.x = TRUE)
  
  grp[, untreated_no_error := value]
  grp[, untreated := untreated_no_error + group_fe + year_fe + unit_fe + idio]
  
  if (is.na(g)) {
    grp[, treatment_effect := 0]
    grp[, time_treated := NA_integer_]
  } else {
    grp[, treatment_effect := fifelse(year >= g, te + te_m * (year - g), 0)]
    grp[, time_treated := g]
  }
  
  grp[, dep_var := untreated + treatment_effect]
  grp[, dep_var_no_error := untreated_no_error + treatment_effect]
  grp[, event_time := year - time_treated]
  grp
}

# Build the whole panel from a plain list of slider values (kept a pure
# function so it can be validated outside Shiny).
simulate_panel <- function(inp) {
  set.seed(20240215)
  years <- as.integer(seq(from = inp$panel[1], to = inp$panel[2], by = 1))
  year_fe <- data.table(year = years,
                        year_fe = inp$year_noise_size * rnorm(length(years)))
  rbind(
    make_group(1L, inp$Ng1, years, year_fe, inp$avg_1, inp$m1, inp$g1, inp$te1,
               inp$te_m1, inp$unit_noise_size, inp$group_noise_size,
               inp$obs_noise_size, inp$panel[1]),
    make_group(3L, inp$Ng3, years, year_fe, inp$avg_3, inp$m3, inp$g3, inp$te3,
               inp$te_m3, inp$unit_noise_size, inp$group_noise_size,
               inp$obs_noise_size, inp$panel[1]),
    make_group(5L, inp$Ng5, years, year_fe, inp$avg_5, inp$m5, NA_integer_, 0, 0,
               inp$unit_noise_size, inp$group_noise_size,
               inp$obs_noise_size, inp$panel[1])
  )
}

## =============================================================================
## Core computation. From the simulated panel, build the stack (vendored
## build_stack), fit both estimators, and return everything the plots, table,
## and explainer need. Returns NULL if no identified sub-experiment survives.
## =============================================================================
compute_fit <- function(d, kp, kq, control_type, nyt_val,
                        Ng1, te1, Ng3, te3) {
  st <- tryCatch(
    suppressWarnings(build_stack(
      data = d[, .(year, group_unit, time_treated, dep_var)],
      time_var = "year", unit_var = "group_unit", adopt_var = "time_treated",
      kappa_pre = kp, kappa_post = kq, control_type = control_type,
      nyt_horizon = nyt_val, weight_type = "unit_weights")),
    error = function(e) NULL)
  if (is.null(st) || nrow(st) == 0) return(NULL)
  setnames(st, "dep_var", "y")
  
  # Keep only identified sub-experiments (both treated and control units).
  idk <- unique(st[, .(group_unit, sub_exp, treat)])[
    , .(nD = sum(treat == 1), nC = sum(treat == 0)), by = sub_exp]
  st <- st[sub_exp %in% idk[nD > 0 & nC > 0, sub_exp]]
  if (nrow(st) == 0) return(NULL)
  
  ## ---- per-cohort weight bases + ATTs (mechanism panel / table rows) --------
  u <- unique(st[event_time == 0, .(group_unit, sub_exp, treat)])
  k <- u[, .(mD = as.double(sum(treat == 1)),
             mC = as.double(sum(treat == 0))), by = sub_exp]
  k[, `:=`(wT = mD / sum(mD), S = mD * mC / (mD + mC))][, wS := S / sum(S)]
  setorder(k, sub_exp)
  k[, att := sapply(sub_exp, function(g) {
    sg <- st[sub_exp == g]
    m <- feols(y ~ i(event_time, treat, ref = -1) | group_unit + year,
               sg, cluster = ~group_unit)
    b <- coef(m); mean(b[grep("event_time::[0-9]", names(b))])
  })]
  k[, n := as.integer(mD)]
  k[, lab := sprintf("Year %d (%s units)", sub_exp,
                     trimws(format(n, big.mark = ",")))]
  
  ## ---- pooled non-corrective TWFE (interacted FE), delta-method aggregate ---
  fml <- y ~ i(event_time, treat, ref = -1) | group_unit^sub_exp + year^sub_exp
  m_fe <- feols(fml, st, cluster = ~group_unit)
  pn <- grep("event_time::[0-9]", names(coef(m_fe)))
  Lfe <- rep(0, length(coef(m_fe))); Lfe[pn] <- 1 / length(pn)
  att_fe <- sum(Lfe * coef(m_fe))
  se_fe  <- sqrt(drop(t(Lfe) %*% vcov(m_fe) %*% Lfe))
  
  ## ---- pooled corrective TWFE: saturated Q-weighted (stackreg default) ------
  m_q <- feols(y ~ treat * i(event_time, ref = -1), st,
               weights = ~q_weight, cluster = ~group_unit)
  cn <- names(coef(m_q))
  isp <- grepl("^treat:event_time::[0-9]+$", cn)   # post-period interactions
  att_q <- mean(coef(m_q)[isp])
  wq <- rep(1 / sum(isp), sum(isp))
  se_q <- sqrt(drop(t(wq) %*% vcov(m_q)[isp, isp, drop = FALSE] %*% wq))
  
  ## ---- event-study series for the middle panel ------------------------------
  prN <- as.data.table(fixest::iplot(m_fe, only.params = TRUE)$prms)
  esN <- prN[, .(event_time = x, estimate, ci_lo = ci_low, ci_hi = ci_high)]
  esN <- esN[event_time != -1][, series := LAB_N]
  
  ix <- grep("^treat:event_time::-?[0-9]+$", cn)
  etq <- as.integer(sub("^treat:event_time::(-?[0-9]+)$", "\\1", cn[ix]))
  bq  <- coef(m_q)[ix]; sq <- sqrt(diag(vcov(m_q))[ix])
  esQ <- data.table(event_time = etq, estimate = as.numeric(bq),
                    ci_lo = bq - 1.96 * sq, ci_hi = bq + 1.96 * sq,
                    series = LAB_Q)
  ref_row <- function(lab) data.table(event_time = -1L, estimate = 0,
                                      ci_lo = NA_real_, ci_hi = NA_real_,
                                      series = lab)
  es <- rbind(esN, esQ, ref_row(LAB_N), ref_row(LAB_Q))
  
  ## ---- shared y-limits, aggregates, divergence ------------------------------
  ylim <- range(c(es$ci_lo, es$ci_hi, k$att, 0), na.rm = TRUE)
  ylim <- ylim + c(-0.06, 0.10) * diff(ylim)
  
  truth_post <- (Ng1 * te1 + Ng3 * te3) / (Ng1 + Ng3)
  diff_agg   <- k[, sum(wT * att)] - k[, sum(wS * att)]
  
  list(es = es, k = k, ylim = ylim,
       att_fe = att_fe, se_fe = se_fe, att_q = att_q, se_q = se_q,
       agg_corr = k[, sum(wT * att)], agg_prec = k[, sum(wS * att)],
       D = k[, sum(abs(wS - wT))], truth_post = truth_post, diff_agg = diff_agg)
}

## =============================================================================
## Plot builders (ported from the exhibit's panel_*_styled, default font).
## =============================================================================
panel_raw_styled <- function(d, g1, g3, panel_start, panel_end) {
  labs <- c("1" = sprintf("Adopts year %d", g1),
            "3" = sprintf("Adopts year %d", g3),
            "5" = "Never treated")
  avg <- d[, .(y = mean(dep_var_no_error)), by = .(group, year)]
  avg[, grp := factor(labs[as.character(group)], levels = labs)]
  labs_dt <- avg[year == max(year)]
  span <- panel_end - panel_start
  xmax <- panel_end + 0.02 * span
  ggplot(avg, aes(year, y, color = grp, linetype = grp)) +
    geom_vline(xintercept = c(g1 - 0.5, g3 - 0.5), linetype = "dashed",
               linewidth = ref_w, color = "grey60") +
    geom_line(linewidth = 0.9) +
    geom_text(data = labs_dt, aes(x = year + 0.02 * span, label = grp),
              hjust = 0, size = lab_size, show.legend = FALSE) +
    scale_color_manual(guide = "none",
                       values = setNames(c(highlight_color, grey_line, "black"), labs)) +
    scale_linetype_manual(guide = "none",
                          values = setNames(c("solid", "solid", "dashed"), labs)) +
    scale_x_continuous(limits = c(panel_start, xmax + 0.45 * span)) +
    base_theme +
    labs(title = "Group means over time",
         subtitle = "Simulated outcome (noise-free)", x = "Year", y = NULL)
}

panel_es_styled <- function(es, att_fe, att_q, kp, kq, truth_post, ylim) {
  es <- copy(es)
  es[, series := factor(series, levels = c(LAB_N, LAB_Q))]
  dodge <- position_dodge(width = 0.4)
  ggplot(es, aes(event_time, estimate, group = series)) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = zero_w) +
    geom_vline(xintercept = -0.5, linetype = "dashed", linewidth = ref_w) +
    annotate("segment", x = -kp - 0.5, xend = -0.5, y = 0, yend = 0,
             color = "black", linewidth = 0.8) +
    annotate("segment", x = -0.5, xend = -0.5, y = 0, yend = truth_post,
             color = "black", linewidth = 0.8) +
    annotate("segment", x = -0.5, xend = kq + 0.5, y = truth_post,
             yend = truth_post, color = "black", linewidth = 0.8) +
    annotate("segment", x = -0.5, xend = kq + 0.5, y = att_q, yend = att_q,
             color = highlight_color, linetype = "longdash", linewidth = att_w) +
    annotate("segment", x = -0.5, xend = kq + 0.5, y = att_fe, yend = att_fe,
             color = grey_line, linetype = "longdash", linewidth = att_w) +
    geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi, color = series),
                  width = 0, linewidth = ci_w, position = dodge, na.rm = TRUE) +
    geom_point(aes(fill = series, shape = series), color = border_color,
               size = pt_size, stroke = pt_stroke, position = dodge,
               na.rm = TRUE) +
    scale_color_manual(name = NULL, limits = c(LAB_Q, LAB_N),
                       values = setNames(c(highlight_color, grey_line),
                                         c(LAB_Q, LAB_N))) +
    scale_fill_manual(name = NULL, limits = c(LAB_Q, LAB_N),
                      values = setNames(c(highlight_color, grey_fill),
                                        c(LAB_Q, LAB_N))) +
    scale_shape_manual(name = NULL, limits = c(LAB_Q, LAB_N),
                       values = setNames(c(shp_primary, shp_grey),
                                         c(LAB_Q, LAB_N))) +
    scale_x_continuous(limits = c(-kp - 0.5, kq + 0.5)) +
    coord_cartesian(ylim = ylim) +
    base_theme +
    guides(color = guide_legend(nrow = 2), fill = guide_legend(nrow = 2)) +
    labs(title = "Stacked event study",
         subtitle = "Effect on simulated outcome", x = "Event time", y = NULL)
}

panel_mech_styled <- function(tab, att_fe, att_q, ylim, truth_post) {
  tab <- copy(tab)
  xmax_line <- 1.0; xmax_panel <- 1.45
  tab[, xlab := pmax(wS, wT) + 0.025 * xmax_panel]
  note_dy <- 0.035 * diff(ylim)
  
  ggplot(tab) +
    geom_hline(yintercept = 0, color = "grey70", linewidth = zero_w) +
    annotate("segment", x = 0, xend = xmax_line, y = truth_post,
             yend = truth_post, color = "black", linewidth = 0.8) +
    annotate("text", x = 0.02 * xmax_panel, y = truth_post - note_dy,
             hjust = 0, vjust = 1, size = ann_size, color = "black",
             label = "True (corrective) effect") +
    annotate("segment", x = 0, xend = xmax_line, y = att_q, yend = att_q,
             color = highlight_color, linetype = "longdash", linewidth = att_w) +
    annotate("segment", x = 0, xend = xmax_line, y = att_fe, yend = att_fe,
             color = grey_line, linetype = "longdash", linewidth = att_w) +
    geom_segment(data = tab[abs(wS - wT) > 0.04 * xmax_panel],
                 aes(x = wS, xend = wT - sign(wT - wS) * 0.022 * xmax_panel,
                     y = att, yend = att),
                 color = "grey55", linewidth = 0.6,
                 arrow = arrow(length = unit(0.09, "in"), type = "closed")) +
    geom_segment(data = tab[abs(wS - wT) <= 0.04 * xmax_panel],
                 aes(x = wS, xend = wT, y = att, yend = att),
                 color = "grey55", linewidth = 0.6) +
    geom_point(aes(wT, att), shape = shp_primary, fill = highlight_color,
               color = border_color, size = pt_size, stroke = pt_stroke) +
    geom_point(aes(wS, att), shape = shp_grey, fill = grey_fill,
               color = border_color, size = pt_size, stroke = pt_stroke) +
    geom_text(aes(xlab, att, label = lab), hjust = 0, size = ann_size,
              color = "grey20") +
    annotate("text", x = xmax_panel, y = att_q + note_dy, hjust = 1, vjust = 0,
             size = ann_size, color = highlight_color,
             label = "Corrective avg.") +
    annotate("text", x = xmax_panel, y = att_fe + note_dy, hjust = 1, vjust = 0,
             size = ann_size, color = "grey40", label = "Precision avg.") +
    scale_x_continuous(limits = c(0, xmax_panel), breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0.01, 0))) +
    coord_cartesian(ylim = ylim) +
    base_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank()) +
    labs(title = "Effect vs. sub-experiment weight",
         subtitle = "Sub-experiment ATT", x = "Sub-experiment weight", y = NULL)
}

## =============================================================================
## Number-formatting helpers for the live table.
## =============================================================================
fmt_i  <- function(x) formatC(round(x), format = "d", big.mark = ",")
fmt_2  <- function(x) formatC(x, format = "f", digits = 2)
fmt_se <- function(x) sprintf("(%s)", fmt_2(x))
MINUS  <- "−"   # true minus sign
TIMES  <- "×"

watt_str <- function(w, att, total) {
  terms <- vapply(seq_along(w), function(i) {
    a <- round(att[i])
    av <- if (a >= 0) fmt_i(a) else sprintf("(%s%s)", MINUS, fmt_i(abs(a)))
    sprintf("%s%s%s", fmt_2(w[i]), TIMES, av)
  }, character(1))
  paste0(paste(terms, collapse = " + "), " = ", fmt_i(total))
}

## =============================================================================
## UI
## =============================================================================
page <- function(...) div(class = "page", ...)
mid_wrapper <- function(...) div(class = "wrap wrap-wide", ...)
border_container <- function(class = "", ...) div(class = paste("card", class), ...)
caps_header <- function(text = "", class = "") h3(class = paste("caps-header", class), text)

ui <- page(
  mid_wrapper(
    tags$head(
      tags$link(rel = "stylesheet", type = "text/css", href = "style.css"),
      tags$style(HTML("
        .wrap-wide { max-width: 74rem; }
        .plot-row {
          display: grid; grid-template-columns: 1fr; gap: 1rem; margin: 1rem 0;
        }
        @media (min-width: 900px) {
          .plot-row { grid-template-columns: 1.1fr 1fr 1fr; }
        }
        .t1 { border-collapse: collapse; width: 100%; font-size: 0.9rem; }
        .t1 th, .t1 td { padding: 0.3rem 0.5rem; text-align: right;
                         border-bottom: 1px solid #e5e7eb; }
        .t1 th { color: #334155; font-weight: 600; vertical-align: bottom;
                 line-height: 1.15; }
        .t1 td.lab, .t1 th.lab { text-align: left; }
        .t1 tr.head2 th { border-bottom: 2px solid #cbd5e1; }
        .t1 td.corr { color: #E64173; font-weight: 600; }
        .t1 td.se { color: #64748b; }
        .t1 tr.subhead td { font-style: italic; color: #475569;
                            border-bottom: none; padding-top: 0.5rem; }
        .t1 td.formula { text-align: left; color: #334155; }
        .t1 tr.agg td { border-top: 1px solid #cbd5e1; }
        
        /* --- ADD THESE TWO RULES TO FIX THE OVERLAP --- */
        .input-grid .form-group { margin-bottom: 1.8rem; }
        .input-grid label { line-height: 1.3; margin-bottom: 0.5rem; display: block; }
    "))
    ),
    shiny::withMathJax(),
    
    tags$h1(class = "app-title",
            "Stacked DiD: an interactive example"),
    div(class = "note",
        p("stacked TWFE weights each adoption cohort by statistical ",
          tags$em("precision"), " (its treated x control mass). Corrective (Q) weights ensure that ",
          "each cohort is weighted by its share of treated units, recovering the target ",
          "average effect."
        ),
        p("The three panels and the table below mirror Panel A ",
          "of the paper's main figure and table; every number updates live with ",
          "the sliders at the bottom. Change the parameters to get a better understanding of when the corrective weights matter."
        ),
        p("Pre-set scenarios:")
    ),
    div(class = "preset-row",
        tags$button(id = "preset_signflip", type = "button",
                    class = "action-button preset-btn",
                    "Sign flip (paper example)"),
        tags$button(id = "preset_unparallel", type = "button",
                    class = "action-button preset-btn",
                    "(Un)parallel trends"),
        tags$button(id = "preset_unparallel_flip", type = "button",
                    class = "action-button preset-btn",
                    "(Un)parallel trends + sign flip"),
        tags$button(id = "preset_short", type = "button",
                    class = "action-button preset-btn",
                    "Short post-period")),
    
    div(class = "plot-row",
        plotOutput("raw_panel",  height = "360px"),
        plotOutput("es_panel",   height = "360px"),
        plotOutput("mech_panel", height = "360px")),
    
    h3("The paper's Table 1, computed for the current design"),
    border_container(class = "mt-lg", uiOutput("table_panelA")),
    
    h3("What is going on"),
    border_container(class = "mt-lg", uiOutput("explainer")),
    
    caps_header("Adjust the design"),
    div(
      class = "input-grid",
      div(
        caps_header("Treatment group 1 (early adopters)"),
        sliderInput("avg_1", "Average value:", 75, min = -100, max = 100),
        sliderInput("m1", "Slope:", value = 0, min = -10, max = 10, step = 0.5),
        sliderInput("te1", "Treatment effect:", 300, min = -1000, max = 1000),
        sliderInput("te_m1", "Treatment effect slope:", value = 0, min = -10, max = 10, step = 0.05),
        sliderInput("g1", "Adoption year:", value = 11, min = 1, max = 100, step = 1, sep = ""),
        sliderInput("Ng1", "Units in group 1:", value = 10, min = 1, max = 1000, step = 1, sep = "")
      ),
      div(
        caps_header("Treatment group 2 (late adopters)"),
        sliderInput("avg_3", "Average value:", 50, min = -100, max = 100),
        sliderInput("m3", "Slope:", value = 0, min = -10, max = 10, step = 0.5),
        sliderInput("te3", "Treatment effect:", -100, min = -1000, max = 1000),
        sliderInput("te_m3", "Treatment effect slope:", value = 0, min = -10, max = 10, step = 0.05),
        sliderInput("g3", "Adoption year:", value = 60, min = 1, max = 100, step = 1, sep = ""),
        sliderInput("Ng3", "Units in group 2:", value = 1000, min = 1, max = 1000, step = 1, sep = "")
      ),
      div(
        caps_header("Never-treated group"),
        sliderInput("avg_5", "Average value:", 100, min = -100, max = 100),
        sliderInput("m5", "Slope:", value = 0, min = -10, max = 10, step = 0.5),
        sliderInput("Ng5", "Units, never treated:", value = 10, min = 1, max = 1000, step = 1, sep = "")
      ),
      div(
        caps_header("Panel and design"),
        sliderInput("panel", "Panel years:", c(1, 100), min = 1, max = 100, step = 1, sep = ""),
        sliderInput("event_time", "Event-time bounds:", c(-5, 5), min = -30, max = 30, step = 1, sep = ""),
        radioButtons(
          inputId = "controls",
          label = "Who should be controls",
          choices = list(
            "Both never treated and not yet treated" = "both",
            "Only never treated" = "never_treated",
            "Only not yet treated" = "not_yet_treated"
          )
        ),
        conditionalPanel(
          condition = "input.controls != 'never_treated'",
          numericInput("nyt_horizon", "NYT horizon (blank = all):",
                       value = NA, min = 1, step = 1)
        ),
        sliderInput("year_noise_size", "Year FE size:", 100, min = 0, max = 1000, step = 10, sep = ""),
        sliderInput("unit_noise_size", "Unit FE size:", 100, min = 0, max = 1000, step = 10, sep = ""),
        sliderInput("group_noise_size", "Group FE size:", 100, min = 0, max = 1000, step = 10, sep = ""),
        sliderInput("obs_noise_size", "Idiosyncratic noise size:", 25, min = 0, max = 1000, step = 5, sep = "")
      )
    )
  )
)

## =============================================================================
## Server
## =============================================================================
server <- function(input, output, session) {
  
  observeEvent(input$preset_signflip, {
    updateSliderInput(inputId = "avg_1", value = 75)
    updateSliderInput(inputId = "m1", value = 0)
    updateSliderInput(inputId = "te1", value = 300)
    updateSliderInput(inputId = "te_m1", value = 0)
    updateSliderInput(inputId = "g1", value = 11)
    updateSliderInput(inputId = "Ng1", value = 10)
    updateSliderInput(inputId = "avg_3", value = 50)
    updateSliderInput(inputId = "m3", value = 0)
    updateSliderInput(inputId = "te3", value = -100)
    updateSliderInput(inputId = "te_m3", value = 0)
    updateSliderInput(inputId = "g3", value = 60)
    updateSliderInput(inputId = "Ng3", value = 1000)
    updateSliderInput(inputId = "avg_5", value = 100)
    updateSliderInput(inputId = "m5", value = 0)
    updateSliderInput(inputId = "Ng5", value = 10)
    updateSliderInput(inputId = "panel", value = c(1, 100))
    updateSliderInput(inputId = "event_time", value = c(-5, 5))
    updateNumericInput(inputId = "nyt_horizon", value = NA)
    updateRadioButtons(inputId = "controls", selected = "both")
    updateSliderInput(inputId = "year_noise_size", value = 100)
    updateSliderInput(inputId = "unit_noise_size", value = 100)
    updateSliderInput(inputId = "group_noise_size", value = 100)
    updateSliderInput(inputId = "obs_noise_size", value = 25)
  })
  
  observeEvent(input$preset_unparallel, {
    updateSliderInput(inputId = "avg_1", value = 50)
    updateSliderInput(inputId = "m1", value = 5)
    updateSliderInput(inputId = "te1", value = 20)
    updateSliderInput(inputId = "te_m1", value = 0)
    updateSliderInput(inputId = "g1", value = 11)
    updateSliderInput(inputId = "Ng1", value = 20)
    updateSliderInput(inputId = "avg_3", value = 50)
    updateSliderInput(inputId = "m3", value = 5)
    updateSliderInput(inputId = "te3", value = 100)
    updateSliderInput(inputId = "te_m3", value = 0)
    updateSliderInput(inputId = "g3", value = 60)
    updateSliderInput(inputId = "Ng3", value = 1000)
    updateSliderInput(inputId = "avg_5", value = 50)
    updateSliderInput(inputId = "m5", value = -5)
    updateSliderInput(inputId = "Ng5", value = 2)
    updateSliderInput(inputId = "panel", value = c(1, 100))
    updateSliderInput(inputId = "event_time", value = c(-10, 20))
    updateSliderInput(inputId = "obs_noise_size", value = 25)
  })
  
  observeEvent(input$preset_unparallel_flip, {
    updateSliderInput(inputId = "avg_1", value = 50)
    updateSliderInput(inputId = "m1", value = 5)
    updateSliderInput(inputId = "te1", value = 20)
    updateSliderInput(inputId = "te_m1", value = 0)
    updateSliderInput(inputId = "g1", value = 11)
    updateSliderInput(inputId = "Ng1", value = 20)
    updateSliderInput(inputId = "avg_3", value = 50)
    updateSliderInput(inputId = "m3", value = 5)
    updateSliderInput(inputId = "te3", value = -100)
    updateSliderInput(inputId = "te_m3", value = 0)
    updateSliderInput(inputId = "g3", value = 60)
    updateSliderInput(inputId = "Ng3", value = 1000)
    updateSliderInput(inputId = "avg_5", value = 50)
    updateSliderInput(inputId = "m5", value = -5)
    updateSliderInput(inputId = "Ng5", value = 2)
    updateSliderInput(inputId = "panel", value = c(1, 100))
    updateSliderInput(inputId = "event_time", value = c(-10, 20))
    updateSliderInput(inputId = "obs_noise_size", value = 25)
  })
  
  observeEvent(input$preset_short, {
    updateSliderInput(inputId = "avg_1", value = 75)
    updateSliderInput(inputId = "m1", value = 0)
    updateSliderInput(inputId = "te1", value = 300)
    updateSliderInput(inputId = "te_m1", value = 0)
    updateSliderInput(inputId = "g1", value = 2)
    updateSliderInput(inputId = "Ng1", value = 1)
    updateSliderInput(inputId = "avg_3", value = 50)
    updateSliderInput(inputId = "m3", value = 0)
    updateSliderInput(inputId = "te3", value = 100)
    updateSliderInput(inputId = "te_m3", value = 0)
    updateSliderInput(inputId = "g3", value = 3)
    updateSliderInput(inputId = "Ng3", value = 1000)
    updateSliderInput(inputId = "avg_5", value = 100)
    updateSliderInput(inputId = "m5", value = 0)
    updateSliderInput(inputId = "Ng5", value = 10)
    updateSliderInput(inputId = "panel", value = c(1, 3))
    updateSliderInput(inputId = "event_time", value = c(-1, 0))
    updateSliderInput(inputId = "obs_noise_size", value = 25)
  })
  
  dt_raw <- reactive({
    simulate_panel(list(
      panel = input$panel, Ng1 = input$Ng1, Ng3 = input$Ng3, Ng5 = input$Ng5,
      avg_1 = input$avg_1, m1 = input$m1, g1 = input$g1, te1 = input$te1, te_m1 = input$te_m1,
      avg_3 = input$avg_3, m3 = input$m3, g3 = input$g3, te3 = input$te3, te_m3 = input$te_m3,
      avg_5 = input$avg_5, m5 = input$m5,
      year_noise_size = input$year_noise_size, unit_noise_size = input$unit_noise_size,
      group_noise_size = input$group_noise_size, obs_noise_size = input$obs_noise_size))
  })
  dt <- debounce(dt_raw, 300)
  
  fit <- reactive({
    d <- dt()
    kp <- abs(input$event_time[1]); kq <- input$event_time[2]
    nyt_val <- if (is.na(input$nyt_horizon)) NULL else as.integer(input$nyt_horizon)
    compute_fit(d, kp, kq, input$controls, nyt_val,
                input$Ng1, input$te1, input$Ng3, input$te3)
  })
  
  no_fit_msg <- div(class = "note",
                    p("No identified sub-experiment at these settings. Widen the panel, ",
                      "shorten the event-time window, or allow more controls."))
  
  output$raw_panel <- renderPlot({
    panel_raw_styled(dt(), input$g1, input$g3, input$panel[1], input$panel[2])
  }, res = 96)
  
  output$es_panel <- renderPlot({
    f <- fit(); req(f)
    panel_es_styled(f$es, f$att_fe, f$att_q, abs(input$event_time[1]),
                    input$event_time[2], f$truth_post, f$ylim)
  }, res = 96)
  
  output$mech_panel <- renderPlot({
    f <- fit(); req(f)
    panel_mech_styled(f$k, f$att_fe, f$att_q, f$ylim, f$truth_post)
  }, res = 96)
  
  output$table_panelA <- renderUI({
    f <- fit()
    if (is.null(f)) return(no_fit_msg)
    
    tags$table(class = "t1",
               tags$tr(class = "head1",
                       tags$th(class = "lab", rowspan = 2, "Estimator"),
                       tags$th(colspan = nrow(f$k), "Sub-experiment cohort ATTs"),
                       tags$th(rowspan = 2, "Pooled estimate")
               ),
               tags$tr(class = "head2",
                       lapply(seq_len(nrow(f$k)), function(i) tags$th(f$k$lab[i])),
               ),
               tags$tr(
                 tags$td(class = "lab", LAB_N),
                 lapply(seq_len(nrow(f$k)), function(i) tags$td(fmt_i(f$k$att[i]))),
                 tags$td(fmt_i(f$att_fe))
               ),
               tags$tr(
                 tags$td(class = "lab se"),
                 lapply(seq_len(nrow(f$k)), function(i) tags$td("")),
                 tags$td(class = "se", fmt_se(f$se_fe))
               ),
               tags$tr(
                 tags$td(class = "lab corr", LAB_Q),
                 lapply(seq_len(nrow(f$k)), function(i) tags$td(class = "corr", fmt_i(f$k$att[i]))),
                 tags$td(class = "corr", fmt_i(f$att_q))
               ),
               tags$tr(
                 tags$td(class = "lab se"),
                 lapply(seq_len(nrow(f$k)), function(i) tags$td("")),
                 tags$td(class = "se", fmt_se(f$se_q))
               )
    )
  })
  
  output$explainer <- renderUI({
    f <- fit()
    if (is.null(f)) return(no_fit_msg)
    
    idx <- seq_len(nrow(f$k))
    coh <- f$k$lab
    k   <- f$k
    
    s1_calc <- lapply(idx, function(i) {
      tags$li(sprintf("%s: %s%s%s/%s = %s", coh[i], fmt_i(k$mD[i]), TIMES, fmt_i(k$mC[i]),
                      fmt_i(k$mD[i] + k$mC[i]), fmt_2(k$S[i])))
    })
    
    s1_norm <- lapply(idx, function(i) {
      tags$li(sprintf("%s for the %s", fmt_2(k$wS[i]), coh[i]))
    })
    
    s2_calc <- lapply(idx, function(i) {
      tags$li(sprintf("%s: %s/%s = %s", coh[i], fmt_i(k$mD[i]), fmt_i(sum(k$mD)), fmt_2(k$wT[i])))
    })
    
    prec_avg <- watt_str(k$wS, k$att, f$agg_prec)
    corr_avg <- watt_str(k$wT, k$att, f$agg_corr)
    
    gap_calc <- lapply(idx, function(i) {
      tags$li(sprintf("%s: %s * (%s - %s) = %s", 
                      coh[i], fmt_i(k$att[i]), fmt_2(k$wT[i]), fmt_2(k$wS[i]), 
                      fmt_2(k$att[i] * (k$wT[i] - k$wS[i]))))
    })
    
    D_calc <- lapply(idx, function(i) {
      tags$li(sprintf("%s: |%s - %s| = %s", 
                      coh[i], fmt_2(k$wS[i]), fmt_2(k$wT[i]), fmt_2(abs(k$wS[i] - k$wT[i]))))
    })
    
    n1 <- input$Ng1; n2 <- input$Ng3
    tgt <- f$truth_post
    
    div(class = "stack-col",
        tags$p(tags$strong("The expected answer:"),
               "Weighting each treated unit equally, the average post-treatment effect should be,"),
        withMathJax(sprintf(
          "$$\\frac{%d \\times %d + %d \\times %d}{%d + %d} = %s.$$",
          n1, round(input$te1), n2, round(input$te3), n1, n2, fmt_i(tgt))),
        tags$p("Every quantity below is read straight from the table above. The ",
               "steps show how the two aggregate estimates and the divergence ",
               tags$em("D"), " are built from the sub-group ATTs, masses, and weights."),
        
        # --- STEP 1 ---
        tags$p(tags$strong("Step 1. stacked TWFE: "), "precision weights, ",
               HTML("w<sup>S</sup><sub>g</sub>"), "come from the masses."),
        withMathJax("$$w^S_g \\;\\propto\\; \\frac{m^D_g\\, m^C_g}{m^D_g + m^C_g}.$$"),
        tags$p("Plugging in the treated and control masses:", style = "margin-left: 20px;"),
        tags$ul(s1_calc, style = "margin-left: 30px;"),
        tags$p("Normalizing to shares gives (the precision-weight column):", style = "margin-left: 20px;"),
        tags$ul(s1_norm, style = "margin-left: 30px;"),
        
        # --- STEP 2 ---
        tags$p(tags$strong("Step 2. stacked TWFE with corrective weights: "),
               HTML("w<sup>T</sup><sub>g</sub>"), " from treated mass."),
        withMathJax("$$w^T_g = \\frac{m^D_g}{\\sum_g m^D_g}.$$"),
        tags$p("Each cohort's share of treated units (the corrective-weight column):", style = "margin-left: 20px;"),
        tags$ul(s2_calc, style = "margin-left: 30px;"),
        
        # --- STEP 3 ---
        tags$p(tags$strong("Step 3. The two aggregates "),
               "are weighted averages of the sub-group ATTs."),
        withMathJax(paste0(
          "$$\\widehat{\\text{ATT}}_{\\text{w/o corr.}} = \\sum_g w^S_g\\,",
          "\\text{ATT}_g, \\qquad \\widehat{\\text{ATT}}_{\\text{w/ corr.}} = ",
          "\\sum_g w^T_g\\,\\text{ATT}_g.$$")),
        tags$p("Precision (unweighted): ", tags$strong(prec_avg), style = "margin-left: 20px;"),
        tags$p("Corrective: ", tags$span(style = "color:#E64173;font-weight:600", corr_avg), style = "margin-left: 20px;"),
        tags$p("These match the regression-based estimates in the table (",
               fmt_i(f$agg_prec), " and ", fmt_i(f$agg_corr), ", up to rounding).", style = "margin-left: 20px;"),
        
        # --- STEP 4 ---
        tags$p(tags$strong("Step 4. The gap "),
               "between them is the effect times the weight difference."),
        withMathJax(paste0("$$\\widehat{\\text{ATT}}_{\\text{w/ corr.}} - ",
                           "\\widehat{\\text{ATT}}_{\\text{w/o corr.}} = \\sum_g \\text{ATT}_g",
                           "\\left(w^T_g - w^S_g\\right).$$")),
        tags$p("Cohort by cohort contributions to the gap:", style = "margin-left: 20px;"),
        tags$ul(gap_calc, style = "margin-left: 30px;"),
        tags$p(paste0("Total Gap: ", fmt_i(f$diff_agg)), style = "margin-left: 20px; font-weight: bold;"),
        tags$p("When the cohorts carry opposite signs, this gap can flip the sign of the aggregate.", style = "margin-left: 20px;"),
        
        # --- STEP 5 ---
        tags$p(tags$strong("Step 5. Design divergence "), tags$em("D"),
               " sums how far the precision weights sit from the corrective weights."),
        withMathJax("$$D = \\sum_g \\left| w^S_g - w^T_g \\right|.$$"),
        tags$p("Divergence contributions by cohort:", style = "margin-left: 20px;"),
        tags$ul(D_calc, style = "margin-left: 30px;"),
        tags$p(paste0("Total Divergence: ", fmt_2(f$D)), style = "margin-left: 20px; font-weight: bold;"),
        tags$p("D ranges from 0 (the two estimators agree) to a maximum of 2 (they can disagree most sharply). Divergence coupled with treatment effect heterogeneity",
               " can produce large differences in the estimated treatment effects.", style = "margin-left: 20px;")
    )
  })
}

shinyApp(ui = ui, server = server)