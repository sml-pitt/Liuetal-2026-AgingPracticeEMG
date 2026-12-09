# ============================================================
# Part 5: make_partial dependence plot
# ============================================================
## ============================================================
## HELPER: make_pdp_combined
## Layout: 4 rows × 5 columns
##   Row 1: Best model  | Reactive   — cols 1-4: OA Pre / OA Post / YA Pre / YA Post
##   Row 2: Best model  | Contextual
##   Row 3: Base model  | Reactive
##   Row 4: Base model  | Contextual
##   Col 5 (every row): per-subject spaghetti of slopes, lines connect Pre→Post,
##                      coloured by group, with group-mean ± SE overlaid
## ============================================================

make_pdp_combined <- function(model_best, model_base, bestMdlName, baseMdlName,
                              dat, muscle_name, tbl_summary, av,
                              fe_best, fe_base,
                              n_pts = 50, r2thre = 0.5, anova_p_thre = 0.05) {
  
  # Coalesce helper: return rhs if lhs is NA
  `%|%` <- function(a, b) if (!is.na(a)) a else b
  
  group_colours <- c("OA" = "#E76F51", "YA" = "#457B9D")
  visit_ltypes  <- c("Pre" = "solid",  "Post" = "dashed")
  visit_shapes  <- c("Pre" = 16,       "Post" = 17)
  
  # ── Helper: pull one value from an fe table by term name ─────────────────────
  pluck_fe <- function(fe, nm, col, silent = FALSE) {
    idx <- which(fe$term == nm)
    if (length(idx) == 0L) {
      if (silent) return(NA_real_)
      stop("Term '", nm, "' not found in fe table. Available terms:\n  ",
           paste(fe$term, collapse = "\n  "))
    }
    fe[[col]][idx[1]]
  }
  
  # ──────────────────────────────────────────────────────────────────────────────
  # Helper 1: build prediction grid from fe table
  #
  # Reference cell = YA × Pre
  #   groupOA   = indicator for OA
  #   visitPost = indicator for Post
  # ──────────────────────────────────────────────────────────────────────────────
  make_grid <- function(fe, focal_var) {
    e <- function(nm, silent = FALSE) pluck_fe(fe, nm, "estimate", silent)
    
    b0      <- e("(Intercept)")
    b_focal <- e(focal_var)
    b_gOA   <- e("groupOA")
    b_vPost <- e("visitPost")
    
    b_gOA_vPost       <- e("groupOA:visitPost",                     silent = TRUE) %|%
      e("visitPost:groupOA",                     silent = TRUE) %|% 0
    
    b_focal_gOA       <- e(paste0(focal_var, ":groupOA"),           silent = TRUE) %|%
      e(paste0("groupOA:", focal_var),           silent = TRUE) %|% 0
    
    b_focal_vPost     <- e(paste0(focal_var, ":visitPost"),         silent = TRUE) %|%
      e(paste0("visitPost:", focal_var),         silent = TRUE) %|% 0
    
    b_focal_gOA_vPost <- e(paste0(focal_var, ":groupOA:visitPost"), silent = TRUE) %|%
      e(paste0(focal_var, ":visitPost:groupOA"), silent = TRUE) %|%
      e(paste0("groupOA:visitPost:", focal_var), silent = TRUE) %|%
      e(paste0("visitPost:groupOA:", focal_var), silent = TRUE) %|% 0
    
    focal_seq <- seq(min(dat[[focal_var]], na.rm = TRUE),
                     max(dat[[focal_var]], na.rm = TRUE),
                     length.out = n_pts)
    
    tidyr::crossing(
      focal_val = focal_seq,
      group     = factor(c("YA", "OA"), levels = c("YA", "OA")),
      visit     = factor(c("Pre", "Post"), levels = c("Pre", "Post"))
    ) |>
      dplyr::mutate(
        gOA   = as.integer(group == "OA"),
        vPost = as.integer(visit == "Post"),
        EarlyAda_hat = b0
        + b_focal         * focal_val
        + b_gOA           * gOA
        + b_vPost         * vPost
        + b_focal_gOA     * focal_val * gOA
        + b_focal_vPost   * focal_val * vPost
        + b_gOA_vPost     * gOA * vPost
        + b_focal_gOA_vPost * focal_val * gOA * vPost
      ) |>
      dplyr::rename(!!focal_var := focal_val) |>
      dplyr::select(-gOA, -vPost)
  }
  
  # ──────────────────────────────────────────────────────────────────────────────
  # Helper 2: extract the group×visit×focal interaction p-value from fe table
  # ──────────────────────────────────────────────────────────────────────────────
  get_interaction_p <- function(fe, focal_var) {
    p <- function(nm) pluck_fe(fe, nm, "p_value", silent = TRUE)
    
    three_way <- p(paste0(focal_var, ":groupOA:visitPost")) %|%
      p(paste0(focal_var, ":visitPost:groupOA")) %|%
      p(paste0("groupOA:visitPost:", focal_var)) %|%
      p(paste0("visitPost:groupOA:", focal_var))
    if (!is.na(three_way)) return(three_way)
    
    # Fallback: two-way focal × group
    p(paste0(focal_var, ":groupOA")) %|% p(paste0("groupOA:", focal_var))
  }
  
  # ──────────────────────────────────────────────────────────────────────────────
  # Helper 3: per-subject slopes + group mean ± SE for col-5 spaghetti
  # ──────────────────────────────────────────────────────────────────────────────
  get_subject_slopes <- function(focal_var) {
    subj_slopes <- tryCatch({
      dat |>
        dplyr::group_by(subject, group, visit) |>
        dplyr::summarise(
          slope = tryCatch(
            coef(lm(reformulate(focal_var, "EarlyAda"), data = dplyr::cur_data()))[[focal_var]],
            error = function(e) NA_real_
          ),
          .groups = "drop"
        ) |>
        dplyr::filter(!is.na(slope)) |>
        dplyr::mutate(
          group = factor(group, levels = c("OA", "YA")),
          visit = factor(visit, levels = c("Pre", "Post"))
        )
    }, error = function(e) NULL)
    
    if (is.null(subj_slopes)) return(NULL)
    
    group_mean <- subj_slopes |>
      dplyr::group_by(group, visit) |>
      dplyr::summarise(
        SE    = sd(slope, na.rm = TRUE) / sqrt(sum(!is.na(slope))),
        slope = mean(slope, na.rm = TRUE),
        .groups = "drop"
      )
    
    list(group_mean = group_mean, subject = subj_slopes)
  }
  
  # ──────────────────────────────────────────────────────────────────────────────
  # Helper 4: build one five-panel row
  # ──────────────────────────────────────────────────────────────────────────────
  make_row_pdf <- function(fe, focal_var, row_label, y_range, interaction_p = NA) {
    
    pdp_line   <- make_grid(fe, focal_var)
    slopes_obj <- get_subject_slopes(focal_var)
    
    # ---- Cols 1–4: OA Pre | OA Post | YA Pre | YA Post ----
    panels <- list()
    for (grp in c("OA", "YA")) {
      for (vis in c("Pre", "Post")) {
        dat_sub  <- dat      |> dplyr::filter(group == grp, visit == vis)
        line_sub <- pdp_line |> dplyr::filter(group == grp, visit == vis)
        is_first <- (grp == "OA" && vis == "Pre")
        
        p <- ggplot() +
          geom_point(
            data   = dat_sub,
            aes(x = .data[[focal_var]], y = EarlyAda),
            colour = group_colours[[grp]], alpha = 0.25, size = 0.9
          ) +
          geom_line(
            data = line_sub,
            aes(x = .data[[focal_var]], y = EarlyAda_hat),
            colour    = group_colours[[grp]],
            linetype  = visit_ltypes[[vis]],
            linewidth = 1
          ) +
          coord_cartesian(ylim = y_range) +
          labs(
            title = paste(grp, vis),
            x     = focal_var,
            y     = if (is_first) paste0(row_label, "\nEarlyAda") else NULL
          ) +
          theme_bw() +
          theme(
            plot.title      = element_text(size = 8, face = "bold", hjust = 0.5),
            axis.title.y    = element_text(size = 7),
            axis.title.x    = element_text(size = 7),
            legend.position = "none"
          )
        panels <- c(panels, list(p))
      }
    }
    
    # ---- Col 5: spaghetti + group mean ± SE + significance bracket ----
    if (!is.null(slopes_obj)) {
      x_levels <- c("OA Pre", "OA Post", "YA Pre", "YA Post")
      
      subj_df  <- slopes_obj$subject    |> dplyr::mutate(x_pos = factor(paste(group, visit), levels = x_levels))
      group_df <- slopes_obj$group_mean |> dplyr::mutate(x_pos = factor(paste(group, visit), levels = x_levels))
      
      p_slope <- ggplot() +
        geom_line(
          data = subj_df,
          aes(x = x_pos, y = slope, group = interaction(subject, group), colour = group),
          alpha = 0.35, linewidth = 0.5
        ) +
        geom_point(
          data = subj_df,
          aes(x = x_pos, y = slope, colour = group, shape = visit),
          alpha = 0.45, size = 1.8
        ) +
        geom_line(
          data = group_df,
          aes(x = x_pos, y = slope, group = group, colour = group),
          linewidth = 1.4
        ) +
        geom_errorbar(
          data = group_df,
          aes(x = x_pos, ymin = slope - SE, ymax = slope + SE, colour = group),
          width = 0.12, linewidth = 1
        ) +
        geom_point(
          data = group_df,
          aes(x = x_pos, y = slope, colour = group, shape = visit),
          size = 3.5, stroke = 1.2, fill = "white"
        ) +
        geom_hline(yintercept = 0, linetype = "dotted", colour = "grey50") +
        scale_colour_manual(values = group_colours, name = "Group") +
        scale_shape_manual(values = visit_shapes,   name = "Visit") +
        scale_x_discrete(limits = x_levels)
      
      if (!is.na(interaction_p) && is.finite(interaction_p)) {
        sig_label <- dplyr::case_when(
          interaction_p < 0.001 ~ "p < 0.001 ***",
          interaction_p < 0.01  ~ sprintf("p = %.3f **",  interaction_p),
          interaction_p < 0.05  ~ sprintf("p = %.3f *",   interaction_p),
          TRUE                  ~ sprintf("p = %.3f (ns)", interaction_p)
        )
        title_str <- paste0("Slopes ± SE\n", sig_label)
      } else {
        title_str <- "Slopes ± SE"
      }
      
      p_slope <- p_slope +
        labs(title = title_str, x = NULL, y = "Slope") +
        theme_bw() +
        theme(
          plot.title   = element_text(size = 8, face = "bold", hjust = 0.5),
          axis.title   = element_text(size = 7),
          axis.text.x  = element_text(size = 6, angle = 30, hjust = 1),
          legend.title = element_text(size = 7),
          legend.text  = element_text(size = 6)
        )
      
      if (!is.na(interaction_p) && is.finite(interaction_p) && interaction_p < 0.05) {
        sig_star <- dplyr::case_when(
          interaction_p < 0.001 ~ "***",
          interaction_p < 0.01  ~ "**",
          TRUE                  ~ "*"
        )
        bar_y_base <- max(c(subj_df$slope,
                            group_df$slope + group_df$SE), na.rm = TRUE)
        bar_y_top  <- bar_y_base * 1.08
        bar_y_text <- bar_y_base * 1.14
        
        p_slope <- p_slope +
          annotate("segment",
                   x = "OA Pre", xend = "YA Post",
                   y = bar_y_top, yend = bar_y_top,
                   colour = "black", linewidth = 0.7) +
          annotate("segment", x = "OA Pre",  xend = "OA Pre",
                   y = bar_y_base, yend = bar_y_top,
                   colour = "black", linewidth = 0.7) +
          annotate("segment", x = "YA Post", xend = "YA Post",
                   y = bar_y_base, yend = bar_y_top,
                   colour = "black", linewidth = 0.7) +
          annotate("text",
                   x = 2.5, y = bar_y_text,
                   label = sig_star, size = 4, fontface = "bold")
      }
      
    } else {
      p_slope <- ggplot() +
        annotate("text", x = 0.5, y = 0.5, label = "Slopes\nunavailable") +
        theme_void()
    }
    
    (panels[[1]] + panels[[2]] + panels[[3]] + panels[[4]] + p_slope) +
      patchwork::plot_layout(ncol = 5, widths = c(1, 1, 1, 1, 1.3))
  }
  
  # ── R² annotation helpers ─────────────────────────────────────────────────────
  colour_r2 <- function(x, r2thre) {
    if (is.na(x) || !is.finite(x)) return("<span style='color:grey50'>NA</span>")
    col <- if (x > r2thre) "red" else "grey50"
    sprintf("<span style='color:%s'>%.3f</span>", col, x)
  }
  
  r2_best_m <- tbl_summary[tbl_summary$Model == bestMdlName, "R2_marginal"]
  r2_best_c <- tbl_summary[tbl_summary$Model == bestMdlName, "R2_conditional"]
  r2_base_m <- tbl_summary[tbl_summary$Model == baseMdlName, "R2_marginal"]
  r2_base_c <- tbl_summary[tbl_summary$Model == baseMdlName, "R2_conditional"]
  
  r2_line <- sprintf(
    "Best \u2014 R\u00b2m = %s, R\u00b2c = %s  |  Base \u2014 R\u00b2m = %s, R\u00b2c = %s",
    colour_r2(r2_best_m, r2thre), colour_r2(r2_best_c, r2thre),
    colour_r2(r2_base_m, r2thre), colour_r2(r2_base_c, r2thre)
  )
  
  # ── F-test annotation ─────────────────────────────────────────────────────────
  cat("\nModel comparison results\n")
  print(av)
  
  p_val      <- av$`p-value`[2]
  ftest_col  <- if (!is.na(p_val) && is.finite(p_val) && p_val < anova_p_thre) "red" else "grey50"
  ftest_line <- sprintf(
    "Anova Best vs Base: <span style='color:%s'>p=%f</span>",
    ftest_col, p_val
  )
  
  # ── Build all four rows ───────────────────────────────────────────────────────
  grid_best_re <- make_grid(fe_best, "Reactive")
  grid_base_re <- make_grid(fe_base, "Reactive")
  grid_best_co <- make_grid(fe_best, "Contextual")
  grid_base_co <- make_grid(fe_base, "Contextual")
  
  y_range_reactive   <- range(c(dat$EarlyAda,
                                grid_best_re$EarlyAda_hat,
                                grid_base_re$EarlyAda_hat), na.rm = TRUE)
  y_range_contextual <- range(c(dat$EarlyAda,
                                grid_best_co$EarlyAda_hat,
                                grid_base_co$EarlyAda_hat), na.rm = TRUE)
  
  p_best_re <- get_interaction_p(fe_best, "Reactive")
  p_base_re <- get_interaction_p(fe_base, "Reactive")
  p_best_co <- get_interaction_p(fe_best, "Contextual")
  p_base_co <- get_interaction_p(fe_base, "Contextual")
  
  row1 <- make_row_pdf(fe_best, "Reactive",   "Best (t+AR1)\nReactive",   y_range_reactive,   p_best_re)
  row2 <- make_row_pdf(fe_base, "Reactive",   "Base (Gauss)\nReactive",   y_range_reactive,   p_base_re)
  row3 <- make_row_pdf(fe_best, "Contextual", "Best (t+AR1)\nContextual", y_range_contextual, p_best_co)
  row4 <- make_row_pdf(fe_base, "Contextual", "Base (Gauss)\nContextual", y_range_contextual, p_base_co)
  
  (row1 / row2 / row3 / row4) +
    patchwork::plot_annotation(
      title    = paste("Partial Dependence Plots  Best:", bestMdlName,
                       " vs Base:", baseMdlName, " \u2014", muscle_name),
      subtitle = paste0(
        "Col 5: per-subject spaghetti (thin) + group mean \u00b1 SE (thick), Pre \u2192 Post<br>",
        r2_line, "<br>", ftest_line, "<br>"
      ),
      theme = theme(
        plot.title    = element_text(face = "bold", size = 12),
        plot.subtitle = ggtext::element_markdown(size = 8)
      )
    )
}