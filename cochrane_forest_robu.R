## Forest plot for the results of all outcomes - Following Cochrane Guidelines 

install.packages("patchwork")
library(patchwork)

cochrane_forest_robu <- function(
    res,                                   # fitted robu() object (intercept-only)
    data,                                  # the data frame passed to robu()
    yi_col      = "yi",
    vi_col      = "vi",
    study_col   = "Meta_Paper_ID",
    outcome_col = "Meta_MH_Outcome_FINAL_short",
    int_post_n  = "Meta_Res_IntFUN",       # intervention n at post
    comp_post_n = "Meta_Res_CompFUN",      # comparison n at post
    es_label    = "Standardised mean difference (Hedges' g)",
    favours_left  = "Favours comparison",          # CHECK against your sign convention
    favours_right = "Favours co-designed intervention",
    xlim        = NULL,                    # e.g. c(-2, 3); NULL = fit all CIs
    digits      = 2,
    title       = "Forest plot: effects of co-designed interventions on mental health outcomes"
) {
  if (paste(res$ml[3]) != "1") stop("Requires an intercept-only robu model.")

  # ---- 1. Reproduce robu's row handling and align with res$data.full -------
  d <- as.data.frame(data)
  d <- d[stats::complete.cases(d[, c(yi_col, vi_col, study_col)]), ]   # robu drops NA rows
  d <- d[order(as.numeric(as.factor(d[[study_col]]))), ]                # robu's (stable) ordering
  df_full <- as.data.frame(res$data.full)

  if (nrow(d) != nrow(df_full) ||
      !isTRUE(all.equal(as.numeric(d[[yi_col]]), as.numeric(df_full$effect.size))) ||
      !isTRUE(all.equal(as.numeric(d[[vi_col]]), as.numeric(df_full$var.eff.size)))) {
    stop("Rows of `data` do not match the rows used by robu(). ",
         "Pass the same data frame (and same yi/vi/study columns) used to fit `res`.")
  }

  d$es      <- df_full$effect.size
  d$se      <- sqrt(df_full$var.eff.size)
  d$ci_l    <- d$es - qnorm(0.975) * d$se          # per-effect Wald 95% CI
  d$ci_u    <- d$es + qnorm(0.975) * d$se
  d$w_pct   <- 100 * df_full$r.weights / sum(df_full$r.weights)   # RVE weights
  d$study   <- as.character(d[[study_col]])
  d$outcome <- as.character(d[[outcome_col]])

  # ---- 2. Pooled estimate and heterogeneity straight from the model --------
  rt      <- res$reg_table
  pooled  <- c(est = rt$b.r[1], l = rt$CI.L[1], u = rt$CI.U[1])
  I2      <- as.numeric(res$mod_info$I.2)     # robumeta reports I^2 as a percentage
  n_stud  <- res$N; n_es <- res$M

  # ---- 3. Build row layout: study header row, then its effect rows ---------
  f  <- function(x) formatC(x, format = "f", digits = digits)   # keeps leading "0."
  fn <- function(n) ifelse(is.na(n), "NR", as.character(n))

  studies <- unique(d$study)
  rows <- list(); y <- 0
  for (s in rev(studies)) {                 # build bottom-up so first study is on top
    ds <- d[d$study == s, ]
    for (i in rev(seq_len(nrow(ds)))) {
      y <- y + 1
      rows[[length(rows) + 1]] <- data.frame(
        y = y, type = "effect", label = paste0("   ", ds$outcome[i]),
        int_n  = fn(ds[[int_post_n]][i]),
        comp_n = fn(ds[[comp_post_n]][i]),
        es = ds$es[i], l = ds$ci_l[i], u = ds$ci_u[i], w = ds$w_pct[i],
        es_txt = paste0(f(ds$es[i]), " [", f(ds$ci_l[i]), ", ", f(ds$ci_u[i]), "]"),
        w_txt  = paste0(formatC(ds$w_pct[i], format = "f", digits = 1), "%"))
    }
    y <- y + 1
    rows[[length(rows) + 1]] <- data.frame(
      y = y, type = "study", label = s, int_n = "", comp_n = "",
      es = NA, l = NA, u = NA, w = sum(ds$w_pct), es_txt = "",
      w_txt = paste0(formatC(sum(ds$w_pct), format = "f", digits = 1), "%"))
    y <- y + 0.5                            # small gap between studies
  }
  rows   <- do.call(rbind, rows)
  y_pool <- -1
  y_head <- max(rows$y) + 1.5
  ylims  <- c(y_pool - 1, y_head + 1.4)

  # Participant totals: one value per study (largest N reported across that
  # study's effect sizes) so participants are not double counted.
  tot <- function(col) {
    v <- tapply(d[[col]], d$study, function(x) if (all(is.na(x))) NA else max(x, na.rm = TRUE))
    if (all(is.na(v))) "NR" else sum(v, na.rm = TRUE)
  }
  pool_int  <- as.character(tot(int_post_n))
  pool_comp <- as.character(tot(comp_post_n))

  # ---- 4. Axis range; flag CIs that run off the axis (Rec. 2.5) -----------
  if (is.null(xlim)) {
    xlim <- range(c(d$ci_l, d$ci_u, pooled, 0))
    xlim <- xlim + c(-1, 1) * 0.05 * diff(xlim)
  }
  eff <- rows[rows$type == "effect", ]
  eff$l_cl <- pmax(eff$l, xlim[1]); eff$u_cl <- pmin(eff$u, xlim[2])

  # ---- 5. Panels ------------------------------------------------------------
  base_y <- scale_y_continuous(expand = c(0, 0))
  txt_theme <- theme_void() + theme(plot.margin = margin(5, 2, 5, 2))
  hsz <- 3.3; tsz <- 3

  p_left <- ggplot(rows) + base_y + txt_theme +
    geom_text(aes(x = 0, y = y, label = label,
                  fontface = ifelse(type == "study", "bold", "plain")),
              hjust = 0, size = tsz) +
    geom_text(aes(x = 1.55, y = y, label = int_n),  hjust = 0.5, size = tsz) +
    geom_text(aes(x = 2.25, y = y, label = comp_n), hjust = 0.5, size = tsz) +
    annotate("text", x = c(0, 1.55, 2.25), y = y_head,
             label = c("Study / outcome", "Intervention\nn (post)",
                       "Comparison\nn (post)"),
             hjust = c(0, 0.5, 0.5), fontface = "bold", size = hsz, lineheight = 0.9) +
    annotate("text", x = 0, y = y_pool,
             label = paste0("Pooled effect: RVE random-effects\n(", n_stud, " studies, ",
                            n_es, " effect sizes)"),
             hjust = 0, fontface = "bold", size = tsz, lineheight = 0.9) +
    annotate("text", x = c(1.55, 2.25), y = y_pool, label = c(pool_int, pool_comp),
             fontface = "bold", size = tsz) +
    coord_cartesian(xlim = c(0, 2.6), ylim = ylims, expand = FALSE, clip = "off")

  dir_y <- ylims[1] - 0.075 * diff(ylims)   # below the x-axis title
  p_mid <- ggplot() + base_y +
    annotate("segment", x = 0, xend = 0, y = ylims[1], yend = y_head - 0.9,
             linewidth = 0.5) +                                                # Rec 3.5
    annotate("segment", x = pooled["est"], xend = pooled["est"], y = ylims[1],
             yend = y_head - 0.9, linetype = "dashed", linewidth = 0.4,
             colour = "grey30") +                                              # Rec 3.6
    geom_segment(data = eff, aes(x = l_cl, xend = u_cl, y = y, yend = y),
                 linewidth = 0.5) +
    geom_segment(data = eff[eff$u > xlim[2], ],
                 aes(x = u_cl - 1e-6, xend = u_cl, y = y, yend = y),
                 arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.5) +
    geom_segment(data = eff[eff$l < xlim[1], ],
                 aes(x = l_cl + 1e-6, xend = l_cl, y = y, yend = y),
                 arrow = arrow(length = unit(1.5, "mm")), linewidth = 0.5) +
    geom_point(data = eff, aes(x = es, y = y, size = w),
               shape = 15, colour = "black") +                                 # Rec 3.11
    scale_size_area(max_size = 5, guide = "none") +
    geom_polygon(data = data.frame(
      x = c(pooled["l"], pooled["est"], pooled["u"], pooled["est"]),
      y = c(y_pool, y_pool + 0.45, y_pool, y_pool - 0.45)),
      aes(x = x, y = y), fill = "black") +                                     # Rec 3.17
    annotate("text", x = mean(xlim), y = y_head, label = paste0(es_label, "\n(95% CI)"),
             fontface = "bold", size = hsz, lineheight = 0.9) +
    annotate("text", x = 0, y = dir_y,                                         # Rec 3.9
             label = paste0("<-- ", favours_left, "   "), hjust = 1, size = tsz) +
    annotate("text", x = 0, y = dir_y,
             label = paste0("   ", favours_right, " -->"), hjust = 0, size = tsz) +
    coord_cartesian(xlim = xlim, ylim = ylims, expand = FALSE, clip = "off") +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 6),
                       labels = function(x) formatC(x, format = "fg")) +
    labs(x = es_label, y = NULL) +
    theme_classic(base_size = 10) +
    theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.y = element_blank(), axis.title.x = element_text(margin = margin(t = 4)),
          plot.margin = margin(5, 8, 22, 8))

  p_right <- ggplot(rows) + base_y + txt_theme +
    geom_text(aes(x = 0.5, y = y, label = w_txt,
                  fontface = ifelse(type == "study", "bold", "plain")), size = tsz) +
    geom_text(aes(x = 1.0, y = y, label = es_txt), hjust = 0, size = tsz) +
    annotate("text", x = c(0.5, 1.0), y = y_head,
             label = c("Weight\n(RVE)", "Effect size\n[95% CI]"),
             hjust = c(0.5, 0), fontface = "bold", size = hsz, lineheight = 0.9) +
    annotate("text", x = 0.5, y = y_pool, label = "100.0%", fontface = "bold", size = tsz) +
    annotate("text", x = 1.0, y = y_pool, hjust = 0, fontface = "bold", size = tsz,
             label = paste0(f(pooled["est"]), " [", f(pooled["l"]), ", ", f(pooled["u"]), "]")) +
    coord_cartesian(xlim = c(0, 2.2), ylim = ylims, expand = FALSE, clip = "off")

  # ---- 6. Caption: I^2 only --------
  cap <- bquote(I^2 == .(formatC(I2, format = "f", digits = 1)) * "%")

  (p_left | p_mid | p_right) +
    plot_layout(widths = c(2.6, 2.4, 1.6)) +
    plot_annotation(title = title, caption = cap,
                    theme = theme(plot.title = element_text(face = "bold", size = 13),
                                  plot.caption = element_text(hjust = 0, size = 8,
                                                              lineheight = 1.1)))
}
res_robust_all_clean <- robu(formula = yi ~ 1,
                             data = df_cleanv2,
                             studynum = Meta_Paper_ID,
                             var.eff.size = vi,
                             rho = 0.8,
                             small = TRUE,
                             modelweights = "CORR")
print(res_robust_all_clean)
sensitivity(res_robust_all_clean)

p_forest <- cochrane_forest_robu(res_robust_all_clean, data = df_cleanv2)

# Height scales with the number of rows (effects + study headers)
n_rows <- nrow(na.omit(df_cleanv2[, c("yi", "vi", "Meta_Paper_ID")])) +
          length(unique(df_cleanv2$Meta_Paper_ID))
ggsave("forest_robu_all_cochrane.pdf", p_forest, device = cairo_pdf,
       width = 15, height = 2.5 + 0.2 * n_rows, limitsize = FALSE)
