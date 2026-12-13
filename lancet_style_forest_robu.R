## Forest plot for the results of all outcomes - Lancet style

# ---- 1. Pooled estimate, tau^2 and I^2 from the RVE model --------------------
pooled_est   <- res_robust_all_clean$reg_table$b.r[1]
pooled_ci_lb <- res_robust_all_clean$reg_table$CI.L[1]
pooled_ci_ub <- res_robust_all_clean$reg_table$CI.U[1]
tau2_rve     <- res_robust_all_clean$mod_info$tau.sq[1]
I2_rve       <- res_robust_all_clean$mod_info$I.2[1]

# ---- 2. Lancet number formatting --------------------------------------------
fmt_num <- function(x, d = 2) {
  s <- gsub(".", "·", formatC(abs(x), format = "f", digits = d), fixed = TRUE)
  ifelse(round(x, d) < 0, paste0("–", s), s)
}
fmt_ci <- function(est, lo, hi, d = 2) {
  sep <- ifelse(lo < 0 | hi < 0, " to ", "–")
  sprintf("%s (%s%s%s)", fmt_num(est, d), fmt_num(lo, d), sep, fmt_num(hi, d))
}
fmt_pct <- function(x) paste0(gsub(".", "·", sprintf("%.1f", x), fixed = TRUE), "%")
fmt_n   <- function(x) ifelse(is.na(x), "NR", format(round(x), big.mark = " ", trim = TRUE))

# ---- 3. Study-level estimates and RVE weights --------------------------------
to_num   <- function(x) suppressWarnings(as.numeric(as.character(x)))
safe_max <- function(x) { x <- x[is.finite(x)]; if (length(x)) max(x) else NA_real_ }

study_summaries <- df_cleanv2 %>%
  mutate(
    n_int_row  = coalesce(to_num(Meta_Res_IntFUN),  to_num(Meta_Res_IntBaseN)),
    n_ctrl_row = coalesce(to_num(Meta_Res_CompFUN), to_num(Meta_Res_CompBaseN))
  ) %>%
  group_by(Meta_Paper_ID) %>%
  summarise(
    k_j    = n(),
    yi     = mean(yi),                 # study average implied by CORR weights
    vbar   = mean(vi),                 # CORR working variance of the study average
    n_int  = safe_max(n_int_row),      # largest arm N, not summed (avoids double counting)
    n_ctrl = safe_max(n_ctrl_row),
    .groups = "drop"
  ) %>%
  mutate(
    w_study  = 1 / (vbar + tau2_rve),  # total RVE weight of study j
    weight   = 100 * w_study / sum(w_study),
    ci_lower = yi - qnorm(0.975) * sqrt(vbar),
    ci_upper = yi + qnorm(0.975) * sqrt(vbar)
  )

# Check: weights must match robumeta's internal random-effects weights
stopifnot(isTRUE(all.equal(sum(study_summaries$w_study),
                           sum(res_robust_all_clean$data.full$r.weights))))
# Check: every study average lies within the range of its own effect sizes
range_check <- df_cleanv2 %>%
  group_by(Meta_Paper_ID) %>%
  summarise(lo = min(yi), hi = max(yi), .groups = "drop") %>%
  left_join(select(study_summaries, Meta_Paper_ID, est = yi), by = "Meta_Paper_ID")
stopifnot(all(range_check$est >= range_check$lo - 1e-12 &
                range_check$est <= range_check$hi + 1e-12))

study_summaries <- study_summaries %>%
  mutate(
    study_label = as.character(Meta_Paper_ID),
    es_text     = fmt_ci(yi, ci_lower, ci_upper),
    w_text      = fmt_pct(weight),
    nint_text   = fmt_n(n_int),
    nctrl_text  = fmt_n(n_ctrl)
  ) %>%
  arrange(yi) %>%
  mutate(y = rev(seq_len(n())),
         sq_size = 1.2 + 3 * sqrt(weight / max(weight)))   # square area ∝ weight

k <- nrow(study_summaries)
tot_int  <- sum(study_summaries$n_int,  na.rm = TRUE)
tot_ctrl <- sum(study_summaries$n_ctrl, na.rm = TRUE)

# ---- 4. Layout (positions in x-data units) ----------------------------------
# Axis spans every study point estimate (rounded out to 0.5) plus the pooled CI and
# at least -1.5 to 1.0. CIs running past the axis are clipped and drawn with an arrow.
x_lim  <- c(min(floor(min(study_summaries$yi, pooled_ci_lb) * 2) / 2, -1.5),
            max(ceiling(max(study_summaries$yi, pooled_ci_ub) * 2) / 2,  1.0))
breaks <- seq(x_lim[1], x_lim[2], by = if (diff(x_lim) > 3) 1 else 0.5)
x_lo <- min(breaks); x_hi <- max(breaks); Wd <- x_hi - x_lo

study_summaries <- study_summaries %>%
  mutate(seg_lo = pmax(ci_lower, x_lo), seg_hi = pmin(ci_upper, x_hi),
         clip_lo = ci_lower < x_lo, clip_hi = ci_upper > x_hi)

label_w  <- 0.9
lab_x    <- x_lo - (label_w + 0.75) * Wd
nint_x   <- x_lo - 0.75 * Wd
nctrl_x  <- x_lo - 0.38 * Wd
weight_x <- x_hi + 0.32 * Wd
est_x    <- x_hi + 0.40 * Wd
right_x  <- est_x + 0.85 * Wd

y_head    <- k + 1.0
y_rule    <- k + 0.6
y_overall <- -0.6
y_i2      <- -1.5
y_axis    <- -2.3
y_ticklab <- y_axis - 0.7
y_favours <- y_axis - 1.6

diamond <- tibble(
  x = c(pooled_ci_lb, pooled_est, pooled_ci_ub, pooled_est),
  y = c(y_overall, y_overall + 0.4, y_overall, y_overall - 0.4)
)

txt <- 7 / .pt   # 7 pt text

# ---- 5. Plot -----------------------------------------------------------------
p_forest <- ggplot() +
  annotate("segment", x = 0, xend = 0, y = y_axis, yend = y_rule,
           linewidth = 0.3, colour = "black") +
  annotate("segment", x = pooled_est, xend = pooled_est, y = y_axis, yend = y_rule,
           linewidth = 0.3, linetype = "dotted", colour = "grey40") +
  
  geom_segment(data = study_summaries,
               aes(x = seg_lo, xend = seg_hi, y = y, yend = y),
               linewidth = 0.3, colour = "black") +
  geom_segment(data = filter(study_summaries, clip_lo),
               aes(x = seg_lo + 0.05, xend = seg_lo, y = y, yend = y),
               arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.3) +
  geom_segment(data = filter(study_summaries, clip_hi),
               aes(x = seg_hi - 0.05, xend = seg_hi, y = y, yend = y),
               arrow = arrow(length = unit(1.2, "mm")), linewidth = 0.3) +
  geom_point(data = study_summaries, aes(x = yi, y = y, size = sq_size),
             shape = 22, fill = "grey60", colour = "grey30", stroke = 0.2) +
  scale_size_identity() +
  
  geom_polygon(data = diamond, aes(x = x, y = y),
               fill = "white", colour = "black", linewidth = 0.35) +
  
  annotate("text", x = lab_x,    y = y_head, label = "Study",
           hjust = 0, vjust = 0, size = txt, fontface = "bold") +
  annotate("text", x = nint_x,   y = y_head, label = "Intervention\n(N)",
           hjust = 0, vjust = 0, size = txt, fontface = "bold", lineheight = 0.9) +
  annotate("text", x = nctrl_x,  y = y_head, label = "Comparison\n(N)",
           hjust = 0, vjust = 0, size = txt, fontface = "bold", lineheight = 0.9) +
  annotate("text", x = weight_x, y = y_head, label = "Weight",
           hjust = 1, vjust = 0, size = txt, fontface = "bold") +
  annotate("text", x = est_x,    y = y_head, label = "Hedges' g\n(95% CI)",
           hjust = 0, vjust = 0, size = txt, fontface = "bold", lineheight = 0.9) +
  annotate("segment", x = lab_x, xend = right_x, y = y_rule, yend = y_rule,
           linewidth = 0.25, colour = "grey50") +
  
  geom_text(data = study_summaries, aes(x = lab_x,    y = y, label = study_label), hjust = 0, size = txt) +
  geom_text(data = study_summaries, aes(x = nint_x,   y = y, label = nint_text),   hjust = 0, size = txt) +
  geom_text(data = study_summaries, aes(x = nctrl_x,  y = y, label = nctrl_text),  hjust = 0, size = txt) +
  geom_text(data = study_summaries, aes(x = weight_x, y = y, label = w_text),      hjust = 1, size = txt) +
  geom_text(data = study_summaries, aes(x = est_x,    y = y, label = es_text),     hjust = 0, size = txt) +
  
  annotate("text", x = lab_x,    y = y_overall, label = "Overall (RVE)",
           hjust = 0, size = txt, fontface = "bold") +
  annotate("text", x = nint_x,   y = y_overall, label = fmt_n(tot_int),
           hjust = 0, size = txt, fontface = "bold") +
  annotate("text", x = nctrl_x,  y = y_overall, label = fmt_n(tot_ctrl),
           hjust = 0, size = txt, fontface = "bold") +
  annotate("text", x = weight_x, y = y_overall, label = "100%",
           hjust = 1, size = txt, fontface = "bold") +
  annotate("text", x = est_x,    y = y_overall,
           label = fmt_ci(pooled_est, pooled_ci_lb, pooled_ci_ub),
           hjust = 0, size = txt, fontface = "bold") +
  annotate("text", x = lab_x, y = y_i2, parse = TRUE, hjust = 0, size = txt,
           label = sprintf("italic(I)^2=='%s'", fmt_pct(I2_rve))) +
  
  annotate("segment", x = x_lo, xend = x_hi, y = y_axis, yend = y_axis, linewidth = 0.3) +
  annotate("segment", x = breaks, xend = breaks, y = y_axis, yend = y_axis - 0.25,
           linewidth = 0.3) +
  annotate("text", x = breaks, y = y_ticklab, label = fmt_num(breaks, 1), size = txt) +
  
  annotate("text", x = -0.02 * Wd, y = y_favours, label = "Favours intervention",
           hjust = 1, size = txt) +
  annotate("text", x =  0.02 * Wd, y = y_favours, label = "Favours comparison group",
           hjust = 0, size = txt) +
  
  coord_cartesian(xlim = c(lab_x, right_x),
                  ylim = c(y_favours - 0.6, y_head + 1.6),
                  expand = FALSE, clip = "off") +
  theme_void(base_family = "sans") +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        plot.margin = margin(4, 4, 4, 4, unit = "mm"))

print(p_forest)

# ---- 6. Export (Lancet double-column width = 180 mm) ------------------------
fig_h <- (k + 9) * 4.5   # mm; ~4.5 mm per row

ggsave("forest_plot_study_averages_lancet.tiff", p_forest,
       width = 180, height = fig_h, units = "mm", dpi = 600,
       bg = "white", device = "tiff", compression = "lzw")
