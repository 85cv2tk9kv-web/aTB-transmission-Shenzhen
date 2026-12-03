## Stacked bar chart (deduplicated outcome, 2026-11-15)
# 1. Packages
library(ggplot2)
library(dplyr)
library(ggsci)
library(scales)
library(patchwork)

# 2. Read data (deduplicated outcome + symptom status)
#    attrib_out/attrib_by_case.csv is written by second_attrib.py; run that first.
at <- read.csv(file.path("attrib_out", "attrib_by_case.csv"),
               check.names = FALSE, stringsAsFactors = FALSE)
md <- read.csv(file.path("..", "metadata_example", "positive_patients.csv"),
               check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
sym <- setNames(as.integer(md[["sym"]]), md[["strain_id"]])

df <- data.frame(
  ID           = at$StrainID,
  sym          = sym[at$StrainID],
  SC_dedup_pp5 = at[["sec_PP>0.5"]],   # secondary cases attributed at PP > 0.5
  SC_dedup_pp3 = at[["sec_PP>0.3"]],
  SC_dedup_pp0 = at[["sec_PP>0"]],
  stringsAsFactors = FALSE
)
stopifnot(nrow(df) == 175, sum(df$sym == 0) == 57, sum(df$sym == 1) == 118)

# Group labels (sym: 0 = asymptomatic aTB, 1 = symptomatic sTB)
df$types <- factor(df$sym,
                   levels = c(0, 1),
                   labels = c("Asymptomatic\n(n = 57)", "Symptomatic\n(n = 118)"))

# 3. Helper function (draws one panel)
plot_panel <- function(data, outcome_var, title_label) {

  # Categorise secondary cases
  data$SC_cat <- cut(data[[outcome_var]],
                     breaks = c(-1, 0, 1, 2, Inf),
                     labels = c("0", "1", "2", "\u22653"))
  data$SC_cat <- factor(data$SC_cat, levels = c("0", "1", "2", "\u22653"))

  # Compute proportions
  df_plot <- data %>%
    group_by(types, SC_cat) %>%
    summarise(n = n(), .groups = "drop") %>%
    group_by(types) %>%
    mutate(prop = n / sum(n),
           label = ifelse(prop > 0.03, percent(prop, accuracy = 1), ""))

  # p value: Wilcoxon rank-sum test on the raw counts (not categorised)
  p_val  <- wilcox.test(data[[outcome_var]] ~ data$types, exact = FALSE)$p.value
  p_text <- sprintf("p = %.3f", p_val)
  cat(sprintf("%-28s p = %.3f  (W = %.1f)\n", title_label, p_val,
              wilcox.test(data[[outcome_var]] ~ data$types, exact = FALSE)$statistic))

  # Plot
  p <- ggplot(df_plot, aes(x = types, y = prop, fill = SC_cat)) +

    geom_bar(stat = "identity",
             width = 0.6,
             color = "black",
             linewidth = 0.2,
             alpha = 0.8) +

    geom_text(aes(label = label),
              position = position_stack(vjust = 0.5),
              size = 3.5) +

    scale_fill_manual(values = pal_npg("nrc")(9)[1:4]) +

    scale_y_continuous(labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.08))) +

    labs(title = title_label,
         x = NULL,
         y = "Proportion",
         fill = "Secondary cases") +

    theme_bw() +
    theme(
      plot.title   = element_text(hjust = 0.5, size = 13, face = "bold"),
      axis.text    = element_text(size = 11),
      axis.title   = element_text(size = 11),
      legend.position = "none",   # legend collected after combining panels
      panel.grid   = element_blank()
    ) +

    annotate("text",
             x = 1.5,
             y = 1.05,
             label = p_text,
             size = 4)

  return(p)
}

# 4. Draw the three panels (three deduplicated outcome columns)
p1 <- plot_panel(df, "SC_dedup_pp5", "Secondary Cases (PP > 0.5)")
p2 <- plot_panel(df, "SC_dedup_pp3", "Secondary Cases (PP > 0.3)")
p3 <- plot_panel(df, "SC_dedup_pp0", "Secondary Cases (PP > 0)")

# 5. Combine panels (shared legend)
combined_plot <- (p1 | p2 | p3) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right",
        plot.caption = element_text(hjust = 0, size = 9))

# Display
print(combined_plot)

# 6. Save
ggsave("secondary_cases_3panel_dedup.pdf",
       plot = combined_plot, width = 14, height = 5, device = cairo_pdf)

