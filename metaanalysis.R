require(readr)
require(metafor)
require(meta)

anxiety = read.csv(file.path(here::here(), "anxiety.csv"))
depression = read.csv(file.path(here::here(), "depression.csv"))

perform_meta_analysis <- function(data, outcome_name) {
  
  # Calculate proportions
  data$proportion <- data$event / data$n
  
  meta_result <- metaprop(
    event = event,
    n = n,
    studlab = Study,
    data = data,
    method = "Inverse",            # Inverse variance method
    sm = "PFT",                    # Freeman-Tukey double arcsine transformation
    method.tau = "DL",             # DerSimonian-Laird estimator for tau²
    method.ci = "NAsm",            # Normal approximation for CI
    random = TRUE,
    fixed = FALSE,
    title = paste("Prevalence of", outcome_name)
  )
  
  cat("\n--- SUMMARY STATISTICS ---\n")
  cat("Number of studies (k):", meta_result$k, "\n")
  cat("Pooled prevalence:", round(meta_result$TE.random, 4), "\n")
  cat("95% CI:", round(meta_result$lower.random, 4), "-", 
      round(meta_result$upper.random, 4), "\n")
  cat("Standard error (SE):", round(meta_result$seTE.random, 4), "\n\n")
  
  cat("--- HETEROGENEITY INDICES ---\n")
  cat("I² (%):", round(meta_result$I2 * 100, 2), "%\n")
  cat("τ² (tau-squared):", round(meta_result$tau^2, 4), "\n")
  cat("Q:", round(meta_result$Q, 2), "\n")
  cat("H:", round(sqrt(meta_result$Q / (meta_result$k - 1)), 2), "\n")
  cat("p-value for Q:", format.pval(meta_result$pval.Q, eps = 0.001), "\n\n")
  
  if (meta_result$I2 < 0.25) {
    heterogeneity <- "low"
  } else if (meta_result$I2 < 0.50) {
    heterogeneity <- "moderate"
  } else if (meta_result$I2 < 0.75) {
    heterogeneity <- "substantial"
  } else {
    heterogeneity <- "considerable"
  }
  
  cat("Heterogeneity interpretation:", heterogeneity, "\n")
  
  return(meta_result)
}

anxiety_meta <- perform_meta_analysis(anxiety, "Anxiety Symptoms")
depression_meta <- perform_meta_analysis(depression, "Depression Symptoms")


create_forest_plot <- function(meta_result, outcome_name, filename = NULL) {
  
  if (!is.null(filename)) {
    png(filename, width = 12, height = max(8, meta_result$k * 0.4), 
        units = "in", res = 300)
  }
  
  # Create forest plot
  forest(meta_result,
         xlim = c(0, 1),
         xlab = "Prevalence",
         rightcols = c("effect", "ci"),
         rightlabs = c("Proportion", "95% CI"),
         leftcols = c("studlab", "event", "n"),
         leftlabs = c("Study", "Events", "Total"),
         smlab = paste("Pooled Prevalence of", outcome_name),
         weight.study = "random",
         squaresize = 0.5,
         col.square = "navy",
         col.square.lines = "navy",
         col.diamond = "maroon",
         col.diamond.lines = "maroon",
         pooled.totals = TRUE,
         comb.fixed = FALSE,
         comb.random = TRUE,
         print.tau2 = TRUE,
         print.Q = TRUE,
         print.pval.Q = TRUE,
         print.I2 = TRUE,
         digits = 2,
         fontsize = 10,
         spacing = 1.2
  )
  
  if (!is.null(filename)) {
    dev.off()
    cat("Forest plot saved to:", filename, "\n")
  }
}


# Create forest plots
create_forest_plot(anxiety_meta, "Anxiety Symptoms", "anxiety_forest_plot.png")
create_forest_plot(depression_meta, "Depression Symptoms", "depression_forest_plot.png")

par(mfrow = c(1, 1))
create_forest_plot(anxiety_meta, "Anxiety Symptoms")
create_forest_plot(depression_meta, "Depression Symptoms")

# Funnel plots 

# Anxiety funnel plot
png("anxiety_funnel_plot.png", width = 8, height = 8, units = "in", res = 300)
funnel(anxiety_meta,
       xlab = "Prevalence",
       studlab = TRUE,
       cex.studlab = 0.6)
title("Funnel Plot - Anxiety Symptoms")
dev.off()

# Depression funnel plot
png("depression_funnel_plot.png", width = 8, height = 8, units = "in", res = 300)
funnel(depression_meta,
       xlab = "Prevalence",
       studlab = TRUE,
       cex.studlab = 0.6)
title("Funnel Plot - Depression Symptoms")
dev.off()

# Egger's test for funnel plot asymmetry
cat("\n--- EGGER'S TEST FOR PUBLICATION BIAS ---\n")

# anxiety
anxiety_egger <- metabias(anxiety_meta, method.bias = "Egger")
cat("\nAnxiety:\n")
cat("t =", round(anxiety_egger$statistic, 3), "\n")
cat("p-value =", format.pval(anxiety_egger$p.value, eps = 0.001), "\n")

# depression
depression_egger <- metabias(depression_meta, method.bias = "Egger")
cat("\nDepression:\n")
cat("t =", round(depression_egger$statistic, 3), "\n")
cat("p-value =", format.pval(depression_egger$p.value, eps = 0.001), "\n")

summary_table <- data.frame(
  Outcome = c("Anxiety Symptoms", "Depression Symptoms"),
  k = c(anxiety_meta$k, depression_meta$k),
  Pooled_Prevalence = c(anxiety_meta$TE.random, depression_meta$TE.random),
  SE = c(anxiety_meta$seTE.random, depression_meta$seTE.random),
  Lower_CI = c(anxiety_meta$lower.random, depression_meta$lower.random),
  Upper_CI = c(anxiety_meta$upper.random, depression_meta$upper.random),
  I2_percent = c(anxiety_meta$I2 * 100, depression_meta$I2 * 100),
  tau2 = c(anxiety_meta$tau^2, depression_meta$tau^2),
  Q = c(anxiety_meta$Q, depression_meta$Q),
  p_Q = c(anxiety_meta$pval.Q, depression_meta$pval.Q)
)

summary_table$Pooled_Prevalence <- round(summary_table$Pooled_Prevalence, 3)
summary_table$SE <- round(summary_table$SE, 4)
summary_table$Lower_CI <- round(summary_table$Lower_CI, 3)
summary_table$Upper_CI <- round(summary_table$Upper_CI, 3)
summary_table$I2_percent <- round(summary_table$I2_percent, 1)
summary_table$tau2 <- round(summary_table$tau2, 4)
summary_table$Q <- round(summary_table$Q, 2)
summary_table$p_Q <- format.pval(summary_table$p_Q, eps = 0.001)

print(summary_table)

# Save 
write.csv(summary_table, "meta_analysis_summary.csv", row.names = FALSE)

cat("Files generated:\n")
cat("  - anxiety_forest_plot.png\n")
cat("  - depression_forest_plot.png\n")
cat("  - anxiety_funnel_plot.png\n")
cat("  - depression_funnel_plot.png\n")
cat("  - meta_analysis_summary.csv\n\n")

cat("Key Findings:\n")
cat("  Anxiety prevalence:", round(anxiety_meta$TE.random * 100, 1), "% (95% CI:",
    round(anxiety_meta$lower.random * 100, 1), "-",
    round(anxiety_meta$upper.random * 100, 1), "%)\n")
cat("  Depression prevalence:", round(depression_meta$TE.random * 100, 1), "% (95% CI:",
    round(depression_meta$lower.random * 100, 1), "-",
    round(depression_meta$upper.random * 100, 1), "%)\n\n")
