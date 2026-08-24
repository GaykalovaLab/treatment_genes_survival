
# Figure 2: Univariate cox plot for gene variables

#load packages
library("survival")
library("survminer")
library("forcats")
library("dplyr")
library("forestplot")
library("grid")


#cox analysis-----

#Read input table, file.choose function will open the option to select the file from directory. 
#In our case this will read our table "2024_transformed_final_07-14-25.csv" 

survival <- read.csv(file.choose())



#make each column a factor, then set the reference to use for the cox analysis
asfact=c("TMB","MSI_Status","gene_TP53","gene_CDKN2A","gene_TERT","gene_FAT1","gene_KMT2D","gene_PIK3CA","gene_FGF3","gene_NOTCH1","gene_FGF4","gene_ZNF750","gene_ARID1A","gene_CCND1","gene_LRP1B","gene_CDKN2B","gene_EGFR","gene_KMT2C","gene_CASP8","gene_NFE2L2","gene_CYLD","gene_FBXW7","gene_FLCN","gene_MTAP","gene_MYL1","gene_NOTCH3","gene_SMAD4","gene_SOX2", "gene_ARID2","gene_ASXL1","gene_B2M","gene_CIC")
survival[asfact] <- lapply(survival[asfact] , factor)
survival$TMB <- relevel(factor(survival$TMB), ref="Low")
survival$MSI_Status <- relevel(factor(survival$MSI_Status), ref="Stable")
# Vector of gene column names
gene_vars <- c("gene_TP53", "gene_CDKN2A", "gene_TERT", "gene_FAT1", "gene_KMT2D", "gene_PIK3CA",
               "gene_FGF3", "gene_NOTCH1", "gene_FGF4", "gene_ZNF750", "gene_ARID1A", "gene_CCND1",
               "gene_LRP1B", "gene_CDKN2B", "gene_EGFR", "gene_KMT2C", "gene_CASP8", "gene_NFE2L2",
               "gene_CYLD", "gene_FBXW7", "gene_FLCN", "gene_MTAP", "gene_MYL1", "gene_NOTCH3",
               "gene_SMAD4", "gene_SOX2", "gene_ARID2", "gene_ASXL1", "gene_B2M", "gene_CIC")

# Relevel each gene column to have "0" as the reference level
for (gene in gene_vars) {
  survival[[gene]] <- relevel(factor(survival[[gene]]), ref = "Wild Type")
}

  # to remove cells with empty value
  
  survival$MSI_Status[survival$MSI_Status == ""] <- NA

  
  # To drop factor levels with no data 
 
  survival$MSI_Status  <- droplevels(survival$MSI_Status)
  

# Example list of variables
vars <- c("TMB","MSI_Status","gene_TP53","gene_CDKN2A","gene_TERT","gene_FAT1","gene_KMT2D","gene_PIK3CA","gene_FGF3","gene_NOTCH1","gene_FGF4","gene_ZNF750","gene_ARID1A","gene_CCND1","gene_LRP1B","gene_CDKN2B","gene_EGFR","gene_KMT2C","gene_CASP8","gene_NFE2L2","gene_CYLD","gene_FBXW7","gene_FLCN","gene_MTAP","gene_MYL1","gene_NOTCH3","gene_SMAD4","gene_SOX2", "gene_ARID2","gene_ASXL1","gene_B2M","gene_CIC")

results <- data.frame()

for (v in vars) {
  survival[[v]] <- as.factor(survival[[v]])
  
  # Set reference to first level (or customize here)
  survival[[v]] <- relevel(survival[[v]], ref = levels(survival[[v]])[1])
  
  model <- coxph(as.formula(paste("Surv(overall_survival_in_days, true_status) ~", v)), data = survival)
  s <- summary(model)
  
  # Build results: add ref with HR=1
  ref_lvl <- levels(survival[[v]])[1]
  tmp <- data.frame(
    variable = c(v, rep("", nrow(s$coefficients))),
    category = c(paste0(ref_lvl, " (n=", sum(survival[[v]] == ref_lvl, na.rm=TRUE), ")"),
                 sapply(rownames(s$coefficients), function(lvl) {
                   # Clean category name
                   clean_lvl <- gsub(paste0(v), "", lvl)
                   paste0(clean_lvl, " (n=", sum(survival[[v]] == clean_lvl, na.rm=TRUE), ")")
                 })),
    HR = c(1, s$coefficients[, "exp(coef)"]),
    lower95 = c(NA, s$conf.int[, "lower .95"]),
    upper95 = c(NA, s$conf.int[, "upper .95"]),
    p = c(NA, s$coefficients[, "Pr(>|z|)"])
  )
  
  results <- bind_rows(results, tmp)
}
# Save results as CSV
write.csv(results, "../tables/supp_figure_4a_univariate_results_genes_full_OS.csv", row.names = FALSE)


# Build label table with header row
table_text <- cbind(
  c("Variable", results$variable),
  c("Category (n)", results$category),
  c("Hazard ratio (95% CI)", 
    ifelse(is.na(results$lower95), "1 (ref)", 
           sprintf("%.2f (%.2f–%.2f)", results$HR, results$lower95, results$upper95))),
  c("p-value", 
    ifelse(is.na(results$p), "", 
           ifelse(results$p < 0.05, 
                  paste0(sprintf("%.3f", results$p), " *"), 
                  sprintf("%.3f", results$p))))
  
)


# Plotting values (NA for reference, HR for others)
mean_vals <- c(NA, results$HR)
lower_vals <- c(NA, results$lower95)
upper_vals <- c(NA, results$upper95)

# Color HR boxes red if p < 0.05
#box_col <- c(NA, ifelse(results$p < 0.05, "red", "black"))

# Only the first (header) row is bold
text_format <- fpTxtGp(
  label = gpar(fontface = "plain", cex = 0.7),  # regular text
  ticks = gpar(cex = 0.6),
  xlab  = gpar(cex = 0.8)
)

# Header row needs separate style → use `is.summary =` option
is_summary_row <- c(TRUE, rep(FALSE, nrow(results)))


# Set box colors: red for p < 0.05, dark blue otherwise
box_col <- c(NA, ifelse(results$p < 0.05, "#d62728", "#08306b"))  # red = significant, blue = not
box_col[is.na(box_col)] <- "#CCCCCC"  # fallback color for missing p-values (e.g., reference)


# Define text formatting
text_format <- fpTxtGp(
  label = gpar(fontface = "plain", cex = 0.7),
  ticks = gpar(cex = 0.6),
  xlab  = gpar(cex = 0.8)
)

# Create forestplot object
forestplot_obj <- forestplot(
  labeltext   = table_text,
  mean        = mean_vals,
  lower       = lower_vals,
  upper       = upper_vals,
  is.summary  = is_summary_row,
  zero        = 1,
  xlog        = TRUE,
  clip        = c(0.25, 8),
  xticks      = c(0.25, 0.5, 1, 2, 4, 8),
  boxsize     = 0.6,
  vertices    = TRUE,
  txt_gp      = text_format,
  graphwidth  = unit(0.45, "npc"),
  graph.pos   = 3,
  col = fpColors(
    box = box_col,
    line = "black",
    summary = "black"
  ),
  hrzl_lines = list("1" = gpar(lwd = 2, col = "#999999"))
)




# Save the plot as tiff format
tiff("../clean_results/supp_figure_4a_Univariate_genes_full_OS.tiff", width = 10, height = 8, unit = "in", res = 300)
grid.newpage()



# Draw the plot
print(forestplot_obj)
dev.off()





