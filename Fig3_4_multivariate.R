
#Figure3 : multivariate cox plot for all clinical and gene variables adjusted for Age + Sex + Anatomic_stage + Response

# Load packages
library(survival)
library(dplyr)
library(forestplot)
library(grid)

# Read input data
#In our case this will read our table "2024_transformed_final_07-14-25.csv" 

survival <- read.csv(file.choose(), stringsAsFactors = FALSE)

# Set categorical variables
asfact <- c(
  "Smoking", "Alcohol_History", "Drugs", "p16", "Cancer_Type", "Prior_Cancer",
  "PDL1", "PNI", "LVI", "Initial_Treatment", "TMB", "MSI_Status",
  "gene_TP53", "gene_CDKN2A", "gene_TERT", "gene_FAT1", "gene_KMT2D",
  "gene_PIK3CA", "gene_FGF3", "gene_NOTCH1", "gene_FGF4", "gene_ZNF750",
  "gene_ARID1A", "gene_CCND1", "gene_LRP1B", "gene_CDKN2B", "gene_EGFR",
  "gene_KMT2C", "gene_CASP8", "gene_NFE2L2", "gene_CYLD", "gene_FBXW7",
  "gene_FLCN", "gene_MTAP", "gene_MYL1", "gene_NOTCH3", "gene_SMAD4",
  "gene_SOX2", "gene_ARID2", "gene_ASXL1", "gene_B2M", "gene_CIC"
)

survival[asfact] <- lapply(survival[asfact], factor)
survival$Age <- relevel(factor(survival$Age), ref="<=63")
survival$Sex <- relevel(factor(survival$Sex), ref="Male")
survival$Race <- relevel(factor(survival$Race), ref="White")
survival$Smoking <- relevel(factor(survival$Smoking), ref="No")
survival$Alcohol_History <- relevel(factor(survival$Alcohol_History), ref="No")
survival$Drugs<- relevel(factor(survival$Drugs), ref="No")
survival$p16 <- relevel(factor(survival$p16), ref="Negative")
survival$Cancer_Type <- relevel(factor(survival$Cancer_Type), ref="Oral Cavity")
survival$Anatomic_Stage <- relevel(factor(survival$Anatomic_Stage), ref="Stage I")
survival$Prior_Cancer <- relevel(factor(survival$Prior_Cancer), ref="No")
survival$Initial_Response <- relevel(factor(survival$Initial_Response), ref="Complete Response")
survival$PDL1 <- relevel(factor(survival$PDL1), ref="Low")
survival$PNI <- relevel(factor(survival$PNI), ref="No")
survival$LVI <- relevel(factor(survival$LVI), ref="No")
survival$TMB <- relevel(factor(survival$TMB), ref="Low")
survival$MSI_Status <- relevel(factor(survival$MSI_Status), ref="Stable")
survival$Initial_CBR_Response <- relevel(factor(survival$Initial_CBR_Response), ref="Responder")
survival$Initial_Treatment <- relevel(factor(survival$Initial_Treatment), ref="Chemo")


# to remove cells with empty value
survival$PNI[survival$PNI == ""] <- NA
survival$LVI[survival$LVI == ""] <- NA
survival$MSI_Status[survival$MSI_Status == ""] <- NA
survival$Cancer_Type[survival$Cancer_Type == ""] <- NA

# To drop factor levels with no data 
survival$PNI         <- droplevels(survival$PNI)
survival$LVI         <- droplevels(survival$LVI)
survival$MSI_Status  <- droplevels(survival$MSI_Status)
survival$Cancer_Type  <- droplevels(survival$Cancer_Type)

# Relevel all clinical vars
clinical_vars <- c("Smoking", "Alcohol_History", "Drugs", "p16", "Cancer_Type", "Prior_Cancer",
                   "PDL1", "PNI", "LVI", "Initial_Treatment", "TMB", "MSI_Status")

# Relevel all gene vars
gene_vars <- c("gene_TP53", "gene_CDKN2A", "gene_TERT", "gene_FAT1", "gene_KMT2D",
               "gene_PIK3CA", "gene_FGF3", "gene_NOTCH1", "gene_FGF4", "gene_ZNF750",
               "gene_ARID1A", "gene_CCND1", "gene_LRP1B", "gene_CDKN2B", "gene_EGFR",
               "gene_KMT2C", "gene_CASP8", "gene_NFE2L2", "gene_CYLD", "gene_FBXW7",
               "gene_FLCN", "gene_MTAP", "gene_MYL1", "gene_NOTCH3", "gene_SMAD4",
               "gene_SOX2", "gene_ARID2", "gene_ASXL1", "gene_B2M", "gene_CIC")
for (gene in gene_vars) {
  survival[[gene]] <- relevel(factor(survival[[gene]]), ref = "Wild Type")
}

# Adjusted covariates
adjusted_covars <- "Age + Sex + Anatomic_Stage + Initial_Response"

# Initialize results lists
clinical_results_list <- list()
gene_results_list <- list()

# ---------------------------
# Loop for clinical variables
# ---------------------------
for (var in clinical_vars) {
  # Build formula dynamically
  formula <- as.formula(paste(
    "Surv(overall_survival_in_days, true_status) ~", adjusted_covars, "+", var
  ))
  
  # Fit Cox model
  model <- coxph(formula, data = survival)
  s <- summary(model)
  
  # Extract rows for current variable
  coef_rows <- grep(paste0("^", var), rownames(s$coefficients), value = TRUE)
  
  # Get sample sizes for each level
  sample_sizes <- table(survival[[var]])
  
  # Reference level (first level of factor)
  ref_level <- levels(survival[[var]])[1]
  ref_sample_size <- sample_sizes[[ref_level]]
  ref_row <- data.frame(
    Variable = var,
    Category_n = paste0(ref_level, " (n=", ref_sample_size, ")"),
    HR = 1,
    lower_95 = NA,
    upper_95 = NA,
    p_value = NA
  )
  
  # Clean category names (remove prefix and add sample size)
  cleaned_categories <- sapply(coef_rows, function(cat) {
    level <- sub(paste0("^", var), "", cat)
    level <- gsub("^[.]", "", level)  # remove leading dot
    n <- sample_sizes[[level]]
    paste0(level, " (n=", n, ")")
  })
  
  # Non-reference rows
  var_result <- data.frame(
    Variable = var,
    Category_n = cleaned_categories,
    HR = s$coefficients[coef_rows, "exp(coef)"],
    lower_95 = s$conf.int[coef_rows, "lower .95"],
    upper_95 = s$conf.int[coef_rows, "upper .95"],
    p_value = s$coefficients[coef_rows, "Pr(>|z|)"]
  )
  
  # Combine reference and non-reference rows
  full_result <- rbind(ref_row, var_result)
  
  # Save to results list
  clinical_results_list[[var]] <- full_result
}

# Combine all clinical results
clinical_results <- do.call(rbind, clinical_results_list)

# Save clinical results
write.csv(clinical_results, "../tables/figure_4b_adjusted_clinical_results_with_reference_4response_full_OS_full_adj.csv", row.names = FALSE)


# ------------------------
# Loop for gene variables
# ------------------------
for (gene in gene_vars) {
  # Build formula dynamically
  formula <- as.formula(paste(
    "Surv(overall_survival_in_days, true_status) ~", adjusted_covars, "+", gene
  ))
  
  # Fit Cox model
  model <- coxph(formula, data = survival)
  s <- summary(model)
  
  # Extract rows for current gene
  coef_rows <- grep(paste0("^", gene), rownames(s$coefficients), value = TRUE)
  
  # Get sample sizes for each level
  sample_sizes <- table(survival[[gene]])
  
  # Reference level (first level of factor)
  ref_level <- levels(survival[[gene]])[1]
  ref_sample_size <- sample_sizes[[ref_level]]
  ref_row <- data.frame(
    Variable = gene,
    Category_n = paste0(ref_level, " (n=", ref_sample_size, ")"),
    HR = 1,
    lower_95 = NA,
    upper_95 = NA,
    p_value = NA
  )
  
  # Clean category names (remove prefix and add sample size)
  cleaned_categories <- sapply(coef_rows, function(cat) {
    level <- sub(paste0("^", gene), "", cat)
    level <- gsub("^[.]", "", level)  # remove leading dot
    n <- sample_sizes[[level]]
    paste0(level, " (n=", n, ")")
  })
  
  # Non-reference rows
  gene_result <- data.frame(
    Variable = gene,
    Category_n = cleaned_categories,
    HR = s$coefficients[coef_rows, "exp(coef)"],
    lower_95 = s$conf.int[coef_rows, "lower .95"],
    upper_95 = s$conf.int[coef_rows, "upper .95"],
    p_value = s$coefficients[coef_rows, "Pr(>|z|)"]
  )
  
  # Combine reference and non-reference rows
  full_gene_result <- rbind(ref_row, gene_result)
  
  # Save to results list
  gene_results_list[[gene]] <- full_gene_result
}

# Combine all gene results
gene_results <- do.call(rbind, gene_results_list)

# Save gene results
write.csv(gene_results, "../tables/figure_4b_adjusted_gene_results_with_reference_4response_full_OS_full_adj.csv", row.names = FALSE)

# Combine clinical and gene results
combined_results <- rbind(clinical_results, gene_results)

# Identify variables where at least one level has p <= 0.1
significant_vars <- unique(
  combined_results$Variable[combined_results$p_value <= 0.1]
)

# Filter rows:
# Keep all rows for significant variables (including reference rows where HR=1)
filtered_results <- combined_results[
  combined_results$Variable %in% significant_vars,
]

# Reset rownames
rownames(filtered_results) <- NULL

# View the filtered clean table
print(filtered_results)

# Save the filtered clean combined table
write.csv(
  filtered_results, 
  "../tables/figure_4b_combined_adjusted_results_with_reference_p0.1_4response_full_OS_full_adj.csv", 
  row.names = FALSE
)

# plotting

# Read the filtered combined table
filtered_results <- read.csv("../tables/figure_4b_combined_adjusted_results_with_reference_p0.1_4response_full_OS_full_adj.csv", stringsAsFactors = FALSE)

# Clean column names
colnames(filtered_results) <- tolower(gsub(" ", "_", colnames(filtered_results)))

# Replace repeated Variable names with blanks (except for first row of each variable block)
filtered_results <- filtered_results %>%
  group_by(variable) %>%
  mutate(variable = ifelse(row_number() == 1, variable, "")) %>%
  ungroup()

# Create HR column with "1 (ref)" for reference rows
hr_ci <- ifelse(
  filtered_results$hr == 1,
  "1 (ref)",  # Add "1 (ref)" for reference rows
  sprintf("%.2f (%.2f–%.2f)", filtered_results$hr, filtered_results$lower_95, filtered_results$upper_95)
)

# Create label table: Variable | Category (n) | HR (95% CI) | p-value
table_text <- rbind(
  c("Variable", "Category (n)", "Hazard Ratio (95% CI)", "p-value"),  # HEADER ROW
  cbind(
    filtered_results$variable,
    filtered_results$category_n,
    hr_ci,
    ifelse(
      is.na(filtered_results$p_value), 
      "", 
      ifelse(filtered_results$p_value < 0.05, 
             paste0(sprintf("%.3f", filtered_results$p_value), "*"),  # Add asterisk for p < 0.05
             sprintf("%.3f", filtered_results$p_value))  # Keep plain otherwise
    )
  )
)


# Set HR values and CIs
mean_vals <- c(NA, filtered_results$hr)         # Add NA for header row
lower_vals <- c(NA, filtered_results$lower_95)
upper_vals <- c(NA, filtered_results$upper_95)

# Detect reference rows (HR=1) and header row
is_summary_row <- c(TRUE, filtered_results$hr == 1)  # Header row + reference rows

# Set box colors
box_col <- c(NA, ifelse(filtered_results$p_value < 0.05, "#1f77b4", "black"))  # blue if p < 0.05
box_col[is_summary_row] <- "#CCCCCC"  # gray for header and reference rows

# Save high-resolution TIFF
tiff("../clean_results/figure_4b_multivariate_all_var_adjusted_4response_full_OS_full_adj.tiff", width = 10, height = 8, units = "in", res = 300, compression = "lzw")

# Build forestplot
forestplot(
  labeltext   = table_text,
  mean        = mean_vals,
  lower       = lower_vals,
  upper       = upper_vals,
  is.summary  = is_summary_row,
  zero        = 1,  # HR=1 reference line
  xlog        = TRUE,  # log scale for HRs
  clip        = c(0.2, 8),  # HR range
  xticks      = c(0.2, 0.5, 1, 2, 4, 8),
  boxsize     = 0.25,  # slightly smaller boxes
  vertices    = TRUE,
  graphwidth  = unit(0.45, "npc"),  # wider plot area
  graph.pos   = 3,  # forestplot in the 3rd column
  txt_gp      = fpTxtGp(
    label = gpar(cex = 0.6),  # smaller font size for labels
    ticks = gpar(cex = 0.5),  # smaller font size for axis ticks
    xlab  = gpar(cex = 0.7)   # smaller font size for x-axis label
  ),
  col = fpColors(
    box = box_col,
    line = "black",
    summary = "black"
  ),
  hrzl_lines = list("2" = gpar(lwd = 1.5, col = "#999999"))  # line under header
)

# Close the graphics device
dev.off()



---------------------------------------------------------------

  
#Figure4: multivariate cox plot for all clinical and gene variables adjusted for Age + Sex + Anatomic_stage + Initial_CBR_Response
  
# Load packages
library(survival)
library(dplyr)
library(forestplot)
library(grid)

# Read input data
survival <- read.csv(file.choose(), stringsAsFactors = FALSE)

# Set categorical variables
asfact <- c(
  "Smoking", "Alcohol_History", "Drugs", "p16", "Cancer_Type", "Prior_Cancer",
  "PDL1", "PNI", "LVI", "Initial_Treatment", "TMB", "MSI_Status",
  "gene_TP53", "gene_CDKN2A", "gene_TERT", "gene_FAT1", "gene_KMT2D",
  "gene_PIK3CA", "gene_FGF3", "gene_NOTCH1", "gene_FGF4", "gene_ZNF750",
  "gene_ARID1A", "gene_CCND1", "gene_LRP1B", "gene_CDKN2B", "gene_EGFR",
  "gene_KMT2C", "gene_CASP8", "gene_NFE2L2", "gene_CYLD", "gene_FBXW7",
  "gene_FLCN", "gene_MTAP", "gene_MYL1", "gene_NOTCH3", "gene_SMAD4",
  "gene_SOX2", "gene_ARID2", "gene_ASXL1", "gene_B2M", "gene_CIC"
)
survival[asfact] <- lapply(survival[asfact], factor)
survival$Age <- relevel(factor(survival$Age), ref="<=63")
survival$Sex <- relevel(factor(survival$Sex), ref="Male")
survival$Race <- relevel(factor(survival$Race), ref="White")
survival$Smoking <- relevel(factor(survival$Smoking), ref="No")
survival$Alcohol_History <- relevel(factor(survival$Alcohol_History), ref="No")
survival$Drugs<- relevel(factor(survival$Drugs), ref="No")
survival$p16 <- relevel(factor(survival$p16), ref="Negative")
survival$Cancer_Type <- relevel(factor(survival$Cancer_Type), ref="Oral Cavity")
survival$Anatomic_Stage <- relevel(factor(survival$Anatomic_Stage), ref="Stage I")
survival$Prior_Cancer <- relevel(factor(survival$Prior_Cancer), ref="No")
survival$Initial_Response <- relevel(factor(survival$Initial_Response), ref="Complete Response")
survival$PDL1 <- relevel(factor(survival$PDL1), ref="Low")
survival$PNI <- relevel(factor(survival$PNI), ref="No")
survival$LVI <- relevel(factor(survival$LVI), ref="No")
survival$TMB <- relevel(factor(survival$TMB), ref="Low")
survival$MSI_Status <- relevel(factor(survival$MSI_Status), ref="Stable")
survival$Initial_CBR_Response <- relevel(factor(survival$Initial_CBR_Response), ref="Responder")
survival$Initial_Treatment <- relevel(factor(survival$Initial_Treatment), ref="Chemo")


# to remove cells with empty value
survival$PNI[survival$PNI == ""] <- NA
survival$LVI[survival$LVI == ""] <- NA
survival$MSI_Status[survival$MSI_Status == ""] <- NA
survival$Cancer_Type[survival$Cancer_Type == ""] <- NA
survival$Initial_Response[survival$Initial_Response == ""] <- NA
survival$Initial_CBR_Response[survival$Initial_CBR_Response == ""] <- NA

# To drop factor levels with no data 
survival$PNI         <- droplevels(survival$PNI)
survival$LVI         <- droplevels(survival$LVI)
survival$MSI_Status  <- droplevels(survival$MSI_Status)
survival$Cancer_Type  <- droplevels(survival$Cancer_Type)
survival$Initial_Response  <- droplevels(survival$Initial_Response)
survival$Initial_CBR_Response  <- droplevels(survival$Initial_CBR_Response)

# Relevel all clinical vars
clinical_vars <- c("Smoking", "Alcohol_History", "Drugs", "p16", "Cancer_Type", "Prior_Cancer",
                   "PDL1", "PNI", "LVI", "Initial_Treatment", "TMB", "MSI_Status")

# Relevel all gene vars
gene_vars <- c("gene_TP53", "gene_CDKN2A", "gene_TERT", "gene_FAT1", "gene_KMT2D",
               "gene_PIK3CA", "gene_FGF3", "gene_NOTCH1", "gene_FGF4", "gene_ZNF750",
               "gene_ARID1A", "gene_CCND1", "gene_LRP1B", "gene_CDKN2B", "gene_EGFR",
               "gene_KMT2C", "gene_CASP8", "gene_NFE2L2", "gene_CYLD", "gene_FBXW7",
               "gene_FLCN", "gene_MTAP", "gene_MYL1", "gene_NOTCH3", "gene_SMAD4",
               "gene_SOX2", "gene_ARID2", "gene_ASXL1", "gene_B2M", "gene_CIC")
for (gene in gene_vars) {
  survival[[gene]] <- relevel(factor(survival[[gene]]), ref = "Wild Type")
}

# Adjusted covariates
adjusted_covars <- "Age + Sex + Anatomic_Stage + Initial_CBR_Response"

# Initialize results lists
clinical_results_list <- list()
gene_results_list <- list()

# ---------------------------
# Loop for clinical variables
# ---------------------------
for (var in clinical_vars) {
  # Build formula dynamically
  formula <- as.formula(paste(
    "Surv(overall_survival_in_days, true_status) ~", adjusted_covars, "+", var
  ))
  
  # Fit Cox model
  model <- coxph(formula, data = survival)
  s <- summary(model)
  
  # Extract rows for current variable
  coef_rows <- grep(paste0("^", var), rownames(s$coefficients), value = TRUE)
  
  # Get sample sizes for each level
  sample_sizes <- table(survival[[var]])
  
  # Reference level (first level of factor)
  ref_level <- levels(survival[[var]])[1]
  ref_sample_size <- sample_sizes[[ref_level]]
  ref_row <- data.frame(
    Variable = var,
    Category_n = paste0(ref_level, " (n=", ref_sample_size, ")"),
    HR = 1,
    lower_95 = NA,
    upper_95 = NA,
    p_value = NA
  )
  
  # Clean category names (remove prefix and add sample size)
  cleaned_categories <- sapply(coef_rows, function(cat) {
    level <- sub(paste0("^", var), "", cat)
    level <- gsub("^[.]", "", level)  # remove leading dot
    n <- sample_sizes[[level]]
    paste0(level, " (n=", n, ")")
  })
  
  # Non-reference rows
  var_result <- data.frame(
    Variable = var,
    Category_n = cleaned_categories,
    HR = s$coefficients[coef_rows, "exp(coef)"],
    lower_95 = s$conf.int[coef_rows, "lower .95"],
    upper_95 = s$conf.int[coef_rows, "upper .95"],
    p_value = s$coefficients[coef_rows, "Pr(>|z|)"]
  )
  
  # Combine reference and non-reference rows
  full_result <- rbind(ref_row, var_result)
  
  # Save to results list
  clinical_results_list[[var]] <- full_result
}

# Combine all clinical results
clinical_results <- do.call(rbind, clinical_results_list)

# Save clinical results
write.csv(clinical_results, "../tables/figure_4b_adjusted_clinical_results_with_reference_cbr_response_full_OS_full_adj.csv", row.names = FALSE)


# ------------------------
# Loop for gene variables
# ------------------------
for (gene in gene_vars) {
  # Build formula dynamically
  formula <- as.formula(paste(
    "Surv(overall_survival_in_days, true_status) ~", adjusted_covars, "+", gene
  ))
  
  # Fit Cox model
  model <- coxph(formula, data = survival)
  s <- summary(model)
  
  # Extract rows for current gene
  coef_rows <- grep(paste0("^", gene), rownames(s$coefficients), value = TRUE)
  
  # Get sample sizes for each level
  sample_sizes <- table(survival[[gene]])
  
  # Reference level (first level of factor)
  ref_level <- levels(survival[[gene]])[1]
  ref_sample_size <- sample_sizes[[ref_level]]
  ref_row <- data.frame(
    Variable = gene,
    Category_n = paste0(ref_level, " (n=", ref_sample_size, ")"),
    HR = 1,
    lower_95 = NA,
    upper_95 = NA,
    p_value = NA
  )
  
  # Clean category names (remove prefix and add sample size)
  cleaned_categories <- sapply(coef_rows, function(cat) {
    level <- sub(paste0("^", gene), "", cat)
    level <- gsub("^[.]", "", level)  # remove leading dot
    n <- sample_sizes[[level]]
    paste0(level, " (n=", n, ")")
  })
  
  # Non-reference rows
  gene_result <- data.frame(
    Variable = gene,
    Category_n = cleaned_categories,
    HR = s$coefficients[coef_rows, "exp(coef)"],
    lower_95 = s$conf.int[coef_rows, "lower .95"],
    upper_95 = s$conf.int[coef_rows, "upper .95"],
    p_value = s$coefficients[coef_rows, "Pr(>|z|)"]
  )
  
  # Combine reference and non-reference rows
  full_gene_result <- rbind(ref_row, gene_result)
  
  # Save to results list
  gene_results_list[[gene]] <- full_gene_result
}

# Combine all gene results
gene_results <- do.call(rbind, gene_results_list)

# Save gene results
write.csv(gene_results, "../tables/figure_4b_adjusted_gene_results_with_reference_cbr_response_full_OS_full_adj.csv", row.names = FALSE)

# Combine clinical and gene results
combined_results <- rbind(clinical_results, gene_results)

# Identify variables where at least one level has p <= 0.1
significant_vars <- unique(
  combined_results$Variable[combined_results$p_value <= 0.1]
)

# Filter rows:
# Keep all rows for significant variables (including reference rows where HR=1)
filtered_results <- combined_results[
  combined_results$Variable %in% significant_vars,
]

# Reset rownames
rownames(filtered_results) <- NULL

# View the filtered clean table
print(filtered_results)

# Save the filtered clean combined table
write.csv(
  filtered_results, 
  "../tables/figure_4b_combined_adjusted_results_with_reference_p0.1_cbr_response_full_OS_full_adj.csv", 
  row.names = FALSE
)

# plotting

# Read the filtered combined table
filtered_results <- read.csv("../tables/figure_4b_combined_adjusted_results_with_reference_p0.1_cbr_response_full_OS_full_adj.csv", stringsAsFactors = FALSE)

# Clean column names
colnames(filtered_results) <- tolower(gsub(" ", "_", colnames(filtered_results)))

# Replace repeated Variable names with blanks (except for first row of each variable block)
filtered_results <- filtered_results %>%
  group_by(variable) %>%
  mutate(variable = ifelse(row_number() == 1, variable, "")) %>%
  ungroup()

# Create HR column with "1 (ref)" for reference rows
hr_ci <- ifelse(
  filtered_results$hr == 1,
  "1 (ref)",  # Add "1 (ref)" for reference rows
  sprintf("%.2f (%.2f–%.2f)", filtered_results$hr, filtered_results$lower_95, filtered_results$upper_95)
)

# Create label table: Variable | Category (n) | HR (95% CI) | p-value
table_text <- rbind(
  c("Variable", "Category (n)", "Hazard Ratio (95% CI)", "p-value"),  # HEADER ROW
  cbind(
    filtered_results$variable,
    filtered_results$category_n,
    hr_ci,
    ifelse(
      is.na(filtered_results$p_value), 
      "", 
      ifelse(filtered_results$p_value < 0.05, 
             paste0(sprintf("%.3f", filtered_results$p_value), "*"),  # Add asterisk for p < 0.05
             sprintf("%.3f", filtered_results$p_value))  # Keep plain otherwise
    )
  )
)


# Set HR values and CIs
mean_vals <- c(NA, filtered_results$hr)         # Add NA for header row
lower_vals <- c(NA, filtered_results$lower_95)
upper_vals <- c(NA, filtered_results$upper_95)

# Detect reference rows (HR=1) and header row
is_summary_row <- c(TRUE, filtered_results$hr == 1)  # Header row + reference rows

# Set box colors
box_col <- c(NA, ifelse(filtered_results$p_value < 0.05, "#1f77b4", "black"))  # blue if p < 0.05
box_col[is_summary_row] <- "#CCCCCC"  # gray for header and reference rows

# Save high-resolution TIFF
tiff("../clean_results/figure_4b_multivariate_CBR_response_full_OS_full_adj.tiff", width = 10, height = 8, units = "in", res = 300, compression = "lzw")

# Build forestplot
forestplot(
  labeltext   = table_text,
  mean        = mean_vals,
  lower       = lower_vals,
  upper       = upper_vals,
  is.summary  = is_summary_row,
  zero        = 1,  # HR=1 reference line
  xlog        = TRUE,  # log scale for HRs
  clip        = c(0.2, 8),  # HR range
  xticks      = c(0.2, 0.5, 1, 2, 4, 8),
  boxsize     = 0.25,  # slightly smaller boxes
  vertices    = TRUE,
  graphwidth  = unit(0.45, "npc"),  # wider plot area
  graph.pos   = 3,  # forestplot in the 3rd column
  txt_gp      = fpTxtGp(
    label = gpar(cex = 0.6),  # smaller font size for labels
    ticks = gpar(cex = 0.5),  # smaller font size for axis ticks
    xlab  = gpar(cex = 0.7)   # smaller font size for x-axis label
  ),
  col = fpColors(
    box = box_col,
    line = "black",
    summary = "black"
  ),
  hrzl_lines = list("2" = gpar(lwd = 1.5, col = "#999999"))  # line under header
)

# Close the graphics device
dev.off()


  
  
  
  
  
  
  
  
  
