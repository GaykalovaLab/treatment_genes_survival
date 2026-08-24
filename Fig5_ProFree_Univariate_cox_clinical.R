
# Figure 5: Progression free univariate cox plot

#load packages
library("survival")
library("survminer")
library("forcats")
library("dplyr")
library("forestplot")
library("grid")


#cox analysis-----

#Read input table, file.choose function will open the option to select the file from directory.
#In our case this will read our table "2024_transformed_final_07-14-25.csv". 

survival <- read.csv(file.choose())


#make each column a factor, then set the reference to use for the cox analysis
asfact=c("Age","Sex","Race","Smoking","Alcohol_History","Drugs","p16","Cancer_Type","Anatomic_Stage","Prior_Cancer","PDL1","PNI","LVI","Sample_CBR_Response","Sample_Treatment")
survival[asfact] <- lapply(survival[asfact] , factor)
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
survival$Response_to_Sample_Treatment <- relevel(factor(survival$Response_to_Sample_Treatment), ref="Complete Response")
survival$PDL1 <- relevel(factor(survival$PDL1), ref="Low")
survival$PNI <- relevel(factor(survival$PNI), ref="No")
survival$LVI <- relevel(factor(survival$LVI), ref="No")
survival$Sample_CBR_Response <- relevel(factor(survival$Sample_CBR_Response), ref="Responder")
survival$Sample_Treatment <- relevel(factor(survival$Sample_Treatment), ref="Chemo")


# to remove cells with empty value
survival$PNI[survival$PNI == ""] <- NA
survival$LVI[survival$LVI == ""] <- NA
survival$Cancer_Type[survival$Cancer_Type == ""] <- NA 
survival$Response_to_Sample_Treatment[survival$Response_to_Sample_Treatment == ""] <- NA
survival$Sample_CBR_Response[survival$Sample_CBR_Response == ""] <- NA

# To drop factor levels with no data 
survival$PNI         <- droplevels(survival$PNI)
survival$LVI         <- droplevels(survival$LVI)
survival$Cancer_Type  <- droplevels(survival$Cancer_Type) # to remove hypopharynx due to 2 sample count
survival$Response_to_Sample_Treatment         <- droplevels(survival$Response_to_Sample_Treatment)
survival$Sample_CBR_Response  <- droplevels(survival$Sample_CBR_Response)

# Example list of variables
vars <- c("Age", "Sex", "Race", "Smoking", "Alcohol_History", "p16", "Cancer_Type",
          "Anatomic_Stage", "Prior_Cancer", "Sample_Treatment", "Response_to_Sample_Treatment",
          "Sample_CBR_Response", "PDL1", "PNI", "LVI")

results <- data.frame()

for (v in vars) {
  survival[[v]] <- as.factor(survival[[v]])
  
  # Set reference to first level (or customize here)
  survival[[v]] <- relevel(survival[[v]], ref = levels(survival[[v]])[1])
  
  model <- coxph(as.formula(paste("Surv(disease.free.time, disease.free.status) ~", v)), data = survival)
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
# Build label table with header row
table_text <- cbind(
  c("Variable", results$variable),
  c("Category (n)", results$category),
  c("Hazard ratio (95% CI)", 
    ifelse(is.na(results$lower95), "1 (ref)", 
           sprintf("%.2f (%.2f–%.2f)", results$HR, results$lower95, results$upper95))),
  c("p-value", 
    ifelse(
      is.na(results$p), "", 
      ifelse(results$p < 0.05, 
             paste0(sprintf("%.3f", results$p), "*"), 
             sprintf("%.3f", results$p))
    )
  )
)

# Save results as CSV
write.csv(results, "../tables/figure_4c_univariate_ProFree_clinical.csv", row.names = FALSE)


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
  boxsize     = 0.4,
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

# Save the plot as a tiff
tiff("../clean_results/figure_4c_ProFree_univariate_clinical.tiff", width = 12, height = 6, unit = "in", res = 300)
grid.newpage()


# Draw the plot
print(forestplot_obj)
dev.off()


  
  
  