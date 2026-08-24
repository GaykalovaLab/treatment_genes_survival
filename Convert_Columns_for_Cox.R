# Prepare data for Cox Analysis

library(jsonlite)
library(dplyr)
library(stringr)
library(readr)

# Select factors to use
inlist <- "sex,smoking,alcohol_history,response,response_0,drugs,anatomic_stage,pdl1_category,cancer_type,prior_cancer,p16,race,pni,lvi,tmb_level,treatment,treatment_type0,age,msi_status,cbr_response,genes"
update <- str_split(inlist, ",")
update <- unlist(update)
message("Factors to update:\n", paste(update, collapse = ", "))
age_median <- "63"
outfile <- "../tables/cat.csv"

#accept three or four arguments, 1 = data table, 2 = legend, 
#3 = list of factors to update, 4 = median age, if age is in list of factors to update
#add argument for output file

# Load transformed data table
df_file <- "../tables/2024_transformed.csv"
df <- read.csv(df_file)
legend_file <- "../test_legend.json"
legend <- fromJSON(legend_file, flatten=TRUE)

cat_df <- df
cat_df <- cat_df %>%
  mutate(across(where(is.integer), as.character))
cat_df[is.na(cat_df)] <- "NA"
cat_df[cat_df == ""] <- "NA"
cat_df[cat_df == "none"] <- "NA"

# Update columns
for (factor in update) {
  print(factor)
  if (!is.null(legend[[factor]])) {
    cat_df <- cat_df %>%
      mutate(new_col = unlist(legend[[factor]][cat_df[[factor]]]), .after = factor)
    if (sum(colnames(cat_df) == legend[[factor]]$cat_name) > 0) {
      cat_df <- cat_df %>%
        rename(!!paste0(factor, "_old") := !!factor)
    }
    cat_df <- cat_df %>%
      rename(!!legend[[factor]]$cat_name := new_col)
  }
}

# Update columns not in legend.json file
if ("cancer_type" %in% update) {
  cat_df <- cat_df %>%
    mutate(Larynx = if_else(cat_df$Cancer_Type == "Larynx", "1", "0"),
           .after = Cancer_Type)
  cat_df <- cat_df %>%
    mutate(Oropharynx = if_else(cat_df$Cancer_Type == "Oropharynx", "1", "0"),
           .after = Larynx)
  cat_df <- cat_df %>%
    mutate(Oral_Cavity = if_else(cat_df$Cancer_Type == "Oral Cavity", "1", "0"),
           .after = Oropharynx)
  cat_df <- cat_df %>%
    mutate(Nasopharynx = if_else(cat_df$Cancer_Type == "Nasopharynx", "1", "0"),
           .after = Oral_Cavity)
  cat_df <- cat_df %>%
    mutate(Hypopharynx = if_else(cat_df$Cancer_Type == "Hypopharynx", "1", "0"),
           .after = Nasopharynx)
}
if ("age" %in% update) {
  cat_df <- cat_df %>%
    mutate(Age = if_else(cat_df$age > 63, ">63", "<=63"),
           .after = age)
}
if ("cbr_response" %in% update) {
  cat_df$Response_to_Sample_Treatment[cat_df$Response_to_Sample_Treatment == ""] <- NA
  cat_df <- cat_df %>%
    mutate(Sample_CBR_Response = if_else(cat_df$Response_to_Sample_Treatment == "Progression", "Non_Responder",
                                 if_else(cat_df$Response_to_Sample_Treatment == "Complete Response", "Responder",
                                         if_else(cat_df$Response_to_Sample_Treatment == "Partial Response", "Responder",
                                                 if_else(cat_df$disease.free.time < 180, "Non_Responder", "Responder")))),
           .after = Response_to_Sample_Treatment)
  cat_df$treatment_time0 <- as.numeric(cat_df$treatment_time0)
  cat_df$reccurence_time1 <- as.numeric(cat_df$reccurence_time1)
  cat_df <- cat_df %>%
    mutate(Initial_PFS_Time = reccurence_time1 - treatment_time0)
  cat_df <- cat_df %>%
    mutate(Initial_CBR_Response = if_else(cat_df$Initial_Response == "Progression", "Non-Responder",
                                          if_else(cat_df$Initial_Response == "Complete Response", "Responder",
                                                  if_else(cat_df$Initial_Response == "Partial Response", "Responder",
                                                          if_else(cat_df$Initial_PFS_Time < 180, "Non-Responder", "Responder")))))
}
if ("genes" %in% update) {
  cat_df <- cat_df %>%
    mutate(across(starts_with("gene_"), ~if_else(.x == 1, "Mutant", "Wild Type")))
}

# Save output dataframe for Cox Analysis as .csv
write_csv(cat_df, outfile)

