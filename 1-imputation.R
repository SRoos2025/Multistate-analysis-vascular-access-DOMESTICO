#multistate model imputation
#script by S. Roos 

#0. set-up----
#load packages 
pacman::p_load("conflicted", # Package conflicts 
               "here", # Relative directories 
               "tidyverse", # Data wrangling 
               "magrittr",
               "mice", # to pool outcomes using Rubins rules
               "purrr",
               "readr",
               "rio",
               "haven")
#solve conflicts 
conflicts_prefer(dplyr::filter) # Between dplyr & stats 
conflicts_prefer(dplyr::select) # Between dplyr & MASS
conflicts_prefer(lmerTest::lmer) #between lmerTest and lme4



#define path
path <- "/Users/sroos6/Library/CloudStorage/OneDrive-UMCUtrecht/Documenten/Projecten/07-2025. Vaattoegang Domestico/R/code/"

setwd("/Users/sroos6/Library/CloudStorage/OneDrive-UMCUtrecht/Documenten/Projecten/07-2025. Vaattoegang Domestico/R/code/")

#load data
data_multistate <- readRDS(paste0(path, "data_multistate_preimp.rds"))
pre_imputatie2 <- read_sav(paste0(path,"pre-imputatie (2).sav"))
weightgain <- read_sav(paste0(path, "weight gain pre imputatie.sav"))

#1.0 some datacleaning----
#Merge weight gain variable
data_multistate <- merge(data_multistate, weightgain[, c("studynr", "mtpnt", "HD_ses1_weight_ga", "HD_ses2_weight_ga", "HD_ses3_weight_ga")], by = c("studynr", "mtpnt"), all.x = TRUE)

#compute mean weight gain
data_multistate$IDWG <- apply(data_multistate[, c("HD_ses1_weight_ga.y", "HD_ses2_weight_ga", "HD_ses3_weight_ga")], 1, function(x) {
    non_na_values <- x[!is.na(x)]  # Get non-NA values
    if (length(non_na_values) > 0) {
        return(sum(non_na_values) / length(non_na_values))  # Compute the mean of non-NA values
    } else {
        return(NA)  # Return NA if all values are missing
    }
})

#2.0 imputation----
# Remove labels from the entire dataset
data_multistate <- zap_labels(data_multistate)

# Create the predictor matrix
pred_matrix <- make.predictorMatrix(data_multistate)

# Set all values to 0 initially
pred_matrix[,] <- 0  

# Set variables 1-16 and 18, and 35 to be imputed (i.e., their row should have 1s for predictors)
pred_matrix[1:16, ] <- 1
pred_matrix[18, ] <- 1
pred_matrix[35, ] <- 1

# Set variables 25-72 and 121-174 as predictors (i.e., their columns should have 1s)
pred_matrix[, 17] <- 1
pred_matrix[, 19:31] <- 1

# Set variables 25-72 and 121-174 as predictors only (they should not be imputed, so their rows remain 0)
pred_matrix[17, ] <- 0
pred_matrix[19:31, ] <- 0

# Ensure variables don't predict themselves (diagonal = 0)
diag(pred_matrix) <- 0

# Convert to a data frame for viewing
pred_matrix_df <- as.data.frame(pred_matrix)

# Assign column and row names for better readability
colnames(pred_matrix_df) <- colnames(data_multistate)
rownames(pred_matrix_df) <- colnames(data_multistate)

# View the final predictor matrix
View(pred_matrix_df)  # Opens it in RStudio's data viewer

imp <- mice(data_multistate, method = "pmm", maxit = 5, m = 5, seed = 2025, predictorMatrix = pred_matrix)

plot(imp)

## create dataset
data_multistate_imp <- complete(imp, action = "long", include = TRUE)

save(data_multistate_imp, file = paste0(path, "data_multistate_imp.Rdata"))
