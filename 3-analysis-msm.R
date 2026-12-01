#script by S. Roos 
#we continu with imputed data created in 2-inbetween-points

#0. set-up----
#load packages 
pacman::p_load("conflicted", # Package conflicts 
               "here", # Relative directories 
               "tidyverse", # Data wrangling 
               "magrittr",
               "mice", # to pool outcomes using Rubins rules
               "purrr",
               "readr",
               "msm")
#solve conflicts 
conflicts_prefer(dplyr::filter) # Between dplyr & stats 
conflicts_prefer(dplyr::select) # Between dplyr & MASS
conflicts_prefer(lmerTest::lmer) #between lmerTest and lme4
conflicts_prefer(dplyr::lag)
#define path
path <- "/Users/sroos6/Library/CloudStorage/OneDrive-UMCUtrecht/Documenten/Projecten/07-2025. Vaattoegang Domestico/R/code/"

setwd("/Users/sroos6/Library/CloudStorage/OneDrive-UMCUtrecht/Documenten/Projecten/07-2025. Vaattoegang Domestico/R/code/")

#load data
load(paste0(path, "study_ordered.RData"))

#set complications from ID's with transitions from non tunneled to tunneled to 0
#checkids are defined in script check_tunnel
# study_ordered %<>%
#     mutate(
#         compl_lijn = if_else(studynr %in% checkids & mtpnt == 6, 0, compl_lijn)
#     )

####multistate####

# Add disease/access states to the dataset
#
# Five mutually exclusive states are defined:
#
#   1 = Shunt access without complications
#   2 = Shunt access with complications
#   3 = catheter/lijn access without complications
#   4 = catheter/lijn access with complications
#   5 = Censored
#
# At each measurement point, a participant can only belong
# to one state at a time.
#
# Censoring had already been defined previously for:
#   - participants with dial_sessions not equal to 2 or 3
#   - participants with therapie not equal to 1
# ------------------------------------------------------------
study_ordered <- study_ordered %>%
    group_by(studynr) %>%
    mutate(
        state = case_when(
            censored != 1 & vaattoegang == 1 & compl_shunt == 0 ~ 1,  # shunt without complication
            censored != 1 & vaattoegang == 0 & compl_lijn == 0 ~ 3,   # catheter without complication
            censored != 1 & vaattoegang == 1 & compl_shunt == 1 ~ 2,   # shunt with complication
            censored != 1 & vaattoegang == 0 & compl_lijn == 1 ~ 4,    # catheter with complication
            censored == 1 ~ 5                         # censored                                   # Default case 
        )
    ) %>%
    ungroup()
#state 5 is absorbing, once reached, no more transitions from here, remain in 5
study_ordered <- study_ordered %>%
    group_by(studynr) %>%
    mutate(state = ifelse(cumsum(state == 5) > 0, 5, state)) %>%
    ungroup()

#create previous state variable called from
study_ordered <- study_ordered %>%
    group_by(studynr) %>%
    mutate(
        from = case_when(
            lag(state) == 1 ~ 1,
            lag(state) == 2 ~ 2,
            lag (state) == 3 ~ 3,
            lag(state) == 4 ~ 4,
            lag(state)== 5 ~ 5,
            TRUE ~ NA  # for the first row of each subject there is no previous state
        )
    ) %>%
    ungroup()

# make dial sessions a binary variable
study_ordered$valid_dial_sessions_binary <- if_else(study_ordered$dial_sessions == 2, 1, 
                                                   if_else(study_ordered$dial_sessions == 3, 0, NA))
# make sex and acute start binary variables
# #acutept: 1 should be 0  (no acute start) and 2=1
 study_ordered$acutept <- ifelse(study_ordered$acutept == 1, 0, 1)
# 
# #age, 1 = man, 2 = female. change to man = 0, female = 1
 study_ordered$sex <- ifelse(study_ordered$sex == 1, 0, 1)
# make smoking binary 2 is not applicable so should be set to 0
 study_ordered$smoking <- ifelse(study_ordered$smoking == 2, 0, 1)
#define states
statetable.msm(state, studynr, data=study_ordered)
#running this line shows that variance in leeftijd/age and BMI is larger, so scaling may help
apply(study_ordered[, c("BMI", "leeftijd", "charlson")], 2, var)  # For numeric predictors

#scale leeftijd/age and BMI to improve convergence
study_ordered$leeftijd_scaled <- scale(study_ordered$leeftijd)  
study_ordered$BMI_scaled <- study_ordered$BMI / 10  
study_ordered$charlson_scaled <- scale(study_ordered$charlson)  # Optional

imp_1 <- study_ordered %>%
    filter(.imp == 1)

state1_to_2 <- imp_1 %>%
    filter(from == 1, state == 2)

state3to4 <- imp_1 %>%
    filter(from == 3, state == 4)

nrow(state1_to_2) # 520
nrow(state3to4) #199

number_per_pat <- state1_to_2 %>%
    summarise(
        total_transitions = n(),
        patients_with_transition = n_distinct(studynr)
    )

number_per_pat_cat <- state3to4 %>%
    summarise(
        total_transitions = n(),
        patients_with_transition = n_distinct(studynr)
    )

#define transition matrix
#gen.inits = TRUE
Q <- rbind(
    c(1, 1, 1, 1, 1),  # State 1 → 1, 2, 3, 4, 5
    c(1, 1, 1, 1, 1),  # State 2 → 1, 2, 3, 4, 5
    c(1, 1, 1, 1, 1),  # State 3 → 1, 2, 3, 4, 5
    c(1, 1, 1, 1, 1),  # State 4 → 1, 2, 3, 4, 5
    c(0, 0, 0, 0, 1)   # State 5 → remains in 5
)


#check positivity
# from state 4-> state 1 occurs 5 times in 2xweek, and 33 in 3x/week
transitions_4_to_1 <- study_ordered %>%
    filter(from == 4 & state == 1 & valid_dial_sessions_binary == 1) %>%
    summarise(count = n())

# Print the result
print(transitions_4_to_1)

# from 1 to 4-> 1 time in 2x/week group vs 10 in 3xweek group
transitions_1_to_4 <- study_ordered %>%
    filter(from == 1 & state == 4 & valid_dial_sessions_binary == 1) %>%
    summarise(count = n())

# Print the result
print(transitions_1_to_4)

#from 4 -> 2, 2 in 2x/week group vs 30 in 3x week group
transitions_4_to_2 <- study_ordered %>%
    filter(from == 4 & state == 2 & valid_dial_sessions_binary == 1) %>%
    summarise(count = n())

# Print the result
print(transitions_4_to_2)

#from 1-> 3. 2x/week: 4. 3x/week: 33.
transitions_1_to_3 <- study_ordered %>%
    filter(from == 1 & state == 3 & valid_dial_sessions_binary == 1) %>%
    summarise(count = n())

# Print the result
print(transitions_1_to_3)

#from 2 -> 5. 2x/week:2 3x/week: 5.  
transitions_2_to_5 <- study_ordered %>%
    filter(from == 2 & state == 5 & valid_dial_sessions_binary == 1) %>%
    summarise(count = n())

# Print the result
print(transitions_2_to_5)

#from4 -> 5. 2x/week:2 3x/week:6   
transitions_4_to_5 <- study_ordered %>%
    filter(from == 4 & state == 5 & valid_dial_sessions_binary == 1) %>%
    summarise(count = n())

# Print the result
print(transitions_4_to_5)

#split in imputed datasets
imputed_datasets <- split(study_ordered, study_ordered$.imp)
#run the model. takes long, which is to be expected
# warning:  CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL is not a problem, it has converged succesfully. 
# current setting (pgtol = 1e-5)
#This is a very small tolerance, meaning the optimizer will keep going until the projected gradient is extremely close to zero.
#If you see "CONVERGENCE: NORM OF PROJECTED GRADIENT ≤ PGTOL", 
#it means the optimizer stopped because it met this strict convergence criterion 
msm_fits <- lapply(imputed_datasets, function(data) {
    study.msm <- msm(
        state ~ mtpnt, 
        subject = studynr, 
        data = data,
        qmatrix = Q, 
        #+IDWG 
        covariates =list("1-2" = ~ valid_dial_sessions_binary + acutept + sex + BMI_scaled+ leeftijd_scaled + charlson_scaled + IDWG  ,
                         "3-4" = ~valid_dial_sessions_binary + acutept + sex + BMI_scaled+ leeftijd_scaled + charlson_scaled + IDWG,
                         "3-2" = ~valid_dial_sessions_binary + acutept + sex + BMI_scaled+ leeftijd_scaled + charlson_scaled + IDWG ,
                         "4-3" = ~valid_dial_sessions_binary + acutept + sex + BMI_scaled+ leeftijd_scaled + charlson_scaled + IDWG,
                         "2-1" = ~valid_dial_sessions_binary + acutept + sex + BMI_scaled+ leeftijd_scaled + charlson_scaled + IDWG),
        
        control = list(fnscale = 4000, maxit = 2e+05, factr = 1e-7, pgtol = 1e-5), 
        method = "L-BFGS", 
        gen.inits = TRUE
    )
})
#save this model output
save.image("outputmsm.RData")

#using summary (msm_fits[[1 tot en met 5]]), these are the results for transition 1-> 2 (shunt without to shunt with complication):
hr_values <- c(0.61, 0.68, 0.63, 0.57, 0.59)  
log_hr_values <- log(hr_values)

lower_ci_values <- c(0.44, 0.48, 0.45, 0.42, 0.43)  
upper_ci_values <- c(0.83, 0.95, 0.90, 0.78, 0.82)  

#and without IDWG
hr_values <- c(0.60, 0.60, 0.68,  0.59, 0.5967)

lower_ci_values <- c(0.44, 0.44, 0.48, 0.4357, 0.43584) 
upper_ci_values <- c(0.83, 0.82, 0.96, 0.7989, 0.8168)
#computing pooled results using Rubin's rules:
# Compute standard errors from confidence intervals
se_values <- (log(upper_ci_values) - log(lower_ci_values)) / (2 * 1.96)

# Number of imputations
m <- length(hr_values)

# Pooled log(HR) - mean of log(HR) values
Q_bar <- mean(log_hr_values)

# Within-imputation variance (mean of squared SEs)
W <- mean(se_values^2)

# Between-imputation variance
B <- var(log_hr_values)  # Variance of log(HR) values

# Total variance using Rubin’s Rules
T <- W + ((1 + (1/m)) * B)

# Pooled standard error
pooled_SE <- sqrt(T)

# Compute pooled 95% confidence intervals
LowerCI_log <- Q_bar - 1.96 * pooled_SE
UpperCI_log <- Q_bar + 1.96 * pooled_SE

# Convert back to HR scale
HR_pooled <- exp(Q_bar)
LowerCI_HR <- exp(LowerCI_log)
UpperCI_HR <- exp(UpperCI_log)

# Create a result data frame
pooled_results_df <- data.frame(
    HR = HR_pooled,
    LowerCI = LowerCI_HR,
    UpperCI = UpperCI_HR,
    SE = pooled_SE
)

# Print pooled results
print(pooled_results_df)


#using summary (msm_fits[[1 tot en met 5]]), these are the results for transition 3-> 4 (catheter without to catheter with complication):
hr_valuescath <- c(0.91, 0.89, 1.07, 1.16, 1.54)  
log_hr_valuescath <- log(hr_valuescath)

lower_ci_valuescath <- c(0.44, 0.40, 0.42, 0.51, 0.56)  
upper_ci_valuescath <- c(1.89, 1.99, 2.74, 2.63, 4.20) 

#and without IDWG
hr_valuescath <- c(0.9429 , 1.5297, 1.0972, 1.0571, 1.5297)  
log_hr_valuescath <- log(hr_valuescath)

lower_ci_valuescath <- c(0.4584, 0.56722, 0.43573, 0.4821, 0.56722)  
upper_ci_valuescath <- c(1.9396, 4.1253, 2.7627, 2.3176, 4.1253)

#catheter without transitions from non-tunneled to tunneled: 
hr_valuescath <- c(0.7865 , 0.9068, 1.013, 1.1534, 1.5110)  
log_hr_valuescath <- log(hr_valuescath)

lower_ci_valuescath <- c(0.38968, 0.4142, 0.4049, 0.5086, 0.55899)  
upper_ci_valuescath <- c(1.5874, 1.986, 2.535, 2.6157, 4.0844)

# Compute standard errors from confidence intervals
se_valuescath <- (log(upper_ci_valuescath) - log(lower_ci_valuescath)) / (2 * 1.96)

# Number of imputations
m <- length(hr_valuescath)

# Pooled log(HR) - mean of log(HR) values
Q_bar_cath <- mean(log_hr_valuescath)

# Within-imputation variance (mean of squared SEs)
W_cath <- mean(se_valuescath^2)

# Between-imputation variance
B_cath <- var(log_hr_valuescath)  # Variance of log(HR) values

# Total variance using Rubin’s Rules
T_cath <- W_cath + ((1 + (1/m)) * B_cath)

# Pooled standard error
pooled_SE_cath <- sqrt(T_cath)

# Compute pooled 95% confidence intervals
LowerCI_log_cath <- Q_bar_cath - 1.96 * pooled_SE_cath
UpperCI_log_cath <- Q_bar_cath + 1.96 * pooled_SE_cath

# Convert back to HR scale
HR_pooled_cath <- exp(Q_bar_cath)
LowerCI_HR_cath <- exp(LowerCI_log_cath)
UpperCI_HR_cath <- exp(UpperCI_log_cath)

# Create a result data frame
pooled_results_cath_df <- data.frame(
    HR = HR_pooled_cath,
    LowerCI = LowerCI_HR_cath,
    UpperCI = UpperCI_HR_cath,
    SE = pooled_SE_cath
)

# Print pooled results
print(pooled_results_cath_df)

