
#script by S. Roos 
#we continu with imputed data created in 1-imputation.R

#0. set-up----
#load packages 
pacman::p_load("conflicted", # Package conflicts 
               "here", # Relative directories 
               "tidyverse", # Data wrangling 
               "magrittr",
               "mice", # to pool outcomes using Rubins rules
               "purrr",
               "readr")
#solve conflicts 
conflicts_prefer(dplyr::filter) # Between dplyr & stats 
conflicts_prefer(dplyr::select) # Between dplyr & MASS
conflicts_prefer(lmerTest::lmer) #between lmerTest and lme4

#define path
path <- "/Users/sroos6/Library/CloudStorage/OneDrive-UMCUtrecht/Documenten/Projecten/07-2025. Vaattoegang Domestico/R/code/"

setwd("/Users/sroos6/Library/CloudStorage/OneDrive-UMCUtrecht/Documenten/Projecten/07-2025. Vaattoegang Domestico/R/code/")

#load data
load(paste0(path, "data_multistate_imp.RData"))

####CREATE INBETWEEN POINTS####
#rename to study
study <- data_multistate_imp %>%
    filter(.imp != 0)

# First thing is to calculate "combined shunt/lijn complication"
#if hdshuntinf =1 & access = catheter => catheter infection
#hdshuntinf == 1 & access = AV shunt => AV access infection

# 2 catheter infections:hd_compl_exchange and catheter infection 
# 
# 4 AV access-related complications:
# hd_compl_dotter  = 1
# surgery = 1
# failure = 1
#infection = 1

#with access = 0 = catheter
#access =1 => AV access/shunt
#first we define compl_lijn (catheter complication) and compl_shunt (AV access complication)
study$compl_lijn = 0
study$compl_shunt = 0

#logic Pre-processing rules for catheter/lijn : 
study$compl_lijn <- with(study, if_else(hdshunt_inf == 1 & vaattoegang == 0,1, compl_lijn))
study$compl_lijn<- with(study, if_else(hd_compl_exchange==1, 1, compl_lijn))


#define previous session
study <- study %>%
    group_by(studynr) %>%
    mutate(
        Prev_Session = lag(dial_sessions) 
    ) %>%
    ungroup()

#if Prev_access was catheter/lijn was (0) then we want shunt surgery on 0, because then it is just the creation of the shunt not a complication
study <- study %>%
    group_by(studynr) %>%
    mutate(
        Prev_vaattoegang = lag(vaattoegang)
    ) %>%
    ungroup()

study$hd_compl_surgery[study$Prev_vaattoegang == 0] <- 0

#assign AV access-related shunts (compl_shunt)
study$compl_shunt <- with(study, if_else((hd_compl_failure == 1 | hd_compl_surgery == 1 | hd_compl_dotter == 1) ,1, compl_shunt))
study$compl_shunt <- with(study, if_else(hdshunt_inf == 1  & vaattoegang == 1,1, compl_shunt))

#create censor variable which should be 0 by default
#but censor if dial sessions is not 2 or 3 times per week or therapy/therapie is not 1 (HD)
#als ie gecensord is, dan moet voor dat voor alle volgende punten, dat kan met functie cummax
study <- study %>%
    group_by(studynr) %>%
    mutate(
        censored= ifelse(
            (dial_sessions != 2 & dial_sessions != 3) | therapie != 1, 1, 0
        ),
       #make sure all following points will be 1 from the point they are first 1
        censored = cummax(censored))%>%
    ungroup()

#define previous therapy as a variable
study <- study %>%
    group_by(studynr) %>%
    mutate(
        Prev_therapie = lag(therapie),  # Haal de vorige waarde van therapie binnen de groep
    ) %>%
    ungroup()



#ensure that all colnames will be the same as below
colnames(study)[colnames(study) == "Charlsonindex_max"] <- "charlson"
colnames(study)[colnames(study) == "BMI_max"] <- "BMI"
colnames(study)[colnames(study) == "acuteptmax"] <- "acutept"
colnames(study)[colnames(study) == "smokingstatus_max"] <- "smoking"
colnames(study)[colnames(study) == "sex_max"] <- "sex"

#sort by imputation, studynumber and measurement point(mtpnt)
study <- study %>%
    arrange(.imp, studynr, mtpnt)

# Store the total number of rows in the study dataframe.
# This will later be used to iterate through the dataset.
numOfRows = nrow(study)
studySelectedRows <- study

# Create new empty dataframe, where we add new rows to
inbetweenMtpnten <- data.frame()
# Initialize current study number with a value that cannot occur
# in the dataset, ensuring the first iteration starts a new study.
curstudynr = -1
#

# Loop through all rows
for (i in 1:numOfRows) {
    # Check if we are processing a new study (based on studynr)
    if (curstudynr != study[i,]$studynr) {
        curstudynr <- study[i,]$studynr
        print(sprintf("----------start processing study %s------------", curstudynr))
    }
    
    # Check if this is a mtpnt we have to add a row before (only for 12, 18, 24, 30, 36 months)
    if (study[i,]$mtpnt %in% c(12, 18, 24, 30, 36)) {
        curMtpPnt <- study[i,]$mtpnt
        newMtPnt <- curMtpPnt - 3  # The new mtpnt is 3 months before the current
        newComplshunt <- study[i,]$compl_shunt
        newDialSessions <- study[i,]$dial_sessions 
        newcomplLijn <- study[i,]$compl_lijn
        newCensored <- study [i,]$censored
        newacutept <- study[i, ]$acutept
        newcharlson <- study[i,]$charlson
        newDM <- study [i,] $DM
        newleeftijd <-study [i,]$leeftijd
        newsmoking <-study [i, ]$smoking
        newBMI <- study [i,] $BMI
        newsex <- study [i, ]$sex
        newtherapie <-study [i, ]$therapie
        newIDWG <- study [i, ]$IDWG
        newimp <- study [i, ]$.imp
        # Create a new row for the inbetween mtpnt (mtpntMin3)
        mtpntMin3 <- data.frame(
            studynr = curstudynr,
            mtpnt = newMtPnt,
            dial_sessions = study[i,]$Prev_Session,
            therapie = study[i,]$Prev_therapie,
            censored = newCensored,
            acutept = newacutept,
            charlson = newcharlson,
            DM = newDM,
            leeftijd = newleeftijd,
            smoking = newsmoking,
            BMI = newBMI,
            sex = newsex,
            IDWG= newIDWG,
            .imp = newimp
        )
        
        # Process the complications based on access type
        current <- study[i,]
        
        # Rule 1: Shunt access with complications for shunt and lijn/catheter
        if (current$vaattoegang == 1) {  # if access is SHUNT
            if (current$compl_lijn == 1) { #and if complication catheter = 1
                print(sprintf("Rule 1 access == SHUNT , COMPL_LIJN = 1 , studynr = %s", curstudynr))
                
                # Assign values for the new mtpntMin3
                mtpntMin3$vaattoegang <- 0  # LIJN/catheter
                mtpntMin3$compl_lijn <- 1
                mtpntMin3$compl_shunt <- 0
                
                # Update the current mtpnt in the study dataframe
                study[i,]$compl_lijn <- 0
            } else {  # current$compl_lijn == 0
                print(sprintf("Rule 2 access == SHUNT , COMPL_LIJN = 0 , studynr = %s", curstudynr))
                
                # Assign values for the new mtpntMin3
                mtpntMin3$vaattoegang <- 1  # shunt
                mtpntMin3$compl_lijn <- 0
                mtpntMin3$compl_shunt <- 0
            }
        } else {  # Vaatoegang == 0/lijn/catheter
            print(sprintf("Rule 3 , access == LIJN, studynr = %s", curstudynr))
            
            if (current$compl_shunt == 0) {
                print("Rule 3 access == LIJN , COMPL_SHUNT == 0 ")
                
                # Assign values for the new mtpntMin3
                mtpntMin3$vaattoegang <- 0  # LIJN/catheter
                mtpntMin3$compl_lijn <- 0
                mtpntMin3$compl_shunt <- 0
            } else {  # current$compl_shunt == 1
                print("Rule 4 access == LIJN , COMPL_SHUNT == 1")
                
                # Assign values for the new mtpntMin3
                mtpntMin3$vaattoegang <- 1  # SHUNT
                mtpntMin3$compl_lijn <- 0
                mtpntMin3$compl_shunt <- 1
                
                # Update the current mtpnt in the study dataframe
                study[i,]$compl_shunt <- 0
            } 
        }
        if (current$therapie == 2 && current$compl_shunt==1 && current$compl_lijn == 0) {
            print (sprintf("Rule 5: therapie == 2 AND compl_shunt == 1 AND compl_lijn == 0 at studynr %s", curstudynr))
            mtpntMin3$vaattoegang <- 1  # shunt
            mtpntMin3$compl_shunt <- 1
            mtpntMin3$compl_lijn <- 0
            mtpntMin3$therapie <- 1  # therapy 1 on between point
            
            # current measurement point should have compl_shunt = 0
            study[i,]$compl_shunt <- 0
        }
        mtpntMin3 <- mtpntMin3 %>%
            mutate(therapie = as.factor(therapie))
        
        
        # Add the new row for the inbetween mtpnt to the inbetweenMtpnten dataframe
        inbetweenMtpnten <- bind_rows(inbetweenMtpnten, mtpntMin3)
        
        # Print the current and added mtpnt information
        print(sprintf("current mtpnt for study = %s, mtpnt = %s, compl_lijn = %s", current$studynr, current$mtpnt, current$compl_lijn))
        print(sprintf("adding inbetween mtpnt for study = %s, mtpnt = %s, compl_shunt = %s, compl_lijn = %s", mtpntMin3$studynr, mtpntMin3$mtpnt, mtpntMin3$compl_shunt, mtpntMin3$compl_lijn))
        print("----------------------")
    }
}

#remove unneccesary columns from study so that bind_rows is possible and both dataframes have the exact same columns
study <- study %>%
    select(-c(hd_compl_dotter, hd_compl_surgery, hd_compl_failure, hd_compl_exchange, sgabaseline_max, HD_ses1_weight_ga.x, HD_ses1_weight_ga.y, HD_ses2_weight_ga, HD_ses3_weight_ga,  creat, pcs12, .id, Prev_vaattoegang, mcs12, crp, HD_ses1_bpSyst, HD_ses1_bpDiast, bpSyst, HDaccess_hist_min, Prev_therapie, dsi_tot, hdshunt_inf, bpDiast, hb, hosp_max, Prev_Session))  
#explicityly recode vaattoegang/access as a categorical variable
inbetweenMtpnten <- inbetweenMtpnten %>%
    mutate(vaattoegang = as.factor(vaattoegang))

# Combine the original study data with the inbetweenMtpnten data
study <- bind_rows(study, inbetweenMtpnten)

# Reorder the study dataframe by study number and mtpnt
study_ordered <- study %>%
    arrange(.imp, studynr, mtpnt)


# Originally, censoring status was copied directly from the
# current measurement point to the intermediate point.
# Instead, censoring is recalculated using the following rule:
#
#   censored = 1 if:
#   - dial_sessions is not equal to 2 or 3, OR
#   - therapie is not equal to 1
#
# Once a participant becomes censored, all subsequent
# measurement points remain censored.
study_ordered <- study_ordered %>%
    group_by(studynr) %>%
    mutate(
        censored= if_else(
            (dial_sessions != 2 & dial_sessions != 3) | therapie != 1, 1, 0
        ),
        censored = cummax(censored) 
    ) %>%
    ungroup()

#save study_ordered
save(study_ordered, file = paste0(path, "study_ordered.Rdata"))
