# R script for lmer of the Gamma flicker memory experiment behavioural data
# load packages -----------------------------------------------------------
library(lme4)
library(tidyverse)
library(afex)
library(optimx)
library(ggplot2)
library(sjPlot)

# Indirect pair accuracy as a function of correct direct pairs
# load data --------------------------------------------------------------
temp_data <- read.csv("D:/Projects/PIP_Data/Behaviour/indMemAcc.csv")

exp_data <- temp_data

# deviation coding ------------------------------
exp_data$DirCorr.C <- (ifelse(exp_data$DirCorr == 2, 0, 1) - mean(ifelse(exp_data$DirCorr == 2, 0, 1)))*-1

exp_data$PIP.C <- (ifelse(exp_data$PIP == 1, 0, 1) - mean(ifelse(exp_data$PIP == 1, 0, 1)))*-1

# build a full model ------------------------------------------------------
indAcc_full.mod <- lmer(IndCorr ~ DirCorr.C*PIP.C+
                        (1|PartID), 
                        exp_data, REML = FALSE)   

# examine the random effects output --------
summary(indAcc_full.mod)

# conduct likelihood-ratio tests using mixed() --------------------------
mixed(IndCorr ~ DirCorr.C*PIP.C + 
        (1|PartID), 
        exp_data,
        REML = FALSE)
        
# RT as a function of accuracy
# load data --------------------------------------------------------------
temp_data <- read.csv("D:/Projects/PIP_Data/Behaviour/assRT.csv")

exp_data <- temp_data

# deviation coding the group and phase bin factors ------------------------------
exp_data$Correct.C <- (ifelse(exp_data$Correct == 1, 0, 1) - mean(ifelse(exp_data$Correct == 1, 0, 1)))*-1

exp_data$Direct.C <- (ifelse(exp_data$Direct == 1, 0, 1) - mean(ifelse(exp_data$Direct == 1, 0, 1)))*-1

exp_data$PIP.C <- (ifelse(exp_data$PIP == 1, 0, 1) - mean(ifelse(exp_data$PIP == 1, 0, 1)))*-1

# build a full model ------------------------------------------------------
RT_full.mod <- lmer(RTs ~ Correct.C*Direct.C*PIP.C+
                          (1|PartID), 
                        exp_data, REML = FALSE)   

# examine the random effects output --------
summary(RT_full.mod)

# conduct likelihood-ratio tests using mixed() --------------------------
mixed(RTs ~ Correct.C*Direct.C*PIP.C + 
        (1|PartID), 
      exp_data,
      REML = FALSE)

# Conf ratings as a function of accuracy
# load data --------------------------------------------------------------
temp_data <- read.csv("D:/Projects/PIP_Data/Behaviour/confRating.csv")

exp_data <- temp_data

# deviation coding the group and phase bin factors ------------------------------
exp_data$Correct.C <- (ifelse(exp_data$Correct == 1, 0, 1) - mean(ifelse(exp_data$Correct == 1, 0, 1)))*-1

exp_data$Direct.C <- (ifelse(exp_data$Direct == 1, 0, 1) - mean(ifelse(exp_data$Direct == 1, 0, 1)))*-1

exp_data$PIP.C <- (ifelse(exp_data$PIP == 1, 0, 1) - mean(ifelse(exp_data$PIP == 1, 0, 1)))*-1

# build a full model ------------------------------------------------------
rating_full.mod <- lmer(Ratings ~ Correct.C*Direct.C*PIP.C+
                      (1|PartID), 
                    exp_data, REML = FALSE)   

# examine the random effects output --------
summary(rating_full.mod)

# conduct likelihood-ratio tests using mixed() --------------------------
mixed(Ratings ~ Correct.C*Direct.C*PIP.C + 
        (1|PartID), 
      exp_data,
      REML = FALSE)