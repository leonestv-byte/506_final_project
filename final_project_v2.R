install.packages("haven")

library(haven)
library(dplyr)

df <- read_dta("gss7224_r3a.dta")

#########################
##### Data Cleaning #####
#########################

# prestige, occupational status, age, sex, race, education, household income, language, veteran status,
# birthplace, sexual orientation

data <- df %>% select(marital, prestige, occ, sex, race, educ) #, coninc #, othlang, vetyears, born, sexornt)

# Factorizing
data$marital <- factor(data$marital)
data$prestige <- factor(data$prestige)
data$occ <- factor(data$occ)
data$sex <- factor(data$sex)
data$race <- factor(data$race)
data$educ <- factor(data$educ)
# data$othlang <- factor(data$othlang)
# data$born <- factor(data$born)
# data$sexornt <- factor(data$sexornt)


data <- na.omit(data)

############################
##### ML Classifiers   #####
############################

# Linear Regression

model <- lm(marital ~ prestige + occ + sex + race + educ, data = data)

residuals(model)


# Decision Trees

# TODO

# Neural Networks

# TODO
