install.packages("haven")

library(haven)
library(dplyr)
library(tidyr)

df <- read_dta("gss7224_r3a.dta")

#########################
##### Data Cleaning #####
#########################

# prestige, occupational status, age, sex, race, education, household income, language, veteran status,
# birthplace, sexual orientation

data <- df %>% select(marital, prestige, occ, sex, race, educ, coninc, othlang, othlang1, othlang2)
# TODO: Add vetyears, born, sexornt.

factorize_data <- function(data) {
  data$marital <- factor(data$marital)
  data$prestige <- factor(data$prestige)
  data$occ <- factor(data$occ)
  data$sex <- factor(data$sex)
  data$race <- factor(data$race)
  data$educ <- factor(data$educ)
  return(data)
}

n_lang <- function(othlang, othlang1, othlang2) {
  case_when(
    othlang1 %in% 2:7 & othlang2 %in% 2:7 ~ 3,
    othlang1 %in% 2:7 | othlang2 %in% 2:7 ~ 2,
    TRUE ~ 1
  )
}

clean_other_languages <- function(data) {
  data %>%
    mutate(num_lang = n_lang(othlang, othlang1, othlang2)) %>%
    select(num_lang, marital, prestige, occ, sex, race, educ, coninc)
}

df <- clean_other_languages(df)

data <- df %>%
  select(marital, prestige, occ, sex, race, educ, coninc, num_lang) %>%
  factorize_data()


table(data$num_lang, useNA = "always")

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
