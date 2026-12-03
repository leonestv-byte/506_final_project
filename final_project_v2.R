install.packages("haven")

library(tidyverse)
library(haven)
library(dplyr)
library(tidyr)
library(ggplot2)
library(rpart)
library(rpart.plot)
library(nnet)
library(future)

raw_df <- read_dta("gss7224_r3a.dta")

df <- raw_df

############################
##### Regional Weather #####
############################

weather <- read_csv(
  "https://aidb.si/d/us-state-annual-temperature-and-precipitation.csv"
)

state_regions <- tribble(
  ~state, ~region,
  "Connecticut", 1,
  "Maine", 1,
  "Massachusetts", 1,
  "New Hampshire", 1,
  "Rhode Island", 1,
  "Vermont", 1,
  
  "New Jersey", 2,
  "New York", 2,
  "Pennsylvania", 2,
  
  "Illinois", 3,
  "Indiana", 3,
  "Michigan", 3,
  "Ohio", 3,
  "Wisconsin", 3,
  
  "Iowa", 4,
  "Kansas", 4,
  "Minnesota", 4,
  "Missouri", 4,
  "Nebraska", 4,
  "North Dakota", 4,
  "South Dakota", 4
)

regional_weather <- weather %>%
  group_by(region, year) %>%
  summarise(
    avg_temp = mean(avg_temp_f, na.rm = TRUE)
  )

df <- df %>%
  left_join(
    regional_weather,
    by = c("region", "year")
  )

#########################
##### Data Cleaning #####
#########################

# prestige, occupational status, age, sex, race, education, household income, language, veteran status

data <- df %>% select(avg_temp, wrkstat, region, happy, year, marital, prestige, occ, sex, race, educ, coninc, othlang, othlang1, othlang2, vetyears)

factorize_data <- function(data) {
  data$marital <- factor(data$marital)
  data$prestige <- factor(data$prestige)
  data$occ <- factor(data$occ)
  data$sex <- factor(data$sex)
  data$race <- factor(data$race)
  data$educ <- factor(data$educ)
  data$region <- factor(data$region)
  data$wrkstat <- factor(data$wrkstat)
  data$happy <- factor(data$happy)
  return(data)
}

n_vet_years <- function(vet_years) {
  case_when(
    vet_years %in% 0:4 ~ vet_years,
    TRUE ~ 0
  )
}

n_lang <- function(othlang, othlang1, othlang2) {
  coalesce(
  case_when(
    othlang1 %in% 2:7 & othlang2 %in% 2:7 ~ 3,
    othlang1 %in% 2:7 | othlang2 %in% 2:7 ~ 2,
    TRUE ~ 1
  ),
  1
  )
}

clean_other_languages <- function(data) {
  data %>%
    mutate(num_lang = n_lang(othlang, othlang1, othlang2)) %>%
    select(avg_temp, wrkstat, region, happy, num_lang, marital, prestige, occ, sex, race, educ, coninc, vetyears, year)
}

clean_vet_years <- function(data) {
  data %>%
    mutate(vet_years = n_vet_years(vetyears)) %>%
    select(avg_temp, wrkstat, region, happy, num_lang, marital, prestige, occ, sex, race, educ, coninc, vet_years, year)
}

df <- clean_other_languages(df)
df <- clean_vet_years(df)

data <- df %>%
  select(avg_temp, wrkstat, region, happy, year, marital, prestige, occ, sex, race, educ, coninc, num_lang, vet_years) %>%
  factorize_data()

# Remove NA's
data <- subset(data, !is.na(coninc))
data$coninc <- as.numeric(data$coninc)

data <- subset(data, !is.na(educ))
data <- subset(data, !is.na(race))
data <- subset(data, !is.na(sex))
data <- subset(data, !is.na(marital))

table(data$num_lang, useNA = "always")

############################
##### ML Classifiers   #####
############################

evaluate_results <- function(predictions, actual) {
  accuracy <- mean(predictions == actual, na.rm = TRUE)
  print(table(
    Predicted = predictions,
    Actual = actual
  ))
  print(paste("Accuracy: ", round(accuracy * 100, digits = 2), "%"))
  return(accuracy)
}

get_bootstrapped_dataset <- function(data) {
  n <- nrow(data)
  boot_indices <- sample(1:n, size = n, replace = TRUE)
  return(data[boot_indices, , drop = FALSE])
}


# Forward Selection
forward_selection_linear_regression <- function(data) {
  # TODO: Redo with new variables.

  # Features: sex + race + educ + num_lang + coninc + vet_years
  model <- lm(as.numeric(marital) ~ sex, data = data) # p value 0.21  
  model <- lm(as.numeric(marital) ~ race, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ educ, data = data) # p value 2.2e-16
  model <- lm(as.numeric(marital) ~ num_lang, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ coninc, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ vet_years, data = data) # p value 2e-16
  # We select vet_years
  model <- lm(as.numeric(marital) ~ vet_years + coninc, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + num_lang, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + educ, data = data) # 0.04
  model <- lm(as.numeric(marital) ~ vet_years + race, data = data) #2e-16
  model <- lm(as.numeric(marital) ~ vet_years + sex, data = data) # 1.81e-11
  # We select coninc
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + educ, data = data) # 0.04
  model <- lm(as.numeric(marital) ~ vet_years + coninc + race, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + sex, data = data) # 2e-16
  # We select num_lang
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + educ, data = data) # 0.05
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + race, data = data) # 2e-16
  # We select sex
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + educ, data = data) # 0.03
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + race, data = data) # 2e-16
  # We select race
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + race + educ, data = data) #0.028
  # Forward selection order is therefore vet_years, coninc, num_lang, sex, and race - education isn't statistically significant, but
  # we add it nonetheless.
}

# Linear Regression

print_coefficients <- function(model) {
  print(summary(model)$coefficients)
}

linear_regression <- function(data, show_interpretation = FALSE) {
  model <- lm(as.numeric(marital) ~ sex + race + educ + num_lang + coninc + vet_years, data = data)
  predictions <- round(predict(model, newdata = data))
  actual <- as.numeric(data$marital)
  if (show_interpretation) {
    print_coefficients(model)
  }
  return(evaluate_results(predictions, actual))
}

# Bootstrapped Linear Regression

bootstrap_linear_regression <- function(data) {
  bootstrapped_n <- 100
  sexes <- numeric(bootstrapped_n)
  conincs <- numeric(bootstrapped_n)
  vet_years_list <- numeric(bootstrapped_n)
  num_langs <- numeric(bootstrapped_n)
  for (i in 1:bootstrapped_n) {
    bootstrapped_dataset <- get_bootstrapped_dataset(data)
    model <- lm(as.numeric(marital) ~ sex + race + educ + num_lang + coninc + vet_years, data = bootstrapped_dataset)
    sexes[i] <- coef(model)["sex2"]
    conincs[i] <- coef(model)["coninc"]
    vet_years_list[i] <- coef(model)["vet_years"]
    num_langs[i] <- coef(model)["num_lang"]
  }
  return(data.frame(
    sexes = sexes, 
    conincs = conincs, 
    vet_years_list = vet_years_list, 
    num_langs = num_langs
  ))
}



# Decision Trees

print_feature_importance <- function(tree_model) {
  print(tree_model$variable.importance)
}

decision_tree <- function(data, show_interpretation = FALSE) {
  tree_model <- rpart(
    marital ~ sex + race + educ + num_lang + coninc + vet_years,
    data = data,
    method = "class",
    control = rpart.control(
      maxdepth = 10,
      cp = 0.01
    )
  )
  model_data <- data[complete.cases(data[, c(
    "marital", "sex", "race", "educ", "num_lang", "coninc", "vet_years"
  )]), ]
  if (show_interpretation) {
    print_feature_importance(tree_model)
  }
  
  predictions <- predict(tree_model, model_data, type = "class")
  actual <- model_data$marital
  return(evaluate_results(predictions, actual))
}

bootstrapped_decision_trees <- function(data) {
  bootstrapped_n <- 100
  sexes <- numeric(bootstrapped_n)
  conincs <- numeric(bootstrapped_n)
  vet_years_list <- numeric(bootstrapped_n)
  num_langs <- numeric(bootstrapped_n)
  educations <- numeric(bootstrapped_n)
  races <- numeric(bootstrapped_n)
  for (i in 1:bootstrapped_n) {
    bootstrapped_dataset <- get_bootstrapped_dataset(data)
    tree_model <- rpart(
      marital ~ sex + race + educ + num_lang + coninc + vet_years,
      data = bootstrapped_dataset,
      method = "class",
      control = rpart.control(
        maxdepth = 10,
        cp = 0.01
      )
    )
    sexes[i] <- tree_model$variable.importance["sex"]
    conincs[i] <- tree_model$variable.importance["coninc"]
    vet_years_list[i] <- tree_model$variable.importance["vet_years"]
    num_langs[i] <- tree_model$variable.importance["num_lang"]
    educations[i] <- tree_model$variable.importance["educ"]
    races[i] <- tree_model$variable.importance["race"]
  }
  return(data.frame(
    sexes = sexes, 
    conincs = conincs, 
    vet_years_list = vet_years_list, 
    num_langs = num_langs,
    educations = educations,
    races = races
  ))
}


# Neural Networks
neural_network <- function(data, show_interpretation = FALSE) {
  nn_model <- nnet(
    marital ~ sex + race + educ + num_lang + coninc + vet_years,
    data = data,
    size = 6,
    maxit = 1000,
    decay = 0.01,
    trace = FALSE,
    MaxNWts = 10000
  )
  model_data <- data[complete.cases(data[, c(
    "marital", "sex", "race", "educ", "num_lang", "coninc", "vet_years"
  )]), ]
  predictions <- predict(nn_model, newdata = model_data, type = "class")
  actual <- model_data$marital
  return(evaluate_results(predictions, actual))
}


#####################################
##### Asynchronous ML Execution #####
#####################################

asynchronous_ml_classifier_execution <- function(data) {
  plan(multisession)
  a1 <- future({linear_regression(data)})
  a2 <- future({decision_tree(data)})
  a3 <- future({neural_network(data)})
  results <- value(list(a1, a2, a3))
}

asynchronous_ml_classifier_execution(data)

######################
##### Year Split #####
######################

early_data <- data %>% filter(year == 2002 | year == 2003 | year == 2004)

late_data <- data %>% filter(year == 2022 | year == 2023 | year == 2024)

tab <- table(early_data$marital, useNA = "always")
prop.table(tab) * 100

tab <- table(late_data$marital, useNA = "always")
prop.table(tab) * 100

asynchronous_ml_classifier_execution(early_data)
asynchronous_ml_classifier_execution(late_data)

early_result_dt <- bootstrapped_decision_trees(early_data)
late_result_dt <- bootstrapped_decision_trees(late_data)


early_result_lm <- bootstrap_linear_regression(early_data)
late_result_lm <- bootstrap_linear_regression(late_data)


######################
##### ML Plots   #####
######################

# Linear Model Plots
plot(density(na.omit(early_result_lm$sexes)), col = 'blue')
lines(density(na.omit(late_result_lm$sexes)), col = 'red')

plot(density(na.omit(early_result_lm$conincs)), col = 'blue')
lines(density(na.omit(late_result_lm$conincs)), col = 'red')

#plot(density(na.omit(early_result_lm$num_langs)), col = 'blue')
plot(density(na.omit(late_result_lm$num_langs)), col = 'red')

# plot(density(na.omit(early_result_lm$vet_years_list)), col = 'blue')
plot(density(na.omit(late_result_lm$vet_years_list)), col = 'red')

# Feature Importance Plots

plot(density(na.omit(early_result_dt$sexes)), col = 'blue')
lines(density(na.omit(late_result_dt$sexes)), col = 'red')

ci <- quantile(na.omit(early_result_dt$sexes), probs = c(0.025, 0.975))
print(ci)
ci <- quantile(na.omit(late_result_dt$sexes), probs = c(0.025, 0.975))
print(ci)

prop.test(
  x = early_result_dt$sexes,
  n = late_result_dt$sexes,
  alternative = "two.sided",
  conf.level = 0.95,
  correct = TRUE
)

diff_boot <- na.omit(early_result_dt$sexes - late_result_dt$sexes)
mean_diff <- mean(diff_boot)
ci_95 <- quantile(diff_boot, probs = c(0.025, 0.975))
list(mean_diff = mean_diff, ci_95 = ci_95)

plot(density(na.omit(early_result_dt$conincs)), col = 'blue')
lines(density(na.omit(late_result_dt$conincs)), col = 'red')

ci <- quantile(na.omit(early_result_dt$conincs), probs = c(0.025, 0.975))
print(ci)
ci <- quantile(na.omit(late_result_dt$conincs), probs = c(0.025, 0.975))
print(ci)

diff_boot <- na.omit(early_result_dt$conincs - late_result_dt$conincs)
mean_diff <- mean(diff_boot)
ci_95 <- quantile(diff_boot, probs = c(0.025, 0.975))
list(mean_diff = mean_diff, ci_95 = ci_95)

plot(density(na.omit(early_result_dt$num_langs)), col = 'blue')
lines(density(na.omit(late_result_dt$num_langs)), col = 'red')

ci <- quantile(na.omit(early_result_dt$num_langs), probs = c(0.025, 0.975))
print(ci)
ci <- quantile(na.omit(late_result_dt$num_langs), probs = c(0.025, 0.975))
print(ci)


plot(density(na.omit(early_result_dt$races)), col = 'blue')
lines(density(na.omit(late_result_dt$races)), col = 'red')

ci <- quantile(na.omit(early_result_dt$races), probs = c(0.025, 0.975))
print(ci)
ci <- quantile(na.omit(late_result_dt$races), probs = c(0.025, 0.975))
print(ci)

diff_boot <- na.omit(early_result_dt$races - late_result_dt$races)
mean_diff <- mean(diff_boot)
ci_95 <- quantile(diff_boot, probs = c(0.025, 0.975))
list(mean_diff = mean_diff, ci_95 = ci_95)

plot(density(na.omit(early_result_dt$educations)), col = 'blue')
lines(density(na.omit(late_result_dt$educations)), col = 'red')

diff_boot <- na.omit(early_result_dt$educations - late_result_dt$educations)
mean_diff <- mean(diff_boot)
ci_95 <- quantile(diff_boot, probs = c(0.025, 0.975))
list(mean_diff = mean_diff, ci_95 = ci_95)

ci <- quantile(na.omit(early_result_dt$educations), probs = c(0.025, 0.975))
print(ci)
ci <- quantile(na.omit(late_result_dt$educations), probs = c(0.025, 0.975))
print(ci)


##################################
##### Descriptive Statistics #####
##################################


get_correlations <- function(data, type) {
  print(paste(type, " sex: ", cor(as.numeric(data$sex), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " race: ", cor(as.numeric(data$race), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " coninc: ", cor(as.numeric(data$coninc), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " education: ", cor(as.numeric(data$educ), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " vet_years: ", cor(as.numeric(data$vet_years), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " num_lang: ", cor(as.numeric(data$num_lang), as.numeric(data$marital), use = "complete.obs", method = type)))
}


get_correlations(early_data, "pearson")
get_correlations(late_data, "pearson")
get_correlations(early_data, "spearman")
get_correlations(late_data, "spearman")


# Expected Value
mean(as.numeric(data$marital), na.rm = TRUE)
mean(as.numeric(early_data$marital), na.rm = TRUE)
mean(as.numeric(late_data$marital), na.rm = TRUE)

data %>%
  group_by(sex) %>%
  summarise(
    expected_marital = mean(as.numeric(marital), na.rm = TRUE),
    n = n()
  )

data %>%
  group_by(vet_years) %>%
  summarise(
    expected_marital = mean(as.numeric(marital), na.rm = TRUE),
    n = n()
  )

data %>%
  group_by(num_lang) %>%
  summarise(
    expected_marital = mean(as.numeric(marital), na.rm = TRUE),
    n = n()
  )

# Time Series

data$year <- as.numeric(data$year)

marital_summary <- data %>%
  filter(!is.na(year), !is.na(marital)) %>%
  count(year, marital) %>%
  group_by(year) %>%
  mutate(prop = n / sum(n))

ggplot(marital_summary, aes(x = year, y = n, color = marital)) +
  geom_line(linewidth = 1) +
  geom_point() +
  labs(
    title = "Marital Status Counts Over Time",
    x = "Year",
    y = "Count",
    color = "Marital Status"
  ) +
  theme_minimal()

year_averages <- data %>% group_by(year) %>% summarize(expected_marital = mean(as.numeric(marital)))

acf(year_averages$expected_marital)
