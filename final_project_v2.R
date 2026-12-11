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
library(lubridate)

raw_df <- read_dta("gss7224_r3a.dta")

df <- raw_df

############################
##### Regional Weather #####
############################

weather <- read_csv(
  "https://api.climatedata.dev/v1/us-climate/download/us-climate.csv"
)
write_csv(weather, "us_climate.csv")

# weather <- read_csv(
#  "https://aidb.si/d/us-state-annual-temperature-and-precipitation.csv"
# )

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

state_lookup <- tibble(
  state_abbr = tolower(state.abb),
  state = state.name
)

state_weather <- weather %>%
  filter(series == "tavg") %>%
  mutate(
    state_abbr = str_remove(location, "^us-"),
    year = as.integer(substr(date, 1, 4)),
    month_date = as.Date(paste0(date, "-01")),
    days = days_in_month(month_date)
  ) %>%
  left_join(state_lookup, by = "state_abbr") %>%
  filter(!is.na(state)) %>%
  group_by(state, year) %>%
  summarise(
    avg_temp_f = if (all(is.na(value))) {
      NA_real_
    } else {
      weighted.mean(value, days, na.rm = TRUE)
    },
    .groups = "drop"
  )

regional_weather <- state_weather %>%
  left_join(state_regions, by = "state") %>%
  filter(!is.na(region)) %>%
  group_by(region, year) %>%
  summarise(
    avg_temp = mean(avg_temp_f, na.rm = TRUE),
    .groups = "drop"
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

data <- df %>% select(polviews, avg_temp, wrkstat, region, happy, year, marital, prestige, occ, sex, race, educ, coninc, othlang, othlang1, othlang2, vetyears)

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
  data$polviews <- factor(data$polviews)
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
    select(polviews, avg_temp, wrkstat, region, happy, num_lang, marital, prestige, occ, sex, race, educ, coninc, vetyears, year)
}

clean_vet_years <- function(data) {
  data %>%
    mutate(vet_years = n_vet_years(vetyears)) %>%
    select(polviews, avg_temp, wrkstat, region, happy, num_lang, marital, prestige, occ, sex, race, educ, coninc, vet_years, year)
}

df <- clean_other_languages(df)
df <- clean_vet_years(df)

data <- df %>%
  select(polviews, avg_temp, wrkstat, region, happy, year, marital, prestige, occ, sex, race, educ, coninc, num_lang, vet_years) %>%
  factorize_data()

# Remove NA's
data <- subset(data, !is.na(coninc))
data$coninc <- as.numeric(data$coninc)

data <- subset(data, !is.na(educ))
data <- subset(data, !is.na(race))
data <- subset(data, !is.na(sex))
data <- subset(data, !is.na(marital))
data <- subset(data, !is.na(educ))
data <- subset(data, !is.na(polviews))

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
  model <- lm(as.numeric(marital) ~ sex, data = data) # p value 0.21  
  model <- lm(as.numeric(marital) ~ race, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ educ, data = data) # p value 2.2e-16
  model <- lm(as.numeric(marital) ~ num_lang, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ coninc, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ avg_temp, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ wrkstat, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ happy, data = data) # p value 2e-16
  model <- lm(as.numeric(marital) ~ region, data = data) # p value 0.22, 4.28e-09
  model <- lm(as.numeric(marital) ~ polviews, data = data) # p value 2.98e-13, 2e-16
  # We select vet_years
  model <- lm(as.numeric(marital) ~ vet_years + coninc, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + num_lang, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + educ, data = data) # 0.04
  model <- lm(as.numeric(marital) ~ vet_years + race, data = data) #2e-16
  model <- lm(as.numeric(marital) ~ vet_years + sex, data = data) # 1.81e-11
  model <- lm(as.numeric(marital) ~ vet_years + avg_temp, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + wrkstat, data = data) # 0.331, 2.04e-15
  model <- lm(as.numeric(marital) ~ vet_years + happy, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + region, data = data) # 2e-16, 0.119
  model <- lm(as.numeric(marital) ~ vet_years + polviews, data = data) # 5e-13
  # We select coninc
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + educ, data = data) # 0.04
  model <- lm(as.numeric(marital) ~ vet_years + coninc + race, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + sex, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + avg_temp, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + wrkstat, data = data) # 0.7524, 0.0923 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + happy, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + region, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + polviews, data = data) # 5e-13
  # We select num_lang
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + educ, data = data) # 0.05
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + race, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + avg_temp, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + wrkstat, data = data) # 0.9063, 0.0794 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + happy, data = data) # 2e-16 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + region, data = data) # 2e-16 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + polviews, data = data) # 7.74e-08
  # We select sex
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + educ, data = data) # 0.03
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + race, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + wrkstat, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + happy, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + region, data = data) # <2e-16 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + polviews, data = data) # 1.8e-07 
  # We select avg_temp
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + educ, data = data) # 0.03
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + race, data = data) #2e-16 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + wrkstat, data = data) # 0.860, 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + region, data = data) #2e-16 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + polviews, data = data) # 2e-16
  # We select happy
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + educ, data = data) # 0.11533
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + wrkstat, data = data) # 0.02
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + region, data = data) # 2e-16, etc.
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + polviews, data = data) # 6.98e-07
  # We select race
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + educ, data = data) # 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + wrkstat , data = data) # 0.41, 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region, data = data) # 2e-16 
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + polviews, data = data) # 5e-06
  # We select region
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region + wrkstat, data = data) # 0.88, 2e-16
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region + educ , data = data) # 0.08, 0.019
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region + educ + polviews , data = data) # 1.21e-15
  # We select polviews
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region + polviews + educ, data = data) # 0.1
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region + polviews + wrkstat, data = data) #0.53
  # We select education
  model <- lm(as.numeric(marital) ~ vet_years + coninc + num_lang + sex + avg_temp + happy + race + region + polviews + educ + wrkstat, data = data) #0.92, 0.01, etc.
}

# Backwards Selection
backwards_selection <- function(data) {
  full_model <- lm(as.numeric(marital) ~ ., data = data, na.action = na.exclude)
  back_aic <- step(full_model, direction = "backward")
  summary(back_aic)
  # Step:  AIC=14295.94
  # as.numeric(marital) ~ polviews + avg_temp + wrkstat + region + 
  # happy + year + occ + sex + race + educ + coninc + vet_years
}

# Linear Regression

print_coefficients <- function(model) {
  print(summary(model)$coefficients)
}

linear_regression <- function(data, show_interpretation = FALSE) {
  model <- lm(as.numeric(marital) ~ polviews + avg_temp + happy + sex + race + educ + coninc + wrkstat, data = data)
  predictions <- round(predict(model, newdata = data))
  actual <- as.numeric(data$marital)
  if (show_interpretation) {
    print_coefficients(model)
  }
  return(evaluate_results(predictions, actual))
}

linear_regression_train_test <- function(data, show_interpretation = FALSE) {
  
  train_indices <- sample(seq_len(nrow(data)), size = floor(0.8 * nrow(data)))
  train_data <- data[train_indices, ]
  test_data  <- data[-train_indices, ]
  
  model <- lm(as.numeric(marital) ~ polviews + avg_temp + happy + sex + race + educ + num_lang + coninc + wrkstat, data = train_data)
  predictions <- round(predict(model, newdata = test_data))
  actual <- as.numeric(test_data$marital)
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
  happy3 <- numeric(bootstrapped_n)
  avg_temps <- numeric(bootstrapped_n)
  wrkstat6 <- numeric(bootstrapped_n)
  for (i in 1:bootstrapped_n) {
    bootstrapped_dataset <- get_bootstrapped_dataset(data)
    model <- lm(as.numeric(marital) ~ polviews + avg_temp + happy + sex + race + educ + coninc + wrkstat, data = bootstrapped_dataset)
    sexes[i] <- coef(model)["sex2"]
    conincs[i] <- coef(model)["coninc"]
    # vet_years_list[i] <- coef(model)["vet_years"]
    # num_langs[i] <- coef(model)["num_lang"]
    avg_temps[i] <- coef(model)["avg_temp"]
    happy3[i] <- coef(model)["happy3"]
    wrkstat6[i] <- coef(model)["wrkstat6"]
  }
  return(data.frame(
    sexes = sexes, 
    conincs = conincs, 
    avg_temps = avg_temps,
    not_happy = happy3,
    wrkstat6 = wrkstat6
  ))
}



# Decision Trees

print_feature_importance <- function(tree_model) {
  print(tree_model$variable.importance)
}

decision_tree <- function(data, show_interpretation = FALSE) {
  tree_model <- rpart(
    marital ~ polviews + avg_temp + happy + sex + race + educ + num_lang + coninc + wrkstat,
    data = data,
    method = "class",
    control = rpart.control(
      maxdepth = 10,
      cp = 0.01
    )
  )
  model_data <- data[complete.cases(data[, c(
    "marital", "polviews", "wrkstat", "avg_temp", "happy", "sex", "race", "educ", "coninc"
  )]), ]
  if (show_interpretation) {
    print_feature_importance(tree_model)
  }
  
  predictions <- predict(tree_model, model_data, type = "class")
  actual <- model_data$marital
  return(evaluate_results(predictions, actual))
}

decision_tree_train_test <- function(data) {
  
  train_indices <- sample(seq_len(nrow(data)), size = floor(0.8 * nrow(data)))
  train_data <- data[train_indices, ]
  test_data  <- data[-train_indices, ]
  
  tree_model <- rpart(
    marital ~ polviews + wrkstat + avg_temp + happy + sex + race + educ + coninc,
    data = train_data,
    method = "class",
    control = rpart.control(
      maxdepth = 10,
      cp = 0.01
    )
  )
  model_data <- test_data[complete.cases(test_data[, c(
    "marital", "polviews", "wrkstat", "avg_temp", "happy", "sex", "race", "educ", "coninc"
  )]), ]

  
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
  polviews <- numeric(bootstrapped_n)
  wrkstat <- numeric(bootstrapped_n)
  avg_temp <- numeric(bootstrapped_n)
  happy <- numeric(bootstrapped_n)
  for (i in 1:bootstrapped_n) {
    bootstrapped_dataset <- get_bootstrapped_dataset(data)
    tree_model <- rpart(
      marital ~ polviews + wrkstat + avg_temp + happy + sex + race + educ + coninc,
      data = bootstrapped_dataset,
      method = "class",
      control = rpart.control(
        maxdepth = 10,
        cp = 0.01
      )
    )
    wrkstat[i] <- tree_model$variable.importance["wrkstat"]
    avg_temp[i] <- tree_model$variable.importance["avg_temp"]
    happy[i] <- tree_model$variable.importance["happy"]
    polviews[i] <- tree_model$variable.importance["polviews"]
    sexes[i] <- tree_model$variable.importance["sex"]
    conincs[i] <- tree_model$variable.importance["coninc"]
    # vet_years_list[i] <- tree_model$variable.importance["vet_years"]
    num_langs[i] <- tree_model$variable.importance["num_lang"]
    educations[i] <- tree_model$variable.importance["educ"]
    races[i] <- tree_model$variable.importance["race"]
  }
  return(data.frame(
    sexes = sexes, 
    avg_temp = avg_temp,
    conincs = conincs, 
   # vet_years_list = vet_years_list, 
    num_langs = num_langs,
    educations = educations,
    races = races,
    wrkstat = wrkstat,
    polviews = polviews,
    happy = happy
  ))
}


######################################################################
######################################################################
#####   Parallel Programming Bootstrap Linear Regression        ######
######################################################################
######################################################################

library(parallel)

parallel_data <<- NA

train_single_regression_model <- function(data) {
  model <- lm(marital ~ polviews + wrkstat + avg_temp + happy + sex + race + educ + coninc, data = data)
  return(model)
}

bootstrap_single_function <- function(i) {
  n <- nrow(parallel_data)
  bootstrap_sample <- parallel_data[sample(1:n, size = n, replace = TRUE),]
  return(train_single_regression_model(bootstrap_sample))
}

boostrap_regression_models_asynchronous <- function(data) {
  parallel_data <<- data
  results <- mclapply(1:100, bootstrap_single_function, mc.cores = 6)
  return(results)
}

bootstrapped_regression_models_asynchronous_interface <- function(data) {
  models <- boostrap_regression_models_asynchronous(data)
  bootstrapped_n <- length(models)
  sexes <- numeric(bootstrapped_n)
  conincs <- numeric(bootstrapped_n)
  vet_years_list <- numeric(bootstrapped_n)
  num_langs <- numeric(bootstrapped_n) 
  happy3 <- numeric(bootstrapped_n)
  avg_temps <- numeric(bootstrapped_n)
  wrkstat6 <- numeric(bootstrapped_n)
  for (i in 1:bootstrapped_n) {
    model <- models[[i]]
    sexes[i] <- coef(model)["sex2"]
    conincs[i] <- coef(model)["coninc"]
    avg_temps[i] <- coef(model)["avg_temp"]
    happy3[i] <- coef(model)["happy3"]
    wrkstat6[i] <- coef(model)["wrkstat6"]
  }
  return(data.frame(
    sexes = sexes, 
    conincs = conincs, 
    avg_temps = avg_temps,
    not_happy = happy3,
    wrkstat6 = wrkstat6
  ))
}


bootstrapped_regression_timer <- function(data) {
  library(microbenchmark)
  microbenchmark(bootstrapped_regression_models_asynchronous_interface(data), bootstrap_linear_regression(data), times = 10, unit = "s")
}

######################################################################
######################################################################
######################################################################
######################################################################



######################################################################
######################################################################
#####   Parallel Programming Bootstrap Decision Trees           ######
######################################################################
######################################################################

library(parallel)

parallel_data <<- NA

train_single_decision_tree <- function(data) {
  model <- rpart(
    marital ~ polviews + wrkstat + avg_temp + happy + sex + race + educ + coninc,
    data = data,
    method = "class",
    control = rpart.control(
      maxdepth = 10,
      cp = 0.01
    )
  )
  return(model)
}

bootstrap_single_function <- function(i) {
  n <- nrow(parallel_data)
  bootstrap_sample <- parallel_data[sample(1:n, size = n, replace = TRUE),]
  return(train_single_decision_tree(bootstrap_sample))
}

boostrap_decision_trees_asynchronous <- function(data) {
  parallel_data <<- data
  results <- mclapply(1:100, bootstrap_single_function, mc.cores = 6)
  return(results)
}


bootstrapped_decision_trees_asynchronous_interface <- function(data) {
  models <- boostrap_decision_trees_asynchronous(data)
  print(models[1])
  print(models[[1]]$variable.importance["coninc"])
  bootstrapped_n <- length(models)
  
  sexes <- numeric(bootstrapped_n)
  conincs <- numeric(bootstrapped_n)
  vet_years_list <- numeric(bootstrapped_n)
  num_langs <- numeric(bootstrapped_n)
  educations <- numeric(bootstrapped_n)
  races <- numeric(bootstrapped_n)
  polviews <- numeric(bootstrapped_n)
  wrkstat <- numeric(bootstrapped_n)
  avg_temp <- numeric(bootstrapped_n)
  happy <- numeric(bootstrapped_n)
  
  for (i in 1:bootstrapped_n) {
    tree_model <- models[[i]]
    wrkstat[i] <- tree_model$variable.importance["wrkstat"]  %||% NA
    avg_temp[i] <- tree_model$variable.importance["avg_temp"]  %||% NA
    happy[i] <- tree_model$variable.importance["happy"]  %||% NA
    polviews[i] <- tree_model$variable.importance["polviews"]  %||% NA
    sexes[i] <- tree_model$variable.importance["sex"]  %||% NA
    conincs[i] <- tree_model$variable.importance["coninc"]  %||% NA
    num_langs[i] <- tree_model$variable.importance["num_lang"]  %||% NA
    educations[i] <- tree_model$variable.importance["educ"]  %||% NA
    races[i] <- tree_model$variable.importance["race"]  %||% NA
  }
  
  return(data.frame(
    sexes = sexes, 
    avg_temp = avg_temp,
    conincs = conincs, 
    # vet_years_list = vet_years_list, 
    num_langs = num_langs,
    educations = educations,
    races = races,
    wrkstat = wrkstat,
    polviews = polviews,
    happy = happy
  ))
}


bootstrapped_decision_trees_timer <- function(data) {
  library(microbenchmark)
  microbenchmark(bootstrapped_decision_trees_asynchronous_interface(data), bootstrapped_decision_trees(data), times = 10, unit = "s")
}


######################################################################
######################################################################
######################################################################
######################################################################

# Neural Networks
neural_network <- function(data, show_interpretation = FALSE) {
  nn_model <- nnet(
    marital ~ polviews + wrkstat + avg_temp + happy + sex + race + educ + coninc,
    data = data,
    size = 8,
    maxit = 1000,
    decay = 0.01,
    trace = FALSE,
    MaxNWts = 10000
  )
  model_data <- data[complete.cases(data[, c(
    "marital", "wrkstat", "avg_temp", "happy", "polviews", "sex", "race", "educ", "coninc"
  )]), ]
  predictions <- predict(nn_model, newdata = model_data, type = "class")
  actual <- model_data$marital
  return(evaluate_results(predictions, actual))
}

neural_network_train_test <- function(data, show_interpretation = FALSE) {
  
  train_indices <- sample(seq_len(nrow(data)), size = floor(0.8 * nrow(data)))
  train_data <- data[train_indices, ]
  test_data  <- data[-train_indices, ]
  
  
  nn_model <- nnet(
    marital ~ polviews + wrkstat + avg_temp + happy + sex + race + educ + coninc,
    data = train_data,
    size = 8,
    maxit = 1000,
    decay = 0.01,
    trace = FALSE,
    MaxNWts = 10000
  )
  model_data <- test_data[complete.cases(test_data[, c(
    "marital", "wrkstat", "avg_temp", "happy", "polviews", "sex", "race", "educ", "coninc"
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
plot(density(na.omit(early_result_lm$sexes)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Regression Sex Coefficients")
lines(density(na.omit(late_result_lm$sexes)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")

plot(density(na.omit(early_result_lm$conincs)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Regression Income Coefficients")
lines(density(na.omit(late_result_lm$conincs)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")

plot(density(na.omit(early_result_lm$avg_temps)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Regression Avg Temperature Coefficients")
lines(density(na.omit(late_result_lm$avg_temps)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")

plot(density(na.omit(early_result_lm$wrkstat6)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Regression Work Status Coefficients")
lines(density(na.omit(late_result_lm$wrkstat6)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")


plot(density(na.omit(early_result_lm$not_happy)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Regression Not Happy Coefficients")
lines(density(na.omit(late_result_lm$not_happy)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")

#plot(density(na.omit(early_result_lm$num_langs)), col = 'blue')
plot(density(na.omit(late_result_lm$num_langs)), col = 'red')

# plot(density(na.omit(early_result_lm$vet_years_list)), col = 'blue')
plot(density(na.omit(late_result_lm$vet_years_list)), col = 'red')

# Feature Importance Plots

plot(density(na.omit(early_result_dt$sexes)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Decision Tree Sex Feature Importances")
lines(density(na.omit(late_result_dt$sexes)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")


plot(density(na.omit(early_result_dt$avg_temp)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Decision Tree Avg Temp Feature Importances")
lines(density(na.omit(late_result_dt$avg_temp)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")


plot(density(na.omit(early_result_dt$coninc)), col = 'blue', xlim = c(0, 400), main = "2002-2004 vs 2022-2024 Bootstrapped Decision Tree Income Feature Importances")
lines(density(na.omit(late_result_dt$coninc)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")

plot(density(na.omit(early_result_dt$races)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Decision Tree Races Feature Importances")
lines(density(na.omit(late_result_dt$races)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")

plot(density(na.omit(early_result_dt$polviews)), col = 'blue', main = "2002-2004 vs 2022-2024 Bootstrapped Decision Tree Political Views Feature Importances")
lines(density(na.omit(late_result_dt$polviews)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")


plot(density(na.omit(early_result_dt$educations)), col = 'blue', xlim = c(0, 150), main = "2002-2004 vs 2022-2024 Bootstrapped Decision Tree Education Feature Importances")
lines(density(na.omit(late_result_dt$educations)), col = 'red')
legend("topright", legend = c("2002-2004", "2022-2024"), col = c("blue", "red"), lty = c(1, 1), bty = "n")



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
  print(paste(type, " education: ", cor(as.numeric(data$polviews), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " education: ", cor(as.numeric(data$wrkstat), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " education: ", cor(as.numeric(data$avg_temp), as.numeric(data$marital), use = "complete.obs", method = type)))
  print(paste(type, " education: ", cor(as.numeric(data$happy), as.numeric(data$marital), use = "complete.obs", method = type)))
  # print(paste(type, " vet_years: ", cor(as.numeric(data$vet_years), as.numeric(data$marital), use = "complete.obs", method = type)))
  # print(paste(type, " num_lang: ", cor(as.numeric(data$num_lang), as.numeric(data$marital), use = "complete.obs", method = type)))
}


get_correlations(early_data, "pearson")
get_correlations(late_data, "pearson")
get_correlations(early_data, "spearman")
get_correlations(late_data, "spearman")


library(tidyr)
library(knitr)
library(kableExtra)

# Variables to summarize
vars <- c("sex", "race", "coninc", "educ",
          "polviews", "wrkstat", "avg_temp", "happy", "marital")


get_correlations <- function(data, period) {
  
  bind_rows(
    lapply(c("pearson", "spearman"), function(method) {
      
      data.frame(
        Variable = vars,
        Correlation = sapply(vars, function(v) {
          cor(
            as.numeric(data[[v]]),
            as.numeric(data$marital),
            use = "complete.obs",
            method = method
          )
        }),
        Method = method
      )
    })
  ) %>%
    mutate(Period = period)
}

# Generate correlations
correlation_table <- bind_rows(
  get_correlations(early_data, "Early"),
  get_correlations(late_data, "Late")
)

# Format as comparison table
correlation_table <- correlation_table %>%
  pivot_wider(
    names_from = c(Period, Method),
    values_from = Correlation
  ) %>%
  rename(
    `Early Pearson (r)` = Early_pearson,
    `Early Spearman (ρ)` = Early_spearman,
    `Late Pearson (r)` = Late_pearson,
    `Late Spearman (ρ)` = Late_spearman
  )

# Display table
kable(
  correlation_table,
  digits = 3,
  caption = "Pearson and Spearman Correlations with Marital Status"
) %>%
  kable_styling(
    bootstrap_options = c("striped", "hover", "condensed"),
    full_width = FALSE,
    position = "center"
  )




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



###################
##### Graphs  #####
###################

# DT

early_long <- early_result_dt %>%
  select(-num_langs) %>%
  pivot_longer(
    cols = everything(),
    names_to = "feature",
    values_to = "importance"
  ) %>%
  mutate(period = "2002-2004")

late_long <- late_result_dt %>%
  select(-num_langs) %>%
  pivot_longer(
    cols = everything(),
    names_to = "feature",
    values_to = "importance"
  ) %>%
  mutate(period = "2022-2024")

combined_dt <- bind_rows(early_long, late_long)

ggplot(combined_dt,
       aes(x = feature,
           y = importance,
           fill = period)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    alpha = 0.7,
    na.rm = TRUE
  ) +
  labs(
    title = "2002-2004 vs. 2022-2024 Bootstrapped Decision Tree Feature Importance",
    x = "Feature",
    y = "Bootstrapped Feature Importance",
    fill = "Period"
  ) +
  scale_x_discrete(labels = c(
    "conincs" = "Income",
    "wrkstat" = "Work Status",
    "avg_temp" = "Region Temperature",
    "educations" = "Education",
    "happy" = "Happy",
    "polviews" = "Political Views",
    "races" = "Races",
    "sexes" = "Sexes"
  )) +
  scale_fill_manual(
    values = c(
      "2002-2004" = "hotpink",
      "2022-2024" = "gold"
    )
  ) +
  theme_minimal() +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 1)) +
  theme(
    panel.background = element_rect(fill = "salmon1", color = "black"),
    plot.background = element_rect(fill = "lightgreen")
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "top"
  )


# LM

early_lm_long <- early_result_lm %>%
  pivot_longer(
    cols = everything(),
    names_to = "feature",
    values_to = "importance"
  ) %>%
  mutate(period = "2002-2004")

late_lm_long <- late_result_lm %>%
  pivot_longer(
    cols = everything(),
    names_to = "feature",
    values_to = "importance"
  ) %>%
  mutate(period = "2022-2024")

combined_lm_dt <- bind_rows(
  early_lm_long,
  late_lm_long
)

ggplot(combined_lm_dt,
       aes(x = feature,
           y = importance,
           fill = period)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    alpha = 0.7,
    na.rm = TRUE
  ) +
  labs(
    title = "2002-2004 vs. 2022-2024 Feature Importance (Linear Regression Models)",
    x = "Feature",
    y = "Bootstrapped Feature Importance",
    fill = "Period"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "top"
  )


#############
#############
#############



library(tidyverse)
library(nnet)
library(purrr)

# 1. Prepare data
sim_data <- early_data %>%
  select(marital, race, sex, region, polviews) %>%
  drop_na() %>%
  mutate(across(everything(), as.factor))

# 2. Fit multinomial model
model <- multinom(
  marital ~ race * sex +
    region +
    polviews,
  data = sim_data,
  trace = FALSE
)

# 3. Create scenarios: one variable at a time

variables <- c("polviews", "sex", "race", "region")

scenarios <- map_dfr(variables, function(var) {
  
  # Start with the reference/most common categories
  reference <- sim_data %>%
    summarise(across(everything(), ~ names(which.max(table(.)))))
  
  # Repeat reference profile for each level of the variable
  result <- reference[rep(1, nlevels(sim_data[[var]])), ]
  
  result[[var]] <- factor(
    levels(sim_data[[var]]),
    levels = levels(sim_data[[var]])
  )
  
  result %>%
    mutate(
      variable = var,
      category = as.character(.data[[var]])
    )
})

# 4. Calculate predicted probabilities
predicted_probs <- predict(
  model,
  newdata = scenarios %>% select(-variable, -category),
  type = "probs"
)

predicted_probs <- as.data.frame(predicted_probs)

# 5. Monte Carlo simulation
set.seed(123)

n_sim <- 100
n_sample <- 100

mc_results <- map_dfr(seq_len(n_sim), function(i) {
  
  map_dfr(seq_len(nrow(scenarios)), function(j) {
    
    probs <- as.numeric(predicted_probs[j, ])
    
    simulated_status <- sample(
      colnames(predicted_probs),
      size = n_sample,
      replace = TRUE,
      prob = probs
    )
    
    tibble(
      variable = scenarios$variable[j],
      category = scenarios$category[j],
      marital = simulated_status
    ) %>%
      count(variable, category, marital) %>%
      mutate(
        proportion = n / n_sample,
        iteration = i
      )
  })
})

# 6. Summarize expectations and uncertainty
mc_summary <- mc_results %>%
  group_by(variable, category, marital) %>%
  summarise(
    expected_proportion = mean(proportion),
    lower_95 = quantile(proportion, 0.025),
    upper_95 = quantile(proportion, 0.975),
    .groups = "drop"
  )

# 7. Print results
print(mc_summary)

library(gt)

mc_summary %>%
  arrange(variable, category, marital) %>%
  gt(groupname_col = "variable") %>%
  tab_header(
    title = "Predicted Marital Status",
    subtitle = "Monte Carlo Simulation Results"
  ) %>%
  cols_label(
    category = "Category",
    marital = "Marital Status",
    expected_proportion = "Expected Proportion",
    lower_95 = "Lower 95% CI",
    upper_95 = "Upper 95% CI"
  ) %>%
  fmt_percent(
    columns = c(expected_proportion, lower_95, upper_95),
    decimals = 1
  ) %>%
  tab_options(
    row_group.font.weight = "bold",
    table.font.size = 12
  )


library(dplyr)
library(gt)

# Political views
table_polviews <- mc_summary %>%
  filter(variable == "polviews") %>%
  select(category, marital, expected_proportion, lower_95, upper_95) %>%
  gt() %>%
  tab_header(title = "Marital Status by Political Views") %>%
  cols_label(
    category = "Political Views",
    marital = "Marital Status",
    expected_proportion = "Expected %",
    lower_95 = "Lower 95% CI",
    upper_95 = "Upper 95% CI"
  ) %>%
  fmt_percent(columns = c(expected_proportion, lower_95, upper_95), decimals = 1)

# Race
table_race <- mc_summary %>%
  filter(variable == "race") %>%
  select(category, marital, expected_proportion, lower_95, upper_95) %>%
  gt() %>%
  tab_header(title = "Marital Status by Race") %>%
  cols_label(
    category = "Race",
    marital = "Marital Status",
    expected_proportion = "Expected %",
    lower_95 = "Lower 95% CI",
    upper_95 = "Upper 95% CI"
  ) %>%
  fmt_percent(columns = c(expected_proportion, lower_95, upper_95), decimals = 1)

# Sex
table_sex <- mc_summary %>%
  filter(variable == "sex") %>%
  select(category, marital, expected_proportion, lower_95, upper_95) %>%
  gt() %>%
  tab_header(title = "Marital Status by Sex") %>%
  cols_label(
    category = "Sex",
    marital = "Marital Status",
    expected_proportion = "Expected %",
    lower_95 = "Lower 95% CI",
    upper_95 = "Upper 95% CI"
  ) %>%
  fmt_percent(columns = c(expected_proportion, lower_95, upper_95), decimals = 1)

# Region
table_region <- mc_summary %>%
  filter(variable == "region") %>%
  select(category, marital, expected_proportion, lower_95, upper_95) %>%
  gt() %>%
  tab_header(title = "Marital Status by Region") %>%
  cols_label(
    category = "Region",
    marital = "Marital Status",
    expected_proportion = "Expected %",
    lower_95 = "Lower 95% CI",
    upper_95 = "Upper 95% CI"
  ) %>%
  fmt_percent(columns = c(expected_proportion, lower_95, upper_95), decimals = 1)

# Display tables
table_polviews
table_race
table_sex
table_region

