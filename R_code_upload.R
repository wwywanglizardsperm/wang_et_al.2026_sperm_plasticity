####################################################3
##LT50###################################
library(ggplot2)

library(drc)
# Read the data

df <- read.csv( )

dataall <- df

# Sort by liz and then by temp
dataall <- dataall[order(dataall$liz, dataall$temp), ]  

# Compute maximum motility for each lizard
max_motility <- aggregate(motility ~ liz, dataall, max)

# Merge the maximum motility with the main dataset
dataall <- merge(dataall, max_motility, by = "liz")

# Adjust the motility values as a fraction of the maximum
dataall$adjusted_motility_percentage <- (dataall$motility.x / dataall$motility.y) * 100


data <- dataall


# Convert adjusted_motility_percentage to adjusted_mortality_percentage
data$adjusted_mortality_percentage <- 100 - data$adjusted_motility_percentage

# Create a data frame to store results
lt50_results <- data.frame(liz = unique(data$liz), lt50 = numeric(length(unique(data$liz))), std_error = numeric(length(unique(data$liz))))

# Calculate LT50 for each lizard using drm
for (i in unique(data$liz)) {
  pop_data <- subset(data, liz == i)
  
  # Check for NAs
  if (any(is.na(pop_data$adjusted_mortality_percentage)) || any(is.na(pop_data$temp))) {
    print(paste("Warning: NA values detected for liz", i))
    next
  }
  
  # Check if there are multiple unique temperature values for the current liz group
  if (length(unique(pop_data$temp)) <= 1) {
    print(paste("Skipping liz value:", i, "due to insufficient unique temperature values."))
    next
  }
  
  # Fit dose-response model and calculate LT50
  fit <- drm(adjusted_mortality_percentage ~ temp, data = pop_data, fct = LL.4())
  lt50 <- as.numeric(coef(fit)["e:(Intercept)"])
  lt50_se <- as.numeric(summary(fit)$coefficients["e:(Intercept)", "Std. Error"])
  
  matching_row <- which(lt50_results$liz == i)
  if (length(matching_row) == 1) {
    lt50_results[matching_row, "lt50"] <- lt50
    lt50_results[matching_row, "std_error"] <- lt50_se
  } else {
    print(paste("Issue with liz value:", i))
  }
}

# Write results to a CSV file
write.csv(lt50_results, "lt50_weekXXcsv", row.names = FALSE)




######################################################
#mixed effect model
#####################################################



# read data
df <- read.csv("final_data.csv")

# clean + format
df <- df %>%
  mutate(
    liz = as.factor(liz),
    treatment = factor(treatment, levels = c("cool", "warm")),
    week = as.factor(week)
  )

# ---------------------------
# STEP 1: get baseline (week 1)
# ---------------------------
baseline <- df %>%
  filter(week == "1") %>%
  select(liz, lt50_baseline = lt50)

# ---------------------------
# STEP 2: calculate ΔLT50
# ---------------------------
df_delta <- df %>%
  left_join(baseline, by = "liz") %>%
  filter(week != "1") %>%
  mutate(
    Delta_LT50 = lt50 - lt50_baseline
  )

# ---------------------------
# STEP 3: model
# ---------------------------
model_LT50 <- lmer(Delta_LT50 ~ treatment * week + (1 | liz), data = df_delta)

summary(model_LT50)
anova(model_LT50)

# ---------------------------
# STEP 4: post hoc
# ---------------------------
emmeans(model_LT50, pairwise ~ treatment | week)

# ---------------------------
# STEP 5: quick diagnostics
# ---------------------------
plot(model_LT50)
qqnorm(resid(model_LT50))
qqline(resid(model_LT50))

# ---------------------------
# STEP 6: plot (publication-style base)
# ---------------------------
df_summary <- df_delta %>%
  group_by(treatment, week) %>%
  summarise(
    mean = mean(Delta_LT50, na.rm = TRUE),
    se = sd(Delta_LT50, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

ggplot(df_summary, aes(x = week, y = mean, group = treatment)) +
  geom_line() +
  geom_point() +
  geom_errorbar(aes(ymin = mean - se, ymax = mean + se), width = 0.2) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  labs(
    x = "Week",
    y = expression(Delta~"LT50"),
    title = "Change in sperm heat tolerance over time"
  ) +
  theme_classic()




df_delta %>%
  filter(week == "9") %>%
  group_by(treatment) %>%
  summarise(
    mean_delta = mean(Delta_LT50, na.rm = TRUE),
    sd = sd(Delta_LT50, na.rm = TRUE),
    n = sum(!is.na(Delta_LT50)),
    se = sd / sqrt(n)
  )



df %>%
  filter(week == "1") %>%
  group_by(treatment) %>%
  summarise(
    mean = mean(lt50, na.rm = TRUE),
    se = sd(lt50, na.rm = TRUE) / sqrt(n())
  )





library(dplyr)
library(lme4)
library(lmerTest)
library(emmeans)

df <- read.csv("final_data_only_week1_9_no_week5.csv")

df <- df %>%
  mutate(
    liz = as.factor(liz),
    treatment = factor(treatment, levels = c("cool", "warm")),
    week = as.factor(week)
  )

# baseline for motility
baseline_mot <- df %>%
  filter(week == "1") %>%
  select(liz, motility_baseline = motility)

# delta motility
df_mot <- df %>%
  left_join(baseline_mot, by = "liz") %>%
  filter(week != "1") %>%
  mutate(
    week = factor(week, levels = c("3","7", "9")),
    Delta_motility = motility - motility_baseline
  )

# model
model_motility <- lmer(Delta_motility ~ treatment * week + (1 | liz), data = df_mot)

summary(model_motility)
anova(model_motility)
emmeans(model_motility, pairwise ~ treatment | week)

# diagnostics
plot(model_motility)
qqnorm(resid(model_motility))
qqline(resid(model_motility))





df_mot %>%
  filter(week == "9") %>%
  group_by(treatment) %>%
  summarise(
    mean_delta = mean(Delta_motility, na.rm = TRUE),
    sd = sd(Delta_motility, na.rm = TRUE),
    n = sum(!is.na(Delta_motility)),
    se = sd / sqrt(n)
  )





#-------------------------------------------------------------------------------------------#
########## Sperm count

model_count_raw <- lmer(Delta_count ~ treatment * week + (1 | liz), data = df_count_raw)

plot(model_count_raw)
qqnorm(resid(model_count_raw))
qqline(resid(model_count_raw))





library(dplyr)
library(lme4)
library(lmerTest)

# read data
df <- read.csv("final_data_only_week1_9.csv")

# clean
df <- df %>%
  mutate(
    liz = as.factor(liz),
    treatment = factor(treatment, levels = c("cool", "warm")),
    week = as.factor(week)
  )

# ---------------------------
# STEP 1: baseline (week 1)
# ---------------------------
baseline_count <- df %>%
  filter(week == "1") %>%
  select(liz, count_baseline = sperm_count)

# ---------------------------
# STEP 2: calculate Δ count
# ---------------------------
df_count_raw <- df %>%
  left_join(baseline_count, by = "liz") %>%
  filter(week != "1") %>%
  mutate(
    week = factor(week, levels = c("3", "5", "7", "9")),
    Delta_count = sperm_count - count_baseline
  )

# ---------------------------
# STEP 3: model
# ---------------------------
model_count_raw <- lmer(Delta_count ~ treatment * week + (1 | liz), data = df_count_raw)

summary(model_count_raw)
anova(model_count_raw)

# ---------------------------
# STEP 4: diagnostics
# ---------------------------
plot(model_count_raw)
qqnorm(resid(model_count_raw))
qqline(resid(model_count_raw))




summary(model_count_raw)




df_count_raw %>%
  filter(week == "9") %>%
  group_by(treatment) %>%
  summarise(
    mean_delta = mean(Delta_count, na.rm = TRUE),
    sd = sd(Delta_count, na.rm = TRUE),
    n = sum(!is.na(Delta_count)),
    se = sd / sqrt(n)
  )