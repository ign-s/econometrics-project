
install.packages(setdiff(c("tidyverse","janitor","here","skimr","dplyr","DescTools","broom","sandwich","lmtest","modelsummary","car"), rownames(installed.packages())))

library(dplyr)
library(tidyverse)
library(janitor)
library(here)
library(skimr)
library(DescTools)

#CLEANING

df_raw <- readr::read_csv(here::here("/Users/ignasvaitekonis/Downloads", "fertility.csv"))
df <- df_raw

df <- janitor::clean_names(df_raw)
df <- df %>%
  mutate(across(where(is.character), ~ trimws(.x))) %>%
  mutate(
    area        = as.factor(area),
    religion    = as.factor(religion),
  ) %>%
  mutate(agefbrth = ifelse(agefbrth == -99, NA, agefbrth))

df <- df %>%
  mutate(
    meth_num = case_when(
      meth_status == "no"          ~ 0,
      meth_status == "know"        ~ 1,
      meth_status == "know&use"    ~ 2,
      TRUE ~ NA_real_
    )
  )

fix_year <- function(y2) ifelse(as.integer(y2) >= 50, 1900 + as.integer(y2), 2000 + as.integer(y2))
parse_mm_yy <- function(x) {
x <- as.character(x)
m <- as.integer(stringr::str_extract(x, "^[0-9]+"))
y <- as.integer(stringr::str_extract(x, "(?<=_)[0-9]+"))
    lubridate::make_date(year = fix_year(y), month = m, day = 1)
}

df <- df %>%
  mutate(
    appliance_count = case_when(
      is.na(appliance) ~ NA_integer_,  
      TRUE ~ stringr::str_count(appliance, "&") + 1  
    )
  )
df <- df %>% dplyr::filter(is.na(ceb) | ceb != 50)
winsorize_vec <- function(x, p = 0.01) {
  
  lo <- quantile(x, p,    na.rm = TRUE, type = 7)
  hi <- quantile(x, 1 - p, na.rm = TRUE, type = 7)
  x[x < lo] <- lo
  x[x > hi] <- hi
  x
}
df <- df %>%
  mutate(
    ceb_w     = winsorize_vec(ceb,       0.01),
    children_w = winsorize_vec(children,  0.01),
    educ_w     = winsorize_vec(educ,      0.01),
    heduc_w    = winsorize_vec(heduc,     0.01),
    idlnchld_w = winsorize_vec(idlnchld,  0.01),
    agefbrth_w = winsorize_vec(agefbrth,  0.01),
    agefm_w = winsorize_vec(agefm,  0.01),
    hair_length_w = winsorize_vec(hair_length, 0.01),
    shoe_size_w   = winsorize_vec(shoe_size,   0.01)
    )
df <- df %>%
  mutate(
    ceb_w = round(ceb_w),
    agefm_w = round(agefm_w)
  )

summary(df[c("ceb","ceb_w","children","children_w","educ","educ_w","idlnchld","idlnchld_w","agefbrth","agefbrth_w","agefm","agefm_w")])
#Q1

library(broom)
library(sandwich)
library(lmtest)
library(modelsummary)


y_main   <- "ceb_w"
edu_vars  <- c("educ_w", "heduc_w")
pers_vars <- c("idlnchld_w", "meth_num")
ctrl_vars <- c("age", "agefm_w", "agefbrth_w", "area", "religion", "appliance_count")


f_edu  <- as.formula(paste(y_main, "~", paste(c(edu_vars, ctrl_vars), collapse = " + ")))
f_pers <- as.formula(paste(y_main, "~", paste(c(pers_vars, ctrl_vars), collapse = " + ")))
f_both <- as.formula(paste(y_main, "~", paste(c(edu_vars, pers_vars, ctrl_vars), collapse = " + ")))

m_edu  <- lm(f_edu,  data = df, na.action = na.omit)
m_pers <- lm(f_pers, data = df, na.action = na.omit)
m_both <- lm(f_both, data = df, na.action = na.omit)

vc_edu  <- vcovHC(m_edu,  type = "HC3")
vc_pers <- vcovHC(m_pers, type = "HC3")
vc_both <- vcovHC(m_both, type = "HC3")

cat("\n--- Education strategy only ---\n")
print(coeftest(m_edu, vcov. = vc_edu))

cat("\n--- Persuasion strategy only ---\n")
print(coeftest(m_pers, vcov. = vc_pers))

cat("\n--- Both strategies together ---\n")
print(coeftest(m_both, vcov. = vc_both))

modelsummary(
  list("Education only" = m_edu,
       "Persuasion only" = m_pers,
       "Both strategies" = m_both),
  vcov = list(vc_edu, vc_pers, vc_both),
  statistic = "({std.error})",
  stars = TRUE,
  gof_omit = "IC|F|RMSE"
)

 #Q2
coeftest(m_pers, vcov. = vc_pers)
confint_coefs2 <- coefci(m_pers, vcov. = vc_pers, level = 0.95)
print(confint_coefs2)

coeftest(m_edu, vcov. = vc_edu)
confint_coefs1 <- coefci(m_edu, vcov. = vc_edu, level = 0.95)
print(confint_coefs1)

coeftest(m_both, vcov. = vc_both)
confint_coefs <- coefci(m_both, vcov. = vc_both, level = 0.95)
print(confint_coefs)

confint_tbl <- as_tibble(confint_coefs, rownames = "term")
View(confint_tbl, title = "Robust Confidence Intervals for m_both")

modelsummary(
  list("Education only" = m_edu,
       "Persuasion only" = m_pers,
       "Both strategies" = m_both),
  vcov = list(vc_edu, vc_pers, vc_both),
  statistic = "conf.int",     # show confidence intervals instead of SEs
  conf_level = 0.95,
  stars = TRUE,
  gof_omit = "IC|F|RMSE"
)

#Q3

f_both <- formula(m_both)

m_both_pois  <- glm(update(f_both, ceb_w ~ .), data = df, family = poisson(link = "log"), na.action = na.omit)
vc_both_pois <- vcovHC(m_both_pois, type = "HC3")
print(coeftest(m_both_pois, vcov. = vc_both_pois))

m_both_orig  <- lm(update(f_both, ceb ~ .), data = df, na.action = na.omit)
vc_both_orig <- vcovHC(m_both_orig, type = "HC3")
print(coeftest(m_both_orig, vcov. = vc_both_orig))

f_no_area <- update(f_both, . ~ . - area)
df_urban <- droplevels(filter(df, area == "urban"))
df_rural <- droplevels(filter(df, area == "rural"))

m_both_urban <- lm(f_no_area, data = df_urban, na.action = na.omit)
m_both_rural <- lm(f_no_area, data = df_rural, na.action = na.omit)
vc_urban <- vcovHC(m_both_urban, type = "HC3")
vc_rural <- vcovHC(m_both_rural, type = "HC3")
print(coeftest(m_both_urban, vcov. = vc_urban))
print(coeftest(m_both_rural, vcov. = vc_rural))

modelsummary(
  list(
    "OLS (Both strategies)"   = m_both,
    "Poisson (Both strategies)" = m_both_pois,
    "Original CEB (OLS)"      = m_both_orig,
    "Urban only (OLS)"        = m_both_urban,
    "Rural only (OLS)"        = m_both_rural
  ),
  vcov = list(vc_both, vc_both_pois, vc_both_orig, vc_urban, vc_rural),
  statistic = "({std.error})",
  stars = TRUE,
  gof_omit = "IC|F|RMSE"

)
#Q4

library(car)

linearHypothesis(m_both,
                 c("educ_w = heduc_w"),
                 vcov = vc_both,
                 test = "F")

#Q5

base_vars <- c("educ_w", "heduc_w", "idlnchld_w", "meth_num",
               "age", "agefm_w", "agefbrth_w", "area", "religion", "appliance_count")

f_area_int <- as.formula(
  paste("ceb_w ~", paste(base_vars, collapse = " + "),
        "+ (educ_w + heduc_w + idlnchld_w + meth_num):area")
)

m_area_int <- lm(f_area_int, data = df, na.action = na.omit)
vc_area_int <- vcovHC(m_area_int, type = "HC3")
print(coeftest(m_area_int, vcov. = vc_area_int))

linearHypothesis(m_area_int,
                 c("educ_w:areaurban = 0",
                   "heduc_w:areaurban = 0",
                   "idlnchld_w:areaurban = 0",
                   "meth_num:areaurban = 0"),
                 vcov = vc_area_int,
                 test = "F")

f_relig_int <- as.formula(
  paste("ceb_w ~", paste(base_vars, collapse = " + "),
        "+ (educ_w + heduc_w + idlnchld_w + meth_num):religion")
)

m_relig_int <- lm(f_relig_int, data = df, na.action = na.omit)
vc_relig_int <- vcovHC(m_relig_int, type = "HC3")
print(coeftest(m_relig_int, vcov. = vc_relig_int))

rel_int_terms <- grep(":(religion)", names(coef(m_relig_int)), value = TRUE)

linearHypothesis(m_relig_int,
                 rel_int_terms,
                 vcov = vc_relig_int,
                 test = "F")

modelsummary(
  list(
    "Interactions with Area"    = m_area_int,
    "Interactions with Religion" = m_relig_int
  ),
  vcov = list(vc_area_int, vc_relig_int),
  statistic = "({std.error})",
  stars = TRUE,
  gof_omit = "IC|F|RMSE"
)

#Q6

m_hair_naive <- lm(ceb_w ~ hair_length_w, data = df, na.action = na.omit)
vc_hair_naive <- vcovHC(m_hair_naive, type = "HC3")

f_both_hair <- update(f_both, . ~ . + hair_length_w)
m_hair_ctrl <- lm(f_both_hair, data = df, na.action = na.omit)
vc_hair_ctrl <- vcovHC(m_hair_ctrl, type = "HC3")

f_both_shoe <- update(f_both, . ~ . + shoe_size_w)
m_placebo <- lm(f_both_shoe, data = df, na.action = na.omit)
vc_placebo <- vcovHC(m_placebo, type = "HC3")

cat("\n--- Q6: Naive (hair only) ---\n");        print(coeftest(m_hair_naive, vcov. = vc_hair_naive))
cat("\n--- Q6: Hair + full controls ---\n");    print(coeftest(m_hair_ctrl,  vcov. = vc_hair_ctrl))
cat("\n--- Q6: PLACEBO (shoe size + controls) ---\n"); print(coeftest(m_placebo, vcov. = vc_placebo))

modelsummary(
 list(
    "Naive: Hair only"    = m_hair_naive,
    "Hair + controls"     = m_hair_ctrl,
    "Placebo: Shoe size"  = m_placebo
  ),
  vcov = list(vc_hair_naive, vc_hair_ctrl, vc_placebo),
  statistic = "({std.error})",
  stars = TRUE,
  gof_omit = "IC|F|RMSE"
)



 #Test
num_vars <- c("age","educ_w","heduc_w","ceb_w","agefm_w","children_w","idlnchld_w","agefbrth_w","hair_length","shoe_size")
summary(df[num_vars])
sapply(df[num_vars], function(x) any(x %in% c(-99, 99, 999), na.rm = TRUE))

