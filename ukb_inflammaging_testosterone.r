#####################################################################

## Setting up the computing environment 

#####################################################################
system("pip install pandas==1.3.5")
system("pip install dxpy --upgrade")

install.packages(c("dplyr", "mediation", "stargazer", "broom", "DescTools", "jtools", "ggpubr")) 

library(dplyr)
library(mediation)
library(stargazer)
library(broom)
library(jtools)
library(ggpubr)

#####################################################################

## Gathering/merging the data 

#####################################################################
projectid <- "project-XXXXXXXXXXXXXXXXXXXXXXXX"
rid <- "record-XXXXXXXXXXXXXXXXXXXXXXXX"
# Assign joint dataset project-id:record-id
dataset <- glue::glue("{projectid}:{rid}")

cmd <- glue::glue("dx extract_dataset {dataset} -ddd")

cmd

system(cmd)

codings_file <- list.files(pattern="*.codings.csv")
codings_df <- read_csv(codings_file, show_col_types = FALSE)
head(codings_df)

entity_dict_file <- system("ls *.entity_dictionary.csv", intern=TRUE)
entity_dict_df <- read_csv(entity_dict_file, show_col_types = FALSE)
head(entity_dict_df)

data_dict_file <- list.files(pattern="*.data_dictionary.csv")
data_dict_df <- read_csv(data_dict_file, show_col_types = FALSE)
data_dict_df <- data_dict_df 

data_dict_df <- mutate(data_dict_df, ent_field = glue::glue("{entity}.{name}"))

filtered_dict <- data_dict_df %>%
  filter(
    grepl("GDF15", title) | 
      grepl("IL1B", title) | 
      grepl("TNF;Tumor", title) | 
      grepl("IL6;I", title) | 
      grepl("TNFRSF1A", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("instance_0", entity))

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o olink.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

olink <- read_csv("olink.csv", show_col_types = FALSE)
colnames(olink) <- c("pid", "gdf150", "il1b0", "il60", 
                     "tnfa0", "tnfr10")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Age at recruitment", title) | 
      grepl("Age when attended assessment centre", title) | 
      grepl("Sex", title) | 
      grepl("Townsend", title)
  ) %>%
  arrange(title) 
filtered_dict <- filtered_dict[c(1,7,18),]

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o demo.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

demo <- read_csv("demo.csv", show_col_types = FALSE)
colnames(demo) <- c("pid", "age0", "sex", "ses")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Cancer diagnosed", title) | 
      grepl("Diabetes diagnosed", title) | 
      grepl("Vascular/heart problems", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

field_list <- filtered_dict %>%
  pull(ent_field)

#field_list <- field_list[200:210]
field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o health.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

health <- read_csv("health.csv", show_col_types = FALSE)
colnames(health) <- c("pid",
                      "cancer0", "diabetes0", "heart0")

d <- merge(demo, health, by = "pid")
d <- merge(d, olink, by = "pid")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Testosterone", title) | 
      grepl("SHBG", title) | 
      grepl("Albumin", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("biochemistry", folder_path) & 
                          !is.na(units))

filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o biochemistry.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

biochemistry <- read_csv("biochemistry.csv", show_col_types = FALSE)
colnames(biochemistry) <- c("pid", filtered_dict$title)

d <- merge(d, biochemistry, by = "pid")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("BMI", title)
  ) %>%
  arrange(title) 

filtered_dict <- filtered_dict[1,]

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o bodycomp.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

bodycomp <- read_csv("bodycomp.csv", show_col_types = FALSE)
colnames(bodycomp) <- c("pid", filtered_dict$title)

d <- merge(d, bodycomp, by = "pid")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Diagnoses - main ICD10", title) |
      grepl("cause of death", title) | 
      grepl("Date of death", title) | 
      grepl("Date lost", title)
  ) %>%
  arrange(title) 
filtered_dict <- filtered_dict[c(2:3,7:9),]

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o death.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

death <- read_csv("death.csv", show_col_types = FALSE)
colnames(death) <- c("pid", "datelost", "datedeath", "mainicd10", "primary_death_cause0",
                     "primary_death_cause1")

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Type of cancer: ICD10", title) | 
      grepl("Cancer code, self-reported", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o cancer.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

cancer <- read_csv("cancer.csv", show_col_types = FALSE)
colnames(cancer) <- c("pid", filtered_dict$title)

d <- merge(d, cancer, by = "pid")

# 1060 1061 1062 code for non-melanoma skin cancer 

d$cancertype <- ifelse(is.na(d$`Cancer code, self-reported | Instance 0 | Array 0`), 0, d$`Cancer code, self-reported | Instance 0 | Array 0`)

d$nonmelskin <- ifelse(d$cancertype == 1060 | d$cancertype == 1061 | d$cancertype == 1062, 1, 0)

filtered_dict <- data_dict_df %>%
  filter(
    grepl("Date of attending", title)
  ) %>%
  arrange(title) 

filtered_dict <- filter(filtered_dict, grepl("Instance 0", title))

field_list <- filtered_dict %>%
  pull(ent_field)

field_list <- paste(field_list, collapse = ",")
field_list <- paste0("participant.eid,", field_list)
field_list

cohort_template <- "dx extract_dataset {dataset} --fields {field_list} -o date.csv"
cmd <- glue::glue(cohort_template)

cmd

system(cmd)

date <- read_csv("date.csv", show_col_types = FALSE)
colnames(date) <- c("pid", filtered_dict$title)

d <- merge(d, date, by = "pid")

d$time0 <- as.numeric(d$`Date of attending assessment centre | Instance 0`)

lost <- death[!is.na(death$datelost),"pid"]
hospital <- death[!is.na(death$mainicd10),"pid"]
died <- death[!is.na(death$primary_death_cause0) | !is.na(death$primary_death_cause1),"pid"]

cancerdeath <- death[grepl("C",death$primary_death_cause0),"pid"]
cvddeath <- death[grepl("I",death$primary_death_cause0),"pid"]
prostcancerdeath <- death[grepl("C61",death$primary_death_cause0),"pid"]

infectiondeath <- death[grepl("U071",death$primary_death_cause0) | 
                          grepl("J09",death$primary_death_cause0) | 
                          grepl("J10",death$primary_death_cause0) | 
                          grepl("J11",death$primary_death_cause0) | 
                          grepl("J12",death$primary_death_cause0) | 
                          grepl("J13",death$primary_death_cause0) | 
                          grepl("J15",death$primary_death_cause0) | 
                          grepl("J18",death$primary_death_cause0),"pid"]

d$lost <- ifelse(d$pid %in% lost$pid, 1, 0)
d$hospital <- ifelse(d$pid %in% hospital$pid, 1, 0)
d$died <- ifelse(d$pid %in% died$pid, 1, 0)
d$cancerdeath <- ifelse(d$pid %in% cancerdeath$pid, 1, 0)
d$cvddeath <- ifelse(d$pid %in% cvddeath$pid, 1, 0)
d$prostcancerdeath <- ifelse(d$pid %in% prostcancerdeath$pid, 1, 0)
d$nonprostcancerdeath <- ifelse(d$cancerdeath == 1 & d$prostcancerdeat == 0, 1, 0)
d$infectiondeath <- ifelse(d$pid %in% infectiondeath$pid, 1, 0)

d$shbg0 <- d$`SHBG | Instance 0`
d$albumin0 <- d$`Albumin | Instance 0`
d$t0 <- d$`Testosterone | Instance 0`

d$bmi <- d$`Body mass index (BMI) | Instance 0`

d$diabetes0 <- ifelse(d$diabetes0 < 0, NA, d$diabetes0)
d$cancer0 <- ifelse(d$cancer0 < 0, NA, d$cancer0)

# for heart coding 
# 1	Heart attack
# 2	Angina
# 3	Stroke
# 4	High blood pressure
# -7	None of the above
# -3	Prefer not to answer
d$heart0 <- ifelse(grepl("-3", d$heart0), NA, ifelse(grepl("-7", d$heart0), 0, 1))

d <- filter(d, lost == 0)

m <- filter(d, sex == 1)

#  function from: 
#    https://labrtorian.com/2017/08/07/determine-the-cv-of-a-calculated-lab-reportable-bioavailable-testosterone/
cbat <- function(TT, SHBG, ALB = 43){
  # Constants
  Kalb <- 3.6*10^4
  Kshbg <- 10^9
  
  # Calculate intermediate values
  N <- 1 + Kalb*ALB/69000
  a <- N*Kshbg
  b <- N + Kshbg*(SHBG - TT)/10^9
  c <- -TT/10^9
  
  # Calculate free testosterone (FT)
  FT <- (-b + sqrt(b^2 - 4*a*c))/(2*a)*10^9
  
  # Calculate bioavailable testosterone (cbat)
  cbat <- N*FT
  
  return(list(free.T = FT, cbat = cbat))
}

tcalc <- cbat(m$t0, m$shbg0, m$albumin0)

m$freet <- tcalc$free.T # in nmol/L
m$bioat <- tcalc$cbat # in nmol/L

m <- m[,c("pid", "age0", "heart0", "diabetes0", "cancer0", "bmi", "nonmelskin",
          "freet", "bioat", "il1b0", "il60", "tnfa0", "tnfr10", "gdf150", "died", "cancerdeath", 
          "cvddeath", "prostcancerdeath", "nonprostcancerdeath", "adrddeath", "diabetesdeath", 
          "infectiondeath", "t0", "shbg0", "albumin0", "time0")]
m <- na.omit(m)

m$freet <- as.numeric(scale(m$freet))
m$bioat <- as.numeric(scale(m$bioat))
m$t0 <- as.numeric(scale(m$t0))

d$gdf150 <- as.numeric(scale(d$gdf150))
d$il1b0 <- as.numeric(scale(d$il1b0))
d$il60 <- as.numeric(scale(d$il60))
d$tnfa0 <- as.numeric(scale(d$tnfa0))
d$tnfr10 <- as.numeric(scale(d$tnfr10))

m$lowfreet <- ifelse(m$freet < quantile(m$freet, na.rm = T, .33), 1, 0)
m$highfreet <- ifelse(m$freet > quantile(m$freet, na.rm = T, .66), 1, 0)

m$lowbioat <- ifelse(m$bioat < quantile(m$bioat, na.rm = T, .33), 1, 0)
m$highbioat <- ifelse(m$bioat > quantile(m$bioat, na.rm = T, .66), 1, 0)

m$cancer0 <- ifelse(m$nonmelskin == 1, 0, m$cancer0)

m$infectionorcancerdeath <- ifelse(m$infectiondeath == 1 | m$cancerdeath == 1, 1, 0)

m$time0 <- m$time0/365

#####################################################################

## Models predicting Free and Bioavailable T

#####################################################################
m1 <- lm(freet ~ 
           age0 + heart0 + diabetes0 + cancer0 + bmi,
         data = m)
m2 <- lm(freet ~ 
           age0 + heart0 + diabetes0 + cancer0 + bmi + 
           il1b0 + il60 + tnfa0 + tnfr10,
         data = m)
m3 <- lm(freet ~ 
           age0 + heart0 + diabetes0 + cancer0 + bmi + 
           il1b0 + il60 + tnfa0 + tnfr10 + gdf150,
         data = m)
m4 <- lm(bioat ~ 
           age0 + heart0 + diabetes0 + cancer0 + bmi,
         data = m)
m5 <- lm(bioat ~ 
           age0 + heart0 + diabetes0 + cancer0 + bmi + 
           il1b0 + il60 + tnfa0 + tnfr10,
         data = m)
m6 <- lm(bioat ~ 
           age0 + heart0 + diabetes0 + cancer0 + bmi + 
           il1b0 + il60 + tnfa0 + tnfr10 + gdf150,
         data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.10, 0.05, 0.01), 
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestm_21726.html")



m1 <- lm(il1b0 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m2 <- lm(il60 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m3 <- lm(tnfa0 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m4 <- lm(tnfr10 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m5 <- lm(gdf150 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)

stargazer(m1, m2, m3, m4, m5, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.10, 0.05, 0.01), 
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/covcytm_11325.html")

summary(m$age0)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 40.00   50.00   59.00   57.01   64.00   70.00 
summary(m$heart0)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.0000  0.0000  0.0000  0.3536  1.0000  1.0000 
summary(m$diabetes0)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.0000  0.0000  0.0000  0.07081  0.0000  1.0000 
summary(m$cancer0)
# Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 0.00000 0.00000 0.00000 0.06027 0.00000 1.00000 
summary(m$bmi)
#   Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
# 15.85   25.00   27.26    27.78  30.01   57.04 

sd(m$age0)
# 8.302561

sd(m$bmi)
# 4.137528

#####################################################################

## Models predicting mortality

#####################################################################
m1 <- glm(died ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(died ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestdeath_11325.html")


m1 <- glm(cvddeath ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(cvddeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(cvddeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(cvddeath ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(cvddeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(cvddeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestcvddeath_11325.html")


m1 <- glm(cancerdeath ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(cancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(cancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(cancerdeath ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(cancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(cancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestcancerdeath_11325.html")


m1 <- glm(prostcancerdeath ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(prostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(prostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(prostcancerdeath ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(prostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(prostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestpcancerdeath_11325.html")


m1 <- glm(nonprostcancerdeath ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(nonprostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(nonprostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(nonprostcancerdeath ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(nonprostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(nonprostcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestnonpcancerdeath_11325.html")


m1 <- glm(infectiondeath ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(infectiondeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(infectiondeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(infectiondeath ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(infectiondeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(infectiondeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestinfectiondeath_11325.html")


m1 <- glm(infectionorcancerdeath ~ time0 + age0 + lowfreet + highfreet, 
          family = "binomial", data = m)
m2 <- glm(infectionorcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, 
          family = "binomial", data = m)
m3 <- glm(infectionorcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, 
          family = "binomial", data = m)
m4 <- glm(infectionorcancerdeath ~ time0 + age0 + lowbioat + highbioat, 
          family = "binomial", data = m)
m5 <- glm(infectionorcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, 
          family = "binomial", data = m)
m6 <- glm(infectionorcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, 
          family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, 
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), 
                      exp(coef(m6))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], 
                   summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestinfectionorcancerdeath_11325.html")

#####################################################################

## Figure 2

#####################################################################
apatheme=theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border=element_blank(),
        axis.line=element_line(),
        text=element_text(family='Helvetica'),
        legend.title=element_blank(), 
        axis.text=element_text(size=22),
        axis.title=element_text(size = 22),
        legend.text = element_text(size = 22))


m1 <- glm(died ~ time0 + age0 +  
            lowfreet + highfreet, family = "binomial", data = m)
m2 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowfreet + highfreet, family = "binomial", data = m)
m3 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowfreet + highfreet, family = "binomial", data = m)

tplot1 <- plot_summs(m1, m2, m3, exp = T, 
                     model.names = c("Age\nadjusted",  
                                     "Age, disease, BMI\nadjusted", 
                                     "Age, disease, BMI,  \ninflammation\nadjusted"),
                     coefs = c("Low   \n Free T " = "lowfreet", "High  \n Free T " = "highfreet"), 
                     colors = 'CUD Bright') + 
  apatheme + labs(x = "\n Mortality OR with 95% CI \n ", y = NULL) + 
  scale_y_discrete(expand = expansion(mult = c(0.05, 0.15))) + 
  theme(legend.key.spacing.y = unit(.4, "cm")) + xlim(0.9, 1.5)
tplot1


m4 <- glm(died ~ time0 + age0 +  
            lowbioat + highbioat, family = "binomial", data = m)
m5 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            lowbioat + highbioat, family = "binomial", data = m)
m6 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowbioat + highbioat, family = "binomial", data = m)

tplot2 <- plot_summs(m4, m5, m6, exp = T, 
                     model.names = c("Age\nadjusted",  
                                     "Age, disease, BMI\nadjusted", 
                                     "Age, disease, BMI,  \ninflammation\nadjusted"),
                     coefs = c("Low   \n BioA T " = "lowbioat", "High  \n BioA T " = "highbioat"), 
                     colors = 'CUD Bright') + 
  apatheme + labs(x = "\n Mortality OR with 95% CI \n ", y = NULL) + 
  scale_y_discrete(expand = expansion(mult = c(0.05, 0.15))) + 
  theme(legend.key.spacing.y = unit(.4, "cm")) + xlim(0.9, 1.5)
tplot2


tplots <- ggarrange(tplot1, tplot2,
                    nrow = 2, ncol = 1,
                    labels = c("A", "B"))
tplots


ggsave("/home/rstudio-server/testosteronemortality.png", plot = tplots, dpi = "retina",
       height = 8, width = 10)

#####################################################################

## Figure 3

#####################################################################
m1 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowfreet + highfreet, family = "binomial", data = m)
m2 <- glm(cancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowfreet + highfreet, family = "binomial", data = m)
m3 <- glm(infectiondeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowfreet + highfreet, family = "binomial", data = m)
m4 <- glm(infectionorcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowfreet + highfreet, family = "binomial", data = m)
m5 <- glm(cvddeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowfreet + highfreet, family = "binomial", data = m)

tplot1 <- plot_summs(m1, m2, m3, m4, m5, exp = T, 
                     model.names = c("All causes  ", "Cancer   ", 
                                     "Infection  ", "Infection or cancer    ", 
                                     "Cardiovascular  "),
                     coefs = c("High  \n Free T " = "highfreet"), 
                     position = position_dodge(width = 1.3),
                     colors = 'CUD Bright') + 
  apatheme + labs(x = "\n Mortality OR with 95% CI \n ", y = NULL) + 
  theme(legend.key.spacing.y = unit(.5, "cm")) + 
  scale_y_discrete(expand = expansion(mult = c(0.05, 0.15))) + 
  xlim(0.7, 2) 
tplot1


m1 <- glm(died ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowbioat + highbioat, family = "binomial", data = m)
m2 <- glm(cancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowbioat + highbioat, family = "binomial", data = m)
m3 <- glm(infectiondeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowbioat + highbioat, family = "binomial", data = m)
m4 <- glm(infectionorcancerdeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowbioat + highbioat, family = "binomial", data = m)
m5 <- glm(cvddeath ~ time0 + age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + 
            lowbioat + highbioat, family = "binomial", data = m)

tplot2 <- plot_summs(m1, m2, m3, m4, m5, exp = T, 
                     model.names = c("All causes  ", "Cancer  ", 
                                     "Infection   ", "Infection or cancer    ", 
                                     "Cardiovascular  "),
                     coefs = c("High  \n BioA T " = "highbioat"), 
                     position = position_dodge(width = 1.3),
                     colors = 'CUD Bright') + 
  apatheme + labs(x = "\n Mortality OR with 95% CI \n ", y = NULL) + 
  theme(legend.key.spacing.y = unit(.5, "cm")) + 
  scale_y_discrete(expand = expansion(mult = c(0.05, 0.15))) + 
  xlim(0.7, 2) 
tplot2


tplots <- ggarrange(tplot1, tplot2,
                    nrow = 2, ncol = 1,
                    labels = c("A", "B"))
tplots


ggsave("/home/rstudio-server/testosteronemortalitycauses.png", plot = tplots, dpi = "retina",
       height = 8, width = 10)

#####################################################################

## Mediations 

#####################################################################
# older age --> higher IL-6 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "il60")
summary(medresult)

# high BP or CVD --> higher IL-6 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "heart0", mediator = "il60")
summary(medresult)

# diabetes --> higher IL-6 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "il60")
summary(medresult)

# cancer --> higher IL-6 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "il60")
summary(medresult)

# greater BMI --> higher IL-6 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "bmi", mediator = "il60")
summary(medresult)

# older age --> higher GDF-15 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "gdf150")
summary(medresult)

# high BP or CVD --> higher GDF-15 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "heart0", mediator = "gdf150")
summary(medresult)

# diabetes --> higher GDF-15 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "gdf150")
summary(medresult)

# cancer --> higher GDF-15 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "gdf150")
summary(medresult)

# higher IL-6 --> higher GDF-15 --> lower free T
out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "il60", mediator = "gdf150")
summary(medresult)

# older age --> higher IL-6 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "il60")
summary(medresult)

# diabetes --> higher IL-6 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "il60")
summary(medresult)

# cancer --> higher IL-6 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "il60")
summary(medresult)

# greater BMI --> higher IL-6 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "bmi", mediator = "il60")
summary(medresult)

# older age --> higher TNFR1 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "tnfr10")
summary(medresult)

# diabetes --> higher TNFR1 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "tnfr10")
summary(medresult)

# cancer --> higher TNFR1 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "tnfr10")
summary(medresult)

# greater BMI --> higher TNFR1 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "bmi", mediator = "tnfr10")
summary(medresult)

# older age --> higher GDF-15 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "gdf150")
summary(medresult)

# diabetes --> higher GDF-15 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "gdf150")
summary(medresult)

# cancer --> higher GDF-15 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "gdf150")
summary(medresult)

# higher IL-6 --> higher GDF-15 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "il60", mediator = "gdf150")
summary(medresult)

# higher TNFR1 --> higher GDF-15 --> lower bioavailable T
out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "tnfr10", mediator = "gdf150")
summary(medresult)

