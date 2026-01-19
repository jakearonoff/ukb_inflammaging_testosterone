
system("pip install pandas==1.3.5")
system("pip install dxpy --upgrade")

install.packages(c("readr", "dplyr", "ggplot2", "mediation", "stargazer", "broom", "DescTools", "jtools", "ggpubr")) 

library(readr)
library(dplyr)
library(ggplot2)
library(mediation)
library(stargazer)
library(broom)
library(DescTools)
library(jtools)
library(ggpubr)
library(robustbase)


projectid <- ""
rid <- ""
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

#field_list <- field_list[200:210]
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

#field_list <- field_list[200:210]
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
      grepl("Vascular/heart problems", title) | 
      grepl("Blood clot, DVT", title)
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
colnames(health) <- c("pid", "lung0",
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

#field_list <- field_list[200:210]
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
    grepl("BMI", title) | 
      grepl("Waist", title)
  ) %>%
  arrange(title) 

filtered_dict <- filtered_dict[c(1,9),]

field_list <- filtered_dict %>%
  pull(ent_field)

#field_list <- field_list[200:210]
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

#field_list <- field_list[200:210]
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

lost <- death[!is.na(death$datelost),"pid"]
hospital <- death[!is.na(death$mainicd10),"pid"]
died <- death[!is.na(death$primary_death_cause0) | !is.na(death$primary_death_cause1),"pid"]

cancerdeath <- death[grepl("C",death$primary_death_cause0),"pid"]
cvddeath <- death[grepl("I",death$primary_death_cause0),"pid"]
prostcancerdeath <- death[grepl("C61",death$primary_death_cause0),"pid"]

diabetesdeath <- death[grepl("E10",death$primary_death_cause0) | 
                         grepl("E11",death$primary_death_cause0) | 
                         grepl("E13",death$primary_death_cause0) | 
                         grepl("E14",death$primary_death_cause0),"pid"]

adrddeath <- death[grepl("F01",death$primary_death_cause0) | 
                     grepl("F03",death$primary_death_cause0) | 
                     grepl("G30",death$primary_death_cause0),"pid"]

d$lost <- ifelse(d$pid %in% lost$pid, 1, 0)
d$hospital <- ifelse(d$pid %in% hospital$pid, 1, 0)
d$died <- ifelse(d$pid %in% died$pid, 1, 0)
d$cancerdeath <- ifelse(d$pid %in% cancerdeath$pid, 1, 0)
d$cvddeath <- ifelse(d$pid %in% cvddeath$pid, 1, 0)
d$prostcancerdeath <- ifelse(d$pid %in% prostcancerdeath$pid, 1, 0)
d$nonprostcancerdeath <- ifelse(d$cancerdeath == 1 & d$prostcancerdeat == 0, 1, 0)
d$adrddeath <- ifelse(d$pid %in% adrddeath$pid, 1, 0)
d$diabetesdeath <- ifelse(d$pid %in% diabetesdeath$pid, 1, 0)


d$shbg0 <- d$`SHBG | Instance 0`
d$albumin0 <- d$`Albumin | Instance 0`
d$t0 <- d$`Testosterone | Instance 0`


d$bmi <- d$`Body mass index (BMI) | Instance 0`


d$diabetes0 <- ifelse(d$diabetes0 < 0, NA, d$diabetes0)
d$cancer0 <- ifelse(d$cancer0 < 0, NA, d$cancer0)

#  for lung coding 
# 5	Blood clot in the leg (DVT)
# 7	Blood clot in the lung
# 6	Emphysema/chronic bronchitis
# 8	Asthma
# 9	Hayfever, allergic rhinitis or eczema
# -7	None of the above
# -3	Prefer not to answer
d$lung0 <- ifelse(grepl("-3", d$lung0), NA, ifelse(grepl("-7", d$lung0), 0, 1))

# for heart coding 
# 1	Heart attack
# 2	Angina
# 3	Stroke
# 4	High blood pressure
# -7	None of the above
# -3	Prefer not to answer
d$heart0 <- ifelse(grepl("-3", d$heart0), NA, ifelse(grepl("-7", d$heart0), 0, 1))


d$gdf150 <- as.numeric(scale(d$gdf150))
d$il1b0 <- as.numeric(scale(d$il1b0))
d$il60 <- as.numeric(scale(d$il60))
d$tnfa0 <- as.numeric(scale(d$tnfa0))
d$tnfr10 <- as.numeric(scale(d$tnfr10))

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

m <- m[,c("pid", "age0", "heart0", "diabetes0", "cancer0", "lung0", "bmi", 
          "freet", "bioat", "il1b0", "il60", "tnfa0", "tnfr10", "gdf150", "died", "cancerdeath", "cvddeath", "prostcancerdeath",
          "nonprostcancerdeath", "adrddeath", "diabetesdeath", "t0", "shbg0", "albumin0")]
m <- na.omit(m)

m$freet <- as.numeric(scale(m$freet))
m$bioat <- as.numeric(scale(m$bioat))

m <- filter(m, freet <= 4 & bioat <= 4 & il1b0 <= 4 & il60 <= 4 & tnfa0 <= 4 & tnfr10 <= 4 & gdf150 <= 4)

m$lowfreet <- ifelse(m$freet < quantile(m$freet, .33), 1, 0)
m$highfreet <- ifelse(m$freet > quantile(m$freet, .66), 1, 0)

m$lowbioat <- ifelse(m$bioat < quantile(m$bioat, .33), 1, 0)
m$highbioat <- ifelse(m$bioat > quantile(m$bioat, .66), 1, 0)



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
          out = "/home/rstudio-server/cyttestm_11325.html")


m1 <- lm(il1b0 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m2 <- lm(il60 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m3 <- lm(tnfa0 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m4 <- lm(tnfr10 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)
m5 <- lm(gdf150 ~ age0 + heart0 + diabetes0 + cancer0 + bmi, data = m)

stargazer(m1, m2, m3, m4, m5, 
          align = T, single.row = T, digits = 3, star.cutoffs = c(0.10, 0.05, 0.01), 
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/covcytm_11325.html")






m1 <- glm(died ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m2 <- glm(died ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m3 <- glm(cancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m4 <- glm(cancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m5 <- glm(prostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m6 <- glm(prostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m7 <- glm(nonprostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m8 <- glm(nonprostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, m7, m8,
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), exp(coef(m6)), exp(coef(m7)), exp(coef(m8))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6)), exp(confint(m7)), exp(confint(m8))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4], summary(m7)$coefficients[, 4], summary(m8)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestdeath_11325.html")





m1 <- glm(died ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m2 <- glm(died ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m3 <- glm(cvddeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m4 <- glm(cvddeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m5 <- glm(adrddeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m6 <- glm(adrddeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m7 <- glm(diabetesdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m8 <- glm(diabetesdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)

stargazer(m1, m2, m3, m4, m5, m6, m7, m8,
          coef = list(exp(coef(m1)), exp(coef(m2)), exp(coef(m3)), exp(coef(m4)), exp(coef(m5)), exp(coef(m6)), exp(coef(m7)), exp(coef(m8))), 
          ci = TRUE, ci.level = 0.95, 
          ci.custom = list(exp(confint(m1)), exp(confint(m2)), exp(confint(m3)), exp(confint(m4)), 
                           exp(confint(m5)), exp(confint(m6)), exp(confint(m7)), exp(confint(m8))), 
          p = list(summary(m1)$coefficients[, 4], summary(m2)$coefficients[, 4], summary(m3)$coefficients[, 4], summary(m4)$coefficients[, 4],
                   summary(m5)$coefficients[, 4], summary(m6)$coefficients[, 4], summary(m7)$coefficients[, 4], summary(m8)$coefficients[, 4]),
          align = T, single.row = T, digits = 2, star.cutoffs = c(0.10, 0.05, 0.01),
          star.char = c("t", "*", "**"), 
          out = "/home/rstudio-server/cyttestdeath_11925.html")










m1 <- glm(died ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m2 <- glm(cancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m3 <- glm(prostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)
m4 <- glm(nonprostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowfreet + highfreet, family = "binomial", data = m)



apatheme=theme_bw()+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        panel.border=element_blank(),
        axis.line=element_line(),
        text=element_text(family='Helvetica'),
        legend.title=element_blank(), 
        axis.text=element_text(size=15),
        axis.title=element_text(size = 15),
        legend.text = element_text(size = 15))



tplot1 <- plot_summs(m1, m2, m3, m4, exp = T, 
                     model.names = c("All-Cause", "Any Cancer", "Prostate Cancer", "Non-Prostate Cancer"),
                     coefs = c( "High Free T" = "highfreet"), colors = 'CUD Bright') + 
  apatheme + labs(x = "\n Mortality OR with 95% CI \n ", y = NULL)
tplot1





m1 <- glm(died ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m2 <- glm(cancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m3 <- glm(prostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)
m4 <- glm(nonprostcancerdeath ~ age0 + heart0 + diabetes0 + cancer0 + bmi + 
            il1b0 + il60 + tnfa0 + tnfr10 + gdf150 + lowbioat + highbioat, family = "binomial", data = m)


tplot2 <- plot_summs(m1, m2, m3, m4, exp = T, 
                     model.names = c("All-Cause", "Any Cancer", "Prostate Cancer", "Non-Prostate Cancer"),
                     coefs = c( "High BioA T" = "highbioat"), colors = 'CUD Bright') + 
  apatheme + labs(x = "\n Mortality OR with 95% CI \n ", y = NULL)
tplot2


tplot12 <- ggarrange(tplot1, tplot2, nrow = 2, ncol = 1)


ggsave("/home/rstudio-server/tmortality_11926.png", plot = tplot12, dpi = "retina",
       height = 6, width = 7)




out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "il60")
summary(medresult)
# ACME           -0.00080200  -0.00104411  -0.00057089 < 2.2e-16 ***
#  ADE            -0.03296534  -0.03468072  -0.03131503 < 2.2e-16 ***
#  Total Effect   -0.03376734  -0.03545409  -0.03214424 < 2.2e-16 ***
#  Prop. Mediated  0.02379134   0.01677358   0.03087609 < 2.2e-16 ***

out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "heart0", mediator = "il60")
summary(medresult)
# ACME           -0.0046942   -0.0067667   -0.0028416  <2e-16 ***
#  ADE            -0.0394601   -0.0672604   -0.0109284   0.004 ** 
#  Total Effect   -0.0441543   -0.0720419   -0.0151333   0.002 ** 
#  Prop. Mediated  0.1059551    0.0512424    0.3264864   0.002 ** 

out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "il60")
summary(medresult)
# ACME            0.0007344   -0.0020400    0.0036311   0.628    
# ADE            -0.1210584   -0.1722468   -0.0669594  <2e-16 ***
#  Total Effect   -0.1203240   -0.1722852   -0.0667104  <2e-16 ***
#  Prop. Mediated -0.0058275   -0.0351443    0.0173883   0.628    

out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "bmi", mediator = "il60")
summary(medresult)
# ACME           -0.0024250   -0.0031481   -0.0017286 < 2.2e-16 ***
#  ADE            -0.0155465   -0.0188986   -0.0123025 < 2.2e-16 ***
#  Total Effect   -0.0179715   -0.0211586   -0.0148361 < 2.2e-16 ***
#  Prop. Mediated  0.1359480    0.0913030    0.1851736 < 2.2e-16 ***









out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "gdf150")
summary(medresult)
# ACME           -0.0045618   -0.0053754   -0.0037713 < 2.2e-16 ***
#  ADE            -0.0283892   -0.0303063   -0.0265591 < 2.2e-16 ***
#  Total Effect   -0.0329511   -0.0347637   -0.0312641 < 2.2e-16 ***
#  Prop. Mediated  0.1387635    0.1132148    0.1640357 < 2.2e-16 ***

out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "heart0", mediator = "gdf150")
summary(medresult)
# ACME           -0.0144308   -0.0180235   -0.0108694  <2e-16 ***
#  ADE            -0.0244165   -0.0530656    0.0056509   0.100 .  
# Total Effect   -0.0388473   -0.0665176   -0.0086935   0.006 ** 
#  Prop. Mediated  0.3651791    0.1946425    1.5470584   0.006 ** 

out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "gdf150")
summary(medresult)
# ACME           -0.095488    -0.112159    -0.078333  <2e-16 ***
#  ADE            -0.026890    -0.089869     0.031190   0.346    
# Total Effect   -0.122379    -0.179684    -0.066292  <2e-16 ***
#  Prop. Mediated  0.778134     0.497046     1.466621  <2e-16 ***




out <- lm(freet ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "il60", mediator = "gdf150")
summary(medresult)
# ACME           -0.017499    -0.020703    -0.013973 < 2.2e-16 ***
#  ADE            -0.041091    -0.057563    -0.025532 < 2.2e-16 ***
#  Total Effect   -0.058590    -0.074735    -0.042926 < 2.2e-16 ***
#  Prop. Mediated  0.297994     0.217043     0.424250 < 2.2e-16 ***







out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "il60")
summary(medresult)
# ACME           -0.00105271  -0.00132763  -0.00080141 < 2.2e-16 ***
#  ADE            -0.03714438  -0.03889907  -0.03547685 < 2.2e-16 ***
#  Total Effect   -0.03819710  -0.03984658  -0.03652209 < 2.2e-16 ***
#  Prop. Mediated  0.02749938   0.02085667   0.03469415 < 2.2e-16 ***

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "il60")
summary(medresult)
# ACME            0.0012081   -0.0020846    0.0049084   0.506    
# ADE            -0.1063771   -0.1577844   -0.0533182  <2e-16 ***
#  Total Effect   -0.1051690   -0.1576006   -0.0519130  <2e-16 ***
#  Prop. Mediated -0.0110741   -0.0573236    0.0225361   0.506   

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "il60")
summary(medresult)
# ACME           -0.0066285   -0.0109238   -0.0027187  <2e-16 ***
#  ADE            -0.0320314   -0.0847511    0.0228006   0.242    
# Total Effect   -0.0386599   -0.0913436    0.0164791   0.164    
# Prop. Mediated  0.1478971   -1.2689255    1.3978983   0.164 

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(il60 ~ 
            age0 + il1b0 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "bmi", mediator = "il60")
summary(medresult)
# ACME           -0.0031743   -0.0038424   -0.0024792 < 2.2e-16 ***
#  ADE            -0.0165361   -0.0199776   -0.0131467 < 2.2e-16 ***
#  Total Effect   -0.0197104   -0.0231391   -0.0163123 < 2.2e-16 ***
#  Prop. Mediated  0.1611185    0.1209394    0.2113873 < 2.2e-16 ***





out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "tnfr10")
summary(medresult)
# ACME           -0.00071838  -0.00100086  -0.00041956 < 2.2e-16 ***
#  ADE            -0.03718046  -0.03883307  -0.03546627 < 2.2e-16 ***
#  Total Effect   -0.03789884  -0.03949667  -0.03619459 < 2.2e-16 ***
#  Prop. Mediated  0.01904246   0.01107572   0.02643497 < 2.2e-16 ***

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "tnfr10")
summary(medresult)
# ACME           -0.0080782   -0.0121886   -0.0045830 < 2.2e-16 ***
#  ADE            -0.1056234   -0.1545543   -0.0535767 < 2.2e-16 ***
#  Total Effect   -0.1137016   -0.1633656   -0.0620435 < 2.2e-16 ***
#  Prop. Mediated  0.0715908    0.0358096    0.1420889 < 2.2e-16 ***

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "cancer0", mediator = "tnfr10")
summary(medresult)
# ACME           -0.0045732   -0.0074675   -0.0021624  <2e-16 ***
#  ADE            -0.0322773   -0.0850492    0.0210630   0.224    
# Total Effect   -0.0368504   -0.0893675    0.0170657   0.180    
# Prop. Mediated  0.1044337   -0.9024456    0.8202012   0.180  

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
med <- lm(tnfr10 ~ 
            age0 + il1b0 + tnfa0 + il60 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "bmi", mediator = "tnfr10")
summary(medresult)
# ACME           -0.00121150  -0.00170121  -0.00071364 < 2.2e-16 ***
#  ADE            -0.01666046  -0.01998828  -0.01344643 < 2.2e-16 ***
#  Total Effect   -0.01787196  -0.02122972  -0.01467556 < 2.2e-16 ***
#  Prop. Mediated  0.06754380   0.03927154   0.09952258 < 2.2e-16 ***











out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "age0", mediator = "gdf150")
summary(medresult)
# ACME           -0.0042356   -0.0050362   -0.0034096 < 2.2e-16 ***
#  ADE            -0.0328773   -0.0347063   -0.0309877 < 2.2e-16 ***
#  Total Effect   -0.0371129   -0.0388752   -0.0353191 < 2.2e-16 ***
#  Prop. Mediated  0.1139166    0.0915830    0.1365042 < 2.2e-16 ***

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "diabetes0", mediator = "gdf150")
summary(medresult)
# ACME           -0.088881    -0.106640    -0.072396  <2e-16 ***
#  ADE            -0.017297    -0.073909     0.038978   0.522    
# Total Effect   -0.106178    -0.156951    -0.056505  <2e-16 ***
#  Prop. Mediated  0.829855     0.528694     1.658807  <2e-16 ***





out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "il60", mediator = "gdf150")
summary(medresult)
# ACME           -0.016363    -0.019662    -0.013139 < 2.2e-16 ***
#  ADE            -0.061195    -0.079587    -0.044115 < 2.2e-16 ***
#  Total Effect   -0.077558    -0.095320    -0.059988 < 2.2e-16 ***
#  Prop. Mediated  0.211882     0.157433     0.282524 < 2.2e-16 ***

out <- lm(bioat ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi + gdf150,
          data = m)
med <- lm(gdf150 ~ 
            age0 + il1b0 + il60 + tnfa0 + tnfr10 + heart0 + diabetes0 + cancer0 + bmi,
          data = m)
medresult <- mediation::mediate(med, out, treat = "tnfr10", mediator = "gdf150")
summary(medresult)
# ACME           -0.0353587   -0.0422112   -0.0287304  <2e-16 ***
#  ADE            -0.0063622   -0.0254084    0.0119400    0.51    
# Total Effect   -0.0417209   -0.0588334   -0.0262416  <2e-16 ***
#   Prop. Mediated  0.8591871    0.5614488    1.4240674  <2e-16 ***








