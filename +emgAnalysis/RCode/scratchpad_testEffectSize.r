library(effectsize)
library(lme4)
library(lmerTest)

# for gait speed ------------------------------------------------------
my_data <- read.csv("/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/ResultsLocal/SecondaryAnalysis/DT/gaitSpeed_dataForR.csv")
View(my_data)
my_data #display the data so that in the log it's super clear what data went in what model
#convert the within abd btw labels into categorical columns
my_data$btwLabel <- as.factor(my_data$btwLabel) 
my_data$withinLabel <- as.factor(my_data$withinLabel)

#Run with wk vs w2 only
idx <- !grepl("SpeedW3", my_data$withinLabel) #filter out W3
my_data[idx,]
m_wkvsw2 <- lmer(data ~ withinLabel*btwLabel + (1|subjectId), data = my_data[idx,]) #model the subject as the random effect
m_wkvsw2 #display the model
anova(m_wkvsw2) #run anova on the mixed effect model, will show main effect and interactions
eta_squared(m_wkvsw2) #get the effect size using the effectsize package

# for EMG data example ------------------------------------------------------
my_data <- read.csv("/Users/mac/Library/CloudStorage/OneDrive-UniversityofPittsburgh/SML/Projects/fNIR_Project/DataLocal/EMG/emgEffectSizeTestData_sTAs.csv")
View(my_data)
my_data #display the data so that in the log it's super clear what data went in what model
#convert the within abd btw labels into categorical columns
my_data$Group <- as.factor(my_data$Group) 
my_data$Visit <- as.factor(my_data$Visit)

#run level2 mdl
m <- lmer(Beta_Reactive ~ Group * Visit + (1|Subject), data = my_data, REML=TRUE) #model the subject as the random effect
m #display the model
anova(m) #run anova on the mixed effect model, will show main effect and interactions
eta_squared(m) #get the effect size using the effectsize package
cohens_f(m)

#try to make ANOVA match matlab
anova(m, type=3, ddf="Satterthwaite")

# online example ----------------------------------------------------------

library(afex)
data(obk.long, package = "afex")
# modify the data slightly for the demonstration:
obk.long <- obk.long[1:240 %% 3 == 0, ]
obk.long$id <- seq_len(nrow(obk.long))

# compare
m_interaction1 <- lm(value ~ treatment * gender, data = obk.long)

# to:
m_interaction2 <- lm(
  value ~ treatment * gender,
  data = obk.long,
  contrasts = list(
    treatment = "contr.sum",
    gender = "contr.sum"
  )
)

eta_squared(car::Anova(m_interaction1, type = 3))
eta_squared(car::Anova(m_interaction2, type = 3))