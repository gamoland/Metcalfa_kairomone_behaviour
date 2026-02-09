library(tidyverse)
library(emmeans)
library(DHARMa)
library(car)
library(MASS)
library(performance)
library(see)
library(nlme)
library(grafify)
library(emmeans)
library(lme4)
library(sandwich)
library(lmtest)
library(glmmTMB)
library(ggeffects)
library(ggiraphExtra)

source("Scripts/Data_read_in.R")

Logregdata <- Metcalfa_behavior_data %>%
  filter(!Test %in% c("DMNT piperiton", "piperiton MeSa")) %>%
  mutate(
    Starters = ifelse(Result == "N", 0, 1),
    Deciders = case_when(
      Result == "U" ~ 0,
      Result == "N" ~ NA_real_,
      TRUE ~ 1
    ),
    Compound = case_when(
      Choosed_the_compound == "Yes" &
        Result == "piperiton" &
        Test == "camphor piperiton" ~ 1,
      Choosed_the_compound == "Yes" &
        Result == "camphor" &
        Test == "camphor piperiton" ~ 0,
      Choosed_the_compound == "Yes" & Test != "camphor piperiton" ~ 1,
      Result %in% c("N", "U") ~ NA_real_,
      TRUE ~ 0
    )
  )

Summary_data <- Logregdata %>%
  group_by(Test, Year) %>%
  summarise(
    Nonstarters = sum(!Starters),
    Starters = sum(Starters == T, na.rm = T),
    Undiceded = sum(!Deciders, na.rm = T),
    Deciders = sum(Deciders == T, na.rm = T),
    Blank = sum(!Compound, na.rm = T),
    Compound = sum(Compound == T, na.rm = T),
    Total = n()
  ) %>%
  ungroup %>%
  mutate(RI = (Nonstarters - Starters) / Nonstarters)

#binomialis - Starters
Bin_log_reg_starters <- glmmTMB(
  Starters ~ Test + Year,
  Logregdata,
  family = "binomial"
)
Bin_log_reg_starters <- glmmTMB(
  Starters ~ Test,
  Logregdata,
  family = "binomial"
)
Bin_log_reg_starters <- glmmTMB(
  Starters ~ Test,
  data=subset(Logregdata,Test!="blank camphor"),
  family = "binomial"
)


simulationOutput_starters <- simulateResiduals(
  fittedModel = Bin_log_reg_starters
)
plot(simulationOutput_starters)

Anova(Bin_log_reg_starters)

summary(Bin_log_reg_starters)

em_ST <- emmeans(Bin_log_reg_starters, ~Test)
emmeans::contrast(
  em_ST,
  "trt.vs.ctrl",
  ref = "blank blank",
  type = "response",
  adjust = "fdr"
)


#binomialis - Deciders
Deciders_data <- subset(Logregdata, Deciders != "NA")
Bin_log_reg_deciders <- glmmTMB(
  Deciders ~ Test +  Year,
  data = Deciders_data,
  family = "binomial"
)
Bin_log_reg_deciders <- glmmTMB(
  Deciders ~  Year,
  data = Deciders_data,
  family = "binomial"
)

simulationOutput_DC <- simulateResiduals(fittedModel = Bin_log_reg_deciders)
plot(simulationOutput_DC)

Anova(Bin_log_reg_deciders)

summary(Bin_log_reg_deciders)

em_D_Y <- emmeans(Bin_log_reg_deciders, ~ Year)
pairs(
  em_D_Y,
  type = "response",
  adjust = "fdr"
)


#binomialis - Choosers
C_WNAs <- subset(Logregdata, Compound != "NA")
library(plyr)
C_WNAs$Test2 <- revalue(C_WNAs$Test, c("blank blank" = "blank/blank", "blank camphor" = "camphor/blank","blank DMNT"  = "DMNT/blank", "blank MeSa" = "MeSa/blank","blank piperiton" = "piperitone/blank", "camphor piperiton" = "piperitone/camphor"))

mod_final <- glmmTMB(
  Compound ~ Test +  Year,
  data = C_WNAs,
  family = "binomial"
)
mod_final <- glmmTMB(
  Compound ~ Test ,
  data = C_WNAs,
  family = "binomial"
)

simulationOutput_DC <- simulateResiduals(fittedModel = mod_final)
plot(simulationOutput_DC)

Anova(mod_final)

summary(mod_final)

em_final <- emmeans(mod_final, ~Test, type = "response")
emmeans::contrast(
  em_final,
  "trt.vs.ctrl",
  ref = "blank blank",
  type = "response",
  adjust = "fdr"
)

emmeans::test(em_final, adjust = "fdr")

pred_Ch <- ggpredict(
  mod_final
)
plot(pred_Ch, show_data=T, jitter=T)

p1<-ggpredict(mod_final) %>% plot(show_data=T, jitter=0.1, dot_size = 3,line_size = 1.05)+
  ylab("Probability of choosing the target volatile")+xlab("Treatment")+
  ggtitle(NULL)+geom_hline(yintercept=0.5,linetype=3,linewidth=1)+
  ylim(-0.1,1.14)+
  scale_y_continuous(breaks = seq(0, 1, by=0.25), limits=c(-0.1,1.1),labels=scales::percent)+
  theme_classic()+
  theme(legend.text.align = 0, legend.title = element_blank(),
        legend.position = "none",
        #legend.direction = "horizontal", 
        #legend.box = "horizontal",
        legend.text=element_text(size=16),
        axis.text.y = element_text(color="black", size=16,
                                   margin = margin(t = 0, r = 0, b = 0, l = 0)), 
        axis.text.x = element_text(color="black", size=14),
        text = element_text(size = 16),
        axis.line = element_line(colour = "black", linewidth=1.25),
        axis.ticks = element_line(colour = "black", linewidth = 1.25),
        panel.grid.minor = element_blank())
tiff("d:/R_files/MAGDI2026/Fig3.tiff", width=325, height=125,units="mm", res=600, compression=c("lzw"))
p1
dev.off()


library("survival")
library("survminer")
Survd <- read_csv(
  "SurvData_EXPORTED.csv",
  locale = locale(encoding = "Latin1")
)
Survd$Test <- factor(Survd$Test)
Survd$Surv_result <- factor(Survd$Surv_result)

Surv_object <- Surv(time = Survd$Duration, event = Survd$Censored)

#Fit model
mod4 <- coxph(
  formula = Surv_object ~ Surv_result + Year,
  data = Survd
)
mod4 <- coxph(
  formula = Surv_object ~  Year,
  data = Survd
)
cox.zph(mod4)
summary(mod4)
Anova(mod4)

em4 <- emmeans(mod4, ~ Year)
pairs(em4,type = "response",adjust = "fdr")


#ICICLE
library(plotly)

# Define labels (unique nodes)
labels <- c(
  "Nymphs",
  "blank blank",
  "Starters blank blank",
  "Decided blank blank",
  "Chose Blank blank blank",
  "Chose Compound blank blank",
  "Undecided blank blank",
  "Nonstarters blank blank",
  "blank camphor",
  "Starters blank camphor",
  "Decided blank camphor",
  "Chose Blank blank camphor",
  "Chose Compound blank camphor",
  "Undecided blank camphor",
  "Nonstarters blank camphor",
  "blank DMNT",
  "Starters blank DMNT",
  "Decided blank DMNT",
  "Chose Blank blank DMNT",
  "Chose Compound blank DMNT",
  "Undecided blank DMNT",
  "Nonstarters blank DMNT",
  "blank MeSa",
  "Starters blank MeSa",
  "Decided blank MeSa",
  "Chose Blank blank MeSa",
  "Chose Compound blank MeSa",
  "Undecided blank MeSa",
  "Nonstarters blank MeSa",
  "blank piperiton",
  "Starters blank piperiton",
  "Decided blank piperiton",
  "Chose Blank blank piperiton",
  "Chose Compound blank piperiton",
  "Undecided blank piperiton",
  "Nonstarters blank piperiton",
  "camphor piperiton",
  "Starters camphor piperiton",
  "Decided camphor piperiton",
  "Chose Blank camphor piperiton",
  "Chose Compound camphor piperiton",
  "Undecided camphor piperiton",
  "Nonstarters camphor piperiton"
)

# Define parent-child relationships
parents <- c(
  "", # Root node
  "Nymphs",
  "blank blank",
  "Starters blank blank",
  "Decided blank blank",
  "Decided blank blank",
  "Starters blank blank",
  "blank blank",
  "Nymphs",
  "blank camphor",
  "Starters blank camphor",
  "Decided blank camphor",
  "Decided blank camphor",
  "Starters blank camphor",
  "blank camphor",
  "Nymphs",
  "blank DMNT",
  "Starters blank DMNT",
  "Decided blank DMNT",
  "Decided blank DMNT",
  "Starters blank DMNT",
  "blank DMNT",
  "Nymphs",
  "blank MeSa",
  "Starters blank MeSa",
  "Decided blank MeSa",
  "Decided blank MeSa",
  "Starters blank MeSa",
  "blank MeSa",
  "Nymphs",
  "blank piperiton",
  "Starters blank piperiton",
  "Decided blank piperiton",
  "Decided blank piperiton",
  "Starters blank piperiton",
  "blank piperiton",
  "Nymphs",
  "camphor piperiton",
  "Starters camphor piperiton",
  "Decided camphor piperiton",
  "Decided camphor piperiton",
  "Starters camphor piperiton",
  "camphor piperiton"
)

# Define values (using provided data)
values <- c(
  sum(c(53, 40, 49, 42, 33, 55)), # Nymphs total
  53,
  45,
  24,
  12,
  12,
  21,
  8, # blank blank
  40,
  33,
  23,
  5,
  18,
  10,
  7, # blank camphor
  49,
  34,
  21,
  9,
  12,
  13,
  15, # blank DMNT
  42,
  29,
  19,
  8,
  11,
  10,
  13, # blank MeSa
  33,
  27,
  20,
  4,
  16,
  7,
  6, # blank piperiton
  55,
  33,
  25,
  14,
  11,
  8,
  22 # camphor piperiton
)

# Define hover text (to show values)
hover_text <- labels
hover_text[2:length(labels)] <- paste0(
  labels[2:length(labels)],
  ": ",
  values[2:length(values)]
)
colors <- c(
  "B3B3B3", # Nymphs
  '#FFFFFF',
  '#FFFFFF',
  '#FFFFFF',
  '#FFFFFF',
  '#FFFFFF',
  '#000000',
  '#000000', # blank blank#
  '#A8D8FF',
  '#A8D8FF',
  '#A8D8FF',
  '#FFFFFF',
  '#7FAAE6',
  '#000000',
  '#000000', # blank camphor#
  '#FFD8A8',
  '#FFD8A8',
  '#FFD8A8',
  '#FFFFFF',
  '#E6B27F',
  '#000000',
  '#000000', # blank DMNT#
  '#B3E6B3',
  '#B3E6B3',
  '#B3E6B3',
  '#FFFFFF',
  '#7FCF7F',
  '#000000',
  '#000000', # blank MeSa#
  '#FFCDEA',
  '#FFCDEA',
  '#FFCDEA',
  '#FFFFFF',
  '#E685B3',
  '#000000',
  '#000000', # blank piperiton
  '#B3A0D0',
  '#B3A0D0',
  '#B3A0D0',
  '#7FAAE6',
  '#E685B3',
  '#000000',
  '#000000' # camphor piperiton
)
marker <- list(
  colors = ~colors,
  line = list(
    color = "black",
    width = 2
  )
)

# Create the icicle plot
fig <- plot_ly(
  labels = labels,
  parents = parents,
  values = values,
  text = hover_text,
  hoverinfo = "text",
  type = "icicle",
  branchvalues = "total",
  textinfo = "text",
  tiling = list(orientation = ""),
  marker = marker
)
fig
