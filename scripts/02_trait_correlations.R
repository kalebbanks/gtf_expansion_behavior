####################
#Statistical Analysis for "Behavioral divergence during rapid range expansion of a native amphibian" 
#Script: 02_trait_correlations
#Purpose: To see if repeatable traits are correlated with one another
#Inputs: data/
#Author: XXXXXXXX
#Date: 7/4/2026
####################

#####Packages
#install.packages(c("Hmisc", "dplyr"))

library(Hmisc)
library(dplyr)



#####Load Data

#Traits together in one spreadsheet
all_traits <- read.csv("data/all_traits.csv")


#####Body mass vs SVL (Methods)
cor.test(all_traits$mass, all_traits$svl, method = "pearson")
# r = 0.93, df = 79, P < 0.001


#####Correlation analysis

trait_means <- all_traits %>%
  mutate(
    latency_exit = rowMeans(select(., latency_exit1, latency_exit2), na.rm = TRUE),
    latency_movement = rowMeans(select(., latency_movement1, latency_movement2), na.rm = TRUE),
    jump = rowMeans(select(., jump1, jump2), na.rm = TRUE)
  )

traits <- trait_means[, c("latency_exit", "latency_movement", "jump", "aggressive")]


rcorr(as.matrix(traits), type = "spearman")
