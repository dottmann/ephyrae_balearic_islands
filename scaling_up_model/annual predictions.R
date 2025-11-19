# Modeling annual predictions of ephyrae based on chlorphyl concentration

# Author: Daniel Ottmann
# Created in: March 2020
# Last update: March 2020




##################################################################
# Get the directory path of the currently running script and set directory:
script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(path.expand(script_dir))



###########################################
# Load packages:

library(tidyverse)
library(brms)
library(rstanarm)
library(beepr)


###########################################


##################################################################
# LOAD  DATA
temp <- read.delim('data/monthly_mean_temp.txt', sep = '\t', header = T, stringsAsFactors = F)
db0 <- read.delim('data/db0.txt', sep = '\t', header = T, stringsAsFactors = F)

names(db0)


#################################################################
# MANIPULATE DATA:

# Subset data and select variables of interest:

# discarded stations:
non_standard <- c(3781, 4403,                   # they are not from the standard grid
                  3170,                         # too far away from other statinos
                  3702, 3704, 3705, 3706, 3824) # these are from the PERSEUS cruise colected on june 13-14


data <- db0 %>%
  filter(gear == "B90", !is.na(pnoctiluca_n), !is.na(tmld), volume > 0, year %in% 2012:2017, !id_operation %in% non_standard) %>%  
  mutate(larvae_dens = number_larvae/volume) %>%
  dplyr::rename(chl = chl_month) %>%
  dplyr::select(id_operation, year, lat, lon, volume, mld, tmld, tmldR, smld, cumul_fluor_mld, gvel, chl,  mean_fluor_mld,
                pnoctiluca_n, day_of_year, timenorm, larvae_dens, number_species, spp_richness, st_order, meanChl) %>%
  mutate(pnoctiluca_dens = pnoctiluca_n/volume)


# Check data structure:
str(data) # Make sure al discrete covariates are factors
data$year <- as.factor(data$year)
table(data$year)


# Take the log of volume:
data$logvolume <- log(data$volume)


data <- data %>%
  mutate(meanTemp = case_when(data$year == 2012 ~ 19.00115,
                             data$year == 2013 ~ 19.18647,
                             data$year == 2014 ~ 18.86850,
                             data$year == 2015 ~ 19.16630,
                             data$year == 2016 ~ 18.78660,
                             data$year == 2017 ~ 19.06787))



#####################################
# Fit the models:

# Set model parameters:
chains <- 4
cores <- 4
iter <- 3500
warmup <- 1000
thin <- 10


##############################################################################

# Model with temperature:
time0 <- Sys.time() 
model_full <- brm(bf(pnoctiluca_n ~
                       s(day_of_year, k = 3) +
                       s(timenorm, bs = "cc", k = 3) +
                       s(meanChl, k = 3) +
                       s(meanTemp, k = 3) +                  
                       offset(logvolume)),
                  data = data,
                  family = zero_inflated_negbinomial(),
                  chains = chains,
                  cores = cores,
                  iter = iter,
                  warmup = warmup,
                  thin = thin,
                  control = list(adapt_delta = 0.99),
                  file = "out/zinb_model_full")
Sys.time() -time0

marginal_smooths(model_full)
loo(model_full)


# Model without temperature:
time0 <- Sys.time() 
model <- brm(bf(pnoctiluca_n ~
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(meanChl, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_model")
Sys.time() -time0

marginal_smooths(model)
loo(model)
bayes_R2(model)

plot(predict(model))
range(predict(model)[,1])

predict <- data.frame(data$year, data$volume, predict(model)[,1], data$meanChl)
names(predict) <- c("year", "volume", "ephyrae", "meanChl")

predict$density <- predict$ephyrae / predict$volume



p <- ggplot(data = predict) +
  geom_boxplot(aes(x = meanChl, y = density, color = year)) +
  labs(x =  expression("mg Chl m"^-3*""), y = expression("P. noctiluca m"^-3*"")) +
  theme_bw() 


# png(filename = "plots/meanChl_vs_predicted_mean_ephyrae_dens.png", width = 9, height = 6, units = "cm", res = 400)
p
dev.off()
