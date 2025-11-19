
#----------------------
#-  Scaling up model --
#----------------------

# Author: Daniel Ottmann
# Created in: March 2020
# Last update: March 2020



##################################################################
# Set the working directory
 setwd("C:/Users/danie/Google Drive/_phd/Projects/ephyrae/models/scaling_up_model/")



###########################################
# Load packages:

library(tidyverse)
library(brms)
library(rstanarm)
library(beepr)


###########################################


##################################################################
# LOAD  DATA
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
  dplyr::select(id_operation, year, lat, lon, volume, mld, tmld, tmldR, smld, cumul_fluor_mld, gvel, chl, meanChl,  mean_fluor_mld,
                pnoctiluca_n, day_of_year, timenorm, larvae_dens, number_species, spp_richness, st_order) %>%
  mutate(pnoctiluca_dens = pnoctiluca_n/volume)


# Check data structure:
str(data) # Make sure al discrete covariates are factors
data$year <- as.factor(data$year)
table(data$year)


# Take the log of volume:
data$logvolume <- log(data$volume)


# Subset dataframes excluding a year:
data12 <- data %>%
  filter(year != 2012)

data13 <- data %>%
  filter(year != 2013)

data14 <- data %>%
  filter(year != 2014)

data15 <- data %>%
  filter(year != 2015)

data16 <- data %>%
  filter(year != 2016)

data17 <- data %>%
  filter(year != 2017)



# END OF DATA MANIPULATION
#####################################################


####################################################################
# Check a few things about chlorophile

m <- lm(chl ~ day_of_year, data = data)
summary(m)

resids <- residuals(m, type = "pearson")
plot(resids ~ data$day_of_year)

m2 <- lm(data$pnoctiluca_dens ~ resids)
summary(m2)

data$resids <- resids

ggplot(data = data, aes(y = pnoctiluca_dens, x = resids)) +
  geom_point() + 
  geom_smooth() +
  geom_vline(xintercept = 0)


ggplot(data = data, aes(x = day_of_year, y = chl)) +
  geom_point(aes(size = pnoctiluca_dens, colour = year)) +
  geom_smooth(method = "lm")


ggplot(data = data) +
  geom_boxplot(aes(x = year, y = day_of_year))

m <- lm(pnoctiluca_dens ~ mean_fluor_mld, data = subset(data, year %in% 2012:2013))
summary(m)

ggplot(data = data, aes(x = chl, y = pnoctiluca_dens, color = as.factor(year))) +
  geom_point() +
  geom_smooth(method = "lm")


m <- lm(pnoctiluca_dens ~ chl + day_of_year + chl:day_of_year, data = subset(data, year %in% 2012:2017))


m1 <- lm(pnoctiluca_dens ~ chl + day_of_year, data = subset(data, year %in% 2012:2017))
anova(m, m1)

m2 <- lm(pnoctiluca_dens ~ chl, data = subset(data, year %in% 2012:2017))

m3 <- lm(pnoctiluca_dens ~ day_of_year, data = subset(data, year %in% 2012:2017))

anova(m1, m2)
anova(m1, m3)

mean_pnoc <- tapply(data$pnoctiluca_dens, data$year, mean)
mean_chl <- tapply(data$chl, data$year, mean)
mean_day <- tapply(data$day_of_year, data$year, mean)


plot(mean_chl, mean_pnoc)

df <- data.frame(year = 2012:2017, mean_pnoc, mean_chl, mean_day)

ggplot(data = df) +
  geom_point(aes(x = mean_chl, y = mean_pnoc, color = as.factor(year), size = mean_day))


ggplot(data = data, aes(x = day_of_year, y = chl, group_by(year), colour = year)) +
  geom_point() +
  geom_smooth(method = "lm")


ggplot(data = subset(data, year %in% 2012:2013), aes(x = chl, y = mean_fluor_mld)) +
  geom_point() +
  geom_smooth(method = "lm")


ggplot(data = data, aes(x = meanChl, y = chl)) +
  geom_point() +
  geom_smooth()

cor(data$meanChl, data$chl)


####################################################################
# USE THE MODEL SELECTED IN PREVIOUS MODELS


# The scaled up model would be the following:

fmodel <- pnoctiluca_n ~
  s(day_of_year, k = 3) + 
  s(timenorm, bs = "cc", k = 3) + 
  s(meanTemp, k = 3) +
  s(meanChl, k = 3) +
  offset(logvolume)

family = ZINB

# Theother environmental vairables (sal, gvel, mld...) are not important


#####################################
# Fit the models:

# Set model parameters:
chains <- 4
cores <- 4
iter <- 3500
warmup <- 1000
thin <- 10



##############################################

# Model with random year and chl of each station (original model):
time0 <- Sys.time() 
menv0 <- brm(bf(pnoctiluca_n ~
                     s(year, bs = "re") +               # Random effect
                     s(day_of_year, k = 3) +
                     s(timenorm, bs = "cc", k = 3) +
                     s(chl, k = 3) +
                     offset(logvolume)),
                data = data,
                family = zero_inflated_negbinomial(),
                chains = chains,
                cores = cores,
                iter = iter,
                warmup = warmup,
                thin = thin,
                control = list(adapt_delta = 0.99),
                file = "out/zinb_menv0")
Sys.time() -time0


# Model without year and with chl of each station:
time0 <- Sys.time() 
menv1 <- brm(bf(pnoctiluca_n ~
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(chl, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv1")
Sys.time() -time0


# marginal_effects(menv1)
# marginal_smooths(menv1)
bayes_R2(menv1)



# Model without year and mean chl:
time0 <- Sys.time() 
menv2 <- brm(bf(pnoctiluca_n ~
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
             file = "out/zinb_menv2")
Sys.time() -time0




####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(menv2)



#####################################
# MODEL VALIDATION



# Compare ICs of each model:

# Make a vector with our models:
time0 <- Sys.time()

model <- data.frame(model = c("menv0", "menv1", "menv2"))

waics <- c(waic(menv0)$waic, waic(menv1)$waic, waic(menv2)$waic)

loos <- c(loo(menv0)$looic, loo(menv1)$looic, loo(menv2)$looic)

R2s <- c(bayes_R2(menv0)[1], bayes_R2(menv1)[1], bayes_R2(menv2)[1])

model_ics_env <- data.frame(model = model,
                            waic = waics,
                            looic = loos,
                            R2 = round(R2s, 3))[order(loos),]

Sys.time() -time0




# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_env, "out/model_ics.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)



###########################################################################################
# MODEL OUTPUT


# Summary output:
menv2


# Plot mixing of chains:
# png(filename = "plots/menv2_mixing.png", width = 15, height = 20, units = "cm", res = 200)
plot(menv2, ask = F)
dev.off()

# Plot model chacks:
png(filename = "plots/menv2_loo.png", width = 8, height = 10, units = "cm", res = 400)
plot(loo(menv2))
dev.off()

png(filename = "plots/menv2_loo_pit.png", width = 8, height = 10, units = "cm", res = 400)
pp_check(menv2, type = "loo_pit")
dev.off()

# png(filename = "plots/menv2_stat_2d.png", width = 8, height = 10, units = "cm", res = 400)
# pp_check(menv2, type = "stat_2d")
# dev.off()
# 
# png(filename = "plots/menv2_rootogram.png", width = 8, height = 10, units = "cm", res = 400)
# pp_check(menv2, type = "rootogram", nsamples = 10)
# dev.off()

png(filename = "plots/menv2_posteriors.png", width = 9, height = 10, units = "cm", res = 400)
pp_check(menv2, nsamples = 100) + 
  xlim(0, 2000) +
  xlab("Number of P. noctiluca / tow") +
  ylab("Frequency")
dev.off()

# ggplot(data = data) + geom_density(aes(pnoctiluca_n)) +
#   xlim(0, 2000)
# 
# png(filename = "plots/menv2_scater_avg.png", width = 8, height = 10, units = "cm", res = 400)
# pp_check(menv2, type = "scatter_avg") 
# dev.off()




#####################################
# PLOT SMOOTHS AND MARINGAL EFFECTS:


# Plot marginal effects:
menv2_me <- marginal_effects(menv2)
# menv2_me


# Annual effect in 2017 may be due to smaller size ephyrae (more abundant). Size could be another covariate to explore
# Marginal effect of chl is the most important, but has enormous error margins


# Maringal smooths:
menv2_ms <- marginal_smooths(menv2)
# menv2_ms


##########################################################
# Simulate new data for predictions:

newdata <- data
newdata$day_of_year <- mean(data$day_of_year)
newdata$timenorm <- mean(data$timenorm)

newdata$day_of_year <- 180
newdata$timenorm <- 12
plot(predict(menv2, newdata = newdata))

data$preds <- predict(menv2, newdata = newdata)[,1]
data$pred_dens <- data$preds / data$volume

p <- ggplot(data = data, aes(x = meanChl, y =pred_dens, color = year)) +
  geom_boxplot() +
  labs(x =  expression("mg Chl m"^-3*""), y = expression("P. noctiluca m"^-3*"")) +
  theme_bw() 


# png(filename = "plots/meanChl_vs_predicted_mean_ephyrae_dens.png", width = 9, height = 6, units = "cm", res = 400)
p
dev.off()



###############################################################################






#####################################???
# Run models removing one year:


# Model with random year:

# 2012
time0 <- Sys.time() 
menv012 <- brm(bf(pnoctiluca_n ~
                  s(year, bs = "re") +               # Random effect
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(chl, k = 3) +
                  offset(logvolume)),
             data = data12,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv012")
Sys.time() -time0


# 2013
time0 <- Sys.time() 
menv013 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(chl, k = 3) +
                    offset(logvolume)),
               data = data13,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv013")
Sys.time() -time0


# 2014
time0 <- Sys.time() 
menv014 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(chl, k = 3) +
                    offset(logvolume)),
               data = data14,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv014")
Sys.time() -time0


# 2015
time0 <- Sys.time() 
menv015 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(chl, k = 3) +
                    offset(logvolume)),
               data = data15,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv015")
Sys.time() -time0


# 2016
time0 <- Sys.time() 
menv016 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(chl, k = 3) +
                    offset(logvolume)),
               data = data16,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv016")
Sys.time() -time0


# 2017
time0 <- Sys.time() 
menv017 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(chl, k = 3) +
                    offset(logvolume)),
               data = data17,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv017")
Sys.time() -time0























#########################################################################################
# Model menv4433 incliuding the spatial dimension



# -tmld -smld -mld -gvel
time0 <- Sys.time() 
menv4433_spatial <- brm(bf(pnoctiluca_n ~
                     s(lon, lat, k = 20) +   # Spatial effect
                     s(year, bs = "re") +               # Random effect
                     s(day_of_year, k = 3) +
                     s(timenorm, bs = "cc", k = 3) +
                     s(chl, k = 3) +
                     offset(logvolume)),
                data = data,
                family = zero_inflated_negbinomial(),
                chains = chains,
                cores = cores,
                iter = iter,
                warmup = warmup,
                thin = thin,
                control = list(adapt_delta = 0.99),
                file = "out/zinb_menv4433_spatial")
Sys.time() -time0


loo(menv4433_spatial) # Worst than m4

ms_menv4433_spatial <- marginal_smooths(menv4433_spatial)
ms_menv4433_spatial

# Again, day of year is no longer signifficant
# This means that chl and longitude explain the effect of day




# END OF SCRIPT
################################################################
