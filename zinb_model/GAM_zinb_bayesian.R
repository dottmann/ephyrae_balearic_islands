
#  Building up a GAM zinb  #


#  This  script was created by Daniel Ottmann in december 2018 
# and esited in may 2019 


##################################################################
# Get the directory path of the currently running script and set directory:
script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(path.expand(script_dir))



###########################################
# Load packages:

library(tidyverse)
library(brms)
library(rstanarm)


###########################################


##################################################################
# LOAD  DATA
 db0 <- read.delim('in/db0.txt', sep = '\t', header = T, stringsAsFactors = F)
names(db0)


#################################################################
# MANIPULATE DATA:

# Subset data and select variables of interest:

# discarded stations:
non_standard <- c(3781, 4403,                   # they are not from the standard grid
                  3170,                         # too far away from other statinos
                  3702, 3704, 3705, 3706, 3824) # these are from the PERSEUS cruise collected on june 13-14 


data <- db0 %>%
  filter(gear == "B90", !is.na(pnoctiluca_n), !is.na(tmld), volume > 0, year %in% 2012:2016, !id_operation %in% non_standard) %>%  
  dplyr::select(id_operation, year, lat, lon, volume, mld, tmld, tmldR, smld, cumul_fluor_mld, gvel,
                pnoctiluca_n, day_of_year, timenorm, spp_richness) 



# Check data structure:
str(data) # Make sure al discrete covariates are factors
data$year <- as.factor(data$year)
table(data$year)


# Take the log of volume:
data$logvolume <- log(data$volume)



# END OF DATA MANIPULATION
#####################################################






####################################################################
# START BAYESIAN ANALYSIS


# The full model would be the following:

fmodel <- pnoctiluca_n ~
  s(lat, lon, k = 20, by = year) + # Spatial effect
  s(year, bs = "re") +             # Random effect
  s(day_of_year, k = 3) + 
  s(timenorm, bs = "cc", k = 3) + 
  s(mld, k = 3) +
  s(tmldR, k = 3) + 
  s(smld, k = 3) + 
  s(gvel, k = 3) +
  s(spp_richness) +
  offset(logvolume)

family = ZINB




#####################################
# Fit the models:

# Set model parameters:
chains <- 4
cores <- 4
iter <- 3500
warmup <- 1000
thin <- 10



##############################################
# If models have ben run before, load them up:
m0 <- read_rds("out/zinb_m0.rds")
myr <- read_rds("out/zinb_myr.rds")
menv <- read_rds("out/zinb_menv.rds")
menvyr <- read_rds("out/zinb_menvyr.rds")
m1 <- read_rds("out/zinb_m1.rds")
m2 <- read_rds("out/zinb_m2.rds")
m3 <- read_rds("out/zinb_m3.rds")
m4 <- read_rds("out/zinb_m4.rds")
m5 <- read_rds("out/zinb_m5.rds")
m6 <- read_rds("out/zinb_m6.rds")
m7 <- read_rds("out/zinb_m7.rds")



# Start with a full model and remove parameters sequentially:

## Debug CXX14 issue:
#-----
# dotR <- file.path(Sys.getenv("HOME"), ".R")
# if (!file.exists(dotR)) 
#   dir.create(dotR)
# M <- file.path(dotR, "Makevars")
# if (!file.exists(M)) 
#   file.create(M)
# cat("\nCXX14FLAGS=-O3 -Wno-unused-variable -Wno-unused-function",
#     "CXX14 = $(BINPREF)g++ -m$(WIN) -std=c++1y",
#     "CXX11FLAGS=-O3 -Wno-unused-variable -Wno-unused-function",
#     file = M, sep = "\n", append = TRUE)
#-----


# Full
time0 <- Sys.time()
m0 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(mld, k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m0")
Sys.time() -time0

# - year
time0 <- Sys.time()
myr <- brm(bf(pnoctiluca_n ~
                s(lon, lat, k = 20, by = year) +   # Spatial effect
                s(day_of_year, k = 3) +
                s(timenorm, bs = "cc", k = 3) +
                s(mld, k = 3) +
                s(tmldR, k = 3) +
                s(smld, k = 3) +
                s(gvel, k = 3) +
                s(spp_richness, k = 3) +
                offset(logvolume)),
           data = data,
           family = zero_inflated_negbinomial(),
           chains = chains,
           cores = cores,
           iter = iter,
           warmup = warmup,
           thin = thin,
           control = list(adapt_delta = 0.99),
           file = "out/zinb_myr")
Sys.time() -time0


# -lonlat  <-- we can apply a model selection here
time0 <- Sys.time()
menv <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(timenorm, bs = "cc", k = 3) +
                 s(mld, k = 3) +
                 s(tmldR, k = 3) +
                 s(smld, k = 3) +
                 s(gvel, k = 3) +
                 s(spp_richness, k = 3) +
                 offset(logvolume)),
            data = data,
            family = zero_inflated_negbinomial(),
            chains = chains,
            cores = cores,
            iter = iter,
            warmup = warmup,
            thin = thin,
            control = list(adapt_delta = 0.99),
            file = "out/zinb_menv")
Sys.time() -time0


# -lonlat - yr
time0 <- Sys.time()
menvyr <- brm(bf(pnoctiluca_n ~
                   s(day_of_year, k = 3) +
                   s(timenorm, bs = "cc", k = 3) +
                   s(mld, k = 3) +
                   s(tmldR, k = 3) +
                   s(smld, k = 3) +
                   s(gvel, k = 3) +
                   s(spp_richness, k = 3) +
                   offset(logvolume)),
              data = data,
              family = zero_inflated_negbinomial(),
              chains = chains,
              cores = cores,
              iter = iter,
              warmup = warmup,
              thin = thin,
              control = list(adapt_delta = 0.99),
              file = "out/zinb_menvyr")
Sys.time() -time0


# -day_of_year
time0 <- Sys.time()
m1 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(timenorm, bs = "cc", k = 3) +
               s(mld, k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m1")
Sys.time() -time0


# -timenorm
time0 <- Sys.time()
m2 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(mld, k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m2")
Sys.time() -time0


# -mld
time0 <- Sys.time()
m3 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m3")
Sys.time() -time0


# -tmld
time0 <- Sys.time()
m4 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(mld, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m4")
Sys.time() -time0


# -smld
time0 <- Sys.time()
m5 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(mld, k = 3) +
               s(tmldR, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m5")
Sys.time() -time0


# -gvel
time0 <- Sys.time()
m6 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(mld, k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m6")
Sys.time() -time0





# -spp_richness
time0 <- Sys.time()
m7 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(mld, k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m7")
Sys.time() -time0




####################################################################



####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(m0)
# plot(myr)
# plot(menv)
# plot(menvyr)
# plot(m1)
# plot(m2)
# plot(m3)
# plot(m4)
# plot(m5)
# plot(m6)
# plot(m7)




#####################################
# MODEL CROSSVALIDATION


# Put all models in a lsit:
mymodels <- list(m0, myr, menv, menvyr, m1, m2, m3, m4, m5, m6, m7)

# Make a vector with our models:
model <- data.frame(model = c("m0", "myr", "menv", "menvyr","m1", "m2", "m3", "m4", "m5", "m6", "m7"))

# Calculate K-fold crossvalidation values:

# Set the umber of k-fold tests (10 may be a better number):
n <- 10

# Loop the tests and save the outputs as .txt:
time0 <- Sys.time()
for(j in 1:n) {
  kfoldics <- c()
  
  for(i in 1:length(mymodels)) {
    
    # Run the k-folds:
    kfold <- brms::kfold(mymodels[[i]],
                         save_fits = T,
                         chains = chains,
                         cores = cores)
    
    # Extract the ic-values and put them in a vector:
    kfoldics <- c(kfoldics, kfold$estimates[3,1])
  }
  
  # Extract k-foldics of each model:
  kfolds <- data.frame(model = model,
                       kfoldic = kfoldics)
  # Outfile:
  write.table(kfolds, paste0("out/kfolds",j,".txt"), append = F, quote = F, sep = "\t", row.names = F, col.names = T)
}
Sys.time() -time0

# Load k-fold tables.
kfolds1 <- read.delim('out/kfolds1.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds2 <- read.delim('out/kfolds2.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds3 <- read.delim('out/kfolds3.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds4 <- read.delim('out/kfolds4.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds5 <- read.delim('out/kfolds5.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds6 <- read.delim('out/kfolds6.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds7 <- read.delim('out/kfolds7.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds8 <- read.delim('out/kfolds8.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds9 <- read.delim('out/kfolds9.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds10 <- read.delim('out/kfolds10.txt', sep = '\t', header = T, stringsAsFactors = F)


# Put the kfold values in a table:
kfolds <- data.frame(kfolds1[,c(1,2)], kfolds2[,2], kfolds3[,2], kfolds4[,2], kfolds5[,2],
                     kfolds6[,2], kfolds7[,2], kfolds8[,2], kfolds9[,2], kfolds10[,2]) 

# Take the average:
kfolds$kfoldic <- rowMeans(kfolds[,2:11], na.rm = T)



# Compare ICs of each model:
time0 <- Sys.time()
waics <- c(waic(m0)$waic, waic(menv)$waic, waic(myr)$waic, waic(menvyr)$waic, waic(m1)$waic, 
           waic(m2)$waic, waic(m3)$waic, waic(m4)$waic, waic(m5)$waic, waic(m6)$waic, waic(m7)$waic)

loos <- c(loo(m0)$looic, loo(myr)$looic, loo(menv)$looic, loo(menvyr)$looic, loo(m1)$looic, 
          loo(m2)$looic, loo(m3)$looic, loo(m4)$looic, loo(m5)$looic, loo(m6)$looic, loo(m7)$looic)

R2s <- c(bayes_R2(m0)[1], bayes_R2(myr)[1], bayes_R2(menv)[1], bayes_R2(menvyr)[1], bayes_R2(m1)[1], 
         bayes_R2(m2)[1], bayes_R2(m3)[1], bayes_R2(m4)[1], bayes_R2(m5)[1], bayes_R2(m6)[1], bayes_R2(m7)[1])

model_ics_0 <- data.frame(model = model,
                        waic = waics,
                        loo = loos,
                        kfoldic = kfolds$kfoldic, 
                        R2 = round(R2s, 3))[order(kfolds$kfoldic),]
Sys.time() -time0


# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_0, "out/model_ics_0.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)
 



###########################################################################################
# MODEL SELECTION


# The best k-fold model was m3 (4883.461), followed by m0 (4884.259).
# R2 were: m3 = 0.499  ; m0 = 0.507

# Lets run a model selection on m3 (-mld):


# -day_of_year
time0 <- Sys.time()
m31 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(timenorm, bs = "cc", k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m31")
Sys.time() -time0


# -timenorm
time0 <- Sys.time()
m32 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m32")
Sys.time() -time0



# -tmld
time0 <- Sys.time()
m33 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m33")
Sys.time() -time0


# -smld
time0 <- Sys.time()
m34 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(tmldR, k = 3) +
               s(gvel, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m34")
Sys.time() -time0


# -gvel
time0 <- Sys.time()
m35 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(spp_richness, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m35")
Sys.time() -time0



# -spp_richness
time0 <- Sys.time()
m36 <- brm(bf(pnoctiluca_n ~
               s(lon, lat, k = 20, by = year) +   # Spatial effect
               s(year, bs = "re") +               # Random effect
               s(day_of_year, k = 3) +
               s(timenorm, bs = "cc", k = 3) +
               s(tmldR, k = 3) +
               s(smld, k = 3) +
               s(gvel, k = 3) +
               offset(logvolume)),
          data = data,
          family = zero_inflated_negbinomial(),
          chains = chains,
          cores = cores,
          iter = iter,
          warmup = warmup,
          thin = thin,
          control = list(adapt_delta = 0.99),
          file = "out/zinb_m36")
Sys.time() -time0







####################################################################



####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(m31)
# plot(m32)
# plot(m33)
# plot(m34)
# plot(m35)
# plot(m36)




#####################################
# MODEL CROSSVALIDATION


# Put all models in a lsit:
mymodels <- list(m31, m32, m33, m34, m35, m36)

# Make a vector with our models:
model <- data.frame(model = c("m31", "m32", "m33", "m34", "m35", "m36"))

# Calculate K-fold crossvalidation values:

# Set the umber of k-fold tests (10 may be a better number):
n <- 10

# Loop the tests and save the outputs as .txt:
time0 <- Sys.time()
for(j in 1:n) {
  kfoldics <- c()
  
  for(i in 1:length(mymodels)) {
    
    # Run the k-folds:
    kfold <- brms::kfold(mymodels[[i]],
                         save_fits = T,
                         chains = chains,
                         cores = cores)
    
    # Extract the ic-values and put them in a vector:
    kfoldics <- c(kfoldics, kfold$estimates[3,1])
  }
  
  # Extract k-foldics of each model:
  kfolds <- data.frame(model = model,
                       kfoldic = kfoldics)
  # Outfile:
  write.table(kfolds, paste0("out/kfolds_3_",j,".txt"), append = F, quote = F, sep = "\t", row.names = F, col.names = T)
}
Sys.time() -time0

# Load k-fold tables.
kfolds_3_1 <- read.delim('out/kfolds_3_1.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_2 <- read.delim('out/kfolds_3_2.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_3 <- read.delim('out/kfolds_3_3.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_4 <- read.delim('out/kfolds_3_4.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_5 <- read.delim('out/kfolds_3_5.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_6 <- read.delim('out/kfolds_3_6.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_7 <- read.delim('out/kfolds_3_7.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_8 <- read.delim('out/kfolds_3_8.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_9 <- read.delim('out/kfolds_3_9.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_3_10 <- read.delim('out/kfolds_3_10.txt', sep = '\t', header = T, stringsAsFactors = F)



# Put the kfold values in a table:
kfolds <- data.frame(kfolds_3_1[,c(1,2)], kfolds_3_2[,2], kfolds_3_3[,2], kfolds_3_4[,2], kfolds_3_5[,2],
                     kfolds_3_6[,2], kfolds_3_7[,2], kfolds_3_8[,2], kfolds_3_9[,2], kfolds_3_10[,2]) 

# Take the average:
kfolds$kfoldic <- rowMeans(kfolds[,2:11], na.rm = T)



# Compare ICs of each model:
time0 <- Sys.time()
waics <- c(waic(m31)$waic, waic(m32)$waic, waic(m33)$waic, waic(m34)$waic, waic(m35)$waic, waic(m36)$waic)

loos <- c(loo(m31)$looic, loo(m32)$looic, loo(m33)$looic, loo(m34)$looic, loo(m35)$looic, loo(m36)$looic)

R2s <- c(bayes_R2(m31)[1], bayes_R2(m32)[1], bayes_R2(m33)[1], bayes_R2(m34)[1], bayes_R2(m35)[1], bayes_R2(m36)[1])

model_ics_3 <- data.frame(model = model,
                          waic = waics,
                          loo = loos,
                          kfoldic = kfolds$kfoldic, 
                          R2 = round(R2s, 3))[order(kfolds$kfoldic),]
Sys.time() -time0




# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_3, "out/model_ics_3.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)



# Compare outputs:
model_ics_0 
model_ics_3




#   ----------------------
#   - M3 IS THE WINNER!! -
#   ----------------------


##########################################################


##########################################################
# Lets do a model selection ignoring spatial distribution:


# -lonlat
menv


# -lonlat -day
time0 <- Sys.time()
menv1 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(timenorm, bs = "cc", k = 3) +
                 s(mld, k = 3) +
                 s(tmldR, k = 3) +
                 s(smld, k = 3) +
                 s(gvel, k = 3) +
                 s(spp_richness, k = 3) +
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


# -lonlat -timenorm
time0 <- Sys.time()
menv2 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(mld, k = 3) +
                 s(tmldR, k = 3) +
                 s(smld, k = 3) +
                 s(gvel, k = 3) +
                 s(spp_richness, k = 3) +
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


# -lonlat -mld
time0 <- Sys.time()
menv3 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(timenorm, bs = "cc", k = 3) +
                 s(tmldR, k = 3) +
                 s(smld, k = 3) +
                 s(gvel, k = 3) +
                 s(spp_richness, k = 3) +
                 offset(logvolume)),
            data = data,
            family = zero_inflated_negbinomial(),
            chains = chains,
            cores = cores,
            iter = iter,
            warmup = warmup,
            thin = thin,
            control = list(adapt_delta = 0.99),
            file = "out/zinb_menv3")
Sys.time() -time0



# -lonlat -tmld
time0 <- Sys.time()
menv4 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(timenorm, bs = "cc", k = 3) +
                 s(mld, k = 3) +
                 s(smld, k = 3) +
                 s(gvel, k = 3) +
                 s(spp_richness, k = 3) +
                 offset(logvolume)),
            data = data,
            family = zero_inflated_negbinomial(),
            chains = chains,
            cores = cores,
            iter = iter,
            warmup = warmup,
            thin = thin,
            control = list(adapt_delta = 0.99),
            file = "out/zinb_menv4")
Sys.time() -time0



# -lonlat -smld
time0 <- Sys.time()
menv5 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(timenorm, bs = "cc", k = 3) +
                 s(mld, k = 3) +
                 s(tmldR, k = 3) +
                 s(gvel, k = 3) +
                 s(spp_richness, k = 3) +
                 offset(logvolume)),
            data = data,
            family = zero_inflated_negbinomial(),
            chains = chains,
            cores = cores,
            iter = iter,
            warmup = warmup,
            thin = thin,
            control = list(adapt_delta = 0.99),
            file = "out/zinb_menv5")
Sys.time() -time0



# -lonlat -gvel
time0 <- Sys.time()
menv6 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(timenorm, bs = "cc", k = 3) +
                 s(mld, k = 3) +
                 s(tmldR, k = 3) +
                 s(smld, k = 3) +
                 s(spp_richness, k = 3) +
                 offset(logvolume)),
            data = data,
            family = zero_inflated_negbinomial(),
            chains = chains,
            cores = cores,
            iter = iter,
            warmup = warmup,
            thin = thin,
            control = list(adapt_delta = 0.99),
            file = "out/zinb_menv6")
Sys.time() -time0



# -lonlat -spp_richness
time0 <- Sys.time()
menv7 <- brm(bf(pnoctiluca_n ~
                 s(year, bs = "re") +               # Random effect
                 s(day_of_year, k = 3) +
                 s(timenorm, bs = "cc", k = 3) +
                 s(mld, k = 3) +
                 s(tmldR, k = 3) +
                 s(smld, k = 3) +
                 s(gvel, k = 3) +
                 offset(logvolume)),
            data = data,
            family = zero_inflated_negbinomial(),
            chains = chains,
            cores = cores,
            iter = iter,
            warmup = warmup,
            thin = thin,
            control = list(adapt_delta = 0.99),
            file = "out/zinb_menv7")
Sys.time() -time0






####################################################################



####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(menv1)
# plot(menv2)
# plot(menv3)
# plot(menv4)
# plot(menv5)
# plot(menv6)
# plot(menv7)




#####################################
# MODEL CROSSVALIDATION


# Put all models in a lsit:
mymodels <- list(menv4, menv7) # 1, 2 and 6 were removed because they were always the last ones

# Make a vector with our models:
model <- data.frame(model = c("menv4", "menv7"))

# Calculate K-fold crossvalidation values:

# Set the umber of k-fold tests (100 may be a better number):
n <- 50

# Loop the tests and save the outputs as .txt:
time0 <- Sys.time()
for(j in 1:n) {
  kfoldics <- c()
  
  for(i in 1:length(mymodels)) {
    
    # Run the k-folds:
    kfold <- brms::kfold(mymodels[[i]],
                         save_fits = T,
                         chains = chains,
                         cores = cores)
    
    # Extract the ic-values and put them in a vector:
    kfoldics <- c(kfoldics, kfold$estimates[3,1])
  }
  
  # Extract k-foldics of each model:
  kfolds <- data.frame(model = model,
                       kfoldic = kfoldics)
  # Outfile:
  write.table(kfolds, paste0("out/kfolds_menv_temp",j,".txt"), append = F, quote = F, sep = "\t", row.names = F, col.names = T)
}
Sys.time() -time0

# Load k-fold tables.
kfolds_menv_1 <- read.delim('out/kfolds_menv_1.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_2 <- read.delim('out/kfolds_menv_2.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_3 <- read.delim('out/kfolds_menv_3.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_4 <- read.delim('out/kfolds_menv_4.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_5 <- read.delim('out/kfolds_menv_5.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_6 <- read.delim('out/kfolds_menv_6.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_7 <- read.delim('out/kfolds_menv_7.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_8 <- read.delim('out/kfolds_menv_8.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_9 <- read.delim('out/kfolds_menv_9.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_10 <- read.delim('out/kfolds_menv_10.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_11 <- read.delim('out/kfolds_menv_11.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_12 <- read.delim('out/kfolds_menv_12.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_13 <- read.delim('out/kfolds_menv_13.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_14 <- read.delim('out/kfolds_menv_14.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_15 <- read.delim('out/kfolds_menv_15.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_16 <- read.delim('out/kfolds_menv_16.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_17 <- read.delim('out/kfolds_menv_17.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_18 <- read.delim('out/kfolds_menv_18.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_19 <- read.delim('out/kfolds_menv_19.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_20 <- read.delim('out/kfolds_menv_20.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_21 <- read.delim('out/kfolds_menv_21.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_22 <- read.delim('out/kfolds_menv_22.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_23 <- read.delim('out/kfolds_menv_23.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_24 <- read.delim('out/kfolds_menv_24.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_25 <- read.delim('out/kfolds_menv_25.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_26 <- read.delim('out/kfolds_menv_26.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_27 <- read.delim('out/kfolds_menv_27.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_28 <- read.delim('out/kfolds_menv_28.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_29 <- read.delim('out/kfolds_menv_29.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_30 <- read.delim('out/kfolds_menv_30.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_31 <- read.delim('out/kfolds_menv_31.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_32 <- read.delim('out/kfolds_menv_32.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_33 <- read.delim('out/kfolds_menv_33.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_34 <- read.delim('out/kfolds_menv_34.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_35 <- read.delim('out/kfolds_menv_35.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_36 <- read.delim('out/kfolds_menv_36.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_37 <- read.delim('out/kfolds_menv_37.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_38 <- read.delim('out/kfolds_menv_38.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_39 <- read.delim('out/kfolds_menv_39.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_40 <- read.delim('out/kfolds_menv_40.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_41 <- read.delim('out/kfolds_menv_41.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_42 <- read.delim('out/kfolds_menv_42.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_43 <- read.delim('out/kfolds_menv_43.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_44 <- read.delim('out/kfolds_menv_44.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_45 <- read.delim('out/kfolds_menv_45.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_46 <- read.delim('out/kfolds_menv_46.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_47 <- read.delim('out/kfolds_menv_47.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_48 <- read.delim('out/kfolds_menv_48.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_49 <- read.delim('out/kfolds_menv_49.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv_50 <- read.delim('out/kfolds_menv_50.txt', sep = '\t', header = T, stringsAsFactors = F)





# Put the kfold values in a table:
kfolds <- data.frame(kfolds_menv_1[,c(1,2)], kfolds_menv_2[,2], kfolds_menv_3[,2], kfolds_menv_4[,2], kfolds_menv_5[,2],
                     kfolds_menv_6[,2], kfolds_menv_7[,2], kfolds_menv_8[,2], kfolds_menv_9[,2], kfolds_menv_10[,2],
                     kfolds_menv_11[,2], kfolds_menv_12[,2], kfolds_menv_13[,2], kfolds_menv_14[,2], kfolds_menv_15[,2],
                     kfolds_menv_16[,2], kfolds_menv_17[,2], kfolds_menv_18[,2], kfolds_menv_19[,2], kfolds_menv_20[,2],
                     kfolds_menv_21[,2], kfolds_menv_22[,2], kfolds_menv_23[,2], kfolds_menv_24[,2], kfolds_menv_25[,2],
                     kfolds_menv_26[,2], kfolds_menv_27[,2], kfolds_menv_28[,2], kfolds_menv_29[,2], kfolds_menv_30[,2],
                     kfolds_menv_31[,2], kfolds_menv_32[,2], kfolds_menv_33[,2], kfolds_menv_34[,2], kfolds_menv_35[,2],
                     kfolds_menv_36[,2], kfolds_menv_37[,2], kfolds_menv_38[,2], kfolds_menv_39[,2], kfolds_menv_40[,2],
                     kfolds_menv_41[,2], kfolds_menv_42[,2], kfolds_menv_43[,2], kfolds_menv_44[,2], kfolds_menv_45[,2],
                     kfolds_menv_46[,2], kfolds_menv_47[,2], kfolds_menv_48[,2], kfolds_menv_49[,2], kfolds_menv_50[,2]) 

# Take the average:
kfolds$kfoldic <- rowMeans(kfolds[,2:51], na.rm = T)



# Compare ICs of each model:
time0 <- Sys.time()
#waics <- c(waic(menv)$waic, waic(menv3)$waic, waic(menv4)$waic, waic(menv5)$waic, waic(menv7)$waic)

#loos <- c(loo(menv)$looic, loo(menv3)$looic, loo(menv4)$looic, loo(menv5)$looic, loo(menv7)$looic)

R2s <- c(bayes_R2(menv)[1], bayes_R2(menv3)[1], bayes_R2(menv4)[1], bayes_R2(menv5)[1], bayes_R2(menv7)[1])

model_ics_env <- data.frame(model = model,
#                          waic = waics,
#                          loo = loos,
                          kfoldic = kfolds$kfoldic, 
                          R2 = round(R2s, 3))[order(kfolds$kfoldic),]
Sys.time() -time0




# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_env, "out/model_ics_env_4.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)



# Model menv4 (no tmld) was the best.
# Run model selectin on this one:

# menv4
menv4

# We will skipp over some of the models we already know won't be good:
# menv41, menv42, 


# -lonlat -tlmd -day
time0 <- Sys.time()
menv41 <- brm(bf(pnoctiluca_n ~
                   s(year, bs = "re") +               # Random effect
                   s(timenorm, bs = "cc", k = 3) +
                   s(mld, k = 3) +
                   s(smld, k = 3) +
                   s(gvel, k = 3) +
                   s(spp_richness, k = 3) +
                   offset(logvolume)),
              data = data,
              family = zero_inflated_negbinomial(),
              chains = chains,
              cores = cores,
              iter = iter,
              warmup = warmup,
              thin = thin,
              control = list(adapt_delta = 0.99),
              file = "out/zinb_menv41")
Sys.time() -time0


# -lonlat -tlmd -timenorm
time0 <- Sys.time()
menv42 <- brm(bf(pnoctiluca_n ~
                  s(year, bs = "re") +               # Random effect
                  s(day_of_year, k = 3) +
                  s(mld, k = 3) +
                  s(smld, k = 3) +
                  s(gvel, k = 3) +
                  s(spp_richness, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv42")
Sys.time() -time0


# -lonlat -tlmd -mld
time0 <- Sys.time()
menv43 <- brm(bf(pnoctiluca_n ~
                  s(year, bs = "re") +               # Random effect
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(smld, k = 3) +
                  s(gvel, k = 3) +
                  s(spp_richness, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv43")
Sys.time() -time0


# -lonlat -tlmd -smld
time0 <- Sys.time()
menv44 <- brm(bf(pnoctiluca_n ~
                  s(year, bs = "re") +               # Random effect
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(mld, k = 3) +
                  s(gvel, k = 3) +
                  s(spp_richness, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv44")
Sys.time() -time0



# -lonlat -tlmd -gvel
time0 <- Sys.time()
menv45 <- brm(bf(pnoctiluca_n ~
                  s(year, bs = "re") +               # Random effect
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(mld, k = 3) +
                  s(smld, k = 3) +
                  s(spp_richness, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv45")
Sys.time() -time0


# -lonlat -tlmd -spp_richness
time0 <- Sys.time()
menv46 <- brm(bf(pnoctiluca_n ~
                  s(year, bs = "re") +               # Random effect
                  s(day_of_year, k = 3) +
                  s(timenorm, bs = "cc", k = 3) +
                  s(mld, k = 3) +
                  s(smld, k = 3) +
                  s(gvel, k = 3) +
                  offset(logvolume)),
             data = data,
             family = zero_inflated_negbinomial(),
             chains = chains,
             cores = cores,
             iter = iter,
             warmup = warmup,
             thin = thin,
             control = list(adapt_delta = 0.99),
             file = "out/zinb_menv46")
Sys.time() -time0








####################################################################



####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(menv41)
# plot(menv42)
# plot(menv43)
# plot(menv44)
# plot(menv45)
# plot(menv46)




#####################################
# MODEL CROSSVALIDATION


# Put all models in a lsit:
mymodels <- list(menv4, menv43, menv44, menv45, menv46)

# Make a vector with our models:
model <- data.frame(model = c("menv4", "menv43", "menv44", "menv45", "menv46"))

# Calculate K-fold crossvalidation values:

# Set the umber of k-fold tests (10 may be a better number):
n <- 50

# Loop the tests and save the outputs as .txt:
time0 <- Sys.time()
for(j in 1:n) {
  kfoldics <- c()
  
  for(i in 1:length(mymodels)) {
    
    # Run the k-folds:
    kfold <- brms::kfold(mymodels[[i]],
                         save_fits = T,
                         chains = chains,
                         cores = cores)
    
    # Extract the ic-values and put them in a vector:
    kfoldics <- c(kfoldics, kfold$estimates[3,1])
  }
  
  # Extract k-foldics of each model:
  kfolds <- data.frame(model = model,
                       kfoldic = kfoldics)
  # Outfile:
  write.table(kfolds, paste0("out/kfolds_menv4_",j,".txt"), append = F, quote = F, sep = "\t", row.names = F, col.names = T)
}
Sys.time() -time0

# Load k-fold tables.
kfolds_menv4_1 <- read.delim('out/kfolds_menv4_1.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_2 <- read.delim('out/kfolds_menv4_2.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_3 <- read.delim('out/kfolds_menv4_3.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_4 <- read.delim('out/kfolds_menv4_4.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_5 <- read.delim('out/kfolds_menv4_5.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_6 <- read.delim('out/kfolds_menv4_6.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_7 <- read.delim('out/kfolds_menv4_7.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_8 <- read.delim('out/kfolds_menv4_8.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_9 <- read.delim('out/kfolds_menv4_9.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_10 <- read.delim('out/kfolds_menv4_10.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_11 <- read.delim('out/kfolds_menv4_11.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_12 <- read.delim('out/kfolds_menv4_12.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_13 <- read.delim('out/kfolds_menv4_13.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_14 <- read.delim('out/kfolds_menv4_14.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_15 <- read.delim('out/kfolds_menv4_15.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_16 <- read.delim('out/kfolds_menv4_16.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_17 <- read.delim('out/kfolds_menv4_17.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_18 <- read.delim('out/kfolds_menv4_18.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_19 <- read.delim('out/kfolds_menv4_19.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_20 <- read.delim('out/kfolds_menv4_20.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_21 <- read.delim('out/kfolds_menv4_21.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_22 <- read.delim('out/kfolds_menv4_22.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_23 <- read.delim('out/kfolds_menv4_23.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_24 <- read.delim('out/kfolds_menv4_24.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_25 <- read.delim('out/kfolds_menv4_25.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_26 <- read.delim('out/kfolds_menv4_26.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_27 <- read.delim('out/kfolds_menv4_27.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_28 <- read.delim('out/kfolds_menv4_28.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_29 <- read.delim('out/kfolds_menv4_29.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_30 <- read.delim('out/kfolds_menv4_30.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_31 <- read.delim('out/kfolds_menv4_31.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_32 <- read.delim('out/kfolds_menv4_32.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_33 <- read.delim('out/kfolds_menv4_33.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_34 <- read.delim('out/kfolds_menv4_34.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_35 <- read.delim('out/kfolds_menv4_35.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_36 <- read.delim('out/kfolds_menv4_36.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_37 <- read.delim('out/kfolds_menv4_37.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_38 <- read.delim('out/kfolds_menv4_38.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_39 <- read.delim('out/kfolds_menv4_39.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_40 <- read.delim('out/kfolds_menv4_40.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_41 <- read.delim('out/kfolds_menv4_41.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_42 <- read.delim('out/kfolds_menv4_42.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_43 <- read.delim('out/kfolds_menv4_43.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_44 <- read.delim('out/kfolds_menv4_44.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_45 <- read.delim('out/kfolds_menv4_45.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_46 <- read.delim('out/kfolds_menv4_46.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_47 <- read.delim('out/kfolds_menv4_47.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_48 <- read.delim('out/kfolds_menv4_48.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_49 <- read.delim('out/kfolds_menv4_49.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv4_50 <- read.delim('out/kfolds_menv4_50.txt', sep = '\t', header = T, stringsAsFactors = F)



# Put the kfold values in a table:
kfolds <- data.frame(kfolds_menv4_1[,c(1,2)], kfolds_menv4_2[,2], kfolds_menv4_3[,2], kfolds_menv4_4[,2], kfolds_menv4_5[,2],
                     kfolds_menv4_6[,2], kfolds_menv4_7[,2], kfolds_menv4_8[,2], kfolds_menv4_9[,2], kfolds_menv4_10[,2],
                     kfolds_menv4_11[,2], kfolds_menv4_12[,2], kfolds_menv4_13[,2], kfolds_menv4_14[,2], kfolds_menv4_15[,2],
                     kfolds_menv4_16[,2], kfolds_menv4_17[,2], kfolds_menv4_18[,2], kfolds_menv4_19[,2], kfolds_menv4_11[,2],
                     kfolds_menv4_21[,2], kfolds_menv4_22[,2], kfolds_menv4_23[,2], kfolds_menv4_24[,2], kfolds_menv4_25[,2],
                     kfolds_menv4_26[,2], kfolds_menv4_27[,2], kfolds_menv4_28[,2], kfolds_menv4_29[,2], kfolds_menv4_30[,2],
                     kfolds_menv4_31[,2], kfolds_menv4_32[,2], kfolds_menv4_33[,2], kfolds_menv4_34[,2], kfolds_menv4_35[,2],
                     kfolds_menv4_36[,2], kfolds_menv4_37[,2], kfolds_menv4_38[,2], kfolds_menv4_39[,2], kfolds_menv4_40[,2],
                     kfolds_menv4_41[,2], kfolds_menv4_42[,2], kfolds_menv4_43[,2], kfolds_menv4_44[,2], kfolds_menv4_45[,2],
                     kfolds_menv4_46[,2], kfolds_menv4_47[,2], kfolds_menv4_48[,2], kfolds_menv4_49[,2], kfolds_menv4_50[,2]) 

# Take the average:
kfolds$kfoldic <- rowMeans(kfolds[,2:51], na.rm = T)



# Compare ICs of each model:
time0 <- Sys.time()
# waics <- c(waic(menv41)$waic, waic(menv43)$waic, waic(menv44)$waic, waic(menv45)$waic, waic(menv46)$waic)

# loos <- c(loo(menv41)$looic,  loo(menv43)$looic, loo(menv44)$looic, loo(menv45)$looic, loo(menv46)$looic)

R2s <- c(bayes_R2(menv4)[1], bayes_R2(menv43)[1], bayes_R2(menv44)[1], bayes_R2(menv45)[1], bayes_R2(menv46)[1])

model_ics_env <- data.frame(model = model,
                            # waic = waics,
                            # loo = loos,
                            kfoldic = kfolds$kfoldic, 
                            R2 = round(R2s, 3))[order(kfolds$kfoldic),]
Sys.time() -time0




# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_env, "out/model_ics_env4_3.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)




##################################################################################################
# We pick menv44 and do further selection from here:

menv44

# -lonlat -tlmd -smld -mld
time0 <- Sys.time()
menv441 <- brm(bf(pnoctiluca_n ~
                   s(year, bs = "re") +               # Random effect
                   s(day_of_year, k = 3) +
                   s(timenorm, bs = "cc", k = 3) +
                   s(gvel, k = 3) +
                   s(spp_richness, k = 3) +
                   offset(logvolume)),
              data = data,
              family = zero_inflated_negbinomial(),
              chains = chains,
              cores = cores,
              iter = iter,
              warmup = warmup,
              thin = thin,
              control = list(adapt_delta = 0.99),
              file = "out/zinb_menv441")
Sys.time() -time0




# -lonlat -tlmd -smld -gvel
time0 <- Sys.time()
menv442 <- brm(bf(pnoctiluca_n ~
                   s(year, bs = "re") +               # Random effect
                   s(day_of_year, k = 3) +
                   s(timenorm, bs = "cc", k = 3) +
                   s(mld, k = 3) +
                   s(spp_richness, k = 3) +
                   offset(logvolume)),
              data = data,
              family = zero_inflated_negbinomial(),
              chains = chains,
              cores = cores,
              iter = iter,
              warmup = warmup,
              thin = thin,
              control = list(adapt_delta = 0.99),
              file = "out/zinb_menv442")
Sys.time() -time0




# -lonlat -tlmd -smld -spp_richness
time0 <- Sys.time()
menv443 <- brm(bf(pnoctiluca_n ~
                   s(year, bs = "re") +               # Random effect
                   s(day_of_year, k = 3) +
                   s(timenorm, bs = "cc", k = 3) +
                   s(mld, k = 3) +
                   s(gvel, k = 3) +
                   offset(logvolume)),
              data = data,
              family = zero_inflated_negbinomial(),
              chains = chains,
              cores = cores,
              iter = iter,
              warmup = warmup,
              thin = thin,
              control = list(adapt_delta = 0.99),
              file = "out/zinb_menv443")
Sys.time() -time0




####################################################################



####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(menv441)
# plot(menv442)
# plot(menv443)




#####################################
# MODEL CROSSVALIDATION


# Put all models in a lsit:
mymodels <- list(menv44, menv441, menv442, menv443)

# Make a vector with our models:
model <- data.frame(model = c("menv44", "menv441", "menv442", "menv443"))

# Calculate K-fold crossvalidation values:

# Set the umber of k-fold tests (10 may be a better number):
n <- 50

# Loop the tests and save the outputs as .txt:
time0 <- Sys.time()
for(j in 1:n) {
  kfoldics <- c()
  
  for(i in 1:length(mymodels)) {
    
    # Run the k-folds:
    kfold <- brms::kfold(mymodels[[i]],
                         save_fits = T,
                         chains = chains,
                         cores = cores)
    
    # Extract the ic-values and put them in a vector:
    kfoldics <- c(kfoldics, kfold$estimates[3,1])
  }
  
  # Extract k-foldics of each model:
  kfolds <- data.frame(model = model,
                       kfoldic = kfoldics)
  # Outfile:
  write.table(kfolds, paste0("out/kfolds_menv44_",j,".txt"), append = F, quote = F, sep = "\t", row.names = F, col.names = T)
}
Sys.time() -time0


# Load k-fold tables.
kfolds_menv44_1 <- read.delim('out/kfolds_menv44_1.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_2 <- read.delim('out/kfolds_menv44_2.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_3 <- read.delim('out/kfolds_menv44_3.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_4 <- read.delim('out/kfolds_menv44_4.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_5 <- read.delim('out/kfolds_menv44_5.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_6 <- read.delim('out/kfolds_menv44_6.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_7 <- read.delim('out/kfolds_menv44_7.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_8 <- read.delim('out/kfolds_menv44_8.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_9 <- read.delim('out/kfolds_menv44_9.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_10 <- read.delim('out/kfolds_menv44_10.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_11 <- read.delim('out/kfolds_menv44_11.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_12 <- read.delim('out/kfolds_menv44_12.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_13 <- read.delim('out/kfolds_menv44_13.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_14 <- read.delim('out/kfolds_menv44_14.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_15 <- read.delim('out/kfolds_menv44_15.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_16 <- read.delim('out/kfolds_menv44_16.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_17 <- read.delim('out/kfolds_menv44_17.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_18 <- read.delim('out/kfolds_menv44_18.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_19 <- read.delim('out/kfolds_menv44_19.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_20 <- read.delim('out/kfolds_menv44_20.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_21 <- read.delim('out/kfolds_menv44_21.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_22 <- read.delim('out/kfolds_menv44_22.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_23 <- read.delim('out/kfolds_menv44_23.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_24 <- read.delim('out/kfolds_menv44_24.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_25 <- read.delim('out/kfolds_menv44_25.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_26 <- read.delim('out/kfolds_menv44_26.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_27 <- read.delim('out/kfolds_menv44_27.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_28 <- read.delim('out/kfolds_menv44_28.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_29 <- read.delim('out/kfolds_menv44_29.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_30 <- read.delim('out/kfolds_menv44_30.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_31 <- read.delim('out/kfolds_menv44_31.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_32 <- read.delim('out/kfolds_menv44_32.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_33 <- read.delim('out/kfolds_menv44_33.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_34 <- read.delim('out/kfolds_menv44_34.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_35 <- read.delim('out/kfolds_menv44_35.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_36 <- read.delim('out/kfolds_menv44_36.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_37 <- read.delim('out/kfolds_menv44_37.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_38 <- read.delim('out/kfolds_menv44_38.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_39 <- read.delim('out/kfolds_menv44_39.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_40 <- read.delim('out/kfolds_menv44_40.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_41 <- read.delim('out/kfolds_menv44_41.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_42 <- read.delim('out/kfolds_menv44_42.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_43 <- read.delim('out/kfolds_menv44_43.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv44_44 <- read.delim('out/kfolds_menv44_44.txt', sep = '\t', header = T, stringsAsFactors = F)
# kfolds_menv43_45 <- read.delim('out/kfolds_menv44_45.txt', sep = '\t', header = T, stringsAsFactors = F)
# kfolds_menv43_46 <- read.delim('out/kfolds_menv44_46.txt', sep = '\t', header = T, stringsAsFactors = F)
# kfolds_menv43_47 <- read.delim('out/kfolds_menv44_47.txt', sep = '\t', header = T, stringsAsFactors = F)
# kfolds_menv43_48 <- read.delim('out/kfolds_menv44_48.txt', sep = '\t', header = T, stringsAsFactors = F)
# kfolds_menv43_49 <- read.delim('out/kfolds_menv44_49.txt', sep = '\t', header = T, stringsAsFactors = F)
# kfolds_menv43_50 <- read.delim('out/kfolds_menv44_50.txt', sep = '\t', header = T, stringsAsFactors = F)



# Put the kfold values in a table:
kfolds <- data.frame(kfolds_menv44_1[,c(1,2)], kfolds_menv44_2[,2], kfolds_menv44_3[,2], kfolds_menv44_4[,2], kfolds_menv44_5[,2],
                     kfolds_menv44_6[,2], kfolds_menv44_7[,2], kfolds_menv44_8[,2], kfolds_menv44_9[,2], kfolds_menv44_10[,2],
                     kfolds_menv44_11[,2], kfolds_menv44_12[,2], kfolds_menv44_13[,2], kfolds_menv44_14[,2], kfolds_menv44_15[,2],
                     kfolds_menv44_16[,2], kfolds_menv44_17[,2], kfolds_menv44_18[,2], kfolds_menv44_19[,2], kfolds_menv44_20[,2],
                     kfolds_menv44_21[,2], kfolds_menv44_22[,2], kfolds_menv44_23[,2], kfolds_menv44_24[,2], kfolds_menv44_25[,2],
                     kfolds_menv44_26[,2], kfolds_menv44_27[,2], kfolds_menv44_28[,2], kfolds_menv44_29[,2], kfolds_menv44_30[,2],
                     kfolds_menv44_31[,2], kfolds_menv44_32[,2], kfolds_menv44_33[,2], kfolds_menv44_34[,2], kfolds_menv44_35[,2],
                     kfolds_menv44_36[,2], kfolds_menv44_37[,2], kfolds_menv44_38[,2], kfolds_menv44_39[,2], kfolds_menv44_40[,2],
                     kfolds_menv44_41[,2], kfolds_menv44_42[,2], kfolds_menv44_43[,2], kfolds_menv44_44[,2]) 

# Take the average:
kfolds$kfoldic <- rowMeans(kfolds[,2:45], na.rm = T)



# Compare ICs of each model:
time0 <- Sys.time()
# waics <- c(waic(menv44)$waic, waic(menv441)$waic, waic(menv442)$waic, waic(menv443)$waic)

# loos <- c(loo(menv44)$looic, loo(menv441)$looic, loo(menv442)$looic, loo(menv443)$looic, loo(menv444)$looic)

R2s <- c(bayes_R2(menv44)[1], bayes_R2(menv441)[1], bayes_R2(menv442)[1], bayes_R2(menv443)[1])

model_ics_env <- data.frame(model = model,
#                            waic = waics,
#                            loo = loos,
                            kfoldic = kfolds$kfoldic, 
                            R2 = round(R2s, 3))[order(kfolds$kfoldic),]
Sys.time() -time0




# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_env, "out/model_ics_env44.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)



# The best model was menv442 (without gvel)
# Let's continue selecting this model

menv442



# -lonlat -tlmd -smld -gvel -mld
time0 <- Sys.time()
menv4421 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(spp_richness, k = 3) +
                    offset(logvolume)),
               data = data,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv4421")
Sys.time() -time0




# -lonlat -tlmd -smld -gvel -spp_richness
time0 <- Sys.time()
menv4422 <- brm(bf(pnoctiluca_n ~
                    s(year, bs = "re") +               # Random effect
                    s(day_of_year, k = 3) +
                    s(timenorm, bs = "cc", k = 3) +
                    s(mld, k = 3) +
                    offset(logvolume)),
               data = data,
               family = zero_inflated_negbinomial(),
               chains = chains,
               cores = cores,
               iter = iter,
               warmup = warmup,
               thin = thin,
               control = list(adapt_delta = 0.99),
               file = "out/zinb_menv4422")
Sys.time() -time0





####################################################################



####################################################################
# CHECK MIXING AND POSTERIOR DISTRIBUTION:


# plot(menv4421)
# plot(menv4422)




#####################################
# MODEL CROSSVALIDATION


# Put all models in a lsit:
mymodels <- list(menv442, menv4421, menv4422)

# Make a vector with our models:
model <- data.frame(model = c("menv442", "menv4421", "menv4422"))

# Calculate K-fold crossvalidation values:

# Set the umber of k-fold tests (10 may be a better number):
n <- 50

# Loop the tests and save the outputs as .txt:
time0 <- Sys.time()
for(j in 1:n) {
  kfoldics <- c()
  
  for(i in 1:length(mymodels)) {
    
    # Run the k-folds:
    kfold <- brms::kfold(mymodels[[i]],
                         save_fits = T,
                         chains = chains,
                         cores = cores)
    
    # Extract the ic-values and put them in a vector:
    kfoldics <- c(kfoldics, kfold$estimates[3,1])
  }
  
  # Extract k-foldics of each model:
  kfolds <- data.frame(model = model,
                       kfoldic = kfoldics)
  # Outfile:
  write.table(kfolds, paste0("out/kfolds_menv442_",j,".txt"), append = F, quote = F, sep = "\t", row.names = F, col.names = T)
}
Sys.time() -time0

# Load k-fold tables.
kfolds_menv442_1 <- read.delim('out/kfolds_menv442_1.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_2 <- read.delim('out/kfolds_menv442_2.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_3 <- read.delim('out/kfolds_menv442_3.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_4 <- read.delim('out/kfolds_menv442_4.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_5 <- read.delim('out/kfolds_menv442_5.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_6 <- read.delim('out/kfolds_menv442_6.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_7 <- read.delim('out/kfolds_menv442_7.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_8 <- read.delim('out/kfolds_menv442_8.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_9 <- read.delim('out/kfolds_menv442_9.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_10 <- read.delim('out/kfolds_menv442_10.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_11 <- read.delim('out/kfolds_menv442_11.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_12 <- read.delim('out/kfolds_menv442_12.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_13 <- read.delim('out/kfolds_menv442_13.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_14 <- read.delim('out/kfolds_menv442_14.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_15 <- read.delim('out/kfolds_menv442_15.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_16 <- read.delim('out/kfolds_menv442_16.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_17 <- read.delim('out/kfolds_menv442_17.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_18 <- read.delim('out/kfolds_menv442_18.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_19 <- read.delim('out/kfolds_menv442_19.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_20 <- read.delim('out/kfolds_menv442_20.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_21 <- read.delim('out/kfolds_menv442_21.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_22 <- read.delim('out/kfolds_menv442_22.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_23 <- read.delim('out/kfolds_menv442_23.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_24 <- read.delim('out/kfolds_menv442_24.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_25 <- read.delim('out/kfolds_menv442_25.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_26 <- read.delim('out/kfolds_menv442_26.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_27 <- read.delim('out/kfolds_menv442_27.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_28 <- read.delim('out/kfolds_menv442_28.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_29 <- read.delim('out/kfolds_menv442_29.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_30 <- read.delim('out/kfolds_menv442_30.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_31 <- read.delim('out/kfolds_menv442_31.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_32 <- read.delim('out/kfolds_menv442_32.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_33 <- read.delim('out/kfolds_menv442_33.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_34 <- read.delim('out/kfolds_menv442_34.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_35 <- read.delim('out/kfolds_menv442_35.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_36 <- read.delim('out/kfolds_menv442_36.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_37 <- read.delim('out/kfolds_menv442_37.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_38 <- read.delim('out/kfolds_menv442_38.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_39 <- read.delim('out/kfolds_menv442_39.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_40 <- read.delim('out/kfolds_menv442_40.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_41 <- read.delim('out/kfolds_menv442_41.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_42 <- read.delim('out/kfolds_menv442_42.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_43 <- read.delim('out/kfolds_menv442_43.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_44 <- read.delim('out/kfolds_menv442_44.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_45 <- read.delim('out/kfolds_menv442_45.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_46 <- read.delim('out/kfolds_menv442_46.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_47 <- read.delim('out/kfolds_menv442_47.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_48 <- read.delim('out/kfolds_menv442_48.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_49 <- read.delim('out/kfolds_menv442_49.txt', sep = '\t', header = T, stringsAsFactors = F)
kfolds_menv442_50 <- read.delim('out/kfolds_menv442_50.txt', sep = '\t', header = T, stringsAsFactors = F)



# Put the kfold values in a table:
kfolds <- data.frame(kfolds_menv454_1[,c(1,2)], kfolds_menv454_2[,2], kfolds_menv454_3[,2], kfolds_menv454_4[,2], kfolds_menv454_5[,2],
                     kfolds_menv454_6[,2], kfolds_menv454_7[,2], kfolds_menv454_8[,2], kfolds_menv454_9[,2], kfolds_menv454_10[,2],
                     kfolds_menv454_11[,2], kfolds_menv454_12[,2], kfolds_menv454_13[,2], kfolds_menv454_14[,2], kfolds_menv454_15[,2],
                     kfolds_menv454_16[,2], kfolds_menv454_17[,2], kfolds_menv454_18[,2], kfolds_menv454_19[,2], kfolds_menv454_20[,2],
                     kfolds_menv454_21[,2], kfolds_menv454_22[,2], kfolds_menv454_23[,2], kfolds_menv454_24[,2], kfolds_menv454_25[,2],
                     kfolds_menv454_26[,2], kfolds_menv454_27[,2], kfolds_menv454_28[,2], kfolds_menv454_29[,2], kfolds_menv454_30[,2],
                     kfolds_menv454_31[,2], kfolds_menv454_32[,2], kfolds_menv454_33[,2], kfolds_menv454_34[,2], kfolds_menv454_35[,2],
                     kfolds_menv454_36[,2], kfolds_menv454_37[,2], kfolds_menv454_38[,2], kfolds_menv454_39[,2], kfolds_menv454_40[,2],
                     kfolds_menv454_41[,2], kfolds_menv454_42[,2], kfolds_menv454_43[,2], kfolds_menv454_44[,2], kfolds_menv454_45[,2],
                     kfolds_menv454_46[,2], kfolds_menv454_47[,2], kfolds_menv454_48[,2], kfolds_menv454_49[,2], kfolds_menv454_50[,2]) 

# Take the average:
kfolds$kfoldic <- rowMeans(kfolds[,2:51], na.rm = T)



# Compare ICs of each model:
time0 <- Sys.time()
# waics <- c(waic(menv442)$waic, waic(menv4421)$waic, waic(menv4422)$waic)

# loos <- c(loo(menv442)$looic, loo(menv4421)$looic, loo(menv4422)$looic)

R2s <- c(bayes_R2(menv442)[1], bayes_R2(menv4421)[1], bayes_R2(menv4422)[1])

model_ics_env <- data.frame(model = model,
#                            waic = waics,
#                            loo = loos,
                            kfoldic = kfolds$kfoldic, 
                            R2 = round(R2s, 3))[order(kfolds$kfoldic),]
Sys.time() -time0




# Outfile ics at 10000 iterations to .txt:
write.table(model_ics_env, "out/model_ics_env442.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)


# The first result was:
model_ics_env



# We continue doing model selection on menv4544:
# model     waic      loo  kfoldic    R2
# 4 menv4544 4961.201 4963.087 4973.796 0.322
# 3 menv4543 4963.260 4963.853 4989.596 0.298
# 2 menv4542 4985.917 4986.898 5003.984 0.196
# 1 menv4541 4994.674 4997.102 5016.444 0.210

# Butmenv4544 was actually the same as menv454.













###########################################################################################
# MODEL OUTPUT


#
##
###
####
#####    ---->   DO THIS AFTER MODEL SELECTION!!   <----
####
###
##
#



# Summary output:

# summary(m0)
# summary(myr)
# summary(menv)
# summary(menvyr)
# summary(m1)
# summary(m2)
# summary(m3)
# summary(m4)
# summary(m5)
# summary(m6)



#####################################
# PLOT SMOOTHS AND MARINGAL EFFECTS:

# # Marginal smooths:
# ms0 <- marginal_smooths(m0)
# msyr <- marginal_smooths(myr)
# msenv <- marginal_smooths(menv)
# menvyr <- marginal_smooths(menvyr)
# ms3 <- marginal_smooths(m3)



# # Marginal effects:
# em0 <- marginal_effects(m0)
# emyr <- marginal_effects(myr)
# emenv <- marginal_effects(menv)
# emenvyr <- marginal_effects(menvyr)
# em3 <- marginal_effects(m3)



# # Plot marginal smooths:
# # m0:
# png(filename = "plots/m0/marginal_smooth_latlon_m0.png", width = 25, height = 20, units = "cm", res = 200)
# plot(ms0, ask = F)[1]
# dev.off()
# 
# png(filename = "plots/m0/marginal_smooth_day_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(ms0, ask = F)[2]
# dev.off()
# 
# png(filename = "plots/m0/marginal_smooth_time_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(ms0, ask = F)[3]
# dev.off()
# 
# png(filename = "plots/m0/marginal_smooth_tmldR_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(ms0, ask = F)[4]
# dev.off()
# 
# 
# 
# # m3:
# png(filename = "plots/m3/marginal_smooth_latlon_m3.png", width = 25, height = 20, units = "cm", res = 200)
# plot(ms3, ask = F)[1]
# dev.off()
# 
# png(filename = "plots/m3/marginal_smooth_day_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(ms3, ask = F)[2]
# dev.off()
# 
# png(filename = "plots/m3/marginal_smooth_time_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(ms3, ask = F)[3]
# dev.off()
# 
# png(filename = "plots/m3/marginal_smooth_tmldR_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(ms3, ask = F)[4]
# dev.off()



 
# # Plot marginal effects:
# 
# menvyr
png(filename = "plots/m0/marginal_effects_day_menvyr.png", width = 10, height = 6, units = "cm", res = 200)
plot(emenvyr, ask = F)[1]
dev.off()

png(filename = "plots/m0/marginal_effects_time_menvyr.png", width = 10, height = 8, units = "cm", res = 200)
plot(emenvyr, ask = F)[2]
dev.off()

png(filename = "plots/m0/marginal_effects_mld_menvyr.png", width = 10, height = 8, units = "cm", res = 200)
plot(emenvyr, ask = F)[3]
dev.off()

png(filename = "plots/m0/marginal_effects_tmldR_menvyr.png", width = 10, height = 8, units = "cm", res = 200)
plot(emenvyr, ask = F)[4]
dev.off()

png(filename = "plots/m0/marginal_effects_smld_menvyr.png", width = 10, height = 8, units = "cm", res = 200)
plot(emenvyr, ask = F)[5]
dev.off()

png(filename = "plots/m0/marginal_effects_gvel_menvyr.png", width = 10, height = 8, units = "cm", res = 200)
plot(emenvyr, ask = F)[6]
dev.off()



# # m0:
# png(filename = "plots/m0/marginal_effects_smld_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[1]
# dev.off()
# 
# png(filename = "plots/m0/marginal_effects_year_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[2]
# dev.off()
# 
# png(filename = "plots/m0/marginal_effects_mld_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[3]
# dev.off()
# 
# png(filename = "plots/m0/marginal_effects_lon_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[4]
# dev.off()
# 
# png(filename = "plots/m0/marginal_effects_lat_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[5]
# dev.off()
# 
# png(filename = "plots/m0/marginal_effects_day_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[9]
# dev.off()
# 
# 
# png(filename = "plots/m0/marginal_effects_time_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[10]
# dev.off()
# 
# png(filename = "plots/m0/marginal_effects_tmldR_m0.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em0, ask = F)[11]
# dev.off()
# 
# 
# 
# # m3:
# png(filename = "plots/m3/marginal_effects_year_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[1]
# dev.off()
# 
# png(filename = "plots/m3/marginal_effects_mld_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[2]
# dev.off()
# 
# png(filename = "plots/m3/marginal_effects_lon_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[3]
# dev.off()
# 
# png(filename = "plots/m3/marginal_effects_lat_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[4]
# dev.off()
# 
# png(filename = "plots/m3/marginal_effects_day_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[8]
# dev.off()
# 
# png(filename = "plots/m3/marginal_effects_time_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[9]
# dev.off()
# 
# png(filename = "plots/m3/marginal_effects_tmldR_m3.png", width = 15, height = 10, units = "cm", res = 200)
# plot(em3, ask = F)[10]
# dev.off()



# END OF PLOTTING
##############################################################################################






# Model validation indexes:

# Bayesian R squared:
# For GLM:
bayes_R2(mfinal)  
# 0.4764794


# Wikipedia R2:
sstot <- sum((data$pnoctiluca_n - fitted(mfinal))^2)
ssres <- sum((data$pnoctiluca_n - fitted(mfinal)[,1])^2)
ssreg <- sum((fitted(mfinal)[,1] - mean(data$pnoctiluca_n))^2)
R2 <- 1 - (ssres / sstot)
R2


totalvar  <- var(data$pnoctiluca_n)
residualvar <- var(data$pnoctiluca_n - fitted(mfinal)[,1])

1 - residualvar / totalvar




# Fitted values vs real values:
plot(fitted(mfinal)[,1], data$pnoctiluca_n)
plot(log(fitted(mfinal)[,1] + 1), log(data$pnoctiluca_n  + 1))

sample(data$pnoctiluca_n)




# My calculation:
ssres <- sum((data$pnoctiluca_n - fitted(mfinal)[,1])^2)
random_ssres <- sum((sample(data$pnoctiluca_n) - fitted(mfinal)[,1])^2)

my_cross <- 1 - (ssres / random_ssres)
my_cross

# Do logarithms:
logssres <- sum((log(data$pnoctiluca_n + 1) - log(fitted(mfinal)[,1]) + 1)^2)
lograndom_ssres <- sum((log(sample(data$pnoctiluca_n) + 1) - log(fitted(mfinal)[,1]) + 1)^2)

logmy_cross <- 1 - (logssres / lograndom_ssres)
logmy_cross


myfits <- fitted(mfinal)[,1]
myobs <- data$pnoctiluca_n
myfitslog <- log(myfits + 1)
myobslog <- log(myobs + 1)

temp <- data.frame(myfits, myobs, myfitslog, myobslog)

ggplot(data = temp, aes(x = myobs, y = myfits)) +
  geom_point() + 
  geom_smooth(method = "lm")

ggplot(data = temp, aes(x = myobslog, y = myfitslog)) +
  geom_point() + 
  geom_smooth(method = "lm")




# K-fold corss-validation:

# http://mc-stan.org/loo/articles/loo2-weights.html
# http://mc-stan.org/rstanarm/reference/loo.stanreg.html

waic1 <- waic(mfinal)$estimates[3,1]

waic1

loo1 <- loo(mfinal)

model_weights(mfinal, weights = "loo")

kfold1 <- brms::kfold(mfinal,
                      save_fits = T,
                      chains = chains,
                      cores = cores)

kfold1$estimates
# Estimate        SE
# elpd_kfold -3041.169  79.64505
# p_kfold           NA        NA
# kfoldic     6082.338 159.29011


# perform k-fold cross validation
rmse <- function(y, yrep) {
  yrep_mean <- colMeans(yrep)
  sqrt(mean((yrep_mean - y)^2))
}


# predict responses and evaluate the loss
kfp <- kfold_predict(kfold1)
rmse(y = kfp$y, yrep = kfp$yrep)




# Manually:

# We want to 2 dfs that contain randomly subsetted 80% & 20% of the data
# We thhen want to use the 80% df to run the model
# And use the model output to predict (fitted) the remaining 20% of values
# We then can crossvalidate the 

# What are the 80% and 20% of our data?
0.8 * nrow(data) ; 0.2 * nrow(data)
# 436 ; 109

ids_train <- sample(data$id_operation, 436)

df_train <- data %>%
  filter(id_operation %in% ids_train)
df_test <- data %>%
  filter(!(id_operation %in% ids_train))

mcross <- brm(bf(pnoctiluca_n ~
                   s(lon, lat, k = 15, by = year) +
                   day_of_year +
                   s(timenorm, bs = "cc", k = 3) +
                   smld +
                   year +
                   mld +
                   offset(logvolume)),
              data = df_train,
              family = zero_inflated_negbinomial(),
              chains = chains,
              cores = cores,
              iter = iter,
              warmup = warmup,
              thin = thin,
              control = list(adapt_delta = 0.99),
              file = "out/zinb_mcross")

fitted(mcross, newdata = df_preds)




#######################################
# Let's plot the prediction maps
file.edit("C:/Users/Daniel/Google Drive/phd/0PhD/Projects/ephyrae/models/additive_zinb_bayesian/GAM_zinb_bayesian_predictions.R")
# file.edit("C:/Users/usuario/Google Drive/phd/0PhD/Projects/ephyrae/models/additive_zinb_bayesian/GAM_zinb_bayesian_predictions.R")


# END OF BAYESIAN MODELING
######################################






##############
# NEXT STEPS:

# 1. Add geostrophic variable

# 2. Fit the same model with a Bernulli presence/absence distribution 
file.edit("C:/Users/Daniel/Google Drive/phd/0PhD/Projects/ephyrae/models/additive_zinb_bayesian/GAM_zinb_bayesian.R")
