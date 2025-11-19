#------------------------------------
#-  Ephyrae Vertical Distribution  --
#------------------------------------

# Author: Daniel Ottmann
# Created in: August 2019
# Last update: March 2020


# This script was designed to evaluate the vertical distribution of ephyrae and their DVM
##########################################################################################################


# Load packages:
library(tidyverse)
library(zoo)

# Get the directory path of the currently running script and set directory:
script_dir <- dirname(rstudioapi::getActiveDocumentContext()$path)
setwd(path.expand(script_dir))


# Upload files from access database:
df0 <- read.delim('data/db_ephyrae.txt', sep = '\t', header = T, stringsAsFactors = F)
ctd <- read.delim('data/dani2.txt', sep = '\t', header = T, stringsAsFactors = F, dec = ",") 


########################################
# Manipulate the data:

# Filter mutlinet data from the 48h-experiment in TB0619 and create new variables:
df <- df0 %>%
  filter(year == 2019) %>%
  mutate(tow = as.factor(c(rep(1, 5), rep(2, 5), rep(3, 5), rep(4, 5), 
                            rep(5, 5),rep(6, 5), rep(7, 5), rep(8, 5))),
         pnoctiluca_dens = pnoctiluca_n/volume,
         mean_depth = -max_depth + 10,
         cycle = case_when(tow %in% 1:4 ~ 1,
                           T ~ 2),
         daytime = case_when(tow %in% c(1, 5) ~ "day",
                              tow %in% c(2, 6) ~ "dusk",
                              tow %in% c(3, 7) ~ "night",
                              T ~ "dawn"))


names(ctd) <- c("st_order", "depth", "salinity", "temperature", "fluorescence")

ctd$st_order[ctd$st_order == 125] <- 128

ctd <- ctd %>% 
  na.omit() %>%
  group_by(st_order) %>%
  mutate(depth = -depth, 
         fluorescence5 = rollmean(fluorescence, k = 5,  na.pad = T),
         temperature3 = rollmean(temperature, k = 3,  na.pad = T),
         salinity5 = rollmean(salinity, k = 5,  na.pad = T)) %>%
  filter(st_order != 130, depth >= -100)





#############################################
# Get something meaningfull out of this data:


# Calculate overal density distribution per depth:
df %>% 
  group_by(mean_depth) %>%
  summarise(mean_dens = mean(pnoctiluca_dens))


# Plot it out:
p <- df %>% 
  group_by(mean_depth) %>%
  summarise(mean_dens = mean(pnoctiluca_dens)) %>% 
  ggplot(aes(x = mean_depth, y = mean_dens)) +
  geom_bar(stat = "identity", width = 20) +
  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
  coord_flip() +
  labs(x = "Depth (m)", y = expression("P. noctiluca (m"^-3*")")) +
  theme_bw()

# png(filename = "plots/vertical_overall.png", width = 6, height = 8, units = "cm", res = 300)
p
dev.off()


# What about separating per cycles?
df %>% 
  group_by(mean_depth, cycle) %>%
  summarise(mean_dens = mean(pnoctiluca_dens))

# Plot it out:
p <- df %>% 
  group_by(mean_depth, cycle) %>%
  summarise(mean_dens = mean(pnoctiluca_dens)) %>%
  ggplot(aes(x = mean_depth, y = mean_dens)) +
  geom_bar(stat = "identity", width = 20) +
  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
  facet_grid(cols = vars(cycle)) +
  coord_flip() +
  theme_bw()


# png(filename = "plots/vertical_cycles.png", width = 10, height = 7, units = "cm", res = 200)
p
dev.off()


# What about separating per time of the day?
df %>% 
  group_by(mean_depth, daytime) %>%
  summarise(mean_dens = mean(pnoctiluca_dens))

# Plot it out:
p <- df %>% 
  group_by(mean_depth, daytime) %>%
  summarise(mean_dens = mean(pnoctiluca_dens)) %>%
  ggplot(aes(x = mean_depth, y = mean_dens)) +
  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
  geom_bar(stat = "identity", width = 20) +
  facet_grid(cols = vars(daytime)) +
  coord_flip() +
  theme_bw()


# png(filename = "plots/vertical_daytime.png", width = 15, height = 10, units = "cm", res = 200)
p
dev.off()




# Now plot it all separate:
p <- ggplot(data = df, aes(x = mean_depth, y = pnoctiluca_dens)) +
  geom_bar(stat = "identity", width = 20) +
  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
  facet_grid(daytime ~ cycle) +
  coord_flip() +
  theme_bw()


# png(filename = "plots/vertical_tow.png", width = 15, height = 15, units = "cm", res = 200)
p
dev.off()





##########################################################



##########################################################
# Test vertical migration

# This test is carried out follwoing Frost and Bollens (1992)

# For each lightperiod we calculated the weighted mean depth with the following formula:
# WMD = sum(n(i)?d(i))/sum(n(i))

temp <- df %>% 
  mutate(mean_depth = - mean_depth,
         weighted_dens = pnoctiluca_dens*mean_depth) %>%
  group_by(daytime, tow) %>%
  summarise(WMD = sum(weighted_dens)/sum(pnoctiluca_dens))



df <- left_join(df, temp[,2:3], by = "tow")

# Test for significance:
t.test(subset(temp, daytime == "day")$WMD, subset(temp, daytime == "night")$WMD)
t.test(subset(temp, daytime == "day")$WMD, subset(temp, daytime == "dawn")$WMD)
t.test(subset(temp, daytime == "day")$WMD, subset(temp, daytime == "dusk")$WMD)

t.test(subset(temp, daytime == "night")$WMD, subset(temp, daytime == "dawn")$WMD)
t.test(subset(temp, daytime == "day")$WMD, subset(temp, daytime == "dusk")$WMD)

t.test(subset(temp, daytime == "dawn")$WMD, subset(temp, daytime == "dusk")$WMD)

# None of the tests were signiffiant.
# We are very likely to have a sample size issue, as every t-test has only 2 observations per treatment (daytime)

# Oeder by tow:
temp <- temp %>% arrange(tow)

# Outifle data frame:
write.table(temp, "weighted_mean_depth.txt", append = F, quote = F, sep = "\t", row.names = F, col.names = T)




#####################################################################################
# Plot for the paper:


p <- ggplot() +
  geom_line(data = ctd, aes(x = depth, y = fluorescence5)) +
#  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
  facet_wrap( ~ st_order, nrow = 1) +
#  labs(x = "Depth (m)", y = expression("P. noctiluca m"^-3*"")) +
  coord_flip() +
  theme_bw()

p




# Add depth of the mixed layer:
df$mld <- c(rep(8.6, 5), rep(9.1, 5), rep(11.2, 5), rep(8.7, 5), rep(7.5, 5), rep(9.4, 5), rep(9.5, 5), rep(9.0, 5))


# Repeat but all in one line:

p <- ggplot() +
  geom_bar(data = df, aes(x = mean_depth, y = pnoctiluca_dens), stat = "identity", width = 20) +
  geom_line(data = ctd, aes(x = depth, y = fluorescence5 * 40), colour = "turquoise3") +
  geom_line(data = ctd, aes(x = depth, y = (temperature3 -12) * 4), colour = "red") +
#   scale_y_continuous(sec.axis = sec_axis(~.* 1/50, name = expression("Fluorescence mg m"^-3*""), breaks = c(0, 0.5, 1.0))) +
#  scale_y_continuous(sec.axis = sec_axis(~.* 1/4 + 12, name = "Temperature (?C)")) +
  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
#  geom_vline(aes(xintercept = -mld)) +
  facet_wrap( ~ st_order, nrow = 1) +
  labs(x = "Depth (m)", y = expression("P. noctiluca m"^-3*"")) +
  coord_flip() +
  theme_bw()


# png(filename = "plots/vertical_order_temp.png", width = 20, height = 6, units = "cm", res = 400)
p
dev.off()


x <- seq(0,8*pi,length.out=200)
y <- sin(x)

# png(filename = "plots/wave.png", width = 20, height = 6, units = "cm", res = 400)
plot(x,y,type="l")
dev.off()

####################
# Now wirh Mean data:

# Modify tables:
df <- df %>%
  group_by(mean_depth) %>%
  summarise(mean_dens = mean(pnoctiluca_dens))

ctd <- ctd %>%
  group_by(depth) %>%
  summarise(mean_salinity = mean(salinity),
            mean_temperature = mean(temperature3),
            mean_fluorescence = mean(fluorescence5))

# Plot it out:

p <- ggplot() +
  geom_bar(data = df, aes(x = mean_depth, y = mean_dens), stat = "identity", width = 20) +
  geom_line(data = ctd, aes(x = depth, y = mean_fluorescence * 50), colour = "turquoise3") +
  geom_line(data = ctd, aes(x = depth, y = (mean_temperature -12) * 3), colour = "red") +
#scale_y_continuous(sec.axis = sec_axis(~.* 1/50, name = expression("Fluorescence mg m"^-3*""), breaks = c(0, 0.5, 1.0))) +
    scale_y_continuous(sec.axis = sec_axis(~.* 1/3 + 12, name = "Temperature (?C)")) +
  scale_x_continuous(breaks = c(0, -20, -40, -60, -80, -100)) +
#  scale_y_continuous(breaks = c(0, 20, 40)) +
#  labs(x = "Depth (m)", y = expression("P. noctiluca m"^-3*"")) +
  coord_flip() +
  theme_bw() +
  theme(axis.title.x.top = element_text(colour = "red"),  
        axis.text.x.top = element_text(color = "red"))


# png(filename = "plots/vertical_distribution_temp.png", width = 4, height = 6, units = "cm", res = 400)
p
dev.off()






# END OF CODE
####################################

###############
# Some toughts:

# Did we flip colectors 2 & 4 in the night tow of the first cycle?  <- OR.123

# This data is a bit week to determine vertical migration patters with certainty because
# the day distribution in cycle 1 is very different form cylce 2 

# Regardless of that, current data shows that:
# >91% of the ephyrae remains above 20m  &
# >98% of the ephyrae remains above 40m

# It would be interesting to know where the thermocline was in each case



