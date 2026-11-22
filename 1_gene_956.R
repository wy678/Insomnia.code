rm(list = ls())

library(tidyverse)
setwd('E:/work/250324_sleep/1_data_prepare/')

fuma <- read.table('./insomnia/fuma.txt', 
                   header = T, 
                   sep = '\t', 
                   check.names = F)
magma <- read.table('./insomnia/magma.txt', 
                    header = T, 
                    sep = '\t', 
                    check.names = F)

fmg <- rbind(fuma, magma) %>% distinct()

save(fuma, file = './insomnia/fuma.rda')
save(magma, file = './insomnia/magma.rda')
save(fmg, file = './insomnia/fmg.rda')