
library(dplyr)
library(here)
library(readxl)
library(sf)
library(scatterpie)
library(ggplot2)
library(terra)
library(lubridate)
library(cmocean)

here('~/R_projects/King-Mackerel-ESP/')

setwd("C:/Users/brendan.turley/Documents/data/shapefiles/cflp_statgrid")
sz_shp <- vect('CFLP_StatGrid_2013_v20140210.shp') |>
  st_as_sf()
sz_shp$AREA_FISHED <- sz_shp$SZ_ID

setwd("~/data/shapefiles/ne_10m_admin_1_states_provinces")
states <- vect('ne_10m_admin_1_states_provinces.shp') |> makeValid() |>
  st_as_sf() 
states <- st_crop(states, xmin = -100, ymin = 24, xmax = -80, ymax = 32)


### boem platforms
setwd("~/R_projects/ESR-indicator-scratch/data/processed")
plat <- read.csv('platforms_yr.csv')

png(here(paste0("figures/plots/platfroms_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
b1 <- barplot(plat$nplt, space = .5,
              col = 'dodgerblue', las = 2,
              xlab = '', ylab = 'Number of oil platforms')
axis(1, b1[seq(4,length(b1),5)], seq(1945, 2025, 5))
dev.off()


### hypoxia extent
setwd("~/R_projects/Gulf-ESR/data/unformatted")
hyp <- read_xlsx('Historical_Hypoxia_Extent_data_2025.xlsx')
hyp$`NOAA Figure` <- as.numeric(hyp$`NOAA Figure`)
hyp <- hyp[, c('Year','NOAA Figure')] |> 
  setNames(c('year','hypoxia_extent_mi2')) |>
  type.convert()

png(here(paste0("figures/plots/hypoxia_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
b2 <- barplot(hyp$hypoxia_extent_mi2/1e3, 
              col = 2, las = 2,
              xlab = '', ylab = 'Hypoxia Extent (x1,000 square miles)')
axis(1, b2[seq(1,length(b2),5)], seq(1985, 2025, 5))
abline(h = mean(hyp$hypoxia_extent_mi2/1e3,na.rm=T), lty = 5, lwd = 2)
box()
dev.off()

plot(hyp$year, hyp$hypoxia_extent_mi2, typ = 's', pch = 16,
     xlab = 'Year', ylab = 'Hypoxia Extent (square miles)')

### cflp

#### read data and subset ####--------------------------------------------------
gom_st <- c('FL', 'AL', 'MS', 'LA', 'TX')

setwd("C:/Users/brendan.turley/Documents/CMP/data/cflp")
cflp <- readRDS('CFLPblake.rds')
cflp <- subset(cflp, LAND_YEAR>1998 & CATCH_TYPE == 'CATCH') |>
  subset(REGION == 'GOM' & is.element(ST_ABRV, gom_st)) |>
  subset(AREA_FISHED!='1' & AREA_FISHED!='2' & !is.na(AREA_FISHED)) |>
  filter(FLAG_GEAR == 0,
         FLAG_MULTIGEAR == 0,
         FLAG_MULTIAREA == 0,
         FLAG_MULTIREGION == 0,
         FLAG_REPORT == 0) |>
  filter(FISHED/DAYS_AWAY<24) |>
  filter(EFFORT >= 1)
gc()

### add fishing year
cflp$fish_yr <- ifelse(cflp$LAND_MONTH < 7, cflp$LAND_YEAR - 1, cflp$LAND_YEAR)


### total landings and by state
tot_lbs <- aggregate(TOTAL_WHOLE_POUNDS ~ fish_yr,
                     data = subset(cflp, COMMON_NAME=='MACKERELS, KING AND CERO' &
                                     fish_yr>1998),
                     sum, na.rm = T)

tot_lbs_st <- aggregate(TOTAL_WHOLE_POUNDS ~ fish_yr + ST_ABRV,
                      data = subset(cflp, COMMON_NAME=='MACKERELS, KING AND CERO' &
                                      fish_yr>1998),
                      sum, na.rm = T)

plot(tot_lbs$fish_yr, tot_lbs$TOTAL_WHOLE_POUNDS, typ = 'o', pch = 16,
     xlab = 'Year', ylab = 'Total Landings (lbs)')


### pull out handlines only
# table(cflp$GEAR)
gear_keep <- c('H', 'E', 'TR')
# gear_keep <- c('TR')
cflp_hl <- subset(cflp , is.element(cflp$GEAR, gear_keep))

#### CPUE calculation and days away correction ####-----------------------------
## following methods by Walter & McCarthy 2014 (1993-2013SEDAR38-DW-10)
## CPUE = total kilograms of king mackerel/(number of lines fished*number of hooks per line*total hours fished)
## total whole pounds seems most appropriate; other 2 have lots of zeros
cflp_hl$tot_kg <- cflp_hl$TOTAL_WHOLE_POUNDS / 2.205
cflp_hl$pue <- (cflp_hl$NUMGEAR * cflp_hl$EFFORT * cflp_hl$FISHED)
cflp_hl$cpue <- cflp_hl$tot_kg / cflp_hl$pue # kg catch per number of hooks X hours
cflp_hl$cpue <- ifelse(is.infinite(cflp_hl$cpue), NA, cflp_hl$cpue)

### correct days_away
diff_time <- (cflp_hl$LAND_DATE - cflp_hl$DEPART_DATE)
units(diff_time) <- 'days'
cflp_hl$days_away_corrected <- round(diff_time + 1)
rm(diff_time)
gc()
### end


#### pull vessels landing the top 80% of KMK ####-------------------------------
### this sorts by region and state
### Walter sorts by year and then total landings to get at the 80%
vessel_yrs <- with(subset(cflp_hl, COMMON_NAME=='MACKERELS, KING AND CERO',
                          select = c(fish_yr, VESSEL_ID, REGION, ST_ABRV)),
                   aggregate(fish_yr ~ VESSEL_ID + REGION + ST_ABRV,
                             FUN = function(x) length(unique(x))))
vessel_tot <- with(subset(cflp_hl,
                          select = c(tot_kg, VESSEL_ID, REGION, ST_ABRV)),
                   aggregate(tot_kg ~ VESSEL_ID + REGION + ST_ABRV, FUN = sum, na.rm = T))
vessel_kmk_tot <- with(subset(cflp_hl, COMMON_NAME=='MACKERELS, KING AND CERO',
                              select = c(tot_kg, VESSEL_ID, REGION, ST_ABRV)),
                       aggregate(tot_kg ~ VESSEL_ID + REGION + ST_ABRV, FUN = sum, na.rm = T)) |>
  setNames(c("VESSEL_ID","REGION",'ST_ABRV',"kmk_tot_kg"))
vessel_select <- merge(vessel_yrs, vessel_tot,
                       by = c('VESSEL_ID', 'REGION','ST_ABRV')) |>
  merge(vessel_kmk_tot, by = c('VESSEL_ID','REGION','ST_ABRV'))
vessel_select$kmk_pro <- vessel_select$kmk_tot_kg / vessel_select$tot_kg
vessel_select <- vessel_select[order(vessel_select$fish_yr,
                                     vessel_select$kmk_tot_kg,
                                     vessel_select$kmk_pro,
                                     decreasing = T), ]
### selection per state
n <- 1
ves_id <- list()
for(i in c('GOM')){
  ti <- subset(vessel_select, REGION==i)
  if(i=='GOM') st_sl <- gom_st
  # if(i=='SATL') st_sl <- satl_st
  for(j in st_sl){
    tj <- subset(ti, ST_ABRV==j)
    tj$cummulative <- cumsum(tj$tot_kg)/sum(tj$tot_kg)
    ves_id[[n]] <- tj$VESSEL_ID[which(tj$cummulative<=.8)]
    n <- n + 1
  }
}
kmk_ves <- unique(unlist(ves_id))

### selection
vessel_select$cummulative <- cumsum(vessel_select$tot_kg)/sum(vessel_select$tot_kg)
kmk_ves <- vessel_select$VESSEL_ID[which(vessel_select$cummulative<=.8)]


cflp_hl_0 <- subset(cflp_hl, COMMON_NAME=='MACKERELS, KING AND CERO' &
                      REGION=='GOM') |>
  subset(is.element(VESSEL_ID, kmk_ves)) |>
  # cflp_hl[is.element(cflp_hl$VESSEL_ID, kmk_ves), ] |>
  filter(
    NUMGEAR <= quantile(NUMGEAR, 0.995, na.rm = TRUE),
      EFFORT  <= quantile(EFFORT, 0.995, na.rm = TRUE),
      DAYS_AWAY <= quantile(DAYS_AWAY, 0.995, na.rm = TRUE),
      NUMBER_OF_CREW <= quantile(NUMBER_OF_CREW, 0.995, na.rm = TRUE),
      days_away_corrected <= quantile(days_away_corrected, 0.995, na.rm = T),
      FISHED >= quantile(FISHED, 0.0025, na.rm = TRUE),
      FISHED <= quantile(FISHED, 0.9975, na.rm = TRUE),
    cpue <= quantile(cpue, 0.9975, na.rm = TRUE)
  )

cflp_hl_0 <- subset(cflp_hl_0, NUMGEAR<=7) |>
  subset(EFFORT<=20) |>
  subset(days_away_corrected<=10) |>
  subset(tot_kg<=1415) |>
  subset(fish_yr>1998)


cflp_hl_1 <- cflp_hl_0
# rm(cflp_hl, cflp_hl_0)
gc()


#### vessels overtime ####----------------------------------------------

ves_yr <- aggregate(VESSEL_ID ~ fish_yr, 
                    data = subset(cflp, COMMON_NAME=='MACKERELS, KING AND CERO' &
                                    fish_yr>1998),
                    function(x) length(unique(x)))
ves_yr_10 <- aggregate(VESSEL_ID ~ fish_yr, 
                       data = subset(cflp_hl, VESSEL_ID %in% vessel_select$VESSEL_ID[which(vessel_select$kmk_pro>=.1 & vessel_select$kmk_pro<.25)]),
                       function(x) length(unique(x)))
ves_yr_25 <- aggregate(VESSEL_ID ~ fish_yr, 
                       data = subset(cflp_hl, VESSEL_ID %in% vessel_select$VESSEL_ID[which(vessel_select$kmk_pro>=.25 & vessel_select$kmk_pro<.5)]),
                       function(x) length(unique(x)))
ves_yr_50 <- aggregate(VESSEL_ID ~ fish_yr, 
                       data = subset(cflp_hl, VESSEL_ID %in% vessel_select$VESSEL_ID[which(vessel_select$kmk_pro>=.5 & vessel_select$kmk_pro<.7)]),
                       function(x) length(unique(x)))
ves_yr_75 <- aggregate(VESSEL_ID ~ fish_yr, 
                       data = subset(cflp_hl, VESSEL_ID %in% vessel_select$VESSEL_ID[which(vessel_select$kmk_pro>=.7 & vessel_select$kmk_pro<.9)]),
                       function(x) length(unique(x)))
ves_yr_90 <- aggregate(VESSEL_ID ~ fish_yr, 
                       data = subset(cflp_hl, VESSEL_ID %in% vessel_select$VESSEL_ID[which(vessel_select$kmk_pro>=.9)]),
                       function(x) length(unique(x)))

plot(ves_yr,typ='o')
png(here(paste0("figures/plots/kmk_ves_yr_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
plot(ves_yr_10, typ = 'o', pch = 16, ylim = c(0,100),
     xlab = 'Year', ylab = 'Number of Vessels with KMK landings')
points(ves_yr_25, typ = 'o', pch = 16, col = 2)
points(ves_yr_50, typ = 'o', pch = 16, col = 3)
points(ves_yr_75, typ = 'o', pch = 16, col = 4)
points(ves_yr_90, typ = 'o', pch = 16, col = 5)
grid()
legend('topleft', c('KMK 10%', 'KMK 25%', 'KMK 50%', 'KMK 75%', 'KMK 90%'),
       pch = 16, col = c(1:5), bty = 'n', cex = .7)
dev.off()

#### cpue per region overtime ####----------------------------------------------

## CPUE = total kilograms of king mackerel/(number of lines fished*number of hooks per line*total hours fished)
# cpue_yr <- cflp_hl_1 |>
#   group_by(fish_yr, ST_ABRV) |>
#   summarize(cpue = mean(cpue, na.rm = T),
#             pue = mean(pue, na.rm = T),
#             NUMGEAR = mean(NUMGEAR, na.rm = T),
#             EFFORT = mean(EFFORT, na.rm = T),
#             FISHED = mean(FISHED, na.rm = T),
#             tot_kg = mean(tot_kg, na.rm = T)) |>
#   group_by(fish_yr) |>
#   summarize(cpue = mean(cpue, na.rm = T),
#             pue = mean(pue, na.rm = T),
#             NUMGEAR = mean(NUMGEAR, na.rm = T),
#             EFFORT = mean(EFFORT, na.rm = T),
#             FISHED = mean(FISHED, na.rm = T),
#             tot_kg = mean(tot_kg, na.rm = T)) |>
#   as.data.frame()

cpue_yr <- aggregate(cbind(cpue, pue, NUMGEAR, EFFORT, FISHED, tot_kg) ~ fish_yr,
                     data = subset(cflp_hl_1, 
                                   COMMON_NAME=='MACKERELS, KING AND CERO' &
                                     REGION=='GOM'),
                     mean, na.rm = T)
tot_yr <- aggregate(cbind(FISHED, tot_kg) ~ fish_yr,
                    data = subset(cflp_hl_1, 
                                  COMMON_NAME=='MACKERELS, KING AND CERO' &
                                    REGION=='GOM'),
                    sum, na.rm = T)

labels <- c('Year', 
            'Mean CPUE (kg / hook-hours)',
            'Mean Effort (hook hours)',
            "Mean Number of lines fished",
            'Mean Number of hooks per line',
            'Mean hours fished',
            'Mean landings (kg)')

for(i in 2:7){
  # png(here(paste0("figures/plots/mean_",names(cpue_yr)[i],"_plot.png")),
  # width = 7, height = 4, units = 'in', res = 300)
  plot(cpue_yr$fish_yr, cpue_yr[,i],
       typ = 'o', pch = 16, las = 1,
       xlab = 'Year', ylab = labels[i])
  abline(h = mean(cpue_yr[,i]),
         lty = 2)
  grid()
  # abline(lm(cpue_yr[,i] ~ cpue_yr$fish_yr), col = 1, lwd = 2)
  # dev.off()
}

labels2 <- c('Year',
             'Total hours fished',
             'Total landings (kg)')

for(i in 2:3){
  # png(here(paste0("figures/plots/tot_",names(tot_yr)[i],"_plot.png")),
      # width = 7, height = 4, units = 'in', res = 300)
  plot(tot_yr$fish_yr, tot_yr[,i],
       typ = 'o', pch = 16,
       xlab = 'Year', ylab = labels2[i])
  abline(h = mean(tot_yr[,i]),
         lty = 2)
  grid()
  # abline(lm(tot_yr[,i] ~ tot_yr$fish_yr), col = 1, lwd = 2)
  # dev.off()
}

### end



#### cpue per state overtime ####----------------------------------------------

## CPUE = total kilograms of king mackerel/(number of lines fished*number of hooks per line*total hours fished)
cpue_st_yr <- aggregate(cbind(cpue, pue, NUMGEAR, EFFORT, FISHED, tot_kg) ~ fish_yr + ST_ABRV,
                        data = subset(cflp_hl_1, fish_yr>1999),
                        mean, na.rm = T)
tot_st_yr <- aggregate(cbind(FISHED, tot_kg) ~ fish_yr + ST_ABRV,
                       data = subset(cflp_hl_1,  fish_yr>1999),
                       sum, na.rm = T)

labels <- c('Year', 
            'State',
            'Mean CPUE (kg / hook-hours)',
            'Mean Effort (hook hours)',
            "Mean Number of lines fished",
            'Mean Number of hooks per line',
            'Mean hours fished',
            'Mean landings (kg)')

gulf <- c('AL', 'FL', 'LA', 'MS', 'TX')
for(i in 3:8){
  # png(here(paste0("figures/plots/mean_st_",names(cpue_st_yr)[i],"_plot.png")),
      # width = 7, height = 4, units = 'in', res = 300)
  plot(cpue_st_yr$fish_yr, cpue_st_yr[,i]/mean(cpue_st_yr[,i],na.rm = T), typ = 'n', xlab = 'Year', ylab = labels[i])
  for(j in 1:length(gulf)){
    tmp <- subset(cpue_st_yr, ST_ABRV==gulf[j]) |>
      merge(data.frame(fish_yr = 1996:2024, ST_ABRV = gulf[j]), 
            by = c('fish_yr', 'ST_ABRV'), all.y = T)
    points(tmp$fish_yr, tmp[,i]/mean(tmp[,i],na.rm = T), typ = 'o', col = j, pch = 16, lwd = 2)
  }
  grid()
  legend('topleft',gulf, col=1:length(gulf),bty = 'n', pch = 16)
  # dev.off()
}

labels2 <- c('Year',
             'State',
             'Total hours fished',
             'Total landings (kg)')

for(i in 3:4){
  # png(here(paste0("figures/plots/tot_st_",names(tot_st_yr)[i],"_plot.png")),
      # width = 7, height = 4, units = 'in', res = 300)
  plot(tot_st_yr$fish_yr, tot_st_yr[,i], typ = 'n', xlab = 'year', ylab = labels2[i])
  for(j in 1:length(gulf)){
    tmp <- subset(tot_st_yr, ST_ABRV==gulf[j]) |>
      merge(data.frame(fish_yr = 1996:2024, ST_ABRV = gulf[j]), 
            by = c('fish_yr', 'ST_ABRV'), all.y = T)
    points(tmp$fish_yr, tmp[,i], typ = 'o', col = j, pch = 16, lwd = 2)
  }
  grid()
  legend('topleft',gulf, col=1:length(gulf),bty = 'n', pch = 16)
  # dev.off()
}

### end



### has the length of trips changed or have there been less days fished?
days_yr <- aggregate(days_away_corrected ~ fish_yr,
                     data = subset(cflp_hl_1, 
                                   COMMON_NAME=='MACKERELS, KING AND CERO' &
                                     REGION=='GOM'),
                     mean, na.rm = T) #median value not informative

days_yr_st <- aggregate(days_away_corrected ~ fish_yr + ST_ABRV,
                        data = subset(cflp_hl_1, 
                                      COMMON_NAME=='MACKERELS, KING AND CERO' &
                                        REGION=='GOM'),
                        mean, na.rm = T) #median value not informative

trps_yr <- aggregate(SCHEDULE_NUMBER ~ fish_yr,
                     data = subset(cflp_hl_1, 
                                   COMMON_NAME=='MACKERELS, KING AND CERO' &
                                     REGION=='GOM'),
                     function(x) length(unique(x)))

trps_yr_st <- aggregate(SCHEDULE_NUMBER ~ fish_yr + ST_ABRV,
                        data = subset(cflp_hl_1, 
                                      COMMON_NAME=='MACKERELS, KING AND CERO' &
                                        REGION=='GOM'),
                        function(x) length(unique(x)))


png(here(paste0("figures/plots/mean_lth_trip_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
plot(days_yr$fish_yr, days_yr$days_away_corrected,
     typ = 'o', pch = 16,
     xlab = 'year', ylab = 'Length of trip (days)')
grid()
dev.off()

png(here(paste0("figures/plots/mean_st_lth_trip_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
plot(days_yr_st$fish_yr, days_yr_st$days_away_corrected,
     typ = 'n',
     xlab = 'year', ylab = 'Length of trip (days)')
gulf <- c('AL', 'FL', 'LA', 'MS', 'TX')
# gulf <- c('AL', 'FL', 'LA', 'MS')
for(j in 1:length(gulf)){
  tmp <- subset(days_yr_st, ST_ABRV==gulf[j]) |>
    merge(data.frame(fish_yr = 1996:2024, ST_ABRV = gulf[j]), 
          by = c('fish_yr', 'ST_ABRV'), all.y = T)
  points(tmp$fish_yr, tmp$days_away_corrected, typ = 'o', col = j, pch = 16, lwd = 2)
}
legend('topleft',gulf, col=1:length(gulf),bty = 'n', pch = 16)
grid()
dev.off()


png(here(paste0("figures/plots/mean_num_trip_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
plot(trps_yr$fish_yr, trps_yr$SCHEDULE_NUMBER,
     typ = 'o', pch = 16,
     xlab = 'year', ylab = 'Number of Trips')
grid()
dev.off()


png(here(paste0("figures/plots/mean_st_num_trip_plot.png")),
    width = 7, height = 4, units = 'in', res = 300)
plot(trps_yr_st$fish_yr, trps_yr_st$SCHEDULE_NUMBER,
     typ = 'n',
     xlab = 'year', ylab = 'Number of Trips')
gulf <- c('AL', 'FL', 'LA', 'MS', 'TX')
# gulf <- c('AL', 'FL', 'LA', 'MS')
for(j in 1:length(gulf)){
  tmp <- subset(trps_yr_st, ST_ABRV==gulf[j]) |>
    merge(data.frame(fish_yr = 1996:2024, ST_ABRV = gulf[j]), 
          by = c('fish_yr', 'ST_ABRV'), all.y = T)
  points(tmp$fish_yr, tmp$SCHEDULE_NUMBER, typ = 'o', col = j, pch = 16, lwd = 2)
}
legend('topleft',gulf, col=1:length(gulf),bty = 'n', pch = 16)
grid()
dev.off()


### number of trips per season overime

trip_Season <- aggregate(SCHEDULE_NUMBER  ~ LAND_YEAR + LAND_MONTH + VESSEL_ID,
                     data = subset(cflp_hl_1, 
                                   COMMON_NAME=='MACKERELS, KING AND CERO' &
                                     REGION=='GOM'),
                     function(x) length(unique(x))) |>
  group_by(LAND_YEAR, LAND_MONTH) |>
  summarize(SCHEDULE_NUMBER = mean(SCHEDULE_NUMBER, na.rm = T))

par(mfrow=c(3,4))
for(i in 1:12){
  tmp <- subset(trip_Season, LAND_MONTH==i) |>
    merge(data.frame(LAND_YEAR = 1999:2024, LAND_MONTH = i), 
          by = c('LAND_YEAR', 'LAND_MONTH'), all.y = T)
  plot(tmp$LAND_YEAR, tmp$SCHEDULE_NUMBER ,
       typ = 'o', pch = 16,
       xlab = 'year', ylab = paste0('Number of Trips in month ', i))
  grid()
}

trip_Season <- aggregate(SCHEDULE_NUMBER  ~ LAND_YEAR + LAND_MONTH,
                         data = subset(cflp_hl_1, 
                                       COMMON_NAME=='MACKERELS, KING AND CERO' &
                                         REGION=='GOM'),
                         function(x) length(unique(x)))
par(mfrow=c(3,4))
for(i in 1:12){
  tmp <- subset(trip_Season, LAND_MONTH==i) |>
    merge(data.frame(LAND_YEAR = 1999:2024, LAND_MONTH = i), 
          by = c('LAND_YEAR', 'LAND_MONTH'), all.y = T)
  plot(tmp$LAND_YEAR, tmp$SCHEDULE_NUMBER ,
       typ = 'o', pch = 16,
       xlab = 'year', ylab = paste0('Number of Trips in month ', i))
  grid()
}


landings_Season <- aggregate(tot_kg ~ fish_yr + LAND_MONTH,
                         data = subset(cflp_hl_1, 
                                       COMMON_NAME=='MACKERELS, KING AND CERO' &
                                         REGION=='GOM'),
                         sum, na.rm = T)
par(mfrow=c(3,4))
for(i in 1:12){
  tmp <- subset(landings_Season, LAND_MONTH==i) |>
    merge(data.frame(fish_yr = 1999:2024, LAND_MONTH = i), 
          by = c('fish_yr', 'LAND_MONTH'), all.y = T)
  plot(tmp$fish_yr, tmp$tot_kg,
       typ = 'o', pch = 16,
       xlab = 'year', ylab = paste0('Landings in month ', i))
  grid()
}


#### hovmoller plots month x year proportion of total catch per month per year ####----------------------------------

# aggregrate by state, month, year

yr_mth <- expand.grid(LAND_MONTH = 1:12, LAND_YEAR = 2000:2024)

cpue_hov1 <- subset(cflp_hl_1, COMMON_NAME=='MACKERELS, KING AND CERO') |>
  aggregate(cpue ~ LAND_YEAR + LAND_MONTH + ST_ABRV + REGION,
            mean, na.rm = T)

gulf_fl_cpue <- subset(cpue_hov1, ST_ABRV=='FL' & REGION=='GOM') |>
  merge(yr_mth, by = c('LAND_YEAR', 'LAND_MONTH'), all = T) |>
  arrange(LAND_YEAR, LAND_MONTH)

gulf_la_cpue <- subset(cpue_hov1, ST_ABRV=='LA' & REGION=='GOM') |>
  merge(yr_mth, by = c('LAND_YEAR', 'LAND_MONTH'), all = T) |>
  arrange(LAND_YEAR, LAND_MONTH)

image(matrix(gulf_fl_cpue$cpue, 24, 13, byrow = F))
image(matrix(gulf_la_cpue$cpue, 25, 13, byrow = F))


landings_hov1 <- subset(cflp_hl_1, COMMON_NAME=='MACKERELS, KING AND CERO') |>
  aggregate(tot_kg ~ LAND_YEAR + LAND_MONTH + ST_ABRV + REGION,
            sum, na.rm = T)

gulf_fl_landings <- subset(landings_hov1, ST_ABRV=='FL' & REGION=='GOM') |>
  merge(yr_mth, by = c('LAND_YEAR', 'LAND_MONTH'), all = T) |>
  arrange(LAND_YEAR, LAND_MONTH)
gfl_hov_landings <- matrix(gulf_fl_landings$tot_kg, 25, 12, byrow = T)
gfl_hov_plandings <- t(t(gfl_hov_landings) / apply(gfl_hov_landings, 1, sum, na.rm = T))

gulf_la_landings <- subset(landings_hov1, ST_ABRV=='LA' & REGION=='GOM') |>
  merge(yr_mth, by = c('LAND_YEAR', 'LAND_MONTH'), all = T) |>
  arrange(LAND_YEAR, LAND_MONTH)
gla_hov_landings <- matrix(gulf_la_landings$tot_kg, 25, 12, byrow = T)
gla_hov_plandings <- t(t(gla_hov_landings) / apply(gla_hov_landings, 1, sum, na.rm = T))

gulf_tx_landings <- subset(landings_hov1, ST_ABRV=='TX' & REGION=='GOM') |>
  merge(yr_mth, by = c('LAND_YEAR', 'LAND_MONTH'), all = T) |>
  arrange(LAND_YEAR, LAND_MONTH)
gtx_hov_landings <- matrix(gulf_tx_landings$tot_kg, 25, 12, byrow = T)
gtx_hov_plandings <- t(t(gtx_hov_landings) / apply(gtx_hov_landings, 1, sum, na.rm = T))

image(2000:2024, 1:12,
      gfl_hov_plandings,
      las = 1, xlab = 'year', ylab = 'month',
      breaks = seq(0,.8,.05), col = cmocean('dense')(16))

image(2000:2024, 1:12,
      gla_hov_plandings,
      las = 1, xlab = 'year', ylab = 'month',
      breaks = seq(0,.8,.05), col = cmocean('dense')(16))

image(2000:2024, 1:12,
      gtx_hov_plandings,
      las = 1, xlab = 'year', ylab = 'month',
      breaks = seq(0,.8,.05), col = cmocean('dense')(16))


b <- boxplot(cpue ~ fish_yr, data = subset(cflp_hl_1,
                                             COMMON_NAME=='MACKERELS, KING AND CERO'),
             pch = 16, lty = 1, varwidth = F, staplewex = 0, lwd = 2, outline = F)
b <- boxplot(cpue ~ fish_yr + ST_ABRV, data = subset(cflp_hl_1,
                                           COMMON_NAME=='MACKERELS, KING AND CERO'),
             pch = 16, lty = 1, varwidth = F, staplewex = 0, lwd = 2, outline = F)
b <- boxplot(tot_kg ~ fish_yr, data = subset(cflp_hl_1,
                                               COMMON_NAME=='MACKERELS, KING AND CERO'),
             pch = 16, lty = 1, varwidth = F, staplewex = 0, lwd = 2, outline = F)


### where kmk are caught per season
gulf_kmk_trips <- subset(cflp_hl_1, 
                         COMMON_NAME=='MACKERELS, KING AND CERO' & REGION=='GOM')
tot_land <- aggregate(tot_kg ~ SCHEDULE_NUMBER, #+
                      # REGION + ST_ABRV + AREA_FISHED +
                      # fish_yr + LAND_MONTH,
                      data = subset(cflp_hl_1, 
                                    SCHEDULE_NUMBER %in% gulf_kmk_trips$SCHEDULE_NUMBER),
                      sum, na.rm = T)
tot_kmk_land <- aggregate(tot_kg ~ SCHEDULE_NUMBER, #+
                          # REGION + ST_ABRV + AREA_FISHED +
                          # fish_yr + LAND_MONTH,
                          data = subset(cflp_hl_1, 
                                        SCHEDULE_NUMBER %in% gulf_kmk_trips$SCHEDULE_NUMBER &
                                          COMMON_NAME=='MACKERELS, KING AND CERO'),
                          sum, na.rm = T)
names(tot_kmk_land)[length(names(tot_kmk_land))] <- 'tot_kmk_kg'
tot_landm <- merge(tot_land, tot_kmk_land)
tot_landm$kmk_pro <- tot_landm$tot_kmk_kg / tot_landm$tot_kg

kmk_trips <- subset(tot_landm, kmk_pro > .9, select = 'SCHEDULE_NUMBER')
kmk_trips_catch <- subset(cflp_hl_1, 
                          SCHEDULE_NUMBER %in% kmk_trips$SCHEDULE_NUMBER)

kmk_trips_catch <- gulf_kmk_trips

kmk_trips_catch <- kmk_trips_catch |>
  mutate(
    season = case_when(
      LAND_MONTH < 3 ~ 'win',
      LAND_MONTH > 2 & LAND_MONTH < 6 ~ 'spr',
      LAND_MONTH > 5 & LAND_MONTH < 9 ~ 'sum',
      LAND_MONTH > 8 & LAND_MONTH < 12 ~ 'aut',
      LAND_MONTH == 12 ~ 'win'))

tot_sea_area <- aggregate(tot_kg ~ season + AREA_FISHED,
                          data = subset(kmk_trips_catch,
                                        REGION=='GOM' &
                                          COMMON_NAME=='MACKERELS, KING AND CERO' &
                                          fish_yr>2012),
                          # mean, na.rm = T)
                          sum, na.rm = T)

dat_sea <- reshape(tot_sea_area,timevar = 'season', idvar = 'AREA_FISHED', direction = 'wide')
dat_sea[is.na(dat_sea)] <- 0

dat_sea_sf <-  merge(dat_sea,
                     sz_shp,
                     by = c('AREA_FISHED')) |>
  st_as_sf()
# dat_sea_sf$centroids <- st_coordinates(st_centroid(dat_sea_sf))
dat_sea_sf$lon <- st_coordinates(st_centroid(dat_sea_sf))[,'X']
dat_sea_sf$lat <- st_coordinates(st_centroid(dat_sea_sf))[,'Y']

test <- dat_sea_sf |> 
  select(lon, lat, tot_kg.win, tot_kg.spr, tot_kg.sum, tot_kg.aut) |>
  st_drop_geometry()

theme_set(theme_bw())

ggplot(data = dat_sea_sf) + geom_sf()  + 
  geom_sf(data = states, fill = 'gray40', color = 1) + 
  coord_sf(xlim = c(-97, -81), ylim = c(24, 31)) +
  geom_scatterpie(aes(x=lon, y=lat),
                  data=test,
                  cols=c('tot_kg.win', 'tot_kg.spr', 'tot_kg.sum', 'tot_kg.aut'),
                  color = 1) +
  scale_fill_manual(values = c('purple','blue','green','orange'))
ggsave(here(paste0("figures/plots/kmk_seasonal_totkg.png")))


### not used
### cummulative landings per jday per year

cflp_hl_1

### adjust for fishing year
# July 1 - June 30
cflp_hl_1$yday <- yday(cflp_hl_1$LAND_DATE)
cflp_hl_1$LAND_MONTH_c <- month(cflp_hl_1$LAND_DATE)
cflp_hl_1$LAND_YEAR_c <- year(cflp_hl_1$LAND_DATE)
cflp_hl_1$fish_year <- NA
cflp_hl_1$fish_year <- ifelse(cflp_hl_1$LAND_MONTH_c>6, cflp_hl_1$LAND_YEAR_c, cflp_hl_1$LAND_YEAR_c-1)
cflp_hl_1$fyday <-ifelse(cflp_hl_1$LAND_MONTH_c>6, cflp_hl_1$yday - yday(as.Date(paste0(cflp_hl_1$LAND_YEAR_c,'-07-01'))),
                         yday(as.Date(paste0(cflp_hl_1$LAND_YEAR_c,'-12-31'))) 
                         - yday(as.Date(paste0(cflp_hl_1$LAND_YEAR_c,'-07-01'))) +
                           cflp_hl_1$yday )


yrs <- sort(unique(cflp_hl_1$fish_year))[-1]
# q50 <- rep(NA, length(yrs))
qs <- matrix(NA, length(yrs), 4)
par(mfrow=c(3,3))
for(i in yrs){
  tmp <- subset(cflp_hl_1, LAND_YEAR_c==i & 
                  COMMON_NAME=='MACKERELS, KING AND CERO' &
                  REGION=='GOM') |>
    arrange(fyday)
  cummul <- aggregate(tot_kg ~ fyday, data = tmp, sum, na.rm = T) |>
    merge(data.frame(fyday = 1:366), all = T)
  cummul$tot_kg[is.na(cummul$tot_kg)] <- 0
  cummul$cumsum <- cumsum(cummul$tot_kg)
  qs[which(i==yrs),] <- cbind(which(cummul$cumsum>=(.25*cummul$cumsum[nrow(cummul)]))[1],
                              which(cummul$cumsum>=(.5*cummul$cumsum[nrow(cummul)]))[1],
                              which(cummul$cumsum>=(.75*cummul$cumsum[nrow(cummul)]))[1],
                              which(cummul$cumsum>=(.99*cummul$cumsum[nrow(cummul)]))[1])
  
  plot(cummul$fyday,cumsum(cummul$tot_kg), typ = 'l')
  mtext(i)
}
plot(yrs,qs[,1], typ = 'o',pch = 16, ylim=c(range(qs)))
points(yrs,qs[,2], typ = 'b',pch = 16, col = 2)
points(yrs,qs[,3], typ = 'b',pch = 16, col = 3)
points(yrs,qs[,4], typ = 'b',pch = 16, col = 4)

