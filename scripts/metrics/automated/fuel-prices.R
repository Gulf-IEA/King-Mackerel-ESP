
### pulling fuel prices from Gulf-ESR

library(IEAnalyzeR)
# library(here)
library(ggplot2)
library(dplyr)
library(lubridate)
library(purrr)
library(tidyr)
library(httr2)
library(jsonlite)

#----------------------------------------------------
#### 1. Read Data ####

### cflp

#### read data and subset ####--------------------------------------------------
setwd("~/R_projects/Fishing-Community-Resilience/data")
dat <- read.csv('lbcw_gom_combined_cleaned_v03.csv') |>
  subset(Scientific.Name == 'Scomberomorus cavalla')

### need personal api key requested from BEA.gov; I keep mine in a file that is gitignored
keys <- readLines('c:/Users/brendan.turley/Documents/R_projects/Gulf-ESR/data/intermediate/keys.api')
eia_api <- keys[grep('eia',keys)+1]


### fuel prices
url <- paste0('https://api.eia.gov/v2/petroleum/pri/gnd/data/?api_key=',
              eia_api,
              '&frequency=monthly&data[0]=value&facets[series][]=EMD_EPD2DXL0_PTE_R30_DPG&facets[series][]=EMD_EPD2D_PTE_R30_DPG&facets[series][]=EMM_EPM0_PTE_R30_DPG&sort[0][column]=period&sort[0][direction]=desc&offset=0&length=5000')


results <- url |>
  request() |>
  req_perform() |>
  resp_body_string() |>
  jsonlite::fromJSON()

fuel_prices <- results$response$data
fuel_prices$value <- as.numeric(fuel_prices$value)
fuel_prices$date <- paste0(fuel_prices$period,'-01') |> as.Date()
names(fuel_prices)[which(names(fuel_prices)=='value')] <- 'fuel_value'

### No 2 Diesel Low Sulfur (0-15 ppm) is fuel used for marine or offroad
### No 2 Diesel and low sulfur are approximately the same price; but No 2 is longer time series
# table(fuel_prices$`product-name`)

diesel_m <- subset(fuel_prices, `product-name`=='No 2 Diesel Low Sulfur (0-15 ppm)')
diesel <- subset(fuel_prices, `product-name`=='No 2 Diesel')
gas <- subset(fuel_prices, `product-name`=='Total Gasoline')

### plot for gut check
plot(diesel$date,diesel$fuel_value, typ = 'l', lwd = 2)
points(diesel_m$date,diesel_m$fuel_value, typ = 'l', lwd = 3, col = 2, lty = 3)
points(gas$date,gas$fuel_value, typ = 'l', lwd = 2, col = 3, lty = 2)


min(gas$date)
min(diesel$date)
min_yr <- 1995


### gdp deflation; from previous step see gdp-deflator_code.R
gdp_df <- read.csv('c:/Users/brendan.turley/Documents/R_projects/Gulf-ESR/data/intermediate/gdp_deflator_interpolated.csv')
gdp_df$date <- ymd(gdp_df$date)
gdp_df <- subset(gdp_df, year(date)>=min_yr)

### select year to adjust for inflation; estiamte a yearly mean
year2deflate <- 2024
deflat_2024 <- subset(gdp_df, year(date)==year2deflate, select = gdp_deflator_dollar) |>
  unlist() |> mean(na.rm=T) |> round(digits = 3)


### fuel deflation
g_merge <- merge(gas, gdp_df, by = 'date')
d_merge <- merge(diesel, gdp_df, by = 'date')

### adjust for inflation to 2025 USD
g_merge$value_2024 <- g_merge$fuel_value*(deflat_2024/g_merge$gdp_deflator_dollar)
d_merge$value_2024 <- d_merge$fuel_value*(deflat_2024/d_merge$gdp_deflator_dollar)

### select and merge data
gas_out <- g_merge |> 
  select(date, fuel_value, value_2024) |>
  rename(gas_usd_gal = fuel_value,
         gas_2024_usd_gal = value_2024) |>
  mutate(gas_2024_usd_gal = round(gas_2024_usd_gal, digits = 3))
diesel_out <- d_merge |> 
  select(date, fuel_value, value_2024) |>
  rename(diesel_usd_gal = fuel_value,
         diesel_2024_usd_gal = value_2024) |>
  mutate(diesel_2024_usd_gal = round(diesel_2024_usd_gal, digits = 3))

fuel_merged <- merge(gas_out, diesel_out, by = c('date'))
fuel_prices <- fuel_merged[ ,c(1,3,5)]
ann_fuel <- fuel_prices |> 
  mutate(year = year(date)) |>
  filter(year<2025,
         year>1999) |>
  group_by(year) |>
  summarize(ann_gas_m = median(gas_2024_usd_gal, na.rm = T),
            ann_diesel_m = median(diesel_2024_usd_gal, na.rm = T),
            ann_gas_iqr = IQR(gas_2024_usd_gal, na.rm = T),
            ann_diesel_iqr = IQR(diesel_2024_usd_gal, na.rm = T))

ann_fish <- dat |>
  mutate(usd_lbs_2024 = value_2024 / Live.Lbs) |>
  filter(Year<2025,
       Year>1999) |>
  group_by(Year) |>
  summarize(ann_kgm_m = median(usd_lbs_2024, na.rm = T),
            ann_kgm_iqr = IQR(usd_lbs_2024, na.rm = T))




plot(ann_fuel$year, ann_fuel$ann_diesel_m, typ = 'o', ylim = c(2, 7))
points(ann_fuel$year, ann_fuel$ann_gas_m, typ = 'o', col = 3)
polygon(c(ann_fuel$year, rev(ann_fuel$year)),
        c(ann_fuel$ann_gas_m + ann_fuel$ann_gas_iqr, 
          rev(ann_fuel$ann_gas_m - ann_fuel$ann_gas_iqr)),
        col = rgb(t(col2rgb('gray'))/255, alpha = .2), border = NA)
polygon(c(ann_fuel$year, rev(ann_fuel$year)),
        c(ann_fuel$ann_diesel_m + ann_fuel$ann_diesel_iqr, 
          rev(ann_fuel$ann_diesel_m - ann_fuel$ann_diesel_iqr)),
        col = rgb(t(col2rgb('red'))/255, alpha = .2), border = NA)

plot(ann_fish$Year, ann_fish$ann_kgm_m, typ = 'o', ylim = c(.9, 5.5))
polygon(c(ann_fish$Year, rev(ann_fish$Year)),
        c(ann_fish$ann_kgm_m + ann_fish$ann_kgm_iqr, 
          rev(ann_fish$ann_kgm_m - ann_fish$ann_kgm_iqr)),
        col = rgb(t(col2rgb('red'))/255, alpha = .2), border = NA)

plot(ann_fuel$year, ann_fuel$ann_diesel_m, typ = 'o', ylim = c(.9, 5.5))
points(ann_fuel$year, ann_fuel$ann_gas_m, typ = 'o', col = 3)
points(ann_fish$Year, ann_fish$ann_kgm_m, typ = 'o', col = 2)

setwd("~/R_projects/King-Mackerel-ESP/figures/plots")
png('fuel_fish_price.png', height = 5, width = 7, units = 'in', res = 300)
par(mfrow = c(1,1), mar = c(4,4,1,1))
plot(ann_fuel$year, ann_fuel$ann_gas_m, 
     typ = 'n', ylim = c(.9, 6), las = 1,
     xlab = '', ylab = 'Price (2024 USD)')
polygon(c(ann_fuel$year, rev(ann_fuel$year)),
        c(ann_fuel$ann_gas_m + ann_fuel$ann_gas_iqr, 
          rev(ann_fuel$ann_gas_m - ann_fuel$ann_gas_iqr)),
        col = rgb(t(col2rgb('gray30'))/255, alpha = .2), border = NA)
# plot(ann_fuel$year, ann_fuel$ann_diesel_m, typ = 'o')
# polygon(c(ann_fuel$year, rev(ann_fuel$year)),
#         c(ann_fuel$ann_diesel_m + ann_fuel$ann_diesel_iqr, 
#           rev(ann_fuel$ann_diesel_m - ann_fuel$ann_diesel_iqr)),
#         col = rgb(t(col2rgb('red'))/255, alpha = .2), border = NA)
# points(ann_fish$Year, ann_fish$ann_kgm_m, typ = 'o', pch = 23, lty = 5)
polygon(c(ann_fish$Year, rev(ann_fish$Year)),
        c(ann_fish$ann_kgm_m + ann_fish$ann_kgm_iqr, 
          rev(ann_fish$ann_kgm_m - ann_fish$ann_kgm_iqr)),
        col = rgb(t(col2rgb('dodgerblue'))/255, alpha = .2), border = NA)
points(ann_fuel$year, ann_fuel$ann_gas_m, typ = 'o', pch = 21, bg = 'gray21')
points(ann_fish$Year, ann_fish$ann_kgm_m, typ = 'o', pch = 24, bg = 'white', lty = 5)
legend('topleft', c('gasoline USD/gal', 'fish USD/lbs'), 
       pch = c(21,24), pt.bg = c('gray21','white'), bty = 'n')
dev.off()
