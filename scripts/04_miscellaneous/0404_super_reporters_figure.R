############################################################
# 0404_super_reporters_figure.R
#
# This is to create a figure to illustrate what
# super_reporters is
#
# NOTE THAT what actually used in model fitting is the binary
# version of super_reporters, which is not what is being 
# illustrated in this script
###########################################################

# 1) Package loading and necessary tags -------------------------------------
library(readr)
library(dplyr)
library(sf)
library(tidyr)
library(ggplot2)

sf::sf_use_s2(FALSE)

TAG_COUNTRY <- "SWE"
TAG_RESOLUTION <- "20km" # for illustration this should not matter too much.
TAG_TIME <- "2016-2025"


# 2) Loading for superuser effect calculation --------------------------------
YEAR_MIN <- 2016
YEAR_MAX <- 2017 # This interval 2016-2017 is just set for illustration, to simplify the image 
BAD_PROTOCOL <- c("P20", "P60", "P62")

events_clean <- read.csv(file.path("data/processed/grid_and_counts/", TAG_COUNTRY, 
                                   TAG_RESOLUTION, TAG_TIME, paste0("events_table_valid_no_lakes_",TAG_COUNTRY,"_",TAG_TIME,".csv"))) |>
  select(
    LONGITUDE,
    LATITUDE,
    grid_id,
    OBSERVATION_DATE,
    PROTOCOL_CODE,
    OBSERVER_ID
  ) |>
  mutate(
    LONGITUDE = as.numeric(gsub(",", ".", LONGITUDE)),
    LATITUDE = as.numeric(gsub(",", ".", LATITUDE)),
    obs_date = as.Date(OBSERVATION_DATE),
    year = as.integer(format(obs_date, "%Y"))
  ) |>
  filter(!is.na(LONGITUDE)) |>
  filter(!is.na(LATITUDE)) |>
  filter(!is.na(obs_date)) |>
  filter(year >= YEAR_MIN, year <= YEAR_MAX) |>
  filter(!(PROTOCOL_CODE %in% BAD_PROTOCOL))

events_clean <- events_clean |>
  select(
   grid_id, 
   OBSERVER_ID,
   year
  ) # only useful for super reporters

# 3) Superuser effect calculation --------------------------------------------
entropy_result <- events_clean |>
  group_by(grid_id, year, OBSERVER_ID) |>
  summarise(n = n(), .groups = "drop") |>
  group_by(grid_id, year) |>
  mutate(
    total_events = sum(n),
    p = n / total_events
  ) |>
  summarise(
    shannon_entropy = -sum(p * log2(p)),
    n_unique_observers = n_distinct(OBSERVER_ID),
  .groups = "drop"
    )

# 4) Function of the even(also maximal) Shannon Entropy of each site ---------------

## Calculate even H given n
get_H <- function(n){
  p = rep(1,n)/n
  -sum(p*log2(p))
}

# 5) Main body of the intended plot -------------------------------------------

## Get the relationship between n and even H
df_even <- data.frame(n=1:100,H=unlist(lapply(1:100,function(n){
   p = rep(1,n)/n
   #p = runif(n)
  -sum(p*log2(p))
})))
## Plot the relationship 
ggplot(df_even,aes(x=n,y=H)) +
  geom_point()



# 6) Rest for the intended figure -----------------------------------------

df <- entropy_result # rename

## Calculate even H for each n
df$H_even <- unlist(lapply(df$n_unique_observers,get_H))
## Derive the deviation from even H - this is our covariate for super reporters - the larger value the more super reporters
df$super_reporters <- df$H_even - df$shannon_entropy
df$super_reporters[is.na(df$super_reporters)] <- 0 # assign zero for the covariate if no reports 

## Study calculated values
ggplot(df,aes(x=shannon_entropy)) +
  geom_histogram()

ggplot(df,aes(x=super_reporters)) +
  geom_histogram()

## select non-zeros to see better the spread of the covariate
ggplot(df[df$super_reporters>0,],aes(x=super_reporters)) +
  geom_histogram()

## combine the information
ggplot(df,aes(x=n_unique_observers,y=shannon_entropy)) +
  geom_point(alpha=0.3,col="blue") +
  #geom_point(data=df[df$super_reporters>1,],alpha=0.3,col="green") +
  geom_line(data=df_even,aes(x=n,y=H),col='red')

