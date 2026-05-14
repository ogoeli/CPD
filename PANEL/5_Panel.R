library(sf)
library(sp)
library(tidyverse)
library(raster)
library(dplyr)
library(data.table)
library(terra)
library(jsonlite)
library(bfast)
library(Rbeast)
library(DBEST)


data <- read.csv('/scratch/ope4/CPD_PAPER/Band_Values_POLY_Monica.csv') ##do not apply tree mask

# Extract coordinates and split into longitude and latitude
coords <- t(sapply(data$.geo, function(x) {
  coords <- fromJSON(x)$coordinates
  return(coords)
}))

# Assign longitude and latitude to separate columns
data$longitude <- coords[, 1]
data$latitude <- coords[, 2]

# View the new columns
head(data[, c("longitude", "latitude")])

#get a shapefile to find boundary
boundary <- read_sf("/scratch/ope4/POLY_2/POLY_2/POLY_2.shp")

# Ensure your 'data' dataframe has 'longitude' and 'latitude' columns
data_sf <- st_as_sf(data, coords = c("longitude", "latitude"), crs = st_crs(boundary))

# Assign the CRS of the boundary to data_sf
data_sf <- st_set_crs(data_sf, st_crs(boundary)) 

# Reproject data_sf to match boundary's CRS
data_sf <- st_transform(data_sf, st_crs(boundary))

#apply tree mask from GEE
tree_mask <- brick("/scratch/ope4/MERGE/TREE_MASK/TREE_MASK.TIF")

# Check CRS of points and raster
crs_points <- st_crs(data_sf)  
crs_raster <- crs(tree_mask)

if (!identical(crs_points, crs_raster)) {
  # Transform points to match raster CRS if they differ
  points <- st_transform(data_sf, crs_raster)  
}

# Use nearest neighbor interpolation to extract tree mask values at each Sentinel 2 pixel
extracted_values <- raster::extract(tree_mask, points)  

#number of points for tree mask and actual sentinel 2 pixels
nrow(extracted_values)
nrow(data_sf)

# Ensure extracted_values is a data frame
extracted_values_2 <- as.data.frame(extracted_values)

#bind both sentinel 2 pixels to tree mask values such that each pixel have tree height
extracted_values_15 <- cbind(extracted_values_2, data_sf)

# Now, convert the dataframe to an sf object and assign CRS, 
boundary <- extracted_values_15 

# Step 1: Extract the date part (first 8 characters from 'system.index')
boundary$timestamp <- substr(boundary$system.index, 1, 8)

# Step 2: Convert the extracted date to Date class in R
boundary$timestamp <- as.Date(boundary$timestamp, format = "%Y%m%d")

# Step 3: Extract the year and month from timestamp
boundary$year_month_1 <- format(boundary$timestamp, "%Y-%m")

# Extract year and month from the system_index column
data <- boundary %>%
  mutate(
    year = substr(system.index, 1, 4),
    month = substr(system.index, 5, 6),
    year_month = paste(year, month, sep = "-")
  )

# Calculate indices
data$NDVI <- (data$B8 - data$B4) / (data$B8 + data$B4)
data$NDWI <- (data$B8 - data$B11) / (data$B8 + data$B11)
data$NDRE <- (data$B8 - data$B5) / (data$B8 + data$B5)
#Get NDRE min and max (excluding NA)
data$NDRE_min <- min(data$NDRE)
data$NDRE_max <- max(data$NDRE)
#Compute normalized CCCI
data$CCCI <- (data$NDRE - data$NDRE_min) / (data$NDRE_max - data$NDRE_min)
# Summary
summary(data)

#group the dataset by pixel location and time
df <- data |>
  group_by(.geo, year_month_1) 

#import actual infected points, similair to the points from the Sentinel 2 SR time series
#same points from step 1 and 2
USDA <- read.csv('/scratch/ope4/CPD_PAPER/damage_points_sf.csv')
USDA <- USDA %>%
  mutate(name = as.character(name))

##join the result from step 2 to the actual ground truth from field visit
#this retains the period between last and next visit when a tree was marked as infected
list(USDA$name)
list(unique(df$name))

#keep all USDA names and join the two dataset
data_11 <- inner_join(USDA, df, by = "name")
##renmae the new dataset to match the none used in the algorithms
length(unique(data_11$.geo))
list(unique(data_11$name))
list(unique(data_11$attack_period))

df <- data_11
str(df)
df$year_month <- as.Date(paste0(df$year_month, "-01"))
str(df)
#---------------------------------------------------------------CPD algorithm
#loop through each pixel time series and detect change point by 3 different algorithms
# Assuming 'geometry' identifies the location, filter by the first value of 'geometry'
df_2 <- df[df$.geo == df$.geo[1], ]

#Convert the extracted date to Date class in R
df_2$year_month <- as.Date(df_2$year_month, format = "%Y%m")



############# DBEST MODEL ###################

time_series <- ts(df_2$CCCI, start=c(2019, 1), end = c(2024, 12), frequency = 12)  # assuming monthly data from 2021

# Interpolate missing values
time_series_imputed <- na.approx(time_series)



DBEST.bettle <- DBEST(data=time_series_imputed, data.type="cyclical", 
                      algorithm="change detection", 
                      breakpoints.no=3, first.level.shift=0.1, 
                      second.level.shift=0.2, duration=148, 
                      distance.threshold="default", alpha=0.05, plot="off")

print(DBEST.bettle)
str(DBEST.bettle)
plot(DBEST.bettle)
# Convert your time series to a data frame
df <- data.frame(
  Time = time(DBEST.bettle$Data),
  CCCI = as.numeric(DBEST.bettle$Data),
  Fit = as.numeric(DBEST.bettle$Fit)
)

# Extract breakpoints (use Start or End indices)
breakpoints <- DBEST.bettle$End  # or DBEST.bettle$Start if you prefer

# Plot
ggplot(df, aes(x = Time, y = CCCI)) +
  geom_line(color = "forestgreen", size = 1) +
  geom_line(aes(y = Fit), color = "blue", linetype = "dashed", size = 1) +
  geom_vline(xintercept = df$Time[breakpoints], linetype = "dashed", color = "red") +
  labs(
    title = "Detected Breakpoints in Beetle Time Series Using DBEST",
    x = "Time (Years)",
    y = "Canopy Chlorophyll Content Index (CCCI)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face="bold", color = "black")
  ) +  
  annotate(
    "text", x = min(df$Time)+0, y = max(df$CCCI)*1.2,
    label = "Green: CCCI (Observed)\nBlue dashed: DBEST Fit\nRed dashed: Change points",
    hjust = 0, vjust = 1, size = 3.8, color = "black", face = "bold"
  ) 



######################################################


############################### BEAST MODEL ####################################

time_series <- ts(df_2$CCCI, start=c(2019, 1), end = c(2024, 12), frequency = 12)  # assuming monthly data from 2021

# Interpolate missing values
time_series_imputed <- na.approx(time_series)


BEAST_BETTLE <- beast(time_series_imputed, # start  = c(2019,01,01),deltat = 1/365,  # period = 365      
                      season  = 'harmonic')  
print(BEAST_BETTLE)
str(BEAST_BETTLE)


# Convert BEAST output to data frame
df_beast <- data.frame(
  Time = BEAST_BETTLE$time,
  CCCI = BEAST_BETTLE$data,
  Trend = BEAST_BETTLE$trend$Y
)

# Extract all trend changepoints and remove NAs
trend_cps_all <- sort(BEAST_BETTLE$trend$cp[!is.na(BEAST_BETTLE$trend$cp)])

# Select last 3
trend_cps <- tail(trend_cps_all, 3)
trend_cps

# Create the plot
ggplot(df_beast, aes(x = Time, y = CCCI)) +
  geom_line(color = "forestgreen", size = 1) +  # Observed NDWI
  geom_line(aes(y = Trend), color = "blue", linetype = "dashed", size = 1) +  # Trend fit
  geom_vline(xintercept = trend_cps, linetype = "dashed", color = "red") +  # Changepoints
  annotate(
    "text", x = min(df_beast$Time) + 1.4, y = max(df_beast$CCCI)*1.1,
    label = "Green: CCCI (Observed)\nBlue dashed: BEAST Fit\nRed dashed: Change points",
    hjust = 0, vjust = 1, size = 3.8, color = "black", face = "bold"
  ) +
  labs(
    title = "Detected Breakpoints in Beetle Time Series Using BEAST",
    x = "Time (Years)",
    y = "Canopy Chlorophyll Content Index (CCCI)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face="bold", color = "black")
  )


############################################################################################



#################################### BFAST MODE ###########################

time_series <- ts(df_2$CCCI, start=c(2019, 1), end = c(2024, 12), frequency = 12)  # assuming monthly data from 2021

# Interpolate missing values
time_series_imputed <- na.approx(time_series)


# ratio of distance between breaks (time steps) and length of the time series
BFAST_BETTLE <- bfast(time_series_imputed, season = "harmonic")
BFAST_BETTLE
str(BFAST_BETTLE)

# Extract observed and trend series
obs <- as.numeric(BFAST_BETTLE$Yt)
trend <- as.numeric(BFAST_BETTLE$output[[1]]$Tt)  # trend component from first segment

# Time vector
time <- as.numeric(time(time_series_imputed))


# Prepare data in long format
df_plot <- data.frame(
  Time = as.numeric(time(time_series_imputed)),
  CCCI = as.numeric(time_series_imputed),
  Trend = as.numeric(BFAST_BETTLE$output[[1]]$Tt)
)

#plot the last 3 breakpoints
bp_indices <- tail(BFAST_BETTLE$output[[1]]$Vt.bp, 3)
bp_times   <- df_plot$Time[bp_indices] # convert indices to actual time

# Create the plot
ggplot(df_plot, aes(x = Time, y = CCCI)) +
  geom_line(color = "forestgreen", size = 1) +  # Observed NDWI
  geom_line(aes(y = Trend), color = "blue", linetype = "dashed", size = 1) +  # Trend fit
  geom_vline(xintercept = bp_times, linetype = "dashed", color = "red") +  # Changepoints
  annotate(
    "text", x = min(df_plot$Time) + 0, y = max(df_plot$CCCI)*0.9,
    label = "Green: CCCI (Observed)\nBlue dashed: BFAST Fit\nRed dashed: Change points",
    hjust = 0, vjust = 1, size = 3.8, color = "black", face = "bold"
  ) +
  labs(
    title = "Detected Breakpoints in Beetle Time Series Using BFAST",
    x = "Time (Years)",
    y = "Canopy Chlorophyll Content Index (CCCI)"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 1.5),
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(face="bold", color = "black")
  )


################################################################################



