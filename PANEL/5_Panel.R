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



