library(dplyr)
library(ggplot2)
library(zoo)

#data_11 from panel.r after processing

df <- data_11
df$year_month <- as.Date(paste0(df$year_month, "-01"))
str(df)

##DBEST CCCI-------------------------------------

# Output folder
out_dir <- "DBEST_CCCI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# ensure date format
geo_list <- unique(df$.geo)


# loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
# FIX: proper ts start time
  start_year  <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  d$year_month <- as.Date(paste0(d$year_month, "-01"))
 
  ts_ccci <- ts(d$CCCI, frequency = 12)
  
  ts_ccci <- na.approx(ts_ccci)
  
  
# DBEST
  model <- DBEST(
    data = ts_ccci,
    data.type = "cyclical",
    algorithm = "change detection",
    breakpoints.no = 3,
    first.level.shift = 0.1,
    second.level.shift = 0.2,
    duration = 148,
    distance.threshold = "default",
    alpha = 0.05,
    plot = "off"
  )
  
  # plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    CCCI = d$CCCI,
    Fit  = as.numeric(model$Fit)
  )
  
  breaks <- model$End
  
  # PLOT
  attack_period <- unique(d$attack_period)[1]
  p <- ggplot(plot_df, aes(x = Time, y = CCCI)) +
    
    geom_line(color = "forestgreen", linewidth = 1) +
    
    geom_line(aes(y = Fit),
              linetype = "dashed",
              color = "blue",
              linewidth = 1) +
    
    geom_vline(
      xintercept = plot_df$Time[breaks],
      linetype = "dashed",
      color = "red"
    ) +
    
    labs(
      title = paste("DBEST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "CCCI"
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text = element_text(face = "bold", color = "black")
    )
  
  # SAVE FIGURE
  attack_period <- unique(d$attack_period)[1]
  ggsave(
    filename = file.path(out_dir,
                         paste0("DBEST_attack_", attack_period, ".png")),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

#####-----------------------------------------------------------------------------


##DBEST NDWI---------------------------------------
# Output folder
out_dir <- "DBEST_NDWI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# ensure date format
geo_list <- unique(df$.geo)

# loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # FIX: proper ts start time
  start_year  <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  d$year_month <- as.Date(paste0(d$year_month, "-01"))
  
  ts_ndwi <- ts(d$NDWI, frequency = 12)
  
  ts_ndwi <- na.approx(ts_ndwi)
  
  # DBEST
  model <- DBEST(
    data = ts_ndwi,
    data.type = "cyclical",
    algorithm = "change detection",
    breakpoints.no = 3,
    first.level.shift = 0.1,
    second.level.shift = 0.2,
    duration = 148,
    distance.threshold = "default",
    alpha = 0.05,
    plot = "off"
  )
  
  # plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    NDWI = d$NDWI,
    Fit  = as.numeric(model$Fit)
  )
  
  breaks <- model$End
  
  # PLOT
  attack_period <- unique(d$attack_period)[1]
  p <- ggplot(plot_df, aes(x = Time, y = NDWI)) +
    
    geom_line(color = "forestgreen", linewidth = 1) +
    
    geom_line(aes(y = Fit),
              linetype = "dashed",
              color = "blue",
              linewidth = 1) +
    
    geom_vline(
      xintercept = plot_df$Time[breaks],
      linetype = "dashed",
      color = "red"
    ) +
    
    labs(
      title = paste("DBEST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "NDWI"
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text = element_text(face = "bold", color = "black")
    )
  
  # SAVE FIGURE
  attack_period <- unique(d$attack_period)[1]
  ggsave(
    filename = file.path(out_dir,
                         paste0("DBEST_attack_", attack_period, ".png")),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

#####-----------------------------------------------------------------------------



##DBEST NDVI-------------------------------------

# Output folder
out_dir <- "DBEST_NDVI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# ensure date format
geo_list <- unique(df$.geo)


# loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # FIX: proper ts start time
  start_year  <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  d$year_month <- as.Date(paste0(d$year_month, "-01"))
  
  ts_ndvi <- ts(d$NDVI, frequency = 12)
  
  ts_ndvi <- na.approx(ts_ndvi)
  
  
  # DBEST
  model <- DBEST(
    data = ts_ndvi,
    data.type = "cyclical",
    algorithm = "change detection",
    breakpoints.no = 3,
    first.level.shift = 0.1,
    second.level.shift = 0.2,
    duration = 148,
    distance.threshold = "default",
    alpha = 0.05,
    plot = "off"
  )
  
  # plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    NDVI = d$NDVI,
    Fit  = as.numeric(model$Fit)
  )
  
  breaks <- model$End
  
  # PLOT
  attack_period <- unique(d$attack_period)[1]
  p <- ggplot(plot_df, aes(x = Time, y = NDVI)) +
    
    geom_line(color = "forestgreen", linewidth = 1) +
    
    geom_line(aes(y = Fit),
              linetype = "dashed",
              color = "blue",
              linewidth = 1) +
    
    geom_vline(
      xintercept = plot_df$Time[breaks],
      linetype = "dashed",
      color = "red"
    ) +
    
    labs(
      title = paste("DBEST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "NDVI"
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      panel.border = element_rect(colour = "black", fill = NA, linewidth = 1),
      plot.title = element_text(face = "bold", hjust = 0.5),
      axis.text = element_text(face = "bold", color = "black")
    )
  
  # SAVE FIGURE
  attack_period <- unique(d$attack_period)[1]
  ggsave(
    filename = file.path(out_dir,
                         paste0("DBEST_attack_", attack_period, ".png")),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

#####-----------------------------------------------------------------------------
