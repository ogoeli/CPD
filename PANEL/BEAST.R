library(dplyr)
library(ggplot2)
library(zoo)
library(Rbeast)

#data_11 from panel.r after processing

df <- data_11
df$year_month <- as.Date(paste0(df$year_month, "-01"))
str(df)

## BEAST CCCI -------------------------------------

# Output folder
out_dir <- "BEAST_CCCI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Ensure date format
df$year_month <- as.Date(df$year_month, format = "%Y%m")

geo_list <- unique(df$.geo)

# Function to convert dates to decimal years
to_decimal_year <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  start <- as.Date(paste0(year, "-01-01"))
  next_year <- as.Date(paste0(year + 1, "-01-01"))
  
  year + as.numeric(date - start) /
    as.numeric(next_year - start)
}

# Loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Period 1 and Period 2 dates
  period1 <- as.Date(unique(d$period_1)[1],
                     format = "%m/%d/%Y")
  
  period2 <- as.Date(unique(d$period_2)[1],
                     format = "%m/%d/%Y")
  
  # Convert attack-period dates to decimal years
  period1_dec <- to_decimal_year(period1)
  period2_dec <- to_decimal_year(period2)
  
  # CCCI time series
  ts_ccci <- ts(
    d$CCCI,
    start = c(2019, 1),
    end = c(2024, 12),
    frequency = 12
  )
  
  ts_ccci <- na.approx(ts_ccci)
  
  # BEAST
  model <- beast(ts_ccci, season = "harmonic")
  
  # Plotting data
  plot_df <- data.frame(
    Time = model$time,
    CCCI = model$data,
    Fit = as.numeric(model$trend$Y)
  )
  
  # Extract trend changepoints
  trend_cps_all <- sort(
    model$trend$cp[!is.na(model$trend$cp)]
  )
  
  # Select last 3 changepoints
  bp_times <- tail(trend_cps_all, 3)
  
  # Attack period
  attack_period <- unique(d$attack_period)[1]
  
  # PLOT
  p <- ggplot(plot_df, aes(x = Time, y = CCCI)) +
    
    # Shaded attack period
    geom_rect(
      aes(
        xmin = period1_dec,
        xmax = period2_dec,
        ymin = -Inf,
        ymax = Inf,
        fill = "Attack period"
      ),
      alpha = 0.25,
      inherit.aes = FALSE
    ) +
    
    # Observed CCCI
    geom_line(
      aes(color = "Observed CCCI"),
      linewidth = 1
    ) +
    
    # BEAST fitted trend
    geom_line(
      aes(y = Fit, color = "BEAST fitted trend"),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # BEAST trend changepoints (red)
    geom_vline(
      data = data.frame(cp = bp_times),
      aes(
        xintercept = cp,
        color = "BEAST trend changepoints"
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Attack period boundaries (black)
    geom_vline(
      xintercept = c(period1_dec, period2_dec),
      color = "black",
      linetype = "dashed",
      linewidth = 0.8,
      inherit.aes = FALSE
    ) +
    
    # Labels
    labs(
      title = paste("BEAST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "CCCI"
    ) +
    
    # X-axis
    scale_x_continuous(
      breaks = seq(2019, 2025, by = 1),
      labels = seq(2019, 2025, by = 1)
    ) +
    
    # Line legend
    scale_color_manual(
      name = "Legend",
      values = c(
        "Observed CCCI" = "forestgreen",
        "BEAST fitted trend" = "blue",
        "BEAST trend changepoints" = "red"
      )
    ) +
    
    # Shaded area legend
    scale_fill_manual(
      name = "Legend",
      values = c(
        "Attack period" = "lightpink"
      )
    ) +
    
    coord_cartesian(
      xlim = c(2019, 2025)
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
      ),
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.text = element_text(
        face = "bold",
        color = "black"
      ),
      legend.position = "bottom"
    )
  
  # SAVE FIGURE
  ggsave(
    filename = file.path(
      out_dir,
      paste0("BEAST_attack_", attack_period, ".png")
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

## -----------------------------------------------


## BEAST NDWI -------------------------------------

# Output folder
out_dir <- "BEAST_NDWI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Ensure date format
df$year_month <- as.Date(df$year_month, format = "%Y%m")

geo_list <- unique(df$.geo)

# Function to convert dates to decimal years
to_decimal_year <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  start <- as.Date(paste0(year, "-01-01"))
  next_year <- as.Date(paste0(year + 1, "-01-01"))
  
  year + as.numeric(date - start) /
    as.numeric(next_year - start)
}

# Loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Period 1 and Period 2 dates
  period1 <- as.Date(unique(d$period_1)[1],
                     format = "%m/%d/%Y")
  
  period2 <- as.Date(unique(d$period_2)[1],
                     format = "%m/%d/%Y")
  
  # Convert attack-period dates to decimal years
  period1_dec <- to_decimal_year(period1)
  period2_dec <- to_decimal_year(period2)
  
  # NDWI time series
  ts_NDWI <- ts(
    d$NDWI,
    start = c(2019, 1),
    end = c(2024, 12),
    frequency = 12
  )
  
  ts_NDWI <- na.approx(ts_NDWI)
  
  # BEAST
  model <- beast(ts_NDWI, season = "harmonic")
  
  # Plotting data
  plot_df <- data.frame(
    Time = model$time,
    NDWI = model$data,
    Fit = as.numeric(model$trend$Y)
  )
  
  # Extract trend changepoints
  trend_cps_all <- sort(
    model$trend$cp[!is.na(model$trend$cp)]
  )
  
  # Select last 3 changepoints
  bp_times <- tail(trend_cps_all, 3)
  
  # Attack period
  attack_period <- unique(d$attack_period)[1]
  
  # PLOT
  p <- ggplot(plot_df, aes(x = Time, y = NDWI)) +
    
    # Shaded attack period
    geom_rect(
      aes(
        xmin = period1_dec,
        xmax = period2_dec,
        ymin = -Inf,
        ymax = Inf,
        fill = "Attack period"
      ),
      alpha = 0.25,
      inherit.aes = FALSE
    ) +
    
    # Observed NDWI
    geom_line(
      aes(color = "Observed NDWI"),
      linewidth = 1
    ) +
    
    # BEAST fitted trend
    geom_line(
      aes(y = Fit, color = "BEAST fitted trend"),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # BEAST trend changepoints (red)
    geom_vline(
      data = data.frame(cp = bp_times),
      aes(
        xintercept = cp,
        color = "BEAST trend changepoints"
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Attack period boundaries (black)
    geom_vline(
      xintercept = c(period1_dec, period2_dec),
      color = "black",
      linetype = "dashed",
      linewidth = 0.8,
      inherit.aes = FALSE
    ) +
    
    # Labels
    labs(
      title = paste("BEAST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "NDWI"
    ) +
    
    # X-axis
    scale_x_continuous(
      breaks = seq(2019, 2025, by = 1),
      labels = seq(2019, 2025, by = 1)
    ) +
    
    # Line legend
    scale_color_manual(
      name = "Legend",
      values = c(
        "Observed NDWI" = "forestgreen",
        "BEAST fitted trend" = "blue",
        "BEAST trend changepoints" = "red"
      )
    ) +
    
    # Shaded area legend
    scale_fill_manual(
      name = "Legend",
      values = c(
        "Attack period" = "lightpink"
      )
    ) +
    
    coord_cartesian(
      xlim = c(2019, 2025)
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
      ),
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.text = element_text(
        face = "bold",
        color = "black"
      ),
      legend.position = "bottom"
    )
  
  # SAVE FIGURE
  ggsave(
    filename = file.path(
      out_dir,
      paste0("BEAST_attack_", attack_period, ".png")
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

## -----------------------------------------------



## BEAST NDVI -------------------------------------

# Output folder
out_dir <- "BEAST_NDVI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Ensure date format
df$year_month <- as.Date(df$year_month, format = "%Y%m")

geo_list <- unique(df$.geo)

# Function to convert dates to decimal years
to_decimal_year <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  start <- as.Date(paste0(year, "-01-01"))
  next_year <- as.Date(paste0(year + 1, "-01-01"))
  
  year + as.numeric(date - start) /
    as.numeric(next_year - start)
}

# Loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Period 1 and Period 2 dates
  period1 <- as.Date(unique(d$period_1)[1],
                     format = "%m/%d/%Y")
  
  period2 <- as.Date(unique(d$period_2)[1],
                     format = "%m/%d/%Y")
  
  # Convert attack-period dates to decimal years
  period1_dec <- to_decimal_year(period1)
  period2_dec <- to_decimal_year(period2)
  
  # NDVI time series
  ts_NDVI <- ts(
    d$NDVI,
    start = c(2019, 1),
    end = c(2024, 12),
    frequency = 12
  )
  
  ts_NDVI <- na.approx(ts_NDVI)
  
  # BEAST
  model <- beast(ts_NDVI, season = "harmonic")
  
  # Plotting data
  plot_df <- data.frame(
    Time = model$time,
    NDVI = model$data,
    Fit = as.numeric(model$trend$Y)
  )
  
  # Extract trend changepoints
  trend_cps_all <- sort(
    model$trend$cp[!is.na(model$trend$cp)]
  )
  
  # Select last 3 changepoints
  bp_times <- tail(trend_cps_all, 3)
  
  # Attack period
  attack_period <- unique(d$attack_period)[1]
  
  # PLOT
  p <- ggplot(plot_df, aes(x = Time, y = NDVI)) +
    
    # Shaded attack period
    geom_rect(
      aes(
        xmin = period1_dec,
        xmax = period2_dec,
        ymin = -Inf,
        ymax = Inf,
        fill = "Attack period"
      ),
      alpha = 0.25,
      inherit.aes = FALSE
    ) +
    
    # Observed NDVI
    geom_line(
      aes(color = "Observed NDVI"),
      linewidth = 1
    ) +
    
    # BEAST fitted trend
    geom_line(
      aes(y = Fit, color = "BEAST fitted trend"),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # BEAST trend changepoints (red)
    geom_vline(
      data = data.frame(cp = bp_times),
      aes(
        xintercept = cp,
        color = "BEAST trend changepoints"
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Attack period boundaries (black)
    geom_vline(
      xintercept = c(period1_dec, period2_dec),
      color = "black",
      linetype = "dashed",
      linewidth = 0.8,
      inherit.aes = FALSE
    ) +
    
    # Labels
    labs(
      title = paste("BEAST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "NDVI"
    ) +
    
    # X-axis
    scale_x_continuous(
      breaks = seq(2019, 2025, by = 1),
      labels = seq(2019, 2025, by = 1)
    ) +
    
    # Line legend
    scale_color_manual(
      name = "Legend",
      values = c(
        "Observed NDVI" = "forestgreen",
        "BEAST fitted trend" = "blue",
        "BEAST trend changepoints" = "red"
      )
    ) +
    
    # Shaded area legend
    scale_fill_manual(
      name = "Legend",
      values = c(
        "Attack period" = "lightpink"
      )
    ) +
    
    coord_cartesian(
      xlim = c(2019, 2025)
    ) +
    
    theme_minimal(base_size = 13) +
    
    theme(
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 1
      ),
      plot.title = element_text(
        face = "bold",
        hjust = 0.5
      ),
      axis.text = element_text(
        face = "bold",
        color = "black"
      ),
      legend.position = "bottom"
    )
  
  # SAVE FIGURE
  ggsave(
    filename = file.path(
      out_dir,
      paste0("BEAST_attack_", attack_period, ".png")
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

## -----------------------------------------------

