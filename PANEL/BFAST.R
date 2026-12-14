install.packages("sandwich", dependencies = TRUE)
install.packages("fracdiff", dependencies = TRUE)
install.packages("timeDate", dependencies = TRUE)

library(dplyr)
library(ggplot2)
library(zoo)
library(sandwich)
library(strucchangeRcpp)
library(bfast)

#data_11 from panel.r after processing

df <- data_11
df$year_month <- as.Date(paste0(df$year_month, "-01"))
str(df)

## BFAST CCCI -------------------------------------
# Output folder
out_dir <- "BFAST_CCCI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Ensure year_month is a Date column
df$year_month <- as.Date(df$year_month)

# Convert Date to decimal year
to_decimal_year <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  start <- as.Date(paste0(year, "-01-01"))
  next_year <- as.Date(paste0(year + 1, "-01-01"))
  
  year + as.numeric(date - start) / as.numeric(next_year - start)
}

# Unique pixel IDs
geo_list <- unique(df$.geo)

# Loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Extract attack-period dates
  period1 <- as.Date(unique(d$period_1)[1], format = "%m/%d/%Y")
  period2 <- as.Date(unique(d$period_2)[1], format = "%m/%d/%Y")
  
  # Convert attack-period dates to decimal years
  period1_dec <- to_decimal_year(period1)
  period2_dec <- to_decimal_year(period2)
  
  # Determine time-series start
  start_year <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  # Create monthly time series
  ts_ccci <- ts(
    d$CCCI,
    start = c(start_year, start_month),
    frequency = 12
  )
  
  # Interpolate missing values
  ts_ccci <- na.approx(ts_ccci)
  
  # Run BFAST
  model <- bfast(ts_ccci, season = "harmonic")
  
  # Extract fitted trend
  fit_values <- as.numeric(model$output[[1]]$Tt)
  
  # Ensure fitted values align with observations
  if (length(fit_values) != nrow(d)) {
    warning(paste("Skipping pixel", g,
                  ": fitted trend length does not match observations."))
    next
  }
  
  # Prepare plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    CCCI = as.numeric(d$CCCI),
    Fit = fit_values
  )
  
  # Extract trend breakpoints
  bp_indices <- tail(model$output[[1]]$Vt.bp, 3)
  
  # Keep valid breakpoint indices
  bp_indices <- bp_indices[
    !is.na(bp_indices) &
      bp_indices >= 1 &
      bp_indices <= nrow(plot_df)
  ]
  
  # Convert breakpoint dates to decimal years
  bp_times <- plot_df$Time[bp_indices]
  bp_times_dec <- to_decimal_year(bp_times)
  
  # Convert observation dates to decimal years
  plot_df$Time_dec <- to_decimal_year(plot_df$Time)
  
  # Attack-period label
  attack_period <- unique(d$attack_period)[1]
  
  # PLOT
  p <- ggplot(plot_df, aes(x = Time_dec, y = CCCI)) +
    
    # Shade attack period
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
    
    # BFAST fitted trend
    geom_line(
      aes(y = Fit, color = "BFAST fitted trend"),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # BFAST trend changepoints
    geom_vline(
      data = data.frame(cp = bp_times_dec),
      aes(
        xintercept = cp,
        color = "BFAST trend changepoints"
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    )  +
    
    # Attack-period boundaries
    geom_vline(
      xintercept = c(period1_dec, period2_dec),
      color = "black",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    
    # Labels
    labs(
      title = paste("BFAST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "CCCI"
    ) +
    
    # X-axis formatting
    scale_x_continuous(
      breaks = seq(2019, 2025, by = 1),
      labels = seq(2019, 2025, by = 1)
    ) +
    
    # Color legend
    scale_color_manual(
      name = "Legend",
      values = c(
        "Observed CCCI" = "forestgreen",
        "BFAST fitted trend" = "blue",
        "BFAST trend changepoints" = "red"
      )
    ) +
    
    # Attack-period legend
    scale_fill_manual(
      name = "Legend",
      values = c(
        "Attack period" = "lightpink"
      )
    ) +
    
    # Plot limits
    coord_cartesian(
      xlim = c(2019, 2025)
    ) +
    
    # Theme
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
  
  # Save plot
  ggsave(
    filename = file.path(
      out_dir,
      paste0("BFAST_attack_", attack_period, ".png")
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

###------------------------------------------------------


## BFAST NDWI -------------------------------------
# Output folder
out_dir <- "BFAST_NDWI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Ensure year_month is a Date column
df$year_month <- as.Date(df$year_month)

# Convert Date to decimal year
to_decimal_year <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  start <- as.Date(paste0(year, "-01-01"))
  next_year <- as.Date(paste0(year + 1, "-01-01"))
  
  year + as.numeric(date - start) / as.numeric(next_year - start)
}

# Unique pixel IDs
geo_list <- unique(df$.geo)

# Loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Extract attack-period dates
  period1 <- as.Date(unique(d$period_1)[1], format = "%m/%d/%Y")
  period2 <- as.Date(unique(d$period_2)[1], format = "%m/%d/%Y")
  
  # Convert attack-period dates to decimal years
  period1_dec <- to_decimal_year(period1)
  period2_dec <- to_decimal_year(period2)
  
  # Determine time-series start
  start_year <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  # Create monthly time series
  ts_NDWI <- ts(
    d$NDWI,
    start = c(start_year, start_month),
    frequency = 12
  )
  
  # Interpolate missing values
  ts_NDWI <- na.approx(ts_NDWI)
  
  # Run BFAST
  model <- bfast(ts_NDWI, season = "harmonic")
  
  # Extract fitted trend
  fit_values <- as.numeric(model$output[[1]]$Tt)
  
  # Ensure fitted values align with observations
  if (length(fit_values) != nrow(d)) {
    warning(paste("Skipping pixel", g,
                  ": fitted trend length does not match observations."))
    next
  }
  
  # Prepare plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    NDWI = as.numeric(d$NDWI),
    Fit = fit_values
  )
  
  # Extract trend breakpoints
  bp_indices <- tail(model$output[[1]]$Vt.bp, 3)
  
  # Keep valid breakpoint indices
  bp_indices <- bp_indices[
    !is.na(bp_indices) &
      bp_indices >= 1 &
      bp_indices <= nrow(plot_df)
  ]
  
  # Convert breakpoint dates to decimal years
  bp_times <- plot_df$Time[bp_indices]
  bp_times_dec <- to_decimal_year(bp_times)
  
  # Convert observation dates to decimal years
  plot_df$Time_dec <- to_decimal_year(plot_df$Time)
  
  # Attack-period label
  attack_period <- unique(d$attack_period)[1]
  
  # PLOT
  p <- ggplot(plot_df, aes(x = Time_dec, y = NDWI)) +
    
    # Shade attack period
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
    
    # BFAST fitted trend
    geom_line(
      aes(y = Fit, color = "BFAST fitted trend"),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # BFAST trend changepoints
    geom_vline(
      data = data.frame(cp = bp_times_dec),
      aes(
        xintercept = cp,
        color = "BFAST trend changepoints"
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    )  +
    
    # Attack-period boundaries
    geom_vline(
      xintercept = c(period1_dec, period2_dec),
      color = "black",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    
    # Labels
    labs(
      title = paste("BFAST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "NDWI"
    ) +
    
    # X-axis formatting
    scale_x_continuous(
      breaks = seq(2019, 2025, by = 1),
      labels = seq(2019, 2025, by = 1)
    ) +
    
    # Color legend
    scale_color_manual(
      name = "Legend",
      values = c(
        "Observed NDWI" = "forestgreen",
        "BFAST fitted trend" = "blue",
        "BFAST trend changepoints" = "red"
      )
    ) +
    
    # Attack-period legend
    scale_fill_manual(
      name = "Legend",
      values = c(
        "Attack period" = "lightpink"
      )
    ) +
    
    # Plot limits
    coord_cartesian(
      xlim = c(2019, 2025)
    ) +
    
    # Theme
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
  
  # Save plot
  ggsave(
    filename = file.path(
      out_dir,
      paste0("BFAST_attack_", attack_period, ".png")
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

###------------------------------------------------------


## BFAST NDVI -------------------------------------
# Output folder
out_dir <- "BFAST_NDVI"
if (!dir.exists(out_dir)) dir.create(out_dir)

# Ensure year_month is a Date column
df$year_month <- as.Date(df$year_month)

# Convert Date to decimal year
to_decimal_year <- function(date) {
  year <- as.numeric(format(date, "%Y"))
  start <- as.Date(paste0(year, "-01-01"))
  next_year <- as.Date(paste0(year + 1, "-01-01"))
  
  year + as.numeric(date - start) / as.numeric(next_year - start)
}

# Unique pixel IDs
geo_list <- unique(df$.geo)

# Loop over each pixel
for (g in geo_list) {
  
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Extract attack-period dates
  period1 <- as.Date(unique(d$period_1)[1], format = "%m/%d/%Y")
  period2 <- as.Date(unique(d$period_2)[1], format = "%m/%d/%Y")
  
  # Convert attack-period dates to decimal years
  period1_dec <- to_decimal_year(period1)
  period2_dec <- to_decimal_year(period2)
  
  # Determine time-series start
  start_year <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  # Create monthly time series
  ts_NDVI <- ts(
    d$NDVI,
    start = c(start_year, start_month),
    frequency = 12
  )
  
  # Interpolate missing values
  ts_NDVI <- na.approx(ts_NDVI)
  
  # Run BFAST
  model <- bfast(ts_NDVI, season = "harmonic")
  
  # Extract fitted trend
  fit_values <- as.numeric(model$output[[1]]$Tt)
  
  # Ensure fitted values align with observations
  if (length(fit_values) != nrow(d)) {
    warning(paste("Skipping pixel", g,
                  ": fitted trend length does not match observations."))
    next
  }
  
  # Prepare plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    NDVI = as.numeric(d$NDVI),
    Fit = fit_values
  )
  
  # Extract trend breakpoints
  bp_indices <- tail(model$output[[1]]$Vt.bp, 3)
  
  # Keep valid breakpoint indices
  bp_indices <- bp_indices[
    !is.na(bp_indices) &
      bp_indices >= 1 &
      bp_indices <= nrow(plot_df)
  ]
  
  # Convert breakpoint dates to decimal years
  bp_times <- plot_df$Time[bp_indices]
  bp_times_dec <- to_decimal_year(bp_times)
  
  # Convert observation dates to decimal years
  plot_df$Time_dec <- to_decimal_year(plot_df$Time)
  
  # Attack-period label
  attack_period <- unique(d$attack_period)[1]
  
  # PLOT
  p <- ggplot(plot_df, aes(x = Time_dec, y = NDVI)) +
    
    # Shade attack period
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
    
    # BFAST fitted trend
    geom_line(
      aes(y = Fit, color = "BFAST fitted trend"),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # BFAST trend changepoints
    geom_vline(
      data = data.frame(cp = bp_times_dec),
      aes(
        xintercept = cp,
        color = "BFAST trend changepoints"
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    )  +
    
    # Attack-period boundaries
    geom_vline(
      xintercept = c(period1_dec, period2_dec),
      color = "black",
      linetype = "dashed",
      linewidth = 0.8
    ) +
    
    # Labels
    labs(
      title = paste("BFAST - Geo:", attack_period, "2023"),
      x = "Year",
      y = "NDVI"
    ) +
    
    # X-axis formatting
    scale_x_continuous(
      breaks = seq(2019, 2025, by = 1),
      labels = seq(2019, 2025, by = 1)
    ) +
    
    # Color legend
    scale_color_manual(
      name = "Legend",
      values = c(
        "Observed NDVI" = "forestgreen",
        "BFAST fitted trend" = "blue",
        "BFAST trend changepoints" = "red"
      )
    ) +
    
    # Attack-period legend
    scale_fill_manual(
      name = "Legend",
      values = c(
        "Attack period" = "lightpink"
      )
    ) +
    
    # Plot limits
    coord_cartesian(
      xlim = c(2019, 2025)
    ) +
    
    # Theme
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
  
  # Save plot
  ggsave(
    filename = file.path(
      out_dir,
      paste0("BFAST_attack_", attack_period, ".png")
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
}

###------------------------------------------------------

