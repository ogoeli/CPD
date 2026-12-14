library(dplyr)
library(ggplot2)
library(zoo)
library(DBEST)

#data_11 from panel.r after processing

df <- data_11
df$year_month <- as.Date(paste0(df$year_month, "-01"))
str(df)

## DBEST CCCI -------------------------------------
# Output folder
out_dir <- "DBEST_CCCI"

if (!dir.exists(out_dir)) {
  dir.create(out_dir)
}

# Ensure year_month is a Date column
df$year_month <- as.Date(df$year_month)

# Convert period columns to Date
if (!inherits(df$period_1, "Date")) {
  df$period_1 <- as.Date(df$period_1, format = "%m/%d/%Y")
}

if (!inherits(df$period_2, "Date")) {
  df$period_2 <- as.Date(df$period_2, format = "%m/%d/%Y")
}

# Unique pixel IDs
geo_list <- unique(df$.geo)

# Loop over each pixel
for (g in geo_list) {
  
  # Subset and arrange pixel data
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Skip pixels with insufficient observations
  if (nrow(d) < 2 || all(is.na(d$CCCI))) {
    next
  }
  
  # Time-series start
  start_year <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  # DBEST time series
  ts_ccci <- ts(
    d$CCCI,
    start = c(start_year, start_month),
    frequency = 12
  )
  
  # Interpolate missing values
  ts_ccci <- na.approx(
    ts_ccci,
    na.rm = FALSE
  )
  
  # Handle remaining missing values
  if (anyNA(ts_ccci)) {
    next
  }
  
  # DBEST MODEL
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
  
  # Plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    CCCI = d$CCCI,
    Fit = as.numeric(model$Fit)
  )
  
  # DBEST breakpoint indices
  breaks <- model$End
  
  # Retain only valid breakpoint indices
  breaks <- breaks[
    !is.na(breaks) &
      breaks >= 1 &
      breaks <= nrow(plot_df)
  ]
  
  # Attack period
  attack_period <- unique(d$attack_period)[1]
  
  # Attack period boundaries
  period1 <- unique(d$period_1)[1]
  period2 <- unique(d$period_2)[1]
  
  # Skip if attack dates are unavailable
  if (is.na(period1) || is.na(period2)) {
    next
  }
  
  # Ensure chronological order
  period_start <- min(period1, period2)
  period_end <- max(period1, period2)
  
  # Breakpoint plotting data
  breakpoint_df <- data.frame(
    Breakpoint = plot_df$Time[breaks],
    Type = "DBEST changepoints"
  )
  
  # Attack boundary plotting data
  boundary_df <- data.frame(
    Boundary = c(period_start, period_end),
    Type = "Attack period boundaries"
  )
  
  # PLOT
  p <- ggplot(
    plot_df,
    aes(x = Time, y = CCCI)
  ) +
    
    # Attack period background
    geom_rect(
      data = data.frame(),
      aes(
        xmin = period_start,
        xmax = period_end,
        ymin = -Inf,
        ymax = Inf
      ),
      fill = "lightpink",
      alpha = 0.25,
      inherit.aes = FALSE
    ) +
    
    # Observed CCCI
    geom_line(
      aes(color = "Observed CCCI"),
      linewidth = 1
    ) +
    
    # DBEST fitted trend
    geom_line(
      aes(
        y = Fit,
        color = "DBEST fitted trend"
      ),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # DBEST changepoints
    geom_vline(
      data = breakpoint_df,
      aes(
        xintercept = Breakpoint,
        color = Type
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Attack period boundaries
    geom_vline(
      data = boundary_df,
      aes(
        xintercept = Boundary,
        linetype = Type
      ),
      color = "black",
      linewidth = 0.8,
      inherit.aes = FALSE
    ) +
    
    # Labels
    labs(
      title = paste(
        "DBEST - Geo:",
        attack_period,
        "2023"
      ),
      x = "Year",
      y = "CCCI"
    ) +
    
    # Color legend
    scale_color_manual(
      name = "Variables",
      values = c(
        "Observed CCCI" = "forestgreen",
        "DBEST fitted trend" = "blue",
        "DBEST changepoints" = "red"
      ),
      breaks = c(
        "Observed CCCI",
        "DBEST fitted trend",
        "DBEST changepoints"
      )
    ) +
    
    # Boundary legend
    scale_linetype_manual(
      name = "Boundaries",
      values = c(
        "Attack period boundaries" = "dashed"
      )
    ) +
    
    # Date axis
    scale_x_date(
      date_breaks = "1 year",
      date_labels = "%Y"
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
      axis.title = element_text(
        face = "bold"
      ),
      legend.position = "bottom"
    ) +
    
    guides(
      color = guide_legend(order = 1),
      linetype = guide_legend(order = 2)
    )
  
  # SAVE FIGURE
  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "DBEST_attack_",
        gsub("[^A-Za-z0-9_-]", "_", attack_period),
        "_",
        g,
        ".png"
      )
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
  
}

###------------------------------------------------------


## DBEST NDWI -------------------------------------
# Output folder
out_dir <- "DBEST_NDWI"

if (!dir.exists(out_dir)) {
  dir.create(out_dir)
}

# Ensure year_month is a Date column
df$year_month <- as.Date(df$year_month)

# Convert period columns to Date
if (!inherits(df$period_1, "Date")) {
  df$period_1 <- as.Date(df$period_1, format = "%m/%d/%Y")
}

if (!inherits(df$period_2, "Date")) {
  df$period_2 <- as.Date(df$period_2, format = "%m/%d/%Y")
}

# Unique pixel IDs
geo_list <- unique(df$.geo)

# Loop over each pixel
for (g in geo_list) {
  
  # Subset and arrange pixel data
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Skip pixels with insufficient observations
  if (nrow(d) < 2 || all(is.na(d$NDWI))) {
    next
  }
  
  # Time-series start
  start_year <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  # DBEST time series
  ts_NDWI <- ts(
    d$NDWI,
    start = c(start_year, start_month),
    frequency = 12
  )
  
  # Interpolate missing values
  ts_NDWI <- na.approx(
    ts_NDWI,
    na.rm = FALSE
  )
  
  # Handle remaining missing values
  if (anyNA(ts_NDWI)) {
    next
  }
  
  # DBEST MODEL
  model <- DBEST(
    data = ts_NDWI,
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
  
  # Plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    NDWI = d$NDWI,
    Fit = as.numeric(model$Fit)
  )
  
  # DBEST breakpoint indices
  breaks <- model$End
  
  # Retain only valid breakpoint indices
  breaks <- breaks[
    !is.na(breaks) &
      breaks >= 1 &
      breaks <= nrow(plot_df)
  ]
  
  # Attack period
  attack_period <- unique(d$attack_period)[1]
  
  # Attack period boundaries
  period1 <- unique(d$period_1)[1]
  period2 <- unique(d$period_2)[1]
  
  # Skip if attack dates are unavailable
  if (is.na(period1) || is.na(period2)) {
    next
  }
  
  # Ensure chronological order
  period_start <- min(period1, period2)
  period_end <- max(period1, period2)
  
  # Breakpoint plotting data
  breakpoint_df <- data.frame(
    Breakpoint = plot_df$Time[breaks],
    Type = "DBEST changepoints"
  )
  
  # Attack boundary plotting data
  boundary_df <- data.frame(
    Boundary = c(period_start, period_end),
    Type = "Attack period boundaries"
  )
  
  # PLOT
  p <- ggplot(
    plot_df,
    aes(x = Time, y = NDWI)
  ) +
    
    # Attack period background
    geom_rect(
      data = data.frame(),
      aes(
        xmin = period_start,
        xmax = period_end,
        ymin = -Inf,
        ymax = Inf
      ),
      fill = "lightpink",
      alpha = 0.25,
      inherit.aes = FALSE
    ) +
    
    # Observed NDWI
    geom_line(
      aes(color = "Observed NDWI"),
      linewidth = 1
    ) +
    
    # DBEST fitted trend
    geom_line(
      aes(
        y = Fit,
        color = "DBEST fitted trend"
      ),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # DBEST changepoints
    geom_vline(
      data = breakpoint_df,
      aes(
        xintercept = Breakpoint,
        color = Type
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Attack period boundaries
    geom_vline(
      data = boundary_df,
      aes(
        xintercept = Boundary,
        linetype = Type
      ),
      color = "black",
      linewidth = 0.8,
      inherit.aes = FALSE
    ) +
    
    # Labels
    labs(
      title = paste(
        "DBEST - Geo:",
        attack_period,
        "2023"
      ),
      x = "Year",
      y = "NDWI"
    ) +
    
    # Color legend
    scale_color_manual(
      name = "Variables",
      values = c(
        "Observed NDWI" = "forestgreen",
        "DBEST fitted trend" = "blue",
        "DBEST changepoints" = "red"
      ),
      breaks = c(
        "Observed NDWI",
        "DBEST fitted trend",
        "DBEST changepoints"
      )
    ) +
    
    # Boundary legend
    scale_linetype_manual(
      name = "Boundaries",
      values = c(
        "Attack period boundaries" = "dashed"
      )
    ) +
    
    # Date axis
    scale_x_date(
      date_breaks = "1 year",
      date_labels = "%Y"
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
      axis.title = element_text(
        face = "bold"
      ),
      legend.position = "bottom"
    ) +
    
    guides(
      color = guide_legend(order = 1),
      linetype = guide_legend(order = 2)
    )
  
  # SAVE FIGURE
  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "DBEST_attack_",
        gsub("[^A-Za-z0-9_-]", "_", attack_period),
        "_",
        g,
        ".png"
      )
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
  
}

###------------------------------------------------------


## DBEST NDVI -------------------------------------
# Output folder
out_dir <- "DBEST_NDVI"

if (!dir.exists(out_dir)) {
  dir.create(out_dir)
}

# Ensure year_month is a Date column
df$year_month <- as.Date(df$year_month)

# Convert period columns to Date
if (!inherits(df$period_1, "Date")) {
  df$period_1 <- as.Date(df$period_1, format = "%m/%d/%Y")
}

if (!inherits(df$period_2, "Date")) {
  df$period_2 <- as.Date(df$period_2, format = "%m/%d/%Y")
}

# Unique pixel IDs
geo_list <- unique(df$.geo)

# Loop over each pixel
for (g in geo_list) {
  
  # Subset and arrange pixel data
  d <- df %>%
    filter(.geo == g) %>%
    arrange(year_month)
  
  # Skip pixels with insufficient observations
  if (nrow(d) < 2 || all(is.na(d$NDVI))) {
    next
  }
  
  # Time-series start
  start_year <- as.numeric(format(min(d$year_month), "%Y"))
  start_month <- as.numeric(format(min(d$year_month), "%m"))
  
  # DBEST time series
  ts_NDVI <- ts(
    d$NDVI,
    start = c(start_year, start_month),
    frequency = 12
  )
  
  # Interpolate missing values
  ts_NDVI <- na.approx(
    ts_NDVI,
    na.rm = FALSE
  )
  
  # Handle remaining missing values
  if (anyNA(ts_NDVI)) {
    next
  }
  
  # DBEST MODEL
  model <- DBEST(
    data = ts_NDVI,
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
  
  # Plotting data
  plot_df <- data.frame(
    Time = d$year_month,
    NDVI = d$NDVI,
    Fit = as.numeric(model$Fit)
  )
  
  # DBEST breakpoint indices
  breaks <- model$End
  
  # Retain only valid breakpoint indices
  breaks <- breaks[
    !is.na(breaks) &
      breaks >= 1 &
      breaks <= nrow(plot_df)
  ]
  
  # Attack period
  attack_period <- unique(d$attack_period)[1]
  
  # Attack period boundaries
  period1 <- unique(d$period_1)[1]
  period2 <- unique(d$period_2)[1]
  
  # Skip if attack dates are unavailable
  if (is.na(period1) || is.na(period2)) {
    next
  }
  
  # Ensure chronological order
  period_start <- min(period1, period2)
  period_end <- max(period1, period2)
  
  # Breakpoint plotting data
  breakpoint_df <- data.frame(
    Breakpoint = plot_df$Time[breaks],
    Type = "DBEST changepoints"
  )
  
  # Attack boundary plotting data
  boundary_df <- data.frame(
    Boundary = c(period_start, period_end),
    Type = "Attack period boundaries"
  )
  
  # PLOT
  p <- ggplot(
    plot_df,
    aes(x = Time, y = NDVI)
  ) +
    
    # Attack period background
    geom_rect(
      data = data.frame(),
      aes(
        xmin = period_start,
        xmax = period_end,
        ymin = -Inf,
        ymax = Inf
      ),
      fill = "lightpink",
      alpha = 0.25,
      inherit.aes = FALSE
    ) +
    
    # Observed NDVI
    geom_line(
      aes(color = "Observed NDVI"),
      linewidth = 1
    ) +
    
    # DBEST fitted trend
    geom_line(
      aes(
        y = Fit,
        color = "DBEST fitted trend"
      ),
      linetype = "dashed",
      linewidth = 1
    ) +
    
    # DBEST changepoints
    geom_vline(
      data = breakpoint_df,
      aes(
        xintercept = Breakpoint,
        color = Type
      ),
      linetype = "dashed",
      linewidth = 1,
      inherit.aes = FALSE
    ) +
    
    # Attack period boundaries
    geom_vline(
      data = boundary_df,
      aes(
        xintercept = Boundary,
        linetype = Type
      ),
      color = "black",
      linewidth = 0.8,
      inherit.aes = FALSE
    ) +
    
    # Labels
    labs(
      title = paste(
        "DBEST - Geo:",
        attack_period,
        "2023"
      ),
      x = "Year",
      y = "NDVI"
    ) +
    
    # Color legend
    scale_color_manual(
      name = "Variables",
      values = c(
        "Observed NDVI" = "forestgreen",
        "DBEST fitted trend" = "blue",
        "DBEST changepoints" = "red"
      ),
      breaks = c(
        "Observed NDVI",
        "DBEST fitted trend",
        "DBEST changepoints"
      )
    ) +
    
    # Boundary legend
    scale_linetype_manual(
      name = "Boundaries",
      values = c(
        "Attack period boundaries" = "dashed"
      )
    ) +
    
    # Date axis
    scale_x_date(
      date_breaks = "1 year",
      date_labels = "%Y"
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
      axis.title = element_text(
        face = "bold"
      ),
      legend.position = "bottom"
    ) +
    
    guides(
      color = guide_legend(order = 1),
      linetype = guide_legend(order = 2)
    )
  
  # SAVE FIGURE
  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "DBEST_attack_",
        gsub("[^A-Za-z0-9_-]", "_", attack_period),
        "_",
        g,
        ".png"
      )
    ),
    plot = p,
    width = 8,
    height = 4,
    dpi = 300
  )
  
  print(p)
  
}

###------------------------------------------------------
