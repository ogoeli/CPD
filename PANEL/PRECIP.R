
# ============================================================
# PRECIPITATION TREND DECOMPOSITION FOR EACH PIXEL
# WITH PIXEL-SPECIFIC ATTACK PERIOD SHADING
# ============================================================

library(tidyverse)
library(lubridate)
library(ggplot2)
library(zoo)

# ============================================================
# 1. LOAD DATA
# ============================================================

# Pixel dataset
#data_11 from panel.r after processing
df <- data_11

# Daily precipitation dataset
precip <- read_csv(
  "/scratch/ope4/CPD_PAPER/Monica_precipitation_time_series.csv"
)

# Convert precipitation dates
precip <- precip %>%
  mutate(
    date = as.Date(date, format = "%m/%d/%Y")
  ) %>%
  filter(
    !is.na(date),
    precipitation > 0
  ) %>%
  arrange(date)

# ============================================================
# 2. AGGREGATE MONTHLY PRECIPITATION
# ============================================================

monthly_avg <- precip %>%
  mutate(
    year_month = floor_date(date, "month")
  ) %>%
  group_by(year_month) %>%
  summarise(
    avg_precip = mean(precipitation, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(year_month)

# Complete missing months
monthly_avg <- monthly_avg %>%
  complete(
    year_month = seq(
      min(year_month),
      max(year_month),
      by = "month"
    )
  )

# Interpolate missing monthly averages
monthly_avg$avg_precip <- na.approx(
  monthly_avg$avg_precip,
  x = as.numeric(monthly_avg$year_month),
  na.rm = FALSE,
  rule = 2
)

# ============================================================
# 3. CONVERT TO MONTHLY TIME SERIES
# ============================================================

precip_ts <- ts(
  monthly_avg$avg_precip,
  start = c(
    year(min(monthly_avg$year_month)),
    month(min(monthly_avg$year_month))
  ),
  frequency = 12
)

# ============================================================
# 4. DECOMPOSE PRECIPITATION
# ============================================================

precip_decomp <- decompose(
  precip_ts,
  type = "additive"
)

# Extract trend component
trend <- as.numeric(
  precip_decomp$trend
)

# Prepare precipitation trend dataframe
df_precip <- data.frame(
  Month = monthly_avg$year_month,
  Trend = trend
) %>%
  filter(!is.na(Trend))

# ============================================================
# 5. DATE CONVERSION FUNCTION
# ============================================================

parse_attack_date <- function(x) {
  
  if (inherits(x, "Date")) {
    return(x[1])
  }
  
  as.Date(
    as.character(x[1]),
    tryFormats = c(
      "%m/%d/%Y",
      "%Y-%m-%d",
      "%Y%m%d"
    )
  )
}

# ============================================================
# 6. OUTPUT DIRECTORY
# ============================================================

out_dir <- "PRECIPITATION_TREND"

if (!dir.exists(out_dir)) {
  dir.create(
    out_dir,
    recursive = TRUE
  )
}

# ============================================================
# 7. UNIQUE PIXEL IDs
# ============================================================

geo_list <- unique(df$.geo)

# ============================================================
# 8. LOOP THROUGH EACH PIXEL
# ============================================================

for (i in seq_along(geo_list)) {
  
  g <- geo_list[i]
  
  # ----------------------------------------------------------
  # Extract current pixel
  # ----------------------------------------------------------
  
  d <- df %>%
    filter(.geo == g)
  
  # ----------------------------------------------------------
  # Extract pixel-specific attack dates
  # ----------------------------------------------------------
  
  period1 <- parse_attack_date(d$period_1)
  period2 <- parse_attack_date(d$period_2)
  
  # Check attack dates
  if (
    is.na(period1) ||
    is.na(period2)
  ) {
    
    warning(
      paste("Skipping pixel", i,
            "- invalid attack-period dates.")
    )
    
    next
  }
  
  # Ensure chronological order
  attack_start <- min(period1, period2)
  attack_end <- max(period1, period2)
  
  # Extract years
  attack_start_year <- year(attack_start)
  attack_end_year   <- year(attack_end)
  
  # Attack period label
  attack_period <- unique(d$attack_period)[1]
  
  
  # ============================================================
  # 8. LOOP THROUGH EACH PIXEL
  # ============================================================
  
  
  # ============================================================
  # 8. LOOP THROUGH EACH PIXEL
  # ============================================================
  
  for (i in seq_along(geo_list)) {
    
    g <- geo_list[i]
    
    # Extract current pixel
    d <- df %>%
      filter(.geo == g)
    
    # ----------------------------------------------------------
    # Extract pixel-specific attack dates
    # ----------------------------------------------------------
    
    attack1 <- parse_attack_date(d$period_1)
    attack2 <- parse_attack_date(d$period_2)
    
    # Check attack dates
    if (is.na(attack1) || is.na(attack2)) {
      
      warning(
        paste(
          "Skipping pixel", i,
          "- invalid attack-period dates."
        )
      )
      
      next
    }
    
    # Chronological dates for shading
    attack_start <- min(attack1, attack2)
    attack_end <- max(attack1, attack2)
    
    # Extract years
    attack_start_year <- year(attack_start)
    attack_end_year <- year(attack_end)
    
    # Attack period label
    attack_period <- unique(d$attack_period)[1]
    
    # ----------------------------------------------------------
    # ATTACK PERIOD SHADING
    # ----------------------------------------------------------
    
    attack_shade <- data.frame(
      xmin = attack_start,
      xmax = attack_end,
      ymin = -Inf,
      ymax = Inf
    )
    
    # ----------------------------------------------------------
    # CREATE PLOT
    # ----------------------------------------------------------
    
    p <- ggplot(
      df_precip,
      aes(x = Month, y = Trend)
    ) +
      
      # Attack period shading
      geom_rect(
        data = attack_shade,
        aes(
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax,
          fill = "Attack period"
        ),
        inherit.aes = FALSE,
        alpha = 0.25
      ) +
      
      # Precipitation trend
      geom_line(
        aes(color = "Precipitation trend"),
        linewidth = 1
      ) +
      
      # Attack 1 boundary
      geom_vline(
        xintercept = attack1,
        color = "red",
        linetype = "dashed",
        linewidth = 0.9
      ) +
      
      # Attack 2 boundary
      geom_vline(
        xintercept = attack2,
        color = "red",
        linetype = "dashed",
        linewidth = 0.9
      ) +
      
      # Dummy lines for legend
      geom_vline(
        aes(
          xintercept = attack1,
          color = "Attack boundaries",
          linetype = "Attack boundaries"
        ),
        linewidth = 0.9,
        show.legend = TRUE
      ) +
      
      # Labels
      labs(
        title = paste(
          "Precipitation Trend - Pixel",
          i,
          "|",
          attack_period,
          attack_end_year
        ),
        x = "Time (Years)",
        y = "Trend in Precipitation (mm)",
        fill = "Legend",
        color = "Legend",
        linetype = "Legend"
      ) +
      
      # Color legend
      scale_color_manual(
        values = c(
          "Precipitation trend" = "black",
          "Attack boundaries" = "red"
        )
      ) +
      
      # Fill legend
      scale_fill_manual(
        values = c(
          "Attack period" = "lightpink"
        )
      ) +
      
      # Line legend
      scale_linetype_manual(
        values = c(
          "Attack boundaries" = "dashed"
        )
      ) +
      
      # X-axis
      scale_x_date(
        date_breaks = "1 year",
        date_labels = "%Y"
      ) +
      
      # Theme
      theme_minimal(base_size = 13) +
      
      theme(
        legend.position = "bottom",
        legend.title = element_text(face = "bold"),
        legend.text = element_text(size = 10),
        legend.box = "horizontal",
        
        panel.border = element_rect(
          colour = "black",
          fill = NA,
          linewidth = 1.2
        ),
        
        plot.title = element_text(
          face = "bold",
          hjust = 0.5
        ),
        
        axis.title = element_text(
          face = "bold"
        ),
        
        axis.text = element_text(
          face = "bold",
          color = "black"
        )
      )
    
    # ----------------------------------------------------------
    # SAVE INDIVIDUAL PIXEL PLOT
    # ----------------------------------------------------------
    
    ggsave(
      filename = file.path(
        out_dir,
        paste0(
          "Precipitation_Trend_Pixel_",
          sprintf("%03d", i),
          ".png"
        )
      ),
      plot = p,
      width = 10,
      height = 5,
      dpi = 300
    )
    
    print(p)
    
    message(
      "Completed pixel ",
      i,
      " of ",
      length(geo_list),
      " | Attack 1: ",
      attack1,
      " | Attack 2: ",
      attack2
    )
    
  }
  
  # ----------------------------------------------------------
  # SAVE INDIVIDUAL PIXEL PLOT
  # ----------------------------------------------------------
  
  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "Precipitation_Trend_Pixel_",
        sprintf("%03d", i),
        ".png"
      )
    ),
    plot = p,
    width = 10,
    height = 5,
    dpi = 300
  )
  
  print(p)
  
  message(
    "Completed pixel ",
    i,
    " of ",
    length(geo_list),
    " | Attack period: ",
    attack_start,
    " to ",
    attack_end, 
  )
  
}

# ============================================================

