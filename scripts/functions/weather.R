# Check the daily temperature and precipitation records used in Figure 2.
weather_path <- "data/clean/weather_daily.csv"
weather_dates <- seq(as.Date("2025-03-01"), as.Date("2025-11-07"), by = "day")

read_weather <- function() {
  if (!file.exists(weather_path)) {
    stop("Missing measurements: ", weather_path, call. = FALSE)
  }

  # Check the file both in run_all.R and when redrawing Fig. 2 on its own.
  weather <- read.csv(weather_path, na.strings = c("", "NA"))
  if (!identical(names(weather), c("date", "air_temp", "precip_mm", "gauge"))) {
    stop("Check the column names in ", weather_path)
  }

  # The published series has one row per day, including days without rain.
  weather$date <- as.Date(weather$date, format = "%Y-%m-%d")
  if (nrow(weather) != length(weather_dates) || anyNA(weather) ||
      any(weather$date != weather_dates) ||
      !is.numeric(weather$air_temp) || !all(is.finite(weather$air_temp)) ||
      !is.numeric(weather$precip_mm) || !all(is.finite(weather$precip_mm)) ||
      any(weather$precip_mm < 0)) {
    stop("Check the dates, air temperatures and rainfall totals in ", weather_path)
  }

  # The second gauge fills a three-day gap in the Waldegg record.
  gap <- seq(as.Date("2025-07-13"), as.Date("2025-07-15"), by = "day")
  expected_gauge <- ifelse(weather$date %in% gap, "LWF Uitikon Freiland", "MeteoSwiss Waldegg")
  if (any(weather$gauge != expected_gauge)) stop("Check the gauge names in ", weather_path)
  weather
}
