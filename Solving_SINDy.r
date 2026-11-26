library(readxl)
library(deSolve)
library(sindyr)
library(pracma)
library(palinsol)

clean_data <- function() {

  # Deep ocean temp
  ocean_10_original <- read_excel(
    "sosdian2009.xls",
    sheet = "23-24 MgCa BWT",
    skip = 5
  )

  ocean_150_original <- read_excel(
    "sosdian2009.xls",
    sheet = "607 MgCa BWT",
    skip = 5
  )

  ocean_10_original <- as.data.frame(ocean_10_original)
  ocean_150_original <- as.data.frame(ocean_150_original)

  ocean_temp_original <- rbind(ocean_10_original, ocean_150_original)

  ocean_temp_clean <- ocean_temp_original[, c("Age (ka)", "BWT (°C)")]
  names(ocean_temp_clean) <- c("Age", "Ocean_Temp")
  #deep_ocean_temp_clean$Age <- deep_ocean_temp_clean$Age * 1000
  ocean_temp_clean <- ocean_temp_clean[ocean_temp_clean$Age >= 10.37 & ocean_temp_clean$Age <= 400, ]
  ocean_temp_clean <- ocean_temp_clean[order(ocean_temp_clean$Age, decreasing = TRUE),]

  ice_volume_original <- read.csv(
    "rohling2021-wh-main.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#"
  )

  ice_volume_clean <- ice_volume_original[, c("t.ka.", "V_NH.SH")]
  names(ice_volume_clean) <- c("Age", "Ice_Volume")
  ice_volume_clean$Age <- ice_volume_clean$Age * -1
  ice_volume_clean <- ice_volume_clean[order(ice_volume_clean$Age), ]
  ice_volume_clean <- ice_volume_clean[ice_volume_clean$Age >= 0 & ice_volume_clean$Age <= 400, ]
  ice_volume_clean <- ice_volume_clean[order(ice_volume_clean$Age, decreasing = TRUE),]

  co2_original <- read_excel(
    "antarctica2015co2.xls",
    sheet = "CO2 Composite",
    skip = 14
  )

  co2_original <- as.data.frame(co2_original)

  co2_clean <- co2_original[, c("Gasage (yr BP)", "CO2 (ppmv)")]
  names(co2_clean) <- c("Age", "CO2")
  co2_clean$Age <- co2_clean$Age / 1000
  co2_clean <- co2_clean[co2_clean$Age >= 0 & co2_clean$Age <= 400, ]
  co2_clean <- co2_clean[order(co2_clean$Age, decreasing = TRUE),]

  # Mean ocean temp

  mean_ocean_original <- read_excel(
    "edc2021noblegastemp.xlsx", 
    skip = 116
  )

  mean_ocean_clean <- mean_ocean_original[, c("gas_age_ky", "MOT_KrN2")]
  names(mean_ocean_clean) <- c("Age", "Ocean_Temp")
  mean_ocean_clean <- mean_ocean_clean[mean_ocean_clean$Age >= 0 & mean_ocean_clean$Age <= 400, ]
  mean_ocean_clean <- mean_ocean_clean[order(mean_ocean_clean$Age, decreasing = TRUE),]

  # Sea surface temp

  SST_original <- read.csv(
    "herbert2016-odp982.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#"
  )

  SST_clean <- SST_original[, c("age_kaBP", "SST_M")]
  names(SST_clean) <- c("Age", "SST_Temp")
  # the dataset sets 0 as 1850 not 1950
  SST_clean$Age <- SST_clean$Age + 0.1
  SST_clean <- SST_clean[SST_clean$Age >= 0 & SST_clean$Age <= 400, ]
  SST_clean <- SST_clean[order(SST_clean$Age, decreasing = TRUE),]

  deep_ocean_lisick_original <- read.csv(
    "rohling2021-lr-main.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#"
  )

  deep_ocean_lisick_clean <- deep_ocean_lisick_original[, c("t.ka.", "Tw")]
  names(deep_ocean_lisick_clean) <- c("Age", "Ocean_Temp")
  deep_ocean_lisick_clean$Age <- deep_ocean_lisick_clean$Age * -1
  deep_ocean_lisick_clean <- deep_ocean_lisick_clean[order(deep_ocean_lisick_clean$Age), ]
  deep_ocean_lisick_clean <- deep_ocean_lisick_clean[deep_ocean_lisick_clean$Age >= 0 & deep_ocean_lisick_clean$Age <= 400, ]
  deep_ocean_lisick_clean <- deep_ocean_lisick_clean[order(deep_ocean_lisick_clean$Age, decreasing = TRUE),]

  avg_surface_temp_original <- read_excel(
    "41586_2016_BFnature19798_MOESM258_ESM.xlsx",
    sheet = "GAST reconstruction",
    skip = 3
  )

  avg_surface_temp_clean <- avg_surface_temp_original[, c("Time (kyr BP)","0.5")]
  names(avg_surface_temp_clean) <- c("Age", "GAST")
  avg_surface_temp_clean <- avg_surface_temp_clean[avg_surface_temp_clean$Age >= 0 & avg_surface_temp_clean$Age <= 400, ]
  avg_surface_temp_clean <- avg_surface_temp_clean[order(avg_surface_temp_clean$Age, decreasing = TRUE),]

  arctic_air_temp_original <- read.csv(
    "edc3deuttemp2007-noaa.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#"
  )

  arctic_air_temp_clean <- arctic_air_temp_original[, c("age_calBP", "Temperature")]
  names(arctic_air_temp_clean) <- c("Age", "air_temp")
  arctic_air_temp_clean <- arctic_air_temp_clean[avg_surface_temp_clean$Age >= 0 & avg_surface_temp_clean$Age <= 400, ]
  arctic_air_temp_clean <- arctic_air_temp_clean[order(arctic_air_temp_clean$Age, decreasing = TRUE),]
  arctic_air_temp_clean <- na.omit(arctic_air_temp_clean)

  australia_SST_original <- read.delim(
    "181-1123_plank_foram_SST.tab",
    header = TRUE,
    skip = 49,
    sep = "\t"
  )

  australia_SST_clean <- australia_SST_original[, c("Age..ka.BP.","SST..1.12....C.")]
  names(australia_SST_clean) <- c("Age", "SST_Temp")
  australia_SST_clean <- australia_SST_clean[australia_SST_clean$Age >= 0 & australia_SST_clean$Age <= 400, ]
  australia_SST_clean <- australia_SST_clean[order(australia_SST_clean$Age, decreasing = TRUE),]
  australia_SST_clean <- na.omit(australia_SST_clean)

  dust_df1_original <- read.csv(
    "kawamura2017-df1_dust_count-concentr.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#"
  )

  dust_df2_original <- read.csv(
    "kawamura2017-df2_dust_count-concentr.txt",
    header = TRUE,
    sep = "\t",
    comment.char = "#"
  )

  dust_transition_age <- (max(dust_df1_original$age_aicc2012))
  dust_df2_clean <- dust_df2_original[dust_df2_original$age_aicc2012 > dust_transition_age, ]
  names(dust_df2_clean) <- c(names(dust_df1_original))
  dust_original <- rbind(dust_df1_original, dust_df2_clean)

  dust_clean <- dust_original[, c("age_aicc2012", "dust_concentration")]
  names(dust_clean) <- c("Age", "Dust")
  dust_clean$Age <- dust_clean$Age / 1000
  dust_clean <- dust_clean[dust_clean$Age >= 0 & dust_clean$Age <= 400, ]
  dust_clean <- dust_clean[order(dust_clean$Age, decreasing = TRUE),]
  dust_clean <- na.omit(dust_clean)

  # Deep ocean temp (Shakun et al. 2015 stack)
  shakun_ocean_original <- read_excel(
    "1-s2.0-S0012821X15003404-mmc2.xlsx",
    sheet = "Stacks"
  )

  shakun_ocean_original <- as.data.frame(shakun_ocean_original)

  shakun_ocean_clean <- shakun_ocean_original[, c("Age", "Deep ocean temperature")]
  names(shakun_ocean_clean) <- c("Age", "Ocean_Temp")
  shakun_ocean_clean <- shakun_ocean_clean[shakun_ocean_clean$Age >= 0 & shakun_ocean_clean$Age <= 400, ]
  shakun_ocean_clean <- shakun_ocean_clean[order(shakun_ocean_clean$Age, decreasing = TRUE),]
  shakun_ocean_clean <- na.omit(shakun_ocean_clean)


  #return(list(ice_volume_clean, co2_clean, ocean_temp_clean))
  #return(list(ice_volume_clean, co2_clean, mean_ocean_clean))
  #return(list(ice_volume_clean,co2_clean,SST_clean))
  #return(list(ice_volume_clean,co2_clean,deep_ocean_lisick_clean))
  #return(list(ice_volume_clean,co2_clean,deep_ocean_lisick_clean,SST_clean))
  #return(list(ice_volume_clean,co2_clean,ocean_temp_clean,australia_SST_clean))
  #return(list(ice_volume_clean, co2_clean, ocean_temp_clean,SST_clean))
  #return(list(ice_volume_clean, co2_clean, ocean_temp_clean,avg_surface_temp_clean))
  #return(list(ice_volume_clean, co2_clean, ocean_temp_clean,avg_surface_temp_clean, arctic_air_temp_clean))
  #return(list(ice_volume_clean,co2_clean))
  #return(list(ice_volume_clean, co2_clean, ocean_temp_clean,avg_surface_temp_clean, SST_clean, dust_clean))
  return(list(ice_volume_clean, co2_clean, shakun_ocean_clean))
}

datasets <- clean_data()

ice_volume_clean <- datasets[[1]]
co2_clean <- datasets[[2]]
ocean_temp_clean <- datasets[[3]]
#SST_clean <- datasets[[5]]
#GAST_clean <- datasets[[4]]
#dust_clean <- datasets[[6]]
#air_temp_clean <- datasets[[5]]

#dt <- 0.01

dt <- 0.1

# Time span
# Here we defien a common_timescale for the datasets
common_timescale <- seq(400, 11, by = -dt)
model_time <- seq(from = 0, by = dt, length.out = length(common_timescale))

# Consistent smoothing: every dataset is smoothed with the same Gaussian kernel width (in kyr)
sigma_kyr <- 3

consistent_smooth <- function(age, value, grid, sigma) {
  # Remove missing values
  ok <- !is.na(age) & !is.na(value)
  age <- age[ok]
  value <- value[ok]

  # Compute the smoothed curve on a 0.1 kyr grid (fast), then interpolate onto the fine grid
  coarse_grid <- seq(min(grid), max(grid), by = 0.1)

  fitted <- sapply(coarse_grid, function(t0) {
    d <- age - t0                         # distance of each data point from t0
    w <- exp(-0.5 * (d / sigma)^2)        # Gaussian (bell curve) weights
    w <- w / max(w)                       # rescale so the nearest point has weight 1 (avoids 0/0 in big gaps)
    sum(w * value) / sum(w)               # weighted average of nearby points
  })

  splinefun(coarse_grid, fitted, method = "natural")(grid)
}

smooth_ice <- consistent_smooth(ice_volume_clean$Age, ice_volume_clean$Ice_Volume, common_timescale, sigma_kyr)
smooth_co2 <- consistent_smooth(co2_clean$Age, co2_clean$CO2, common_timescale, sigma_kyr)
smooth_ocean_temp <- consistent_smooth(ocean_temp_clean$Age, ocean_temp_clean$Ocean_Temp, common_timescale, sigma_kyr)

# Create data on the same timescale for Ice extent, Co2 concenntration and deep ocean temp

#smooth_ice_fit <- smooth.spline(ice_volume_clean$Age,  ice_volume_clean$Ice_Volume)
#smooth_ice <- predict(smooth_ice_fit, common_timescale)$y

#smooth_co2_fit <- smooth.spline(co2_clean$Age,  co2_clean$CO2)
#smooth_co2 <- predict(smooth_co2_fit, common_timescale)$y

#smooth_ocean_temp_fit <- smooth.spline(ocean_temp_clean$Age,  ocean_temp_clean$Ocean_Temp)
#smooth_ocean_temp <- predict(smooth_ocean_temp_fit, common_timescale)$y

#smooth_SST_fit <- smooth.spline(SST_clean$Age, SST_clean$SST_Temp)
#smooth_SST <- predict(smooth_SST_fit, common_timescale)$y

#smooth_GAST_fit <- smooth.spline(GAST_clean$Age, GAST_clean$GAST)
#smooth_GAST <- predict(smooth_GAST_fit, common_timescale)$y

#smooth_Dust_fit <- smooth.spline(dust_clean$Age, dust_clean$Dust)
#smooth_Dust <- predict(smooth_Dust_fit, common_timescale)$y

#smooth_air_temp_fit <- smooth.spline(air_temp_clean$Age, air_temp_clean$air_temp)
#smooth_air_temp <- predict(smooth_air_temp_fit, common_timescale)$y

normalized_min_max <- function(x) {
  (x - min(x)) / (max(x) - min(x))
}

normalized <- function(x) {
  (x - mean(x)) / sd(x)
}

solar_radiation <- function(common_timescale) {

  # Palinsol requires ages in years before present but our common_timescale is in ky BP so we multiply it by 1000. 
  # They also consider present as 0 and negatives as going back in time so we multiply our time axis to reflect the paleoclimate data
  orbital_time <- -common_timescale * 1000

  #print(head(orbital_time))

  # We want the oldest time to be our first timestep so we must reverse the order to go from 500 kt BP to 0
  #orbital_time <- rev(orbital_time)

  latitude <- 65 * pi/180 # (radians)

  insolation <- function(times, astrosol=ber78,...)
  sapply(times, function(tt) Insol(orbit=astrosol(tt), lon = pi/2, lat = latitude))

  # Daily mean incoming solar radiation at TOA (W/m2)
  isl <- insolation(orbital_time, ber78)
  #print(head(isl))
  #print(head(orbital_time))
  isl_df <- data.frame(age=orbital_time, isl=isl)
  return(isl_df)
}

# Used for dataset data
isl_df <- solar_radiation(common_timescale = common_timescale)

isl <- as.matrix(isl_df$isl)
isl_normalized <- (isl - mean(isl)) / sd(isl)

# Here we interpolate the insolation data based on the common_timescale for the datasets
R_interp <- approxfun(model_time, isl_normalized, rule = 2)

xs <- data.frame(
  x = smooth_ice,
  y = smooth_co2,
  z = smooth_ocean_temp
  #added_nonsense = sin(2 * pi * common_timescale / 5)
  #w = smooth_GAST,
  #v = smooth_SST,
  #s = smooth_Dust
  #v = smooth_air_temp
)

# Get rid of NA values
xs <- na.omit(xs)

xs_normalized <- as.data.frame(lapply(xs, normalized))

# print(nrow(xs_normalized))
# print(head(xs_normalized))
# print(tail(xs))

# Inital conditions for dataset data, we use the first row of the datasets
#initial_conditions <- as.numeric(xs_normalized[1,])
#initial_conditions_2D <- initial_conditions[1:2]
#initial_conditions_3D <- initial_conditions[1:3]
#initial_conditions_4D <- initial_conditions[1:4]

#lambda_values = list(0, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.1)

#Theta_2 <- features(cbind(xs_normalized, u  = as.numeric(isl_normalized)), polyorder = 2)

#for (lam in lambda_values) {
#  # Using SINDyr library
#  sindy.obj = sindyc(xs = xs_normalized, u = isl_normalized, dt = dt, lambda = lam)
#  cat("\n========================\n")
#  cat("Lambda =", lam, "\n")
#  cat("========================\n")
#  print(get_equations(sindy.obj$B))
#}

#sindy.obj = sindyc(xs = xs_normalized, u = isl_normalized, dt = dt, lambda = 0.015)
#print(sindy.obj$B)
#print(get_equations(sindy.obj$B))

#sindy.obj <- sindy(xs = xs_normalized, dt = dt, lambda = 0.03)
#print(sindy.obj$B)
#print(get_equations(sindy.obj$B))