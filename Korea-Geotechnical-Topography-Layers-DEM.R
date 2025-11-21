# Paper Title : Geotechnical dataset including soil strength, soil layer thickness, geology, and geomorphology characteristics in South Korea
#
#
# Terrain Metrics + Relative Elevation from DEM.tif
#   - Working dir:
#       ~/Desktop/~
#
#   - Input:
#       DEM.tif
#   - Input Data source : https://www.ngii.go.kr/eng/main.do 
#
#   - Output:
#       Slope_3x3.tif
#       Convexity_3x3_th2.tif
#       Texture_3x3_th2.tif
#       REM_100m.tif, REM_300m.tif, REM_500m.tif, REM_1000m.tif, REM_2000m.tif
#
# Description and Purpose:
#
#   - This script is fully integrated; when executed as-is,
#     it reads DEM.tif from the working directory and computes
#     terrain metrics (slope/convexity/texture) and REM (relative elevation).

############################################################

# Working directory for this project
setwd("~/Desktop/~")

suppressPackageStartupMessages({
  library(raster)
  library(parallel)
})

########################################################################
# PART 1. Slope, Local Convexity, Surface Texture from DEM (3x3 only)
########################################################################

###############################################
# Slope, Local Convexity, Surface Texture from DEM
#
# Reference :
#   Iwahashi & Pike (2007). "Automated classifications of topography from DEMs by an unsupervised nested-means algorithm and a three-part geometric signature"
#   Iwahashi, Yamazaki, Nakano, & Endo (2021). "Classification of topography for ground vulnerability assessment of alluvial plains and mountains of Japan using 30 m DEM"
#   Choi & Kwak (2024). "Optimizing terrain classification methods for the determination of bedrock depth and the average shear wave velocity of soil"
#
# This part:
#   - Loads a DEM raster
#   - Computes:
#       (1) Slope (3x3 window, finite differences)
#       (2) Local Convexity (3x3 Laplacian-of-Gaussian-like kernel, threshold = 2)
#       (3) Surface Texture (3x3 median-based pit/peak detection, threshold = 2)
#   - Applies circular smoothing for Convexity/Texture (radius = 10 cells)
#   - Saves results as GeoTIFFs
#
###############################################

#------------------------------------------------------------
# Utility: circular kernel for smoothing
#------------------------------------------------------------
create_circle_kernel <- function(radius) {
  size   <- 2 * radius + 1
  kernel <- matrix(0, nrow = size, ncol = size)
  center <- radius + 1
  
  for (i in 1:size) {
    for (j in 1:size) {
      if (sqrt((i - center)^2 + (j - center)^2) <= radius) {
        kernel[i, j] <- 1
      }
    }
  }
  kernel
}

#------------------------------------------------------------
# 1. Slope: finite-difference using an n x n kernel
#------------------------------------------------------------
compute_slope_nxn <- function(dem, n = 3) {
  # Create finite-difference weight kernel for x-direction
  create_weight_kernel <- function(size) {
    m       <- (size - 1) / 2
    weights <- matrix(0, ncol = size, nrow = size)
    
    for (i in 1:m) {
      seq_vals1 <- c(seq(-1, -m, by = -1) * i, 0, seq(m, 1, by = -1) * i)
      weights[i, ]              <- seq_vals1
      weights[(size + 1) - i, ] <- seq_vals1
    }
    weights[m + 1, ] <- c(seq(-1, -m, by = -1) * (m + 1), 0, seq(m, 1, by = -1) * (m + 1))
    weights
  }
  
  # Normalize by sum of absolute values
  dx_weights <- create_weight_kernel(n)
  dy_weights <- t(dx_weights)
  
  dx_weights <- dx_weights / sum(abs(dx_weights))
  dy_weights <- dy_weights / sum(abs(dy_weights))
  
  # Finite differences in x and y directions (divided by cell size)
  dx <- focal(
    dem, w = dx_weights, fun = sum,
    pad = TRUE, na.rm = TRUE
  ) / res(dem)[1]
  
  dy <- focal(
    dem, w = dy_weights, fun = sum,
    pad = TRUE, na.rm = TRUE
  ) / res(dem)[2]
  
  # Convert slope magnitude to degrees
  slope_deg <- atan(sqrt(dx^2 + dy^2)) * (180 / pi)
  slope_deg
}

#------------------------------------------------------------
# 2. Local Convexity: Laplacian kernel + threshold
#------------------------------------------------------------
compute_convexity_nxn <- function(dem, n = 3, threshold = 0) {
  # Generate Laplacian kernel for n = 3, 5, or 7
  generate_laplacian_kernel <- function(size) {
    if (size == 3) {
      kernel <- matrix(
        c(0, -1,  0,
          -1,  4, -1,
          0, -1,  0),
        ncol = size, nrow = size, byrow = TRUE
      )
    } else if (size == 5) {
      kernel <- matrix(
        c(0, 0,  1, 0, 0,
          0, 1,  2, 1, 0,
          1, 2, -16, 2, 1,
          0, 1,  2, 1, 0,
          0, 0,  1, 0, 0) * -1,
        ncol = size, nrow = size, byrow = TRUE
      )
    } else if (size == 7) {
      kernel <- matrix(
        c(0, 0, 1,  1,  1, 0, 0,
          0, 1, 3,  3,  3, 1, 0,
          1, 3, 0, -7,  0, 3, 1,
          1, 3,-7,-24, -7, 3, 1,
          1, 3, 0, -7,  0, 3, 1,
          0, 1, 3,  3,  3, 1, 0,
          0, 0, 1,  1,  1, 0, 0) * -1,
        ncol = size, nrow = size, byrow = TRUE
      )
    } else {
      stop("Laplacian kernel defined only for size 3, 5, or 7.")
    }
    kernel
  }
  
  laplacian <- generate_laplacian_kernel(n)
  
  # Apply focal (sum) operation using the Laplacian kernel
  lap_img <- focal(
    dem, w = laplacian, fun = sum,
    pad = TRUE, na.rm = TRUE
  )
  
  # Values greater than threshold are convex (1), others are 0 (binary)
  convex_bin <- calc(
    lap_img,
    fun = function(x) ifelse(x > threshold, 1, 0)
  )
  
  convex_bin
}

#------------------------------------------------------------
# 3. Surface Texture: median-based pit/peak detection
#------------------------------------------------------------
compute_texture_nxn <- function(dem, n = 3, threshold = 0) {
  eq_wt <- matrix(1, nrow = n, ncol = n)
  
  # Compute median within n x n window
  med <- focal(
    dem, w = eq_wt, fun = median,
    pad = TRUE, na.rm = TRUE
  )
  
  # Difference between DEM and median
  diff <- dem - med
  
  # Binarize by absolute threshold on difference
  tex_bin <- calc(
    diff,
    fun = function(x) ifelse(abs(x) > threshold, 1, 0)
  )
  
  tex_bin
}

#------------------------------------------------------------
# Smoothing functions for Convexity and Texture
#------------------------------------------------------------
smooth_convexity_nxn <- function(img, nc = 10) {
  kern <- create_circle_kernel(nc)
  focal(img, w = kern, fun = mean, pad = TRUE, na.rm = TRUE)
}

smooth_texture_nxn <- function(img, nc = 10) {
  kern <- create_circle_kernel(nc)
  focal(img, w = kern, fun = mean, pad = TRUE, na.rm = TRUE)
}

#------------------------------------------------------------
# Main wrapper: compute terrain metrics from DEM
#------------------------------------------------------------
compute_terrain_metrics_from_dem <- function(
    dem_path,
    out_dir           = ".",
    slope_window      = 3,
    convex_window     = 3,
    texture_window    = 3,
    convex_threshold  = 2,
    texture_threshold = 2,
    smooth_radius     = 10
) {
  if (!file.exists(dem_path)) {
    stop("DEM file does not exist: ", dem_path)
  }
  
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  message("Loading DEM: ", dem_path)
  dem <- raster(dem_path)
  
  # ---- 1) Slope (3x3) ----
  message("Computing slope (", slope_window, "x", slope_window, ") ...")
  slope_r <- compute_slope_nxn(dem, n = slope_window)
  slope_name <- sprintf("Slope_%dx%d.tif", slope_window, slope_window)
  slope_path <- file.path(out_dir, slope_name)
  writeRaster(slope_r, filename = slope_path, format = "GTiff", overwrite = TRUE)
  message("Saved slope raster: ", slope_path)
  
  # ---- 2) Convexity (3x3, threshold=2) ----
  message("Computing convexity (", convex_window, "x", convex_window,
          ", threshold=", convex_threshold, ") ...")
  conv_bin <- compute_convexity_nxn(dem, n = convex_window,
                                    threshold = convex_threshold)
  conv_smooth <- smooth_convexity_nxn(conv_bin, nc = smooth_radius)
  conv_name <- sprintf("Convexity_%dx%d_th%d.tif",
                       convex_window, convex_window, convex_threshold)
  conv_path <- file.path(out_dir, conv_name)
  writeRaster(conv_smooth, filename = conv_path, format = "GTiff", overwrite = TRUE)
  message("Saved convexity raster: ", conv_path)
  
  # ---- 3) Texture (3x3, threshold=2) ----
  message("Computing texture (", texture_window, "x", texture_window,
          ", threshold=", texture_threshold, ") ...")
  tex_bin <- compute_texture_nxn(dem, n = texture_window,
                                 threshold = texture_threshold)
  tex_smooth <- smooth_texture_nxn(tex_bin, nc = smooth_radius)
  tex_name <- sprintf("Texture_%dx%d_th%d.tif",
                      texture_window, texture_window, texture_threshold)
  tex_path <- file.path(out_dir, tex_name)
  writeRaster(tex_smooth, filename = tex_path, format = "GTiff", overwrite = TRUE)
  message("Saved texture raster: ", tex_path)
  
  invisible(list(
    slope     = slope_r,
    convexity = conv_smooth,
    texture   = tex_smooth
  ))
}

########################################################################
# PART 2. Relative Elevation Model (REM) from DEM
########################################################################

###############################################
# Relative Elevation Model (REM) from DEM
#
# Description:
#   - Computes relative elevation (DEM - neighborhood mean)
#     for multiple search radii using a DEM raster.
#   - Uses a center-based moving window (within a given radius)
#     and parallel processing via 'parallel' and 'raster::clusterR'.
###############################################

#------------------------------------------------------------
# Function: get_center_based_matrix
#------------------------------------------------------------
get_center_based_matrix <- function(radius_m, cell_size) {
  offset <- floor(radius_m / cell_size)
  size   <- 2 * offset + 1
  center <- offset + 1
  
  mat <- matrix(0, nrow = size, ncol = size)
  
  for (i in 1:size) {
    for (j in 1:size) {
      dx   <- (i - center) * cell_size
      dy   <- (j - center) * cell_size
      dist <- sqrt(dx^2 + dy^2)
      if (dist <= radius_m) {
        mat[i, j] <- 1
      }
    }
  }
  
  # Exclude center cell from the mean calculation
  mat[center, center] <- 0
  mat
}

#------------------------------------------------------------
# Function: generate_focal_function
#------------------------------------------------------------
generate_focal_function <- function(weight_matrix) {
  weights_flat <- as.vector(weight_matrix)
  
  function(x) {
    neighbors <- x
    valid_idx <- which(weights_flat != 0 & !is.na(neighbors))
    if (length(valid_idx) == 0) return(NA_real_)
    mean(neighbors[valid_idx])
  }
}

#------------------------------------------------------------
# Function: compute_relative_elevation
#------------------------------------------------------------
compute_relative_elevation <- function(dem_input,
                                       radius_list,
                                       out_dir    = ".",
                                       out_prefix = "REM_",
                                       cell_size  = NULL,
                                       zero_to_na = TRUE,
                                       max_cores  = NULL) {
  # 1. Load DEM raster
  if (inherits(dem_input, "RasterLayer")) {
    dem <- dem_input
  } else if (is.character(dem_input) && length(dem_input) == 1) {
    if (!file.exists(dem_input)) {
      stop("DEM file does not exist: ", dem_input)
    }
    dem <- raster(dem_input)
  } else {
    stop("dem_input must be a file path (character) or a RasterLayer.")
  }
  
  # If cell_size is not given, infer from DEM resolution
  if (is.null(cell_size)) {
    res_vals <- res(dem)
    if (!isTRUE(all.equal(res_vals[1], res_vals[2]))) {
      warning("DEM has non-square cells; using x-resolution as cell_size.")
    }
    cell_size <- res_vals[1]
  }
  
  # Optionally convert 0-valued cells to NA
  dem_proc <- dem
  if (zero_to_na) {
    dem_proc[dem_proc == 0] <- NA
  }
  
  # Create output directory if it does not exist
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  
  # Set up parallel cluster
  if (is.null(max_cores)) {
    max_cores <- max(detectCores() - 2, 1)
  }
  cl <- makeCluster(max_cores)
  on.exit(stopCluster(cl), add = TRUE)
  
  message("Number of cores used: ", max_cores)
  start_time <- Sys.time()
  message("Computation started at: ", format(start_time))
  
  # Loop over each search radius
  for (radius in radius_list) {
    message("Processing radius = ", radius, " m ...")
    
    weights   <- get_center_based_matrix(radius_m = radius,
                                         cell_size = cell_size)
    focal_fun <- generate_focal_function(weights)
    
    clusterExport(cl, varlist = c("weights", "focal_fun"), envir = environment())
    
    neighbor_mean <- clusterR(
      dem_proc,
      raster::focal,
      args = list(
        w        = weights,
        fun      = focal_fun,
        pad      = TRUE,
        padValue = NA,
        na.rm    = FALSE
      ),
      cl = cl
    )
    
    rem_raster <- dem_proc - neighbor_mean
    names(rem_raster) <- paste0("REM_", radius, "m")
    
    out_name <- paste0(out_prefix, radius, "m.tif")
    out_path <- file.path(out_dir, out_name)
    
    writeRaster(rem_raster,
                filename = out_path,
                format   = "GTiff",
                overwrite = TRUE)
    
    message("Saved: ", out_path)
  }
  
  end_time <- Sys.time()
  message("Computation finished at: ", format(end_time))
  total_min <- round(as.numeric(difftime(end_time, start_time, units = "mins")), 2)
  message("Total elapsed time (minutes): ", total_min)
  
  invisible(TRUE)
}

########################################################################
# PART 3. Main execution using DEM.tif
########################################################################

# Name of the DEM file
dem_file <- "DEM.tif"

# 1) Compute and save Slope / Convexity / Texture (3x3, threshold=2)
compute_terrain_metrics_from_dem(
  dem_path          = dem_file,
  out_dir           = ".",
  slope_window      = 3,
  convex_window     = 3,
  texture_window    = 3,
  convex_threshold  = 2,
  texture_threshold = 2,
  smooth_radius     = 10
)

# 2) Compute and save REM (multiple search radii)
radii_m <- c(100, 300, 500, 1000, 2000)

compute_relative_elevation(
  dem_input   = dem_file,
  radius_list = radii_m,
  out_dir     = ".",
  out_prefix  = "REM_",
  zero_to_na  = TRUE
)

# All terrain metrics and REM rasters have been generated from DEM.tif.
message("All terrain metrics and REM rasters have been generated from DEM.tif.")

