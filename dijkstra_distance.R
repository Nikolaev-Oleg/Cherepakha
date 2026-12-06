if(!require("tidyverse"))install.packages('tidyverse')
if(!require("raster"))install.packages('raster')
if(!require("data.table"))install.packages('data.table')
if(!require("terra"))install.packages('terra')
if(!require("gdistance"))install.packages('gdistance')
if(!require("glue"))install.packages('glue')

library(tidyverse)
library(raster)
library(data.table)
library(terra)
library(gdistance)
library(glue)

prepare_map <- function(path, lat_min, lat_max, lon_min, lon_max){
  map <- rast(path)
  
  # Crop the map 
  crop_window <- ext(lon_min, lon_max, lat_min, lat_max)
  map <- crop(map, crop_window)
  
  map_init <- map # Save cropped map
  
  # Project to equal pixel area format
  map <- project(map,
                 "ESRI:54009",
                 method = "bilinear") 
  pixel_len <- res(map)
  
  map <- map$analysed_sst %>%
    as.matrix(wide = T) %>%
    t()
  
  out <- list(map, map_init, pixel_len)
  names(out) <- c('map', 'map_init', 'pixel_len')
  
  return(out)
}

calculate_dist <- function(map, lat, lon, lon_min, lon_max, lat_min, lat_max){
  
  # Transform WGS84 coordinates into matrix cell address
  
  map <- rast(map) # Read map
  crop_window <- ext(lon_min, lon_max, lat_min, lat_max) # Crop map
  map <- crop(map, crop_window)
  map <- project(map,
                 "ESRI:54009",
                 method = "bilinear") # Transform to Mollweide
  
  wgs_pt <- vect(matrix(c(lon, lat), ncol = 2),
                 crs = "EPSG:4326") # Set coordinates in WGS84 projection
  moll_pt <- project(wgs_pt, "ESRI:54009") # Transform to Mollweide
  
  # Get cell index
  coords_moll <- geom(moll_pt)[, c("x", "y"), drop = F]
  cell_idx <- cellFromXY(map, coords_moll)
  row_col  <- rowColFromCell(map, cell_idx)
  target_row <- row_col[1, 1]
  target_col <- row_col[1, 2]
  
  # Transform raster to matrix
  map <- map$analysed_sst %>%
    as.matrix(wide = T) %>%
    t()
  
  # Calculate Dijkstra distance
  dijkstra <- map
  visited <- map
  
  dijkstra[!is.na(dijkstra)] <- 1e10 # Practically Inf, but easier to visualize
  dijkstra[target_col, target_row] <- 0
  finish <- c(target_col, target_row)
  visited[!is.na(visited)] <- 0
  query <- list(finish, dist = 0)
  
  while (length(visited[!is.na(visited) & visited == 0]) > 0 & length(query) > 1){
    new.query <- list()
    for(i in 1:(length(query)-1)){
      visited[query[[i]][1], query[[i]][2]] <- 1 # Close visited cells
      
      # Possible movements
      neighbours <-list(query[[i]] + c(1, 0),
                        query[[i]] + c(-1, 0),
                        query[[i]] + c(0, 1),
                        query[[i]] + c(0, -1),
                        query[[i]] + c(1, 1),
                        query[[i]] + c(-1, 1),
                        query[[i]] + c(1, -1),
                        query[[i]] + c(-1, -1)
      )
      
      filter<-c()
      for(j in 1:length(neighbours)){
        
        # Filter out out-of-bounds cells
        if(neighbours[[j]][1] <= 0 | neighbours[[j]][1] > nrow(dijkstra)){
          filter<-append(filter, F)
        }else if(neighbours[[j]][2] <= 0 | neighbours[[j]][2] > ncol(dijkstra)){
          filter<-append(filter, F)
          
          # Filter out land
        }else if(is.na(dijkstra[neighbours[[j]][1], neighbours[[j]][2]])){
          filter<-append(filter, F)
          
          # Filter out visited cells
        }else if(visited[neighbours[[j]][1], neighbours[[j]][2]] == 1){
          filter<-append(filter, F)
          
          # Filter out currently assessed cells
        }else if(neighbours[j] %in% query){
          filter<-append(filter, F)}else{
            filter <- append(filter, T)
          }
      }
      neighbours <- neighbours[filter]
      
      # Compute distance to all neighbors
      if(length(neighbours) > 0){
        for(j in 1:length(neighbours)){
          dist <- query$dist[i] + sqrt((neighbours[[j]][1]-query[[i]][1])^2 + (neighbours[[j]][2]-query[[i]][2])^2)
          dijkstra[neighbours[[j]][1], neighbours[[j]][2]] <- min(dijkstra[neighbours[[j]][1], neighbours[[j]][2]], dist, na.rm = T)
        }
        
        # Update query
        new.query <- append(new.query, neighbours)
      }
    }
    new.query <- unique(new.query) # Remove duplicates
    dist <- c()
    
    # Update distance map
    if(length(new.query) > 0){
      for(i in 1:length(new.query)){
        dist <- append(dist, dijkstra[new.query[[i]][1], new.query[[i]][2]])
      }
    }
    query <- new.query # Update query
    query$dist <- dist
    
    print(glue('{length(visited[!is.na(visited) & visited == 1])} pixels processed out of {length(visited[is.na(visited)])}'))
  }
  
  dijkstra_long <- dijkstra %>%
    t() %>%
    as.data.frame() %>%
    rownames_to_column('lon') %>%
    pivot_longer(cols = !lon, names_to = 'lat', values_to = 'dist') %>%
    mutate(lat = lat %>%
             str_remove('V') %>%
             as.numeric(),
           lon = as.numeric(lon))
  dijkstra_long$dist[dijkstra_long$dist == 1e10] <- NA
  
  save(dijkstra, file = 'dijkstra.rda')
  print(glue('Distance map saved as ./dijkstra.rda
        lat = {lat}
        lon = {lon}
        lon_min = {lon_min}
        lon_max = {lon_max}
        lat_min = {lat_min}
        lat_max = {lat_max}'))
  
  save(dijkstra_long, file = 'dijkstra_long.rda')
  print('Long format distance map saved as ./dijkstra_long.rda')
  
  return(dijkstra)
}

parse_maps <- function(dir, year_start, year_stop, day_start, day_stop){
  maps <- list.files(dir) %>%
    subset(str_detect(., '\\.nc$'))
  year <- str_sub(maps, 1, 4) %>%
    as.numeric()
  day <- str_sub(maps, 5, 8) %>%
    str_remove('^0') %>%
    as.numeric()
  date <- str_sub(maps, 1, 8) %>%
    as.numeric()
  
  maps <- data_frame(map = paste(dir, maps, sep = '/'),
                     year = year,
                     day = day,
                     date = date) %>%
    subset(year >= year_start & year <= year_stop) %>%
    subset(day >= day_start & day <= day_stop) %>%
    arrange(desc(date))
  
  return(maps)
}

project_point <- function(map, point){
  map <- rast(map) # Read map
  crop_window <- ext(lon_min, lon_max, lat_min, lat_max) # Crop map
  map <- crop(map, crop_window)
  map <- project(map,
                 "ESRI:54009",
                 method = "bilinear") # Transform to Mollweide
  
  wgs_pt <- vect(matrix(point[c(2, 1)], ncol = 2),
                 crs = "EPSG:4326") # Set coordinates in WGS84 projection
  moll_pt <- project(wgs_pt, "ESRI:54009") # Transform to Mollweide
  
  # Get cell index
  coords_moll <- geom(moll_pt)[, c("x", "y"), drop = F]
  cell_idx <- cellFromXY(map, coords_moll)
  row_col  <- rowColFromCell(map, cell_idx)
  target_row <- row_col[1, 1]
  target_col <- row_col[1, 2]
  
  return(c(target_col, target_row))
}

#............... MAIN ...............

dir <- "path/to/directory/with/nc_files"

year_start = 2019
year_stop = 2024
day_start = 720
day_stop = 920

lon_min = 31.7313
lon_max = 44.96159
lat_min = 63.23861
lat_max = 70.77235

lon = 33.1474
lat = 70.2265

wgs_start <- c(65.5264, 37.9203)
finish <- c(lat, lon)
start_hp <- 1
limit <- 283 # 10 C
max_dist <- 1000
lowering = 0.999

# ....................... Start process ....................
maps <- parse_maps(dir, year_start, year_stop, day_start, day_stop)
start <- project_point(maps$map[1], wgs_start)
finish <- project_point(maps$map[1], finish)
map <- maps$map[1]

dijkstra <- calculate_dist(map, lat, lon, lon_min, lon_max, lat_min, lat_max)
save(dijkstra, file = 'dijkstra.rda')
