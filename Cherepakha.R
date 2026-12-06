if(!require(tidyverse))install.packages('tidyverse')
if(!require(raster))install.packages('raster')
if(!require(data.table))install.packages('data.table')
if(!require(terra))install.packages('terra')
if(!require(gdistance))install.packages('gdistance')
if(!require(glue))install.packages('glue')

library(tidyverse)
library(raster)
library(data.table)
library(terra)
library(gdistance)
library(glue)

prepare_map_multi <- function(path, lat_min, lat_max, lon_min, lon_max){
  map <- rast(path)
  
  # Crop the map 
  crop_window <- ext(lon_min, lon_max, lat_min, lat_max)
  map <- crop(map, crop_window)
  
  map_init <- map # Save cropped map
  
  print(map)
  time_raw <- map@ptr[["time"]]
  date <- as.POSIXct(time_raw, origin = "1970-01-01", tz = "UTC")
  
  img <- map@ptr[["names"]]
  
  df <- data.frame(img = img, date = date) %>%
    subset(str_detect(img, '^analysed_sst_')) %>%
    arrange(desc(date))
  
  # Project to equal pixel area format
  map <- project(map,
                 "ESRI:54009",
                 method = "bilinear") 
  pixel_len <- res(map)
  
  out_list <- list()
  for(i in df$img){
    map_dated <- map[[i]] %>%
      as.matrix(wide = T) %>%
      t()
    out <- list(map_dated, map_init, pixel_len)
    names(out) <- c('map', 'map_init', 'pixel_len')
    out_list <- append(out_list, list(out))
  }
  
  names(out_list) <- df$date
  return(out_list)
}
run_cherepakha <- function(map, dist_map, start, finish, start_hp, limit, max_dist, max_steps = 1000, rand = 10, logs){
  if(!all(dim(map) == dim(dist_map)))stop('Tempereture map and distance map have different dimensions')
  # Set starting conditions
  hp <- start_hp # set hp
  position <- start # set position
  path_len <- 0 # length of Cherepakha's path
  bad_positions<-data_frame(x = NA, y = NA, id = NA, hp = NA) # points from which finish cannot be reached
  steps <- 0
  random_walk <- rand
  
  while(!all(position == finish) & path_len < max_dist - 1 & steps < max_steps){
    if(map[start[1], start[2]] < limit)warning('Oops, too cold at starting point')
    if(is.na(map[position[1], position[2]]))warning('Oops, the Cherepakha is on the shore')
    steps <- steps + 1
    print(glue('{steps} steps done, position: {position[1]}-{position[2]}, current SST: {map[position[1], position[2]]}'))
    random_walk = random_walk +1
    # >>>>>>>>>>>>>>>> Start making steps towards destination >>>>>>>>>>>>>>>>>>>>>>>
    
    # All possinble steps
    possible_progress<-matrix(c(position + c(1, 0),
                                position + c(-1, 0),
                                position + c(0, 1),
                                position + c(0, -1),
                                position + c(1, 1),
                                position + c(-1, 1),
                                position + c(1, -1),
                                position + c(-1, -1)),
                              ncol = 2,
                              byrow = T) %>%
      as.data.frame() %>%
      mutate(id = paste(V1, V2, sep = '_'),
             HP = hp) %>%
      as.data.table()
    possible_progress <- possible_progress[V1 >= 1 & V1 <= nrow(map) & V2 >= 1 & V2 <= ncol(map), ] # make sure Cherepakha doesn't go out of the map
    possible_progress <- possible_progress[!id %in% bad_positions$id & HP == hp, ] # make shure pixel is not listed in bad_positions
    
    # Get conditions in possible destinations
    possible_progress$temp <- NA # temperature
    possible_progress$dist <- NA # distance to finish
    for(i in 1:nrow(possible_progress)){
      
      # Return warning instead of error if possible_progress is empty
      try({
        possible_progress$temp[i] <- map[possible_progress$V1[i], possible_progress$V2[i]] # get temperature from temperature map
        possible_progress$dist[i] <- dist_map[possible_progress$V1[i], possible_progress$V2[i]] # get distance from distance map
      }, silent = T)
    }
    possible_progress <- na.omit(possible_progress) # Remove shores
    
    # Prohibit going back to visited positiions (preventing loops)
    if(nrow(logs) > 0){ # skip this check on the firs step
      possible_progress <- possible_progress %>%
        subset(! id %in% logs$id)
    }
    
    # If it is 1 hp and no warm pixels nearby, mark current position as bad and skip
    if(nrow(subset(possible_progress, temp >= limit)) > 0){
      possible_progress <- possible_progress %>%
        subset(temp >= limit)
    }else if(hp == 1){
      # mark current position as bad
      position <- c('x' = position[1], 'y' = position[2], 'id' = paste(position[1], position[2], sep = '_'), 'hp' = hp)
      bad_positions <- rbind(bad_positions, position)
      # return to previous position
      logs <- logs[-nrow(logs), ] # remove last log (i.e one step back)
      position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)]) # falls if problen at starting point
      hp <- logs$hp[nrow(logs)]
      random_walk <- 0
      print('Checkpoint 1:')
      print(bad_positions[nrow(bad_positions),])
      next
    }
    # If no options remained, mark current position as bad and skip
    if(nrow(possible_progress) == 0){
      # mark current position as bad
      position <- c('x' = position[1], 'y' = position[2], 'id' = paste(position[1], position[2], sep = '_'),'hp' = hp)
      bad_positions <- rbind(bad_positions, position)
      # return to previous position
      logs <- logs[-nrow(logs), ] # remove last log (i.e one step back)
      position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
      hp <- logs$hp[nrow(logs)]
      random_walk <- 0
      next
      print('Checkpoint 2')
    }
    
    # Proceed to the neighboring pixel which minimizes the distance to finish
    # If several pixels are equal, select random with probability proportional to temperature
    if(random_walk > rand){
      current_dist <- dist_map[position[1], position[2]]
      forward_options <- subset(possible_progress, dist < current_dist)
      if(nrow(forward_options) > 0){
        progress <- subset(forward_options, dist == min(dist)) %>% sample_n(1)
      } else {
        progress <- subset(possible_progress, dist == min(dist)) %>% sample_n(1)
      }
    } else {
      progress <- possible_progress %>% sample_n(1)
    }
    position <- c(progress$V1, progress$V2) # Progress to the selected pixel
    if(progress$temp < limit) hp <- hp-1 # If too cold, hit Cherepakha
    if(progress$temp >= limit) hp <- start_hp # If warm, heal Cherepakha
    
    # If not at bad pixel and hp > 0, add position to logs
    if(nrow(subset(bad_positions, x == position[1] & y == position[2] & hp == hp)) == 0 & hp >0){
      new_log <- data_frame(x = position[1],
                            y = position[2],
                            temp = map[position[1], position[2]],
                            dist = dist_map[position[1], position[2]],
                            hp = hp,
                            id = paste(position[1], position[2], sep = '_'))
      path_len <- path_len + abs(logs$dist[nrow(logs)] - new_log$dist[nrow(new_log)])
      new_log$path_len <- path_len
      logs <- rbind(logs, new_log)
    }
    print(glue('Path length: {path_len}
Position: {position[1]}, {position[2]}'))
  }
  return(logs)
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

for(year in 2003:2026){
  path <- list.files(glue('LandSat/{year}'), full.names = T)
  
  lon_min = 31.7313
  lon_max = 44.96159
  lat_min = 63.23861
  lat_max = 70.77235
  
  lon = 33.1474
  lat = 70.2265
  finish_init <- c(lat, lon)
  
  wgs_start <- c(65.5264, 37.9203)
  #finish <- c(lat, lon)
  start_hp <- 1
  limit <- 10 # 10 C
  max_dist_init <- 100000
  
  maps <- prepare_map_multi(path, lat_min, lat_max, lon_min, lon_max)
  load('dijkstra.rda')
  
  success_logs <- data_frame(day = NULL,
                             success = NULL,
                             path = NULL)
  
  for(day in 1:length(maps)){
    start <- project_point(path, wgs_start)
    finish <- project_point(path, finish_init)
    finish_id <- paste(finish[1], finish[2], sep = '_')
    
    #map <- maps[[day]]$map
    max_dist = max_dist_init/maps[[day]]$pixel_len[1]
    logs <- data_frame(x = start[1], y = start[2], # current position
                       temp = maps[[day]]$map[start[1], start[2]], # temperature at current position
                       dist = dijkstra[start[1], start[2]], #  distance to finish
                       hp = start_hp, # current hp
                       path_len = 0,
                       id = paste(x, y, sep = '_')) # current path length
    
    maps_temp <- maps[day:length(maps)]
    i <- 1
    while(i <= length(maps_temp) & ! finish_id %in% logs$id){
      #map <- maps$map[i]
      #map <- prepare_map(map, lat_min, lat_max, lon_min, lon_max)
      #max_dist = max_dist_init/maps[[day]]$pixel_len[1]
      cherepakha_path <- run_cherepakha(maps_temp[[i]]$map, dijkstra, start, finish, start_hp, limit, max_dist = max_dist, logs=logs)
      start <- c(cherepakha_path$x[nrow(cherepakha_path)], cherepakha_path$y[nrow(cherepakha_path)])
      print(glue('New start: {cherepakha_path$x[nrow(cherepakha_path)]}-{cherepakha_path$y[nrow(cherepakha_path)]}'))
      logs <- cherepakha_path
      i <- i+1
    }
    success <- finish_id %in% logs$id
    temp <- data_frame(day = names(maps)[day],
                       success = success,
                       path = nrow(cherepakha_path))
    success_logs <- rbind(success_logs, temp)
    print(glue('Start: {names(maps)[day]} Success: {success} Path: {nrow(cherepakha_path)}'))
    
    if (exists("removeTmpFiles")) removeTmpFiles(h = 0) # For 'raster' package
    if (exists("tmpFiles")) tmpFiles(remove = TRUE)     # For 'terra' package
    
    gc() 
    
    write.csv(success_logs, file = glue('logs_{year}.csv'), quote = F, row.names = F)
  }
}

