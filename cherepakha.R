library(tidyverse)
library(raster)
library(data.table)
library(terra)

# Random map ####
random_c <- rnorm(100, 10, 3)
random_map <- matrix(random_c, ncol = 1)
for(i in 1:99){
  random_c <- random_c + rnorm(100, 0, 1)
  random_map <- cbind(random_map, random_c)
}

na_matrix <- matrix(c(sample(1:100, 10), sample(1:100, 10)),
                    ncol = 2,
                    byrow = T)
i <- 1
while(i < 10000){
  temp <- sample(1:nrow(na_matrix), 1)
  temp <- na_matrix[temp, ]
  new_row <- c(temp[1] + sample(0:2, 1, prob = c(.48, .48, .04)),
               temp[2] + sample(0:2, 1, prob = c(.48, .48, .04)))
  if(new_row[1] >= 1 & new_row[1] <= 100 & new_row[2] >= 1 & new_row[2] <= 100){
    na_matrix <- rbind(na_matrix, new_row)
    random_map[new_row[1], new_row[2]] <- NA
    i <- i+1
  }
}

random_map[random_map < 0] <- 0.1

image(random_map, useRaster = T)

# Cherepakha journey ####
map <- map
start <- c(50, 550)
finish <- c(300, 150)
start_hp <- 3
limit <- 277
r <- 2
max_steps <- 1000
wobbling <- 10
wobbling_steps <- 10

logs <- data_frame(x = start[1], y = start[2], 
                   temp = map[start[1], start[2]], 
                   dist = sqrt((finish[1] - start[1])^2 + (finish[2] - start[2])^2),
                   hp = start_hp)
hp <- start_hp
position <- start
bad_positions<-data_frame(x = NA, y = NA, hp = NA)

while(min(position == finish) != 1){ # proceed until Cherepakha reaches the destination
  if(map[start[1], start[2]] < limit)stop('Oops, too cold at starting point') 
  if(nrow(logs) == 0)stop('Cherepakha cannot reach the destination') # nrow(logs) == 0 only when there in no path from start to finish
  if(is.na(map[position[1], position[2]]))stop('Oops, the Cherepakha is on the shore')
  
  is.wobbling <- sample(c(0, 1), 1, prob =c(100, wobbling))
  
  if(! is.wobbling){
    # Cherepakha can proceed to neighbouring cells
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
      as.data.table() 
    
    possible_progress <- possible_progress[V1 >= 1 & V1 <= nrow(map) & V2 >= 1 & V1 <= ncol(map), ] # make sure Cherepakha doesn't go out of the map 
    
    # Get conditions in possible destinations
    possible_progress$temp <- NA
    possible_progress$dist <- NA
    for(i in 1:nrow(possible_progress)){
      try({possible_progress$temp[i] <- map[possible_progress$V1[i], possible_progress$V2[i]]
      possible_progress$dist[i] <- sqrt((finish[1] - possible_progress$V1[i])^2 + (finish[2] - possible_progress$V2[i])^2)
      }, silent = T)
    }
    
    possible_progress <- na.omit(possible_progress) # Remove pixels representing shores or out of bonds
    last_log <- logs[nrow(logs)-1, c('x', 'y', 'hp')]
    if(nrow(last_log) > 0){
      possible_progress <- subset(possible_progress, V1 != last_log$x | V2 != last_log$y) # prohibit going back
    }
    
    # Proceed to the neighboring pixel which minimizes the distance to finish
    # If several pixels are equal, select random with probability proportional to temperature
    #progress <- subset(possible_progress, dist == min(dist)) %>%
    #sample_n(1, weight = temp)
    progress <- possible_progress %>%
      sample_n(min(r, nrow(.)), weight = (max(dist)-min(dist)+0.001)/(dist-min(dist)+0.001)) %>%
      sample_n(1, weight = temp)
    
    position <- c(progress$V1, progress$V2) # Progress to the selected pixel
    if(progress$temp < limit) hp <- hp-1 # If too cold, hit Cherepakha
    if(progress$temp >= limit) hp <- start_hp # If warm, heal Cherepakha
    
    # If progressed to a bad position (cannot reach the destination from here with given hp),
    # than step back and remove the position from possibilities,
    # than try again until progress to nice position
    while(nrow(subset(bad_positions, x == position[1] & y == position[2] & hp == hp)) > 0){
      position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
      hp <- logs$hp[nrow(logs)]
      possible_progress<-anti_join(possible_progress, progress, by = join_by(V1, V2, temp, dist))
      
      # progress <- subset(possible_progress, dist == min(dist)) %>%
      #sample_n(1, weight = temp)
      progress <- possible_progress %>%
        sample_n(min(r, nrow(.)), weight = (max(dist)-min(dist)+0.001)/(dist-min(dist)+0.001)) %>%
        sample_n(1, weight = temp)
      
      position <- c(progress$V1, progress$V2) # Progress to the selected pixel
      if(progress$temp < limit) hp <- hp-1 # If too cold, hit Cherepakha
      if(progress$temp >= limit) hp <- start_hp # If warm, heal Cherepakha
    }
    
    # If Cherepacha died, step back, remove the last step from progress options and add 1 hp
    # Proceed until either Cherepakha progressed successfully (than heal him ) or 
    # all possible options are bad (than hp -> 0, progress -> null)
    while(hp == 0 & nrow(possible_progress) > 0){
      print('Cherepakha died, 1 step back')
      position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
      hp <- hp+1
      
      possible_progress<-anti_join(possible_progress, progress, by = join_by(V1, V2, temp, dist))
      if(nrow(possible_progress) > 0){
        #progress <- subset(possible_progress, dist == min(dist)) %>%
        #sample_n(1, weight = temp)
        progress <- possible_progress %>%
          sample_n(min(r, nrow(.)), weight = (max(dist)-min(dist)+0.001)/(dist-min(dist)+0.001)) %>%
          sample_n(1, weight = temp)
        
        position <- c(progress$V1, progress$V2)
        if(progress$temp < limit) hp <- hp-1
        if(progress$temp >= limit) hp <- start_hp
      }else{
        hp <- hp-1
        progress <- data_frame(V1 = NULL, V2 = NULL, temp = NULL, dist = NULL)
      }
    }
    
    # If all possibilities for the current pixel were checked and they are bad
    # (the product of the previous while loop)
    # Then mark current position as bad, step back and return to the beginning of the main loop
    if(hp == 0 & nrow(possible_progress) == 0){
      print('Cherepakha died, 2 steps back')
      last_log <- logs[nrow(logs), c('x', 'y', 'hp')]
      bad_positions <- rbind(bad_positions, last_log)
      logs <- logs[-nrow(logs), ]
      position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
      hp <- logs$hp[nrow(logs)]
    }
    
    # If not in bad position and hp > 0, add position to logs
    if(nrow(subset(bad_positions, x == position[1] & y == position[2] & hp == hp)) == 0 & hp >0){
      new_log <- data_frame(x = position[1], y = position[2], temp = map[position[1], position[2]], dist = sqrt((finish[1]-position[1])^2 + (finish[2]-position[2])^2), hp = hp)
      logs <- rbind(logs, new_log)
    }
    print(position)
  }
  # Sometimes Cherepakha starts wobbling for wobbling_steps steps with wobbling:100 odds ratio
  if(is.wobbling){
    print('Start wobbling')
    wobbling_step <- 1
    while(wobbling_step <= wobbling_steps){
      # Cherepakha can proceed to neighbouring cells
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
        as.data.table() 
      
      possible_progress <- possible_progress[V1 >= 1 & V1 <= nrow(map) & V2 >= 1 & V1 <= ncol(map), ] # make sure Cherepakha doesn't go out of the map 
      
      # Get conditions in possible destinations
      possible_progress$temp <- NA
      possible_progress$dist <- NA
      for(i in 1:nrow(possible_progress)){
        try({possible_progress$temp[i] <- map[possible_progress$V1[i], possible_progress$V2[i]]
        possible_progress$dist[i] <- sqrt((finish[1] - possible_progress$V1[i])^2 + (finish[2] - possible_progress$V2[i])^2)
        }, silent = T)
      }
      
      possible_progress <- na.omit(possible_progress) # Remove pixels representing shores or out of bonds
      last_log <- logs[nrow(logs)-1, c('x', 'y', 'hp')]
      if(nrow(last_log) > 0){
        possible_progress <- subset(possible_progress, V1 != last_log$x | V2 != last_log$y) # prohibit going back
      }
      
      # Proceed to the randon neighboring
      progress <- possible_progress %>%
        sample_n(1)
      
      position <- c(progress$V1, progress$V2) # Progress to the selected pixel
      if(progress$temp < limit) hp <- hp-1 # If too cold, hit Cherepakha
      if(progress$temp >= limit) hp <- start_hp # If warm, heal Cherepakha
      
      # If progressed to a bad position (cannot reach the destination from here with given hp),
      # than step back and remove the position from possibilities,
      # than try again until progress to nice position
      while(nrow(subset(bad_positions, x == position[1] & y == position[2] & hp == hp)) > 0){
        position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
        hp <- logs$hp[nrow(logs)]
        possible_progress<-anti_join(possible_progress, progress, by = join_by(V1, V2, temp, dist))
        
        # progress <- subset(possible_progress, dist == min(dist)) %>%
        #sample_n(1, weight = temp)
        progress <- possible_progress %>%
          sample_n(1)
        
        position <- c(progress$V1, progress$V2) # Progress to the selected pixel
        if(progress$temp < limit) hp <- hp-1 # If too cold, hit Cherepakha
        if(progress$temp >= limit) hp <- start_hp # If warm, heal Cherepakha
      }
      
      # If Cherepacha died, step back, remove the last step from progress options and add 1 hp
      # Proceed until either Cherepakha progressed successfully (than heal him ) or 
      # all possible options are bad (than hp -> 0, progress -> null)
      while(hp == 0 & nrow(possible_progress) > 0){
        print('Cherepakha died, 1 step back')
        position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
        hp <- hp+1
        
        possible_progress<-anti_join(possible_progress, progress, by = join_by(V1, V2, temp, dist))
        if(nrow(possible_progress) > 0){
          #progress <- subset(possible_progress, dist == min(dist)) %>%
          #sample_n(1, weight = temp)
          progress <- possible_progress %>%
            sample_n(1)
          
          position <- c(progress$V1, progress$V2)
          if(progress$temp < limit) hp <- hp-1
          if(progress$temp >= limit) hp <- start_hp
        }else{
          hp <- hp-1
          progress <- data_frame(V1 = NULL, V2 = NULL, temp = NULL, dist = NULL)
        }
      }
      
      # If all possibilities for the current pixel were checked and they are bad
      # (the product of the previous while loop)
      # Then mark current position as bad, step back and return to the beginning of the main loop
      if(hp == 0 & nrow(possible_progress) == 0){
        print('Cherepakha died, 2 steps back')
        last_log <- logs[nrow(logs), c('x', 'y', 'hp')]
        bad_positions <- rbind(bad_positions, last_log)
        logs <- logs[-nrow(logs), ]
        position <- c(logs$x[nrow(logs)], logs$y[nrow(logs)])
        hp <- logs$hp[nrow(logs)]
      }
      
      # If not in bad position and hp > 0, add position to logs
      if(nrow(subset(bad_positions, x == position[1] & y == position[2] & hp == hp)) == 0 & hp >0){
        new_log <- data_frame(x = position[1], y = position[2], temp = map[position[1], position[2]], dist = sqrt((finish[1]-position[1])^2 + (finish[2]-position[2])^2), hp = hp)
        logs <- rbind(logs, new_log)
      }
      print(position)
      wobbling_step <- wobbling_step + 1
    }
  }
}
print ('Finish')

ggplot(logs, aes(x, y, colour = hp))+
  geom_path()+
  theme_classic()+
  scale_colour_continuous(type = 'viridis')

#....####
# 0.05 degree/pixel
map <- rast("E:/Temp/satellite/20230601120000-ESACCI-L4_GHRSST-SSTdepth-OSTIA-GLOB_ICDR3.0-v02.0-fv01.0.nc")
coords <- ext(0, 60, 50, 80)
map <- crop(map, coords)

target_crs <- "ESRI:54009"
target_res <- 5500

map <- project(map,
               target_crs,
               target_res,
               method = "bilinear")

map <- map$analysed_sst
map <- as.matrix(map, wide = T)

map_long <- map %>%
  as.data.frame() %>%
  rownames_to_column('lon') %>%
  pivot_longer(cols = !lon, names_to = 'lat', values_to = 'temp') %>%
  mutate(lat = lat %>%
           str_remove('V') %>%
           as.numeric(),
         lon = as.numeric(lon))

map <- t(map)
image(map)

ggplot(map_long, aes(lat, -lon, colour = temp))+
  geom_tile()+
  theme_classic()+
  scale_colour_continuous(type = 'viridis')+
  geom_path(data = logs, aes(x, -y), colour = '#dd5522')
