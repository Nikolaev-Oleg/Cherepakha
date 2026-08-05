library(tidyverse)
library(raster)
library(data.table)
library(terra)
library(gdistance)

path <- "E:/Temp/satellite/20230601120000-ESACCI-L4_GHRSST-SSTdepth-OSTIA-GLOB_ICDR3.0-v02.0-fv01.0.nc"

# Upload map ####
map <- rast(path)
coords <- ext(0, 60, 50, 80) # remove hardcoding
map <- crop(map, coords)

target_crs <- "ESRI:54009"
target_res <- 5500 # remove hardcoding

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

# Calculate Dijkstra distance conventionally ####
dijkstra <- map
visited <- map

dijkstra[!is.na(dijkstra)] <- 1e10 # Actually, more common decision is Inf, but its harder to visualize
dijkstra[finish[1], finish[2]] <- 0
visited[!is.na(visited)] <- 0

query <- list(finish, dist = 0)
while (length(visited[!is.na(visited) & visited==0]) > 0){
  new.query <- list()
  for(i in 1:(length(query)-1)){
    visited[query[[i]][1], query[[i]][2]] <- 1
    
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
      if(neighbours[[j]][1] <= 0 | neighbours[[j]][1] > nrow(dijkstra)){
        filter<-append(filter, F)
      }else if(neighbours[[j]][2] <= 0 | neighbours[[j]][2] > ncol(dijkstra)){
          filter<-append(filter, F)
      }else if(is.na(dijkstra[neighbours[[j]][1], neighbours[[j]][2]])){
            filter<-append(filter, F)
      }else if(visited[neighbours[[j]][1], neighbours[[j]][2]] == 1){
              filter<-append(filter, F)
      }else if(neighbours[j] %in% query){
                filter<-append(filter, F)}else{
                  filter <- append(filter, T)
                  }
    }
    neighbours <- neighbours[filter]
    
    if(length(neighbours) > 0){
      for(j in 1:length(neighbours)){
        dist <- query$dist[i] + sqrt((neighbours[[j]][1]-query[[i]][1])^2 + (neighbours[[j]][2]-query[[i]][2])^2)
        dijkstra[neighbours[[j]][1], neighbours[[j]][2]] <- min(dijkstra[neighbours[[j]][1], neighbours[[j]][2]], dist, na.rm = T)
      }
      new.query <- append(new.query, neighbours)
    }
  }
  new.query <- unique(new.query)
  dist <- c()
  
  if(length(new.query) > 0){
    for(i in 1:length(new.query)){
      dist <- append(dist, dijkstra[new.query[[i]][1], new.query[[i]][2]])
    }
  }
  query <- new.query
  query$dist <- dist
  
  print(length(visited[!is.na(visited) & visited == 1]))
}

image(dijkstra)

dijkstra_long <- dijkstra %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column('lon') %>%
  pivot_longer(cols = !lon, names_to = 'lat', values_to = 'dist') %>%
  mutate(lat = lat %>%
           str_remove('V') %>%
           as.numeric(),
         lon = as.numeric(lon))
dijkstra_long$dist[dijkstra_long$dist == 1e10] <- 0

ggplot(dijkstra_long, aes(lat, -lon, colour = dist))+
  geom_tile()+
  theme_classic()+
  scale_colour_continuous(type = 'viridis')
