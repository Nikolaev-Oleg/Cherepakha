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

# Calculate random path Dijkstra distance ####
dijkstra <- map

dijkstra[!is.na(dijkstra)] <- 1e10 # Actually, more common decision is Inf, but its harder to visualize
dijkstra[finish[1], finish[2]] <- 0

query <- list(finish, dist = 0)
covered <- list()
while (min(as.numeric(query[names(query) != 'dist'] %in% covered)) == 0) {
  covered <- append(covered, query[names(query) != 'dist'])
  
  new.query <- list()
  for(i in 1:(length(query)-1)){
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
      if(neighbours[[j]][1] > 0 & neighbours[[j]][1] < nrow(dijkstra) &
         neighbours[[j]][2] > 0 & neighbours[[j]][2] < ncol(dijkstra) &
         !is.na(dijkstra[neighbours[[j]][1], neighbours[[j]][2]]) &
         dijkstra[neighbours[[j]][1], neighbours[[j]][2]] > dijkstra[query[[i]][1], query[[i]][2]] &
         !neighbours[j] %in% query
      ){
        dist <- query$dist[i] + sqrt((neighbours[[j]][1]-query[[i]][1])^2 + (neighbours[[j]][2]-query[[i]][2])^2)
        dijkstra[neighbours[[j]][1], neighbours[[j]][2]] <- min(dijkstra[neighbours[[j]][1], neighbours[[j]][2]], dist, na.rm = T)
        filter <- append(filter, T)
      }else{
        filter<-append(filter, F)
      }
    }
    neighbours <- neighbours[filter]
    
    new.query <- append(new.query, neighbours)
  }
  new.query <- unique(new.query)
  dist <- c()
  for(i in 1:length(new.query)){
    dist <- append(dist, dijkstra[new.query[[i]][1], new.query[[i]][2]])
  }
  query <- new.query
  query$dist <- dist
  
  print(length(covered))
}

image(dijkstra)

