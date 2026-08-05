library(tidyverse)
library(raster)
library(data.table)
library(terra)
library(gdistance)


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

