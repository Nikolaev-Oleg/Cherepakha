library(tidyverse)
library(glue)
library(dunn.test)
library(patchwork)

min.path <- 882
df <- data.frame(day = NA, success = NA, path = NA, year = NA)
for(year in 2003:2026){
  temp <- read.csv(glue('./LandSat/logs_{year}.csv')) %>%
    mutate(day = str_remove(day, ' 09:00:00'),
           year = year,
           day = str_sub(day, 6, 10),
           path = case_when(success == 0 ~ Inf,
                            .default = path),
           path = min.path/path)
  
  df <- full_join(df, temp) %>%
    na.omit()
}

dunn.test(df$path, df$year, method = 'bh', altp = T)
cor.test(df$path, df$year, method = 'spearman')

df <- df %>%
  mutate(day_date = as.Date.character(day, '%m-%d'),
         day = case_when(day_date < as.Date.character('07-19', '%m-%d') ~ '05-20:07-18',
                         .default = day)
  ) %>%
  subset(year > 2011) %>%
  mutate(year = case_when(year < 2013 ~ '2003-2012',
                          .default = as.character(year))
         )

p1<- ggplot(df, aes(as.factor(year), day, fill = path))+
  geom_tile()+
  theme_classic()+
  scale_fill_continuous(type = 'viridis',name = 'RTL')+
  xlab('Year')+
  ylab('Date at the White Sea')

p2 <- ggplot(df, aes(as.factor(year), path, group = 1)) +
  geom_jitter(shape = 21, fill = '#2288bb', alpha = 0.7, stroke = 1, height = 0, width = .2)+
  stat_summary(geom = 'line', 
               colour = '#eedd34', 
               linewidth = 1, 
               fun = mean)+
  stat_summary(geom = 'point', 
               shape = 21,
               fill = '#eedd34', 
               size = 3, 
               stroke = 1, 
               fun = mean)+
  theme_classic()+
  xlab('Year')+
  ylab('RTL')

p1/p2
