library(ncdf4)
library(rgdal)
library(cowplot)
library(ggplot2)
library(magrittr)
library(sp)
library(plyr)
library(readr)
library(dplyr)


ncdata    <- nc_open("./RE.Solar.burden.predict.DJF.nc")
lat       <- ncvar_get(ncdata,'lat')[1:601]
lon       <- ncvar_get(ncdata,'lon')
ssrd_pred <- ncvar_get(ncdata,'ssrd_pred')[  , 1:601]
nc_close(ncdata)


ncdata   <- nc_open("./RE.Wind.burden.predict.DJF.nc")
ws_pred  <- ncvar_get(ncdata,'ws_pred')[  , 1:601]
nc_close(ncdata)


ncdata <- nc_open("./RE.Hydro.burden.predict.DJF.nc")
lat2  <- ncvar_get(ncdata,'lat')
lon2  <- ncvar_get(ncdata,'lon')
nc_close(ncdata)


lon_new <- ifelse(lon2 < 0, lon2 + 360, lon2)
ord <- order(lon_new)
lon_new <- lon_new[ord]



ncdata <- nc_open("./RE.Hydro.burden.predict.DJF.nc")
tp_pred <- ncvar_get(ncdata,'tp_pred')[ord, ]
nc_close(ncdata)



ncdata      <- nc_open("./RE_Solar_extreme_burden_year_m2.nc")
ssrd_burden <- ncvar_get(ncdata,'burden_djf')
nc_close(ncdata)

ncdata <- nc_open("./RE_Wind_extreme_burden_year_m2.nc")
ws_burden  <- ncvar_get(ncdata,'burden_djf')
nc_close(ncdata)

ncdata <- nc_open("./RE_Hydropower_extreme_burden_year_m2.nc")
tp_burden  <- ncvar_get(ncdata,'burden_djf')
nc_close(ncdata)

Norloc <- c(1961,1962,1966,1967,1978,1979,1980,1981,1985,1989,1990,1992,1993,1996,2001,2003,2012,2013) - 1960


ssrdall <- apply(ssrd_burden[ ,1:601, Norloc],c(1,2), mean) 
wsall <- apply(ws_burden[ , 1:601, Norloc],c(1,2), mean) 
tpall <- apply(tp_burden[ord, , Norloc],c(1,2), mean) 


ssrd_burden_pred_per <- (ssrd_pred - ssrdall)/ssrdall
ws_burden_pred_per   <- (ws_pred - wsall)/wsall
tp_burden_pred_per   <- (tp_pred - tpall)/tpall



ncdata <- nc_open("F:/Project/GlobalCompound/data/IRENA/cf_hydro_0.25deg.nc")
tp_cf  <- ncvar_get(ncdata,'cf')[ ,1:601]
nc_close(ncdata)

ncdata      <- nc_open("F:/Project/GlobalCompound/data/IRENA/cf_solar_0.25deg.nc")
ssrd_cf <- ncvar_get(ncdata,'cf')[ ,1:601]
nc_close(ncdata)

ncdata <- nc_open("F:/Project/GlobalCompound/data/IRENA/cf_wind_0.25deg.nc")
ws_cf  <- ncvar_get(ncdata,'cf')[ ,1:601]
nc_close(ncdata)




wldmap  <- readOGR(dsn = "E:/Shpfile/worldmap", stringsAsFactors = F)
wldmap1 <- fortify(wldmap)

lonlat <- expand.grid(lon = lon, lat = lat)

lonlat$lon[which(lonlat$lon > 180)] <- lonlat$lon[which(lonlat$lon > 180)]-360 
lonlat <- SpatialPoints(coords = lonlat,
                        proj4string=CRS('+proj=longlat +datum=WGS84 +no_defs'))

lonlatints  <- over(wldmap,lonlat,returnList = T) %>% unlist()





plotdata <- data.frame(lonlat[lonlatints, ], 
                       
                       ssrd_pred_per  = as.vector(ssrd_burden_pred_per)[lonlatints],
                       
                       ws_pred_per    = as.vector(ws_burden_pred_per)[lonlatints],
                       
                       tp_pred_per    = as.vector(tp_burden_pred_per)[lonlatints],
                       
                       
                       ssrd_pred  = as.vector(ssrd_pred)[lonlatints],
                       
                       ws_pred    = as.vector(ws_pred)[lonlatints],
                       
                       tp_pred    = as.vector(tp_pred)[lonlatints],
                       
                       
                       ssrd_all     = as.vector(ssrdall)[lonlatints],
                       
                       ws_all         = as.vector(wsall)[lonlatints],
                       
                       tp_all         = as.vector(tpall)[lonlatints],
                       
                       
                       
                       ssrd_cf        = as.vector(ssrd_cf)[lonlatints],
                       
                       ws_cf          = as.vector(ws_cf)[lonlatints],
                       
                       tp_cf          = as.vector(tp_cf)[lonlatints]
                       
                       
)




df.wind   <- read_csv("./Global-Wind-Power-Tracker-February-2025.csv")
df.solar1 <- read_csv("./Global-Solar-Power-Tracker-February-2025-1MW.csv")
df.solar2 <- read_csv("./Global-Solar-Power-Tracker-February-2025-20MW.csv")
df.hydro  <- read_csv("./Global-Hydropower-Tracker-April-2025.csv")


loc.wind  <- which(df.wind$Status    == 'operating')
loc.solar1 <- which(df.solar1$Status == 'operating')
loc.solar2 <- which(df.solar2$Status == 'operating')
loc.hydro  <- which(df.hydro$Status  == 'operating')

df.wind.op  <- df.wind[loc.wind, ]
df.solar.op <- rbind(df.solar1[loc.solar1, ], df.solar2[loc.solar2, ])
df.hydro.op <- df.hydro[loc.hydro, ]


df.wind.op.new <- df.wind.op %>%
  mutate(
    lon_grid = floor(Longitude / 0.25) * 0.25 ,
    lat_grid = floor(Latitude / 0.25) * 0.25 
  )


df.solar.op.new <- df.solar.op %>%
  mutate(
    lon_grid = floor(Longitude / 0.25) * 0.25 ,
    lat_grid = floor(Latitude / 0.25) * 0.25 
  )


df.hydro.op.new <- df.hydro.op %>%
  mutate(
    lon_grid = floor(Longitude / 0.25) * 0.25 ,
    lat_grid = floor(Latitude / 0.25) * 0.25 
  )

grid_wind_power_op <- df.wind.op.new %>%
  group_by(lon_grid, lat_grid) %>%
  dplyr::summarise(total_power = sum(`Capacity (MW)`)) %>%
  ungroup()

grid_solar_power_op <- df.solar.op.new %>%
  group_by(lon_grid, lat_grid) %>%
  dplyr::summarise(total_power = sum(`Capacity (MW)`, na.rm = TRUE)) %>%
  ungroup()


grid_hydro_power_op <- df.hydro.op.new %>%
  group_by(lon_grid, lat_grid) %>%
  dplyr::summarise(total_power = sum(`Capacity (MW)`, na.rm = TRUE)) %>%
  ungroup()


plotdata <- plotdata %>%
  left_join(
    grid_wind_power_op %>% rename(cap_wind = total_power),
    by = c("lon" = "lon_grid", "lat" = "lat_grid")
  ) %>%
  left_join(
    grid_solar_power_op %>% rename(cap_solar = total_power),
    by = c("lon" = "lon_grid", "lat" = "lat_grid")
  ) %>%
  left_join(
    grid_hydro_power_op %>% rename(cap_hydro = total_power),
    by = c("lon" = "lon_grid", "lat" = "lat_grid")
  ) %>%
  mutate(
    cap_wind  = coalesce(cap_wind, 0),
    cap_solar = coalesce(cap_solar, 0),
    cap_hydro = coalesce(cap_hydro, 0)
  )


loc.noncap <- which(plotdata$cap_wind == 0 & plotdata$cap_solar == 0 & plotdata$cap_hydro == 0 )

plotdata.cap <- plotdata[-loc.noncap, ]



loc1 <- which(plotdata.cap$ssrd_pred_per > 0  &
              plotdata.cap$ws_pred_per   > 0  & 
              plotdata.cap$tp_pred_per   > 0  )

loc2 <- which(plotdata.cap$ssrd_pred_per > 0  &
              plotdata.cap$ws_pred_per   > 0  )

loc3 <- which(plotdata.cap$tp_pred_per   > 0  & 
              plotdata.cap$ws_pred_per   > 0  )

loc4 <- which(plotdata.cap$tp_pred_per    > 0 &
              plotdata.cap$ssrd_pred_per  > 0 )

loc5 <- which(plotdata.cap$ws_pred_per    > 0   )

loc6 <- which(plotdata.cap$ssrd_pred_per  > 0  )

loc7 <- which(plotdata.cap$tp_pred_per    > 0  )



plotdata.cap$color[loc7] <- 7
plotdata.cap$color[loc6] <- 6
plotdata.cap$color[loc5] <- 5
plotdata.cap$color[loc4] <- 4
plotdata.cap$color[loc3] <- 3
plotdata.cap$color[loc2] <- 2
plotdata.cap$color[loc1] <- 1

plotdata.cap$tp_cf[which( is.na(plotdata.cap$tp_cf))]     <- 0.4 
plotdata.cap$ssrd_cf[which( is.na(plotdata.cap$ssrd_cf))] <- 0.2 
plotdata.cap$ws_cf[which( is.na(plotdata.cap$ws_cf))]     <- 0.2 


plotdata.cap$effhydro <- plotdata.cap$tp_cf   * plotdata.cap$cap_hydro
plotdata.cap$effsolar <- plotdata.cap$ssrd_cf * plotdata.cap$cap_solar
plotdata.cap$effwind  <- plotdata.cap$ws_cf   * plotdata.cap$cap_wind



loc.1.cal <- which(plotdata.cap$color == 1)
loc.2.cal <- which(plotdata.cap$color == 2)
loc.3.cal <- which(plotdata.cap$color == 3)
loc.4.cal <- which(plotdata.cap$color == 4)
loc.5.cal <- which(plotdata.cap$color == 5)
loc.6.cal <- which(plotdata.cap$color == 6)
loc.7.cal <- which(plotdata.cap$color == 7)

plotdata.cap$value26  <- NA
plotdata.cap$valueall <- NA

plotdata.cap$value26[loc.1.cal] <- (plotdata.cap$ssrd_pred[loc.1.cal] * plotdata.cap$effsolar[loc.1.cal] + 
                                    plotdata.cap$ws_pred[loc.1.cal]   * plotdata.cap$effwind [loc.1.cal] + 
                                    plotdata.cap$tp_pred[loc.1.cal]   * plotdata.cap$effhydro[loc.1.cal])/  
                                   (plotdata.cap$effsolar[loc.1.cal]  + plotdata.cap$effwind[loc.1.cal] + plotdata.cap$effhydro[loc.1.cal]) 


plotdata.cap$value26[loc.2.cal] <- (plotdata.cap$ssrd_pred[loc.2.cal] * plotdata.cap$effsolar[loc.2.cal] + 
                                    plotdata.cap$ws_pred[loc.2.cal]   * plotdata.cap$effwind [loc.2.cal])/ 
                                   (plotdata.cap$effsolar[loc.2.cal]  + plotdata.cap$effwind[loc.2.cal] ) 

plotdata.cap$value26[loc.3.cal] <- (plotdata.cap$ws_pred[loc.3.cal]   * plotdata.cap$effwind [loc.3.cal] + 
                                    plotdata.cap$tp_pred[loc.3.cal]   * plotdata.cap$effhydro[loc.3.cal])/  
                                   (plotdata.cap$effwind[loc.3.cal] + plotdata.cap$effhydro[loc.3.cal]) 

plotdata.cap$value26[loc.4.cal] <- (plotdata.cap$ssrd_pred[loc.4.cal] * plotdata.cap$effsolar[loc.4.cal] + 
                                    plotdata.cap$tp_pred[loc.4.cal]   * plotdata.cap$effhydro[loc.4.cal])/  
                                   (plotdata.cap$effsolar[loc.4.cal]  + plotdata.cap$effhydro[loc.4.cal]) 

plotdata.cap$value26[loc.5.cal] <- plotdata.cap$ws_pred[loc.5.cal] 

plotdata.cap$value26[loc.6.cal] <- plotdata.cap$ssrd_pred[loc.6.cal] 

plotdata.cap$value26[loc.7.cal] <- plotdata.cap$tp_pred[loc.7.cal] 





plotdata.cap$valueall[loc.1.cal] <- (plotdata.cap$ssrd_all[loc.1.cal] * plotdata.cap$effsolar[loc.1.cal] + 
                                     plotdata.cap$ws_all[loc.1.cal]   * plotdata.cap$effwind [loc.1.cal] + 
                                     plotdata.cap$tp_all[loc.1.cal]   * plotdata.cap$effhydro[loc.1.cal])/  
                                    (plotdata.cap$effsolar[loc.1.cal] + plotdata.cap$effwind[loc.1.cal] + plotdata.cap$effhydro[loc.1.cal]) 


plotdata.cap$valueall[loc.2.cal] <- (plotdata.cap$ssrd_all[loc.2.cal] * plotdata.cap$effsolar[loc.2.cal] + 
                                     plotdata.cap$ws_all[loc.2.cal]   * plotdata.cap$effwind [loc.2.cal])/ 
                                    (plotdata.cap$effsolar[loc.2.cal] + plotdata.cap$effwind[loc.2.cal] ) 

plotdata.cap$valueall[loc.3.cal] <- (plotdata.cap$ws_all[loc.3.cal]   * plotdata.cap$effwind [loc.3.cal] + 
                                     plotdata.cap$tp_all[loc.3.cal]   * plotdata.cap$effhydro[loc.3.cal])/  
                                    (plotdata.cap$effwind[loc.3.cal] + plotdata.cap$effhydro[loc.3.cal]) 
 
plotdata.cap$valueall[loc.4.cal] <- (plotdata.cap$ssrd_all[loc.4.cal] * plotdata.cap$effsolar[loc.4.cal] + 
                                     plotdata.cap$tp_all[loc.4.cal]   * plotdata.cap$effhydro[loc.4.cal])/  
                                    (plotdata.cap$effsolar[loc.4.cal]  + plotdata.cap$effhydro[loc.4.cal]) 

plotdata.cap$valueall[loc.5.cal] <- plotdata.cap$ws_all[loc.5.cal] 

plotdata.cap$valueall[loc.6.cal] <- plotdata.cap$ssrd_all[loc.6.cal] 

plotdata.cap$valueall[loc.7.cal] <- plotdata.cap$tp_all[loc.7.cal] 


plotdata.cap$burden.value <- plotdata.cap$value26 / plotdata.cap$valueall



colset <- c(
  
  "0" = "white",
  
  "11" = "#f46a39",
  "12" = "#f46a3999",
  "13" = "#f46a3988",
  "14" = "#f46a3977",
  "15" = "#f46a3966",
  "16" = "#f46a3955",
  "17" = "#f46a3944",
  "18" = "#f46a3933",
  
  
  "21" = "#70CDBE",
  "22" = "#70CDBE99",
  "23" = "#70CDBE88",
  "24" = "#70CDBE77",
  "25" = "#70CDBE66",
  "26" = "#70CDBE55",
  "27" = "#70CDBE44",
  "28" = "#70CDBE33",
  
  "31" = "#8FB4DC",
  "32" = "#8FB4DC99",
  "33" = "#8FB4DC88",
  "34" = "#8FB4DC77",
  "35" = "#8FB4DC66",
  "36" = "#8FB4DC55",
  "37" = "#8FB4DC44",
  "38" = "#8FB4DC33",
  
  
  "41" = "#AC99D2",
  "42" = "#AC99D299",
  "43" = "#AC99D288",
  "44" = "#AC99D277",
  "45" = "#AC99D266",
  "46" = "#AC99D255",
  "47" = "#AC99D244",
  "48" = "#AC99D233"
  
)



burdenvalue  <- c(1,1.2,1.4,1.6,1.8,2,2.2,2.4)  

plotdata.cap$colvalue <- NA

plotdata.cap$colvalue[c(loc.1.cal, loc.2.cal, loc.3.cal, loc.4.cal)] <- findInterval(plotdata.cap$burden.value[c(loc.1.cal, loc.2.cal, loc.3.cal, loc.4.cal)], burdenvalue) + 10 
plotdata.cap$colvalue[c(loc.5.cal)] <- findInterval(plotdata.cap$burden.value[c(loc.5.cal)], burdenvalue) + 20 
plotdata.cap$colvalue[c(loc.6.cal)] <- findInterval(plotdata.cap$burden.value[c(loc.6.cal)], burdenvalue) + 30 
plotdata.cap$colvalue[c(loc.7.cal)] <- findInterval(plotdata.cap$burden.value[c(loc.7.cal)], burdenvalue) + 40 


f1 <- ggplot(data = plotdata.cap)+
  geom_raster(aes(x = lon, y = lat,fill = factor(colvalue)  ))+
  scale_fill_manual(values = colset,na.value = 'white')+
  geom_polygon(aes(x = long, y = lat,group = group),data = wldmap1, fill = NA, color = 'black',size  = 0.1)+
  #geom_point(aes(x = lon, y = lat), data = plotdata_p,size  = 0.4)+
  scale_x_continuous(expand = c(0, 0))+
  scale_y_continuous(expand = c(0, 0))+
  theme_bw()+
  theme(
    #legend.key.height = unit(9.5,"mm"),
    #l#egend.key.width = unit(7,"mm"),
    #legend.title = element_blank(),
    #legend.text = element_text(colour = 'black',size = 14, face = 'bold'),
    legend.position = "none",
    text      = element_text(face = 'bold'),
    plot.title = element_text(size = 16, face = 'bold',hjust = 0.5,color = "black"),
    panel.background = element_rect(fill = "transparent"), 
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank())+ 
  coord_quickmap(ylim = c(-55,90))

f1

f2 <- ggplot(data = plotdata.cap)+
  geom_point(aes(x = lon, y = lat, color = factor(colvalue)  ), size = 0.001 )+
  scale_color_manual(values = colset,    na.value = "transparent",
                     na.translate = FALSE)+
  geom_polygon(aes(x = long, y = lat,group = group),data = wldmap1, fill = NA, color = 'black',size  = 0.1) +
  #geom_point(aes(x = lon, y = lat), data = plotdata_p,size  = 0.4)+
  scale_x_continuous(expand = c(0, 0))+
  scale_y_continuous(expand = c(0, 0))+
  theme_bw()+
  theme(
    #legend.key.height = unit(9.5,"mm"),
    #l#egend.key.width = unit(7,"mm"),
    #legend.title = element_blank(),
    #legend.text = element_text(colour = 'black',size = 14, face = 'bold'),
    legend.position = "none",
    text      = element_text(face = 'bold'),
    plot.title = element_text(size = 16, face = 'bold',hjust = 0.5,color = "black"),
    panel.background = element_rect(fill = "transparent"), 
    plot.background = element_rect(fill = "transparent", color = NA),
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    axis.title = element_blank())+ 
  coord_quickmap(ylim = c(-60,85))

f2


gg <- ggdraw() + 

  draw_plot(f2,0 ,0   ,0.8,0.4)



ggsave(gg,
       filename = "./Global-2627-Burden-Amplification-Orig.pdf", 
       width = 210, height = 297, units = 'mm', dpi = 300)


