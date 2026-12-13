library(ncdf4)
library(plyr)
library(abind)


ncdata <- nc_open("./RE.Solar.threshold.nc")
lat <- ncvar_get(ncdata,"lat")
lon <- ncvar_get(ncdata,"lon")
djf.thre <- ncvar_get(ncdata,'ssrd_djf')
mam.thre <- ncvar_get(ncdata,'ssrd_mam')
jja.thre <- ncvar_get(ncdata,'ssrd_jja')
nc_close(ncdata)


filpath.ano <- paste0("/disk3/DATA/ERA5/day/RE_Solar_ano/")
filday <- list.files(filpath.ano,full.names = T)

# -------------------------------------------

burden.djf  <- matrix(data= 0, nrow = length(lon), ncol = length(lat))

burden.mam  <- matrix(data= 0, nrow = length(lon), ncol = length(lat))

burden.jja  <- matrix(data= 0, nrow = length(lon), ncol = length(lat))


result.djf <- llply(1:60,function(ifile){
  
  
  print(filday[ifile])
  
  
  ncdata <- nc_open(filday[ifile])
  var1 <- ncvar_get(ncdata, "ssrd", start = c(1,1,335),count = c(-1,-1,31))
  nc_close(ncdata)
  
  
  ncdata <- nc_open(filday[(ifile+1)])
  var2 <- ncvar_get(ncdata, "ssrd", start = c(1,1,1),count = c(-1,-1,59))
  nc_close(ncdata)
  
  
  var <- abind(var1,var2,along = 3)
  
  
  for(i in 1:length(lon)){
    for(j in 1:length(lat)){
      

      bud <- pmax((var[i,j,]  -  djf.thre[i,j] ) / djf.thre[i,j], 0)
      
      ## 季节累计
      burden.djf[i,j] <- sum(bud, na.rm = TRUE)
      
    }
  }
  
  burden.djf
  
})






result.mam <- llply(1:60,function(ifile){
  
  
  print(filday[ifile])
  
  ncdata <- nc_open(filday[(ifile+1)])
  var2 <- ncvar_get(ncdata, "ssrd", start = c(1,1,60),count = c(-1,-1,92))
  nc_close(ncdata)
  
  
  var <- var
  
  
  
  for(i in 1:length(lon)){
    for(j in 1:length(lat)){
      
      
      bud <- pmax((var[i,j,]  -  mam.thre[i,j] ) / mam.thre[i,j], 0)
      
      ## 季节累计
      burden.mam[i,j] <- sum(bud, na.rm = TRUE)
      
    }
  }
  
  burden.mam
  
  
})



result.jja <- llply(1:60,function(ifile){
  
  
  print(filday[ifile])
  
  ncdata <- nc_open(filday[(ifile+1)])
  var2 <- ncvar_get(ncdata, "ssrd", start = c(1,1,153),count = c(-1,-1,92))
  nc_close(ncdata)
  
  
  var <- var2
  
  
  for(i in 1:length(lon)){
    for(j in 1:length(lat)){
      
      
      bud <- pmax((var[i,j,]  -  jja.thre[i,j] ) / jja.thre[i,j], 0)
      
      ## 季节累计
      burden.jja[i,j] <- sum(bud, na.rm = TRUE)
      
    }
  }
  
  burden.jja
  
  
})




result.djf.all <- abind(result.djf, along = 3)
result.mam.all <- abind(result.mam, along = 3)
result.jja.all <- abind(result.jja, along = 3)

result.djf.all[is.infinite(result.djf.all)] <- 0
result.mam.all[is.infinite(result.mam.all)] <- 0
result.jja.all[is.infinite(result.jja.all)] <- 0

longitude <- ncdim_def( name = 'lon', units = 'degrees_east' , vals = lon)
latitude  <- ncdim_def( name = 'lat', units = 'degrees_north', vals = lat)
time      <- ncdim_def( name = 'year', units = 'year', vals = c(1961:2019))

ncvar1       <- ncvar_def( name = 'burden_djf', units = 'burdenindex', dim = list(longitude,latitude,time), 
                           missval = NA, prec = 'float' )

ncvar2       <- ncvar_def( name = 'burden_mam', units = 'burdenindex', dim = list(longitude,latitude,time), 
                           missval = NA, prec = 'float' )

ncvar3       <- ncvar_def( name = 'burden_jja', units = 'burdenindex', dim = list(longitude,latitude,time), 
                           missval = NA, prec = 'float' )




outputfile <- paste0("./RE_Solar_extreme_burden_year.nc")

ncnew      <- nc_create( filename = outputfile, vars = list(ncvar1,ncvar2,ncvar3) )

ncvar_put( nc = ncnew, varid = ncvar1, vals = result.djf.all)
ncvar_put( nc = ncnew, varid = ncvar2, vals = result.mam.all)
ncvar_put( nc = ncnew, varid = ncvar3, vals = result.jja.all)


ncatt_put( nc = ncnew, varid = 0, attname = 'description', attval = '1')
nc_close(ncnew)
