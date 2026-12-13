library(ncdf4)
library(rgdal)
library(cowplot)
library(magrittr)
library(ggplot2)


nino <- read.csv("./ONI.csv")

novloc <- which(substr(as.Date(nino$Date),6,7) == "09")

ninonov <- nino[novloc,2][14:73]


ncdata <- nc_open("./data/Burden/Re_Solar_extreme_burden_year.nc")
lat <- ncvar_get(ncdata,'lat')
lon <- ncvar_get(ncdata,'lon')
pr <- ncvar_get(ncdata,'burden_djf')
nc_close(ncdata)


pr_pred <- array(
  NA_real_,
  dim = dim(pr),
  dimnames = dimnames(pr)
)

for (i in seq_len(dim(pr)[1])) {
  print(i)

  for (j in seq_len(dim(pr)[2])) {

    y <- pr[i, j, ]

    valid_idx <- which(is.finite(y) & is.finite(ninonov))


    if (length(valid_idx) < 4L) next


    for (k in valid_idx) {

      train_idx <- valid_idx[valid_idx != k]

      if (length(train_idx) < 3L ||
          length(unique(ninonov[train_idx])) < 3L) next

      fit <- lm(
        burden ~ nino + I(nino^2),
        data = data.frame(
          burden = y[train_idx],
          nino = ninonov[train_idx]
        )
      )

      pr_pred[i, j, k] <- predict(
        fit,
        newdata = data.frame(nino = ninonov[k])
      )
    }
  }
}


nov_dates <- as.Date(nino$Date[novloc])
years <- as.integer(format(nov_dates[14:73], "%Y"))

El <- c(1963,1965,1968,1969,1972,1976,1977,1982,1986,1987,1991,1994,1997,2002,2004,2006,2009,2014,2015,2018,2019) 
La <- c(1964,1970,1971,1973,1974,1975,1983,1984,1988,1995,1998,1999,2000,2005,2007,2008,2010,2011,2016,2017,2020)  

el_idx <- which(years %in% El)
la_idx <- which(years %in% La)

# 先核对匹配情况
range(years)
years[el_idx]
years[la_idx]

calc_phase_skill <- function(obs_array, pred_array, idx) {
  
  r_map <- matrix(NA_real_, dim(obs_array)[1], dim(obs_array)[2])
  p_map <- matrix(NA_real_, dim(obs_array)[1], dim(obs_array)[2])
  
  for (i in seq_len(dim(obs_array)[1])) {
    for (j in seq_len(dim(obs_array)[2])) {
      
      obs  <- obs_array[i, j, idx]
      pred <- pred_array[i, j, idx]
      
      valid <- is.finite(obs) & is.finite(pred)
      
      if (sum(valid) >= 3L &&
          sd(obs[valid]) > 0 &&
          sd(pred[valid]) > 0) {
        
        test <- cor.test(obs[valid], pred[valid], method = "pearson")
        
        r_map[i, j] <- unname(test$estimate)
        p_map[i, j] <- test$p.value
      }
    }
  }
  
  list(r = r_map, p = p_map)
}

el_skill <- calc_phase_skill(pr, pr_pred, el_idx)
la_skill <- calc_phase_skill(pr, pr_pred, la_idx)

pr_skill_cor_el   <- el_skill$r
pr_skill_cor_p_el <- el_skill$p

pr_skill_cor_la   <- la_skill$r
pr_skill_cor_p_la <- la_skill$p




longitude <- ncdim_def( name = 'lon', units = 'degrees_east' , vals = lon)
latitude  <- ncdim_def( name = 'lat', units = 'degrees_north', vals = lat)

ncvar1       <- ncvar_def( name = 'pr_skill_cor_el', units = '%', dim = list(longitude,latitude), 
                           missval = NA, prec = 'float' )
ncvar2       <- ncvar_def( name = 'pr_skill_cor_p_el', units = '%', dim = list(longitude,latitude), 
                           missval = NA, prec = 'float' )
ncvar3       <- ncvar_def( name = 'pr_skill_cor_la', units = '%', dim = list(longitude,latitude), 
                           missval = NA, prec = 'float' )
ncvar4      <- ncvar_def( name = 'pr_skill_cor_p_la', units = '%', dim = list(longitude,latitude), 
                          missval = NA, prec = 'float' )



outputfile <- paste0("./data/Skill/RE-Solar-Skill-Sep.nc")
ncnew      <- nc_create( filename = outputfile, vars = list(ncvar1,ncvar2,ncvar3,ncvar4) )

ncvar_put( nc = ncnew, varid = ncvar1, vals = pr_skill_cor_el)
ncvar_put( nc = ncnew, varid = ncvar2, vals = pr_skill_cor_p_el)
ncvar_put( nc = ncnew, varid = ncvar3, vals = pr_skill_cor_la)
ncvar_put( nc = ncnew, varid = ncvar4, vals = pr_skill_cor_p_la)
ncatt_put( nc = ncnew, varid = 0, attname = 'description', attval = '1')
nc_close(ncnew)
