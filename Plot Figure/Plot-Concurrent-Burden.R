library(tidyverse)
library(plyr)
library(circlize)

# ============================================================
# 1. ENSO年份
# ============================================================

Elloc  <- c(1963,1965,1968,1969,1972,1976,1977,1982,1986,1987,1991,1994,1997,2002,2004,2006,2009,2014,2015,2018,2019) - 1960
Elsloc <- c(1972,1982,1991,1997,2009,2015) - 1960
Laloc  <- c(1964,1970,1971,1973,1974,1975,1983,1984,1988,1995,1998,1999,2000,2005,2007,2008,2010,2011,2016,2017,2020) - 1960
Norloc <- c(1961,1962,1966,1967,1978,1979,1980,1981,1985,1989,1990,1992,1993,1996,2001,2003,2012,2013) - 1960



# ============================================================
# 2. 读取数据
# ============================================================


filday <- list.files("./RE-Solar-IPCC/", full.names = T)

result.year <- llply(1:60,function(ifile){
  
  data <- read.csv(filday[ifile])[, c(2:23)]
  
})


# ============================================================
# 3. 转换成 array
#
# year × day × region
# ============================================================


region_names <- colnames(result.year[[1]])

n_year   <- 60
n_day    <- 91
n_region <- 22


data_array <- array(
  unlist(lapply(result.year, as.matrix)),
  dim = c(n_day, n_region, n_year)
)

data_array <- aperm(
  data_array,
  c(3, 1, 2)
)


# ============================================================
# 4. 计算每个气候分区的极端阈值
#
# 这里使用全部年份的10%分位数
# ============================================================

extreme_threshold <- apply(
  data_array,
  3,
  quantile,
  probs = 0.1,
  na.rm = TRUE
)


# ============================================================
# 5. 识别极端干旱事件
# ============================================================

extreme_event_array <- array(
  FALSE,
  dim = dim(data_array)
)

for(r in 1:n_region){
  
  extreme_event_array[, , r] <-
    data_array[, , r] <= extreme_threshold[r]
}


# ============================================================
# 6. 计算每一天同时发生极端干旱的区域数
# ============================================================

extreme_count <- apply(
  extreme_event_array,
  c(1, 2),
  sum,
  na.rm = TRUE
)


# ============================================================
# 7. 定义空间同步等级
#
# 这里分析 >= 3 到 >= 8 个区域
# ============================================================

k_values <- 1:8


# ============================================================
# 8. 计算 drought burden
#
# burden定义：
#
# threshold - actual value
#
# 只有发生极端干旱时才计算
#
# 例如：
#
# threshold = 100
# actual    = 80
#
# burden = 20
#
# actual = 110
# burden = 0
#
# ============================================================

burden_array <- array(
  0,
  dim = dim(data_array)
)

for(r in 1:n_region){
  
  burden_array[, , r] <- pmax(
    (data_array[, , r] - extreme_threshold[r])/extreme_threshold[r],
    0
  )
  
}


# ============================================================
# 9. 只保留极端干旱事件对应的 burden
# ============================================================

burden_array[
  !extreme_event_array
] <- 0



# ============================================================
# 10. 计算累计 drought burden fraction
#
# CB(k) =
#
# burden attributable to days with N >= k
# -----------------------------------------
# total drought burden
#
# 注意：
# 这里计算的是 burden，而不是 drought occurrence frequency。
# ============================================================

calc_cumulative_burden <- function(
    burden_array,
    extreme_count,
    years,
    k_values
){
  
  result <- numeric(length(k_values))
  
  names(result) <- paste0(
    "N>=",
    k_values
  )
  
  
  # ----------------------------------------------------------
  # ENSO状态下的总 drought burden
  # ----------------------------------------------------------
  
  total_burden <- sum(
    burden_array[years, , ],
    na.rm = TRUE
  )
  
  
  # ----------------------------------------------------------
  # 每一个空间同步等级 k
  # ----------------------------------------------------------
  
  for(i in seq_along(k_values)){
    
    k <- k_values[i]
    
    cumulative_burden <- 0
    
    
    # --------------------------------------------------------
    # 遍历 ENSO 年份
    # --------------------------------------------------------
    
    for(y in years){
      
      # ------------------------------------------------------
      # 每一天
      # ------------------------------------------------------
      
      for(d in 1:n_day){
        
        # 当天同时发生 drought 的区域数 >= k
        if(
          !is.na(extreme_count[y, d]) &&
          extreme_count[y, d] >= k
        ){
          
          # --------------------------------------------------
          # 把当天所有区域的 drought burden 加起来
          #
          # 非 drought 区域 burden = 0
          # 因此这里实际上只累计当天发生 drought
          # 的区域 burden
          # --------------------------------------------------
          
          cumulative_burden <-
            cumulative_burden +
            sum(
              burden_array[y, d, ],
              na.rm = TRUE
            )
          
        }
        
      }
      
    }
    
    
    # --------------------------------------------------------
    # 转换为累计 burden fraction
    # --------------------------------------------------------
    
    if(total_burden > 0){
      
      result[i] <-
        cumulative_burden /
        total_burden
      
    } else {
      
      result[i] <- NA
      
    }
    
  }
  
  
  return(result)
}


# ============================================================
# 11. 分别计算 El Niño / La Niña / Neutral
# ============================================================

burden_el <- calc_cumulative_burden(
  burden_array,
  extreme_count,
  Elloc,
  k_values
)


burden_els <- calc_cumulative_burden(
  burden_array,
  extreme_count,
  Elsloc,
  k_values
)


burden_la <- calc_cumulative_burden(
  burden_array,
  extreme_count,
  Laloc,
  k_values
)

burden_nor <- calc_cumulative_burden(
  burden_array,
  extreme_count,
  Norloc,
  k_values
)


# ============================================================
# 12. 整理 cumulative burden fraction
# ============================================================

result_burden <- data.frame(
  
  k = k_values,
  
  El_Nino  = as.numeric(burden_el),
  
  El_Ninos = as.numeric(burden_els),
  
  La_Nina  = as.numeric(burden_la),
  
  Neutral  = as.numeric(burden_nor)
  
)

print(result_burden)


# ============================================================
# 13. 计算 amplification relative to Neutral
# ============================================================

result_burden <- result_burden %>%
  
  mutate(
    
    amplification_el =
      El_Nino / Neutral,
    
    
    amplification_els1 =
      El_Ninos / Neutral,
    
    amplification_els2 =
      El_Ninos / El_Nino,
    
    amplification_la =
      La_Nina / Neutral
    
  )

print(result_burden)




# ============================================================
# Figure 3 D-I
#
# Pairwise concurrent drought burden
#
# B_AB(t) =
# I_A(t) * I_B(t) * [B_A(t) + B_B(t)]
#
# Edge width:
#     ENSO / Neutral concurrent burden
#
# Edge color:
#     absolute concurrent burden under ENSO
# ============================================================




# ============================================================
# 1. 计算两两区域 concurrent drought burden
# ============================================================

calc_pair_burden <- function(
    burden_array,
    extreme_event_array,
    years,
    region_names
){
  
  n_region <- dim(burden_array)[3]
  
  
  # ----------------------------------------------------------
  # 初始化矩阵
  # ----------------------------------------------------------
  
  result <- matrix(
    0,
    nrow = n_region,
    ncol = n_region
  )
  
  dimnames(result) <- list(
    region_names,
    region_names
  )
  
  
  # ----------------------------------------------------------
  # 遍历区域对
  # ----------------------------------------------------------
  
  for(i in 1:(n_region - 1)){
    
    for(j in (i + 1):n_region){
      
      pair_burden <- 0
      
      
      # ------------------------------------------------------
      # 遍历年份
      # ------------------------------------------------------
      
      for(y in years){
        
        # ----------------------------------------------------
        # 判断每天两个区域是否同时发生 drought
        # ----------------------------------------------------
        
        both_drought <-
          extreme_event_array[y, , i] &
          extreme_event_array[y, , j]
        
        
        # ----------------------------------------------------
        # 当两个区域同时 drought：
        #
        # pair burden =
        # burden_i + burden_j
        # ----------------------------------------------------
        
        daily_pair_burden <-
          burden_array[y, , i] +
          burden_array[y, , j]
        
        
        # ----------------------------------------------------
        # 只保留两个区域同时 drought 的日期
        # ----------------------------------------------------
        
        pair_burden <-
          pair_burden +
          sum(
            daily_pair_burden[both_drought],
            na.rm = TRUE
          )
        
      }
      
      # ------------------------------------------------------
      # 对称矩阵
      # ------------------------------------------------------
      
      result[i, j] <- pair_burden
      result[j, i] <- pair_burden
      
    }
    
  }
  
  
  # ----------------------------------------------------------
  # 对角线不考虑
  # ----------------------------------------------------------
  
  diag(result) <- 0
  
  
  return(result)
  
}


# ============================================================
# 2. Hydropower
#    Pairwise concurrent drought burden
# ============================================================

pair_burden_el_hydro <- calc_pair_burden(
  burden_array = burden_array,
  extreme_event_array = extreme_event_array,
  years = Elloc,
  region_names = region_names
)


pair_burden_els_hydro <- calc_pair_burden(
  burden_array = burden_array,
  extreme_event_array = extreme_event_array,
  years = Elsloc,
  region_names = region_names
)

pair_burden_la_hydro <- calc_pair_burden(
  burden_array = burden_array,
  extreme_event_array = extreme_event_array,
  years = Laloc,
  region_names = region_names
)


pair_burden_nor_hydro <- calc_pair_burden(
  burden_array = burden_array,
  extreme_event_array = extreme_event_array,
  years = Norloc,
  region_names = region_names
)


pair_burden_el_hydro_amp   <- pair_burden_el_hydro*19/pair_burden_nor_hydro/20
pair_burden_els1_hydro_amp <- pair_burden_els_hydro*19/pair_burden_nor_hydro/6
pair_burden_els2_hydro_amp <- pair_burden_els_hydro*19/pair_burden_el_hydro/6
pair_burden_la_hydro_amp   <- pair_burden_la_hydro*19/pair_burden_nor_hydro/20

pair_burden_el_hydro_amp[which(is.nan(pair_burden_el_hydro_amp))] <- 0
pair_burden_el_hydro_amp[which(is.infinite(pair_burden_el_hydro_amp))] <- 0

pair_burden_els1_hydro_amp[which(is.nan(pair_burden_els1_hydro_amp))] <- 0
pair_burden_els1_hydro_amp[which(is.infinite(pair_burden_els1_hydro_amp))] <- 0

pair_burden_els2_hydro_amp[which(is.nan(pair_burden_els2_hydro_amp))] <- 0
pair_burden_els2_hydro_amp[which(is.infinite(pair_burden_els2_hydro_amp))] <- 0

pair_burden_la_hydro_amp[which(is.nan(pair_burden_la_hydro_amp))] <- 0
pair_burden_la_hydro_amp[which(is.infinite(pair_burden_la_hydro_amp))] <- 0


pair_burden_el_hydro[lower.tri(pair_burden_el_hydro)] <- 0
pair_burden_els_hydro[lower.tri(pair_burden_els_hydro)] <- 0
pair_burden_la_hydro[lower.tri(pair_burden_la_hydro)] <- 0

pair_burden_el_hydro_amp[lower.tri(pair_burden_el_hydro_amp)] <- 0
pair_burden_els1_hydro_amp[lower.tri(pair_burden_els1_hydro_amp)] <- 0
pair_burden_els2_hydro_amp[lower.tri(pair_burden_els2_hydro_amp)] <- 0
pair_burden_la_hydro_amp[lower.tri(pair_burden_la_hydro_amp)] <- 0





col_fun <- c('#4479bb','#5b89c2','#7299c9','#89a9d1','#a1b9d8','#b8c9e0','#cfdae8','#e6eaef',
              '#f0e6ec','#eacee1','#e4b7d6','#dea0cb','#d887bf','#d370b4','#cd59a9','#c7419d')



breaks <- c( 0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9, 1,
               1.2,1.4,1.6,1.8,2,2.2,2.4)




col_mat_el <- matrix(
  NA,
  nrow = n_region,
  ncol = n_region,
  dimnames = list(region_names, region_names)
)

col_mat_els1 <- matrix(
  NA,
  nrow = n_region,
  ncol = n_region,
  dimnames = list(region_names, region_names)
)

col_mat_els2 <- matrix(
  NA,
  nrow = n_region,
  ncol = n_region,
  dimnames = list(region_names, region_names)
)

col_mat_la <- matrix(
  NA,
  nrow = n_region,
  ncol = n_region,
  dimnames = list(region_names, region_names)
)


for (i in 1:n_region) {
  for (j in 1:n_region) {
    
    col_mat_el[i, j] <- col_fun[max(which( pair_burden_el_hydro_amp[i, j] > breaks))]
    
  }
}


for (i in 1:n_region) {
  for (j in 1:n_region) {
    
    col_mat_els1[i, j] <- col_fun[max(which( pair_burden_els1_hydro_amp[i, j] > breaks))]
    
  }
}

for (i in 1:n_region) {
  for (j in 1:n_region) {
    
    col_mat_els2[i, j] <- col_fun[max(which( pair_burden_els2_hydro_amp[i, j] > breaks))]
    
  }
}


for (i in 1:n_region) {
  for (j in 1:n_region) {
    
    col_mat_la[i, j] <- col_fun[max(which( pair_burden_la_hydro_amp[i, j] > breaks))]
    
  }
}



col_new <- c(
  "WNA" = '#E53528',"CNA" = '#E53528',"ENA" = '#E53528',"CAM" = '#E53528',
  "AMZ" = '#F7C97E',"NEB" = '#F7C97E',"WSA" = '#F7C97E',"SSA" = '#F7C97E',
  "NEU" = '#2e974e',"CEU" = '#2e974e',"MED" = '#2e974e',
  "WAF" = '#7262AC',"EAF" = '#7262AC',"SAF" = '#7262AC',
  "WAS" = '#00e7ff',"CAS" = '#00e7ff',"TIB" = '#00e7ff',
  "SAS" = '#00e7ff',"EAS" = '#00e7ff',"SEA" = '#00e7ff',
  "NAU" = '#E3E457',"SAU" = "#E3E457"
)






circos.clear()

chordDiagram(
  pair_burden_els_hydro,
  grid.col = col_new,
  col = col_mat_els1,
  transparency = 0.1,
  directional = FALSE,
  annotationTrack = "grid",
  scale = TRUE
)


circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {
    
    circos.text(
      CELL_META$xcenter,
      CELL_META$ylim[1] - 0.1,
      CELL_META$sector.index,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.7
    )
    
  },
  bg.border = NA
)


circos.clear()

chordDiagram(
  pair_burden_els_hydro,
  grid.col = col_new,
  col = col_mat_els2,
  transparency = 0.1,
  directional = FALSE,
  annotationTrack = "grid",
  scale = TRUE
)


circos.trackPlotRegion(
  track.index = 1,
  panel.fun = function(x, y) {
    
    circos.text(
      CELL_META$xcenter,
      CELL_META$ylim[1] - 0.1,
      CELL_META$sector.index,
      facing = "clockwise",
      niceFacing = TRUE,
      adj = c(0, 0.5),
      cex = 0.7
    )
    
  },
  bg.border = NA
)

