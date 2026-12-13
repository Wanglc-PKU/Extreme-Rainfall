library(tidyverse)
library(plyr)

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

filday <- list.files("./data/气候分区数据/RE-Solar-IPCC/", full.names = T)

result.year <- llply(1:60,function(ifile){
    
    data <- read.csv(filday[ifile])[, c(2:23)]
    
  }
)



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
    extreme_threshold[r] - data_array[, , r],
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
  
  El_Nino = as.numeric(burden_el),
  
  Els_Nino = as.numeric(burden_els),
  
  La_Nina = as.numeric(burden_la),
  
  Neutral = as.numeric(burden_nor)
  
)

print(result_burden)


# ============================================================
# 13. 计算 amplification relative to Neutral
# ============================================================

result_burden <- result_burden %>%
  
  mutate(
    
    amplification_el =
      El_Nino / Neutral,
    
    
    amplification_els =
      Els_Nino / Neutral,
    
    amplification_la =
      La_Nina / Neutral
    
  )

print(result_burden)
