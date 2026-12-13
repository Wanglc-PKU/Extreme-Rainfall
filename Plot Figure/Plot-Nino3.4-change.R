library(ggplot2)
library(cowplot)

Elloc1 <- c(1972,1982,1991,1997,2009,2015) - 1960
Elloc2 <- c(1963,1965,1968,1969,1976,1977,1986,1987,1994,2002,2004,2006,2014,2018,2019) - 1960


data <- read.csv("./Global-sig-Burden-annual.change.csv")

nino <- read.csv("F:/Project/GlobalCompound/data/ONI.csv")[,2]


data1 <- data.frame(x = nino[Elloc1], y = data$port[Elloc1],z = "Strong")
data2 <- data.frame(x = nino[Elloc2], y = data$port[Elloc2],z = "Weak")
data3 <- rbind(data1,data2)

data4 <- data.frame(x = nino[Elloc1], y = data$ssrd[Elloc1],z = "Strong")
data5 <- data.frame(x = nino[Elloc2], y = data$ssrd[Elloc2],z = "Weak")
data6 <- rbind(data4,data5)

data7 <- data.frame(x = nino[Elloc1], y = data$ws[Elloc1],z = "Strong")
data8 <- data.frame(x = nino[Elloc2], y = data$ws[Elloc2],z = "Weak")
data9 <- rbind(data7, data8)

data10 <- data.frame(x = nino[Elloc1], y = data$tp[Elloc1], z = "Strong")
data11 <- data.frame(x = nino[Elloc2], y = data$tp[Elloc2], z = "Weak")
data12 <- rbind(data10, data11)


colset2 <- c("Strong"   = "#d43e49",
             "Weak"     = "#0070c0")



f1 <- ggplot(data = data3, aes(x = x, y = y))+
  geom_point(aes(fill = z), shape = 21, size = 3.5) +
  scale_fill_manual(values = colset2)+
  geom_smooth(method = "lm", formula = y ~ x , colour = "blue",fill = "grey70", se = T) +
  theme_bw()+
  labs(x = "DJF Nino3.4 index", 
       y = "Portfolio energy drought burden") +
  theme(
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold", colour = "black"),
    axis.text.y = element_text(size = 14, face = "bold", colour = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12, colour = "black", face = "bold"))

f1

f2 <- ggplot(data = data6, aes(x = x, y = y))+
  geom_point(aes(fill = z), shape = 21, size = 3.5) +
  scale_fill_manual(values = colset2)+
  scale_y_continuous(limits = c(0,1))+
  geom_smooth(method = "lm", formula = y ~ x , colour = "blue",fill = "grey70", se = T) +
  theme_bw()+
  labs(x = "DJF Nino3.4 index", 
       y = "Solar energy drought burden") +
  theme(
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold", colour = "black"),
    axis.text.y = element_text(size = 14, face = "bold", colour = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12, colour = "black", face = "bold"))

f2


f3 <- ggplot(data = data9, aes(x = x, y = y))+
  geom_point(aes(fill = z), shape = 21, size = 3.5) +
  scale_fill_manual(values = colset2)+
  scale_y_continuous(limits = c(0,1))+
  geom_smooth(method = "lm", formula = y ~ x , colour = "blue",fill = "grey70", se = T) +
  theme_bw()+
  labs(x = "DJF Nino3.4 index", 
       y = "Wind energy drought burden") +
  theme(
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold", colour = "black"),
    axis.text.y = element_text(size = 14, face = "bold", colour = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12, colour = "black", face = "bold"))

f3

f4 <- ggplot(data = data12, aes(x = x, y = y))+
  geom_point(aes(fill = z), shape = 21, size = 3.5) +
  scale_fill_manual(values = colset2)+
  scale_y_continuous(limits = c(0,1))+
  geom_smooth(method = "lm", formula = y ~ x , colour = "blue",fill = "grey70", se = T) +
  theme_bw()+
  labs(x = "DJF Nino3.4 index", 
       y = "Hydropower drought burden") +
  theme(
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    axis.text.x = element_text(size = 14, face = "bold", colour = "black"),
    axis.text.y = element_text(size = 14, face = "bold", colour = "black"),
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12, colour = "black", face = "bold"))

f4

gg <- ggdraw() + 
  
  
  draw_plot(f3,0   ,0.2 ,0.4,0.2)+
  draw_plot(f2,0   ,0.4 ,0.4,0.2)+
  draw_plot(f4,0   ,0.6 ,0.4,0.2)
 # draw_plot(f1,0   ,0.8 ,0.4,0.2)


ggsave(gg,
       filename = "F:/BurdenChange-Nino3.4-Year.pdf", 
       width = 500, height = 500, units = 'mm', dpi = 300)


