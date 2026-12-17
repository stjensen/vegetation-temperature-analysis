
#### 20260815.veg.temp.cross.sectional.analysis.update.R: Update of cross-sectional analysis to 
####   correct Zellner shrinkage and update analysis notes 

  
#################################################
##### GGPLOT2 AND SPATIAL LIBRARIES         #####
#################################################

library(ggplot2)
library(readr)
library(dplyr)
library(gridExtra)
library(pkgconfig)
library(sf)
library(spdep)
library(spatialreg)
library(spgwr)   
library(MASS)

########################################################
#### READING IN AND PLOTTING PHILLY NBD SHAPE FILE #####
########################################################

### Reading in directory with Philadelphia Neighborhood Shapefiles
phillymap <- st_read("data.20231031.Zach.Philly.Nbd.Shapefiles")   

pdf(file="plot.20260815.map.nbds.pdf")  
g <- ggplot(phillymap,aes(label = MAPNAME)) 
g <- g + geom_sf()
g <- g + geom_sf_text(size=1.5)
g <- g + coord_sf(datum = NA)
g <- g + labs(title=NULL,x=NULL,y=NULL) 
g
dev.off()

num.nbd <- 158


#######################################################
##### READING IN VEGETATION AND TEMPERATURE DATA  #####
#######################################################

### Reading in vegetation datafile (created during previous vegetation trends analysis) 
### which is copy of all-land_Veg table provided by Zach on 20250425 

data.veg <- read.table("data.20240723.Zach.Landsat.Temp.and.Veg/data.ndvi.all.areas.csv",header=T,sep=",")
dim(data.veg)

### Reading in temperature datafile 
### which is copy of all-land_Temp table provided by Zach on 20250425 
### but with corrected values for 2018 and 2019 provided by Zach on 20250723

data.temp <- read.table("data.20250917.Zach.fixed.2018.2019.temperature.data/data.temp.all.areas.fixed.csv",header=T,sep=",")
dim(data.temp)

### Making sure rows/nbds of vegetation and temperature data are lined up

sum(data.veg$IDR == data.temp$IDRID)
sum(data.veg$IDR != data.temp$IDRID)
sum(data.veg$NAME == data.temp$NAME)
sum(data.veg$NAME != data.temp$NAME)

> sum(data.veg$IDR == data.temp$IDRID)
[1] 158
> sum(data.veg$IDR != data.temp$IDRID)
[1] 0
> sum(data.veg$NAME == data.temp$NAME)
[1] 158
> sum(data.veg$NAME != data.temp$NAME)
[1] 0

#######################################################
##### FOCUS ON LANDSAT 8/9 PERIOD (2013 ONWARDS)  #####
#######################################################

### There seems to be a jump in the full time series in the 2012-2014 period 
### when there was a change in satellites
##### 2011 and before is Landsat 5 
##### 2012 is missing, linear interpolation
##### 2013 is start date of the 2nd sensor (Landsat 8)
##### 2022 is start date of Landsat 9 but is functionally much closer to Landsat 8

### So until the Landsat 5/Landsat 8 standardization issues are worked out, 
### we  will just base my analysis on the Landsat 8/9 data (2013 onwards)

yearvec <- 1:11
year <- 2013:2023
num.year <- length(year)
names(data.veg[19:29])
names(data.temp[19:29])

vegetation <- as.matrix(data.veg[,19:29])
temperature <- as.matrix(data.temp[,19:29])
dim(vegetation)
dim(temperature)
num.year

> dim(vegetation)
[1] 158  11
> dim(temperature)
[1] 158  11
> num.year
[1] 11


########################################################
##### Mean NDVI Level By Neighborhood              #####
########################################################

### Mean NDVI Level By Neighborhood   
vegetation.level.nbd <- apply(vegetation,1,mean)
temp.frame <- data.frame(ID = phillymap$IDR_ID,VEGETATION = vegetation.level.nbd)
phillymap.merged <- left_join(phillymap, temp.frame, by = c("IDR_ID" = "ID"))

### Map of Average NDVI Level By Neighborhood   
g.map.veg <- ggplot(phillymap.merged)
g.map.veg <- g.map.veg + geom_sf(aes(fill = VEGETATION), color = NA)
g.map.veg <- g.map.veg + scale_fill_gradient(low='white', high='darkgreen')
g.map.veg <- g.map.veg + labs(title=NULL) 
g.map.veg <- g.map.veg + theme(legend.title = element_blank())
g.map.veg

##### Neighborhoods with 10 highest vegetation level
temp <- order(phillymap.merged$VEGETATION, decreasing=T)
phillymap.merged.sorted <- phillymap.merged[temp,]
vegetation.highest <- data.frame(IDR_ID = phillymap.merged.sorted$IDR_ID[1:10],NAME = phillymap.merged.sorted$NAME[1:10],VEGETATION = round(phillymap.merged.sorted$VEGETATION[1:10],3))
vegetation.highest

> vegetation.highest
IDR_ID             NAME VEGETATION
1      13 WISSAHICKON_PARK      0.783
2       9   PENNYPACK_PARK      0.773
3      16  WEST_TORRESDALE      0.700
4      17   MECHANICSVILLE      0.696
5     146        WEST_PARK      0.696
6      45          ANDORRA      0.683
7      24  CRESTMONT_FARMS      0.676
8       4    CHESTNUT_HILL      0.668
9      46 UPPER_ROXBOROUGH      0.664
10     47    DEARNLEY_PARK      0.643

##### Neighborhoods with 10 lowest levels of NDVI
temp <- order(phillymap.merged$VEGETATION, decreasing=F)
phillymap.merged.sorted <- phillymap.merged[temp,]
vegetation.lowest <- data.frame(IDR_ID = phillymap.merged.sorted$IDR_ID[1:10],NAME = phillymap.merged.sorted$NAME[1:10],VEGETATION = round(phillymap.merged.sorted$VEGETATION[1:10],3))
vegetation.lowest

> vegetation.lowest
IDR_ID              NAME NDVI.LEVEL
1      93         CHINATOWN      0.099
2     156           NEWBOLD      0.111
3      94       CENTER_CITY      0.112
4     110 LOWER_MOYAMENSING      0.114
5     158     EAST_PASSYUNK      0.116
6     157     WEST_PASSYUNK      0.148
7     140        CALLOWHILL      0.158
8     108   PASSYUNK_SQUARE      0.158
9     111           WHITMAN      0.160
10    109         GREENWICH      0.162


########################################################
##### Mean Temperature By Neighborhood             #####
########################################################

### Mean Temperature Level By Neighborhood   
temperature.level.nbd <- apply(temperature,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,TEMPERATURE = temperature.level.nbd)
phillymap.merged <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))

### Map of Mean Temperature Level By Neighborhood   
g.map.temp <- ggplot(phillymap.merged)
g.map.temp <- g.map.temp + geom_sf(aes(fill = TEMPERATURE), color = NA)
g.map.temp <- g.map.temp + scale_fill_gradient(low='yellow', high='red')
g.map.temp <- g.map.temp + labs(title=NULL) 
g.map.temp <- g.map.temp + theme(legend.title = element_blank())
g.map.temp 

##### Neighborhoods with 10 highest temperature level
temp <- order(phillymap.merged$TEMPERATURE, decreasing=T)
phillymap.merged.sorted <- phillymap.merged[temp,]
temperature.highest <- data.frame(IDR_ID = phillymap.merged.sorted$IDR_ID[1:10],
                                 NAME = phillymap.merged.sorted$NAME[1:10],
                                 TEMPERATURE = round(phillymap.merged.sorted$TEMPERATURE[1:10],3))
temperature.highest

> temperature.highest
IDR_ID             NAME TEMPERATURE
1      78          MCGUIRE      97.735
2      77 UPPER_KENSINGTON      97.554
3      76         FAIRHILL      97.230
4      69    FRANKLINVILLE      96.939
5      65         GLENWOOD      96.712
6     136       HADDINGTON      96.676
7      75       HARROWGATE      96.510
8     157    WEST_PASSYUNK      96.407
9     119      COBBS_CREEK      96.391
10     79          STANTON      95.960


##### Neighborhoods with 10 lowest levels of temperature
temp <- order(phillymap.merged$TEMPERATURE, decreasing=F)
phillymap.merged.sorted <- phillymap.merged[temp,]
temperature.lowest <- data.frame(IDR_ID = phillymap.merged.sorted$IDR_ID[1:10],
                                  NAME = phillymap.merged.sorted$NAME[1:10],
                                  TEMPERATURE = round(phillymap.merged.sorted$TEMPERATURE[1:10],3))
temperature.lowest

> temperature.lowest
IDR_ID             NAME TEMPERATURE
1      13 WISSAHICKON_PARK      78.605
2       9   PENNYPACK_PARK      79.616
3     146        WEST_PARK      81.960
4      17   MECHANICSVILLE      82.756
5      46 UPPER_ROXBOROUGH      82.836
6      45          ANDORRA      83.079
7       4    CHESTNUT_HILL      83.177
8     144        EAST_PARK      83.322
9      47    DEARNLEY_PARK      83.658
10     16  WEST_TORRESDALE      83.742


########################################################
##### Variation in Vegetation By Neighborhood      #####
########################################################

vegetation.vec <- NULL
nbd.vec <- NULL
for (i in 1:num.nbd){
  curnbd <- order(vegetation.level.nbd)[i]
  vegetation.vec <- c(vegetation.vec,vegetation[curnbd,])
  nbd.vec <- c(nbd.vec,rep(i,num.year))
}
vegetation.long <- data.frame(NBD = as.factor(nbd.vec), VEGETATION = vegetation.vec)

g.boxplot.veg <- ggplot(data = vegetation.long, aes(x = NBD, y = VEGETATION))
g.boxplot.veg <- g.boxplot.veg + geom_boxplot(outlier.shape = NA)
g.boxplot.veg <- g.boxplot.veg + labs(x ='Neighborhood', y='Vegetation',title=NULL)
g.boxplot.veg <- g.boxplot.veg + theme(axis.text.x = element_blank()) 
g.boxplot.veg


########################################################
##### Variation in Temperature By Neighborhood     #####
########################################################

temperature.vec <- NULL
for (i in 1:num.nbd){
  curnbd <- order(temperature.level.nbd)[i]
  temperature.vec <- c(temperature.vec,temperature[curnbd,])
}
temperature.long <- data.frame(NBD = as.factor(nbd.vec), TEMPERATURE = temperature.vec)

g.boxplot.temp <- ggplot(data = temperature.long, aes(x = NBD, y = TEMPERATURE))
g.boxplot.temp <- g.boxplot.temp + geom_boxplot(outlier.shape = NA)
g.boxplot.temp <- g.boxplot.temp + labs(x ='Neighborhood', y='Temperature',title=NULL)
g.boxplot.temp <- g.boxplot.temp + theme(axis.text.x = element_blank()) 
g.boxplot.temp

#####################################################################
#### Combining Maps and Boxplots into one figure for paper       ####
#####################################################################

pdf(file="plot.20260815.eda.combined.pdf",width=9)  
plot_list <- vector("list", length = 4)
plot_list[[1]] <- g.map.veg
plot_list[[2]] <- g.boxplot.veg
plot_list[[3]] <- g.map.temp
plot_list[[4]] <- g.boxplot.temp
grid.arrange(plot_list[[1]],plot_list[[2]],
             plot_list[[3]],plot_list[[4]],
             top=NULL,nrow=2,ncol=2)  
dev.off()

#######################################################
##### READING IN WATER PROXIMITY DATA             #####
#######################################################

### Zach sent data containing four different distances to water for each Philly nbd

data.water <- read.table("data.20250724.Zach.distance.to.water.measures/Philly.All-land.dist.water.FEET.csv",header=T,sep=",")
dim(data.water)

data.water$NAME[50:60]
phillymap$NAME[50:60]

dist.water.mean <- data.water$A_D_H20_mean
dist.water.median <- data.water$A_D_H20_median
dist.water.min <- data.water$A_D_H20_min
dist.water.max <- data.water$A_D_H20_max

## Rescaling water distances to be in 1000 feet instead of feet

dist.water.mean <- dist.water.mean/1000
dist.water.median <- dist.water.median/1000
dist.water.min <- dist.water.min/1000
dist.water.max <- dist.water.max/1000

temp.frame <- data.frame(ID = phillymap$IDR_ID,WATERDIST = dist.water.mean)
phillymap.merged <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))

### Map of Mean Water Distance By Neighborhood   
g.map.water <- ggplot(phillymap.merged)
g.map.water <- g.map.water + geom_sf(aes(fill = WATERDIST), color = NA)
g.map.water <- g.map.water + scale_fill_gradient(low='blue', high='gray')
g.map.water <- g.map.water + labs(title=NULL) 
g.map.water <- g.map.water + theme(legend.title = element_blank())
g.map.water 

pdf(file="plot.20260815.map.water.dist.pdf")  
g.map.water 
dev.off()

#####################################################################
#### Scatterplot of Mean Temperature vs Mean Vegetation Level    ####
#####################################################################

plot.frame <- data.frame(Vegetation = vegetation.level.nbd,
                         Temperature = temperature.level.nbd)
p.temp.veg <- ggplot(data = plot.frame, aes(x = Vegetation, y = Temperature)) 
#p.temp.veg <- p.temp.veg + labs(title="Mean Temperature Level vs Mean Vegetation Level (2013-2023)")
p.temp.veg <- p.temp.veg + geom_point(size=2,col="black")
p.temp.veg <- p.temp.veg + geom_smooth(method=lm,col="red")
p.temp.veg

#### relationship is roughly linear but trend overpredicts 
#### temperature for nbds with largest vegetation levels (big parks) 

#####################################################################
#### Scatterplot of Water distance vs Mean Temperature Level      ####
#####################################################################

plot.frame <- data.frame(Temperature = temperature.level.nbd,
                         MeanWaterDistance = dist.water.mean)
p.temp.water <- ggplot(data = plot.frame, aes(x = MeanWaterDistance, y = Temperature)) 
#p <- p + labs(title="Mean Water Distance vs Mean Temperature Level")
p.temp.water <- p.temp.water + labs(x="Distance to Water")
p.temp.water <- p.temp.water + geom_point(size=2,col="black")
p.temp.water <- p.temp.water + geom_smooth(method=lm,col="red")
p.temp.water

##### positive relationship as expected, nbds closer to water have lower temperatures
##### roughly linear but misses cluster of nbds with really low temperatures
##### we may be able to capture those nbds with an interaction between water distance and vegetation

#####################################################################
#### Scatterplot of Water distance vs Mean Vegetation Level      ####
#####################################################################

plot.frame <- data.frame(Vegetation = vegetation.level.nbd,
                         MeanWaterDistance = dist.water.mean)
p.veg.water <- ggplot(data = plot.frame, aes(x = MeanWaterDistance, y = Vegetation)) 
p.veg.water <- p.veg.water + labs(x="Distance to Water")
p.veg.water <- p.veg.water + geom_point(size=2,col="black")
#p.veg.water <- p.veg.water + geom_smooth(method=lm,col="red")
p.veg.water

#### negative relationship as expected, nbds closer to water have higher vegetation
#### roughly linear but doesn't fit cluster of high vegetation nbds

#####################################################################
#### Combining Scatterplots into one figure for paper           ####
#####################################################################

pdf(file="plot.20260815.scatterplots.temp.veg.water.pdf",width=9,height=3)  
plot_list <- vector("list", length = 3)
plot_list[[1]] <- p.temp.veg
plot_list[[2]] <- p.temp.water
plot_list[[3]] <- p.veg.water
grid.arrange(plot_list[[1]],plot_list[[2]],
             plot_list[[3]],
             top=NULL,nrow=1,ncol=3)  
dev.off()

#####################################################################
#### Cross-sectional Linear Regression Model (OLS version)       ####
#### water distance now included from the beginning              ####
#####################################################################

### Y_i = average temperature (across time) as function of 
### V_i = average vegetation (across time) 
### W_i = distance to water 
### where i = Philly nbd shapes  
  
lm.temp.veg.water <- lm(temperature.level.nbd~vegetation.level.nbd+dist.water.mean)

### Comparing to using other water measures
lm.temp.veg.water.median <- lm(temperature.level.nbd~vegetation.level.nbd+dist.water.median)
lm.temp.veg.water.min <- lm(temperature.level.nbd~vegetation.level.nbd+dist.water.min)
lm.temp.veg.water.max <- lm(temperature.level.nbd~vegetation.level.nbd+dist.water.max)
summary(lm.temp.veg.water)$sigma
summary(lm.temp.veg.water.median)$sigma
summary(lm.temp.veg.water.min)$sigma
summary(lm.temp.veg.water.max)$sigma

> summary(lm.temp.veg.water)$sigma
[1] 1.561371
> summary(lm.temp.veg.water.median)$sigma
[1] 1.564243
> summary(lm.temp.veg.water.min)$sigma
[1] 1.662484
> summary(lm.temp.veg.water.max)$sigma
[1] 1.570485

#### best predictor is mean though median is almost the same

summary(lm.temp.veg.water)

> summary(lm.temp.veg.water.mean)
Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)           97.15046    0.48457   200.5  < 2e-16 ***
  vegetation.level.nbd -19.43676    0.93460   -20.8  < 2e-16 ***
  dist.water.mean        0.41707    0.05561     7.5 4.63e-12 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 1.561 on 155 degrees of freedom

##############################################################
#### Cross-sectional Linear Regression Model              ####
#### TRYING OUT INTERACTION between Water and Vegetation  ####
##############################################################

### Y_i = average temperature (across time) as function of 
### V_i = average vegetation (across time) 
### W_i = distance to water 
### and interaction of V_i and W_i
### where i = Philly nbd shapes  
  
lm.temp.veg.water.interaction <- lm(temperature.level.nbd~vegetation.level.nbd+
                               dist.water.mean+vegetation.level.nbd*dist.water.mean)

summary(lm.temp.veg.water.interaction)
> summary(lm.temp.veg.water.interaction)
Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)                           98.55341    0.67124 146.824  < 2e-16 ***
  vegetation.level.nbd                 -23.10958    1.54496 -14.958  < 2e-16 ***
  dist.water.mean                       -0.01616    0.15677  -0.103  0.91804    
vegetation.level.nbd:dist.water.mean   1.26430    0.42920   2.946  0.00372 ** 
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 1.524 on 154 degrees of freedom

#### Adding interaction between water distance and vegetation doesn't improve
#### fit much (RMSE 1.56 vs 1.52).  Interaction term is significant but at cost
#### of insignificant water main effect

#### Including interaction doesn't seem to help model fit much and it would 
#### make spatial models more difficult to interpret so will not include interaction

##############################################################
#### Cross-sectional Linear Regression Model              ####
#### TRYING OUT QUADRATIC FUNCTION of Vegetation          ####
##############################################################

## Checking to see if adding quadratic in vegetation improves fit

vegetation.level.nbd.2 <- vegetation.level.nbd^2
lm.temp.veg.quadratic <- lm(temperature.level.nbd~vegetation.level.nbd+
                                        vegetation.level.nbd.2+
                                        dist.water.mean)
summary(lm.temp.veg.quadratic)

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)             92.73216    0.66349 139.764  < 2e-16 ***
  vegetation.level.nbd     6.28910    3.16636   1.986   0.0488 *  
  vegetation.level.nbd.2 -31.76899    3.79058  -8.381 3.07e-14 ***
  dist.water.mean          0.39369    0.04632   8.500 1.54e-14 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 1.298 on 154 degrees of freedom

#### RMSE is reduced from 1.55 to 1.3 which is helpful but 
#### not nearly as good as spatial models to come

## For simplicity of interpretation, just use model with 
## main effects for spatial modeling

##########################################################################
#### Examining Parameters and Fit of Cross-Sectional Model            ####
#### with water distance as main effect but without interaction       ####
##########################################################################
--> 
  
pred.OLS <- predict(lm.temp.veg.water)
plot(vegetation.level.nbd,pred.OLS)
resid.OLS <- temperature.level.nbd-pred.OLS
plot(vegetation.level.nbd,resid.OLS)

table.OLS <- summary(lm.temp.veg.water)$coef
slope.veg.OLS <- round(table.OLS[2,1],1)
CI.1.veg.OLS <- round(slope.veg.OLS-1.96*table.OLS[2,2],1)
CI.2.veg.OLS <- round(slope.veg.OLS+1.96*table.OLS[2,2],1)
slope.water.OLS <- round(table.OLS[3,1],5)
CI.1.water.OLS <- round(slope.water.OLS-1.96*table.OLS[3,2],5)
CI.2.water.OLS <- round(slope.water.OLS+1.96*table.OLS[3,2],5)
rmse.OLS <- round(sqrt(sum(resid.OLS^2)/length(resid.OLS)),2)

temp.frame <- data.frame(ID = phillymap$IDR_ID,RESID.OLS = resid.OLS)
phillymap.merged <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))

phillymap.nb <- poly2nb(phillymap.merged, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)

moranI.OLS <- round(as.numeric(moran(phillymap.merged$RESID.OLS, phillymap.w, 
                                           length(phillymap.nb), Szero(phillymap.w))[1]),2)
moranI.Zstat.OLS <- round(as.numeric(moran.test(phillymap.merged$RESID.OLS, 
                                                      phillymap.w, 
                                                      alternative="greater")$statistic),2)

## Slope on vegetation 
c(CI.1.veg.OLS,slope.veg.OLS,CI.2.veg.OLS)

> c(CI.1.veg.OLS,slope.veg.OLS,CI.2.veg.OLS)
[1] -21.2 -19.4 -17.6

#### decrease of -1.9 degrees for every decrease of 0.1 in vegetation 

## Examining slope on water distance
c(CI.1.water.OLS,slope.water.OLS,CI.2.water.OLS)

> c(CI.1.water.OLS,slope.water.OLS,CI.2.water.OLS)
[1] 0.30807 0.41707 0.52607

### Every 1000 feet farther from water is associated with an 
### increased temperature of 0.42 degrees

## In-sample model fit

rmse.OLS

> rmse.OLS
[1] 1.55

## Spatial autocorrelation of residuals
c(moranI.OLS, moranI.Zstat.OLS)

> c(moranI.OLS, moranI.Zstat.OLS)
[1]  0.50 10.26

##########################################################################
#### Map and Most Extreme Residuals from Cross-Sectional Model        ####
#### with water distance as main effect but without interaction       ####
##########################################################################

## Map of OLS Residuals By Neighborhood, now with Water distance in model
## USING NEW COLOR GRADIENT WITH WHITE MIDPOINT 
g.resid.OLS <- ggplot(phillymap.merged)
g.resid.OLS <- g.resid.OLS + geom_sf(aes(fill = RESID.OLS), color = NA)
g.resid.OLS <- g.resid.OLS + scale_fill_gradient2(
  low = "blue",      # Color for low values (e.g., negative)
  mid = "white",     # Color for the midpoint (at 0)
  high = "red",      # Color for high values (e.g., positive)
  midpoint = 0)      # Explicitly set the change point to 0
g.resid.OLS <- g.resid.OLS + labs(title=NULL) 
g.resid.OLS <- g.resid.OLS + theme(legend.title = element_blank())
g.resid.OLS

pdf(file="plot.20260815.map.residuals.OLS.pdf")  
g.resid.OLS
dev.off()

temp <- order(phillymap.merged$RESID.OLS, decreasing=T)
phillymap.merged.sorted <- phillymap.merged[temp,]
resid.OLS.largest <- data.frame(IDR_ID = phillymap.merged.sorted$IDR_ID[1:10],
                                NAME = phillymap.merged.sorted$NAME[1:10],
                                RESID.OLS = round(phillymap.merged.sorted$RESID.OLS[1:10],3))
resid.OLS.largest

> resid.OLS.largest
IDR_ID                 NAME RESID.OLS.WATER
1     119          COBBS_CREEK           3.461
2     136           HADDINGTON           3.373
3     118          KINGSESSING           2.814
4     137         CARROLL_PARK           2.781
5     125 SOUTHWEST_SCHUYLKILL           2.719
6      68 MELROSE_PARK_GARDENS           2.709
7      80          BREWERYTOWN           2.670
8     143   STRAWBERRY_MANSION           2.639
9      28      PENNYPACK_WOODS           2.566
10    115              PENROSE           2.453

temp <- order(phillymap.merged$RESID.OLS, decreasing=F)
phillymap.merged.sorted <- phillymap.merged[temp,]
resid.OLS.smallest <- data.frame(IDR_ID = phillymap.merged.sorted$IDR_ID[1:10],
                                NAME = phillymap.merged.sorted$NAME[1:10],
                                RESID.OLS = round(phillymap.merged.sorted$RESID.OLS[1:10],3))
resid.OLS.smallest

> resid.OLS.smallest
IDR_ID              NAME RESID.OLS.WATER
1      72     PORT_RICHMOND          -4.073
2     100       RITTENHOUSE          -4.063
3      13  WISSAHICKON_PARK          -3.613
4      95 WASHINGTON_SQUARE          -3.005
5     156           NEWBOLD          -2.933
6     110 LOWER_MOYAMENSING          -2.922
7      46  UPPER_ROXBOROUGH          -2.833
8     158     EAST_PASSYUNK          -2.690
9       9    PENNYPACK_PARK          -2.664
10    108   PASSYUNK_SQUARE          -2.526

##########################################################
#### Spatial Error Model                              ####
#### now with water distance as main effect           ####
##########################################################

#### Spatial Error Model
  
model.SEM <- errorsarlm(temperature.level.nbd~vegetation.level.nbd+dist.water.mean, 
                          listw = phillymap.w, zero.policy = TRUE)

summary(model.SEM)

Coefficients: (asymptotic standard errors) 
Estimate Std. Error  z value  Pr(>|z|)
(Intercept)          100.400579   0.732664 137.0349 < 2.2e-16
vegetation.level.nbd -25.393768   0.932207 -27.2405 < 2.2e-16
dist.water.mean        0.228191   0.065541   3.4817 0.0004983

Lambda: 0.86359, LR test value: 110.09, p-value: < 2.22e-16


table.SEM <- summary(model.SEM)$Coef
slope.veg.SEM <- round(table.SEM[2,1],1)
CI.1.veg.SEM <- round(slope.veg.SEM-1.96*table.SEM[2,2],1)
CI.2.veg.SEM <- round(slope.veg.SEM+1.96*table.SEM[2,2],1)
slope.water.SEM <- round(table.SEM[3,1],5)
CI.1.water.SEM <- round(slope.water.SEM-1.96*table.SEM[3,2],5)
CI.2.water.SEM <- round(slope.water.SEM+1.96*table.SEM[3,2],5)
pred.SEM <- predict(model.SEM)
resid.SEM <- temperature.level.nbd-pred.SEM
rmse.SEM <- round(sqrt(sum(resid.SEM^2)/length(resid.SEM)),2)
moranI.SEM <- round(as.numeric(moran(resid.SEM, phillymap.w, 
                                     length(phillymap.nb), Szero(phillymap.w))[1]),2)
moranI.Zstat.SEM <- round(as.numeric(moran.test(resid.SEM, 
                                                phillymap.w, 
                                                alternative="greater")$statistic),2)

slope.veg.SEM
CI.1.veg.SEM
CI.2.veg.SEM
slope.water.SEM
CI.1.water.SEM
CI.2.water.SEM
rmse.SEM
moranI.SEM
moranI.Zstat.SEM

> slope.veg.SEM
[1] -25.4
> CI.1.veg.SEM
[1] -27.2
> CI.2.veg.SEM
[1] -23.6
> slope.water.SEM
[1] 0.22819
> CI.1.water.SEM
[1] 0.09973
> CI.2.water.SEM
[1] 0.35665
> rmse.SEM
[1] 0.98
> moranI.SEM
[1] 0
> moranI.Zstat.SEM
[1] 0.17

##########################################################
#### Geographically Weighted Regression Model         ####
#### now with water distance as main effect           ####
##########################################################

data.GWR <- as(phillymap.merged, "Spatial")
bandwidth.GWR <- gwr.sel(temperature.level.nbd~vegetation.level.nbd+dist.water.mean, 
                         data=data.GWR, gweight=gwr.Gauss, verbose=FALSE)  
model.GWR <- gwr(temperature.level.nbd~vegetation.level.nbd+dist.water.mean,
                 data = data.GWR, bandwidth=bandwidth.GWR, gweight=gwr.Gauss, 
                 hatmatrix=TRUE)  

model.GWR

Summary of GWR coefficient estimates at data points:
  Min.   1st Qu.    Median   3rd Qu.      Max.   Global
X.Intercept.          92.20504  95.74651  99.94957 101.91192 105.35017  97.1505
vegetation.level.nbd -37.69733 -27.54531 -24.51494 -15.71892  -6.76933 -19.4368
dist.water.mean       -0.33791   0.16673   0.32262   0.56202   1.69789   0.4171

#### GWR model with bandwidth selected with water in model has a somewhat worse
#### overall model fit vs using bandwidth fit without water in model
#### but for paper it only really makes sense to use bandwidth with water in model

slope.veg.GWR <- round(model.GWR$lm$coefficients[2],1)
min.slope.veg.GWR <- min(model.GWR$SDF$vegetation.level.nbd)
max.slope.veg.GWR <- max(model.GWR$SDF$vegetation.level.nbd)

slope.water.GWR <- round(model.GWR$lm$coefficients[3],5)
min.slope.water.GWR <- round(min(model.GWR$SDF$dist.water.mean),5)
max.slope.water.GWR <- round(max(model.GWR$SDF$dist.water.mean),5)

pred.GWR <- model.GWR$SDF$pred
resid.GWR <- temperature.level.nbd-pred.GWR
rmse.GWR <- round(sqrt(sum(resid.GWR^2)/length(resid.GWR)),2)
moranI.GWR <- round(as.numeric(moran(resid.GWR, phillymap.w, 
                                     length(phillymap.nb), Szero(phillymap.w))[1]),2)
moranI.Zstat.GWR <- round(as.numeric(moran.test(resid.GWR, 
                                                phillymap.w, 
                                                alternative="greater")$statistic),2)

slope.veg.GWR
min.slope.veg.GWR
max.slope.veg.GWR
slope.water.GWR
min.slope.water.GWR
max.slope.water.GWR
rmse.GWR
moranI.GWR
moranI.Zstat.GWR

> slope.veg.GWR
vegetation.level.nbd 
-19.4 
> min.slope.veg.GWR
[1] -37.69733
> max.slope.veg.GWR
[1] -6.769327
> slope.water.GWR
dist.water.mean 
0.41707 
> min.slope.water.GWR
[1] -0.33791
> max.slope.water.GWR
[1] 1.69789
> rmse.GWR
[1] 0.66
> moranI.GWR
[1] 0.15
> moranI.Zstat.GWR
[1] 3.19

##########################################################
#### Table of Spatial Model Comparison Statistics     ####
##########################################################

spatial.comparison <- data.frame(
VEG.SLOPE = round(c(slope.veg.OLS,slope.veg.SEM,slope.veg.GWR),1),
VEG.L = round(c(CI.1.veg.OLS,CI.1.veg.SEM,min.slope.veg.GWR),1),
VEG.U = round(c(CI.2.veg.OLS,CI.2.veg.SEM,max.slope.veg.GWR),1),
WAT.SLOPE = round(c(slope.water.OLS,slope.water.SEM,slope.water.GWR),2),
WAT.L = round(c(CI.1.water.OLS,CI.1.water.SEM,min.slope.water.GWR),2),
WAT.U = round(c(CI.2.water.OLS,CI.2.water.SEM,max.slope.water.GWR),2),
RMSE = round(c(rmse.OLS,rmse.SEM,rmse.GWR),2),
MORAN.I = round(c(moranI.OLS,moranI.SEM,moranI.GWR),2),
MORAN.I.Z = round(c(moranI.Zstat.OLS,moranI.Zstat.SEM,moranI.Zstat.GWR),1))

row.names(spatial.comparison)[1] <- "OLS"
row.names(spatial.comparison)[2] <- "SEM"
row.names(spatial.comparison)[3] <- "GWR"

spatial.comparison

> spatial.comparison
VEG.SLOPE VEG.L VEG.U WAT.SLOPE WAT.L WAT.U RMSE MORAN.I MORAN.I.Z
OLS     -19.4 -21.2 -17.6      0.42  0.31  0.53 1.55    0.50      10.3
SEM     -25.4 -27.2 -23.6      0.23  0.10  0.36 0.98    0.00       0.2
GWR     -19.4 -37.7  -6.8      0.42 -0.34  1.70 0.66    0.15       3.2

spatial.comparison[,-9]

> spatial.comparison[,-9]
VEG.SLOPE VEG.L VEG.U WAT.SLOPE WAT.L WAT.U RMSE MORAN.I
OLS     -19.4 -21.2 -17.6      0.42  0.31  0.53 1.55    0.50
SEM     -25.4 -27.2 -23.6      0.23  0.10  0.36 0.98    0.00
GWR     -19.4 -37.7  -6.8      0.42 -0.34  1.70 0.66    0.15
  
##########################################################
#### Maps of R^2 and Coefficients from GWR model     ####
#### now with water distance included                ####
##########################################################

temp.frame <- data.frame(ID = phillymap$IDR_ID,
                           GWR.R2 = model.GWR$SDF$localR2,
                           GWR.int = model.GWR$SDF$X.Intercept.,
                           GWR.veg = model.GWR$SDF$vegetation.level.nbd,
                           GWR.water = model.GWR$SDF$dist.water.mean)
phillymap.GWR <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))

g.gwr.R2 <- ggplot(phillymap.GWR)
g.gwr.R2 <- g.gwr.R2 + geom_sf(aes(fill = GWR.R2), color = NA)
g.gwr.R2 <- g.gwr.R2 + scale_fill_gradient(low='white', high='black')
g.gwr.R2 <- g.gwr.R2 + labs(title="R^2") 
g.gwr.R2 <- g.gwr.R2 + theme(legend.title = element_blank())
g.gwr.R2

g.gwr.int <- ggplot(phillymap.GWR)
g.gwr.int <- g.gwr.int + geom_sf(aes(fill = GWR.int), color = NA)
g.gwr.int <- g.gwr.int + scale_fill_gradient(low='blue', high='red')
g.gwr.int <- g.gwr.int + labs(title="Intercept") 
g.gwr.int <- g.gwr.int + theme(legend.title = element_blank())
g.gwr.int

g.gwr.veg <- ggplot(phillymap.GWR)
g.gwr.veg <- g.gwr.veg + geom_sf(aes(fill = GWR.veg), color = NA)
g.gwr.veg <- g.gwr.veg + scale_fill_gradient(low='darkgreen', high='lightgreen')
g.gwr.veg <- g.gwr.veg + labs(title="Vegetation Slope") 
g.gwr.veg <- g.gwr.veg + theme(legend.title = element_blank())
g.gwr.veg

g.gwr.water <- ggplot(phillymap.GWR)
g.gwr.water <- g.gwr.water + geom_sf(aes(fill = GWR.water), color = NA)
g.gwr.water <- g.gwr.water + scale_fill_gradient(low='darkblue', high='lightblue')
g.gwr.water <- g.gwr.water + labs(title="Water Slope") 
g.gwr.water <- g.gwr.water + theme(legend.title = element_blank())
g.gwr.water

pdf(file="plot.20260815.map.gwr.estimates.pdf")  
plot_list <- vector("list", length = 4)
plot_list[[1]] <- g.gwr.R2
plot_list[[2]] <- g.gwr.int
plot_list[[3]] <- g.gwr.veg
plot_list[[4]] <- g.gwr.water
grid.arrange(plot_list[[1]],plot_list[[2]],
             plot_list[[3]],plot_list[[4]],
             top=NULL,nrow=2,ncol=2)  
dev.off()

  
###########################################################
#### Setting up weights and checking MLE estimation    ####
#### in preperation for Bayesian GWR implementation    ####
###########################################################

### Some calculations already done but needed
  
dist.GWR <- spDists(data.GWR)

# weight matrix for each pair of nbds
W.GWR <- matrix(NA,nrow=num.nbd,ncol=num.nbd)
for (i in 1:num.nbd){
  for (j in 1:num.nbd){
    temp <- as.numeric(dist.GWR[i,j])
    W.GWR[i,j] <- exp(-0.5*((temp/bandwidth.GWR)^2))
  }
}

sum(W.GWR[1,])
sum(W.GWR[2,])
sum(W.GWR[3,])

> sum(W.GWR[1,])
[1] 2.268352
> sum(W.GWR[2,])
[1] 1.605278
> sum(W.GWR[3,])
[1] 2.188185

sumW <- apply(W.GWR,1,sum)
temp <- sort(sumW,decreasing=F)[1:5]
smallest.W <- which(sumW%in%temp)
temp <- sort(sumW,decreasing=T)[1:5]
largest.W <- which(sumW%in%temp)
sumW[smallest.W]
sumW[largest.W]

> sumW[smallest.W]
[1] 1.605278 1.563773 2.139598 1.433511 2.082733
> sumW[largest.W]
[1] 14.01834 14.41362 14.30294 14.35606 13.95373

## local MLE estimation of GWR model with water distance included
## Pulling out beta hat, X'X^{-1} and X'X from each local regression  

beta.GWR.MLE <- matrix(nrow=num.nbd,ncol=3)
XXinv.local <- vector("list", num.nbd)
XX.local <- vector("list", num.nbd)
XY.local <- vector("list", num.nbd)
for (i in 1:num.nbd){
  local.lm <- lm(temperature.level.nbd~vegetation.level.nbd+dist.water.mean,weights=W.GWR[i,])
  beta.GWR.MLE[i,] <- local.lm$coefficients
  XXinv.local[[i]] <- summary(local.lm)$cov.unscaled
  XX.local[[i]]  <- solve(summary(local.lm)$cov.unscaled)
  XY.local[[i]] <- XX.local[[i]]%*%local.lm$coefficients
}



## Confirming match with gwr() estimates:

cbind(beta.GWR.MLE[1:5,],
      model.GWR$SDF$X.Intercept.[1:5],
      model.GWR$SDF$vegetation.level.nbd[1:5],
      model.GWR$SDF$dist.water.mean[1:5])

min(beta.GWR.MLE[,2])
min.slope.veg.GWR
max(beta.GWR.MLE[,2])
max.slope.veg.GWR

> min(beta.GWR.MLE[,2])
[1] -37.69733
> min.slope.veg.GWR
[1] -37.69733
> max(beta.GWR.MLE[,2])
[1] -6.769327
> max.slope.veg.GWR
[1] -6.769327

### calculating normed weight vectors v_ij = w_ij / sum_j w_ij  but with v_ii = 0

V.GWR <- matrix(NA,nrow=num.nbd,ncol=num.nbd)
for (i in 1:num.nbd){
  currow <- W.GWR[i,]
  currow[i] <- 0
  currow <- currow/sum(currow)
  V.GWR[i,] <- currow
}

numcoef <- 3

####################################################################################
#### Gibbs Sampling for Bayesian GWR with no shrinkage (non-informative prior)  ####
####################################################################################

### setting up chains
numiters <- 15000
b0.BGWR.chain <- matrix(NA,nrow=numiters,ncol=num.nbd)
b1.BGWR.chain <- matrix(NA,nrow=numiters,ncol=num.nbd)
b2.BGWR.chain <- matrix(NA,nrow=numiters,ncol=num.nbd)
sigmasq.BGWR.chain <- rep(NA,numiters)
### initial parameter values
cursigsq <- (summary(lm.temp.veg.water)$sigma)^2
curbeta <- matrix(NA,nrow=num.nbd,ncol=3)
for (iter in 1:numiters){
  s2 <- 0
  for (i in 1:num.nbd){
    beta.mean <- beta.GWR.MLE[i,]
    beta.var <- cursigsq*XXinv.local[[i]]
    curbeta[i,] <- mvrnorm(1,mu=beta.mean,Sigma=beta.var)
    s2 <- s2 + (temperature.level.nbd[i]-curbeta[i,1]
                -curbeta[i,2]*vegetation.level.nbd[i]-curbeta[i,3]*dist.water.mean[i])^2
  }
  temp <- rgamma(1,shape=num.nbd/2,rate=s2/2)
  cursigsq <- 1/temp
  b0.BGWR.chain[iter,] <- curbeta[,1]
  b1.BGWR.chain[iter,] <- curbeta[,2]
  b2.BGWR.chain[iter,] <- curbeta[,3]
  sigmasq.BGWR.chain[iter] <- cursigsq
  print(iter)
}

## removing first 5000 iterations and retaining every 10th iteration after that  
postburn <- 5001:15000
thinnedindex <- seq(10,length(postburn),10)
postthin <- postburn[thinnedindex]

#### Comparing Posterior means and intervals vs MLE across Nbds 
b0.BGWR.intervals <- matrix(NA,nrow=num.nbd,ncol=2)
b1.BGWR.intervals <- matrix(NA,nrow=num.nbd,ncol=2)
b2.BGWR.intervals <- matrix(NA,nrow=num.nbd,ncol=2)
b0.BGWR.postmean <- rep(NA,num.nbd)
b1.BGWR.postmean <- rep(NA,num.nbd)
b2.BGWR.postmean <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  b0.BGWR.intervals[i,] <- quantile(b0.BGWR.chain[postthin,i],probs=c(0.025,0.975))
  b1.BGWR.intervals[i,] <- quantile(b1.BGWR.chain[postthin,i],probs=c(0.025,0.975))
  b2.BGWR.intervals[i,] <- quantile(b2.BGWR.chain[postthin,i],probs=c(0.025,0.975))
  b0.BGWR.postmean[i] <- mean(b0.BGWR.chain[postthin,i])
  b1.BGWR.postmean[i] <- mean(b1.BGWR.chain[postthin,i])
  b2.BGWR.postmean[i] <- mean(b2.BGWR.chain[postthin,i])
}

nbd.all <- 1:158
interval.frame.veg <- data.frame(NBD = nbd.all,
                           MLE = model.GWR$SDF$vegetation.level.nbd,
                           POSTMEAN = b1.BGWR.postmean,
                           LOWER = b1.BGWR.intervals[,1],
                           UPPER = b1.BGWR.intervals[,2])
plot.min <- min(interval.frame.veg$LOWER)-1
plot.max <- max(interval.frame.veg$UPPER)+1
y.vec <- c(plot.min,plot.max,rep(0,156))

plot.frame <- data.frame(interval.frame.veg,y.vec)
p.intervals.veg <- ggplot(data = plot.frame, aes(x = NBD, y = y.vec)) 
p.intervals.veg <- p.intervals.veg  + geom_segment(aes(x = NBD, y = LOWER, xend = NBD, yend = UPPER), 
                      color = "red", size = 1)
p.intervals.veg <- p.intervals.veg  + geom_point(aes(x = NBD, y = POSTMEAN),color = "red",size=2)
p.intervals.veg <- p.intervals.veg  + geom_point(aes(x = NBD, y = MLE),color = "blue",size=2)
p.intervals.veg <- p.intervals.veg  + labs(title="Vegetation Posterior Intervals (No Shrinkage)",y=NULL,x = NULL)
p.intervals.veg 

plot(model.GWR$SDF$vegetation.level.nbd,b1.BGWR.postmean)

#####################################################################
#### Gibbs Sampling for Bayesian GWR with fixed shrinkage prior  ####
#####################################################################

### setting up chains
numiters <- 15000
b0.BGWR.fixed.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
b1.BGWR.fixed.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
b2.BGWR.fixed.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
sigmasq.BGWR.fixed.shrink <- rep(NA,numiters)
### initial parameter values
curdeltasq <- 0.05   ## fixed amount of shrinkage in this version
cursigsq <- (summary(lm.temp.veg.water)$sigma)^2
curbeta <- beta.GWR.MLE
curpriormean <- rep(NA,numcoef)
for (iter in 1:numiters){
  s2 <- 0
  for (i in 1:num.nbd){
    ### calculation of V_i x delta in my notes
    for (k in 1:numcoef){
      curpriormean[k] <- V.GWR[i,]%*%curbeta[,k]
    }
    curR <- solve(XX.local[[i]] + XX.local[[i]]/curdeltasq)
    curbetamean <- curR%*%(XY.local[[i]]+XX.local[[i]]%*%curpriormean/curdeltasq)
    curbeta[i,] <- mvrnorm(1,mu=curbetamean,Sigma=cursigsq*curR)
    s2 <- s2 + (temperature.level.nbd[i]-curbeta[i,1]-curbeta[i,2]*vegetation.level.nbd[i]-curbeta[i,3]*dist.water.mean[i])^2
  }
  temp <- rgamma(1,shape=(num.nbd-2)/2,rate=s2/2)
  cursigsq <- 1/temp
  b0.BGWR.fixed.shrink[iter,] <- curbeta[,1]
  b1.BGWR.fixed.shrink[iter,] <- curbeta[,2]
  b2.BGWR.fixed.shrink[iter,] <- curbeta[,3]
  sigmasq.BGWR.fixed.shrink[iter] <- cursigsq
  print(iter)
}

## removing first 5000 iterations and retaining every 10th iteration after that  
postburn <- 5001:15000
thinnedindex <- seq(10,length(postburn),10)
postthin <- postburn[thinnedindex]

b0.BGWR.fixed.shrink.postmean <- rep(NA,num.nbd)
b1.BGWR.fixed.shrink.postmean <- rep(NA,num.nbd)
b2.BGWR.fixed.shrink.postmean <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  b0.BGWR.fixed.shrink.postmean[i] <- mean(b0.BGWR.fixed.shrink[postburn,i])
  b1.BGWR.fixed.shrink.postmean[i] <- mean(b1.BGWR.fixed.shrink[postburn,i])
  b2.BGWR.fixed.shrink.postmean[i] <- mean(b2.BGWR.fixed.shrink[postburn,i])
}


## storing calculated posterior means for different values of deltasq

b0.BGWR.postmean.fixed.shrink.5 <- b0.BGWR.fixed.shrink.postmean
b1.BGWR.postmean.fixed.shrink.5 <- b1.BGWR.fixed.shrink.postmean
b2.BGWR.postmean.fixed.shrink.5 <- b2.BGWR.fixed.shrink.postmean


b0.BGWR.postmean.fixed.shrink.05 <- b0.BGWR.fixed.shrink.postmean
b1.BGWR.postmean.fixed.shrink.05 <- b1.BGWR.fixed.shrink.postmean
b2.BGWR.postmean.fixed.shrink.05 <- b2.BGWR.fixed.shrink.postmean


#### Comparing shrinkage of vegetation coefficient estimates
#### MLE vs no shrinkage post mean vs post mean with different fixed shrinkage

plot.frame <- data.frame(groups = c(1:158,1:158,1:158,1:158), 
                         betas = c(beta.GWR.MLE[,2],
                                   b1.BGWR.postmean,
                                   b1.BGWR.postmean.fixed.shrink.5,
                                   b1.BGWR.postmean.fixed.shrink.05), 
                         type = c(rep("MLE",158),rep("No Shrink",158),
                                  rep("Shrink = 5",158),rep("Shrink = 0.05",158)))
p <- ggplot(plot.frame,aes(x = groups, y = betas, color = type))
p <- p + geom_point(size=2)
p <- p + geom_hline(yintercept=0,color="black")
p <- p + labs(title="Fixed Shrinkage of Nbd-Specific Vegetation Coefs")
p <- p + theme(legend.title=element_blank()) 
p

  
#####################################################################
#### Gibbs Sampling for Bayesian GWR with varying shrinkage      ####
####  i.e. shrinkage parameter deltasq also sampled              ####
#####################################################################

### setting up chains
numiters <- 15000
b0.BGWR.varying.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
b1.BGWR.varying.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
b2.BGWR.varying.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
sigmasq.BGWR.varying.shrink <- rep(NA,numiters)
deltasq.BGWR.varying.shrink <- rep(NA,numiters)
### initial parameter values
curdeltasq <- 1   
cursigsq <- (summary(lm.temp.veg.water)$sigma)^2
curbeta <- beta.GWR.MLE
curpriormean <- rep(NA,numcoef)
for (iter in 1:numiters){
  s2 <- 0
  d2 <- 0
  for (i in 1:num.nbd){
    ### calculation of V_i x gamma in my notes
    for (k in 1:numcoef){
      curpriormean[k] <- V.GWR[i,]%*%curbeta[,k]
    }
    curR <- solve(XX.local[[i]] + XX.local[[i]]/curdeltasq)
    curbetamean <- curR%*%(XY.local[[i]]+XX.local[[i]]%*%curpriormean/curdeltasq)
    curbeta[i,] <- mvrnorm(1,mu=curbetamean,Sigma=cursigsq*curR)
    s2 <- s2 + (temperature.level.nbd[i]-curbeta[i,1]-curbeta[i,2]*vegetation.level.nbd[i]-curbeta[i,3]*dist.water.mean[i])^2
    d2 <- d2 + t(curbeta[i,]-curpriormean)%*%XX.local[[i]]%*%(curbeta[i,]-curpriormean)
    #d2 <- d2 + t(curbeta[i,]-curpriormean)%*%XXinv.local[[i]]%*%(curbeta[i,]-curpriormean)
    #print(c(iter,i))
  }
  temp <- rgamma(1,shape=(num.nbd-2)/2,rate=s2/2)
  cursigsq <- 1/temp
  temp <- rgamma(1,shape=(num.nbd*numcoef)/2,rate=(num.nbd/2 + d2/(cursigsq*2)))
  curdeltasq <- 1/temp
  b0.BGWR.varying.shrink[iter,] <- curbeta[,1]
  b1.BGWR.varying.shrink[iter,] <- curbeta[,2]
  b2.BGWR.varying.shrink[iter,] <- curbeta[,3]
  sigmasq.BGWR.varying.shrink[iter] <- cursigsq
  deltasq.BGWR.varying.shrink[iter] <- curdeltasq
  print(iter)
}


## removing first 5000 iterations and retaining every 10th iteration after that  
postburn <- 5001:15000
thinnedindex <- seq(10,length(postburn),10)
postthin <- postburn[thinnedindex]

summary(deltasq.BGWR.varying.shrink[postthin])

deltasq.BGWR.varying.shrink.interval <- quantile(deltasq.BGWR.varying.shrink[postthin],probs=c(0.025,0.975))
sigmasq.BGWR.varying.shrink.interval <- quantile(sigmasq.BGWR.varying.shrink[postthin],probs=c(0.025,0.975))

deltasq.BGWR.varying.shrink.postmean <- mean(deltasq.BGWR.varying.shrink[postthin])
sigmasq.BGWR.varying.shrink.postmean <- mean(sigmasq.BGWR.varying.shrink[postthin])

deltasq.BGWR.varying.shrink.postmean
deltasq.BGWR.varying.shrink.interval

> deltasq.BGWR.varying.shrink.postmean
[1] 1.017229
> deltasq.BGWR.varying.shrink.interval
2.5%     97.5% 
  0.7841185 1.3196108 

#### with updated and corrected sampler with Zellner-Siow prior,  we actually get much smaller deltasq values 
#### which implies more shrinkage than previous implmentation


sigmasq.BGWR.varying.shrink.postmean
sigmasq.BGWR.varying.shrink.interval

> sigmasq.BGWR.varying.shrink.postmean
[1] 0.7944897
> sigmasq.BGWR.varying.shrink.interval
2.5%     97.5% 
  0.5948651 1.0288595 

b0.BGWR.varying.shrink.intervals <- matrix(NA,nrow=num.nbd,ncol=2)
b1.BGWR.varying.shrink.intervals <- matrix(NA,nrow=num.nbd,ncol=2)
b2.BGWR.varying.shrink.intervals <- matrix(NA,nrow=num.nbd,ncol=2)
b0.BGWR.varying.shrink.postmean <- rep(NA,num.nbd)
b1.BGWR.varying.shrink.postmean <- rep(NA,num.nbd)
b2.BGWR.varying.shrink.postmean <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  b0.BGWR.varying.shrink.intervals[i,] <- quantile(b0.BGWR.varying.shrink[postburn,i],probs=c(0.025,0.975))
  b1.BGWR.varying.shrink.intervals[i,] <- quantile(b1.BGWR.varying.shrink[postburn,i],probs=c(0.025,0.975))
  b2.BGWR.varying.shrink.intervals[i,] <- quantile(b2.BGWR.varying.shrink[postburn,i],probs=c(0.025,0.975))
  b0.BGWR.varying.shrink.postmean[i] <- mean(b0.BGWR.varying.shrink[postburn,i])
  b1.BGWR.varying.shrink.postmean[i] <- mean(b1.BGWR.varying.shrink[postburn,i])
  b2.BGWR.varying.shrink.postmean[i] <- mean(b2.BGWR.varying.shrink[postburn,i])
}


#### Shrinkage plot comparing MLE vs. Bayesian posterior mean with estimated shrinkage

plot.frame <- data.frame(groups = c(1:158,1:158), 
                         betas = c(beta.GWR.MLE[,2],
                                   b1.BGWR.varying.shrink.postmean), 
                         type = c(rep("MLE",158),
                                  rep("Estimated Shrinkage",158)))
p.coef <- ggplot(plot.frame,aes(x = groups, y = betas, color = type))
p.coef <- p.coef + scale_colour_manual(values = c("MLE" = "black", "Estimated Shrinkage" = "red"))
p.coef <- p.coef + geom_point(size=2)
#p.coef <- p.coef + geom_hline(yintercept=0,color="black")
p.coef <- p.coef + labs(title="Shrinkage of Vegetation Coefficients")
p.coef <- p.coef + theme(legend.title=element_blank()) 
p.coef

pdf(file="plot.20260815.shrinkage.vegetation.coefs.pdf",width=6,height=4)  
p.coef
dev.off()

  
###############################################################################
#### Plots of Intervals from Estimated Shrinkage Model (+ MLE) for Paper  #####
###############################################################################

nbd.all <- 1:158
interval.frame.veg <- data.frame(NBD = nbd.all,
                                 MLE = model.GWR$SDF$vegetation.level.nbd,
                                 POSTMEAN = b1.BGWR.varying.shrink.postmean,
                                 LOWER = b1.BGWR.varying.shrink.intervals[,1],
                                 UPPER = b1.BGWR.varying.shrink.intervals[,2])
plot.min <- min(interval.frame.veg$LOWER)-1
plot.max <- max(interval.frame.veg$UPPER)+1
y.vec <- c(plot.min,plot.max,rep(0,156))

pdf(file="plot.20260815.posterior.intervals.vegetation.pdf",width=6,height=4)  
p.intervals.veg <- ggplot(data = interval.frame.veg, aes(x = NBD, y = y.vec)) 
p.intervals.veg <- p.intervals.veg  + geom_hline(yintercept=0,col="blue")
p.intervals.veg <- p.intervals.veg  + geom_segment(aes(x = NBD, y = LOWER, xend = NBD, yend = UPPER), 
                                                   color = "gray", size = 1)
p.intervals.veg <- p.intervals.veg  + geom_point(aes(x = NBD, y = POSTMEAN),color = "gray",size=2)
p.intervals.veg <- p.intervals.veg  + geom_point(aes(x = NBD, y = MLE),color = "black",size=2)
p.intervals.veg <- p.intervals.veg  + labs(title="Posterior Intervals: Vegetation Coefficient",
                                           y=NULL, x = NULL)
p.intervals.veg 
dev.off()

interval.frame.water <- data.frame(NBD = nbd.all,
                                   MLE = model.GWR$SDF$dist.water.mean,
                                   POSTMEAN = b2.BGWR.varying.shrink.postmean,
                                   LOWER = b2.BGWR.varying.shrink.intervals[,1],
                                   UPPER = b2.BGWR.varying.shrink.intervals[,2])
plot.min <- min(interval.frame.water$LOWER)-1
plot.max <- max(interval.frame.water$UPPER)+1
y.vec <- c(plot.min,plot.max,rep(0,156))

pdf(file="plot.20260815.posterior.intervals.water.pdf",width=6,height=4)  
p.intervals.water <- ggplot(data = interval.frame.water, aes(x = NBD, y = y.vec)) 
p.intervals.water <- p.intervals.water  + geom_hline(yintercept=0,col="blue")
p.intervals.water <- p.intervals.water  + geom_segment(aes(x = NBD, y = LOWER, xend = NBD, yend = UPPER), 
                                                   color = "gray", size = 1)
p.intervals.water <- p.intervals.water  + geom_point(aes(x = NBD, y = MLE),color = "gray",size=2)
p.intervals.water <- p.intervals.water  + geom_point(aes(x = NBD, y = POSTMEAN),color = "black",size=2)
p.intervals.water <- p.intervals.water  + labs(title="Posterior Intervals: Water Distance Coefficient",
                                           y=NULL, x = NULL)
p.intervals.water
dev.off()

########################################################
#### Intervals for Specific Extreme Neighborhoods  #####
########################################################

nbd.min.b1 <- which(model.GWR$SDF$vegetation.level.nbd==min(model.GWR$SDF$vegetation.level.nbd))
phillymap.merged$NAME[nbd.min.b1]
model.GWR$SDF$vegetation.level.nbd[nbd.min.b1]
b1.BGWR.varying.shrink.intervals[nbd.min.b1,]

> phillymap.merged$NAME[nbd.min.b1]
[1] "RICHMOND"
> model.GWR$SDF$vegetation.level.nbd[nbd.min.b1]
[1] -37.69733
> b1.BGWR.varying.shrink.intervals[nbd.min.b1,]
[1] -43.24238 -20.29733


nbd.max.b1 <- which(model.GWR$SDF$vegetation.level.nbd==max(model.GWR$SDF$vegetation.level.nbd))
phillymap.merged$NAME[nbd.max.b1]
model.GWR$SDF$vegetation.level.nbd[nbd.max.b1]
b1.BGWR.varying.shrink.intervals[nbd.max.b1,]

> phillymap.merged$NAME[nbd.max.b1]
[1] "GRADUATE_HOSPITAL"
> model.GWR$SDF$vegetation.level.nbd[nbd.max.b1]
[1] -6.769327
> b1.BGWR.varying.shrink.intervals[nbd.max.b1,]
[1] -15.715162  -3.825366

##############################################################################################
#### Updating Table of Spatial Model Comparisons with Bayesian Estimated Shrinkage Model  ####
##############################################################################################

slope.veg.shrink <- round(mean(b1.BGWR.varying.shrink.postmean),1)
min.slope.veg.shrink <- round(min(b1.BGWR.varying.shrink.postmean),1)
max.slope.veg.shrink <- round(max(b1.BGWR.varying.shrink.postmean),1)
slope.wat.shrink <- round(mean(b2.BGWR.varying.shrink.postmean),1)
min.slope.wat.shrink <- round(min(b2.BGWR.varying.shrink.postmean),1)
max.slope.wat.shrink <- round(max(b2.BGWR.varying.shrink.postmean),1)

slope.veg.shrink
min.slope.veg.shrink
max.slope.veg.shrink
slope.wat.shrink
min.slope.wat.shrink
max.slope.wat.shrink

pred.shrink <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  pred.shrink[i] <- b0.BGWR.varying.shrink.postmean[i] + 
    b1.BGWR.varying.shrink.postmean[i]*vegetation.level.nbd[i]+
    b2.BGWR.varying.shrink.postmean[i]*dist.water.mean[i]
}

resid.shrink <- temperature.level.nbd-pred.shrink
rmse.shrink <- round(sqrt(sum(resid.shrink^2)/length(resid.shrink)),2)

moranI.shrink <- round(as.numeric(moran(resid.shrink, phillymap.w, 
                                     length(phillymap.nb), Szero(phillymap.w))[1]),2)
moranI.Zstat.shrink <- round(as.numeric(moran.test(resid.shrink, 
                                                phillymap.w, 
                                                alternative="greater")$statistic),2)

rmse.shrink
moranI.shrink
moranI.Zstat.shrink

spatial.comparison <- data.frame(
  VEG.SLOPE = round(c(slope.veg.OLS,slope.veg.SEM,slope.veg.GWR,slope.veg.shrink),1),
  VEG.L = round(c(CI.1.veg.OLS,CI.1.veg.SEM,min.slope.veg.GWR,min.slope.veg.shrink),1),
  VEG.U = round(c(CI.2.veg.OLS,CI.2.veg.SEM,max.slope.veg.GWR,max.slope.veg.shrink),1),
  WAT.SLOPE = round(c(slope.water.OLS,slope.water.SEM,slope.water.GWR,slope.wat.shrink),2),
  WAT.L = round(c(CI.1.water.OLS,CI.1.water.SEM,min.slope.water.GWR,min.slope.wat.shrink),2),
  WAT.U = round(c(CI.2.water.OLS,CI.2.water.SEM,max.slope.water.GWR,max.slope.wat.shrink),2),
  RMSE = round(c(rmse.OLS,rmse.SEM,rmse.GWR,rmse.shrink),2),
  MORAN.I = round(c(moranI.OLS,moranI.SEM,moranI.GWR,moranI.shrink),2),
  MORAN.I.Z = round(c(moranI.Zstat.OLS,moranI.Zstat.SEM,moranI.Zstat.GWR,moranI.Zstat.shrink),1))

row.names(spatial.comparison)[1] <- "OLS"
row.names(spatial.comparison)[2] <- "SEM"
row.names(spatial.comparison)[3] <- "GWR"
row.names(spatial.comparison)[4] <- "GWR + Shrinkage"

spatial.comparison

> spatial.comparison
VEG.SLOPE VEG.L VEG.U WAT.SLOPE WAT.L WAT.U RMSE MORAN.I MORAN.I.Z
OLS                 -19.4 -21.2 -17.6      0.42  0.31  0.53 1.55    0.50      10.3
SEM                 -25.4 -27.2 -23.6      0.23  0.10  0.36 0.98    0.00       0.2
GWR                 -19.4 -37.7  -6.8      0.42 -0.34  1.70 0.66    0.15       3.2
GWR + Shrinkage     -21.8 -31.8  -9.7      0.30 -0.20  1.20 0.79    0.21       4.3
  

~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ~~~~~ CURRENT STOPPING POINT IN UPDATED CROSS-SECTIONAL ANALYSIS
~~~~~
  ~~~~~ GOALS OF THIS UPDATE: NOTES BELOW ON SPATIAL AND BAYESIAN LONGITUDINAL MODELING TO IMPLEMENT
~~~~~
~~~~~
  ~~~~~ LIST OF UPDATES FOR CROSS-SECTIONAL MODELING HERE
~~~~~   
~~~~~   
  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  CURRENT TODO: 
  
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  