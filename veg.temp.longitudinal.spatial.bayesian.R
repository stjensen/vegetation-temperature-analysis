#### 20260801: update of Longitudinal Modeling of Vegetation and Temperature 
#### with more Spatial and Bayesian modeling

<!-- 
#################################################
##### GGPLOT2 AND SPATIAL LIBRARIES         #####
#################################################
--> 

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
library(biscale)
library(cowplot)

<!--
########################################################
#### READING IN AND PLOTTING PHILLY NBD SHAPE FILE #####
########################################################
--> 
### Reading in directory with Philadelphia Neighborhood Shapefiles
phillymap <- st_read("data.20231031.Zach.Philly.Nbd.Shapefiles")   

g <- ggplot(phillymap,aes(label = MAPNAME)) 
g <- g + geom_sf()
g <- g + geom_sf_text(size=1.5)
g <- g + coord_sf(datum = NA)
g <- g + labs(title=NULL,x=NULL,y=NULL) 
g

num.nbd <- 158

<!--
#######################################################
##### READING IN VEGETATION AND TEMPERATURE DATA  #####
#######################################################
--> 

### Reading in vegetation datafile (created during previous vegetation trends analysis) 
### which is copy of all-land_Veg table provided by Zach on 20250425 
  
data.veg <- read.table("data.20240723.Zach.Landsat.Temp.and.Veg/data.ndvi.all.areas.csv",header=T,sep=",")
dim(data.veg)

> dim(data.veg)
[1] 158  29

### Reading in temperature datafile 
### which is copy of all-land_Temp table provided by Zach on 20250425 
### but with corrected values for 2018 and 2019 provided by Zach on 20250723

data.temp <- read.table("data.20250917.Zach.fixed.2018.2019.temperature.data/data.temp.all.areas.fixed.csv",header=T,sep=",")
dim(data.temp)

> dim(data.temp)
[1] 158  29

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


<!--
############################################################
##### FOCUS ON LANDSAT 8/9 PERIOD (2013 ONWARDS)       #####
##### AND ALSO HOLDOUT 2023 FOR PREDICTIVE EVALUATION  #####
############################################################
--> 

### There seems to be a jump in the full time series in the 2012-2014 period 
### when there was a change in satellites
##### 2011 and before is Landsat 5 
##### 2012 is missing, linear interpolation
##### 2013 is start date of the 2nd sensor (Landsat 8)
##### 2022 is start date of Landsat 9 but is functionally much closer to Landsat 8

### So until the Landsat 5/Landsat 8 standardization issues are worked out, 
### we  will just base my analysis on the Landsat 8/9 data (2013 onwards)

yearvec <- 1:10
year <- 2013:2022
num.year <- length(year)
names(data.veg[19:29])
names(data.temp[19:29])

vegetation <- as.matrix(data.veg[,19:28])
temperature <- as.matrix(data.temp[,19:28])
dim(vegetation)
dim(temperature)
num.year

> dim(vegetation)
[1] 158  10
> dim(temperature)
[1] 158  10
> num.year
[1] 10

#### 2023 held out as OOS evaluation year in this longitudinal analysis

vegetation.holdout.2023 <- as.matrix(data.veg[,29])
temperature.holdout.2023 <- as.matrix(data.temp[,29])

length(vegetation.holdout.2023)
length(temperature.holdout.2023)

> length(vegetation.holdout.2023)
[1] 158
> length(temperature.holdout.2023)
[1] 158

<!-- 
########################################################
##### Mean NDVI Level By Neighborhood              #####
########################################################
--> 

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

<!-- 
########################################################
##### Mean Temperature By Neighborhood             #####
########################################################
--> 
  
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

  
<!-- 
########################################################################
####  Longitudinal Model 1 (City-wide Linear Trend in Temperature)  ####
########################################################################
--> 

### Longitudinal Model 1: Temp_it = α + β x Year_t
### temperature averaged over nbds, just time as covariate, global coefficients only

Y.1 <- NULL
year.1 <- NULL

for (i in 1:158){
  Y.1 <- c(Y.1,t(t(temperature[i,])))
  year.1 <- c(year.1,1:num.year)	
}

model.1 <- lm(Y.1~year.1)
summary(model.1)

> summary(model.1)

Call:
  lm(formula = Y.1 ~ year.1)

Residuals:
  Min      1Q  Median      3Q     Max 
-18.227  -3.964  -0.129   4.117  15.003 

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept) 93.00133    0.30830 301.654  < 2e-16 ***
  year.1      -0.25587    0.04969  -5.149 2.94e-07 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 5.673 on 1578 degrees of freedom
Multiple R-squared:  0.01653,	Adjusted R-squared:  0.0159 
F-statistic: 26.52 on 1 and 1578 DF,  p-value: 2.941e-07


### predictions and residuals for model 1
Y.matrix.model1 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model1 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model1[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    pred.matrix.model1[curnbd,curyear] <- model.1$coefficients[1] + model.1$coefficients[2]*curyear
  }
}
resid.matrix.model1 <- Y.matrix.model1 - pred.matrix.model1

pred.out.model1 <- rep(model.1$coefficients[1] + model.1$coefficients[2]*11,num.nbd)
resid.out.model1 <- temperature.holdout.2023-pred.out.model1

### Visualizing City-Wide Trend in Temperature: 2013-2022 + 2023 HOLD OUT YEAR

temperature.level.by.year.plus.holdout <- c(temperature.level.by.year,
                                            mean(temperature.holdout.2023))
yearvec.plus.holdout <- c(yearvec,11)
labelvec <- c(rep("training",10),"holdout")
plot.frame <- data.frame(temperature = temperature.level.by.year.plus.holdout,
                         year = yearvec.plus.holdout, period=labelvec)
g.citywide <- ggplot(data = plot.frame, aes(x = year, y = temperature)) 
g.citywide <- g.citywide + geom_point(size=2,aes(colour=period))
g.citywide <- g.citywide + scale_color_manual(values = c("training" = "black", "holdout" = "red"))
#g.citywide <- g.citywide+ geom_smooth(method=lm,col="blue")
g.citywide <- g.citywide + geom_abline(intercept=model.1$coefficients[1],
                                      slope=model.1$coefficients[2],col="blue",linewidth=1.5)
g.citywide <- g.citywide + theme(legend.position = "none")
g.citywide <- g.citywide + labs(x="Year Index",
                                y="Temperature",
                                title="City-wide Average Temperature: 2013-2023")
g.citywide

pdf(file="plot.20260801.citywide.temperature.trend.pdf",width=6,height=4)  
g.citywide
dev.off()

  
<!--
#######################################################
##### READING IN WATER PROXIMITY DATA             #####
#######################################################
--> 
  
### Zach sent data containing four different distances to water for each Philly nbd
  
data.water <- read.table("data.20250724.Zach.distance.to.water.measures/Philly.All-land.dist.water.FEET.csv",header=T,sep=",")
dim(data.water)

data.water$NAME[50:60]
phillymap$NAME[50:60]

dist.water <- data.water$A_D_H20_mean
## Rescaling water distance to be in 1000 feet instead of feet

dist.water <- dist.water/1000

  
<!-- 
###################################################################################
#### Longitudinal Model 2                                                      ####
####  (Time Trend + Vegetation + Water Distance, Global coefficients only)     ####
###################################################################################
--> 

### time and vegetation and water as covariates, global coefficients only: 
### Temp_it = α + β_1 x Year_t + β_veg x Veg_it + β_wat x Water_i 

Y.2 <- NULL
veg.2 <- NULL
water.2 <- NULL
year.2 <- NULL
nbd.2 <- NULL

for (i in 1:158){
  Y.2 <- c(Y.2,t(t(temperature[i,])))
  veg.2 <- c(veg.2,t(t(vegetation[i,])))
  water.2 <- c(water.2,rep(dist.water[i],num.year))
  year.2 <- c(year.2,1:num.year)
  nbd.2 <- c(nbd.2,rep(paste("nbd",sprintf("%03d", i),sep=""),num.year))
}

model.2 <- lm(Y.2~veg.2+water.2+year.2)
summary(model.2)

> summary(model.2)

Call:
  lm(formula = Y.2 ~ veg.2 + water.2 + year.2)

Residuals:
  Min       1Q   Median       3Q      Max 
-10.8554  -3.8214  -0.1399   3.7334  13.8304 

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)  98.49922    0.50829 193.786  < 2e-16 ***
  veg.2       -18.89987    0.87433 -21.617  < 2e-16 ***
  water.2       0.41462    0.05222   7.940 3.82e-15 ***
  year.2       -0.26717    0.04064  -6.574 6.65e-11 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 4.64 on 1576 degrees of freedom
Multiple R-squared:  0.343,	Adjusted R-squared:  0.3417 
F-statistic: 274.2 on 3 and 1576 DF,  p-value: < 2.2e-16

#### Slope on vegetation is -18.9 and highly significant
###### Holding water distance and time constant,  
###### going from veg = 0 to veg = 1 is associated with a 18.9 deg drop 

#### Slope on water is 0.41 and highly significant
###### Holding vegetation and time constant, 
###### every 1000 ft further from water is associated with a 0.41 deg drop 

#### Slope on year is -0.27 and highly significant
###### Holding vegetation constant, going from year 1 to year 10 is associated 
###### with a 2.7 deg drop in summer temps

### in sample predictions and residuals for model 2
Y.matrix.model2 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model2 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model2[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.model2[curnbd,curyear] <- model.2$coefficients[1] + 
      model.2$coefficients[2]*curveg + 
      model.2$coefficients[3]*curwater + 
      model.2$coefficients[4]*curyear
  }
}
resid.matrix.model2 <- Y.matrix.model2 - pred.matrix.model2

pred.out.model2 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.model2[curnbd] <- model.2$coefficients[1] + 
    model.2$coefficients[2]*curveg + 
    model.2$coefficients[3]*curwater + 
    model.2$coefficients[4]*11
}
resid.out.model2 <- temperature.holdout.2023-pred.out.model2

  
<!-- 
#######################################################
#### Longitudinal Model 2 with added interactions  ####
#######################################################
--> 
  
model.2.int <- lm(Y.2~veg.2+water.2+year.2+veg.2*year.2)
summary(model.2.int)

lm(formula = Y.2 ~ veg.2 + water.2 + year.2 + veg.2 * year.2)

Residuals:
  Min       1Q   Median       3Q      Max 
-10.6980  -3.7792  -0.1674   3.6970  13.8412 

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)   99.13387    0.77306 128.236  < 2e-16 ***
  veg.2        -20.59227    1.78244 -11.553  < 2e-16 ***
  water.2        0.41468    0.05222   7.941 3.77e-15 ***
  year.2        -0.38155    0.11257  -3.389 0.000718 ***
  veg.2:year.2   0.30560    0.28048   1.090 0.276077    
---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1


model.2.int <- lm(Y.2~veg.2+water.2+year.2+veg.2*water.2)
summary(model.2.int)

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)   100.06900    0.67924 147.326  < 2e-16 ***
  veg.2         -23.03209    1.47589 -15.606  < 2e-16 ***
  water.2        -0.07233    0.14972  -0.483 0.629069    
year.2         -0.26535    0.04050  -6.551 7.71e-11 ***
  veg.2:water.2   1.41966    0.40927   3.469 0.000537 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 4.624 on 1575 degrees of freedom
Multiple R-squared:  0.348,	Adjusted R-squared:  0.3463 
F-statistic: 210.1 on 4 and 1575 DF,  p-value: < 2.2e-16

  
<!-- 
############################################################################
#### Longitudinal Model 3: nbd -Specific Linear Trends in Temperature   ####
####  as well as neighborhood-specific vegetation and water distance    ####
############################################################################
--> 
  
### time and vegetation and water as covariates
### separate (but fixed) time trends by nbd, global coefficient for vegetation 
### Temp_it = α + β_i x Year_t + β_veg x Veg_it + β_wat x Water_i
  
Y.3 <- NULL
veg.3 <- NULL
year.3 <- NULL
water.3 <- NULL
for (i in 1:158){
  Y.3 <- c(Y.3,t(t(temperature[i,])))
  veg.3 <- c(veg.3,t(t(vegetation[i,])))
  water.3 <- c(water.3,rep(dist.water[i],num.year))
  curmatrix <- matrix(0,nrow=num.year,ncol=158)
  curmatrix[,i] <- 1:num.year
  year.3 <- rbind(year.3,curmatrix)	
}

model.3 <- lm(Y.3~veg.3+water.3+year.3)
summary(model.3)$coef[1:3,]

> summary(model.3)$coef[1:3,]
Estimate Std. Error  t value     Pr(>|t|)
(Intercept)  96.3400426  0.9859310 97.71480 0.000000e+00
veg.3       -14.8200610  1.8945623 -7.82242 1.004815e-14
water.3       0.5841671  0.1131896  5.16096 2.805271e-07

### coefficients for model 3
beta.3.int <- model.3$coefficients[1]
beta.3.veg <- model.3$coefficients[2]
beta.3.water <- model.3$coefficients[3]
beta.3.nbd <- model.3$coefficients[4:161]

### in sample predictions and residuals for model 3
Y.matrix.model3 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model3 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model3[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.model3[curnbd,curyear] <- beta.3.int + beta.3.veg*curveg + 
      beta.3.water*curwater + 
      beta.3.nbd[curnbd]*curyear 
  }
}
resid.matrix.model3 <- Y.matrix.model3 - pred.matrix.model3    

pred.out.model3 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.model3[curnbd] <- beta.3.int + beta.3.veg*curveg + 
    beta.3.water*curwater + beta.3.nbd[curnbd]*11
}
resid.out.model3 <- temperature.holdout.2023-pred.out.model3

<!-- 
#################################################################
#### Longitudinal Model 4 = Model 3 with added interaction   ####
#################################################################
--> 
  
model.4 <- lm(Y.3~veg.3+water.3+veg.3*water.3+year.3)
summary(model.4)$coef[c(1:3,162),]

> summary(model.4)$coef[c(1:3,162),]
Estimate Std. Error    t value     Pr(>|t|)
(Intercept)    98.7467605  1.4005363 70.5063893 0.000000e+00
veg.3         -21.0669711  3.2039813 -6.5752479 6.809566e-11
water.3        -0.1583467  0.3275065 -0.4834918 6.288212e-01
veg.3:water.3   2.1385296  0.8853367  2.4154987 1.583944e-02

#### Interaction term is significant but at cost of insignificant water main effect

### coefficients for model 4
beta.4.int <- model.4$coefficients[1]
beta.4.veg <- model.4$coefficients[2]
beta.4.water <- model.4$coefficients[3]
beta.4.nbd <- model.4$coefficients[4:161]
beta.4.veg.water <- model.4$coefficients[162]

### in sample predictions and residuals for model 4
Y.matrix.model4 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model4 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model4[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.model4[curnbd,curyear] <- beta.4.int + beta.4.veg*curveg + 
      beta.4.water*curwater + beta.4.veg.water*curveg*curwater + 
      beta.4.nbd[curnbd]*curyear 
  }
}
resid.matrix.model4 <- Y.matrix.model4 - pred.matrix.model4  

pred.out.model4 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.model4[curnbd] <- beta.4.int + beta.4.veg*curveg + 
    beta.4.water*curwater + beta.4.veg.water*curveg*curwater +
    beta.4.nbd[curnbd]*11
}
resid.out.model4 <- temperature.holdout.2023-pred.out.model4

  
##########################################################################
#### Longitudinal Model Comparisons                                   ####
##########################################################################

#### Include interaction in model evaluation comparisons below 
#### but will not include that row in table for paper
  
RMSE.in <- rep(NA,4)
RMSE.out <- rep(NA,4)
numcoef <- rep(NA,4)
coef.veg <- rep(NA,4)
resid.in.I <- rep(NA,4)
resid.out.I <- rep(NA,4)

numcoef[1] <- length(model.1$coefficients)
RMSE.in[1] <- round(sqrt(sum(resid.matrix.model1^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out[1] <- round(sqrt(sum(resid.out.model1^2)/num.nbd),2)    

numcoef[2] <- length(model.2$coefficients)
coef.veg[2] <- round(model.2$coefficients[2],2)
RMSE.in[2] <- round(sqrt(sum(resid.matrix.model2^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out[2] <- round(sqrt(sum(resid.out.model2^2)/num.nbd),2)    

numcoef[3] <- length(model.3$coefficients)
coef.veg[3] <- round(beta.3.veg,2)
RMSE.in[3] <- round(sqrt(sum(resid.matrix.model3^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out[3] <- round(sqrt(sum(resid.out.model3^2)/num.nbd),2)    

numcoef[4] <- length(model.4$coefficients)
coef.veg[4] <- round(beta.4.veg,2)
RMSE.in[4] <- round(sqrt(sum(resid.matrix.model4^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out[4] <- round(sqrt(sum(resid.out.model4^2)/num.nbd),2)    


### In and Out of sample Morans I Calculations
resid.matrix.model1.ave <- apply(resid.matrix.model1,1,mean,na.rm=T)
resid.matrix.model2.ave <- apply(resid.matrix.model2,1,mean,na.rm=T)
resid.matrix.model3.ave <- apply(resid.matrix.model3,1,mean,na.rm=T)
resid.matrix.model4.ave <- apply(resid.matrix.model4,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.1 = resid.matrix.model1.ave,
                         RESID.in.2 = resid.matrix.model2.ave,
                         RESID.in.3 = resid.matrix.model3.ave,
                         RESID.in.4 = resid.matrix.model4.ave,
                         RESID.out.1 = resid.out.model1,
                         RESID.out.2 = resid.out.model2,
                         RESID.out.3 = resid.out.model3, 
                         RESID.out.4 = resid.out.model4)
phillymap.resid <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))
phillymap.nb <- poly2nb(phillymap.resid, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I[1] <- round(moran(phillymap.resid$RESID.in.1, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I[1] <- round(moran(phillymap.resid$RESID.out.1, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.in.I[2] <- round(moran(phillymap.resid$RESID.in.2, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I[2] <- round(moran(phillymap.resid$RESID.out.2, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.in.I[3] <- round(moran(phillymap.resid$RESID.in.3, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I[3] <- round(moran(phillymap.resid$RESID.out.3, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.in.I[4] <- round(moran(phillymap.resid$RESID.in.4, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I[4] <- round(moran(phillymap.resid$RESID.out.4, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)


model.names <- c("Global Time Trend","Vegetation, Water, Global Time Trend",
                 "Vegetation, Water, Nbd Time Trends","Vegetation, Water, Interaction, Nbd Time Trends") 

longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = coef.veg,row.names=model.names)
longitudinal.model.comparisons

> longitudinal.model.comparisons
                                                RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                  5.67     4.18 0.60  0.55       2     NA
Vegetation, Water, Global Time Trend               4.63     2.74 0.49  0.60       4 -18.90
Vegetation, Water, Nbd Time Trends                 4.44     2.53 0.47  0.71     161 -14.82
Vegetation, Water, Interaction, Nbd Time Trends    4.43     2.56 0.51  0.71     162 -21.07

### Will focus on model 3 for remainder of this analysis since interaction not worth messing up interpretations 
  
  
############################################################################
#### Longitudinal Model 5: Nbd-Specific GWR slopes on Time Trend        ####
####  and Nbd-Specific GWR slopes on vegetation and water distance      ####
############################################################################

### time and vegetation and water as covariates
### nbd-specific slopes estimated by Geographically Weighted Regression
### Temp_it = α_i + β_i x Year_t + β_i x Veg_it + β_i x Water_i
  
data.GWR <- as(phillymap.merged, "Spatial")
nbd.coordinates <- coordinates(data.GWR)

Y.5 <- NULL
veg.5 <- NULL
water.5 <- NULL
year.5 <- NULL
nbd.5 <- NULL
coordinates.5 <- NULL
for (i in 1:158){
  Y.5 <- c(Y.5,t(t(temperature[i,])))
  veg.5 <- c(veg.5,t(t(vegetation[i,])))
  water.5 <- c(water.5,rep(dist.water[i],num.year))
  year.5 <- c(year.5,1:num.year)
  nbd.5 <- c(nbd.5,rep(i,num.year))
  temp <- NULL
  for (j in 1:num.year){
    temp <- rbind(temp,nbd.coordinates[i,])
  }
  coordinates.5 <- rbind(coordinates.5,temp)
}
nbd.5 <- as.factor(nbd.5)

#### GWR MODEL FITTING

bandwidth.model.5 <- gwr.sel(Y.5~veg.5+year.5, 
                             coords=coordinates.5, gweight=gwr.Gauss, 
                             longlat = T, verbose=FALSE)  
bandwidth.model.5

> bandwidth.model.5
[1] 8748.171

model.5.GWR <- gwr(Y.5~veg.5+water.5+year.5,
                   coords=coordinates.5, 
                   bandwidth=bandwidth.model.5, gweight=gwr.Gauss, 
                   hatmatrix=TRUE)  

model.5.GWR

> model.5.GWR
Call:
  gwr(formula = Y.5 ~ veg.5 + water.5 + year.5, coords = coordinates.5, 
      bandwidth = bandwidth.model.5, gweight = gwr.Gauss, hatmatrix = TRUE)
Kernel function: gwr.Gauss 
Fixed bandwidth: 8748.171 
Summary of GWR coefficient estimates at data points:
  Min.    1st Qu.     Median    3rd Qu.       Max.   Global
X.Intercept.  94.527384  95.976755  99.091957 101.459016 103.982886  98.4992
veg.5        -26.926503 -24.482429 -19.614718 -12.709575  -9.307279 -18.8999
water.5       -0.095708   0.312011   0.446879   0.526840   0.652397   0.4146
year.5        -0.433763  -0.345748  -0.235588  -0.188995  -0.135483  -0.2672
Number of data points: 1580 
Effective number of parameters (residual: 2traceS - traceSS): 47.8658 
Effective degrees of freedom (residual: 2traceS - traceSS): 1532.134 
Sigma (residual: 2traceS - traceSS): 4.551537 
Effective number of parameters (model: traceS): 34.4228 
Effective degrees of freedom (model: traceS): 1545.577 
Sigma (model: traceS): 4.5317 
Sigma (ML): 4.482063 
AICc (GWR p. 61, eq 2.33; p. 96, eq. 4.21): 9296.627 
AIC (GWR p. 96, eq. 4.22): 9258.532 
Residual sum of squares: 31740.44 
Quasi-global R2: 0.3853062 


### GWR longitudinal model estimated coefficients  

model5.int.coefs <- unique(model.5.GWR$SDF$"(Intercept)")
model5.veg.coefs <- unique(model.5.GWR$SDF$veg.5)
model5.water.coefs <- unique(model.5.GWR$SDF$water.5)
model5.year.coefs <- unique(model.5.GWR$SDF$year.5)

  
### GWR longitudinal model predictions and residuals
Y.matrix.model5 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model5 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model5[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.model5[curnbd,curyear] <- model5.int.coefs[curnbd] + 
      model5.veg.coefs[curnbd]*curveg + 
      model5.water.coefs[curnbd]*curwater + 
      model5.year.coefs[curnbd]*curyear 
  }
}
resid.matrix.model5 <- Y.matrix.model5 - pred.matrix.model5    

pred.out.model5 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.model5[curnbd] <- model5.int.coefs[curnbd] + 
    model5.veg.coefs[curnbd]*curveg + 
    model5.water.coefs[curnbd]*curwater + 
    model5.year.coefs[curnbd]*11
}
resid.out.model5 <- temperature.holdout.2023-pred.out.model5

### adding GWR model into longitudinal comparisons
RMSE.in <- c(RMSE.in,NA)
RMSE.out <- c(RMSE.out,NA)
resid.in.I <- c(resid.in.I,NA)
resid.out.I <- c(resid.out.I,NA)
numcoef <- c(numcoef,NA) 
coef.veg <- c(coef.veg,NA) 

RMSE.in[5] <- round(sqrt(sum(resid.matrix.model5^2,na.rm=T)/(num.year*num.nbd)),2)
numcoef[5] <- 4*num.nbd
coef.veg[5] <- round(model.5.GWR$lm$coefficients[2],2)
RMSE.out[5] <- round(sqrt(sum(resid.out.model5^2)/num.nbd),2)    

### In and out sample Morans I for Model 5
resid.matrix.model5.ave <- apply(resid.matrix.model5,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.5 = resid.matrix.model5.ave,
                         RESID.out.5 = resid.out.model5)
phillymap.resid <- left_join(phillymap.resid, temp.frame, by = c("IDR_ID" = "ID"))
phillymap.nb <- poly2nb(phillymap.resid, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I[5] <- round(moran(phillymap.resid$RESID.in.5, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I[5] <- round(moran(phillymap.resid$RESID.out.5, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)



model.names <- c("Global Time Trend",
                 "Vegetation, Water, Global Time Trend",
                 "Vegetation, Water, nbd-specific Time Trends",
                 "  + Vegetation-Water Interaction ",
                 "GWR nbd-specific Vegetation, Water, Time Trends") 

longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = coef.veg,row.names=model.names)
longitudinal.model.comparisons

    
> longitudinal.model.comparisons
RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                  5.67     4.18 0.60  0.55       2     NA
Vegetation, Water, Global Time Trend               4.63     2.74 0.49  0.60       4 -18.90
Vegetation, Water, nbd-specific Time Trends        4.44     2.53 0.47  0.71     161 -14.82
+ Vegetation-Water Interaction                   4.43     2.56 0.51  0.71     162 -21.07
GWR nbd-specific Vegetation, Water, Time Trends    4.48     2.59 0.19  0.62     632 -18.90

#### GWR regression (model 5) has higher RMSE.in and RMSE.out compared to model 3 with global parameters for vegetation and water. 
  
#### GWR regression also has 4 x as many parameters to estimate
  
#### GWR regression does have much lower moran's I of in-sample residuals but similar moran's I 
#### to other models on out of sample residuals
  


  
<!-- 
####################################################################################
####  Examining Residuals from Primary Model 3 and GWR Model 5                  ####
####################################################################################
--> 
  
##########################################################################
####  Examining Residuals from Model 3                                ####
##########################################################################

####  Map now using new color gradient with white midpoint    

g.resid.3 <- ggplot(phillymap.resid)
g.resid.3 <- g.resid.3 + geom_sf(aes(fill = RESID.in.3), color = NA)
g.resid.3 <- g.resid.3 + scale_fill_gradient2(
  low = "blue",      # Color for low values (e.g., negative)
  mid = "white",     # Color for the midpoint (at 0)
  high = "red",      # Color for high values (e.g., positive)
  midpoint = 0)      # Explicitly set the change point to 0
g.resid.3 <- g.resid.3 + labs(title=NULL) 
g.resid.3 <- g.resid.3 + theme(legend.title = element_blank())
g.resid.3

pdf(file="plot.20260801.residuals.map.model.3.pdf")  
g.resid.3
dev.off()

#### largest positive model 3 residuals  
temp <- order(phillymap.resid$RESID.in.3, decreasing=T)
phillymap.resid.sorted <- phillymap.resid[temp,]
resid.model.3.largest.positive <- data.frame(
  IDR_ID = phillymap.resid.sorted$IDR_ID[1:10],
  NAME = phillymap.resid.sorted$NAME[1:10],
  RESID.MODEL3 = round(phillymap.resid.sorted$RESID.in.3[1:10],3))
resid.model.3.largest.positive

> resid.model.3.largest.positive
IDR_ID                 NAME RESID.MODEL3
1     119          COBBS_CREEK        0.914
2     136           HADDINGTON        0.860
3     125 SOUTHWEST_SCHUYLKILL        0.819
4      70          FELTONVILLE        0.813
5      37        CRESCENTVILLE        0.807
6      75           HARROWGATE        0.794
7      74         JUNIATA_PARK        0.732
8      41            FRANKFORD        0.722
9     137         CARROLL_PARK        0.710
10      8                OLNEY        0.698

#### largest negative model 3 residuals  
temp <- order(phillymap.resid$RESID.in.3, decreasing=F)
phillymap.resid.sorted <- phillymap.resid[temp,]
resid.model.3.largest.negative <- data.frame(
  IDR_ID = phillymap.resid.sorted$IDR_ID[1:10],
  NAME = phillymap.resid.sorted$NAME[1:10],
  RESID.MODEL3 = round(phillymap.resid.sorted$RESID.in.3[1:10],3))
resid.model.3.largest.negative

> resid.model.3.largest.negative
IDR_ID              NAME RESID.MODEL3
1      13  WISSAHICKON_PARK       -1.304
2      46  UPPER_ROXBOROUGH       -1.029
3     146         WEST_PARK       -0.957
4      50 WISSAHICKON_HILLS       -0.898
5     144         EAST_PARK       -0.863
6       9    PENNYPACK_PARK       -0.809
7      11   MOUNT_AIRY_WEST       -0.771
8      95 WASHINGTON_SQUARE       -0.706
9      45           ANDORRA       -0.679
10    100       RITTENHOUSE       -0.672

####  Most negative residuals even more dominated by large and small parks

##########################################################################
####  Examining Residuals from GWR Model 5                           ####
##########################################################################

####  Map now using new color gradient with white midpoint    


g.resid.5 <- ggplot(phillymap.resid)
g.resid.5 <- g.resid.5 + geom_sf(aes(fill = RESID.in.5), color = NA)
g.resid.5 <- g.resid.5 + scale_fill_gradient2(
  low = "blue",      # Color for low values (e.g., negative)
  mid = "white",     # Color for the midpoint (at 0)
  high = "red",      # Color for high values (e.g., positive)
  midpoint = 0)      # Explicitly set the change point to 0
g.resid.5 <- g.resid.5 + labs(title=NULL) 
g.resid.5 <- g.resid.5 + theme(legend.title = element_blank())
g.resid.5

pdf(file="plot.20260801.residuals.map.model.5.pdf")  
g.resid.5
dev.off()

### Similar clusters of most positive residuals in West Philly, less so in North Central

### For negative residuals, large parks along Schuylkill and Wissahickon stand out less, 
### with port Richmond standing out more


<!-- 
####################################################################################
####  Next Section of Longitudinal Analysis: NEW SECTION ON                     ####
####  Spatial and Bayesian Longitudinal Modeling                                ####
####################################################################################
--> 
 
  
############################################################################
#### Longitudinal Model 6: SEM version of Model 3 that has              ####
#### Nbd-Specific Time Trends but global vegetation and water distance  ####
############################################################################

### time and vegetation and water as covariates
### Nbd-Specific Time Trends but global vegetation and water distance
### Temp_it = α_i + β_i x Year_t + β_veg x Veg_it + β_water x Water_i

### These two lm models are equivalent
model.3 <- lm(Y.3~veg.3+water.3+year.3)
summary(model.3)

model.6.lm <- lm(Y.2~year.2:nbd.2+veg.2+water.2)
summary(model.6.lm)

### for SEM package,  weights have to be same dimension as data

weight.matrix.158 <- listw2mat(phillymap.w)
weight.matrix.1580 <- NULL
for (i in 1:num.nbd){
  currow <- NULL
  for (j in 1:num.nbd){
    curmat <- matrix(weight.matrix.158[i,j],nrow=num.year,ncol=num.year)
    currow <- cbind(currow,curmat)
  }
  weight.matrix.1580 <- rbind(weight.matrix.1580,currow)
}

dim(weight.matrix.158)
dim(weight.matrix.1580)
sum(weight.matrix.158 != 0)/(158*158)
sum(weight.matrix.1580 != 0)/(1580*1580)

> dim(weight.matrix.158)
[1] 158 158
> dim(weight.matrix.1580)
[1] 1580 1580
> sum(weight.matrix.158 != 0)/(158*158)
[1] 0.03428938
> sum(weight.matrix.1580 != 0)/(1580*1580)
[1] 0.03428938

listw.1580 <- mat2listw(weight.matrix.1580, style = "W", zero.policy = TRUE)

model.6 <- errorsarlm(Y.2~year.2:nbd.2+veg.2+water.2, 
                      listw = listw.1580, zero.policy = TRUE)

summary(model.6)$coefficients[1:3]
summary(model.6)

Lambda: 0.48695, LR test value: 3.6988, p-value: 0.054452
Asymptotic standard error: 0.091098
z-value: 5.3453, p-value: 9.0281e-08
Wald statistic: 28.572, p-value: 9.0281e-08

Log likelihood: -4593.977 for error model
ML residual variance (sigma squared): 19.534, (sigma: 4.4198)
Number of observations: 1580 
Number of parameters estimated: 163 
AIC: 9514, (AIC for lm: 9515.7)

### coefficients for model 6
beta.6.int <- model.6$coefficients[1]
beta.6.veg <- model.6$coefficients[2]
beta.6.water <- model.6$coefficients[3]
beta.6.nbd <- model.6$coefficients[4:161]

model3.vs.model6.global <- data.frame(model.3 = c(beta.3.int,beta.3.veg,beta.3.water), 
                                      model.6 = c(beta.6.int,beta.6.veg,beta.6.water))

model3.vs.model6.global

> model3.vs.model6.global
model.3     model.6
(Intercept)  96.3400426  96.2371078
veg.3       -14.8200610 -14.4585844
water.3       0.5841671   0.5789945

### scatterplot comparing model 3 vs model 6 nbd specific time slopes
plot(beta.3.nbd,beta.6.nbd)
abline(a=0,b=1)

### comparing significant of model 3 vs model 6 nbd specific time slopes

b <- my_errorsarlm_object$coefficients
Get the standard errors: 
se <- my_errorsarlm_object$rest.se
Compute z-values and p-values:
z <- b / sep <- 2 * (1 - pnorm(abs(z)))

beta.6.nbd <- summary(model.6)$Coef[4:161,1]
beta.6.pos <- rep(F,158)
beta.6.pos[beta.6.nbd > 0] <- T 
beta.6.pvalue <- summary(model.6)$Coef[4:161,4]
beta.6.sig <- rep(F,158)
beta.6.sig[beta.6.pvalue < 0.05] <- T
table(beta.6.pos,beta.6.sig)

> table(beta.6.pos,beta.6.sig)
beta.6.sig
beta.6.pos FALSE TRUE
FALSE   115   26
TRUE     17    0

> table(beta.3.pos,beta.3.sig)
beta.3.sig
beta.3.pos FALSE TRUE
FALSE   106   30
TRUE     22    0

### in sample predictions and residuals for model 6
Y.matrix.model6 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model6 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model6[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.model6[curnbd,curyear] <- beta.6.int + beta.6.veg*curveg + 
      beta.6.water*curwater + 
      beta.6.nbd[curnbd]*curyear 
  }
}
resid.matrix.model6 <- Y.matrix.model6 - pred.matrix.model6    

pred.out.model6 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.model6[curnbd] <- beta.6.int + beta.6.veg*curveg + 
    beta.6.water*curwater + beta.6.nbd[curnbd]*11
}
resid.out.model6 <- temperature.holdout.2023-pred.out.model6


numcoef <- c(numcoef[1:4],length(model.6$coefficients)+1,numcoef[5])
coef.veg <- c(coef.veg[1:4],round(beta.6.veg,2),coef.veg[5])
  
RMSE.in.model6 <- round(sqrt(sum(resid.matrix.model6^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out.model6 <- round(sqrt(sum(resid.out.model6^2)/num.nbd),2)    

RMSE.in.model6 
RMSE.out.model6

RMSE.in <- c(RMSE.in[1:4],RMSE.in.model6,RMSE.in[5])
RMSE.out <- c(RMSE.out[1:4],RMSE.out.model6,RMSE.out[5])

### In and Out of sample Morans I Calculations
resid.matrix.model6.ave <- apply(resid.matrix.model6,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.6 = resid.matrix.model6.ave,
                         RESID.out.6 = resid.out.model6)
temp.resid <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))
temp.nb <- poly2nb(phillymap.resid, queen=TRUE)
temp.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I.model6 <- round(moran(temp.resid$RESID.in.6, temp.w, 
                                 length(temp.nb), Szero(temp.w))$I[1],2)
resid.out.I.model6 <- round(moran(temp.resid$RESID.out.6, temp.w, 
                                  length(temp.nb), Szero(temp.w))$I[1],2)
resid.in.I.model6
resid.out.I.model6

resid.in.I <- c(resid.in.I[1:4],resid.in.I.model6,resid.in.I[5])
resid.out.I <- c(resid.out.I[1:4],resid.out.I.model6,resid.out.I[5])


model.names <- c("Global Time Trend",
                   "Global Vegetation, Water, Time Trend",
                   "Global Vegetation, Water; Nbd-specific Time Trends",
                 "    + Vegetation-Water Interaction ",
                 "    SEM version",
                 "GWR nbd-specific Vegetation, Water, Time Trends") 

longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = coef.veg,row.names=model.names)
longitudinal.model.comparisons

> longitudinal.model.comparisons
                                                  RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                     5.67     4.18 0.60  0.55       2     NA
Global Vegetation, Water, Time Trend                  4.63     2.74 0.49  0.60       4 -18.90
Global Vegetation, Water; Nbd-specific Time Trends    4.44     2.53 0.47  0.71     161 -14.82
+ Vegetation-Water Interaction                        4.43     2.56 0.51  0.71     162 -21.07
SEM version                                           4.46     2.50 0.78  0.70     162 -14.46
GWR nbd-specific Vegetation, Water, Time Trends       4.48     2.59 0.19  0.62     632 -18.90


##################################################################################
#### Longitudinal Model 7: restricting GWR model (model 5) to have            ####
#### global water coefficient, still nbd-specific time trends and vegetation  ####
##################################################################################

### Longitudinal Model 7 (Nbd-Specific GWR slopes on Time Trend and vegetation but global coef on water distance)
### - time and vegetation and water as covariates
### Temp_it = α_i + β_i x Year_t + β_i x Veg_it + β_water x Water_i
### - nbd-specific slopes estimated by Geographically Weighted Regression

### same as before: 
### data.GWR <- as(phillymap.merged, "Spatial")
### nbd.coordinates <- coordinates(data.GWR)


### Similar data specification as model 5 but will be residualizing out water covariate
### based on estimated water coefficient from model 3
###    - water was already not involved as covariate in GWR bandwidth specification
  
Y.7 <- NULL
veg.7 <- NULL
year.7 <- NULL
nbd.7 <- NULL
coordinates.7 <- NULL
for (i in 1:158){
  curY <- as.vector(temperature[i,])
  curY.water.offset <- curY-beta.3.water*dist.water[i]
  Y.7 <- c(Y.7,curY.water.offset)
  veg.7 <- c(veg.7,as.vector(vegetation[i,]))
  year.7 <- c(year.7,1:num.year)
  nbd.7 <- c(nbd.7,rep(i,num.year))
  temp <- NULL
  for (j in 1:num.year){
    temp <- rbind(temp,nbd.coordinates[i,])
  }
  coordinates.7 <- rbind(coordinates.7,temp)
}
nbd.7 <- as.factor(nbd.7)

## veg, nbd and year vectors should be same as model 5
plot(veg.5,veg.7)


#### Previous GWR bandwidth calculation already did not involve water distance

#bandwidth.model.5 <- gwr.sel(Y.5~veg.5+year.5, 
#                             coords=coordinates.5, gweight=gwr.Gauss, 
#                             longlat = T, verbose=FALSE)  
bandwidth.model.5

> bandwidth.model.5
[1] 8748.171

model.7.GWR <- gwr(Y.7~veg.7+year.7,
                   coords=coordinates.7, 
                   bandwidth=bandwidth.model.5, gweight=gwr.Gauss, 
                   hatmatrix=TRUE)  

model.7.GWR

> model.7.GWR
Call:
  gwr(formula = Y.7 ~ veg.7 + year.5, coords = coordinates.7, bandwidth = bandwidth.model.5, 
      gweight = gwr.Gauss, hatmatrix = TRUE)
Kernel function: gwr.Gauss 
Fixed bandwidth: 8748.171 
Summary of GWR coefficient estimates at data points:
  Min.   1st Qu.    Median   3rd Qu.      Max.   Global
X.Intercept.  94.33232  95.64211  97.86401  99.18236 103.52786  97.4498
veg.7        -26.10955 -21.39072 -18.06159 -12.05373  -8.54890 -17.7935
year.7        -0.43248  -0.34551  -0.23470  -0.18874  -0.13548  -0.2665
Number of data points: 1580 
Effective number of parameters (residual: 2traceS - traceSS): 38.95847 
Effective degrees of freedom (residual: 2traceS - traceSS): 1541.042 
Sigma (residual: 2traceS - traceSS): 4.562354 
Effective number of parameters (model: traceS): 27.58974 
Effective degrees of freedom (model: traceS): 1552.41 
Sigma (model: traceS): 4.545618 
Sigma (ML): 4.505755 
AICc (GWR p. 61, eq 2.33; p. 96, eq. 4.21): 9299.04 
AIC (GWR p. 96, eq. 4.22): 9268.359 
Residual sum of squares: 32076.89 
Quasi-global R2: 0.2953133 

### Estimated coefficients from GWR longitudinal model with global water 

model7.int.coefs <- unique(model.7.GWR$SDF$"(Intercept)")
model7.veg.coefs <- unique(model.7.GWR$SDF$veg.7)
model7.year.coefs <- unique(model.7.GWR$SDF$year.7)

numcoef.model7 <- 3*num.nbd+1
coef.veg.model7 <- round(model.7.GWR$lm$coefficients[2],2)

### GWR longitudinal model predictions and residuals
Y.matrix.model7 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model7 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model7[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwateroffset <- beta.3.water*dist.water[curnbd]
    pred.matrix.model7[curnbd,curyear] <- curwateroffset + model7.int.coefs[curnbd] + 
      model7.veg.coefs[curnbd]*curveg + 
      model7.year.coefs[curnbd]*curyear 
  }
}
resid.matrix.model7 <- Y.matrix.model7 - pred.matrix.model7    

RMSE.in.model7 <- round(sqrt(sum(resid.matrix.model7^2,na.rm=T)/(num.year*num.nbd)),2)


pred.out.model7 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  curwateroffset <- beta.3.water*dist.water[curnbd]
  pred.out.model7[curnbd] <- curwateroffset + model7.int.coefs[curnbd] + 
    model7.veg.coefs[curnbd]*curveg + 
    model7.year.coefs[curnbd]*11
}
resid.out.model7 <- temperature.holdout.2023-pred.out.model7

RMSE.out.model7 <- round(sqrt(sum(resid.out.model7^2)/num.nbd),2)    

### In and out sample Morans I for Model 7
resid.matrix.model7.ave <- apply(resid.matrix.model7,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.7 = resid.matrix.model7.ave,
                         RESID.out.7 = resid.out.model7)
phillymap.resid <- left_join(phillymap.resid, temp.frame, by = c("IDR_ID" = "ID"))
phillymap.nb <- poly2nb(phillymap.resid, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I.model7 <- round(moran(phillymap.resid$RESID.in.7, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I.model7 <- round(moran(phillymap.resid$RESID.out.7, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)

RMSE.in <- c(RMSE.in,RMSE.in.model7)
RMSE.out <- c(RMSE.out,RMSE.out.model7)
resid.in.I <- c(resid.in.I,resid.in.I.model7)
resid.out.I <- c(resid.out.I,resid.out.I.model7)
coef.veg <- c(coef.veg,coef.veg.model7)
numcoef <- c(numcoef,numcoef.model7)

model.names <- c("Global Time Trend",
                 "Global Vegetation, Water, Time Trend",
                 "Global Vegetation, Water; Nbd-specific Time Trends",
                 "    + Vegetation-Water Interaction ",
                 "    SEM version",
                 "GWR Nbd-specific Time Trends, Vegetation, Water",
                 "GWR Nbd-specific Time Trends, Vegetation; Global Water")


longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = coef.veg,row.names=model.names)
longitudinal.model.comparisons

> longitudinal.model.comparisons
                                                       RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                         5.67     4.18 0.60  0.55       2     NA
Global Vegetation, Water, Time Trend                      4.63     2.74 0.49  0.60       4 -18.90
Global Vegetation, Water; Nbd-specific Time Trends        4.44     2.53 0.47  0.71     161 -14.82
    + Vegetation-Water Interaction                        4.43     2.56 0.51  0.71     162 -21.07
    SEM version                                           4.46     2.50 0.78  0.70     162 -14.46
GWR Nbd-specific Time Trends, Vegetation, Water           4.48     2.59 0.19  0.62     632 -18.90
GWR Nbd-specific Time Trends, Vegetation; Global Water    4.51     2.62 0.19  0.59     475 -17.79

#### Restricting GWR model to only have global coefficient for water does not help for either RMSE.in or RMSE.out


##################################################################################
#### Longitudinal Model 8: restricting GWR model (model 5) to have            ####
#### global water and vegetation coefficients, still nbd-specific time trends ####
##################################################################################

### time and vegetation and water as covariates
### Temp_it = α + β_i x Year_t + β_veg x Veg_it + β_water x Water_i
### nbd-specific slopes estimated by Geographically Weighted Regression
### this model is also the spatial version of primary model 3 and might become our new primary model
### this probably wont fit any better than models 6 or 7 but is easiest to extend to Bayesian spatial shrinkage 

### same as before: 
### data.GWR <- as(phillymap.merged, "Spatial")
### nbd.coordinates <- coordinates(data.GWR)

### Similar data specification as model 7 but will now be residualizing out 
### global intercept and vegetation predictor as well as water predictor and f

Y.8 <- NULL
year.8 <- NULL
nbd.8 <- NULL
coordinates.8 <- NULL
for (i in 1:158){
  curY <- as.vector(temperature[i,])
  curY <- curY-beta.3.int  # global intercept offset
  curY <- curY-beta.3.water*dist.water[i]  # global water.offset 
  curY <- curY-beta.3.veg*as.vector(vegetation[i,])  # global vegetation offset 
  Y.8 <- c(Y.8,curY)
  year.8 <- c(year.8,1:num.year)
  nbd.8 <- c(nbd.8,rep(i,num.year))
  temp <- NULL
  for (j in 1:num.year){
    temp <- rbind(temp,nbd.coordinates[i,])
  }
  coordinates.8 <- rbind(coordinates.8,temp)
}
nbd.8 <- as.factor(nbd.8)

## nbd and year vectors should be same as model 5
sum(year.7 != year.8)
sum(nbd.7 != nbd.8)

> sum(year.7 != year.8)
[1] 0
> sum(nbd.7 != nbd.8)
[1] 0

#### Re-doing GWR bandwidth calculation to not involve vegetation or intercept

bandwidth.model.8 <- gwr.sel(Y.8-1~year.8, 
                             coords=coordinates.8, gweight=gwr.Gauss, 
                             longlat = T, verbose=FALSE)  
bandwidth.model.8

> bandwidth.model.8
[1] 14565.53

model.8.GWR <- gwr(Y.8~year.8-1,
                   coords=coordinates.8, 
                   bandwidth=bandwidth.model.8, gweight=gwr.Gauss, 
                   hatmatrix=TRUE)  
model.8.GWR

> model.8.GWR
Call:
  gwr(formula = Y.8 ~ year.8 - 1, coords = coordinates.8, bandwidth = bandwidth.model.8, 
      gweight = gwr.Gauss, hatmatrix = TRUE)
Kernel function: gwr.Gauss 
Fixed bandwidth: 14565.53 
Summary of GWR coefficient estimates at data points:
  Min.  1st Qu.   Median  3rd Qu.     Max.  Global
year.8 -0.48644 -0.26329 -0.24612 -0.23241 -0.16264 -0.2647
Number of data points: 1580 
Effective number of parameters (residual: 2traceS - traceSS): 6.519698 
Effective degrees of freedom (residual: 2traceS - traceSS): 1573.48 
Sigma (residual: 2traceS - traceSS): 4.630326 
Effective number of parameters (model: traceS): 4.660586 
Effective degrees of freedom (model: traceS): 1575.339 
Sigma (model: traceS): 4.627593 
Sigma (ML): 4.620763 
AICc (GWR p. 61, eq 2.33; p. 96, eq. 4.21): 9331.784 
AIC (GWR p. 96, eq. 4.22): 9325.075 
Residual sum of squares: 33735.29 
Quasi-global R2: 0.0459612 


### Estimated coefficients from GWR longitudinal model with global intercept, water and vegetation
  
model8.year.coefs <- unique(model.8.GWR$SDF$year.8)

numcoef.model8 <- num.nbd+3
coef.veg.model8 <- beta.3.veg

### GWR longitudinal model predictions and residuals
Y.matrix.model8 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.model8 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.model8[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curintoffset <- beta.3.int
    curwateroffset <- beta.3.water*dist.water[curnbd]
    curvegoffset <- beta.3.veg*vegetation[curnbd,curyear]
    pred.matrix.model8[curnbd,curyear] <- curintoffset + curwateroffset + curvegoffset + 
      model8.year.coefs[curnbd]*curyear 
  }
}
resid.matrix.model8 <- Y.matrix.model8 - pred.matrix.model8   

RMSE.in.model8 <- round(sqrt(sum(resid.matrix.model8^2,na.rm=T)/(num.year*num.nbd)),2)

RMSE.in.model7
RMSE.in.model8

> RMSE.in.model7
[1] 4.51
> RMSE.in.model8
[1] 4.62

pred.out.model8 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curintoffset <- beta.3.int
  curwateroffset <- beta.3.water*dist.water[curnbd]
  curvegoffset <- beta.3.veg*vegetation.holdout.2023[curnbd]
  pred.out.model8[curnbd] <- curintoffset + curwateroffset + curvegoffset +
    model8.year.coefs[curnbd]*11
}
resid.out.model8 <- temperature.holdout.2023-pred.out.model8

RMSE.out.model8 <- round(sqrt(sum(resid.out.model8^2)/num.nbd),2)    

RMSE.out.model7
RMSE.out.model8

> RMSE.out.model7
[1] 2.62
> RMSE.out.model8
[1] 2.67


### In and out sample Morans I for Model 8
resid.matrix.model8.ave <- apply(resid.matrix.model8,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.8 = resid.matrix.model8.ave,
                         RESID.out.8 = resid.out.model8)
phillymap.resid <- left_join(phillymap.resid, temp.frame, by = c("IDR_ID" = "ID"))
phillymap.nb <- poly2nb(phillymap.resid, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I.model8 <- round(moran(phillymap.resid$RESID.in.8, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I.model8 <- round(moran(phillymap.resid$RESID.out.8, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)

RMSE.in <- c(RMSE.in,RMSE.in.model8)
RMSE.out <- c(RMSE.out,RMSE.out.model8)
resid.in.I <- c(resid.in.I,resid.in.I.model8)
resid.out.I <- c(resid.out.I,resid.out.I.model8)
coef.veg <- c(coef.veg,coef.veg.model8)
numcoef <- c(numcoef,numcoef.model8)

model.names <- c("Global Time Trend",
                 "Global Vegetation, Water, Time Trend",
                 "Global Vegetation, Water; Nbd-specific Time Trends",
                 "    + Vegetation-Water Interaction ",
                 "    SEM version",
                 "GWR Nbd-specific Time Trends, Vegetation, Water",
                 "GWR Nbd-specific Time Trends, Vegetation; Global Water",
                 "GWR Nbd-specific Time Trends; Global Int, Vegetation, Water")


longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = round(coef.veg,2),row.names=model.names)
longitudinal.model.comparisons

> longitudinal.model.comparisons
RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                              5.67     4.18 0.60  0.55       2     NA
Global Vegetation, Water, Time Trend                           4.63     2.74 0.49  0.60       4 -18.90
Global Vegetation, Water; Nbd-specific Time Trends             4.44     2.53 0.47  0.71     161 -14.82
    + Vegetation-Water Interaction                             4.43     2.56 0.51  0.71     162 -21.07
    SEM version                                                4.46     2.50 0.78  0.70     162 -14.46
GWR Nbd-specific Time Trends, Vegetation, Water                4.48     2.59 0.19  0.62     632 -18.90
GWR Nbd-specific Time Trends, Vegetation; Global Water         4.51     2.62 0.19  0.59     475 -17.79
GWR Nbd-specific Time Trends; Global Int, Vegetation, Water    4.62     2.67 0.32  0.52     161 -14.82


#### Restricting GWR model to only have global coefficient for water, vegetation and intercept 
#### leads to higher RMSE.in and RMSE.out

  
  
##################################################################################
#### Bayesian Non-spatial shrinkage of model 3                                ####
#### global intercept, water and vegetation, nbd-specific time trends         ####
##################################################################################
                 
#### Pulling out beta hat, X'X^{-1} and X'X from model 3 OLS regression

beta.MLE.model3 <- model.3$coefficients
numcoef.model3 <- length(beta.MLE.model3)
XXinv.model3 <- summary(model.3)$cov.unscaled
XX.model3 <- solve(XXinv.model3)
XY.model3 <- XX.model3%*%beta.MLE.model3
X.model3 <- cbind(rep(1,num.nbd),veg.3,water.3,year.3)
n.model3 <- length(Y.3)

#### Gibbs Sampling for Bayesian version of OLS model 3 with fixed shrinkage 
###### setting up chains
numiters <- 15000
beta.int.ols.fixed.shrink <- rep(NA,numiters)
beta.veg.ols.fixed.shrink <- rep(NA,numiters)
beta.wat.ols.fixed.shrink <- rep(NA,numiters)
beta.nbd.ols.fixed.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
sigsq.ols.fixed.shrink <- rep(NA,numiters)
###### initial parameter values
curdeltasq <- 0.02  ## fixed amount of shrinkage in this version: larger deltasq means less shrinkage
cursigsq <- (summary(model.3)$sigma)^2
curbeta <- beta.MLE.model3
curbeta.global <- curbeta[1:3]
for (iter in 1:numiters){
  curnbdmean <- mean(curbeta[-c(1:3)])
  ## no shrinkage of global coefs, nbd coefs shrunk to curnbdmean
  curshrink <- c(curbeta.global,rep(curnbdmean,num.nbd))  
  curR <- solve(XX.model3 + XX.model3/curdeltasq)
  curbetamean <- curR%*%(XY.model3+XX.model3%*%curshrink/curdeltasq)
  curbeta <- mvrnorm(1,mu=curbetamean,Sigma=cursigsq*curR)
  ## no shrinkage of global coefs, nbd coefs shrunk to curnbdmean
  s2 <- t(Y.3 - X.model3%*%curbeta)%*%(Y.3 - X.model3%*%curbeta)
  #denom <- length(Y.3)-numcoef.model3
  #sqrt(s2/denom)
  #sqrt(s2/length(Y.3))
  temp <- rgamma(1,shape=(length(Y.3)-numcoef.model3)/2,rate=s2/2)
  cursigsq <- 1/temp
  beta.int.ols.fixed.shrink[iter] <- curbeta[1]
  beta.veg.ols.fixed.shrink[iter] <- curbeta[2]
  beta.wat.ols.fixed.shrink[iter] <- curbeta[3]
  beta.nbd.ols.fixed.shrink[iter,] <- curbeta[-c(1:3)]
  sigsq.ols.fixed.shrink[iter] <- cursigsq
  print(c(curdeltasq,iter))
}

## removing first 5000 iterations and retaining every 10th iteration after that  
postburn <- 5001:15000
thinnedindex <- seq(10,length(postburn),10)
postthin <- postburn[thinnedindex]

## calculating 95% intervals and median for global intercept, vegetation and water 
quantile(beta.int.ols.fixed.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(beta.veg.ols.fixed.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(beta.wat.ols.fixed.shrink[postthin],probs=c(0.025,0.5,0.975))

## calculating posterior means for nbd-specific time trends
beta.nbd.ols.fixed.shrink.thinned <- beta.nbd.ols.fixed.shrink[postthin,]
postmean.beta.nbd.ols.fixed.shrink <- apply(beta.nbd.ols.fixed.shrink.thinned,2,mean)

#### REPEATING GIBBS SAMPLER ABOVE FOR DIFFERENT SHRINKAGE VALUES AND NBD-SPECIFC POST MEANS FOR EACH

## deltasq = 20000 (no shrinkage)
postmean.beta.nbd.ols.fixed.shrink.20000 <- postmean.beta.nbd.ols.fixed.shrink

## deltasq = 20 (same scale as sigsq) 
postmean.beta.nbd.ols.fixed.shrink.20 <- postmean.beta.nbd.ols.fixed.shrink

## deltasq = 0.02 (complete shrinkage)
postmean.beta.nbd.ols.fixed.shrink.02 <- postmean.beta.nbd.ols.fixed.shrink

#### graphical Comparison of MLE of nbd-specific time trends with posterior means under different fixed shrinkage
plot.frame <- data.frame(groups = c(1:158,1:158,1:158,1:158), 
                         betas = c(beta.MLE.model3[-c(1:3)],
                                   postmean.beta.nbd.ols.fixed.shrink.20000,
                                   postmean.beta.nbd.ols.fixed.shrink.20,
                                   postmean.beta.nbd.ols.fixed.shrink.02), 
                         type = c(rep("MLE",158),rep("No Shrinkage",158),
                                  rep("Some Fixed Shrinkage",158),rep("Extreme Shrinkage",158)))
p <- ggplot(plot.frame,aes(x = groups, y = betas, color = type))
p <- p + geom_point(size=2)
p <- p + geom_hline(yintercept=0,color="black")
p <- p + labs(title="Nbd-Specific Time Trends: Non-spatial Fixed Shrinkage")
p <- p + theme(legend.title=element_blank()) 
p


#### Gibbs Sampling for Bayesian version of OLS model 3 with estimated shrinkage 
###### setting up chains
numiters <- 15000
beta.int.ols.estimated.shrink <- rep(NA,numiters)
beta.veg.ols.estimated.shrink <- rep(NA,numiters)
beta.wat.ols.estimated.shrink <- rep(NA,numiters)
beta.nbd.ols.estimated.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
sigsq.ols.estimated.shrink <- rep(NA,numiters)
deltasq.ols.estimated.shrink <- rep(NA,numiters)
###### initial parameter values
curdeltasq <- 1000
cursigsq <- (summary(model.3)$sigma)^2
curbeta <- beta.MLE.model3
curbeta.global <- curbeta[1:3]
## no shrinkage of global coefs, nbd coefs shrunk to mean across nbds
priormean <- c(curbeta.global,rep(mean(curbeta[-c(1:3)]),num.nbd))  
for (iter in 1:numiters){
  curR <- solve(XX.model3 + XX.model3/curdeltasq)
  curbetamean <- curR%*%(XY.model3+XX.model3%*%priormean/curdeltasq)
  ## just checking: curbetamean2 = curbetaman
  ## curbetamean2 <- (curdeltasq*beta.MLE.model3+priormean)/(curdeltasq+1)
  ## sampling betas
  curbeta <- mvrnorm(1,mu=curbetamean,Sigma=cursigsq*curR)
  ## sampling sigsq
  s2 <- t(Y.3 - X.model3%*%curbeta)%*%(Y.3 - X.model3%*%curbeta)
  temp <- rgamma(1,shape=(length(Y.3)-numcoef.model3)/2,rate=s2/2)
  cursigsq <- 1/temp
  ## sampling shrinkage parameter deltasq
  d2 <- t(curbeta-priormean)%*%XX.model3%*%(curbeta-priormean)
  temp <- rgamma(1,shape=(numcoef.model3+1)/2,rate=(n.model3/2 + d2/(2*cursigsq)))
  curdeltasq <- 1/temp
  beta.int.ols.estimated.shrink[iter] <- curbeta[1]
  beta.veg.ols.estimated.shrink[iter] <- curbeta[2]
  beta.wat.ols.estimated.shrink[iter] <- curbeta[3]
  beta.nbd.ols.estimated.shrink[iter,] <- curbeta[-c(1:3)]
  sigsq.ols.estimated.shrink[iter] <- cursigsq
  deltasq.ols.estimated.shrink[iter] <- curdeltasq
  print(iter)
}

## removing first 5000 iterations and retaining every 10th iteration after that  
postburn <- 5001:15000
thinnedindex <- seq(10,length(postburn),10)
postthin <- postburn[thinnedindex]

## calculating 95% intervals and median for global intercept, vegetation and water 
quantile(beta.int.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(beta.veg.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(beta.wat.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))

## calculating 95% intervals and median for data variance and zellner shrinkage parameter
quantile(sigsq.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(deltasq.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))

> quantile(sigsq.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))
2.5%      50%    97.5% 
22.80825 24.50615 26.58335 
> quantile(deltasq.ols.estimated.shrink[postthin],probs=c(0.025,0.5,0.975))
2.5%       50%     97.5% 
9.166388 11.454669 14.318240 

## calculating posterior means for nbd-specific time trends
beta.nbd.ols.estimated.shrink.thinned <- beta.nbd.ols.estimated.shrink[postthin,]
postmean.beta.nbd.ols.estimated.shrink <- apply(beta.nbd.ols.estimated.shrink.thinned,2,mean)


#### Graphical comparison of MLE vs. Posterior mean with under estimated shrinkage

beta.MLE.nbd <- beta.MLE.model3[-c(1:3)]

plot.frame <- data.frame(groups = c(1:158,1:158), 
                         betas = c(beta.MLE.nbd,
                                   postmean.beta.nbd.ols.estimated.shrink), 
                         type = c(rep("MLE",158),rep("Estimated Shrinkage",158)))
p <- ggplot(plot.frame,aes(x = groups, y = betas, color = type))
p <- p + geom_point(size=2)
p <- p + geom_hline(yintercept=mean(beta.MLE.nbd),color="blue")
p <- p + scale_colour_manual(values = c("MLE" = "black", "Estimated Shrinkage" = "red"))
p <- p + labs(title="Nbd-Specific Time Trends: Non-Spatial Shrinkage",x="Neighborhoods",y="Time Trend Beta")
p <- p + theme(legend.title=element_blank()) 
p

### point estimates of global parameters from Bayesian shrinkage of model 3
beta.bayes3.int <- mean(beta.int.ols.estimated.shrink[postthin])
beta.bayes3.veg <- mean(beta.veg.ols.estimated.shrink[postthin])
beta.bayes3.wat <- mean(beta.wat.ols.estimated.shrink[postthin])

c(beta.bayes3.int,beta.3.int)
c(beta.bayes3.veg,beta.3.veg)
c(beta.bayes3.wat,beta.3.water)

### posterior means of nbd-specific time trends from Bayesian shrinkage of model 3
beta.bayes3.nbd <- postmean.beta.nbd.ols.estimated.shrink
beta.bayes3.nbd[1:6]
beta.3.nbd[1:6]

### 95% posterior intervals of nbd-specific time trends from Bayesian shrinkage of model 3
intervals.beta.nbd.ols.estimated.shrink <- matrix(NA,nrow=num.nbd,ncol=2)
for (i in 1:num.nbd){
  intervals.beta.nbd.ols.estimated.shrink[i,] <- quantile(beta.nbd.ols.estimated.shrink.thinned[,i],probs=c(0.025,0.975))
}

### in sample predictions and residuals for Bayesian shrinkage of model 3
Y.matrix.bayes3 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.bayes3 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.bayes3[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.bayes3[curnbd,curyear] <- beta.bayes3.int + beta.bayes3.veg*curveg + 
      beta.bayes3.wat*curwater + 
      beta.bayes3.nbd[curnbd]*curyear 
  }
}
resid.matrix.bayes3 <- Y.matrix.bayes3 - pred.matrix.bayes3    

pred.out.bayes3 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.bayes3[curnbd] <- beta.bayes3.int + beta.bayes3.veg*curveg + 
    beta.bayes3.wat*curwater + beta.bayes3.nbd[curnbd]*11
}
resid.out.bayes3 <- temperature.holdout.2023-pred.out.bayes3

numcoef.bayes3 <- length(curbeta)
coef.veg.bayes3 <- round(beta.bayes3.veg,2)
RMSE.in.bayes3 <- round(sqrt(sum(resid.matrix.bayes3^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out.bayes3 <- round(sqrt(sum(resid.out.bayes3^2)/num.nbd),2)    

c(numcoef.bayes3,numcoef.model3)
c(coef.veg.bayes3,coef.veg[3])
c(RMSE.in.bayes3,RMSE.in[3])
c(RMSE.out.bayes3,RMSE.out[3])

### In and Out of sample Morans I Calculations
resid.matrix.bayes3.ave <- apply(resid.matrix.bayes3,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.bayes3 = resid.matrix.bayes3.ave,
                         RESID.out.bayes3 = resid.out.bayes3)
phillymap.resid <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))
phillymap.nb <- poly2nb(phillymap.resid, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I.bayes3 <- round(moran(phillymap.resid$RESID.in.bayes3, phillymap.w, 
                             length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I.bayes3 <- round(moran(phillymap.resid$RESID.out.bayes3, phillymap.w, 
                              length(phillymap.nb), Szero(phillymap.w))$I[1],2)
c(resid.in.I.bayes3,resid.in.I[3])
c(resid.out.I.bayes3,resid.out.I[3])

### Putting Bayesian Non-Spatial Shrinkage of Model 3 into longitudinal model comparisons

model.names <- c("Global Time Trend",
                 "Global Vegetation, Water, Time Trend",
                 "Global Vegetation, Water; Nbd-specific Time Trends",
                 "    + Vegetation-Water Interaction ",
                 "    + SEM spatial errors",
                 "    + Bayesian Non-Spatial Shrinkage of Time Trends",
                 "GWR Nbd-specific Time Trends, Vegetation, Water",
                 "GWR Nbd-specific Time Trends, Vegetation; Global Water",
                 "GWR Nbd-specific Time Trends; Global Int, Vegetation, Water")

RMSE.in <- c(RMSE.in[1:5],RMSE.in.bayes3,RMSE.in[6:8])
RMSE.out <- c(RMSE.out[1:5],RMSE.out.bayes3,RMSE.out[6:8])
resid.in.I <- c(resid.in.I[1:5],resid.in.I.bayes3,resid.in.I[6:8])
resid.out.I <- c(resid.out.I[1:5],resid.out.I.bayes3,resid.out.I[6:8])
numcoef <- c(numcoef[1:5],numcoef.bayes3,numcoef[6:8])
coef.veg <- c(coef.veg[1:5],coef.veg.bayes3,coef.veg[6:8])

longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = round(coef.veg,2),row.names=model.names)
longitudinal.model.comparisons

> longitudinal.model.comparisons
RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                              5.67     4.18 0.60  0.55       2     NA
Global Vegetation, Water, Time Trend                           4.63     2.74 0.49  0.60       4 -18.90
Global Vegetation, Water; Nbd-specific Time Trends             4.44     2.53 0.47  0.71     161 -14.82
+ Vegetation-Water Interaction                             4.43     2.56 0.51  0.71     162 -21.07
+ SEM spatial errors                                       4.46     2.50 0.78  0.70     162 -14.46
+ Bayesian Non-Spatial Shrinkage of Time Trends            4.44     2.45 0.45  0.71     161 -14.83
GWR Nbd-specific Time Trends, Vegetation, Water                4.48     2.59 0.19  0.62     632 -18.90
GWR Nbd-specific Time Trends, Vegetation; Global Water         4.51     2.62 0.19  0.59     475 -17.79
GWR Nbd-specific Time Trends; Global Int, Vegetation, Water    4.62     2.67 0.32  0.52     161 -14.82



##################################################################################
#### Bayesian Spatial shrinkage of model 3                                    ####
#### global intercept, water and vegetation, nbd-specific time trends         ####
##################################################################################

### random nbd-specific time trends, random global intercept, vegetation and water coefficients 

### In our cross-sectional analysis, we did a Bayesian version of GWR model where spatial weighting between 
### neighborhoods was used in two ways: 
###   1. MLE of beta for each nbd in GWR directly builds in data from nearby neighborhoods using spatial weights
###   2. Local shrinkage of beta MLE for each nbd is based on spatially weighted average of other betas

### But in the longitudinal model comparisons above, we lose accuracy using GWR and 
### the spatial weights to estimate the betas for each nbd (model 3 better than any GWR model).   
### So we will continue to estimate the MLE of our betas without the spatial weights,
### but we can still consider using the spatial weights to go local shrinkage of the beta 
### MLE for each neighborhood, rather than shrinking the global average across all nbds as in 
### the previous Bayesian model.

  
##################################################################################
#### Bayesian version of longitudinal OLS model 3 (non-spatial shrinkage)     ####
#### global intercept, water and vegetation, nbd-specific time trends         ####
##################################################################################

#### Don't need to recalculate all these objects for model 3

#### beta.MLE.model3 <- model.3$coefficients
#### numcoef.model3 <- length(beta.MLE.model3)
#### XXinv.model3 <- summary(model.3)$cov.unscaled
#### XX.model3 <- solve(XXinv.model3)
#### XY.model3 <- XX.model3%*%beta.MLE.model3
#### X.model3 <- cbind(rep(1,num.nbd),veg.3,water.3,year.3)
#### n.model3 <- length(Y.3)

### Spatial weight calculations 
dist.GWR <- spDists(data.GWR)

# weight matrix for each pair of nbds using bandwidth from model 8 (only spatial on time trends)
W.GWR <- matrix(NA,nrow=num.nbd,ncol=num.nbd)
for (i in 1:num.nbd){
  for (j in 1:num.nbd){
    temp <- as.numeric(dist.GWR[i,j])
    W.GWR[i,j] <- exp(-0.5*((temp/bandwidth.model.8)^2))
  }
}

sumW <- apply(W.GWR,1,sum)
temp <- sort(sumW,decreasing=F)[1:5]
smallest.W <- which(sumW%in%temp)
temp <- sort(sumW,decreasing=T)[1:5]
largest.W <- which(sumW%in%temp)
sumW[smallest.W]
sumW[largest.W]

> sumW[smallest.W]
[1] 12.44400 12.88938 12.10048 14.19300 14.15099
> sumW[largest.W]
[1] 64.14242 64.41164 63.97056 64.18569 63.68433

### Using W.GWR already calculated above but now 
### calculating normed weight vectors v_ij = w_ij / sum_j w_ij  but with v_ii = 0

V.GWR <- matrix(NA,nrow=num.nbd,ncol=num.nbd)
for (i in 1:num.nbd){
  currow <- W.GWR[i,]
  currow[i] <- 0
  currow <- currow/sum(currow)
  V.GWR[i,] <- currow
}

### Calculating local shrinkage prior mean based on normed spatial weights V and model 3 betas
prior.mean.nbd.spatial <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  prior.mean.nbd.spatial[i] <- V.GWR[i,]%*%beta.3.nbd
}
  

#### Gibbs Sampling for Bayesian version of model 3 with spatial shrinkage 
###### setting up chains
numiters <- 15000
beta.int.ols.spatial.shrink <- rep(NA,numiters)
beta.veg.ols.spatial.shrink <- rep(NA,numiters)
beta.wat.ols.spatial.shrink <- rep(NA,numiters)
beta.nbd.ols.spatial.shrink <- matrix(NA,nrow=numiters,ncol=num.nbd)
sigsq.ols.spatial.shrink <- rep(NA,numiters)
deltasq.ols.spatial.shrink <- rep(NA,numiters)
###### initial parameter values
curdeltasq <- 1000
cursigsq <- (summary(model.3)$sigma)^2
curbeta <- beta.MLE.model3
curbeta.global <- beta.MLE.model3[1:3]
## no shrinkage of global coefs, nbd coefs shrunk to spatially weighted local mean
priormean <- c(curbeta.global,prior.mean.nbd.spatial)  
for (iter in 1:numiters){
  curR <- solve(XX.model3 + XX.model3/curdeltasq)
  curbetamean <- curR%*%(XY.model3+XX.model3%*%priormean/curdeltasq)
  ## just checking: curbetamean2 = curbetaman
  ## curbetamean2 <- (curdeltasq*beta.MLE.model3+priormean)/(curdeltasq+1)
  ## sampling betas
  curbeta <- mvrnorm(1,mu=curbetamean,Sigma=cursigsq*curR)
  ## sampling sigsq
  s2 <- t(Y.3 - X.model3%*%curbeta)%*%(Y.3 - X.model3%*%curbeta)
  temp <- rgamma(1,shape=(length(Y.3)-numcoef.model3)/2,rate=s2/2)
  cursigsq <- 1/temp
  ## sampling shrinkage parameter deltasq
  d2 <- t(curbeta-priormean)%*%XX.model3%*%(curbeta-priormean)
  temp <- rgamma(1,shape=(numcoef.model3+1)/2,rate=(n.model3/2 + d2/(2*cursigsq)))
  curdeltasq <- 1/temp
  beta.int.ols.spatial.shrink[iter] <- curbeta[1]
  beta.veg.ols.spatial.shrink[iter] <- curbeta[2]
  beta.wat.ols.spatial.shrink[iter] <- curbeta[3]
  beta.nbd.ols.spatial.shrink[iter,] <- curbeta[-c(1:3)]
  sigsq.ols.spatial.shrink[iter] <- cursigsq
  deltasq.ols.spatial.shrink[iter] <- curdeltasq
  print(iter)
}



## removing first 5000 iterations and retaining every 10th iteration after that  
postburn <- 5001:15000
thinnedindex <- seq(10,length(postburn),10)
postthin <- postburn[thinnedindex]

## calculating 95% intervals and median for global intercept, vegetation and water 
quantile(beta.int.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(beta.veg.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(beta.wat.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))

## calculating 95% intervals and median for data variance and zellner shrinkage parameter
quantile(sigsq.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))
quantile(deltasq.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))

> quantile(sigsq.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))
2.5%      50%    97.5% 
22.69571 24.44487 26.45228 
> quantile(deltasq.ols.spatial.shrink[postthin],probs=c(0.025,0.5,0.975))
2.5%       50%     97.5% 
9.179626 11.408622 14.308058 

## calculating posterior means for nbd-specific time trends
beta.nbd.ols.spatial.shrink.thinned <- beta.nbd.ols.spatial.shrink[postthin,]
postmean.beta.nbd.ols.spatial.shrink <- apply(beta.nbd.ols.spatial.shrink.thinned,2,mean)

#### Graphical comparison of MLE vs. Posterior mean with under estimated spatial and non-shrinkage

plot.frame <- data.frame(groups = c(1:158,1:158,1:158), 
                         betas = c(beta.3.nbd,
                                   postmean.beta.nbd.ols.estimated.shrink,
                                   postmean.beta.nbd.ols.spatial.shrink), 
                         type = c(rep("MLE",158),rep("Non-Spatial Shrinkage",158),rep("Spatial Shrinkage",158)))
p <- ggplot(plot.frame,aes(x = groups, y = betas, color = type))
p <- p + geom_point(size=2)
p <- p + geom_hline(yintercept=mean(beta.3.nbd),color="darkgreen")
p <- p + scale_colour_manual(values = c("MLE" = "black", "Non-Spatial Shrinkage" = "red","Spatial Shrinkage" = "blue"))
p <- p + labs(title="Nbd-Specific Time Trends: Spatial vs Non-Spatial Bayesian Shrinkage",x="Neighborhoods",y="Time Trend Beta")
p <- p + theme(legend.title=element_blank()) 
p

pdf(file="plot.20260801.trends.shrinkage.pdf",width=8,height=6)  
p
dev.off()

### point estimates of global parameters from Bayesian shrinkage of model 3
beta.spatial3.int <- mean(beta.int.ols.spatial.shrink[postthin])
beta.spatial3.veg <- mean(beta.veg.ols.spatial.shrink[postthin])
beta.spatial3.wat <- mean(beta.wat.ols.spatial.shrink[postthin])

c(beta.spatial3.int,beta.3.int)
c(beta.spatial3.veg,beta.3.veg)
c(beta.spatial3.wat,beta.3.water)

### posterior means of nbd-specific time trends from Bayesian spatial shrinkage of model 3
beta.spatial3.nbd <- postmean.beta.nbd.ols.spatial.shrink
beta.spatial3.nbd[1:6]
beta.3.nbd[1:6]

### in sample predictions and residuals for Bayesian spatial shrinkage of model 3
Y.matrix.spatial3 <- matrix(NA,nrow=num.nbd,ncol=10) 
pred.matrix.spatial3 <- matrix(NA,nrow=num.nbd,ncol=10) 
for (curyear in 1:10){
  Y.matrix.spatial3[,curyear] <- temperature[,curyear]
  for (curnbd in 1:158){
    curveg <- vegetation[curnbd,curyear]
    curwater <- dist.water[curnbd]
    pred.matrix.spatial3[curnbd,curyear] <- beta.spatial3.int + beta.spatial3.veg*curveg + 
      beta.spatial3.wat*curwater + 
      beta.spatial3.nbd[curnbd]*curyear 
  }
}
resid.matrix.spatial3 <- Y.matrix.spatial3 - pred.matrix.spatial3    

pred.out.spatial3 <- rep(NA,num.nbd)
for (curnbd in 1:158){
  curveg <- vegetation.holdout.2023[curnbd]
  curwater <- dist.water[curnbd]
  pred.out.spatial3[curnbd] <- beta.spatial3.int + beta.spatial3.veg*curveg + 
    beta.spatial3.wat*curwater + beta.spatial3.nbd[curnbd]*11
}
resid.out.spatial3 <- temperature.holdout.2023-pred.out.spatial3

numcoef.spatial3 <- length(curbeta)
coef.veg.spatial3 <- round(beta.spatial3.veg,2)
RMSE.in.spatial3 <- round(sqrt(sum(resid.matrix.spatial3^2,na.rm=T)/(num.year*num.nbd)),2)
RMSE.out.spatial3 <- round(sqrt(sum(resid.out.spatial3^2)/num.nbd),2)    

c(numcoef.spatial3,numcoef.bayes3,numcoef.model3)
c(coef.veg.spatial3,coef.veg.bayes3,coef.veg[3])
c(RMSE.in.spatial3,RMSE.in.bayes3,RMSE.in[3])
c(RMSE.out.spatial3,RMSE.out.bayes3,RMSE.out[3])

### In and Out of sample Morans I Calculations
resid.matrix.spatial3.ave <- apply(resid.matrix.spatial3,1,mean,na.rm=T)
temp.frame <- data.frame(ID = phillymap$IDR_ID,
                         RESID.in.spatial3 = resid.matrix.spatial3.ave,
                         RESID.out.spatial3 = resid.out.spatial3)
phillymap.resid <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))
phillymap.nb <- poly2nb(phillymap.resid, queen=TRUE)
phillymap.w <- nb2listw(phillymap.nb, style="W", zero.policy=TRUE)
resid.in.I.spatial3 <- round(moran(phillymap.resid$RESID.in.spatial3, phillymap.w, 
                                 length(phillymap.nb), Szero(phillymap.w))$I[1],2)
resid.out.I.spatial3 <- round(moran(phillymap.resid$RESID.out.spatial3, phillymap.w, 
                                  length(phillymap.nb), Szero(phillymap.w))$I[1],2)
c(resid.in.I.spatial3,resid.in.I.bayes3,resid.in.I[3])
c(resid.out.I.spatial3,resid.out.I.bayes3,resid.out.I[3])

### Putting Bayesian Spatial Shrinkage of Model 3 into longitudinal model comparisons

model.names <- c("Global Time Trend",
                 "Global Vegetation, Water, Time Trend",
                 "Global Vegetation, Water; Nbd-specific Time Trends",
                 "    + Vegetation-Water Interaction ",
                 "    + SEM spatial errors",
                 "    + Bayesian Non-Spatial Shrinkage of Time Trends",
                 "    + Bayesian Spatial Shrinkage of Time Trends",
                 "GWR Nbd-specific Time Trends, Vegetation, Water",
                 "GWR Nbd-specific Time Trends, Vegetation; Global Water",
                 "GWR Nbd-specific Time Trends; Global Int, Vegetation, Water")

RMSE.in <- c(RMSE.in[1:6],RMSE.in.spatial3,RMSE.in[7:9])
RMSE.out <- c(RMSE.out[1:6],RMSE.out.spatial3,RMSE.out[7:9])
resid.in.I <- c(resid.in.I[1:6],resid.in.I.spatial3,resid.in.I[7:9])
resid.out.I <- c(resid.out.I[1:6],resid.out.I.spatial3,resid.out.I[7:9])
numcoef <- c(numcoef[1:6],numcoef.spatial3,numcoef[7:9])
coef.veg <- c(coef.veg[1:6],coef.veg.spatial3,coef.veg[7:9])

longitudinal.model.comparisons <- data.frame(RMSE.in, RMSE.out,
                                             I.in = resid.in.I, I.out = resid.out.I,
                                             numcoef, veg = round(coef.veg,2),row.names=model.names)
longitudinal.model.comparisons

> longitudinal.model.comparisons
RMSE.in RMSE.out I.in I.out numcoef    veg
Global Time Trend                                              5.67     4.18 0.60  0.55       2     NA
Global Vegetation, Water, Time Trend                           4.63     2.74 0.49  0.60       4 -18.90
Global Vegetation, Water; Nbd-specific Time Trends             4.44     2.53 0.47  0.71     161 -14.82
+ Vegetation-Water Interaction                             4.43     2.56 0.51  0.71     162 -21.07
+ SEM spatial errors                                       4.46     2.50 0.78  0.70     162 -14.46
+ Bayesian Non-Spatial Shrinkage of Time Trends            4.44     2.45 0.45  0.71     161 -14.83
+ Bayesian Spatial Shrinkage of Time Trends                4.44     2.47 0.42  0.72     161 -14.83
GWR Nbd-specific Time Trends, Vegetation, Water                4.48     2.59 0.19  0.62     632 -18.90
GWR Nbd-specific Time Trends, Vegetation; Global Water         4.51     2.62 0.19  0.59     475 -17.79
GWR Nbd-specific Time Trends; Global Int, Vegetation, Water    4.62     2.67 0.32  0.52     161 -14.82
   

####################################################################################
####  Next Major Section of Longitudinal Analysis:                              ####
####  Examining and Interpreting Neighborhood Time Trends from Model 3          ####
####  with nbd-specific time trends but global vegetation and water distance    ####
####  NOW ALSO EXAMINING BAYESIAN SHRINKAGE COEFFICIENTS AS WELL AS OLS         ####
####################################################################################

##########################################################################
#### Significance of Nbd Time Trends: Model 3 OLS vs Bayesian Shrinkage
##########################################################################

#### Model 3 OLS Time Trend Sign and Significance
beta.3.nbd <- model.3$coef[4:161]
beta.3.pos <- rep(F,158)
beta.3.pos[beta.3.nbd > 0] <- T 
beta.3.pvalue <- summary(model.3)$coefficients[4:161,4]
beta.3.sig <- rep(F,158)
beta.3.sig[beta.3.pvalue < 0.05] <- T
table(beta.3.pos,beta.3.sig)

> table(beta.3.pos,beta.3.sig)
beta.3.sig
beta.3.pos FALSE TRUE
FALSE   106   30
TRUE     22    0

#### After controlling for vegetation and water proximity, we have: 
####### 136 neighborhoods with decreasing temperature (30 significant) vs
####### 22 neighborhoods with increasing temperature (0 significant)  

#### Model 3 Bayesian Shrinkage Sign and Significance

### comparing significance of Bayesian shrunk time trends vs OLS model 3 time trends
beta.bayes3.pos <- rep(F,158)
beta.bayes3.pos[beta.bayes3.nbd > 0] <- T 
beta.bayes3.sig <- rep(F,158)
for (i in 1:num.nbd){
  if (intervals.beta.nbd.ols.estimated.shrink[i,1] > 0){  ## interval completely above 0
    beta.bayes3.sig[i] <- T
  }
  if (intervals.beta.nbd.ols.estimated.shrink[i,2] < 0){  ## interval completely below 0
    beta.bayes3.sig[i] <- T
  }
}
table(beta.bayes3.pos,beta.bayes3.sig)

> table(beta.bayes3.pos,beta.bayes3.sig)
beta.bayes3.sig
beta.bayes3.pos FALSE TRUE
FALSE   118   21
TRUE     19    0

##### Shrinkage Version of Model 3: 
#####   139 neighborhoods with decreasing temperature (21 significant) vs
#####   19 neighborhoods with increasing temperature (0 significant)  

##### Shrunk coefficients have slightly more nbds with negative values 
##### but also only 21 significant changes compared to 30 without shrinkage


#### creating labels for two different sets of coefficients for plotting below

beta.3.nbd.labels <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  if (beta.3.pos[i]==T && beta.3.sig[i]==T){
    beta.3.nbd.labels[i] <- "Sig Increasing"
  }
  if (beta.3.pos[i]==T && beta.3.sig[i]==F){
    beta.3.nbd.labels[i] <- "Increasing"
  }
  if (beta.3.pos[i]==F && beta.3.sig[i]==T){
    beta.3.nbd.labels[i] <- "Sig Decreasing"
  }
  if (beta.3.pos[i]==F && beta.3.sig[i]==F){
    beta.3.nbd.labels[i] <- "Decreasing"
  }
}

beta.bayes3.nbd.labels <- rep(NA,num.nbd)
for (i in 1:num.nbd){
  if (beta.bayes3.pos[i]==T && beta.bayes3.sig[i]==T){
    beta.bayes3.nbd.labels[i] <- "Sig Increasing"
  }
  if (beta.bayes3.pos[i]==T && beta.bayes3.sig[i]==F){
    beta.bayes3.nbd.labels[i] <- "Increasing"
  }
  if (beta.bayes3.pos[i]==F && beta.bayes3.sig[i]==T){
    beta.bayes3.nbd.labels[i] <- "Sig Decreasing"
  }
  if (beta.bayes3.pos[i]==F && beta.bayes3.sig[i]==F){
    beta.bayes3.nbd.labels[i] <- "Decreasing"
  }
}

summary(as.factor(beta.3.nbd.labels))
summary(as.factor(beta.bayes3.nbd.labels))

> summary(as.factor(beta.3.nbd.labels))
Decreasing     Increasing Sig Decreasing 
106             22             30 

> summary(as.factor(beta.bayes3.nbd.labels))
Decreasing     Increasing Sig Decreasing 
118             19             21 


##################################################################################
####  Map of Temperature Trends from Model 3 with new midpoint gradient       ####                 
##################################################################################

temp.frame <- data.frame(ID = phillymap$IDR_ID,SLOPE = beta.3.nbd, SLOPE.SHRINK = beta.bayes3.nbd)
phillymap.trends <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))

g.map.trends <- ggplot(phillymap.trends) 
g.map.trends <- g.map.trends + geom_sf(aes(fill = SLOPE), color = NA)
g.map.trends <- g.map.trends + scale_fill_gradient2(
  low = "blue",      # Color for low values (e.g., negative)
  mid = "white",     # Color for the midpoint (at 0)
  high = "darkred",      # Color for high values (e.g., positive)
  midpoint = 0)      # Explicitly set the change point to 0
g.map.trends <- g.map.trends + labs(title=NULL) 
g.map.trends <- g.map.trends + theme(legend.title = element_blank())
g.map.trends

g.map.trends.shrink <- ggplot(phillymap.trends) 
g.map.trends.shrink <- g.map.trends.shrink + geom_sf(aes(fill = SLOPE.SHRINK), color = NA)
g.map.trends.shrink <- g.map.trends.shrink + scale_fill_gradient2(
  low = "blue",      # Color for low values (e.g., negative)
  mid = "white",     # Color for the midpoint (at 0)
  high = "darkred",      # Color for high values (e.g., positive)
  midpoint = 0)      # Explicitly set the change point to 0
g.map.trends.shrink <- g.map.trends.shrink + labs(title=NULL) 
g.map.trends.shrink <- g.map.trends.shrink + theme(legend.title = element_blank())
g.map.trends.shrink

#### side-by-side maps of OLS vs Shrunk Nbd Time Trends

pdf(file="plot.20260801.trends.map.both.pdf",width=12,height=6)  
grid.arrange(g.map.trends,g.map.trends.shrink,nrow=1,ncol=2)
dev.off()

#### Maps look pretty much identical, so also have single map of just OLS coefficients for paper below

pdf(file="plot.20260801.trends.map.just.ols.pdf",width=6,height=6)  
g.map.trends
dev.off()

pdf(file="plot.20260801.trends.map.ols.pdf",width=6,height=6)  
g.map.trends
dev.off()

pdf(file="plot.20260801.trends.map.shrink.pdf",width=6,height=6)  
g.map.trends.shrink
dev.off()

##################################################################################
####  Bicolor Map of Temperature Trends from Model 3: pos vs neg, sig vs not  ####                 
##################################################################################

temp.frame <- data.frame(ID = phillymap$IDR_ID, 
                         BETA.3 = beta.3.nbd, 
                         BETA.3.LABEL = beta.3.nbd.labels,
                         BETA.BAYES3 = beta.bayes3.nbd, 
                         BETA.BAYES3.LABEL = beta.bayes3.nbd.labels)
phillymap.trends.bicolor <- left_join(phillymap.merged, temp.frame, by = c("IDR_ID" = "ID"))

#### bicolor map for Model 3 OLS coefficients
map <- ggplot(phillymap.trends.bicolor) + 
  geom_sf(aes(fill = BETA.3.LABEL), colour ="black") +
  scale_fill_manual(values = c("#0080FE","#FFC0CB","#000080","#8B0000"), 
                    labels = c("Decreasing", 
                               "Increasing",
                               "Sig Decreasing",
                               "Sig Increasing")) + 
  #      labs(title="Map of Nbd Trends in Temperature from Model 5") + 
  theme(legend.position = "none")
trend.bicolor.pal <- c(
  "1-1" = "#FFFFFF",     # Stable 
  "2-1" = "#FFC0CB",     # Decrease, Stabilizing
  "3-1" = "#8B0000",     # Decrease, Incremental
  "1-2" = "#0080FE",     # Increase, Incremental
  "2-2" = "#FFFFFF", 
  "3-2" = "#FFFFFF", 
  "1-3" = "#000080",    # Increase, Accelerating
  "2-3" = "#FFFFFF", 
  "3-3" = "#FFFFFF"
)
temp.labels1 <-  factor(c(rep(" ",1),rep("Not",1),rep("Sig",1)),levels=c(" ","Not","Sig"))
temp.labels2 <-  factor(c(rep(" ",1),rep("N",1),rep("S",1)),levels=c(" ","N","S"))
temp <- data.frame(INCREASING = temp.labels1, DECREASING = temp.labels2)
labels1 <- bi_class_breaks(temp, x = INCREASING, y = DECREASING, dim = 3, split = FALSE)
legend <- bi_legend(pal = trend.bicolor.pal,
                    dim = 3,
                    xlab = "Increasing",
                    ylab = "Decreasing",
                    size = 8,
                    breaks = labels1,
                    pad_width = 1.5,
                    arrows = FALSE)
g.map.trends.bicolor <- ggdraw() +
  draw_plot(map, 0, 0, 1, 1) +
  draw_plot(legend, 0.55, .10, 0.25, 0.25) 
g.map.trends.bicolor

#### bicolor map for Model 3 shrunken coefficients
map <- ggplot(phillymap.trends.bicolor) + 
  geom_sf(aes(fill = BETA.BAYES3.LABEL), colour ="black") +
  scale_fill_manual(values = c("#0080FE","#FFC0CB","#000080","#8B0000"), 
                    labels = c("Decreasing", 
                               "Increasing",
                               "Sig Decreasing",
                               "Sig Increasing")) + 
  #      labs(title="Map of Nbd Trends in Temperature from Model 5") + 
  theme(legend.position = "none")
trend.bicolor.pal <- c(
  "1-1" = "#FFFFFF",     # Stable 
  "2-1" = "#FFC0CB",     # Decrease, Stabilizing
  "3-1" = "#8B0000",     # Decrease, Incremental
  "1-2" = "#0080FE",     # Increase, Incremental
  "2-2" = "#FFFFFF", 
  "3-2" = "#FFFFFF", 
  "1-3" = "#000080",    # Increase, Accelerating
  "2-3" = "#FFFFFF", 
  "3-3" = "#FFFFFF"
)
temp.labels1 <-  factor(c(rep(" ",1),rep("Not",1),rep("Sig",1)),levels=c(" ","Not","Sig"))
temp.labels2 <-  factor(c(rep(" ",1),rep("N",1),rep("S",1)),levels=c(" ","N","S"))
temp <- data.frame(INCREASING = temp.labels1, DECREASING = temp.labels2)
labels1 <- bi_class_breaks(temp, x = INCREASING, y = DECREASING, dim = 3, split = FALSE)
legend <- bi_legend(pal = trend.bicolor.pal,
                    dim = 3,
                    xlab = "Increasing",
                    ylab = "Decreasing",
                    size = 8,
                    breaks = labels1,
                    pad_width = 1.5,
                    arrows = FALSE)
g.map.trends.bicolor.shrink <- ggdraw() +
  draw_plot(map, 0, 0, 1, 1) +
  draw_plot(legend, 0.55, .10, 0.25, 0.25) 
g.map.trends.bicolor.shrink


#### side-by-side maps of OLS vs Shrunk Bicolor Maps

pdf(file="plot.20260801.trends.map.bicolor.both.pdf",width=12,height=6)  
grid.arrange(g.map.trends.bicolor,g.map.trends.bicolor.shrink,nrow=1,ncol=2)
dev.off()

#### individual OLS vs Shrunk maps: will decide later which to use in paper

pdf(file="plot.20260801.trends.map.bicolor.ols.pdf",width=6,height=6)  
g.map.trends.bicolor
dev.off()

pdf(file="plot.20260801.trends.map.bicolor.shrink.pdf",width=6,height=6)  
g.map.trends.bicolor.shrink
dev.off()


#### Map with shrinkage estimates has less significant nbds but same general trends

#### Nbds with significant decreases clustered along Wissahickon, Schuylkill and Pennypack Creek

#### Nbds with increasing temperature are clustered in West Philadelphia

  
##########################################################################
####  Model 3: Nbds with largest temperature increases and decreases  ####
##########################################################################

##### Neighborhoods with 10 largest temperature increases by OLS estimates
temp <- order(phillymap.trends.bicolor$BETA.3, decreasing=T)
phillymap.trends.sorted <- phillymap.trends.bicolor[temp,]
nbds.largest.temperature.increases <- data.frame(
  IDR_ID = phillymap.trends.sorted$IDR_ID[1:10],
  NAME = phillymap.trends.sorted$NAME[1:10],
  TEMPERATURE = round(phillymap.trends.sorted$TEMPERATURE[1:10],3),
  TREND.OLS = round(phillymap.trends.sorted$BETA.3[1:10],3),
  TREND.BAYES = round(phillymap.trends.sorted$BETA.BAYES3[1:10],3),
  LABEL.OLS = phillymap.trends.sorted$BETA.3.LABEL[1:10],
  LABEL.BAYES = phillymap.trends.sorted$BETA.BAYES3.LABEL[1:10])
nbds.largest.temperature.increases

> nbds.largest.temperature.increases
IDR_ID                 NAME TEMPERATURE TREND.OLS TREND.BAYES  LABEL.OLS LABEL.BAYES
1     119          COBBS_CREEK      96.862     0.377       0.332 Increasing  Increasing
2     136           HADDINGTON      96.795     0.277       0.230 Increasing  Increasing
3     118          KINGSESSING      93.449     0.208       0.176 Increasing  Increasing
4     125 SOUTHWEST_SCHUYLKILL      95.087     0.207       0.170 Increasing  Increasing
5      80          BREWERYTOWN      95.151     0.174       0.143 Increasing  Increasing
6      19       FRANKLIN_MILLS      93.093     0.158       0.112 Increasing  Increasing
7      75           HARROWGATE      96.853     0.157       0.122 Increasing  Increasing
8     116             PASCHALL      93.596     0.143       0.117 Increasing  Increasing
9      74         JUNIATA_PARK      94.586     0.129       0.106 Increasing  Increasing
10    143   STRAWBERRY_MANSION      94.310     0.117       0.099 Increasing  Increasing

##### Neighborhoods with 10 largest temperature decreases
temp <- order(phillymap.trends.bicolor$BETA.3, decreasing=F)
phillymap.trends.sorted <- phillymap.trends.bicolor[temp,]
nbds.largest.temperature.decreases <- data.frame(
  IDR_ID = phillymap.trends.sorted$IDR_ID[1:10],
  NAME = phillymap.trends.sorted$NAME[1:10],
  TEMPERATURE = round(phillymap.trends.sorted$TEMPERATURE[1:10],3),
  TREND.OLS = round(phillymap.trends.sorted$BETA.3[1:10],3),
  TREND.BAYES = round(phillymap.trends.sorted$BETA.BAYES3[1:10],3),
  LABEL.OLS = phillymap.trends.sorted$BETA.3.LABEL[1:10],
  LABEL.BAYES = phillymap.trends.sorted$BETA.BAYES3.LABEL[1:10])
nbds.largest.temperature.decreases

> nbds.largest.temperature.decreases
IDR_ID             NAME TEMPERATURE TREND.OLS TREND.BAYES      LABEL.OLS    LABEL.BAYES
1      13 WISSAHICKON_PARK      78.673    -0.937      -0.872 Sig Decreasing Sig Decreasing
2      72    PORT_RICHMOND      84.978    -0.870      -0.818 Sig Decreasing Sig Decreasing
3      46 UPPER_ROXBOROUGH      82.862    -0.838      -0.792 Sig Decreasing Sig Decreasing
4       9   PENNYPACK_PARK      79.756    -0.825      -0.784 Sig Decreasing Sig Decreasing
5       4    CHESTNUT_HILL      83.197    -0.705      -0.685 Sig Decreasing Sig Decreasing
6      11  MOUNT_AIRY_WEST      83.774    -0.703      -0.670 Sig Decreasing Sig Decreasing
7      45          ANDORRA      83.153    -0.687      -0.646 Sig Decreasing Sig Decreasing
8      47    DEARNLEY_PARK      83.649    -0.680      -0.651 Sig Decreasing Sig Decreasing
9     146        WEST_PARK      82.265    -0.657      -0.611 Sig Decreasing Sig Decreasing
10    100      RITTENHOUSE      91.173    -0.637      -0.593 Sig Decreasing Sig Decreasing


#### Calculating nbd-specific intercepts using both ols and shrinkage coefs
nbd.intercept.year1.ols <- beta.3.int + beta.3.water*dist.water + beta.3.veg*vegetation[,1]
nbd.intercept.year1.shrink <- beta.bayes3.int + beta.bayes3.wat*dist.water + beta.bayes3.veg*vegetation[,1]


##### 5 x 2 plot of time trends for 10 nbds with largest temperature increases
pdf(file="plot.20260801.indiv.nbds.largest.increases.pdf",width=6,height=9)  
order.beta.increasing <- order(beta.3.nbd,decreasing=T)
plot_list <- vector("list", length = 10)
for (i in 1:10) {
  curnbd <- order.beta.increasing[i]
  cury <- temperature[curnbd,]
  linepoints.ols <- nbd.intercept.year1.ols[curnbd]+beta.3.nbd[curnbd]*(1:num.year)
  linepoints.shrink <- nbd.intercept.year1.shrink[curnbd]+beta.bayes3.nbd[curnbd]*(1:num.year)
  temp.frame <- data.frame(yearvec,cury,linepoints.ols,linepoints.shrink)
  g <- ggplot(data = temp.frame, aes(x = yearvec, y = cury)) 
  g <- g + labs(x ='Year', y='Temperature',title=phillymap$NAME[curnbd])
  g <- g + geom_point()
  g <- g + geom_line(aes(x = yearvec, y = linepoints.ols),data = temp.frame,col="red",lwd=1.25)
  g <- g + geom_line(aes(x = yearvec, y = linepoints.shrink),data = temp.frame,col="blue",lwd=1.25)
  plot_list[[i]] <- g
}
grid.arrange(plot_list[[1]],plot_list[[2]],plot_list[[3]],plot_list[[4]],plot_list[[5]],plot_list[[6]],plot_list[[7]],plot_list[[8]],plot_list[[9]],plot_list[[10]],
             nrow=5,ncol=2)
dev.off()

##### 5 x 2 plot of time trends for 10 nbs with largest temperature decreases
pdf(file="plot.20260801.indiv.nbds.largest.decreases.pdf",width=6,height=9)  
order.beta.increasing <- order(beta.3.nbd,decreasing=F)
plot_list <- vector("list", length = 10)
for (i in 1:10) {
  curnbd <- order.beta.increasing[i]
  cury <- temperature[curnbd,]
  linepoints.ols <- nbd.intercept.year1.ols[curnbd]+beta.3.nbd[curnbd]*(1:num.year)
  linepoints.shrink <- nbd.intercept.year1.shrink[curnbd]+beta.bayes3.nbd[curnbd]*(1:num.year)
  temp.frame <- data.frame(yearvec,cury,linepoints.ols,linepoints.shrink)
  g <- ggplot(data = temp.frame, aes(x = yearvec, y = cury)) 
  g <- g + labs(x ='Year', y='Temperature',title=phillymap$NAME[curnbd])
  g <- g + geom_point()
  g <- g + geom_line(aes(x = yearvec, y = linepoints.ols),data = temp.frame,col="red",lwd=1.25)
  g <- g + geom_line(aes(x = yearvec, y = linepoints.shrink),data = temp.frame,col="blue",lwd=1.25)
  plot_list[[i]] <- g
}
grid.arrange(plot_list[[1]],plot_list[[2]],plot_list[[3]],plot_list[[4]],plot_list[[5]],plot_list[[6]],plot_list[[7]],plot_list[[8]],plot_list[[9]],plot_list[[10]],
             nrow=5,ncol=2)
dev.off()

#########################################################################################
####  Model 3: Scatterplot and Regression of Temperature Trend on Temperature Level  ####
#########################################################################################

temp.frame <- data.frame(temperature.level.nbd,beta.3.nbd)
g.trend.on.temp <- ggplot(data = temp.frame, aes(x = temperature.level.nbd, y = beta.3.nbd))
g.trend.on.temp <- g.trend.on.temp + geom_point(col="black")
g.trend.on.temp <- g.trend.on.temp + geom_smooth(method=lm,col="red")
g.trend.on.temp <- g.trend.on.temp + labs(x ='Temperature Level', y='Trend over Time in Temperature',title=NULL)
g.trend.on.temp  

summary(lm(beta.3.nbd~temperature.level.nbd))

> summary(lm(beta.3.nbd~temperature.level.nbd))

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)           -3.694495   0.378033  -9.773  < 2e-16 ***
  temperature.level.nbd  0.037445   0.004124   9.080 4.54e-16 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.1911 on 156 degrees of freedom
Multiple R-squared:  0.3458,	Adjusted R-squared:  0.3416 
F-statistic: 82.45 on 1 and 156 DF,  p-value: 4.544e-16

#### Significant positive relationship suggests that 
#### nbds with highest temperature levels are the ones seeing largest increases 
#### (though only some of the decreases are large enough to be significant)

#### Nearly identical results from using Bayesian shrinkage coefficients instead below

temp.frame <- data.frame(temperature.level.nbd,beta.bayes3.nbd)
g.trend.on.temp <- ggplot(data = temp.frame, aes(x = temperature.level.nbd, y = beta.bayes3.nbd))
g.trend.on.temp <- g.trend.on.temp + geom_point(col="black")
g.trend.on.temp <- g.trend.on.temp + geom_smooth(method=lm,col="red")
g.trend.on.temp <- g.trend.on.temp + labs(x ='Temperature Level', y='Trend over Time in Temperature',title=NULL)
g.trend.on.temp  

summary(lm(beta.bayes3.nbd~temperature.level.nbd))

>summary(lm(beta.bayes3.nbd~temperature.level.nbd))
Call:
  lm(formula = beta.bayes3.nbd ~ temperature.level.nbd)

Residuals:
  Min       1Q   Median       3Q      Max 
-0.42375 -0.11472 -0.00915  0.10904  0.41554 

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)           -3.400687   0.348916  -9.746  < 2e-16 ***
  temperature.level.nbd  0.034245   0.003806   8.997 7.48e-16 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.1764 on 156 degrees of freedom
Multiple R-squared:  0.3416,	Adjusted R-squared:  0.3374 
F-statistic: 80.95 on 1 and 156 DF,  p-value: 7.479e-16



#########################################################################################
####  Model 3: Scatterplot and Regression of Temperature Trend on Vegetation Level   ####
#########################################################################################

temp.frame <- data.frame(vegetation.level.nbd,beta.3.nbd)
g.trend.on.veg <- ggplot(data = temp.frame, aes(x = vegetation.level.nbd, y = beta.3.nbd))
g.trend.on.veg  <- g.trend.on.veg  + geom_point(col="black")
g.trend.on.veg  <- g.trend.on.veg  + geom_smooth(method=lm,col="red")
g.trend.on.veg  <- g.trend.on.veg  + labs(x ='Vegetation Level', y='Trend over Time in Temperature',title=NULL)
g.trend.on.veg

summary(lm(beta.3.nbd~vegetation.level.nbd))

> summary(lm(beta.5.nbd~vegetation.level.nbd))

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)          -0.06534    0.04875  -1.340    0.182    
vegetation.level.nbd -0.53898    0.12274  -4.391 2.07e-05 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.2229 on 156 degrees of freedom
Multiple R-squared:   0.11,	Adjusted R-squared:  0.1043 
F-statistic: 19.28 on 1 and 156 DF,  p-value: 2.07e-05


#### Significant negative relationship between vegetation level and the trend in temperature over time 
#### ie. nbds with high vegetation are more likely to have decreasing temperatures over time 

#### Nearly identical results from using Bayesian shrinkage coefficients instead below

temp.frame <- data.frame(vegetation.level.nbd,beta.bayes3.nbd)
g.trend.on.veg <- ggplot(data = temp.frame, aes(x = vegetation.level.nbd, y = beta.bayes3.nbd))
g.trend.on.veg  <- g.trend.on.veg  + geom_point(col="black")
g.trend.on.veg  <- g.trend.on.veg  + geom_smooth(method=lm,col="red")
g.trend.on.veg  <- g.trend.on.veg  + labs(x ='Vegetation Level', y='Trend over Time in Temperature',title=NULL)
g.trend.on.veg

summary(lm(beta.bayes3.nbd~vegetation.level.nbd))

> summary(lm(beta.bayes3.nbd~vegetation.level.nbd))

Call:
  lm(formula = beta.bayes3.nbd ~ vegetation.level.nbd)

Residuals:
  Min       1Q   Median       3Q      Max 
-0.52693 -0.13447 -0.00975  0.12700  0.55123 

Coefficients:
  Estimate Std. Error t value Pr(>|t|)    
(Intercept)          -0.08194    0.04489  -1.825   0.0699 .  
vegetation.level.nbd -0.49222    0.11303  -4.355  2.4e-05 ***
  ---
  Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Residual standard error: 0.2052 on 156 degrees of freedom
Multiple R-squared:  0.1084,	Adjusted R-squared:  0.1027 
F-statistic: 18.96 on 1 and 156 DF,  p-value: 2.403e-05


###########################################################################
####  Combined Scatterplots of Trends on Temperature and Vegetation    ####
###########################################################################

### using OLS coefficients for these plots 

pdf(file="plot.20260801.trends.on.temp.and.veg.pdf",width=8,height=4)  
plot_list <- vector("list", length = 2)
plot_list[[1]] <- g.trend.on.temp
plot_list[[2]] <- g.trend.on.veg
grid.arrange(plot_list[[1]],plot_list[[2]],
             top=NULL,nrow=1,ncol=2)  
dev.off()

  
###########################################################################
####  Categorical comparison of vegetation level vs temperature trend  ####
###########################################################################

veg.level <- rep("High",num.nbd)
veg.level[vegetation.level.nbd < quantile(vegetation.level.nbd,c(0.333,0.666))[2]] <- "Med"
veg.level[vegetation.level.nbd < quantile(vegetation.level.nbd,c(0.333,0.666))[1]] <- "Low"
summary(as.factor(veg.level))

> summary(as.factor(veg.level))
High  Low  Med 
53   53   52 

temp.trend.sig <- rep("Dec",num.nbd)
temp.trend.sig[beta.3.nbd.labels=="Sig Decreasing"] <- "SigDec"
temp.trend.sig[beta.3.nbd.labels=="Increasing"] <- "Inc"
summary(as.factor(temp.trend.sig))

table(veg.level,temp.trend.sig)
> table(veg.level,temp.trend.sig)
          temp.trend.sig
veg.level Dec Inc SigDec
    High  31   4     18
    Low   39   8      6
    Med   36  10      6

### Using OLS estimates, high vegetation nbds are 3 times as likely (18/53) to have had
### significant decreases in temperatures compared to low vegetation nbds (6/53)

prop.test(c(18,6),c(53,53))

> prop.test(c(18,6),c(53,53))
2-sample test for equality of proportions with continuity correction

data:  c(18, 6) out of c(53, 53)
X-squared = 6.5173, df = 1, p-value = 0.01068
alternative hypothesis: two.sided
95 percent confidence interval:
  0.05414493 0.39868526
sample estimates:
  prop 1    prop 2 
0.3396226 0.1132075 

### 18/53 vs 6/53 is a significant difference in proportions


##### Repeating with Bayesian Shrinakge coefficients
temp.trend.sig.bayes <- rep("Dec",num.nbd)
temp.trend.sig.bayes[beta.bayes3.nbd.labels=="Sig Decreasing"] <- "SigDec"
temp.trend.sig.bayes[beta.bayes3.nbd.labels=="Increasing"] <- "Inc"
summary(as.factor(temp.trend.sig.bayes))

table(veg.level,temp.trend.sig.bayes)

> table(veg.level,temp.trend.sig.bayes)
temp.trend.sig.bayes
veg.level Dec Inc SigDec
High  34   3     16
Low   43   8      2
Med   41   8      3

### Using Bayesian shrinkage estimates, high vegetation nbds are 8 times as likely (16/53) to have had
### significant decreases in temperatures compared to low vegetation nbds (2/53)

prop.test(c(16,2),c(53,53))


2-sample test for equality of proportions with continuity correction

data:  c(16, 2) out of c(53, 53)
X-squared = 11.309, df = 1, p-value = 0.0007712
alternative hypothesis: two.sided
95 percent confidence interval:
  0.1114652 0.4168367
sample estimates:
  prop 1     prop 2 
0.30188679 0.03773585 

#### 16/53 vs 2/53 is an even more significant difference.  
#### Association seems even stronger using shrinkage coefficients


#### Summary of Categorical Comparisons: 
#### Strong association between vegetation level and change in temperature over time. 
#### Association seems even stronger using shrinkage coefficients.   
#### Nbds with the highest vegetation are 3 times (or 8 times if using shrinkage coefficients) 
#### more likely to see significant decreases in temperature compared with nbds with the lowest vegetation.



###############################################################
####  Estimating Nbd-Specific Linear Trends in Vegetation  ####
###############################################################

temp <- abs(vegetation.level.nbd-mean(vegetation.level.nbd))
which(temp==min(temp))
> which(temp==min(temp))
[1] 52

Y <- NULL
year <- NULL
nbd <- NULL
for (i in 1:158){
  Y <- c(Y,t(t(vegetation[i,])))
  curmatrix <- matrix(0,nrow=num.year,ncol=158)
  curmatrix[,i] <- 1:num.year
  year <- rbind(year,curmatrix) 
  curmatrix <- matrix(0,nrow=num.year,ncol=158)
  curmatrix[,i] <- rep(1,num.year)
  nbd <- rbind(nbd,curmatrix) 
}
nbd[,52] <- rep(0,158*num.year)

model.vegetation <- lm(Y~nbd+year)
summary(model.vegetation)

alpha.veg.global <- model.vegetation$coef[1]
alpha.veg.nbd <- model.vegetation$coef[2:159]
alpha.veg.nbd[52] <- 0
beta.veg.nbd <- model.vegetation$coef[160:317]

beta.veg.pos <- rep(F,158)
beta.veg.pos[beta.veg.nbd > 0] <- T 
beta.veg.pvalue <- summary(model.vegetation)$coefficients[159:316,4]
beta.veg.sig <- rep(F,158)
beta.veg.sig[beta.veg.pvalue < 0.05] <- T
table(beta.veg.pos,beta.veg.sig)

> table(beta.veg.pos,beta.veg.sig)
beta.veg.sig
beta.veg.pos FALSE TRUE
FALSE    81   14
TRUE     60    3

#### Note that have less significant slopes compared to vegetation trends analysis
#### probably due to holding out 2023 for model evaluation


##############################################################################
#### Model 3: Association between Temperature Trend and Vegetation Trend  ####
##############################################################################

table(beta.veg.pos,beta.3.pos)

table(beta.veg.pos,beta.3.pos)
beta.3.pos
beta.veg.pos FALSE TRUE
FALSE    80   15
TRUE     56    7

15/(15+80)      
7/(7+56)    
prop.test(c(15,7),c(95,63))

> prop.test(c(15,7),c(95,63))
2-sample test for equality of proportions with continuity correction
data:  c(15, 7) out of c(95, 63)
X-squared = 0.35647, df = 1, p-value = 0.5505
alternative hypothesis: two.sided
95 percent confidence interval:
  -0.07318149  0.16674874
sample estimates:
  prop 1    prop 2 
0.1578947 0.1111111 

### Nbds with decreasing vegetation are more likely (0.16 vs 0.11) to have experienced 
### an increase in temperature (using OLS time trends), but this is not a significant difference

#### Repeating using shrinkage coefficients instead

table(beta.veg.pos,beta.bayes3.pos)

> table(beta.veg.pos,beta.bayes3.pos)
beta.bayes3.pos
beta.veg.pos FALSE TRUE
FALSE    81   14
TRUE     58    5

14/(14+81)      
5/(5+58)    
prop.test(c(14,5),c(95,63))

> 14/(14+81)      
[1] 0.1473684
> 5/(5+58)    
[1] 0.07936508
> prop.test(c(14,5),c(95,63))

2-sample test for equality of proportions with continuity correction

data:  c(14, 5) out of c(95, 63)
X-squared = 1.0754, df = 1, p-value = 0.2997
alternative hypothesis: two.sided
95 percent confidence interval:
  -0.04284943  0.17885611
sample estimates:
  prop 1     prop 2 
0.14736842 0.07936508 


### Nbds with decreasing vegetation are more likely (0.15 vs 0.08) to have experienced 
### an increase in temperature (using Bayesian time trends), but this is still not a significant difference


veg.trend.sig <- rep("Stable",num.nbd)
for (i in 1:num.nbd){
  if (beta.veg.pos[i]==T && beta.veg.sig[i]==T){
    veg.trend.sig[i] <- "SigInc"
  }
  if (beta.veg.pos[i]==F && beta.veg.sig[i]==T){
    veg.trend.sig[i] <- "SigDec"
  }
}
summary(as.factor(veg.trend.sig))

> summary(as.factor(veg.trend.sig))
SigDec SigInc Stable 
14      3    141 

table(veg.trend.sig,temp.trend.sig)
> table(veg.trend.sig,temp.trend.sig)
temp.trend.sig
veg.trend.sig Dec Inc SigDec
SigDec  12   2      0
SigInc   1   0      2
Stable  93  20     28

table(veg.trend.sig,temp.trend.sig.bayes)

> table(veg.trend.sig,temp.trend.sig.bayes)
temp.trend.sig.bayes
veg.trend.sig Dec Inc SigDec
SigDec  12   2      0
SigInc   1   0      2
Stable 105  17     19

### There are only 3 nbds with significantly increasing vegetation, 
### and 2/3 of those neighborhoods (Port Richmond, Airport) had significant decreases in temperature.  
### The other nbd (Haverford North) had a non-significant decrease in temperature.
### This is same regardless of using OLS or shrinkage estimates

### Overall summary of examining nbd-specific time trends in temperature:
###  - strong association between vegetation level and changes in temperature over time, 
###  - weak association between changes in vegetation over time and changes in temperature over time


~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ~~~~~ CURRENT STOPPING POINT IN UPDATED LONGITUDINAL ANALYSIS
~~~~~
  ~~~~~
  ~~~~~   TODO ITEM: Bayesian shrinkage for GWR (spatial) model
~~~~~      - random nbd-specific time trends, random global intercept, vegetation and water coefficients 
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  
  CURRENT TODO: additional examination of time trends (and move after all model comparisons)


~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  ~~~~~ UPDATE CODE BELOW AS I RUN THROUGH THESE EXAMINATIONS AGAIN WHILE CONSIDERING SHRINKAGE COEFFICIENTS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  