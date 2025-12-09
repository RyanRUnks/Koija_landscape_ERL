##########################################
##########################################
##########################################
##########################################

###setsample size
log_sample_n<-50
##########################################
##########################################

library(sp)
library(sf)
library(MASS)
library(gtsummary)
library(terra)
library(rgeoda)
library(writexl)
library(vcd)
library(plyr)
library(stringr)
library(bootStepAIC)
library(geostan)
library(ggplot2)
library(spdep)
library(glmmTMB)
library(DHARMa)
library(spaMM)
library(performance)
library(lme4)
library(ggstatsplot)
library(regclass)
library(lmtest)


.GlobalEnv$main_directory<-"....SET YOUR DIRECTORY"
setwd(paste(main_directory,"/Koija_landscape_ERL",sep=""))

####import raster data
chirps_monthly_path<-paste(main_directory,"/Data", "/KENYA_CHIRPS_CORE_FILES/CHIRPSmonth1981",sep="")
change_WH_ras<- terra::rast(paste(main_directory,"/Data", "/change_WH_ras.tif",sep=""))
landforms_names<- terra::rast(paste(main_directory,"/Data","/landforms_names.tif",sep=""))
landuse_names<- terra::rast(paste(main_directory,"/Data","/landuse_names.tif",sep=""))
Class_1987<- terra::rast(paste(main_directory,"/Data","/Class_1987.tif",sep=""))
change_H_ras<- terra::rast(paste(main_directory,"/Data","/change_H_ras.tif",sep=""))
change_W_ras <- terra::rast(paste(main_directory,"/Data","/change_W_ras.tif",sep=""))
Vertisol<-terra::rast(paste(main_directory,"/Data","/Vertisol.tif",sep=""))
rain_numeric<-terra::rast(paste(main_directory,"/Data","/rain_layer.tif",sep=""))
points <- read_sf(paste(main_directory,"/Data","/ALLHOMESTEADSUPDATED.shp",sep=""))

#prepare data
Vertisol<-crop(Vertisol,landforms_names)
landforms_names_vert<-ifel(Vertisol*landforms_names==20,4,landforms_names)
fs_monthly <- list.files(path=chirps_monthly_path, pattern = "tif$", full.names = TRUE)
chirp.crop <- terra::rast(fs_monthly[1])
chirp.crop <-project(chirp.crop, crs(Class_1987))
chirp.crop <- crop(chirp.crop, Class_1987, snap='out')
avgRAIN<-setValues(chirp.crop, as.character(1:9))
rain_layer<-setValues(Class_1987, as.character(rep(1,127720)))
rain_layer<-terra::extract(avgRAIN,as.points(rain_layer),raw=TRUE)[,2]
rain_layer<-setValues(Class_1987, as.character(round(rain_layer)))


###create layer of distances from homesteads

distances <- distance(landuse_names, points)


#create zones for sampling to ensure even sampling across rainfall gradients 
#as well as across land use zones
in_1<-(ifel(landuse_names==1 |landuse_names==2,NA,landuse_names)*ifel(rain_layer ==2 | rain_layer==5 |rain_layer==6, rain_layer, 0))
in_1<-(ifel(is.na(in_1)|in_1==0,1,in_1)+ifel(ifel(is.na(in_1)|in_1==0,1,in_1)==1,1,0)*rain_layer)
in_1<-(mask(in_1,landuse_names))
summary(as.factor(in_1), maxsum = 50)
in_1<-(subst(in_1, from=c(3,7,9),3))
in_1<-(mask(in_1,Class_1987))


####LOGISTIC MODELS#####################
##########################################
##########################################
##########################################

################################################################################
################################################################################
################################################################################
################################################################################
###1 GLOBAL WOODY ENCROACHMENT MODEL
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-mask(in_1,ifel(change_W_ras<0,NA,1))
in_2<-as.factor((landforms_names_vert*100)+in_2)
summary(as.factor(in_2), maxsum = 50)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names_vert,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(change_W_ras,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Woody_change[LOGISTIC_WL_DB$Woody_change >= 2] <- 1
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-as.factor(LOGISTIC_WL_DB$Rain)
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-as.factor(LOGISTIC_WL_DB$Woody_change)
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "+"), sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "+"), sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"), sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"), sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"), sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                          collapse = "*"), sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "*"), sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "*"), sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "*"), sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "*"), sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}

extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))
AIC_min

###select best fitting model 
x<-".... add best fitting model here"
models_list[[x]]
logit_fin<-modellymodels[[x]]

summary(logit_fin)
nout_1<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t1<-tbl_regression(logit_fin, exponentiate = TRUE)
t1<-t1|>bold_p()
t1

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[3],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[4],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[6],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[2],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[3],
                                          collapse = "+"),"+ (1|Landform_zone) + Matern(1 | x + y)", sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[6],
                                          collapse = "+"),"+ (1|Landform_zone) + Matern(1 | x + y)", sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"),"+ (1|Landform_zone) + Matern(1 | x + y)", sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[3],
                                          collapse = "+"),"+ (1|Rain) + Matern(1 | x + y)", sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[6],
                                          collapse = "+"),"+ (1|Rain) + Matern(1 | x + y)", sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"),"+ (1|Rain) + Matern(1 | x + y)", sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"),"+ (1|Landform_zone) + Matern(1 | x + y)", sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                         collapse = "+"),"+ (1|Rain) + Matern(1 | x + y)", sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28)

models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}

###functions for AIC / model selection
extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}
autocorr_func<-function (mod_x) {
  LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(mod_x$data))],residuals(mod_x))
  LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
  LOG_DF<-as.data.frame(LOG_DF)
  colnames(LOG_DF)[3]<-"Residuals"
  Koija.poly.sub <- LOG_POINTS2
  dummy<-sf::st_as_sf(LOG_POINTS2)
  coords<-dummy$geometry
  IDs<-row.names(as(Koija.poly.sub, "data.frame"))
  koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
  koija_kd1_w<- nb2listw(koija_kd1)
  dummy<-moran.test(residuals(mod_x), koija_kd1_w)
  c(dummy$p.value,dummy$estimate[1])
}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]
AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))


####################################################################################

models_list[[x]]
spat_logit<-modellymodels[[x]]

nout_1_spat<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t1_spat<-tbl_regression(spat_logit)
t1_spat<-t1_spat|>bold_p()
t1_spat

library(effects)
eff <- effects::effect("Landform_zone:Distance", spat_logit)
eff_df <- as.data.frame(eff)
names(eff_df) <- c("Landforms", "Distance", "fit", "se", "lower", "upper")
ggplot(eff_df, aes(x = Distance, y = fit, color = Landforms, group = Landforms)) +
  geom_point(aes(shape = Landforms), size = 5) +
  geom_line(aes(linetype = Landforms)) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 3) +
  labs(y = "Predicted Outcome", title = "Interaction Effect of Landforms and Settlement Distance") +
  theme_minimal()

summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)
ggcoefstats(spat_logit,exclude.intercept = TRUE) +
  ggplot2::scale_y_discrete(labels = c("Streams and valleys", "Uplands", "Vertisol soils","Settlement distance","Streams and valleys * distance","Uplands * distance", "Vertisol soils * distance" ))
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)

################################################################################
################################################################################
################################################################################
################################################################################
#2 VERTISOL EXCLUDED
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-mask(in_1,ifel(change_W_ras<0,NA,1))
in_2<-as.factor((ifel(landforms_names_vert==4,NA,landforms_names_vert)*100)+in_2)
summary(as.factor(in_2), maxsum = 50)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names_vert,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(change_W_ras,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Woody_change[LOGISTIC_WL_DB$Woody_change >= 2] <- 1
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-as.numeric(LOGISTIC_WL_DB$Rain)
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-as.factor(LOGISTIC_WL_DB$Woody_change)
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "+"), sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "+"), sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"), sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"), sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"), sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                          collapse = "*"), sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "*"), sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "*"), sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "*"), sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "*"), sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}
extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

logit_fin<-modellymodels[[x]]

summary(logit_fin)
nout_2<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t2<-tbl_regression(logit_fin, exponentiate = TRUE)
t2<-t2|>bold_p()
t2

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}


extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]
AIC_min
AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))


####################################################################################

models_list[[x]]
spat_logit<-modellymodels[[x]]

nout_2_spat<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t2_spat<-tbl_regression(spat_logit, exponentiate = TRUE)
t2_spat<-t2_spat|>bold_p()
t2_spat

summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)

ggcoefstats(spat_logit,exclude.intercept = TRUE) +
  ggplot2::scale_y_discrete(labels = c("Streams and valleys", "Uplands", "Settlement distance"))
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)


################################################################################
################################################################################
################################################################################
################################################################################
#3 VERTISOL ONLY
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-mask(in_1,ifel(change_W_ras<0,NA,1))
in_2<-as.factor((ifel(landforms_names_vert==4,1,NA)*100)+in_2)
summary(as.factor(in_2), maxsum = 50)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names_vert,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(change_W_ras,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Woody_change[LOGISTIC_WL_DB$Woody_change >= 2] <- 1
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-as.numeric(LOGISTIC_WL_DB$Rain)
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-as.factor(LOGISTIC_WL_DB$Woody_change)
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "*"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "*"), sep = ""))
models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9)

models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}
extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))


logit_fin<-modellymodels[[x]]

summary(logit_fin)
nout_3<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t3<-tbl_regression(logit_fin, exponentiate = TRUE)
t3<-t3|>bold_p()
t3

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+")," + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                          collapse = "*")," + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"),"  + (1|Rain) + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"),"  + (1|Rain) + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[5], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+"),"  + (1|Rain) + Matern(1 | x + y)", sep = ""))


models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}


extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]
AIC_min
AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))


####################################################################################

models_list[[x]]
spat_logit<-modellymodels[[x]]

nout_3_spat<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t3_spat<-tbl_regression(spat_logit, exponentiate = TRUE)
t3_spat<-t3_spat|>bold_p()
t3_spat

summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)

ggcoefstats(spat_logit,exclude.intercept = TRUE) +
  ggplot2::scale_y_discrete(labels = c("Streams and valleys", "Uplands", "Vertisol soils","Settlement distance","Streams and valleys * distance","Uplands * distance", "Vertisol soils * distance" ))
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)

################################################################################
################################################################################
################################################################################
################################################################################


tbl_merge_ex1 <-
  tbl_merge(
    tbls = list(t1,t2,t3),
    tab_spanner = c(paste("**(a) Woody increase patterns with no exclusions or stratification**,","N=",nout_1),paste("**(b) Woody increase patterns on luvisol soils only**,","N=",nout_2),
                    paste("**\\(c\\) Woody increase patterns on vertisol soils only**,","N=",nout_3))
  )
tbl_merge_ex1

Sys.setenv(CHROMOTE_CHROME = "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
gt::gtsave(as_gt(tbl_merge_ex1), file = "tbl_merge_ex1.png")

tbl_merge_ex1 %>%
  gtsummary::as_tibble()%>% 
  writexl::write_xlsx(., "tbl_merge_ex1.xlsx")


tbl_merge_ex1_spat <-
  tbl_merge(
    tbls = list(t1_spat,t2_spat,t3_spat),
    tab_spanner = c(paste("**(a) Woody increase patterns with no exclusions**,","N=",nout_1_spat),paste("**(b) Woody increase patterns on luvisol soils only**,","N=",nout_2_spat),
                    paste("**\\(c\\) Woody increase patterns on vertisol soils only**,","N=",nout_3_spat))
  )
tbl_merge_ex1_spat

Sys.setenv(CHROMOTE_CHROME = "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
gt::gtsave(as_gt(tbl_merge_ex1_spat), file = "tbl_merge_ex1_spat.png")

tbl_merge_ex1_spat %>%
  gtsummary::as_tibble()%>% 
  writexl::write_xlsx(., "tbl_merge_ex1_spat.xlsx")

################################################################################
################################################################################
################################################################################
################################################################################
###4) GLOBAL HERBACEOUS CHANGE MODEL
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-as.factor((landforms_names_vert*100)+in_1)
plot(in_2)
summary(as.factor(in_2), maxsum = 50)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)
plot(LOG_POINTS)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names_vert,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(change_W_ras,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-as.numeric(LOGISTIC_WL_DB$Rain)
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-(-1)*as.numeric(LOGISTIC_WL_DB$Woody_change)
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)
LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB<- na.omit(LOGISTIC_WL_DB)

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"), sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"), sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"), sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"), sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"), sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"), sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"), sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"), sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"), sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"), sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"), sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"), sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"), sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"), sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"), sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}
extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

logit_fin<-modellymodels[[x]]

nout_4_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t4_herb<-tbl_regression(logit_fin, exponentiate = TRUE)
t4_herb<-t4_herb|>bold_p()
t4_herb

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}

extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]
AIC_min

AIC_min[25,1]<-NA
AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))


####################################################################################

models_list[[x]]
spat_logit<-modellymodels[[x]]

nout_4_spat_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t4_spat_herb<-tbl_regression(spat_logit, exponentiate = TRUE)
t4_spat_herb<-t4_spat_herb|>bold_p()
t4_spat_herb

summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)

ggcoefstats(spat_logit,exclude.intercept = TRUE) +
  ggplot2::scale_y_discrete(labels = c("Streams and valleys",
                                       "Settlement distance"))
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)

################################################################################
################################################################################
################################################################################
################################################################################
###5)TEST FOR HERB DECREASE IN PIXELS WITH NO WOODY CHANGE (VERTISOL EXCLUDED)
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-mask(in_1,ifel(change_W_ras==0,1,NA))
in_2<-as.factor((ifel(landforms_names_vert==4,NA,landforms_names_vert)*100)+in_2)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names_vert,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(change_W_ras,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-as.numeric(LOGISTIC_WL_DB$Rain)
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-as.numeric(LOGISTIC_WL_DB$Woody_change)
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"), sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"), sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"), sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"), sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"), sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"), sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"), sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"), sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"), sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"), sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"), sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"), sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"), sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"), sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula31 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                          collapse = "*"), sep = ""))
model.formula32 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "*"), sep = ""))
model.formula33 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "*"), sep = ""))
model.formula34 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "*"), sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30,
               model.formula31,model.formula32,model.formula33,model.formula34)

####exclude models that included woody change
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}
extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

logit_fin<-modellymodels[[x]]

nout_5_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t5_herb<-tbl_regression(logit_fin, exponentiate = TRUE)
t5_herb<-t5_herb|>bold_p()
t5_herb

LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula31 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))
model.formula32 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))
model.formula33 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "*"),"  + Distance + Matern(1 | x + y)", sep = ""))
model.formula34 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))


models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30,
               model.formula31,model.formula32,model.formula33,model.formula34)
####exclude models that included woody change
models_list<-models_list[c(1,2,3,5,6,7,9,10,12,14,16,18,20,23,27)]

modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}


extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]
AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))


####################################################################################

models_list[[x]]
spat_logit<-modellymodels[[x]]


nout_5_spat_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t5_spat_herb<-tbl_regression(spat_logit)
t5_spat_herb<-t5_spat_herb|>bold_p()
t5_spat_herb

summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)

ggcoefstats(spat_logit,exclude.intercept = TRUE) +
  ggplot2::scale_y_discrete(labels = c("Streams and valleys", "Uplands"))
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)

################################################################################
################################################################################
################################################################################
################################################################################
#6) TEST HERB CHANGE WHERE WOODY DECREASE
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-(mask(in_1,ifel(change_W_ras>0,NA,1)))
in_2<-as.factor((ifel(landforms_names_vert==4,NA,landforms_names_vert)*100)+in_2)
summary(as.factor(in_2), maxsum = 50)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names_vert,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(change_W_ras,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-scale(as.numeric(LOGISTIC_WL_DB$Rain))
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-(as.numeric(LOGISTIC_WL_DB$Woody_change))
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"), sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"), sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"), sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"), sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"), sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"), sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"), sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"), sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"), sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"), sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"), sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"), sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"), sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"), sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula31 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                          collapse = "*"), sep = ""))
model.formula32 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "*"), sep = ""))
model.formula33 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "*"), sep = ""))
model.formula34 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "*"), sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30,
               model.formula31,model.formula32,model.formula33,model.formula34)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}

extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

logit_fin<-modellymodels[[x]]

nout_6_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t6_herb<-tbl_regression(logit_fin, exponentiate = TRUE)
t6_herb<-t6_herb|>bold_p()
t6_herb

LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula31 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))
model.formula32 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))
model.formula33 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "*"),"  + Distance + Matern(1 | x + y)", sep = ""))
model.formula34 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30,
               model.formula31,model.formula32,model.formula33,model.formula34)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}


extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]

AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

models_list[[x]]
spat_logit<-modellymodels[[x]]
sims <- simulateResiduals(spat_logit)
plot(sims)

nout_6_spat_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t6_spat_herb<-tbl_regression(spat_logit, exponentiate = TRUE)
t6_spat_herb<-t6_spat_herb|>bold_p()
t6_spat_herb

summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)

ggcoefstats(spat_logit,exclude.intercept = TRUE) +
  ggplot2::scale_y_discrete(labels = c("Low livestock use", "Settlements", 
                                       "Year-round grazing","Woody change","Low livestock use * Woody change","Settlements * Woody change", "Year-round grazing * Woody change" ))
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)

################################################################################
################################################################################
################################################################################
################################################################################
#7) TEST HERB CHANGE WHERE WOODY INCREASE
################################################################################
################################################################################
################################################################################
################################################################################

in_2<-(mask(in_1,ifel(change_W_ras<0,NA,1)))
in_2<-as.factor((ifel(landforms_names_vert==4,NA,landforms_names_vert)*100)+in_2)
plot(as.factor(in_2))
summary(as.factor(in_2), maxsum = 50)
LOG_POINTS<-terra::spatSample(in_2, log_sample_n, method="stratified",as.points=TRUE)
plot(LOG_POINTS)

LOGISTIC_WL_DB<-terra::extract(ifel(change_H_ras >=0, 1, 0),LOG_POINTS,raw=TRUE)[,2]
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.numeric(as.character(terra::extract(rain_numeric,LOG_POINTS)[,2])))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landuse_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,as.character(terra::extract(landforms_names,LOG_POINTS)[,2]))
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(change_W_ras,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-cbind(LOGISTIC_WL_DB,terra::extract(distances,LOG_POINTS)[,2])
LOGISTIC_WL_DB<-as.data.frame(LOGISTIC_WL_DB)
colnames(LOGISTIC_WL_DB)<-c("Herb_change","Rain","Landuse_zone","Landform_zone","Woody_change","Distance")
LOGISTIC_WL_DB$Herb_change<-as.factor(LOGISTIC_WL_DB$Herb_change)
LOGISTIC_WL_DB$Rain<-as.numeric(LOGISTIC_WL_DB$Rain)
LOGISTIC_WL_DB$Landuse_zone<-as.factor(LOGISTIC_WL_DB$Landuse_zone)
LOGISTIC_WL_DB$Landform_zone<-as.factor(LOGISTIC_WL_DB$Landform_zone)
LOGISTIC_WL_DB$Woody_change<-(-1)*as.numeric(LOGISTIC_WL_DB$Woody_change)
LOGISTIC_WL_DB$Distance<-as.numeric(LOGISTIC_WL_DB$Distance)

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"), sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"), sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"), sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"), sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"), sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"), sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"), sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"), sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"), sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                          collapse = "+"), sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "+"), sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                          collapse = "+"), sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "+"), sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                          collapse = "+"), sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "+"), sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                          collapse = "+"), sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                          collapse = "+"), sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                          collapse = "+"), sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                          collapse = "+"), sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                          collapse = "+"), sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                          collapse = "+"), sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                          collapse = "+"), sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                          collapse = "+"), sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                          collapse = "+"), sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                          collapse = "+"), sep = ""))
model.formula31 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                          collapse = "*"), sep = ""))
model.formula32 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                          collapse = "*"), sep = ""))
model.formula33 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                          collapse = "*"), sep = ""))
model.formula34 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "*"), sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30,
               model.formula31,model.formula32,model.formula33,model.formula34)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  logit_fin <-glm(models_list[[x]], data = LOGISTIC_WL_DB, family = "binomial"(link = "logit"))
  modellymodels<-c(modellymodels, list(logit_fin))
}
extractAIC_cust<-function (x) {AIC(x)[1]}
collin_cust<-function (x) {if(length(x$terms[[3]])<3){1}else{max(check_collinearity(x)$VIF)}}
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)))
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

logit_fin<-modellymodels[[x]]
nout_7_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t7_herb<-tbl_regression(logit_fin, exponentiate = TRUE)
t7_herb<-t7_herb|>bold_p()
t7_herb

LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(names(logit_fin$residuals))],logit_fin$residuals)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)

LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)

# #calculate moran's i
moran.test(logit_fin$residuals, koija_kd1_w)

#calculate variance inflation factors
VIF(logit_fin)
#calculate Breusch-Pagan
bptest(logit_fin)
par(mfrow=c(2,2)) # init 4 charts in 1 panel
plot(logit_fin)

################################################################################
######move on to spatial regression model
################################################################################

LOGISTIC_WL_DB$x <- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,1])
LOGISTIC_WL_DB$y<- scale(st_coordinates(sf::st_as_sf(LOG_POINTS))[,2])
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB
LOGISTIC_WL_DB2<- na.omit(LOGISTIC_WL_DB2)
LOGISTIC_WL_DB2<-LOGISTIC_WL_DB2[complete.cases(LOGISTIC_WL_DB2), ]
LOGISTIC_WL_DB2<- data.frame(LOGISTIC_WL_DB2)

#################################################################################

model.formula1 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[2],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[3],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[4],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[5],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[6],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula21 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula22 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula23 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula24 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula25 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula26 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula27 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula28 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,4,5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula29 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,4,5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula30 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,3,4,5,6)],
                                         collapse = "+"),"  + Matern(1 | x + y)", sep = ""))
model.formula31 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(2,5)],
                                         collapse = "*"),"  + Matern(1 | x + y)", sep = ""))
model.formula32 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(3,5)],
                                         collapse = "*"),"  + Matern(1 | x + y)", sep = ""))
model.formula33 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                   paste(colnames(LOGISTIC_WL_DB2)[c(4,5)],
                                         collapse = "*"),"  + Distance + Matern(1 | x + y)", sep = ""))
model.formula34 <- as.formula(paste(colnames(LOGISTIC_WL_DB2)[1], "~",
                                    paste(colnames(LOGISTIC_WL_DB2)[c(5,6)],
                                          collapse = "*"),"  + Matern(1 | x + y)", sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,model.formula15,
               model.formula16,model.formula17,model.formula18,model.formula19,model.formula20,
               model.formula21,model.formula22,model.formula23,model.formula24,model.formula25,
               model.formula26,model.formula27,model.formula28,model.formula29,model.formula30,
               model.formula31,model.formula32,model.formula33,model.formula34)
models_list
modellymodels<-list()
for(x in 1:length(models_list)){
  spatialmodel2<-fitme(models_list[[x]],
                       data = LOGISTIC_WL_DB2, family = binomial(link = "logit"),
                       control.HLfit=list(NbThreads=max(8, 1L)),method="PQL")
  gc()
  modellymodels<-c(modellymodels, list(spatialmodel2))
}


extractAIC_cust<-function (x) {extractAIC(x)[2]}
collin_cust<-function (x) {if(length(x$main_terms_info$fixef_terms[[3]])<=1){1}else{max(check_collinearity(x)$VIF)}}

temp_auto<-unlist(lapply(modellymodels,autocorr_func))
AIC_min<-cbind(unlist(lapply(modellymodels,extractAIC_cust)),
               unlist(lapply(modellymodels,collin_cust)),
               temp_auto[seq_along(temp_auto) %% 2 != 0],
               temp_auto[seq_along(temp_auto) %% 2 == 0])
rownames(AIC_min)<-1:dim(AIC_min)[1]
AIC_min
AIC_min[34,1]<-NA
AIC_min[AIC_min[,3]<=0.05]<-NA
AIC_min[AIC_min[,2]>10]<-NA
AIC_min[AIC_min[,2]==-Inf]<-NA
x<-which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))

####################################################################################

models_list[[x]]
spat_logit<-modellymodels[[x]]

nout_7_spat_herb<-length(LOG_POINTS)
theme_gtsummary_journal("jama")
t7_spat_herb<-tbl_regression(spat_logit, exponentiate = TRUE)
t7_spat_herb<-t7_spat_herb|>bold_p()
t7_spat_herb


summary(spat_logit)
check_collinearity(spat_logit)
ggcoefstats(spat_logit,exclude.intercept = TRUE)
extractAIC(spat_logit)
sims <- simulateResiduals(spat_logit)
plot(sims)

#plot residuals
LOG_POINTS2<-cbind(LOG_POINTS[as.numeric(rownames(spat_logit$data))],residuals(spat_logit))
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(LOG_POINTS2$y))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Residuals"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Residuals))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#calculate and plot LISA statistics
w <- shape2mat(sf::st_as_sf(LOG_POINTS2), method = 'knn')
x <- LOG_POINTS2$y
li = geostan::lisa(x, w)
LOG_DF<-cbind(st_coordinates(sf::st_as_sf(LOG_POINTS2)),as.numeric(li$Li))
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[3]<-"Lisa"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=Lisa))+
  scale_colour_gradient2(low= "blue",mid="white", high="red")

#plot classes of LISA relationships
LOG_DF<-cbind(LOG_DF,li$type)
LOG_DF<-as.data.frame(LOG_DF)
colnames(LOG_DF)[4]<-"LisaType"
ggplot(LOG_DF) + geom_point(aes(x=X, y=Y, color=LisaType))

# #calculate moran's i
Koija.poly.sub <- LOG_POINTS2
dummy<-sf::st_as_sf(LOG_POINTS2)
coords<-dummy$geometry
IDs<-row.names(as(Koija.poly.sub, "data.frame"))
koija_kd1<-dnearneigh(coords, 30, 2000, row.names=IDs)
koija_kd1_w<- nb2listw(koija_kd1)
moran.test(residuals(spat_logit), koija_kd1_w)

################################################################################
################################################################################
################################################################################
################################################################################

tbl_merge_ex2 <-
  tbl_merge(
    tbls = list(t4_herb,t5_herb,t6_herb,t7_herb),
    tab_spanner = c(paste("**(a) Herbaceous change with no exclusions or stratification**,","N=",nout_4_herb),
                    paste("**(b) Herbaceous change in pixels where woody cover did not change**,","N=",nout_5_herb), 
                    paste("**\\(c\\) Herbaceous change in pixels where woody cover decreased**,","N=",nout_6_herb),
                    paste("**(d) Herbaceous change in pixels where woody cover increased**,","N=",nout_7_herb))
  )

tbl_merge_ex2 %>%
  gtsummary::as_tibble()%>% 
  writexl::write_xlsx(., "tbl_merge_ex2_herbWC.xlsx")

Sys.setenv(CHROMOTE_CHROME = "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
gt::gtsave(as_gt(tbl_merge_ex2), file = file.path("tbl_merge_ex2_herbWC.png"))

tbl_merge_ex2_spat_herb <-
  tbl_merge(
    tbls = list(t4_spat_herb,t5_spat_herb,t6_spat_herb,t7_spat_herb),
    tab_spanner = c(paste("**(a) Herbaceous change with no exclusions or stratification**,","N=",nout_4_spat_herb),
                    paste("**(b) Herbaceous change in pixels where woody cover did not change**,","N=",nout_5_spat_herb), 
                    paste("**\\(c\\) Herbaceous change in pixels where woody cover did not change or decreased**,","N=",nout_6_spat_herb),
                    paste("**(d) Herbaceous change in pixels where woody cover did not change or increased**,","N=",nout_7_spat_herb))
  )

tbl_merge_ex2_spat_herb

tbl_merge_ex2_spat_herb %>%
  gtsummary::as_tibble()%>% 
  writexl::write_xlsx(., "tbl_merge_ex2_spat_herbWC.xlsx")

Sys.setenv(CHROMOTE_CHROME = "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
gt::gtsave(as_gt(tbl_merge_ex2_spat_herb), file = "tbl_merge_ex2_spat_herbWC.png")


tbl_merge_ex2_spat_herb_just_woody <-
  tbl_merge(
    tbls = list(t5_spat_herb,t6_spat_herb,t7_spat_herb),
    tab_spanner = c(paste("**(a) Herbaceous change in pixels where woody cover did not change**,","N=",nout_5_spat_herb), 
                    paste("**(b)Herbaceous change in pixels where woody cover did not change or decreased**,","N=",nout_6_spat_herb),
                    paste("**\\(c\\)  Herbaceous change in pixels where woody cover did not change or increased**,","N=",nout_7_spat_herb))
  )

tbl_merge_ex2_spat_herb_just_woody

tbl_merge_ex2_spat_herb_just_woody %>%
  gtsummary::as_tibble()%>% 
  writexl::write_xlsx(., "tbl_merge_ex2_spat_herb_just_woodyWC.xlsx")

Sys.setenv(CHROMOTE_CHROME = "C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe")
gt::gtsave(as_gt(tbl_merge_ex2_spat_herb_just_woody), file = "tbl_merge_ex2_spat_herb_just_woodyWC.png")

