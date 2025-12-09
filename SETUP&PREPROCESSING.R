library(zoo)
library(MASS)
library(dlnm)
library(terra)
library(parallelly)
library(future)
library(future.apply)
library(regclass)
library(lmtest)
library(nortest)
library(ggpubr)
library(tidyr)
library(plyr)
library(dplyr)
library(modelsummary)
library(sp)
library(sf)
library(DHARMa)
library(spaMM)
library(performance)
library(RColorBrewer)
library(ggstatsplot)



################################################################################
###IMPORT DATA AND FUNCTIONS FOR LANDSAT TIME SERIES DLM ANALYSIS

chirps_pentad_path<-paste(main_directory,"/Data", "/CHIRPS_PENTAD_2024/chirp.stack.crop1981.rds",sep="")
chirts_tmax_path<-paste(main_directory,"/Data", "/CHIRTS/chirt.tmax.pentad.stack.crop.rds",sep="")
chirps_monthly_path<-paste(main_directory,"/Data", "/KENYA_CHIRPS_CORE_FILES/CHIRPSmonth1981",sep="")
points <- read_sf(paste(main_directory,"/Data","/ALLHOMESTEADSUPDATED.shp",sep=""))

source(paste(main_directory,"/FUNCTIONS.R",sep=""))

change_WH_ras<- terra::rast(paste(main_directory,"/Data", "/change_WH_ras.tif",sep=""))
landforms_names<- terra::rast(paste(main_directory,"/Data","/landforms_names.tif",sep=""))
landuse_names<- terra::rast(paste(main_directory,"/Data","/landuse_names.tif",sep=""))
Class_1987<- terra::rast(paste(main_directory,"/Data","/Class_1987.tif",sep=""))
change_H_ras<- terra::rast(paste(main_directory,"/Data","/change_H_ras.tif",sep=""))
change_W_ras <- terra::rast(paste(main_directory,"/Data","/change_W_ras.tif",sep=""))
Vertisol<-terra::rast(paste(main_directory,"/Data","/Vertisol.tif",sep=""))


####VISUAL EXPLORATION OF LANDSAT NDVI AND NBR TRENDS ACROSS KOIJA

seqqy <- list.dirs(path=paste(main_directory,"/Data","/KOIJA_LANDSAT/",sep=""), full.names = TRUE, recursive = TRUE)[2:152]
daty<-numeric()
for(k in seqqy){
  tempy<-list.files(path=k, pattern = "tif$", full.names = TRUE)[4]
  
  tempy2<-unlist(strsplit(tempy, c("[_]")))[7]
  
  tempy2<-as.Date(tempy2, "%Y%m%d")
  daty<-c(daty,tempy2)
}
seqqy2<-cbind(seqqy,as.numeric(daty))
seqqy2<-as.data.frame(seqqy2)
seqqy2<-seqqy2[order(as.numeric(seqqy2$V2)),]

daty2<-numeric()
landsat_ndvi_stack<-terra::rast()
for(k in seqqy2$seqqy){
  b3<-list.files(path=k, pattern = "tif$", full.names = TRUE)[6]
  b3 <-terra::rast(b3)
  b4<-list.files(path=k, pattern = "tif$", full.names = TRUE)[7]
  b4 <-terra::rast(b4)
  tmp_raster = (b4 - b3) / (b4 + b3)
  #code for SAVI alternate metric
  # tmp_raster = b4-(((b4 - b3) / (b4 + b3 + 0.5))*(1+0.5))
  qa<-list.files(path=k, pattern = "tif$", full.names = TRUE)[10]
  qa <-terra::rast(qa)
  qa <-subst(qa, c(NA), c(0))
  qa <-clamp(qa, lower=-Inf, upper=0, values=FALSE)
  tmp_raster <- mask(tmp_raster, qa)
  tmp_raster <- terra::resample(tmp_raster, Class_1987, method="bilinear")
  tmp_raster<-mask(tmp_raster,Class_1987)
  tempy<-list.files(path=k, pattern = "tif$", full.names = TRUE)[4]
  tempy2<-unlist(strsplit(tempy, c("[_]")))[7]
  tempy2<-as.Date(tempy2, "%Y%m%d")
  daty2<-c(daty2,tempy2)
  landsat_ndvi_stack<-c(landsat_ndvi_stack,tmp_raster)
}

names(landsat_ndvi_stack)<-as.Date(daty2)

################################################################################
###load chirps monthly, cru and format for SPEI
fs_monthly <- list.files(path=chirps_monthly_path, pattern = "tif$", full.names = TRUE)
fs_monthly
start <-1
until<-2013
end<-(until-1980)*12
start.year<-1980+start
end.year<-1980+(end/12)

CHIRPS_month <- terra::rast()
for(z in start:end){
  chirp.crop <- terra::rast(fs_monthly[z])
  chirp.crop <-project(chirp.crop, crs(Class_1987))
  chirp.crop <- crop(chirp.crop, Class_1987, snap='out')
  CHIRPS_month<-c(CHIRPS_month,chirp.crop)
}

start_spei<-1980
end_spei<-396
spei_scale<-12
chirpy.month<-terra::values(CHIRPS_month)
chirps_sample<-terra::setValues(CHIRPS_month[[1]],1:dim(chirpy.month)[1])


chirp.crop <- terra::rast(fs_monthly[1])
chirp_old_crs <-project(CHIRPS_month[[1]], crs(chirp.crop))
pts_chirp <- terra::as.points(chirp_old_crs)
spei_lat_table<-crds(pts_chirp)


################################################################################
###subset Landsat and spatially random sample ndvi subsets
ndvi <- terra::values(landsat_ndvi_stack)
cells<-dim(landsat_ndvi_stack[[1]])[1]*dim(landsat_ndvi_stack[[1]])[2]
create_points<-terra::setValues(landsat_ndvi_stack[[1]],rep(1,cells))
pts <- terra::as.points(create_points)
na_remove<-colSums(is.na(ndvi))
min(na_remove)
max(na_remove)
mean(na_remove)
landsat_subset<-as.numeric(which(na_remove < 75000))
landsat_ndvi_subset<-landsat_ndvi_stack[[landsat_subset]]



ndvix<-names(landsat_ndvi_subset)
year_match<-as.yearmon(ndvix)
year_match<-format(as.Date(year_match), "%Y")

ndvi <- terra::values(landsat_ndvi_subset)
na_remove<-rowSums(is.na(ndvi))
na_remove[na_remove < quantile(na_remove)[2]]<-1
na_remove[na_remove >= quantile(na_remove)[2]]<-0
counts_values<-1:length(na_remove)
counts_subset_ts<-terra::setValues(Class_1987,counts_values)

ndvi_names<-names(landsat_ndvi_subset)
ndvi_names<-as.Date(ndvi_names)
ndvi_names
class(ndvi_names)


chirp.stack.koija.only<-readRDS(chirps_pentad_path)
chirt.stack.koija.only<-readRDS(chirts_tmax_path)
chirt.stack.koija.only<-chirt.stack.koija.only[[73:3192]]

Class_1987_cropper <-project(Class_1987, crs(chirt.stack.koija.only))
chirt.stack.koija.only <- crop(chirt.stack.koija.only, Class_1987_cropper, snap='out')
chirp.stack.koija.only <- crop(chirp.stack.koija.only, Class_1987_cropper, snap='out')
chirt.stack.koija.only <-project(chirt.stack.koija.only, crs(Class_1987))
chirp.stack.koija.only <-project(chirp.stack.koija.only, crs(Class_1987))

names_split<-names(chirp.stack.koija.only)
doy_vector<-c(3,8,13,18,23,28)
chirps_names_dates<-sapply(1:length(names_split),function(x) paste(unlist(strsplit(names_split[x], c("[.]")))[3], "-", unlist(strsplit(names_split[x], c("[.]")))[4], "-", doy_vector[(as.numeric(unlist(strsplit(names_split[x], c("[.]")))[5]))], sep=""))
chirps_names<-as.Date(as.character(chirps_names_dates))
names(chirp.stack.koija.only)<-chirps_names
chirpy_pent<-terra::values(chirp.stack.koija.only)
chirty_pent<-terra::values(chirt.stack.koija.only)
chirpy_pent_order<-terra::setValues(chirp.stack.koija.only[[1]], 1:9)
which_chirpy<-terra::extract(chirpy_pent_order,pts,raw=TRUE)[,2]

matchem_longer<-numeric()
for(z in 1:length(ndvi_names)){
  matchem_longer_select<-which(abs(chirps_names-ndvi_names[z]) == min(abs(chirps_names - ndvi_names[z])))
  matchem_longer<-c(matchem_longer,matchem_longer_select[1])
}

short1_pos<-numeric()
short1_add<-numeric()
short1_endpoint<-numeric()
long1_pos<-numeric()
long1_add<-numeric()
long2_pos<-numeric()
long2_add<-numeric()
long3_pos<-numeric()
long3_add<-numeric()
for(z in matchem_longer){
  
  year_to_start<-as.numeric(strsplit(as.character(chirps_names[z]),'[-]')[[1]][1])-1981
  
  short1_pos<-c(short1_pos,if((z-year_to_start*72)<13){(year_to_start*72)-17}else{if((z-year_to_start*72)<55){(year_to_start*72)+13}else{(year_to_start*72)+55}})
  short1_add<-c(short1_add,(z-short1_pos[length(short1_pos)]))
  short1_endpoint<-c(short1_endpoint,if((z-year_to_start*72)<13){14}else{if((z-year_to_start*72)<55){17}else{14}})
  
  long1_pos<-c(long1_pos,if((z-year_to_start*72)<13){(year_to_start*72)-59}else{if((z-year_to_start*72)<55){(year_to_start*72)-17}else{(year_to_start*72)+13}})
  long1_add<-c(long1_add,if((z-year_to_start*72)<13){14}else{if((z-year_to_start*72)<55){17}else{14}})
  
  long2_pos<-c(long2_pos,if((z-year_to_start*72)<13){(year_to_start*72)-89}else{if((z-year_to_start*72)<55){(year_to_start*72)-59}else{(year_to_start*72)-17}})
  long2_add<-c(long2_add,if((z-year_to_start*72)<13){17}else{if((z-year_to_start*72)<55){14}else{17}})
  
  long3_pos<-c(long3_pos,if((z-year_to_start*72)<13){(year_to_start*72)-131}else{if((z-year_to_start*72)<55){(year_to_start*72)-89}else{(year_to_start*72)-59}})
  long3_add<-c(long3_add,if((z-year_to_start*72)<13){14}else{if((z-year_to_start*72)<55){17}else{14}})
}

