# ##########################################
# ##########################################
# ##########################################
# ##########################################
# ##########################################
# ##########################################
.GlobalEnv$main_directory<-"....SET YOUR DIRECTORY"
setwd(paste(main_directory,"/Koija_landscape_ERL",sep=""))


###load packages, functions, and data
source(paste(main_directory,"/SETUP&PREPROCESSING.R",sep=""))

Vertisol<-crop(Vertisol,landforms_names)
plot(Vertisol*landforms_names)
plot(ifel(Vertisol*landforms_names==20,4,landforms_names))
landforms_names_vert<-ifel(Vertisol*landforms_names==20,4,landforms_names)

fs_monthly <- list.files(path=paste(main_directory,"/Data","/CHIRPSmonth1981",sep=""), pattern = "tif$", full.names = TRUE)
chirp.crop <- terra::rast(fs_monthly[1])
chirp.crop <-project(chirp.crop, crs(Class_1987))
chirp.crop <- crop(chirp.crop, Class_1987, snap='out')
avgRAIN<-setValues(chirp.crop, as.character(1:9))
rain_layer<-setValues(Class_1987, as.character(rep(1,127720)))
rain_layer<-terra::extract(avgRAIN,as.points(rain_layer),raw=TRUE)[,2]
rain_layer<-setValues(Class_1987, as.character(round(rain_layer)))
plot(rain_layer)

terra::rast(fs_monthly[1])
rain_numeric<-terra::rast(paste(main_directory,"/Data","/rain_layer.tif",sep=""))


###create layer of distances from homesteads
distances <- distance(landuse_names, points)



#################################################################################
###############################################################################
####create a stratified sample for final model
# #isolate moderate and dense grassy patches

temp1_raster<-change_WH_ras
levels(temp1_raster)
plot(temp1_raster)
temp1<-terra::values(temp1_raster)
unique(temp1)
temp1[temp1<7]<-NA
temp1[temp1==8]<-NA
temp2_raster<-Class_1987
levels(temp2_raster)
temp2<-terra::values(temp2_raster)
unique(temp2)

temp2[temp2<6]<-NA
temp2[temp2==7]<-NA
temp2[temp2==6]<-8

levels(landforms_names)

COMB_temp<-(temp2*10)+(temp1)
COMB_temp[COMB_temp==87]<-89
IN1_raster<-terra::setValues(Class_1987,COMB_temp)
plot(IN1_raster)

IN1_raster<-as.factor(IN1_raster*10+ifel(rain_layer>6|rain_layer==3,NA,rain_layer))
plot(IN1_raster)
summary(IN1_raster,maxsum=50)
Randomized_Sample_end <- terra::spatSample(IN1_raster, 200, method="stratified",as.points=TRUE, na.rm = TRUE)

sequence_subset_ts_subset<-terra::extract(counts_subset_ts,Randomized_Sample_end,raw=TRUE)[,2]
chirps_sample_align<-terra::extract(chirps_sample,Randomized_Sample_end,raw=TRUE)[,2]
sequence_subset_ts_end<-sequence_subset_ts_subset

#################################################################################
###############################################################################
########optimize model fitting lagged temperature and rainfall, with offsets and transformations

sequence_subset_ts_end<-sequence_subset_ts_subset


offset_seq<-0:3
temp_offset_seq<-0:5
temp_scale_seq<-1:12
rain_transformation_seq<-c("BYPASS","LOG","SQRT","CUBE")
ndvi_trans_sync<-c("BYPASS", "LOG", "SQRT", "CUBE","SQUARED")
nlag_seq<-1:18
chirp_long_var_seq<-0:4
window_seq<-c(18,9,6,3)

Mean_temp_offset<-numeric()
Mean_temp_scale<-numeric()
Mean_offset<-numeric()
Mean_chirp_long<-numeric()
Mean_full_windows<-numeric()

make_test_vectors("made")

for(temp_offset in temp_offset_seq){
  for(temp_scale in temp_scale_seq){
    for(chirp_long_var in chirp_long_var_seq){
      for(rain_sub in rain_transformation_seq){  
        for(nt_sync in ndvi_trans_sync){
          for(offset in offset_seq){
            for(windows in window_seq){
              CORE_MODEL_FIT<-paste(main_directory,"/CORE_MODEL_FIT.R",sep="")
              source(paste(main_directory,"/LINEAR_MODELS_LOOP.R",sep=""))
              
            }
          }
        }
      }
    }
  }
}



##############################################################################
##############################################################################
##############################################################################
##############################################################################
start<-1
end<-length(Mean_full_wilks)
range_sub<-start:end

####################calculate new variables to assess normality###############
####qq_comp is a metric of the linear fit of the quantiles of the full set of residuals for each model
####r_sq is a metric of whether the distribution of residuals vs. fitted values show a trend 
################################################################################
AllMFullRES_sub<-AllMFullRES
AllMFullRES_sub[is.na(AllMFullRES_sub)]<-0
qq_comp<-numeric()
for(dim_plot in range_sub){
  if(sum(AllMFullRES_sub[dim_plot,])==0){qq_comp_out<-0}else{
    normy<-invisible(qqnorm(AllMFullRES_sub[dim_plot,], main=paste("plot",dim_plot, sep=""), pch = 1, frame = FALSE, plot=FALSE))
    qq_comp_out<-summary(lm(normy$y~normy$x))$r.squared
  }
  qq_comp<-c(qq_comp,qq_comp_out)
}

r_sq<-numeric()
for(dim_plot in range_sub){
  if(sum(AllMFullRES_sub[dim_plot,])==0){r_sq_out<-1}else{
    r_sq_out<-summary(lm(AllMFullRES[dim_plot,] ~ AllMFullFit[dim_plot,]))$r.squared
  }
  r_sq<-c(r_sq,r_sq_out)
}

################################################################################
################################################################################
#calculate autocorrelation from residual column means
Mean_full_acf<-numeric()
for(z in 1:end){
  Mean_acf_temp<-colMFullRES[z,]
  Mean_acf_temp[is.nan(Mean_acf_temp)] <- NA
  Mean_acf_temp[is.na(Mean_acf_temp)]<-0
  Mean_acf_temp<-as.numeric(abs(acf(Mean_acf_temp,24,pl=FALSE)[1:24]$acf))
  Mean_acf_temp[Mean_acf_temp<(1.96/(sqrt(241)))]<-0
  Mean_full_acf<-c(Mean_full_acf,as.numeric(mean(Mean_acf_temp,na.rm=TRUE)))
}


######create constrained comparisons - this step is recursive,
######reiterate after excluding different candidate models based on analysis
######of normality, autocorrelation, ability to explain variability, heteroskedasticity, etc.
################################################################################

###first eliminate failed models and those with signs of multicollinearity
posy<-range_sub
df<-data.frame(Sum_NA,Mean_besty_off,Mean_offset,Mean_full_acf,Mean_full_wilks,Mean_full_bp,Mean_full_rse,Mean_full_aic,Mean_vif,Mean_acf,r_sq,qq_comp,posy)
df$Mean_vif[df$Mean_vif>5]<- NA
df$Mean_full_rse[df$Mean_full_rse==0]<- NA
df$Sum_NA[df$Sum_NA>0]<- NA
df$qq_comp[df$qq_comp==0]<- NA

df[is.na(df$posy),] <- NA
df[is.na(df$Mean_vif),] <- NA
df[is.na(df$Mean_full_rse),] <- NA
df[is.na(df$Sum_NA),] <- NA
df[is.na(df$qq_comp),] <- NA

lim_dim<-df$posy[which(is.na(df$posy)==FALSE)]
df<-df[which(is.na(df$posy)==FALSE),]

######skip down to next section but then return here and adjust values immediately below to
######create increasingly restrictive ranges of metrics considered to select the optimal model
######note the values preserved below are from the final iteration used in the publication
################################################################################
################################################################################
################################################################################



df$Mean_full_rse[df$Mean_full_rse<quantile(df$Mean_full_rse)[4]]<- NA
df$qq_comp[df$qq_comp<quantile(df$qq_comp)[4]]<- NA
df[is.na(df$Mean_full_wilks),] <- NA
df[is.na(df$qq_comp),] <- NA
df[is.na(df$Mean_full_aic),] <- NA
df[is.na(df$Mean_full_rse),] <- NA
lim_dim<-df$posy[which(is.na(df$posy)==FALSE)]
df<-df[which(is.na(df$posy)==FALSE),]


################################################################################
################################################################################
################################################################################
################################################################################
par(mfrow=c(3,2))
par(mar = c(2, 2, 1, 1))
plot(lim_dim, Mean_full_rse[lim_dim])
text(min(lim_dim),min(Mean_full_rse[lim_dim]),labels = paste("Mean_full_rse"),pos = 4,cex=1.5,col="red")
plot(lim_dim,Mean_full_aic[lim_dim])
text(min(lim_dim),min(Mean_full_aic[lim_dim]),labels = paste("Mean_full_aic"),pos = 4,cex=1.5,col="red")
plot(lim_dim, Mean_acf[lim_dim])
text(0,mean(Mean_acf[lim_dim]),labels = paste("Mean_acf"),pos = 4,cex=1.5,col="red")
plot(lim_dim,qq_comp[lim_dim])
text(min(lim_dim),min(qq_comp[lim_dim]),labels = paste("qq_comp"),pos = 4,cex=1.5,col="red")
plot(lim_dim,Mean_full_wilks[lim_dim])
text(min(lim_dim),min(Mean_full_wilks[lim_dim]),labels = paste("Mean_full_wilks"),pos = 4,cex=1.5,col="red")
plot(lim_dim,Sum_NA[lim_dim])
text(min(lim_dim),min(Sum_NA[lim_dim]),labels = paste("Sum_is_NA"),pos = 4,cex=1.5,col="red")

################################################################################
################################################################################
####Comparison of R-sq values, AIC values, and normality metrics
################################################################################
par(mfrow=c(1,1))
plot(Mean_full_rse[lim_dim], Mean_full_aic[lim_dim])
text(Mean_full_rse[lim_dim], Mean_full_aic[lim_dim], posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_rse[lim_dim]),min(Mean_full_aic[lim_dim]),labels = paste("r-sq vs. aic"),pos = 4,cex=1.5,col="red")

plot(Mean_full_rse[lim_dim], Mean_full_wilks[lim_dim])
text(Mean_full_rse[lim_dim], Mean_full_wilks[lim_dim], posy[lim_dim],pos = 4,cex=1.5)
text(mean(Mean_full_rse[lim_dim]),min(Mean_full_wilks[lim_dim]),labels = paste("r-sq vs. wilks"),pos = 4,cex=1.5,col="red")

plot(Mean_full_rse[lim_dim], qq_comp[lim_dim])
text(Mean_full_rse[lim_dim], qq_comp[lim_dim], posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_rse[lim_dim]),min(qq_comp[lim_dim]),labels = paste("r-sq vs. qq_comp"),pos = 4,cex=1.5,col="red")

plot(Mean_full_aic[lim_dim], Mean_full_wilks[lim_dim])
text(Mean_full_aic[lim_dim], Mean_full_wilks[lim_dim], posy[lim_dim],pos = 4,cex=1.5)
text(mean(Mean_full_aic[lim_dim]),min(Mean_full_wilks[lim_dim]),labels = paste("aic vs. wilks"),pos = 4,cex=1.5,col="red")

plot(Mean_full_aic[lim_dim],qq_comp[lim_dim])
text(Mean_full_aic[lim_dim],qq_comp[lim_dim],posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_aic[lim_dim]),min(qq_comp[lim_dim]),labels = paste("aic vs. qq_comp"),pos = 4,cex=1.5,col="red")

#Residuals vs Fitted Plot
#####computationally intensive, do not recommend running for entire dataset
sort_r_sq<-cbind(range_sub[lim_dim],r_sq[lim_dim])
sort_r_sq<-sort_r_sq[order(sort_r_sq[,2],decreasing=TRUE),]

if(length(lim_dim)<36){par(mfrow=c(ceiling(length(lim_dim)/6),6))}else{
  par(mfrow=c(ceiling(end/6)/(ceiling(end/36)),6))}
par(mar = c(1, 1, 1, 1))
for(dim_plot in sort_r_sq[,1]){
  plot(AllMFullFit[dim_plot,],AllMFullRES[dim_plot,],main=paste("plot",dim_plot, sep=""))
  abline(lm(abs(AllMFullRES[dim_plot,]) ~ AllMFullFit[dim_plot,]))
}

#####Q-Q plots### 
#####computationally intensive, do not recommend running for entire dataset
sort_qq_comp<-cbind(range_sub[lim_dim],qq_comp[lim_dim])
sort_qq_comp<-sort_qq_comp[order(sort_qq_comp[,2],decreasing=TRUE),]
if(length(lim_dim)<36){par(mfrow=c(ceiling(length(lim_dim)/6),6))}else{
  par(mfrow=c(ceiling(end/6)/(ceiling(end/36)),6))}
par(mar = c(1, 1, 1, 1))
for(dim_plot in sort_qq_comp[,1]){
  ymin1<-min(AllMFullRES[dim_plot,])
  ymax1<-max(AllMFullRES[dim_plot,])
  y=ymin1+((ymax1-ymin1)/5)
  y2=ymin1+((ymax1-ymin1)/5)*2
  y3=ymin1+((ymax1-ymin1)/5)*3
  y4=ymin1+((ymax1-ymin1)/5)*4
  normy<-qqnorm(AllMFullRES[dim_plot,], main=paste("plot",dim_plot, sep=""), pch = 1, frame = FALSE)
  qqline(AllMFullRES[dim_plot,], col = "steelblue", lwd = 2)
  text(min(normy$x),                                
       y,
       labels = round(Mean_full_ks[dim_plot], digits = 5),
       pos = 4)
  text(min(normy$x),                                
       y2,
       labels = round(Mean_full_ad[dim_plot], digits = 5),
       pos = 4)
  text(min(normy$x),                                
       y4,
       labels = paste("lag",arglag_sub_full[dim_plot],"var",argvar_sub_full[dim_plot],"ndvi",nt_sync_full[dim_plot],sep=""),
       pos = 4)
  text(min(normy$x),                                
       y3,
       labels = paste("rain",rain_sub_full[dim_plot],bin_full[dim_plot],sep=""),
       pos = 4)
}
#####Residual density plots### 
if(length(lim_dim)<36){par(mfrow=c(ceiling(length(lim_dim)/6),6))}else{
  par(mfrow=c(ceiling(end/6)/(ceiling(end/36)),6))}
for(dim_plot in lim_dim){
  d<-density(AllMFullRES[dim_plot,], na.rm=TRUE)
  ymin1<-min(d$y)
  ymax1<-max(d$y)
  y=ymin1+((ymax1-ymin1)/5)
  y2=ymin1+((ymax1-ymin1)/5)*2
  y3=ymin1+((ymax1-ymin1)/5)*3
  y4=ymin1+((ymax1-ymin1)/5)*4
  plot(d,main=paste("plot",dim_plot, sep=""),xlab='Residual value')
  text(min(d$x),                                
       y,
       labels = round(Mean_full_ks[dim_plot], digits = 5),
       pos = 4)
  text(min(d$x),                                
       y2,
       labels = round(Mean_full_ad[dim_plot], digits = 5),
       pos = 4)
  text(min(d$x),                                
       y4,
       labels = paste("lag",arglag_sub_full[dim_plot],"var",argvar_sub_full[dim_plot],"ndvi",nt_sync_full[dim_plot],sep=""),
       pos = 4)
  text(min(d$x),                                
       y3,
       labels = paste("rain",rain_sub_full[dim_plot],bin_full[dim_plot],sep=""),
       pos = 4)
}


################################################################################
#create plots to evaluate autocorrelation in different models
################################################################################
#using rank from model average (internal test) of residual autocorrelation
lim_dim_acf<-cbind(lim_dim,df$Mean_acf)
lim_dim_acf<-lim_dim_acf[order(lim_dim_acf[,2],decreasing=FALSE),]
par(mar = c(2, 2, 2, 2))
par(mfrow=c(4,6))
for(dim_plot in lim_dim_acf[,1]){
  Mean_acf_temp<-colMFullRES[dim_plot,]
  Mean_acf_temp[is.na(Mean_acf_temp)]<- 0
  acf(Mean_acf_temp)
  text(10,0.5,labels = paste("plot",dim_plot, sep=""),pos = 1)
}
################################################################################
#using rank from column means test of residual autocorrelation
sort_acf<-cbind(range_sub[lim_dim],Mean_full_acf[lim_dim])
sort_acf<-sort_acf[order(sort_acf[,2],decreasing=FALSE),]
par(mar = c(2, 2, 2, 2))
par(mfrow=c(4,6))
for(dim_plot in sort_acf[,1]){
  Mean_acf_temp<-colMFullRES[dim_plot,]
  Mean_acf_temp[is.na(Mean_acf_temp)]<- 0
  acf(Mean_acf_temp)
  text(10,0.5,labels = paste("plot",dim_plot, sep=""),pos = 1)
}
################################################################################

par(mfrow=c(2,2))
plot(Mean_full_rse[lim_dim],Mean_acf[lim_dim])
text(Mean_full_rse[lim_dim],Mean_acf[lim_dim],posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_rse[lim_dim]),min(Mean_acf[lim_dim]),labels = paste("rse vs. Model acf"),pos = 4,cex=1.5,col="red")
plot(Mean_full_rse[lim_dim],Mean_full_acf[lim_dim])
text(Mean_full_rse[lim_dim],Mean_full_acf[lim_dim],posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_rse[lim_dim]),min(Mean_full_acf[lim_dim]),labels = paste("rse vs. Column acf"),pos = 4,cex=1.5,col="red")
plot(Mean_full_aic[lim_dim],Mean_acf[lim_dim])
text(Mean_full_aic[lim_dim],Mean_acf[lim_dim],posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_aic[lim_dim]),min(Mean_acf[lim_dim]),labels = paste("aic vs. Model acf"),pos = 4,cex=1.5,col="red")
plot(Mean_full_aic[lim_dim],Mean_full_acf[lim_dim])
text(Mean_full_aic[lim_dim],Mean_full_acf[lim_dim],posy[lim_dim],pos = 4,cex=1.5)
text(min(Mean_full_aic[lim_dim]),min(Mean_full_acf[lim_dim]),labels = paste("aic vs. Column acf"),pos = 4,cex=1.5,col="red")


################################################################################
################################################################################
################################################################################
################################################################################
################################################################################
################################################################################

#Shapiro-Wilk test
sort_wilks<-cbind(range_sub[lim_dim],Mean_full_wilks[lim_dim])
sort_wilks<-sort_wilks[order(sort_wilks[,2],decreasing=TRUE),]
par(mar = c(1, 1, 1, 1))
if(length(lim_dim)<36){par(mfrow=c(ceiling(length(lim_dim)/6),6))}else{
  par(mfrow=c(ceiling(end/6)/(ceiling(end/36)),6))}
for(dim_plot in sort_wilks[,1]){
  plot(rep(unique(year_match),each=length(sequence_subset_ts_end)),AllMFullRES[dim_plot,],main=paste("plot",dim_plot, sep=""),ylim = c(-0.3, 0.3))
  abline(h=0.1)
  abline(h=-0.1)
}

####print details of selected model evaluation criteria and its parameters
####note: value below is from optimal model selected for the publication in Environmental Research Letters
which_run<-4983
par(mfrow=c(2,2))
#sequence plots, i.e. mean residuals along TS
plot(rep(unique(year_match),each=length(sequence_subset_ts_end)),AllMFullRES[which_run,])
#####Q-Q plots### 
qqnorm(AllMFullRES[which_run,], pch = 1, frame = FALSE)
qqline(AllMFullRES[which_run,], col = "steelblue", lwd = 2)
#Residuals vs Fitted Plot
plot(AllMFullFit[which_run,],abs(AllMFullRES[which_run,]))
abline(lm(abs(AllMFullRES[which_run,]) ~ AllMFullFit[which_run,]))
summary(lm(abs(AllMFullRES[which_run,]) ~ AllMFullFit[which_run,]))
#####Residual density plots### 
d<-density(AllMFullRES[which_run,], na.rm=TRUE)
plot(d,main='Residual KDE Plot',xlab='Residual value')

ymin1<-min(d$y)
ymax1<-max(d$y)
y_add<-((ymax1-ymin1)/11)
text(min(d$x),ymin1+y_add*11,labels = paste("which_run=",which_run,sep=""),pos = 4)
text(min(d$x),ymin1+y_add*10,labels = paste("r-sq=",round(Mean_full_rse[which_run], digits = 5),sep=""),pos = 4)
text(min(d$x),ymin1+y_add*9,labels = paste("aic=",round(Mean_full_aic[which_run], digits = 5),sep=""),pos = 4)
text(min(d$x),ymin1+y_add*8,labels = paste("shapiro-wilks=",round(Mean_full_wilks[which_run], digits = 5),sep=""),pos = 4)
text(min(d$x),ymin1+y_add*7,labels = paste("vif=",round(Mean_vif[which_run], digits = 5),sep=""),pos = 4)
text(min(d$x),ymin1+y_add*6,labels = paste("temperature_scale=",Mean_temp_scale[which_run],sep=""), pos = 4)
text(min(d$x),ymin1+y_add*5,labels = paste("temperature_offset=",Mean_temp_offset[which_run],sep=""),pos = 4)
text(min(d$x),ymin1+y_add*4,labels = paste("rainfall offset=",round(Mean_offset[which_run], digits = 5),sep=""),pos = 4)
text(min(d$x),ymin1+y_add*3,labels = paste("seasonal lags=", Mean_chirp_long[which_run],sep=""),pos = 4)
text(min(d$x),ymin1+y_add*2,labels = paste("Rain sample window=", Mean_full_windows[which_run],"       ndvi_transformation=",nt_sync_full[which_run],sep=""),pos = 4)
text(min(d$x),ymin1+y_add*1,labels = paste("Optimal short rainfall lag=",Mean_besty_off[which_run],"   rain_transformation=",rain_sub_full[which_run],sep=""),pos = 4)

Mean_chirp_long[which_run]
Mean_temp_scale[which_run]
Mean_temp_offset[which_run]
Mean_offset[which_run]
Mean_full_windows[which_run]
rain_sub_full[which_run]
nt_sync_full[which_run]


#################################################################################
################prepare data for spatial model


sampling_classes_resampled<-terra::extract(change_WH_ras,Randomized_Sample_end,raw=TRUE)[,2]
vector1<-levels(change_WH_ras)[[1]][,1]
vector2<-levels(change_WH_ras)[[1]][,2]
sampling_classes_resampled<-mapvalues(sampling_classes_resampled, from=vector1, to=vector2, warn_missing = TRUE)
sampling_classes_resampled<-sapply(1:length(sampling_classes_resampled),function(x) paste(unlist(strsplit(sampling_classes_resampled[x],","))[2],sep="  "))

sampling_classes_resampled2<-terra::extract(landuse_names,Randomized_Sample_end,raw=TRUE)[,2]
vector1<-levels(landuse_names)[[1]][,1]
vector2<-levels(landuse_names)[[1]][,2]
sampling_classes_resampled2<-mapvalues(sampling_classes_resampled2, from=vector1, to=vector2, warn_missing = TRUE)
sampling_classes_resampled3<-paste0(sampling_classes_resampled,sampling_classes_resampled2)


rain_resampled<-as.character(terra::extract(rain_layer,Randomized_Sample_end,raw=FALSE)[,2])
landforms_resampled<-terra::extract(landforms_names,Randomized_Sample_end,raw=FALSE)[,2]

coordinates_resampled<-st_coordinates(sf::st_as_sf(Randomized_Sample_end))

distances_resampled<-terra::extract(distances,Randomized_Sample_end,raw=FALSE)[,2]


insert_class<-rep(NA,length(na_remove))
count<-0
for(z in sequence_subset_ts_subset){
  count<-count+1
  insert_class[z]<-sampling_classes_resampled3[count]
}

resmpled_classes_plot<-terra::setValues(Class_1987,insert_class)
plot(resmpled_classes_plot)

###input values from optimal lagged model chosen above
chirp_long_var<-4
temp_scale<-2
temp_offset<-4
offset<-1
windows<-6
rain_sub<-"CUBE"
global_ndvi_transformation<-"LOG"
nlag<-18

###extract optimal derived data
source(paste(main_directory,"/EXTRACT.R",sep=""))

colnames(final_table_long)[3:5]<-c("SHORT1","SHORT2","SHORT3")
head(final_table_long)
final_table_long<- na.omit(final_table_long)


final_table_long$x<-as.numeric(as.character(final_table_long$x))
final_table_long$y<-as.numeric(as.character(final_table_long$y))
final_table_long$NDVI<-as.numeric(as.character(final_table_long$NDVI))
final_table_long$SHORT1<-as.numeric(as.character(final_table_long$SHORT1))
final_table_long$SHORT2<-as.numeric(as.character(final_table_long$SHORT2))
final_table_long$SHORT3<-as.numeric(as.character(final_table_long$SHORT3))
final_table_long$LONG1<-as.numeric(as.character(final_table_long$LONG1))
final_table_long$LONG2<-as.numeric(as.character(final_table_long$LONG2))
final_table_long$LONG3<-as.numeric(as.character(final_table_long$LONG3))
final_table_long$TEMP<-as.numeric(as.character(final_table_long$TEMP))
final_table_long$rain<-as.numeric(as.character(final_table_long$rain))
final_table_long$distance<-as.numeric(as.character(final_table_long$distance))
final_table_long$group<-as.character(rep(1,nrow(final_table_long)))
final_table_long$break.<-as.factor(as.character(final_table_long$break.))

class(final_table_long$x)
head(final_table_long)

final_table_long2<-final_table_long

model.formula1 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                  paste(colnames(final_table_long)[3:9],
                                        collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula2 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                  paste(colnames(final_table_long)[c(3:9,11)],
                                        collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula3 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17)],
                                         collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula4 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,18)],
                                         collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula5 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11,17)],
                                         collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula6 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17:18)],
                                         collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula7 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11,17:18)],
                                         collapse = "+")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula8 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula9 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula10 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula11 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula12 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*"),"+",
                                   paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula13 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[3:9],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula14 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11)],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula15 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17)],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula16 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,18)],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula17 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11,17)],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula18 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17:18)],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula19 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11,17:18)],
                                         collapse = "+")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula20 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula21 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula22 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula23 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9,11)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula24 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*"),"+",
                                    paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula25 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[3:9],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula26 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11)],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula27 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17)],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula28 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,18)],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula29 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11,17)],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula30 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17:18)],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula31 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,11,17:18)],
                                         collapse = "+")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula32 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula33 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9,17)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula34 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula35 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9,11)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula36 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = "*"),"+",
                                    paste(colnames(final_table_long)[c(17,18)], collapse = "*")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula37 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                   paste(colnames(final_table_long)[c(3:9)],
                                         collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = ":")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula38 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9,11)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = ":")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula39 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = ":"),"+",
                                    paste(colnames(final_table_long)[c(17,18)], collapse = ":")," + (1|ID/landform/rain) + Matern(1 | x + y)", sep = ""))
model.formula40 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = ":")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula41 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9,11)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = ":")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula42 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = ":"),"+",
                                    paste(colnames(final_table_long)[c(17,18)], collapse = ":")," + (1|ID/landform) + Matern(1 | x + y)", sep = ""))
model.formula43 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = ":")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula44 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9,11)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(17,18)], collapse = ":")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula45 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[c(3:9)],
                                          collapse = "+"),"+",paste(colnames(final_table_long)[c(11,18)], collapse = ":"),"+",
                                    paste(colnames(final_table_long)[c(17,18)], collapse = ":")," + (1|ID/rain) + Matern(1 | x + y)", sep = ""))
model.formula46 <- as.formula(paste(colnames(final_table_long)[2], "~",
                                    paste(colnames(final_table_long)[3:9],
                                          collapse = "+")," + (1|ID) + Matern(1 | x + y)", sep = ""))

models_list<-c(model.formula1,model.formula2,model.formula3,model.formula4,model.formula5,
               model.formula6,model.formula7,model.formula8,model.formula9,model.formula10,
               model.formula11,model.formula12,model.formula13,model.formula14,
               model.formula15,model.formula16,model.formula17,model.formula18,model.formula19,
               model.formula20,model.formula21,model.formula22,model.formula23,model.formula24,
               model.formula25,model.formula26,model.formula27,model.formula28,
               model.formula29,model.formula30,model.formula31,model.formula32,model.formula33,
               model.formula34,model.formula35,model.formula36,model.formula37,
               model.formula38,model.formula39,model.formula40,model.formula41,model.formula42,
               model.formula43,model.formula44,model.formula45,model.formula46)
models_list
modellymodels<-list()
for(x in models_list){
  spatialmodel2<-fitme(x, 
                       data = final_table_long2, 
                       control.HLfit=list(NbThreads=max(8, 1L), sparse_precision=TRUE,QRmethod="sparse"),
                       method="ML")
  modellymodels<-c(modellymodels, list(spatialmodel2))
}


AIC_min<-cbind(unlist(lapply(lapply(modellymodels,extractAIC), function (x) x[2])),
               unlist(lapply(lapply(modellymodels,check_collinearity), function (x) max(x$VIF))))
AIC_min[AIC_min[,2]>10]<-NA

which(AIC_min[,1]==min(AIC_min[,1],na.rm=TRUE))
AIC_min[21,1]

###rerun best fitting model that does not violate assumptions
###not below model 21 was selected after examining model residuals
x<-21
spatialmodel2<-fitme(models_list[[x]],
                     data = final_table_long2,
                     control.HLfit=list(NbThreads=max(8, 1L), sparse_precision=TRUE,QRmethod="sparse"),
                     method="ML")

summary(spatialmodel2)
plot(spatialmodel2)


p<-ggcoefstats(spatialmodel2,sort = "none",exclude.intercept = TRUE,ggtheme = ggplot2::theme_bw())
p

tidied_up<-extract_stats(p)$tidy_data
tidied_up
tidied_up$term<-as.factor(as.character(tidied_up$term))
ggcoefstats(tidied_up)

tbl_regression(spatialmodel2)|>bold_p()

summary(spatialmodel2)

#1)homoscedasticity test - Fitted vs. Residuals##
plot(getFitted(spatialmodel2) ~ residuals(spatialmodel2))

#2)normality test
qqnorm(residuals(spatialmodel2))


####create plots
plot_effects(spatialmodel2)
summary(spatialmodels2)


new_df<-cbind(final_table_long2$ID,final_table_long2$landuse,final_table_long2$change,
              final_table_long2$time, residuals(spatialmodel2))
colnames(new_df)<-c("group","class1_add_to_ts","Change Type","Year","Residuals")
vector1<-as.character(1:21)
vector2<-rownames(final_table_long2)[1:21]
new_df<-data.frame(new_df)
new_df$Year<-mapvalues(new_df$Year, from=vector1, to=vector2, warn_missing = TRUE)

new_df$Residuals<-as.numeric(as.character(new_df$Residuals))
head(new_df)
new_df<-data.frame(new_df)
new_df_ribbon<-new_df %>% group_by(class1_add_to_ts,Change.Type,Year)%>%
  dplyr::summarise(n = n(),mean = mean(Residuals,na.rm=TRUE),sd = sd(Residuals,na.rm=TRUE))
new_df_ribbon$upper<-new_df_ribbon$mean+new_df_ribbon$sd
new_df_ribbon$lower<-new_df_ribbon$mean-new_df_ribbon$sd
colnames(new_df_ribbon)[2]<-"Change Type"
names(new_df_ribbon)[5]<-"Residuals"


brewer.pal(3, "Set2")
ggplot(data = new_df_ribbon, mapping = aes(x=Year, y=Residuals, group=`Change Type`,color = `Change Type`))+
  geom_ribbon(aes(ymin=lower,ymax=upper,fill=`Change Type`),alpha=0.75)+
  geom_line(aes(x=Year, y=Residuals, color=`Change Type`))+
  scale_fill_manual(values = c(" No Change Herbaceous" = "#66C2A5"," Decrease Herbaceous"="#FC8D62")) + 
  scale_color_manual(values = c(" No Change Herbaceous" = "#66C2A5"," Decrease Herbaceous"="#FC8D62"))+
  facet_grid(facets = class1_add_to_ts ~ .) +
  theme_light(base_size = 16)+
  theme(legend.position = "top")+
  ylab("Model Residuals")+
  theme(strip.text.y = element_text(angle=0))


spatialmodel2$main_terms_info


###############################################################################


