#################get residuals and other metrics with robust regression
full_flatness<-vector(mode="numeric", length=length(sequence_subset_ts_end))
vif_best<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_wilks<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_besty_conv<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_breu_pagan<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_aic<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_rse<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_ks<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_ad<-vector(mode="numeric", length=length(sequence_subset_ts_end))
full_acf<-vector(mode="numeric", length=length(sequence_subset_ts_end))

converged<-vector(mode="numeric", length=length(sequence_subset_ts_end))


coef_ext_list<-list()

full_fitted<-numeric()
full_max_residuals<-numeric()
full_weights<-numeric()
max_ndvi_full<-numeric()
spei_matched<-numeric()
oar_summed<-numeric()


full_chirp_long<-numeric()
full_besty_lag<-numeric()
full_temp_offset<-numeric()
full_temp_scale<-numeric()
full_offset<-numeric()
full_windows<-numeric()


modellymodels<-list()

for(k in 1:length(sequence_subset_ts_end)){
  
  ndvi1 <- ndvi_transform(as.numeric(ndvi[sequence_subset_ts_end[k],]),global_ndvi_transformation)
  
  ndvi1[is.na(ndvi1)]<-0
  names(ndvi1)<-year_match
  max_ndvi_pos<-numeric()
  max_ndvi<-numeric()
  for(z in unique(year_match)){
    ndvi_sub_sub<-ndvi1[names(ndvi1)==z]
    max_ndvi<-c(max_ndvi,ndvi_sub_sub[which.max(ndvi_sub_sub)])
    max_ndvi_pos<-c(max_ndvi_pos,(which(names(ndvi1)==z)[1]-1)+which.max(ndvi_sub_sub))
  }
  
  max_ndvi[max_ndvi==0]<-NA
  max_ndvi_full<-rbind(max_ndvi_full,max_ndvi)
  
  matchem<-numeric()
  for(z in max_ndvi_pos){
    matchem_select<-which(abs(chirps_names-ndvi_names[z]) == min(abs(chirps_names - ndvi_names[z])))
    matchem<-c(matchem,matchem_select[1])
  }
  
  matchem_temp<-matchem-temp_offset
  
  chirpy_nt <- as.numeric(chirpy_pent[which_chirpy[k],])
  
  chirp_short1<-make_base_landsat_partition(chirpy_nt,nlag,matchem-offset,windows)
  
  chirp_long1<-mapply(function(x,y) sum(chirpy_nt[x:y]),long1_pos[max_ndvi_pos],(long1_pos[max_ndvi_pos]+long1_add[max_ndvi_pos]))
  chirp_long2<-mapply(function(x,y) sum(chirpy_nt[x:y]),long2_pos[max_ndvi_pos],(long2_pos[max_ndvi_pos]+long2_add[max_ndvi_pos]))
  chirp_long3<-mapply(function(x,y) sum(chirpy_nt[x:y]),long3_pos[max_ndvi_pos],(long3_pos[max_ndvi_pos]+long3_add[max_ndvi_pos]))
  
  chirt_max_sub<-chirty_pent[which_chirpy[sequence_subset_ts_end[k]],]
  temp_input<-c(rep(NA,(temp_scale-1)),rollapply(chirt_max_sub, width = temp_scale, by = 1, mean))
  
  final_table<-chirp_short1
  final_table<-cbind(numeric(),final_table)
  if(dim(final_table)[2]==1){
    final_table<- rain_transform(final_table,rain_sub)
    colnames_short<-c("NDVI","1")}else{
      final_table<- rain_transform(final_table[,1:(dim(final_table)[2])],rain_sub)
      colnames_short<-c("NDVI",colnames(final_table))
    }
  final_table<-cbind(max_ndvi,final_table)
  
  
  if(chirp_long_var==0){
    column_names<-colnames_short}else{
      if(chirp_long_var==1){
        temp_rain_long<-temp_input[matchem_temp]
        final_table<-cbind(final_table,temp_rain_long)
        column_names<-c(colnames_short,"TEMP")}else{
          if(chirp_long_var==2){
            temp_rain_long<-chirp_long1
            temp_rain_long<- rain_transform(temp_rain_long,rain_sub)
            temp_rain_long<-cbind(temp_rain_long,temp_input[matchem_temp])
            final_table<-cbind(final_table,temp_rain_long)
            column_names<-c(colnames_short,"LONG1","TEMP")}else{
              if(chirp_long_var==3){
                temp_rain_long<-cbind(chirp_long1,chirp_long2)
                temp_rain_long<- rain_transform(temp_rain_long[,1:(dim(temp_rain_long)[2])],rain_sub)
                temp_rain_long<-cbind(temp_rain_long,temp_input[matchem_temp])
                final_table<-cbind(final_table,temp_rain_long)
                column_names<-c(colnames_short,"LONG1","LONG2","TEMP")}else{
                  temp_rain_long<-cbind(chirp_long1,chirp_long2,chirp_long3)
                  temp_rain_long<- rain_transform(temp_rain_long[,1:(dim(temp_rain_long)[2])],rain_sub)
                  temp_rain_long<-cbind(temp_rain_long,temp_input[matchem_temp])
                  final_table<-cbind(final_table,temp_rain_long)
                  column_names<-c(colnames_short,"LONG1","LONG2","LONG3","TEMP")}
            }
        }
  }
  colnames(final_table)<-column_names
  final_table<- data.frame(final_table)
  
  spei_matched<-rbind(spei_matched,final_table[,dim(final_table)[2]])
  ###note, intentionally includes bypass transformations to show raw rainfall amounts for comparison
  rain_table<-chirp_short1
  rain_table<-cbind(numeric(),rain_table)
  if(chirp_long_var==0){}else{
      if(chirp_long_var==1){}else{
          if(chirp_long_var==2){
            temp_rain_long<-chirp_long1
            rain_table<-cbind(rain_table,temp_rain_long)}else{
              if(chirp_long_var==3){
                temp_rain_long<-cbind(chirp_long1,chirp_long2)
                rain_table<-cbind(rain_table,temp_rain_long)}else{
                  temp_rain_long<-cbind(chirp_long1,chirp_long2,chirp_long3)
                  rain_table<-cbind(rain_table,temp_rain_long)}
            }
        }
    }
  oar_est<-rain_table[,1:(dim(rain_table)[2])]
  oar_est<-rbind(numeric(),oar_est)
  if(dim(rain_table)[2]==1){oar_est<-oar_est}else{oar_est<-rowSums(oar_est,na.rm=TRUE)}
  oar_summed<-rbind(oar_summed,oar_est)
  
  final_table<- na.omit(final_table)
  if(dim(final_table)[2]>dim(final_table)[1]){final_table<-junk_model}else{}
  if(dim(final_table)[1]<3){final_table<-junk_model}else{}
  
  model.formula <- as.formula(paste(colnames(final_table)[1], "~",
                                    paste(colnames(final_table)[2:(dim(final_table)[2])],
                                          collapse = "+"), sep = ""))
  model <- lm(model.formula,final_table)
  modellymodels<-c(modellymodels, list(model))
  
  if(dim(summary(model)[[4]])[1]<3){vif_best[k]<-1}else{vif_best[k]<-max(VIF(model))}
  
  full_rse[k]<-summary(model)$r.squared
  
  res<-residuals(model)
  VPR.res<-as.numeric(rep(NA,length(max_ndvi)))
  counter<-0
  for(e in as.numeric(names(res))){
    z<-which(unique(year_match)==e)
    counter<-counter+1
    VPR.res[z]<-as.numeric(res[counter])}
  
  fitfit<-fitted(model)
  fitfit.align<-as.numeric(rep(NA,length(max_ndvi)))
  counter<-0
  for(e in as.numeric(names(fitfit))){
    z<-which(unique(year_match)==e)
    counter<-counter+1
    fitfit.align[z]<-as.numeric(fitfit[counter])}
  

  full_fitted<-rbind(full_fitted,fitfit.align)
  full_max_residuals<-rbind(full_max_residuals,VPR.res)
  
  
  if(var(res) == 0){full_wilks[k]<-NA}else{full_wilks[k]<-(shapiro.test(res))$statistic
  full_breu_pagan[k]<-(bptest(model))$statistic}
  full_flatness[k]<-summary(lm(abs(res) ~ fitfit))$r.squared
  full_aic[k]<-AIC(model)
  
  if(var(res) == 0){full_ks[k]<-NA}else{
    full_ks[k]<-(ks.test(res, "pnorm"))$statistic}
  if(var(res) == 0){full_ad[k]<-NA}else{
    if(length(res)<7){full_ad[k]<-NA}else{full_ad[k]<-ad.test(res)$statistic}}
  
  Mean_acf_temp<-res
  Mean_acf_temp[is.nan(Mean_acf_temp)] <- NA
  Mean_acf_temp[is.na(Mean_acf_temp)]<-0
  Mean_acf_temp<-as.numeric(abs(acf(Mean_acf_temp,24,pl=FALSE)[1:24]$acf))
  Mean_acf_temp[Mean_acf_temp<(1.96/(sqrt(241)))]<-0
  full_acf[k]<-mean(Mean_acf_temp,na.rm=TRUE)
  
  full_temp_offset[k]<-temp_offset
  full_temp_scale[k]<-temp_scale
  full_offset[k]<-offset
  full_chirp_long[k]<-chirp_long_var
  full_windows[k]<-windows
  full_besty_lag[k]<-nlag
  
  coef_ext_list<-c(coef_ext_list,list(model$coefficients))
}

