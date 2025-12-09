
for(nlag in nlag_seq){
  global_ndvi_transformation<-nt_sync
  
  source(CORE_MODEL_FIT)
  AllMFullRES<-rbind(AllMFullRES, c(as.vector(full_max_residuals)))
  AllMFullFit<-rbind(AllMFullFit, c(as.vector(full_fitted)))
  colMFullRES<-rbind(colMFullRES, colMeans(full_max_residuals, na.rm=TRUE))
  colMFullFit<-rbind(colMFullFit, colMeans(full_fitted, na.rm=TRUE))
  
  Mean_besty<-c(Mean_besty,mean(full_besty_conv))
  Mean_vif<-c(Mean_vif,mean(vif_best, na.rm=TRUE))
  Mean_full_wilks<-c(Mean_full_wilks,mean(full_wilks, na.rm=TRUE))
  Mean_full_ad<-c(Mean_full_ad,mean(full_ad, na.rm=TRUE))
  Mean_full_bp<-c(Mean_full_bp,mean(full_breu_pagan, na.rm=TRUE))
  Mean_full_flatness<-c(Mean_full_flatness,mean(full_flatness, na.rm=TRUE))
  Mean_full_aic<-c(Mean_full_aic,mean(full_aic, na.rm=TRUE))
  Mean_full_rse<-c(Mean_full_rse,mean(full_rse, na.rm=TRUE))
  Mean_full_ks<-c(Mean_full_ks,mean(full_ks, na.rm=TRUE))

  Mean_besty_off<-c(Mean_besty_off,mean(full_besty_lag, na.rm=TRUE))
  Mean_temp_offset<-c(Mean_temp_offset,mean(full_temp_offset, na.rm=TRUE))
  
  Mean_temp_scale<-c(Mean_temp_scale,mean(full_temp_scale, na.rm=TRUE))
  Mean_offset<-c(Mean_offset,mean(full_offset, na.rm=TRUE))
  Mean_chirp_long<-c(Mean_chirp_long,mean(full_chirp_long, na.rm=TRUE))
  
  Mean_full_windows<-c(Mean_full_windows,mean(full_windows, na.rm=TRUE))
  
  rain_sub_full<-c(rain_sub_full,rain_sub)
  nt_sync_full<-c(nt_sync_full,nt_sync)
  Sum_NA<-c(Sum_NA,sum(is.na(vif_best)))
  Mean_acf<-c(Mean_acf,mean(full_acf, na.rm=TRUE))
}


