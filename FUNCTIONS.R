################################################################################

Regressionp <- function (modelobject) {
  f <- base::summary(modelobject)$fstatistic
  p <- pf(f[1],f[2],f[3],lower.tail=FALSE)
  attributes(p) <- NULL
  return(p)
}

################################################################################

make_test_vectors<-function(x){
  print(x)
  .GlobalEnv$AllMFullRES<-numeric()
  .GlobalEnv$AllMFullFit<-numeric()
  .GlobalEnv$colMFullRES<-numeric()
  .GlobalEnv$colMFullFit<-numeric()
  .GlobalEnv$Mean_besty<-numeric()
  .GlobalEnv$Mean_vif<-numeric()
  .GlobalEnv$Sum_besty_fin_is_2<-numeric()
  .GlobalEnv$Mean_full_wilks<-numeric()
  .GlobalEnv$Mean_full_bp<-numeric()
  .GlobalEnv$Mean_full_flatness<-numeric()
  .GlobalEnv$Mean_full_aic<-numeric()
  .GlobalEnv$Mean_full_rse<-numeric()
  .GlobalEnv$Mean_full_ks<-numeric()
  .GlobalEnv$Mean_full_ad<-numeric()
  .GlobalEnv$Mean_besty_off<-numeric()
  .GlobalEnv$Run_spei_scale<-numeric()
  .GlobalEnv$Mean_season_besty<-numeric()
  .GlobalEnv$Mean_besty_spei<-numeric()
  .GlobalEnv$Mean_best_grid1<-numeric()
  .GlobalEnv$Mean_best_grid2<-numeric()
  .GlobalEnv$AllWeightedRES<-numeric()
  .GlobalEnv$AllWeightedFit<-numeric()
  .GlobalEnv$colMWeightedRES<-numeric()
  .GlobalEnv$colMWeightedFit<-numeric()
  .GlobalEnv$Mean_weight_wilks<-numeric()
  .GlobalEnv$Mean_weight_ks<-numeric()
  .GlobalEnv$Mean_weight_ad<-numeric()
  .GlobalEnv$nt_sync_full<-numeric()
  .GlobalEnv$arglag_sub_full<-numeric()
  .GlobalEnv$rain_sub_full<-numeric()
  .GlobalEnv$argvar_sub_full<-numeric()
  .GlobalEnv$bin_full<-numeric()
  .GlobalEnv$group_dim_full<-numeric()
  .GlobalEnv$Sum_NA<-numeric()
  .GlobalEnv$Mean_acf<-numeric()
  .GlobalEnv$Mean_weight_acf<-numeric()
  .GlobalEnv$Sum_Converged<-numeric()
  .GlobalEnv$season_final<-numeric()
  .GlobalEnv$mean_vs_max_final<-character()
  .GlobalEnv$sum_vs_mean_final<-character()
}

################################################################################

save_all_outputs<-function(x){
  print(x)
  save(AllMFullRES, file = "AllMFullRES.RData")
  save(AllMFullFit, file = "AllMFullFit.RData")
  save(colMFullRES, file = "colMFullRES.RData")
  save(colMFullFit, file = "colMFullFit.RData")
  save(Mean_besty, file = "Mean_besty.RData")
  save(Mean_vif, file = "Mean_vif.RData")
  save(Sum_besty_fin_is_2, file = "Sum_besty_fin_is_2.RData")
  save(Mean_full_wilks, file = "Mean_full_wilks.RData")
  save(Mean_full_bp, file = "Mean_full_bp.RData")
  save(Mean_full_flatness, file = "Mean_full_flatness.RData")
  save(Mean_full_aic, file = "Mean_full_aic.RData")
  save(Mean_full_rse, file = "Mean_full_rse.RData")
  save(Mean_full_ks, file = "Mean_full_ks.RData")
  save(Mean_full_ad, file = "Mean_full_ad.RData")
  save(Mean_besty_off, file = "Mean_besty_off.RData")
  save(Run_spei_scale, file = "Run_spei_scale.RData")
  save(Mean_besty_spei, file = "Mean_besty_spei.RData")
  save(Mean_best_grid1, file = "Mean_best_grid1.RData")
  save(Mean_best_grid2, file = "Mean_best_grid2.RData")
  save(AllWeightedRES, file = "AllWeightedRES.RData")
  save(AllWeightedFit, file = "AllWeightedFit.RData")
  save(colMWeightedRES, file = "colMWeightedRES.RData")
  save(colMWeightedFit, file = "colMWeightedFit.RData")
  save(Mean_weight_wilks, file = "Mean_weight_wilks.RData")
  save(Mean_weight_ks, file = "Mean_weight_ks.RData")
  save(Mean_weight_ad, file = "Mean_weight_ad.RData")
  save(nt_sync_full, file = "nt_sync_full.RData")
  save(arglag_sub_full, file = "arglag_sub_full.RData")
  save(rain_sub_full, file = "rain_sub_full.RData")
  save(argvar_sub_full, file = "argvar_sub_full.RData")
  save(bin_full, file = "bin_full.RData")
  save(group_dim_full, file = "group_dim_full.RData")
  save(Sum_NA, file = "Sum_NA.RData")
  save(Mean_acf, file = "Mean_acf.RData")
  save(Mean_weight_acf, file = "Mean_acf.RData")
  save(Sum_Converged, file = "Sum_Converged.RData")
  save(season_final, file = "season_final.RData")
  save(Mean_chirp_long, file = "Mean_chirp_long.RData")
  save(Mean_temp_scale, file = "Mean_temp_scale.RData")
  save(Mean_temp_offset, file = "Mean_temp_offset.RData")
  save(Mean_offset, file = "Mean_offset.RData")
  save(Mean_full_windows, file = "Mean_full_windows.RData")

}

################################################################################
#####mode function####
getmode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}
################################################################################

alignTS <- function(x, ts.,yearone_prox,freq_prox) ts(x, start = c(yearone_prox,1), frequency = freq_prox)

################################################################################
############select transformation to be used for rainfall throughout############

rain_transform <- function(x, method="BYPASS"){
  type <-  (pmatch(method, c("BYPASS", "LOG", "SQRT", "CUBE")))
  if (is.na(type)) {
    stop(paste("Unknown method", method))
  } else if (type == 1) {
    x<-x
  }else if (type == 2) {
    x<-log(x+1)
  }else if (type == 3) {
    x<-sqrt(x)
  }else if (type == 4) {
    x<-x^(1/3)
  }
  return(x)
}

################################################################################

ndvi_transform <- function(x, method="BYPASS"){
  type <-  (pmatch(method, c("BYPASS", "LOG", "SQRT", "CUBE","SQUARED")))
  if (is.na(type)) {
    stop(paste("Unknown method", method))} else if (type == 1) {
      x<-x}else if (type == 2) {
        x<-log(x+1)}else if (type == 3) {
          x<-sqrt(x)}else if (type == 4) {
            x<-x^(1/3)}else if (type == 5) {
              x<-x^2}
  return(x)
}

################################################################################

max_spei_scale_get<-function(arg_grid_row_prox){
  if(arg_grid_row_prox<1){max_spei_scale<-48}else{
    if(arg_grid_row_prox<2){max_spei_scale<-42}else{
      max_spei_scale<-36}}
  max_spei_scale
}

################################################################################

rlm_catch <- function(x, y){
  tryCatch(
    {
      result <- rlm(x~y)
      return(result)
    },
    error=function(e) {
      message('An Error Occurred')
      print(e)
      return(NA)
    },
    warning=function(w) {
      message('A Warning Occurred')
      print(w)
      return(NA)
    }
  )
}

################################################################################

VIF_catch <- function(x){
  tryCatch(
    {
    if(length(x)>1){if(length(x$coefficients)<3){return(1)}else{return(max(VIF(x),na.rm=T))}}else{return(NA)}
    },
    error=function(e) {
      message('An Error Occurred')
      print(e)
      return(NA)
    },
    warning=function(w) {
      message('A Warning Occurred')
      print(w)
      return(NA)
    }
  )
}

################################################################################

rlm_vif_catch <- function(x, y){
  tryCatch(
    {
      result <- rlm(x,data=y)
      return(result)
    },
    error=function(e) {
      message('An Error Occurred')
      print(e)
      return(NA)
    },
    warning=function(w) {
      message('A Warning Occurred')
      print(w)
      return(NA)
    }
  )
}

################################################################################

m<-tryCatch(
  {
    rlm(y~.,data=final_table)
  },
  error=function(e) {
    message('An Error Occurred')
    return(as.numeric(NA))
  },
  warning=function(w) {
    message('A Warning Occurred')
    return(as.numeric(NA))
  }
)


rlm_final_catch <- function(x, y){
  tryCatch(
    {
      rlm(x,data=y)
    },
    error=function(e) {
      message('An Error Occurred')
      print(e)
      final_table<-junk_model
      model.formula <- as.formula(paste(colnames(final_table)[1], "~",
                                        paste(colnames(final_table)[2:(dim(final_table)[2])], 
                                              collapse = "+"), sep = ""))
      model <- rlm(model.formula, data=final_table)
      
      return(model)
      
    }
  )
}

opt1_rlm<- function(x){

  res<-residuals(x)
  
  if(length(res)==6){
    viffy<-NA
    fitty<-NA}else{
      
      if(is.na(sum(res))){viffy<-NA
      fitty<-NA}else{if(var(res) == 0){viffy<-NA
      fitty<-NA}else{if(any((is.na(x$coefficients)))==TRUE){viffy<-NA
      fitty<-NA}else{
        if(length(x$coefficients)<3){viffy<-1}else{
          if(is.na(x$coefficients[3])){viffy<-NA}else{viffy<-max(VIF(x))}}
        
        fitty<-x$s
        fitfit<-fitted(x)}}}
      
    }
  
  
  if(is.na(fitty)){}else{if(fitty==0){fitty<-NA}else{}}
  return(c(fitty, viffy))
}

################################################################################

opt1_rlm_aic<- function(x){
  
  res<-residuals(x)
  
  if(length(res)==6){
    viffy<-NA
    fitty<-NA}else{
      
      if(is.na(sum(res))){viffy<-NA
      fitty<-NA}else{if(var(res) == 0){viffy<-NA
      fitty<-NA}else{if(any((is.na(x$coefficients)))==TRUE){viffy<-NA
      fitty<-NA}else{
        if(length(x$coefficients)<3){viffy<-1}else{
          if(is.na(x$coefficients[3])){viffy<-NA}else{
            viffy<-tryCatch({
              as.numeric(max(VIF(x)))
            },
            error=function(e) {
              message('An Error Occurred')
              return(as.numeric(NA))
            },
            warning=function(w) {
              message('A Warning Occurred')
              return(as.numeric(NA))
            }
            )}}
        
        fitty<-AIC(x)
        fitfit<-fitted(x)}}}
      
    }
      
  return(c(fitty, viffy))
}

################################################################################

opt1_rlm_acf<- function(x){
  
  res<-residuals(x)
  
  if(length(res)==6){
    viffy<-NA
    fitty<-NA}else{
      
      if(is.na(sum(res))){viffy<-NA
      fitty<-NA}else{if(var(res) == 0){viffy<-NA
      fitty<-NA}else{if(any((is.na(x$coefficients)))==TRUE){viffy<-NA
      fitty<-NA}else{
        if(length(x$coefficients)<3){viffy<-1}else{
          if(is.na(x$coefficients[3])){viffy<-NA}else{
            viffy<-tryCatch({
              as.numeric(max(VIF(x)))
            },
            error=function(e) {
              message('An Error Occurred')
              return(as.numeric(NA))
            },
            warning=function(w) {
              message('A Warning Occurred')
              return(as.numeric(NA))
            }
            )}}
        
        Mean_acf_temp<-res
        Mean_acf_temp[is.nan(Mean_acf_temp)] <- NA
        Mean_acf_temp[is.na(Mean_acf_temp)]<-0
        Mean_acf_temp<-abs(acf(Mean_acf_temp,12,pl=FALSE)[1:12]$acf)
        Mean_acf_temp[Mean_acf_temp>(1.96/(sqrt(241-24)))]<-0
        fitty<-as.numeric(mean(Mean_acf_temp,na.rm=TRUE))
        fitfit<-fitted(x)}}}
      
    }
  
  return(c(fitty, viffy))
}

################################################################################

opt2_rlm<- function(p){
  table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[table_test[,2]>3]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,1][is.na(table_test[,1])] <- 500000
  
  if(mean(table_test[,1])==500000){namey<-numeric()}else{namey<-which.min(table_test[,1])}
  
  if(length(namey)==0){table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[table_test[,2]>5]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,1][is.na(table_test[,1])] <- 500000
  
  if(mean(table_test[,1])==500000){namey<-numeric()}else{namey<-which.min(table_test[,1])}
  
  }else{namey<-namey}
  if(length(namey)==0){table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,2][is.na(table_test[,2])] <- 500000
  if(mean(table_test[,2])==500000){p2<-p
  p2[is.nan(p2)] <- NA
  p2[!!rowSums(is.na(p2)),] <- NA
  p2[,1][is.na(p2[,1])] <- 500000
  namey<-which.min(p2[,1])}else{namey<-which.min(table_test[,1])}
  }else{namey<-namey}
  return(namey)
}

################################################################################

opt2_rlm_tensor<- function(p){
  table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[table_test[,2]>5]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,1][is.na(table_test[,1])] <- 500000
  
  if(mean(table_test[,1])==500000){namey<-numeric()}else{namey<-which.min(table_test[,1])}
  
  if(length(namey)==0){table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[table_test[,2]>7]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,1][is.na(table_test[,1])] <- 500000
  
  if(mean(table_test[,1])==500000){namey<-numeric()}else{namey<-which.min(table_test[,1])}
  
  }else{namey<-namey}
  
  if(length(namey)==0){table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[table_test[,2]>min(table_test[,2],na.rm=T)]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,1][is.na(table_test[,1])] <- 500000
  
  if(mean(table_test[,1])==500000){namey<-numeric()}else{namey<-which.min(table_test[,1])}
  
  }else{namey<-namey}
  
  if(length(namey)==0){table_test<-p
  table_test[is.na(table_test)] <- NA
  table_test[is.nan(table_test)] <- NA
  table_test[is.infinite(table_test)]<- NA
  table_test[!!rowSums(is.na(table_test)),] <- NA
  table_test[,1][is.na(table_test[,1])] <- 500000
  if(mean(table_test[,1])==500000){p2<-p
  p2[is.nan(p2)] <- NA
  p2[is.na(p2)] <- NA
  p2[is.infinite(p2)]<- NA
  p2[,1][is.na(p2[,1])] <- 500000
  namey<-which.min(p2[,1])}else{namey<-which.min(table_test[,1])}
  }else{namey<-namey}
  return(namey)
}

################################################################################

rlm_landsat_catch <- function(x, y){
  tryCatch(
    {
      rlm(x,data=y)
    },
    error=function(e) {
      message('An Error Occurred')
      print(e)
      final_table<-junk_model
      model.formula <- as.formula(paste(colnames(final_table)[1], "~",
                                        paste(colnames(final_table)[2:(dim(final_table)[2])], 
                                              collapse = "+"), sep = ""))
      model <- rlm(model.formula, data=final_table)
      
      return(model)
      
    },
    warning=function(w) {
      message('A Warning Occurred')
      print(w)
      final_table<-junk_model
      model.formula <- as.formula(paste(colnames(final_table)[1], "~",
                                        paste(colnames(final_table)[2:(dim(final_table)[2])], 
                                              collapse = "+"), sep = ""))
      model <- rlm(model.formula, data=final_table)
      
      return(model)
    }
  )
}



################################################################################

make_base_landsat_partition <- function(chirpy_prox,nlag_proxy,chirpy_vector_proxy,windows_proxy){
  sequence_design <- seq(1, nlag_proxy, by=windows_proxy)
  design <- array(NA, dim = c(length(chirpy_vector_proxy),length(sequence_design)))
  design.colnames <- as.character(1:length(sequence_design))
  count <- 0
  for (i in sequence_design){
    count <- count + 1
    design[,count] <- mapply(function(x,y) sum(chirpy_prox[(x-y):(x)]),
                             (chirpy_vector_proxy-(i-1)),rep((windows_proxy-1),length(chirpy_vector_proxy)))
  }
  colnames(design) <- design.colnames
  return(design)
}


################################################################################

group_weeks_base<- function(design_proxy,gd_proxy,nlag_proxy,rain_proxy,spei_proxy){
  month_rain<-design_proxy[,1]
  month_rain[is.infinite(month_rain)]<- NA
  month_rain[is.na(month_rain)] <- NA
  month_rain[is.nan(month_rain)] <- NA
  count <- 1
  count2<-0
  design.colnames<-colnames(design_proxy)
  seq_flex<-(seq(from = 2, to = ((nlag_proxy+2)-(gd_proxy-1)), by = gd_proxy))
  modellymodels<-list()
  for(i in seq_flex){
    if(gd_proxy==1){month<- as.numeric(design_proxy[,i])}else{month<- as.numeric(rowSums(design_proxy[,i:(i+(gd_proxy-1))]))}
    month_rain<- cbind(month_rain, month)
    count <- count + 1
    count2 <- count2 + 1
    
    final_table <- cbind(month_rain[,1],rain_transform(month_rain[,2:(dim(month_rain)[2])],rain_proxy))
    final_table <- cbind(final_table,spei_proxy)
    if(dim(final_table)[2]-length(design.colnames[1:(count2+1)])==1){
      colnames(final_table)<-c(design.colnames[1:(count2+1)],"SPEI")}else{
        colnames(final_table)<-c(design.colnames[1:(count2+1)],colnames(spei_proxy))
      }
    
    
    final_table<-data.frame(final_table)
    final_table<- na.omit(final_table)
    if(dim(final_table)[2]>dim(final_table)[1]){final_table<-junk_model}else{}
    if(dim(final_table)[1]<3){final_table<-junk_model}else{}
    
    model.formula <- as.formula(paste(colnames(final_table)[1], "~",
                                      paste(colnames(final_table)[2:(dim(final_table)[2])], 
                                            collapse = "+"), sep = ""))
    model <- rlm_landsat_catch(model.formula, final_table)
    
    if(model$converged==TRUE){}else{
      final_table<-junk_model
      model.formula <- as.formula(paste(colnames(final_table)[1], "~",
                                        paste(colnames(final_table)[2:(dim(final_table)[2])], 
                                              collapse = "+"), sep = ""))
      model <- rlm(model.formula, data=final_table)
    }
    modellymodels<-c(modellymodels, list(model))
  }
  return(modellymodels)
}

group_weeks_fixed_base<- function(design_proxy,gd_proxy,b_c_proxy,nlag_proxy,rain_proxy){
  month_rain<-design_proxy[,1]
  month_rain[is.infinite(month_rain)]<- NA
  month_rain[is.na(month_rain)] <- NA
  month_rain[is.nan(month_rain)] <- NA
  count <- 1
  count2<-0
  design.colnames<-colnames(design_proxy)
  seq_flex<-(seq(from = 2, to = ((nlag_proxy+2)-(gd_proxy-1)), by = gd_proxy))
  for(i in seq_flex[1:b_c_proxy]){
    if(gd_proxy==1){month<- as.numeric(design_proxy[,i])}else{month<- as.numeric(rowSums(design_proxy[,i:(i+(gd_proxy-1))]))}
    month_rain<- cbind(month_rain, month)
    count <- count + 1
    count2 <- count2 + 1
  }
  
  final_table <- cbind(month_rain[,1],rain_transform(month_rain[,2:(dim(month_rain)[2])],rain_proxy))
  colnames(final_table)<-design.colnames[1:(count2+1)]
  
  return(final_table)
}
#####################################################################################################################################

make_design_base_landsat <- function(chirpy_prox,nlag_proxy,chirpy_vector_proxy,window_proxy){
  design <- array(NA, dim = c(length(chirpy_vector_proxy),(nlag_proxy+1)))
  design.colnames <- array(NA, nlag_proxy+1)
  design[,1] <- mapply(function(x,y) sum(chirpy_prox[(x-y):(x)]),chirpy_vector_proxy,rep((window_proxy-1),length(chirpy_vector_proxy)))
  design.colnames[1] <- "x.t"
  
  sequence_design <- seq(window_proxy, (window_proxy*nlag_proxy), by=window_proxy)
  count <- 1
  for (i in sequence_design){
    count <- count + 1
    design[,count] <- mapply(function(x,y) sum(chirpy_prox[(x-y):(x)]),(chirpy_vector_proxy-(i)),rep((window_proxy-1),length(chirpy_vector_proxy)))
    design.colnames[count] <- paste0("x.",(i))
  }
  colnames(design) <- design.colnames
  return(design)
}

################################################################################
junk_model<-data.frame(runif(n=6, min=1, max=50000),runif(n=6, min=1, max=50000),runif(n=6, min=1, max=50000),runif(n=6, min=1, max=50000),runif(n=6, min=1, max=50000),runif(n=6, min=1, max=50000))

################################################################################
