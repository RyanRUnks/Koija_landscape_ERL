#################get residuals and other metrics with robust regression


final_table_long<-numeric()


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
  
  final_table<-cbind(rep(sequence_subset_ts_end[k],nrow(final_table)),final_table)
  
  #herb no change/decrease
  final_table<-cbind(final_table,rep(sampling_classes_resampled[k],nrow(final_table)))
  
  #landuse
  final_table<-cbind(final_table,rep(sampling_classes_resampled2[k],nrow(final_table)))
  
  #rain
  final_table<-cbind(final_table,rep(rain_resampled[k],nrow(final_table)))
  
  #landform
  final_table<-cbind(final_table,rep(landforms_resampled[k],nrow(final_table)))
  
  #x
  final_table<-cbind(final_table,rep(coordinates_resampled[k,1],nrow(final_table)))
  
  #y
  final_table<-cbind(final_table,rep(coordinates_resampled[k,2],nrow(final_table)))
  
  #time
  final_table<-cbind(final_table,1:nrow(final_table))
  
  #distance
  final_table<-cbind(final_table,rep(distances_resampled[k],nrow(final_table)))
  
  #break
  final_table<-cbind(final_table,c(rep(0,10),rep(1,11)))
  
  colnames(final_table)<-c("ID",column_names, "change", "landuse", "rain","landform","x","y", "time", "distance","break")
  final_table<- data.frame(final_table)
  
  final_table_long<-rbind(final_table_long,final_table)


}

