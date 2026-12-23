
###############################################
### Simulation of landscapes
###############################################

rm(list=ls(all=TRUE))

## Load data
area_stat_island = "Center"
create_world <- F
source("./Prepare_data_model.R")
source("./Host_dens_VS_land_cover.R")
library(parallel)
library(terra)
library(ggspatial)
library(landscapemetrics)
load(file="./res/mod_percol_proba.Rdata")
alr_comp <- T

##########################################################################
## Run model on simulated landscapes

if(! alr_comp){
  
  sim_land_stat <- expand.grid(perc_park = seq(0.1, 0.9, 0.1), prob_perco = seq(0.1, 0.5, 0.1))
  n_rep <- 20
  sim_land_stat <- do.call("rbind", replicate(n_rep, sim_land_stat, simplify = FALSE))

  save(sim_land_stat, file = "./res/simu_landscapes/sim_land_stat.RData")
  
  simul_mod = function(set_k){
    
    p_park <- round(sim_land_stat$perc_park[set_k], 2)
    p_perco <- round(sim_land_stat$prob_perco[set_k], 2)
    
    ## Create landscape
    #####
    side_simu_cell = res_lds_simu = 90
    side_simu_lands = 56
    prop_cells_trash = 0.49
    prop_cells_fences = 0.81
    library("NLMR")
    lds_simu <- raster::raster(nlm_randomcluster(side_simu_lands, side_simu_lands, resolution=1, p=p_perco, ai=c(1-p_park, p_park), neighbourhood=4))
    raster::crs(lds_simu) <- "+units=m"
    raster::extent(lds_simu) = raster::extent(0, side_simu_lands * side_simu_cell, 0, side_simu_lands * side_simu_cell)
    raster::res(lds_simu) = side_simu_cell
    N_cell_simu = base::length(lds_simu)
    N_simu_cells <- base::length(lds_simu)
    save(lds_simu, file = paste0("./res/simu_landscapes/simul_landscape_", set_k,".RData"))
    
    ### Calculation of urban cells distance to closest parks
    for_dist_urb <- lds_simu
    raster::values(for_dist_urb)[raster::values(for_dist_urb) == 0] = NA
    raster_dist_park <- raster::distance(for_dist_urb)
    
    ### Calculation of park cells distance to closest urban cells
    for_dist_park <- lds_simu
    raster::values(for_dist_park)[raster::values(for_dist_park) == 1] = NA
    raster_dist_urb <- raster::distance(for_dist_park)
    
    ### Raster with distance to edge (positive in parks, negative in urban)
    raster_dist_edge = raster_dist_urb
    raster_dist_edge[raster_dist_edge == 0] = -raster_dist_park[raster_dist_edge == 0]
  
    ### Distance to park: categories
    
    raster_dist_cat_park <- as.factor(raster::cut(raster_dist_park, c(-1, 0.0001, side_simu_cell*sqrt(2)+0.0001, 10^10)))
    table(as.matrix(raster_dist_cat_park), useNA="always")
    
    raster::values(raster_dist_cat_park) <- factor(ifelse(raster::values(raster_dist_cat_park)==1,
                                                  "in_park",
                                                  ifelse(raster::values(raster_dist_cat_park)==2,
                                                         paste0("0_",side_simu_cell),
                                                         ifelse(raster::values(raster_dist_cat_park)==3,
                                                                paste0(side_simu_cell,"_",5*side_simu_cell),
                                                                ifelse(raster::values(raster_dist_cat_park)==4,
                                                                       paste0(5*side_simu_cell,"_max"),
                                                                       NA)))),
                                           levels = c("in_park", paste0("0_",side_simu_cell), paste0(side_simu_cell,"_",5*side_simu_cell), paste0(5*side_simu_cell,"_max")))
    
    ### Creation of empty rasters for different layers
    raster_trash = raster_fences = raster_ticks = lds_simu
    raster::values(raster_trash) = raster::values(raster_fences) = raster::values(raster_ticks) = 0
  
    ### Creation of world layers
    
    land_type <- raster2world(lds_simu)
    land_trash <- raster2world(raster_trash)
    land_fences <- raster2world(raster_fences)
    dist_park <- raster2world(raster_dist_park)
    dist_cat_park <- raster2world(raster_dist_cat_park)
    dist_edge <- raster2world(raster_dist_edge)
    S_hos_SM <- raster2world(raster_ticks)
    I_hos_SM <- raster2world(raster_ticks)
    V_hos_SM <- raster2world(raster_ticks)
    S_eggs <- raster2world(raster_ticks)
    S_larv_env <- raster2world(raster_ticks)
    S_engor_larv <- raster2world(raster_ticks)
    S_nymp_env <- raster2world(raster_ticks)
    S_engor_nymp <- raster2world(raster_ticks)
    S_adul_env <- raster2world(raster_ticks)
    I_larv_env <- raster2world(raster_ticks)
    I_engor_larv <- raster2world(raster_ticks)
    I_nymp_env <- raster2world(raster_ticks)
    I_engor_nymp <- raster2world(raster_ticks)
    I_adul_env <- raster2world(raster_ticks)
    S_larv_onSM <- raster2world(raster_ticks)
    S_nymp_onSM <- raster2world(raster_ticks)
    S_adul_onSM <- raster2world(raster_ticks)
    I_larv_onSM <- raster2world(raster_ticks)
    I_nymp_onSM <- raster2world(raster_ticks)
    I_adul_onSM <- raster2world(raster_ticks)
    worl <- stackWorlds(land_type, dist_edge, dist_park, dist_cat_park, S_hos_SM, I_hos_SM, V_hos_SM, S_eggs, S_larv_env, S_engor_larv, S_nymp_env, S_engor_nymp, S_adul_env, I_larv_env, I_engor_larv, I_nymp_env, I_engor_nymp, I_adul_env, S_larv_onSM, S_nymp_onSM, S_adul_onSM, I_larv_onSM, I_nymp_onSM, I_adul_onSM, land_trash, land_fences)
    #####
    
    ncells_park <- as.numeric(table(raster::values(lds_simu))["1"])
    ncells_urban <- as.numeric(table(raster::values(lds_simu))["0"])
    prop_parkcells_ldsc <- ncells_park /(ncells_park + ncells_urban)
    connec_ldsc <- lsm_c_ai(lds_simu)
    connec_ldsc <- connec_ldsc$value[connec_ldsc$class == 1] /100
    actual_percol_ldsc <- as.numeric((connec_ldsc - mod$coefficients["(Intercept)"] - mod$coefficients["perc_park"]*prop_parkcells_ldsc) /(mod$coefficients["prob_perco"] + mod$coefficients["prob_perco:perc_park"]*prop_parkcells_ldsc))

    ## Load calibrated host movement parameters
    #####
    load(paste0("./calib_param/resl_mov_param_LM_",area_stat_island,".rdata")) # Imports R object for LM that is a list of ABC generations, and we take the last generation
    resl_LM <- resl ; rm(resl)
    max_gener = length(resl_LM)
    while((max_gener>1) & (sum(is.na(resl_LM[[max_gener]])) == length(resl_LM[[max_gener]]))){
      max_gener = max_gener-1
    }
    rand_row <- sample(x = 1:nrow(resl_LM[[max_gener]]), size = 1)
    h_LM_P = resl_LM[[max_gener]][rand_row,"h_spec_P"]; m_LM_P = resl_LM[[max_gener]][rand_row,"m_spec_P"]
    
    load(paste0("./calib_param/resl_mov_param_MMy_",area_stat_island,".rdata")) # Imports R object for MMU that is a list of ABC generations, and we take the last generation
    resl_MMU <- resl ; rm(resl)
    max_gener = length(resl_MMU)
    while((max_gener>1) & (sum(is.na(resl_MMU[[max_gener]])) == length(resl_MMU[[max_gener]]))){
      max_gener = max_gener-1
    }
    rand_row <- sample(x = 1:nrow(resl_MMU[[max_gener]]), size = 1)
    h_MMU_P = resl_MMU[[max_gener]][rand_row,"h_spec_P"]; m_MMU_P = resl_MMU[[max_gener]][rand_row,"m_spec_P"]
    
    load(paste0("./calib_param/resl_mov_param_MMn_",area_stat_island,".rdata")) # Imports R object for MMP that is a list of ABC generations, and we take the last generation
    resl_MMP <- resl ; rm(resl)
    max_gener = length(resl_MMP)
    while((max_gener>1) & (sum(is.na(resl_MMP[[max_gener]])) == length(resl_MMP[[max_gener]]))){
      max_gener = max_gener-1
    }
    rand_row <- sample(x = 1:nrow(resl_MMP[[max_gener]]), size = 1)
    h_MMP_P = resl_MMP[[max_gener]][rand_row,"h_spec_P"]; m_MMP_P = resl_MMP[[max_gener]][rand_row,"m_spec_P"]
    #####
  
    ## Run model
    res_tab <- runmod(1, t_max = 1825*numb_steps_day, numb_steps_day=numb_steps_day,
                      world=worl, res_ldsc=res_lds_simu, ldsc=lds_simu, ldsc_with_NA=lds_simu, N_cells=N_cell_simu, side_cell=side_simu_cell,
                      target_nymp_dens_envt_park=10, target_nymp_dens_envt_urban=1, plot_world=F, plot_HR = F, print_time=T, condi_adult_pop=F,
                      MMP_nb = max(2, round(N_cell_simu * side_simu_cell^2 * dplyr::filter(tabpred_dens_both, species=="MMn", prop_green == round(prop_parkcells_ldsc,2), perco_prob == round(actual_percol_ldsc,2))$predicted /10000)),
                      MMP_m_P=m_MMP_P, MMP_h_P=h_MMP_P,
                      MMU_nb = max(2, round(N_cell_simu * side_simu_cell^2 * dplyr::filter(tabpred_dens_both, species=="MMy", prop_green == round(prop_parkcells_ldsc,2), perco_prob == round(actual_percol_ldsc,2))$predicted /10000)),
                      MMU_m_P=m_MMU_P, MMU_h_P=h_MMU_P,
                      LM_nb = max(2, round(N_cell_simu * side_simu_cell^2 * dplyr::filter(tabpred_dens_both, species=="LM", prop_green == round(prop_parkcells_ldsc,2), perco_prob == round(actual_percol_ldsc,2))$predicted /10000)),
                      LM_m_P=m_LM_P, LM_h_P=h_LM_P,
                      par_tick = paste0("./calib_param/resl_tick_param_Center.rdata"))
  
    save(res_tab, file = paste0("./res/simu_landscapes/resul_simul_", set_k,".RData"))
  }
  
  date_time = gsub(":", "-", Sys.time())
  chrono_start <- proc.time()[3]
  
  cl<-makeForkCluster(9)
  clusterSetRNGStream(cl)
  parLapply(cl,
            X = 1:nrow(sim_land_stat),
            fun=simul_mod)
  stopCluster(cl)

  print(paste("Calculation time:", round(proc.time()[3]-chrono_start, 2), "seconds"))
  
}else{
  
  library(tidyterra)
  library(patchwork)
  
  load(file = "./res/simu_landscapes/sim_land_stat.RData")
  
  tabplot = tabedge = htm_plot = ratio_hosts = data.frame()

  list_sets <- list.files(path="./res/simu_landscapes/", pattern="resul_simul_")
  list_sets <- as.numeric(gsub(".*?([0-9]+).*", "\\1", list_sets))
  list_sets <- list_sets[list_sets != 0]

  for(set_k in 1:length(list_sets)){
    cat(paste0(set_k,"/",length(list_sets),"\r"))
    
    load(file = paste0("./res/simu_landscapes/simul_landscape_", list_sets[set_k],".RData"))
    area_ldsc_hectares <- (dim(lds_simu)[1] * raster::res(lds_simu)[1]) * (dim(lds_simu)[2] * raster::res(lds_simu)[2]) /10000
    ncells_park <- as.numeric(table(raster::values(lds_simu))["1"])
    ncells_urban <- as.numeric(table(raster::values(lds_simu))["0"])
    prop_parkcells_ldsc <- ncells_park /(ncells_park + ncells_urban)
    connec_ldsc <- lsm_c_ai(lds_simu)
    connec_ldsc <- connec_ldsc$value[connec_ldsc$class == 1] /100
    actual_percol_ldsc <- as.numeric((connec_ldsc - mod$coefficients["(Intercept)"] - mod$coefficients["perc_park"]*prop_parkcells_ldsc) /(mod$coefficients["prob_perco"] + mod$coefficients["prob_perco:perc_park"]*prop_parkcells_ldsc))
    
    theor_p_park <- round(sim_land_stat$perc_park[list_sets[set_k]], 2)
    theor_p_perco <- round(sim_land_stat$prob_perco[list_sets[set_k]], 2)
    
    load(file = paste0("./res/simu_landscapes/resul_simul_", list_sets[set_k],".RData"))
    tab_DIN = res_tab[[9]]
    tab_DON = filter(res_tab[[4]], categ=="Nymphs")
    tab_NIP = filter(res_tab[[5]], categ=="Nymphs")
    
    years_with_enough_days <- (tab_NIP %>% group_by(year_num) %>% summarise(n_times=n_distinct(time)) %>% filter(n_times >12))$year_num
    times_of_years_with_enough_days <- filter(tab_DON, year_num %in% years_with_enough_days)$time
    
    tab_NIP <- filter(tab_NIP, year_num %in% years_with_enough_days)
    tab_DON <- filter(tab_DON, year_num %in% years_with_enough_days)
    tab_DON_2 <- as.data.frame(tab_DON %>%
                                 pivot_wider(id_cols=time, names_from=type_land, values_from=value) %>%
                                 mutate(overall_DON = (ncells_park * Park + ncells_urban * Urban) /(ncells_park + ncells_urban)))
    tab_DIN <- filter(tab_DIN, time %in% times_of_years_with_enough_days)
    tab_DIN_2 <- as.data.frame(tab_DIN %>%
                                 pivot_wider(id_cols=time, names_from=categ, values_from=value) %>%
                                 mutate(overall_DIN = (ncells_park * Park + ncells_urban * Urban) /(ncells_park + ncells_urban)))
    
    two_last_years = years_with_enough_days[order(years_with_enough_days)]
    two_last_years = two_last_years[(length(two_last_years) - 1):length(two_last_years)]
    times_last_year = unique(filter(tab_DON, year_num %in% two_last_years[2])$time)
    times_yr_before_last_year = unique(filter(tab_DON, year_num %in% two_last_years[1])$time)
    
    if(round(prop_parkcells_ldsc,2) >= min(tabpred_dens_both$prop_green) &
       round(prop_parkcells_ldsc,2) <= max(tabpred_dens_both$prop_green) &
       round(actual_percol_ldsc,2) >= min(tabpred_dens_both$perco_prob) &
       round(actual_percol_ldsc,2) <= max(tabpred_dens_both$perco_prob)){
      
      tabplot = rbind(tabplot, data.frame(which_set = list_sets[set_k],
                                          theor_perc_park = theor_p_park,
                                          theor_prob_perco = theor_p_perco,
                                          time = filter(tab_DON, type_land=="Park")$time,
                                          day_tot = filter(tab_DON, type_land=="Park")$day_tot,
                                          DON_parks = filter(tab_DON, type_land=="Park")$value,
                                          DON_urban = filter(tab_DON, type_land=="Urban")$value,
                                          DON_overall = tab_DON_2$overall_DON,
                                          DIN_parks = filter(tab_DIN, categ=="Park")$value,
                                          DIN_urban = filter(tab_DIN, categ=="Urban")$value,
                                          DIN_overall = tab_DIN_2$overall_DIN))
      
      vec_edg_dist = as.numeric(res_tab[[10]]$dist_edge)
      tabedge = rbind(tabedge, data.frame(which_set = list_sets[set_k],
                                          theor_perc_park = rep(theor_p_park, length(res_tab[[10]]$dist_edge)),
                                          theor_prob_perco = rep(theor_p_perco, length(res_tab[[10]]$dist_edge)),
                                          edge_dis = vec_edg_dist,
                                          nym_dens_pk = as.numeric(res_tab[[10]]$I_nymp_env)))
      
      rast_wrld <- rast(res_tab[[10]]@.Data)
      names(rast_wrld) <- dimnames(res_tab[[10]]@.Data)[[3]]
      
      rat_hos_this_ldsc <- as.data.frame(rast_wrld) %>% # 'SM' part
        group_by(dist_cat_park) %>%
        summarise(n_cells = n(),
                  nb_SM = sum(S_hos_SM) + sum(I_hos_SM)) %>%
        rename(dist_cat = dist_cat_park) %>%
        merge(y = (res_tab[[12]] %>% # 'Larger mammals' part
                     group_by(spec, dist_cat) %>%
                     summarise(indiv_nb = mean(nb_indiv)) %>%
                     pivot_wider(names_from = "spec", values_from = "indiv_nb")),
              by = "dist_cat", all=T) %>%
        mutate(theor_perc_park = theor_p_park,
               theor_prob_perco = theor_p_perco,
               true_perc_park = prop_parkcells_ldsc,
               true_prob_perco = actual_percol_ldsc,
               prop_edge = sum(abs(vec_edg_dist) < 135) /length(vec_edg_dist))
      ratio_hosts <- rbind(ratio_hosts, rat_hos_this_ldsc)
      
      pks_DON_parks <- c(max(filter(res_tab[[4]], type_land=="Park", categ=="Nymphs", time %in% times_last_year)$value), max(filter(res_tab[[4]], type_land=="Park", categ=="Nymphs", time %in% times_yr_before_last_year)$value))
      pks_DIN_parks <- c(max(filter(tab_DIN, categ=="Park", time %in% times_last_year)$value), max(filter(tab_DIN, categ=="Park", time %in% times_yr_before_last_year)$value))
      pks_DON_yards <- c(max(filter(res_tab[[4]], type_land=="Urban", categ=="Nymphs", time %in% times_last_year)$value), max(filter(res_tab[[4]], type_land=="Urban", categ=="Nymphs", time %in% times_yr_before_last_year)$value))
      pks_DIN_yards <- c(max(filter(tab_DIN, categ=="Urban", time %in% times_last_year)$value), max(filter(tab_DIN, categ=="Urban", time %in% times_yr_before_last_year)$value))
      
      htm_plot <- rbind(htm_plot, data.frame(theor_perc_park = theor_p_park,
                                             theor_prob_perco = theor_p_perco,
                                             true_perc_park = prop_parkcells_ldsc,
                                             true_prob_perco = actual_percol_ldsc,
                                             val_DONpeak_parks = mean(pks_DON_parks),
                                             val_DINpeak_parks = mean(pks_DIN_parks),
                                             val_DONpeak_yards = mean(pks_DON_yards),
                                             val_DINpeak_yards = mean(pks_DIN_yards),
                                             val_DONpeak_tot = mean((pks_DON_parks*ncells_park + pks_DON_yards*ncells_urban) /(ncells_park + ncells_urban)),
                                             val_DINpeak_tot = mean((pks_DIN_parks*ncells_park + pks_DIN_yards*ncells_urban) /(ncells_park + ncells_urban)),
                                             prop_edge = sum(abs(vec_edg_dist) < 135) /length(vec_edg_dist),
                                             dens_LM = dplyr::filter(tabpred_dens_both, prop_green == round(prop_parkcells_ldsc,2), perco_prob == round(actual_percol_ldsc,2), species=="LM")$predicted,
                                             dens_MMn = dplyr::filter(tabpred_dens_both, prop_green == round(prop_parkcells_ldsc,2), perco_prob == round(actual_percol_ldsc,2), species=="MMn")$predicted,
                                             dens_MMy = dplyr::filter(tabpred_dens_both, prop_green == round(prop_parkcells_ldsc,2), perco_prob == round(actual_percol_ldsc,2), species=="MMy")$predicted,
                                             dens_SM_tot = sum(as.data.frame(rast_wrld$S_hos_SM + rast_wrld$I_hos_SM)) /area_ldsc_hectares))
    }
  }
}

htm_plot$ratio_DIN <- htm_plot$val_DINpeak_parks /htm_plot$val_DINpeak_tot
htm_plot$ratio_DIN_DON <- htm_plot$val_DINpeak_tot /htm_plot$val_DONpeak_tot
htm_plot$ratio_SM_all <- htm_plot$dens_SM_tot /(htm_plot$dens_LM + htm_plot$dens_MMn + htm_plot$dens_MMy + htm_plot$dens_SM_tot)
htm_plot$ratio_MMy_all <- htm_plot$dens_MMy /(htm_plot$dens_LM + htm_plot$dens_MMn + htm_plot$dens_MMy + htm_plot$dens_SM_tot)
htm_plot$ratio_MMn_all <- htm_plot$dens_MMn /(htm_plot$dens_LM + htm_plot$dens_MMn + htm_plot$dens_MMy + htm_plot$dens_SM_tot)
htm_plot$ratio_MM_all <- (htm_plot$dens_MMy + htm_plot$dens_MMn) /(htm_plot$dens_LM + htm_plot$dens_MMn + htm_plot$dens_MMy + htm_plot$dens_SM_tot)
htm_plot$ratio_LM_all <- htm_plot$dens_LM /(htm_plot$dens_LM + htm_plot$dens_MMn + htm_plot$dens_MMy + htm_plot$dens_SM_tot)
htm_plot$dens_MM_tot <- htm_plot$dens_MMy + htm_plot$dens_MMn
htm_plot$dens_tot <- htm_plot$dens_LM + htm_plot$dens_MMn + htm_plot$dens_MMy + htm_plot$dens_SM_tot

##########################################################################
### Makes figures and analyses on simulation outputs

### Host ratios depending on landscape characteristics

if(FALSE){
  min_numb_simul <- 3
  area_one_cell <- raster::res(lds_simu)
  area_one_cell <- area_one_cell[1] * area_one_cell[2]
  
  host_ratios <- as.data.frame(ratio_hosts %>%
                                 mutate(categ_prop_edge = cut(prop_edge, seq(0,1,0.2)),
                                        categ_perc_park = cut(theor_perc_park, breaks=c(0, 0.25, 0.45, 0.55, 0.75, 1), labels=c("[0.1,0.2]", "[0.3,0.4]", "0.5", "[0.6,0.7]", "[0.8,0.9]")),
                                        dens_SM = 10000 * nb_SM /(n_cells * area_one_cell),
                                        dens_LM = 10000 * LM /(n_cells * area_one_cell),
                                        dens_MMn = 10000 * MMn /(n_cells * area_one_cell),
                                        dens_MMy = 10000 * MMy /(n_cells * area_one_cell),
                                        dens_MMall = 10000 * (MMn + MMy) /(n_cells * area_one_cell),
                                        dens_tot = 10000 * (nb_SM + LM + MMn + MMy) /(n_cells * area_one_cell)) %>%
                                 group_by(categ_prop_edge, categ_perc_park, dist_cat) %>%
                                 summarise(n_simu = n(),
                                           mean_dens_SM = mean(dens_SM),
                                           mean_dens_LM = mean(dens_LM),
                                           mean_dens_MMn = mean(dens_MMn),
                                           mean_dens_MMy = mean(dens_MMy),
                                           mean_dens_MMall = mean(dens_MMall),
                                           mean_dens_tot = mean(dens_tot)) %>%
                                 mutate(dist_cat = factor(dist_cat, labels = c("Park", "Residential\nbordering park", "Residential not\nbordering park")),
                                                          ratio_SM_all = mean_dens_SM /mean_dens_tot,
                                                          ratio_LM_all = mean_dens_LM /mean_dens_tot,
                                                          ratio_MMn_all = mean_dens_MMn /mean_dens_tot,
                                                          ratio_MMy_all = mean_dens_MMy /mean_dens_tot,
                                                          ratio_MMall_all = mean_dens_MMall /mean_dens_tot) %>%
                                 filter(n_simu >= min_numb_simul) %>%
                                 pivot_longer(cols = -c(categ_prop_edge, categ_perc_park, dist_cat, n_simu)))

  summary(filter(host_ratios, name == "ratio_SM_all")$value)
  
  p_hos_ratio1 <- ggplot(data = filter(host_ratios, grepl("ratio_LM|ratio_MM", name))) +
    geom_line(aes(x=categ_prop_edge, y=value, col=name, group=name, linewidth=name)) +
    geom_point(aes(x=categ_prop_edge, y=value, col=name, shape=name, size=name)) + #, size=1.5) +
    xlab("Edge density in landscape") + ylab("Proportion of host categories") +
    ylim(0,NA) +
    scale_color_brewer(type="qual", palette=2, name="Host categories:", labels=c("ratio_MMall_all"="All mesomammals (MMy + MMn)", "ratio_MMy_all"="Yard-associated mesomammals (MMy)", "ratio_MMn_all"="Park-associated mesomammals (MMn)", "ratio_LM_all"="Deer (LM)")) +
    scale_shape_manual(name="Host categories:", values=c("ratio_MMall_all"=15, "ratio_MMy_all"=4, "ratio_MMn_all"=20, "ratio_LM_all"=17), labels=c("ratio_MMall_all"="All mesomammals (MMy + MMn)", "ratio_MMy_all"="Yard-associated mesomammals (MMy)", "ratio_MMn_all"="Park-associated mesomammals (MMn)", "ratio_LM_all"="Deer (LM)")) +
    scale_linewidth_manual(name="Host categories:", values=c("ratio_MMall_all"=1, "ratio_MMy_all"=0.25, "ratio_MMn_all"=0.25, "ratio_LM_all"=1), labels=c("ratio_MMall_all"="All mesomammals (MMy + MMn)", "ratio_MMy_all"="Yard-associated mesomammals (MMy)", "ratio_MMn_all"="Park-associated mesomammals (MMn)", "ratio_LM_all"="Deer (LM)")) +
    scale_size_manual(name="Host categories:", values=c("ratio_MMall_all"=2, "ratio_MMy_all"=0.75, "ratio_MMn_all"=0.75, "ratio_LM_all"=2), labels=c("ratio_MMall_all"="All mesomammals (MMy + MMn)", "ratio_MMy_all"="Yard-associated mesomammals (MMy)", "ratio_MMn_all"="Park-associated mesomammals (MMn)", "ratio_LM_all"="Deer (LM)")) +
    facet_grid(dist_cat ~ categ_perc_park) +
    scale_x_discrete(sec.axis = sec_axis(identity, name = "Proportion of park in landscape", breaks = NULL, labels = NULL)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
          legend.position = "top",
          legend.direction = "vertical",
          legend.title.position = "left",
          legend.text = element_text(margin = margin(r = 10)))
  pdf(file = "./res/fig_host_ratios.pdf", width=6.5, height=5.75)
  plot(p_hos_ratio1)
  dev.off()
  
  p_hos_ratio2 <- ggplot(data = filter(host_ratios, grepl("mean_dens_LM|mean_dens_MM", name))) +
    geom_line(aes(x=categ_prop_edge, y=value, col=name, group=name, linewidth=name)) +
    geom_point(aes(x=categ_prop_edge, y=value, col=name, shape=name, size=name)) + #, size=1.5) +
    xlab("Edge density in landscape") + ylab("Density of host categories") +
    ylim(0,NA) +
    scale_color_brewer(type="qual", palette=2, name="Host categories:", labels=c("mean_dens_MMall"="All mesomammals (MMy + MMn)", "mean_dens_MMy"="Yard-associated mesomammals (MMy)", "mean_dens_MMn"="Park-associated mesomammals (MMn)", "mean_dens_LM"="Deer (LM)")) +
    scale_shape_manual(name="Host categories:", values=c("mean_dens_MMall"=15, "mean_dens_MMy"=4, "mean_dens_MMn"=20, "mean_dens_LM"=17), labels=c("mean_dens_MMall"="All mesomammals (MMy + MMn)", "mean_dens_MMy"="Yard-associated mesomammals (MMy)", "mean_dens_MMn"="Park-associated mesomammals (MMn)", "mean_dens_LM"="Deer (LM)")) +
    scale_linewidth_manual(name="Host categories:", values=c("mean_dens_MMall"=1, "mean_dens_MMy"=0.25, "mean_dens_MMn"=0.25, "mean_dens_LM"=1), labels=c("mean_dens_MMall"="All mesomammals (MMy + MMn)", "mean_dens_MMy"="Yard-associated mesomammals (MMy)", "mean_dens_MMn"="Park-associated mesomammals (MMn)", "mean_dens_LM"="Deer (LM)")) +
    scale_size_manual(name="Host categories:", values=c("mean_dens_MMall"=2, "mean_dens_MMy"=0.75, "mean_dens_MMn"=0.75, "mean_dens_LM"=2), labels=c("mean_dens_MMall"="All mesomammals (MMy + MMn)", "mean_dens_MMy"="Yard-associated mesomammals (MMy)", "mean_dens_MMn"="Park-associated mesomammals (MMn)", "mean_dens_LM"="Deer (LM)")) +
    facet_grid(dist_cat ~ categ_perc_park) +
    scale_x_discrete(sec.axis = sec_axis(identity, name = "Proportion of park in landscape", breaks = NULL, labels = NULL)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
          legend.position = "top",
          legend.direction = "vertical",
          legend.title.position = "left",
          legend.text = element_text(margin = margin(r = 10)))
  png(file = "./res/fig_host_abundances.png", width=13.5, height=13.5, units="cm", res=400)
  plot(p_hos_ratio2)
  dev.off()
  
  p_hos_ratio3 <- ggplot(data = filter(host_ratios, grepl("ratio_SM_all", name))) +
    geom_bar(aes(x=categ_prop_edge, y=value), stat="identity", width=0.75, col="black", fill="lightskyblue") +
    coord_cartesian(ylim = c(0.95, 1)) +
    xlab("Edge density in landscape") + ylab("Proportion of competent small mammals") +
    facet_grid(dist_cat ~ categ_perc_park) +
    scale_x_discrete(sec.axis = sec_axis(identity, name = "Proportion of park in landscape", breaks = NULL, labels = NULL)) +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1),
          legend.position = "top",
          legend.direction = "vertical")
  png(file = "./res/fig_host_ratios_SM.png", width=13, height=10.5, units="cm", res=200)
  plot(p_hos_ratio3)
  dev.off()
  
  host_ratios_bis <- as.data.frame(htm_plot %>%
                                   mutate(categ_prop_edge = cut(prop_edge, seq(0,1,0.2))) %>%
                                   group_by(categ_prop_edge, theor_perc_park) %>%
                                   summarise(n_simu = n(),
                                             mean_ratio_SM = mean(ratio_SM_all),
                                             mean_ratio_MM = mean(ratio_MM_all),
                                             mean_ratio_LM = mean(ratio_LM_all)) %>%
                                   filter(n_simu >= min_numb_simul))
  ratplot <- function(which_ratio, legtit){
    p <- ggplot(data = host_ratios_bis, aes(x=categ_prop_edge, y=as.factor(theor_perc_park), fill=.data[[which_ratio]], label=round(.data[[which_ratio]], 4))) +
      geom_tile() +
      geom_text(size=2) +
      scale_fill_terrain_c(name=legtit) +
      xlab("Edge density") + ylab("Proportion of parks") +
      theme_dark() +
      theme(axis.text.x = element_text(angle=90, vjust=0.5, hjust=1),
            legend.position = "right")
    return(p)
  }
  p_hos_ratio4 <- ggarrange(ratplot("n_simu", "Number of\nmodel repeats:"),
                            ratplot("mean_ratio_SM", "Landscape-level\nmean ratio of\nsmall mammals:"),
                            ratplot("mean_ratio_MM", "Landscape-level\nmean ratio of\nmesomammals:"),
                            ratplot("mean_ratio_LM", "Landscape-level\nmean ratio of\ndeer:"),
                            ncol=2, nrow=2, labels=LETTERS)
  png(file = "./res/fig_host_ratios_landscape.png", width=18, height=14, units="cm", res=200)
  plot(p_hos_ratio4)
  dev.off()
  
}

### Model outputs depending on theoretical landscape characteristics

if(FALSE){
  ressummar <- as.data.frame(htm_plot %>%
                               group_by(theor_prob_perco, theor_perc_park) %>%
                               summarise(n_simu = length(val_DINpeak_tot),
                                         mean_DON = mean(val_DONpeak_tot, na.rm=T),,
                                         mean_DIN = mean(val_DINpeak_tot, na.rm=T),
                                         mean_prop_edge = mean(prop_edge, na.rm=T),
                                         mean_dens_LM = mean(dens_LM, na.rm=T),
                                         mean_dens_MMn = mean(dens_MMn, na.rm=T),
                                         mean_dens_MMy = mean(dens_MMy, na.rm=T)))
  
  p_edge <- ggplot(data = ressummar, aes(x = theor_perc_park, y = theor_prob_perco, fill = mean_prop_edge)) +
    geom_tile() +
    scale_fill_gradient2(name = "Edge density:",
                         midpoint=(max(ressummar$mean_prop_edge) + min(ressummar$mean_prop_edge)) /2,
                         low = "royalblue4", high = "red4", limits=c(0,NA)) +
    xlab("Proportion park cells") + ylab("Percolation probability") +
    theme_dark()
  
  pdf(file = "./res/fig_edge_density.pdf", width=3.8, height=2.4)
  p_edge
  dev.off()
}

### Statistical analyses of model outputs

if(FALSE){
  library(mgcv)
  library(gratia)

  fit_polyn1 <- function(var_outcome, predic_var, tit_y, tit_x, horizline=F, fitgam=T, show_leg=T){
    form_mod <- as.formula(paste0(var_outcome," ~ s(",predic_var,")"))
    fitmod <- gam(form_mod, family = Gamma(link = "log"), data = htm_plot)
    print(summary(fitmod))
    predmod <- predict(fitmod, newdata = htm_plot, se=T)
    pred_val <- exp(predmod[[1]])
    pred_inf <- exp(predmod[[1]] - predmod[[2]])
    pred_sup <- exp(predmod[[1]] + predmod[[2]])
    if(horizline){
      p_fit <- ggplot() + geom_hline(yintercept=1, linetype="dashed", col="black")
    }else{
      p_fit <- ggplot()
    }
    if(fitgam){
      p_fit <- p_fit +
        geom_ribbon(data=NULL, fill="royalblue4", alpha=0.5, aes(x = htm_plot[[predic_var]], ymin = pred_inf, ymax = pred_sup)) +
        geom_line(data=NULL, col="royalblue4", size=1, aes(x = htm_plot[[predic_var]], y = pred_val))
    }
    p_fit <- p_fit +
      geom_point(data = htm_plot, aes(x=.data[[predic_var]], y=.data[[var_outcome]], col= (.data[["true_perc_park"]] >0.5)), size=0.2) +
      scale_color_manual(name = "In landscape overall:", labels = c("FALSE"="Residential > parks", "TRUE"="Parks > residential"), values = c("FALSE"="sienna", "TRUE"="forestgreen")) +
      xlab(tit_x) + ylab(tit_y) +
      theme_bw()
    if(show_leg){
      p_fit <- p_fit + guides(color = guide_legend(override.aes = list(size=3))) + theme(legend.position = c(0.3, 0.8), legend.background = element_rect(colour="black"))
    }else{
      p_fit <- p_fit + theme(legend.position = "none")
    }
    
    return(p_fit)
  }
  
  fit_polyn2bis <- function(var_outcome, predic_1, predic_2, tit_y){
    form_mod <- as.formula(paste0(var_outcome," ~ s(",predic_1,") + s(", predic_2, ")"))
    
    dat_scaled <- dplyr::select(htm_plot, c(var_outcome,predic_1,predic_2))
    fitmod <- gam(form_mod, data = dat_scaled)
    print(summary(fitmod))
    
    smooth_eff <- smooth_estimates(fitmod) %>%
      mutate(predic = coalesce(.data[[predic_1]], !!!rlang::syms(predic_2)))
    
    p_smooth <- ggplot(data = smooth_eff, aes(x = predic)) +
      geom_ribbon(aes(ymin=.estimate-.se, ymax=.estimate+.se, fill=.smooth), alpha=0.3) +
      geom_line(aes(y=.estimate, col=.smooth)) +
      scale_color_manual(name = "Covariate in GAM:", labels = c("s(prop_edge)" = "Edge density", "s(true_perc_park)" = "Proportion of parks"), values = c("s(prop_edge)" = "royalblue4", "s(true_perc_park)" = "darkred")) +
      scale_fill_manual(name = "Covariate in GAM:", labels = c("s(prop_edge)" = "Edge density", "s(true_perc_park)" = "Proportion of parks"), values = c("s(prop_edge)" = "royalblue4", "s(true_perc_park)" = "darkred")) +
      xlab("Covariate value") +
      ylab(paste0("Partial effect on ", tit_y)) +
      theme_bw() +
      theme(legend.position = c(0.5, 0.8),
            legend.background = element_rect(colour="black", fill="transparent"))
    
    return(p_smooth)
  }

  p1 = fit_polyn1("val_DINpeak_tot", "dens_SM_tot", tit_y="DIN peak in landscape", tit_x="Density of small mammals", show_leg=T)
  p2 = fit_polyn1("val_DINpeak_tot", "dens_MM_tot", tit_y="DIN peak in landscape", tit_x="Density of mesomammals (all)", show_leg=F)
  p3 = fit_polyn1("val_DINpeak_tot", "dens_LM", tit_y="DIN peak in landscape", tit_x="Density of deer", show_leg=F)
  p4 = fit_polyn1("val_DINpeak_tot", "ratio_SM_all", tit_y="DIN peak in landscape", tit_x="Proportion of small mammals", show_leg=F)
  p5 = fit_polyn1("val_DINpeak_tot", "ratio_MM_all", tit_y="DIN peak in landscape", tit_x="Proportion of mesomammals (all)", show_leg=F)
  p6 = fit_polyn1("val_DINpeak_tot", "ratio_LM_all", tit_y="DIN peak in landscape", tit_x="Proportion of deer", show_leg=F)
  p_resfig <- ggarrange(p1,p2,p3,p4,p5,p6, ncol=3, nrow=2, align="hv", labels=LETTERS)
  pdf(file = "./res/fig_effect_hosts.pdf", width=12, height=8)
  p_resfig
  dev.off()
  
  p7 <- fit_polyn1("val_DINpeak_tot", "prop_edge", tit_y="DIN peak in landscape", tit_x="Edge density", show_leg=T)
  p8 <- fit_polyn2bis("val_DINpeak_tot", predic_1="prop_edge", predic_2="true_perc_park", tit_y="DIN peak")
  p10 <- fit_polyn1("ratio_DIN", "prop_edge", tit_y="DIN in parks / overall DIN", tit_x="Edge density", horizline=T, show_leg=F, fitgam=F)
  p_resfig2 <- ggarrange(p7,p10,p8, ncol=3, nrow=1, align="hv", labels=LETTERS)
  pdf(file = "./res/fig_effect_landscape.pdf", width=11, height=3.5)
  p_resfig2
  dev.off()
  
  p_resfig_bis <- ggarrange(fit_polyn1("val_DONpeak_tot", "dens_SM_tot", tit_y="DON peak in landscape", tit_x="Density of small mammals", show_leg=T),
                        fit_polyn1("val_DONpeak_tot", "dens_MM_tot", tit_y="DON peak in landscape", tit_x="Density of mesomammals (all)", show_leg=F),
                        fit_polyn1("val_DONpeak_tot", "dens_LM", tit_y="DON peak in landscape", tit_x="Density of deer", show_leg=F),
                        fit_polyn1("val_DONpeak_tot", "ratio_SM_all", tit_y="DON peak in landscape", tit_x="Proportion of small mammals", show_leg=F),
                        fit_polyn1("val_DONpeak_tot", "ratio_MM_all", tit_y="DON peak in landscape", tit_x="Proportion of mesomammals (all)", show_leg=F),
                        fit_polyn1("val_DONpeak_tot", "ratio_LM_all", tit_y="DON peak in landscape", tit_x="Proportion of deer", show_leg=F),
                        fit_polyn1("ratio_DIN_DON", "ratio_SM_all", tit_y="NIP at peak in landscape", tit_x="Proportion of small mammals", show_leg=F),
                        fit_polyn1("ratio_DIN_DON", "ratio_MM_all", tit_y="NIP at peak in landscape", tit_x="Proportion of mesomammals (all)", show_leg=F),
                        fit_polyn1("ratio_DIN_DON", "ratio_LM_all", tit_y="NIP at peak in landscape", tit_x="Proportion of deer", show_leg=F),
                        ncol=3, nrow=3, align="hv", labels=LETTERS)
  pdf(file = "./res/fig_effect_hosts_Supplementary.pdf", width=12, height=12)
  p_resfig_bis
  dev.off()
}

### Hosts and tick spatial distribution

if(FALSE){
  library(tidyterra)
  library(ggpubr)
  
  load(file = paste0("./res/simu_landscapes/resul_simul_0.RData"))
  
  rast_wrld <- rast(res_tab[[10]]@.Data)
  names(rast_wrld) <- dimnames(res_tab[[10]]@.Data)[[3]]
  df_plot_land <- as.data.frame(rast_wrld$land_type, xy = TRUE)
  rast_wrld$land_type <- as.character(rast_wrld$land_type)
  tabhost <- as.data.frame(res_tab[[11]]@.Data)
  tabhost$breed <- factor(res_tab[[11]]$breed, levels = unique(res_tab[[11]]$breed))
  
  siz_underlying_ldsc <- 2.5

  p_dens_allLargerHosts <- ggplot() +
    ggtitle("All larger hosts (LM, MMn, MMy)") +
    geom_point(data = df_plot_land, aes(x=x, y=y, col=as.character(land_type)), size=siz_underlying_ldsc, shape=15) +
    scale_color_manual(values = c("0"="beige", "1"="forestgreen"), labels = c("0"="Urban", "1"="Park"), name = "Land type:") +
    guides(color = guide_legend(override.aes = list(color=NA, fill = c("0"="beige", "1"="forestgreen")))) +
    geom_density_2d_filled(data = tabhost, aes(x=xcor, y=ycor), alpha=0.7, bins=6) +
    scale_fill_manual(name = "Kernel\nDensity\nEstimate:",
                      values = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15"),
                      labels = c("100%", "83.3%", "66.6%", "50%", "33.3%", "16.7%")) +
    geom_jitter(data = tabhost, aes(x=xcor, y=ycor), width=0.5, height=0.5, size=0.1) +
    theme_void()
  
  p_dens_LM <- ggplot() +
    ggtitle("Deer (LM)") +
    geom_point(data = df_plot_land, aes(x=x, y=y, col=as.character(land_type)), size=siz_underlying_ldsc, shape=15) +
    scale_color_manual(values = c("0"="beige", "1"="forestgreen"), labels = c("0"="Urban", "1"="Park"), name = "Land type:") +
    guides(color = guide_legend(override.aes = list(color=NA, fill = c("0"="beige", "1"="forestgreen")))) +
    geom_density_2d_filled(data = filter(tabhost, breed == "LM"), aes(x=xcor, y=ycor), alpha=0.7, bins=6) +
    scale_fill_manual(name = "Kernel\nDensity\nEstimate:",
                      values = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15"),
                      labels = c("100%", "83.3%", "66.6%", "50%", "33.3%", "16.7%")) +
    geom_jitter(data = tabhost, aes(x=xcor, y=ycor), width=0.5, height=0.5, size=0.1) +
    theme_void()
  
  p_dens_MMU <- ggplot() +
    ggtitle("Yard-associated mesomammals (MMy)") +
    geom_point(data = df_plot_land, aes(x=x, y=y, col=as.character(land_type)), size=siz_underlying_ldsc, shape=15) +
    scale_color_manual(values = c("0"="beige", "1"="forestgreen"), labels = c("0"="Urban", "1"="Park"), name = "Land type:") +
    guides(color = guide_legend(override.aes = list(color=NA, fill = c("0"="beige", "1"="forestgreen")))) +
    geom_density_2d_filled(data = filter(tabhost, breed == "MMU"), aes(x=xcor, y=ycor), alpha=0.7, bins=6) +
    scale_fill_manual(name = "Kernel\nDensity\nEstimate:",
                      values = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15"),
                      labels = c("100%", "83.3%", "66.6%", "50%", "33.3%", "16.7%")) +
    geom_jitter(data = tabhost, aes(x=xcor, y=ycor), width=0.5, height=0.5, size=0.1) +
    theme_void()
  
  p_dens_MMP <- ggplot() +
    ggtitle("Park-associated mesomammals (MMn)") +
    geom_point(data = df_plot_land, aes(x=x, y=y, col=as.character(land_type)), size=siz_underlying_ldsc, shape=15) +
    scale_color_manual(values = c("0"="beige", "1"="forestgreen"), labels = c("0"="Urban", "1"="Park"), name = "Land type:") +
    guides(color = guide_legend(override.aes = list(color=NA, fill = c("0"="beige", "1"="forestgreen")))) +
    geom_density_2d_filled(data = filter(tabhost, breed == "MMP"), aes(x=xcor, y=ycor), alpha=0.7, bins=6) +
    scale_fill_manual(name = "Kernel\nDensity\nEstimate:",
                      values = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15"),
                      labels = c("100%", "83.3%", "66.6%", "50%", "33.3%", "16.7%")) +
    geom_jitter(data = tabhost, aes(x=xcor, y=ycor), width=0.5, height=0.5, size=0.1) +
    theme_void()
  
  p_dens_SM <- ggplot() +
    ggtitle("Small mammals (SM)") +
    geom_spatraster(data = rast_wrld["S_hos_SM"] + rast_wrld["I_hos_SM"]) +
    scale_fill_gradientn(name="Tick\ndensity:", colours = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15")) +
    theme_void()
  
  df_infN_onHost <- as.data.frame(tabhost %>%
                                     group_by(xcor, ycor) %>%
                                     summarise(I_N = sum(I_N)) %>%
                                     uncount(I_N))
  p_dens_onLargerHosts_infN <- ggplot() +
    ggtitle("Infected nymphs feeding on larger hosts (LM, MMn, MMy)") +
    geom_point(data = df_plot_land, aes(x=x, y=y, col=as.character(land_type)), size=siz_underlying_ldsc, shape=15) +
    scale_color_manual(values = c("0"="beige", "1"="forestgreen"), labels = c("0"="Urban", "1"="Park"), name = "Land type:") +
    guides(color = guide_legend(override.aes = list(color=NA, fill = c("0"="beige", "1"="forestgreen")))) +
    geom_density_2d_filled(data = df_infN_onHost, aes(x=xcor, y=ycor), alpha=0.7, bins=6) +
    scale_fill_manual(name = "Kernel\nDensity\nEstimate:",
                      values = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15"),
                      labels = c("100%", "83.3%", "66.6%", "50%", "33.3%", "16.7%")) +
    theme_void()
  
  p_dens_onSM_infN <- ggplot() +
    ggtitle("Infected nymphs feeding on small mammals (SM)") +
    geom_spatraster(data = rast_wrld["I_nymp_onSM"]) +
    scale_fill_gradientn(name="Tick\ndensity:", colours = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15")) +
    theme_void()
  
  p_dens_env_infN <- ggplot() +
    ggtitle("Infected nymphs questing in environment") +
    geom_spatraster(data = rast_wrld["I_nymp_env"]) +
    scale_fill_gradientn(name="Tick\ndensity:", colours = c("white","#FFF5F0","#FEE0D2","#FCBBA1","#EF3B2C","#A50F15")) +
    theme_void()
  
  p_all_dens <- ggarrange(p_dens_allLargerHosts, p_dens_LM, p_dens_MMU, p_dens_MMP,
                          p_dens_SM, p_dens_onLargerHosts_infN, p_dens_onSM_infN, p_dens_env_infN,
                          nrow=4, ncol=2, align="hv")
  
  png(file = "./res/fig_densities.png", width=24, height=40, res=500, units="cm")
  plot(p_all_dens)
  dev.off()
}

### Figure for simulation assumptions

if(FALSE){
  library(tidyterra)
  library(patchwork)
  
  if(alr_comp){
    load(file = "./res/simu_landscapes/sim_land_stat.RData")
    charac_landsc <- sim_land_stat %>%
      mutate(id_landsc = 1:nrow(sim_land_stat)) %>%
      distinct(perc_park, prob_perco, .keep_all = TRUE)
    
    plot_lands_l <- c()
    for(ld_i in charac_landsc$id_landsc){
      load(file = paste0("./res/simu_landscapes/simul_landscape_", ld_i,".RData"))
      r_i <- rast(lds_simu)
      levels(r_i) <- data.frame(ID = c(0,1), cat = c("Residential", "Park"))
      p_i <- ggplot() +
        ggtitle(bquote(p[N] == .(as.character(charac_landsc$perc_park[ld_i])) ~ ',' ~ p[P] == .(as.character(charac_landsc$prob_perco[ld_i])))) +
        geom_spatraster(data = r_i) +
        scale_fill_manual(name = "Land category:", values = c("Residential" = "beige", "Park" = "forestgreen")) +
        guides(fill = guide_legend(override.aes = list(color = "black"))) +
        theme_void() +
        theme(plot.title = element_text(size=8, hjust=0.5, vjust=0))
      plot_lands_l <- c(plot_lands_l, p_i)
    }
    
    reordered_ind <- as.vector(matrix(1:length(plot_lands_l), nrow = length(unique(charac_landsc$prob_perco)), ncol = length(unique(charac_landsc$perc_park)), byrow=T))
    
    p_landsc <- wrap_plots(plot_lands_l[reordered_ind], ncol = 5) + 
      plot_layout(guides = "collect") &
      theme(legend.position = "bottom")
    p_landsc <- wrap_elements(p_landsc)
    
    plot_right <- (p_hos_dens_both_1 / p_hos_dens_both_2 / p_hos_dens_both_3) +
      plot_layout(heights = c(3,1,1))
    
    p_global <- (p_landsc | plot_right) + plot_layout(widths = c(3,1)) + plot_annotation(tag_levels = "A")
    
    pdf(file = "./res/fig_assumptions_simulations.pdf", width=9.5, height=12)
    p_global
    dev.off()
  }
}

