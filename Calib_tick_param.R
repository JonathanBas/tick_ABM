
###############################################
### APPROXIMATE BAYESIAN COMPUTATION
###############################################

rm(list=ls(all=TRUE))

## Load data
area_stat_island = "Center"
create_world <- T
source("./Prepare_data_model.R")
library(parallel)

### ABC-SMC - Tick phenology parameters
# Fit pick-up and survival rates using DON and tick burden data
# Code adapted from Minter & Retkute, Epidemics, 2019 (https://github.com/amanda-minter/abc_R/tree/master)

options(dplyr.summarise.inform = FALSE)
dist_fct <- function(tabres,
                     thresh,
                     true_infec_SM = c(val = tck_dat[area_stat_island, "mice_infec_prev_val"], int = tck_dat[area_stat_island, "mice_infec_prev_int"]),
                     true_infec_MMU = c(val=0.04, int=0.04), true_infec_MMP = c(val=0.24, int=0.24),
                     true_res_comp_MMU = c(val=0.1, int=0.1), true_res_comp_MMP = c(val=0.1, int=0.1),
                     true_nymp_dens_park = c(val = tck_dat[area_stat_island, "nymp_dens_park_val"], int = tck_dat[area_stat_island, "nymp_dens_park_int"]),
                     true_nymp_dens_yard = c(val = tck_dat[area_stat_island, "nymp_dens_yard_val"], int = tck_dat[area_stat_island, "nymp_dens_yard_int"]),
                     true_infec_nymp = c(val = tck_dat[area_stat_island, "nip_val"], int = tck_dat[area_stat_island, "nip_inter"]),
                     true_larv_burd_SM = c(val = mean(as.numeric(tck_dat[area_stat_island,c("larv_burd_mice_inf","larv_burd_mice_sup")])), int = tck_dat[area_stat_island,"larv_burd_mice_sup"] - mean(as.numeric(tck_dat[area_stat_island,c("larv_burd_mice_inf","larv_burd_mice_sup")]))),
                     true_nymph_burd_SM = c(val = mean(as.numeric(tck_dat[area_stat_island,c("nymp_burd_mice_inf","nymp_burd_mice_sup")])), int = tck_dat[area_stat_island,"nymp_burd_mice_sup"] - mean(as.numeric(tck_dat[area_stat_island,c("nymp_burd_mice_inf","nymp_burd_mice_sup")]))),
                     true_adul_burd_SM = c(val=0, int=0.5),
                     true_larv_burd_MM = c(val=133.5, int=120.5),
                     true_larv_burd_LM = c(val=287.5, int=267.5)){
  
  res_infec_SM = mean(filter(tabres[[3]], categ=="SM", year_num>=2, tim_samp_june==T)$value)
  res_infec_MMU = mean(filter(tabres[[3]], categ=="MMU", year_num>=2)$value)
  res_infec_MMP = mean(filter(tabres[[3]], categ=="MMP", year_num>=2)$value)
  real_res_comp_MMU = mean(filter(tabres[[8]], categ=="MMU", year_num>=2)$value, na.rm=T)
  real_res_comp_MMP = mean(filter(tabres[[8]], categ=="MMP", year_num>=2)$value, na.rm=T)
  res_infec_nymp = mean(filter(tabres[[5]], categ=="Nymphs", year_num>=2)$value, na.rm=T)
  vec_nymp_dens_park = unique(filter(tabres[[4]], categ=="Nymphs", type_land=="Park", year_num>=1, year_max==T)$value)
  vec_nymp_dens_yard = unique(filter(tabres[[4]], categ=="Nymphs", type_land=="Urban", year_num>=2, year_max==T)$value)
  vec_larv_burd_SM = unique(filter(tabres[[6]], spec=="SM", categ=="Larvae", year_num>=1, year_max==T)$median)
  vec_nymp_burd_SM = unique(filter(tabres[[6]], spec=="SM", categ=="Nymphs", year_num>=1, year_max==T)$median)
  vec_adul_burd_SM = unique(filter(tabres[[6]], spec=="SM", categ=="Adults", year_num>=1, year_max==T)$median)
  vec_larv_burd_MMU = unique(filter(tabres[[6]], spec=="MMU", categ=="Larvae", year_num>=1, year_max==T)$median)
  vec_larv_burd_MMP = unique(filter(tabres[[6]], spec=="MMP", categ=="Larvae", year_num>=1, year_max==T)$median)
  vec_larv_burd_LM = unique(filter(tabres[[6]], spec=="LM", categ=="Larvae", year_num>=1, year_max==T)$median)
  
  is_vect_fluctuating = function(vect){
    length_v = length(vect)
    ifelse(length_v >=3,
           ! (all(diff(vect) >=0) | all(diff(vect) <=0)),
           F)
  }
  
  dist_met = c(val_infec_SM = abs(res_infec_SM - true_infec_SM["val"]) /true_infec_SM["int"],
               val_infec_MMU = abs(res_infec_MMU - true_infec_MMU["val"]) /true_infec_MMU["int"],
               val_infec_MMP = abs(res_infec_MMP - true_infec_MMP["val"]) /true_infec_MMP["int"],
               val_res_comp_MMU = abs(real_res_comp_MMU - true_res_comp_MMU["val"]) /true_res_comp_MMU["int"],
               val_res_comp_MMP = abs(real_res_comp_MMP - true_res_comp_MMP["val"]) /true_res_comp_MMP["int"],
               val_infec_nymph = abs(res_infec_nymp - true_infec_nymp["val"]) /true_infec_nymp["int"],
               val_nymp_dens_park = abs(mean(vec_nymp_dens_park) - true_nymp_dens_park["val"]) /true_nymp_dens_park["int"],
               val_nymp_dens_yard = abs(mean(vec_nymp_dens_yard) - true_nymp_dens_yard["val"]) /true_nymp_dens_yard["int"],
               val_larv_burd_SM = abs(mean(vec_larv_burd_SM) - true_larv_burd_SM["val"]) /true_larv_burd_SM["int"],
               val_nymp_burd_SM = abs(mean(vec_nymp_burd_SM) - true_nymph_burd_SM["val"]) /true_nymph_burd_SM["int"],
               val_adul_burd_SM = abs(mean(vec_adul_burd_SM) - true_adul_burd_SM["val"]) /true_adul_burd_SM["int"],
               val_larv_burd_MMU = abs(mean(vec_larv_burd_MMU) - true_larv_burd_MM["val"]) /true_larv_burd_MM["int"],
               val_larv_burd_MMP = abs(mean(vec_larv_burd_MMP) - true_larv_burd_MM["val"]) /true_larv_burd_MM["int"],
               val_larv_burd_LM = abs(mean(vec_larv_burd_LM) - true_larv_burd_LM["val"]) /true_larv_burd_LM["int"],
               stab_nymp_dens_park = 20 * !ifelse(is_vect_fluctuating(vec_nymp_dens_park), T, max(vec_nymp_dens_park) <= 1.2 * min(vec_nymp_dens_park)),
               stab_larv_burd_SM = 20 * !ifelse(is_vect_fluctuating(vec_larv_burd_SM), T, max(vec_larv_burd_SM) <= 1.2 * min(vec_larv_burd_SM)),
               stab_nymp_burd_SM = 20 * !ifelse(is_vect_fluctuating(vec_nymp_burd_SM), T, max(vec_nymp_burd_SM) <= 1.2 * min(vec_nymp_burd_SM)),
               stab_larv_burd_LM = 20 * !ifelse(is_vect_fluctuating(vec_larv_burd_LM), T, max(vec_larv_burd_LM) <= 1.2 * min(vec_larv_burd_LM)))
  
  dist_met
}

paral_fct = function(core_i, coun_gen, numb_ac_par, prior_tab, w_old, param_prev_gen, cov_mat, runm=runmod, dis_fct=dist_fct){
  
  if(coun_gen == 1){
    param = matrix(NA, 1, ncol(prior_tab))
    for(i in 1:ncol(prior_tab)){
      param[,i] = runif(n=1, min=prior_tab["min",i], max=prior_tab["max",i])
    }
    colnames(param) = colnames(prior_tab)
    
  }else{
    p <- sample(seq(1,numb_ac_par), 1, prob=w_old)
    param <- rtmvnorm(1, mean=as.numeric(param_prev_gen[[coun_gen-1]][p,]), sigma=cov_mat, lower=as.numeric(prior_tab["min",]), upper=as.numeric(prior_tab["max",]))
    
    colnames(param) = colnames(prior_tab)
  }
  
  run_mod <- runm(t_max = 1094*numb_steps_day, numb_steps_day=numb_steps_day, world=world, res_ldsc=res_ldsc, ldsc=ldsc, ldsc_with_NA=ldsc_with_NA, N_cells=N_cells, side_cell=side_cell,
                  print_time = F, plot_world = F, plot_HR = F,
                  par_LM_mov = paste0("./calib_param/resl_mov_param_LM_",area_stat_island,".rdata"),
                  par_MMU_mov = paste0("./calib_param/resl_mov_param_MMy_",area_stat_island,".rdata"),
                  par_MMP_mov = paste0("./calib_param/resl_mov_param_MMn_",area_stat_island,".rdata"),
                  par_tick = param)
  dist <- dis_fct(tabres = run_mod, thresh = vthresh[coun_gen])
  
  distab = t(dist) ; colnames(distab) = names(dist)
  write.table(as.data.frame(param), "./temp_param_storage.csv", append=T, sep=";", row.names=F, col.names=F)
  write.table(as.data.frame(distab), "./temp_dist_storage.csv", append=T, sep=";", row.names=F, col.names=F)

  return(dist)
}

numb_acc_part = 20
numb_gener = 7
vthresh = c(5, 4, 3, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1)

# Boundaries of prior (uniform distribution)
pri = data.frame(log_gamma_LM_L = log(c(0.001, 0.05)),
                 log_gamma_LM_N = log(c(0.001, 0.05)),
                 log_gamma_LM_A = log(c(0.001, 0.2)),
                 log_gamma_MMU_L = log(c(0.001, 0.05)),
                 log_gamma_MMP_L = log(c(0.001, 0.05)),
                 log_gamma_MM_N = log(c(0.001, 0.05)),
                 log_gamma_MM_A = log(c(0.001, 0.2)),
                 log_gamma_SM_L = log(c(0.001, 0.05)),
                 log_gamma_SM_N = log(c(0.001, 0.05)),
                 lambda_urban = c(0.0047, 0.02),
                 mult_fact_nb_eggs_per_adul = c(1.5, 3.5),
                 log_beta_HT = log(c(0.0001, 0.5)),
                 log_beta_T_SM =log(c(0.0001, 0.5)),
                 eps_T_MM = c(0, 1))

rownames(pri) = c("min", "max")
n_param = ncol(pri)

resl = list()
l_dist = list()
w.old<-matrix(ncol=1,nrow=numb_acc_part)
w.new<-matrix(ncol=1,nrow=numb_acc_part)

ncores = 30
cl<-makeForkCluster(ncores)
clusterSetRNGStream(cl)
chrono_start <- proc.time()[3]

write(paste0("ABC-SMC calibration of tick parameters for the ", area_stat_island, " area:\n"),
      paste0("./Calibration_tick_param_", area_stat_island, ".txt"), append = F)
for(count_gener in 1:numb_gener){
  cat(paste0("\nGeneration: ", count_gener, "\n"))
  write(paste0("Started Generation ", count_gener, "/", numb_gener),
        paste0("./Calibration_tick_param_", area_stat_island, ".txt"), append = T)
  count_propos_part <- 0
  count_accep_part <- 0
  resl[[count_gener]] <- matrix(ncol=n_param, nrow=numb_acc_part)
  l_dist[[count_gener]] <- rep(NA, 3)
  
  write.table(as.data.frame(t(colnames(pri))), "./temp_param_storage.csv", append=F, sep=";", row.names=F, col.names=F)
  write.table(NULL, "./temp_dist_storage.csv", append=F, sep=";", row.names=F, col.names=F)

  while((count_propos_part < numb_acc_part * 5)){
    
    prop_seed = parSapply(cl, X=1:ncores, FUN=paral_fct,
                          coun_gen=count_gener, numb_ac_par=numb_acc_part, prior_tab=pri, w_old=w.old, param_prev_gen=resl, cov_mat=sigma)
    
    count_propos_part <- count_propos_part + ncol(prop_seed)
    
    cat(paste0("\nUntil now: ", count_propos_part, " proposed in generation ", count_gener))
  }
  
  all_dist_prop <- read.table("./temp_dist_storage.csv", sep=";")
  all_dist_prop[is.na(all_dist_prop)] <- 20
  sum_dist <- rowSums(all_dist_prop, na.rm=T)
  min_dist <- which(sum_dist <= sort(sum_dist, decreasing=F)[numb_acc_part])
  all_prop <- read.table("./temp_param_storage.csv", sep=";", header=T)
  paramet <- t(as.matrix(apply(all_prop[min_dist,], 2, FUN=median)))
  resl[[count_gener]] <- all_prop[min_dist,]

  # Calculate weights
  for(accep_part_i in 1:numb_acc_part){
    w1<-prod(sapply(1:n_param, function(b) dunif(resl[[count_gener]][accep_part_i,b], min=pri["min",b], max=pri["max",b])))
    if(count_gener==1){
      w2 <- 1
    }else{
      w2 <- sum(sapply(1:numb_acc_part, function(a) w.old[a]* dtmvnorm(as.numeric(resl[[count_gener]][accep_part_i,]), mean=as.numeric(resl[[count_gener-1]][a,]), sigma=sigma, lower=as.numeric(pri["min",]), upper=as.numeric(pri["max",]))))
    }
    w.new[accep_part_i] <- w1/w2
  }
  
  sigma <- cov(resl[[count_gener]])
  w.old<-w.new/sum(w.new)
  
  accep_rate <- count_accep_part/count_propos_part
  cat(paste0("\nAcceptance rate for generation ", count_gener, ": ", round(accep_rate,2), " (", count_accep_part, "/", count_propos_part, ")\n"))
  
  write(paste0("Acceptance rate: ", round(accep_rate,2), ".\n"),
        paste0("./Calibration_tick_param_", area_stat_island, ".txt"), append = T)
  
  save(resl, file = paste0("./resl_tick_param_", area_stat_island, "_UNCOMPLETE.rdata"))
}

write("Finished last generation.",
      paste0("./Calibration_tick_param_", area_stat_island, ".txt"), append = T)
print(paste("Calculation time:", round((proc.time()[3]-chrono_start)/3600, 2), "hours"))
stopCluster(cl)
save(resl, file = paste0("./resl_tick_param_", area_stat_island, ".rdata"))


