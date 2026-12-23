
###############################################
### APPROXIMATE BAYESIAN COMPUTATION
###############################################

rm(list=ls(all=TRUE))

## Load data
area_stat_island = "Center"
create_world <- T
source("./Prepare_data_model.R")
library(parallel)

### ABC-SMC algorithm for calibration of movement parameters
## Code adapted from Minter & Retkute, Epidemics, 2019 (https://github.com/amanda-minter/abc_R/tree/master)

options(dplyr.summarise.inform = FALSE)
dist_fct <- function(obser_hosts, which_spec=c("LM", "MMn", "MMy")){
  
  comp_mod_data = as.data.frame(obser_hosts
                                %>% group_by(spec, dist_cat)
                                %>% summarise(mean_prop_present_model = mean(value_prop_present))
                                %>% merge(y = filter(datsum, area_isl==area_stat_island), by = c("spec", "dist_cat"))
                                %>% filter(spec %in% which_spec))
  
  dist_met = abs(comp_mod_data$mean_prop_present_model - comp_mod_data$prop_est)
  
  dist_met
}

calib_param_mov = function(which_spec = c("LM", "MMn", "MMy"),
                           numb_acc_part = 20, numb_gener = 5,
                           thresh = c(0.3, 0.25, 0.2, 0.15, 0.1), # Vector of distance thresholds
                           pri = data.frame(nb_spec=c(10,800), m_spec_P=c(-3,3), h_spec_P=c(-10,10))){ # Boundaries of prior (uniform distribution)
  
  rownames(pri) = c("min", "max")
  n_param = ncol(pri)
  
  resl = list()
  l_dist = list()
  w.old<-matrix(ncol=1,nrow=numb_acc_part)
  w.new<-matrix(ncol=1,nrow=numb_acc_part)
  
  write(paste0("ABC-SMC calibration of ", which_spec, " movements parameters:\n"),
        paste0("./Calibration_", which_spec, "_mov_param.txt"), append = F)
  for(count_gener in 1:numb_gener){
    cat(paste0("\nGeneration: ", count_gener, "\n"))
    write(paste0("Started Generation ", count_gener, "/", numb_gener),
          paste0("./Calibration_", which_spec, "_mov_param.txt"), append = T)
    count_propos_part <- 0
    count_accep_part <- 0
    resl[[count_gener]] <- matrix(ncol=n_param, nrow=numb_acc_part)
    l_dist[[count_gener]] <- rep(NA, 3)
    
    while((count_accep_part < numb_acc_part)){
      
      if(count_gener == 1){
        propos_nb_spec = round(runif(n=1, min=pri["min","nb_spec"], max=pri["max","nb_spec"]))
        propos_m_spec_P = runif(n=1, min=pri["min","m_spec_P"], max=pri["max","m_spec_P"])
        propos_h_spec_P = runif(n=1, min=pri["min","h_spec_P"], max=pri["max","h_spec_P"])
        
      }else{
        p <- sample(seq(1,numb_acc_part), 1, prob=w.old)
        param <- rtmvnorm(1,mean=resl[[count_gener-1]][p,], sigma=sigma, lower=as.numeric(pri["min",]), upper=as.numeric(pri["max",]))
        
        propos_nb_spec = round(param[1])
        propos_m_spec_P = param[2]
        propos_h_spec_P = param[3]
      }
      count_propos_part <- count_propos_part + 1
      
      run_mod <- runmod(t_max = 200*numb_steps_day, numb_steps_day=numb_steps_day,
                        world=world, res_ldsc=res_ldsc, ldsc=ldsc, ldsc_with_NA=ldsc_with_NA, N_cells=N_cells, side_cell=side_cell,
                        plot_world=F, plot_HR = F, print_time=F, condi_adult_pop=F,
                        LM_nb = ifelse(which_spec=="LM", propos_nb_spec, 2),
                        MMP_nb = ifelse(which_spec=="MMn", propos_nb_spec, 2),
                        MMU_nb = ifelse(which_spec=="MMy", propos_nb_spec, 2),
                        LM_m_P = ifelse(which_spec=="LM", propos_m_spec_P, 0),
                        MMP_m_P = ifelse(which_spec=="MMn", propos_m_spec_P, 0),
                        MMU_m_P = ifelse(which_spec=="MMy", propos_m_spec_P, 0),
                        LM_h_P = ifelse(which_spec=="LM", propos_h_spec_P, 1),
                        MMP_h_P = ifelse(which_spec=="MMn", propos_h_spec_P, 1),
                        MMU_h_P = ifelse(which_spec=="MMy", propos_h_spec_P, 1),
                        par_tick = paste0("./calib_param/resl_tick_param_Center.rdata"))
                        
      dist <- dist_fct(run_mod[[1]], which_spec = which_spec)
      
      l_dist[[count_gener]] <- rbind(l_dist[[count_gener]], dist)
      dist_test <- prod(dist <= thresh[count_gener])
      
      if(dist_test){
        count_accep_part <- count_accep_part + 1
        cat(paste0("Proposed particle: accepted. "))
        resl[[count_gener]][count_accep_part,] <- c(propos_nb_spec, propos_m_spec_P, propos_h_spec_P)
        
        # Calculate weights
        w1<-prod(sapply(1:n_param, function(b) dunif(resl[[count_gener]][count_accep_part,b], min=pri["min",b], max=pri["max",b])))
        if(count_gener==1){
          w2 <- 1
        }else{
          w2 <- sum(sapply(1:numb_acc_part, function(a) w.old[a]* dtmvnorm(resl[[count_gener]][count_accep_part,], mean=resl[[count_gener-1]][a,], sigma=sigma, lower=as.numeric(pri["min",]), upper=as.numeric(pri["max",]))))
        }
        w.new[count_accep_part] <- w1/w2
        
      }else{
        cat(paste0("Proposed particle: rejected. "))
      }
      cat(paste0("Until now: ", count_accep_part, " accepted for ", count_propos_part, " proposed in generation ", count_gener))
    }
    
    colnames(resl[[count_gener]]) = c("nb_spec", "m_spec_P", "h_spec_P")
    sigma <- cov(resl[[count_gener]]) # 0.5
    w.old<-w.new/sum(w.new)
    
    l_dist[[count_gener]] <- l_dist[[count_gener]][-1,]
    accep_rate <- count_accep_part/count_propos_part
    cat(paste0("\nAcceptance rate for generation ", count_gener, ": ", round(accep_rate,2), " (", count_accep_part, "/", count_propos_part, ")\n"))
    
    write(paste0("Acceptance rate: ", round(accep_rate,2), ".\n"),
          paste0("./Calibration_", which_spec, "_mov_param.txt"), append = T)
    
    save(resl, file = paste0("./resl_mov_param_UNCOMPLETE_", which_spec, "_", area_stat_island, ".rdata"))
  }
  write("Finished last generation.",
        paste0("./Calibration_", which_spec, "_mov_param.txt"), append = T)
  
  save(resl, file = paste0("./resl_mov_param_", which_spec, "_", area_stat_island, ".rdata"))
}

cl<-makeForkCluster(3)
clusterSetRNGStream(cl)
chrono_start <- proc.time()[3]
res_all_sim = parLapply(cl, X=c("LM", "MMn", "MMy"), fun=calib_param_mov)
print(paste("Calculation time:", round((proc.time()[3]-chrono_start)/60, 2), "minutes."))
stopCluster(cl)


