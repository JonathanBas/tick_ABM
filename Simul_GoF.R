
###############################################
### Goodness of Fit
###############################################

rm(list=ls(all=TRUE))

## Load data
area_stat_island = "Center"
create_world <- T
source("./Prepare_data_model.R")
library(parallel)
alread_comp <- T

##########################################################################
## Run model based on calibrated parameters

nsimu = 30

if(! alread_comp){
  chrono_start <- proc.time()[3]
  
  cl<-makeForkCluster(min(3, nsimu))
  clusterSetRNGStream(cl)
  res_all_sim = parLapply(cl, X=1:nsimu, fun=runmod, t_max = 1094*numb_steps_day, numb_steps_day=numb_steps_day,
                          world=world, res_ldsc=res_ldsc, ldsc=ldsc, ldsc_with_NA=ldsc_with_NA, N_cells=N_cells, side_cell=side_cell,
                          plot_world=F, plot_HR = F, print_time=T, condi_adult_pop=F,
                          par_LM_mov = paste0("./calib_param/resl_mov_param_LM_",area_stat_island,".rdata"),
                          par_MMU_mov = paste0("./calib_param/resl_mov_param_MMy_",area_stat_island,".rdata"),
                          par_MMP_mov = paste0("./calib_param/resl_mov_param_MMn_",area_stat_island,".rdata"),
                          par_tick = paste0("./calib_param/resl_tick_param_Center.rdata"))
  stopCluster(cl)

  res_tab_all <- list()
  for(tab_i in 1:9){
    res_tab_all[[tab_i]] <- data.frame()
    for(sim_i in 1:nsimu){
      res_tab_all[[tab_i]] <- bind_rows(res_tab_all[[tab_i]], mutate(res_all_sim[[sim_i]][[tab_i]], simu = sim_i))
    }
  }
  save(res_tab_all, file = paste0("./res/res_tab_all_", area_stat_island, ".Rdata"))
  
  print(paste("Calculation time:", round(proc.time()[3]-chrono_start, 2), "seconds"))
  
}else{
  load(file = paste0("./res/res_tab_all_", area_stat_island, ".Rdata"))
}

##########################################################################
### Makes GoF figure

if(FALSE){
  list_sites <- c("Center", "North", "South")
  
  ## Host detection: model VS data
  
  tabplot_hos_dens <- lapply(X = list_sites, FUN = function(site_k){
    load(file = paste0("./res/res_tab_all_", site_k, ".Rdata"))
    tab_k <- as.data.frame(res_tab_all[[1]] %>%
                             group_by(spec, dist_cat) %>%
                             summarise(prop_est = median(value_prop_present),
                                       prop_inf = quantile(value_prop_present, probs=0.025),
                                       prop_sup = quantile(value_prop_present, probs=0.975)) %>%
                             mutate(mod_or_data = "Model") %>%
                             rbind(y = cbind(filter(datsum, spec!="SM", area_isl==site_k)[,c("spec","dist_cat","prop_est","prop_inf","prop_sup")],
                                             mod_or_data = "Data")) %>%
                             mutate(dist_cat = factor(dist_cat, labels = c("Park", "Residential\nbordering park", "Residential not\nbordering park"))) %>%
                             mutate(Site = site_k))
    return(tab_k)
  })
  tabplot_hos_dens <- do.call("rbind", tabplot_hos_dens)
  
  p_pres_hosts = ggplot(data=tabplot_hos_dens, aes(x=dist_cat, y=prop_est, ymin=prop_inf, ymax=prop_sup, col=mod_or_data, shape=mod_or_data)) +
    ylim(0, NA) +
    geom_pointrange(position = position_dodge(width = 0.4)) +
    scale_color_manual(name=NULL, values=c("Model"="darkred", "Data"="royalblue4")) +
    scale_shape_manual(name=NULL, values=c("Model"=17, "Data"=16)) +
    facet_grid(spec ~ Site) +
    xlab(NULL) + ylab("Proportion of units with at least one individual observed") +
    theme_bw() +
    theme(legend.position = c(0.87, 0.92),
          legend.background = element_rect(colour="black"),
          axis.text.x = element_text(angle=90, vjust=0.5, hjust=1))
  p_pres_hosts
  
  ### Predicted tick density time series (and data)
  
  tabplot_tick_dens <- lapply(X = list_sites, FUN = function(site_k){
    load(file = paste0("./res/res_tab_all_", site_k, ".Rdata"))
    tab_k <- as.data.frame(res_tab_all[[4]] %>%
                             filter(type_land=="Park") %>%
                             group_by(time, categ) %>%
                             summarise(val_pred = median(value),
                                       inf_pred = quantile(value, probs = 0.025),
                                       sup_pred = quantile(value, probs = 0.975)) %>%
                             mutate(Site = site_k))
    return(tab_k)
  })
  tabplot_tick_dens <- do.call("rbind", tabplot_tick_dens)
  
  dattick_plot <- lapply(X = list_sites, FUN = function(site_k){
    load(file = paste0("./res/res_tab_all_", site_k, ".Rdata"))
    tab_k <- data.frame(Site = site_k,
                        time = unique(filter(res_tab_all[[4]], year_max, categ=="Nymphs", type_land=="Park")$time),
                        val = log(tck_dat[site_k,]$nymp_dens_park_val +1),
                        inf = log(tck_dat[site_k,]$nymp_dens_park_val - tck_dat[site_k,]$nymp_dens_park_int +1),
                        sup = log(tck_dat[site_k,]$nymp_dens_park_val + tck_dat[site_k,]$nymp_dens_park_int +1))
    return(tab_k)
  })
  dattick_plot <- do.call("rbind", dattick_plot)
  
  scal_time_fig <- data.frame(breaks_v = seq(0, max(tabplot_tick_dens$time), by=1000)) %>%
    mutate(lab_v = breaks_v /numb_steps_day)
  
  p_dens_tick = ggplot() +
    geom_ribbon(data = tabplot_tick_dens,
                aes(x=time, ymin=log(inf_pred+1), ymax=log(sup_pred+1), fill=categ), alpha=0.3) +
    geom_line(data = tabplot_tick_dens,
              aes(x=time, y=log(val_pred+1), col=categ), size=0.6) +
    geom_crossbar(data = dattick_plot,
                  aes(x = time,
                      y = val,
                      ymin = inf,
                      ymax = sup,
                      alpha = "DON data"),
                  width = 100) +
    facet_grid(Site ~ ., scales = "free_y") +
    scale_color_brewer(type="qual", palette=2, name="Predicted\ndensity:") +
    scale_fill_brewer(type="qual", palette=2, name="Predicted\ndensity:") +
    scale_alpha_manual(name=NULL, values=0) +
    scale_x_continuous(name = "Days", breaks = scal_time_fig$breaks_v, labels = scal_time_fig$lab_v) +
    ylab("Tick density in environment (/100m²), log scale") +
    theme_bw() + theme(legend.position = "right", #c(0.52, 0.33),
                       legend.box = "vertical", #"horizontal",
                       legend.background = element_rect(colour="black"))
  p_dens_tick
  
  ### Infection prevalence in mice and ticks: model VS data
  
  tabplot_infec_prev <- lapply(X = list_sites, FUN = function(site_k){
    load(file = paste0("./res/res_tab_all_", site_k, ".Rdata"))
    tab_k <- as.data.frame(filter(res_tab_all[[3]], categ=="SM", tim_samp_june, year_num>=2)[,c("time","categ","value")] %>%
                             rbind(filter(res_tab_all[[5]], categ=="Nymphs", tim_samp_june, year_num>=2)[,c("time","categ","value")]) %>%
                             group_by(categ) %>%
                             summarise(val = median(value, na.rm=T),
                                       inf = quantile(value, probs=0.025, na.rm=T),
                                       sup = quantile(value, probs=0.975, na.rm=T)) %>%
                             mutate(mod_or_data = "Model") %>%
                             rbind(c("Nymphs",
                                     tck_dat[site_k,]$nip_val,
                                     tck_dat[site_k,]$nip_val - tck_dat[site_k,]$nip_inter,
                                     tck_dat[site_k,]$nip_val + tck_dat[site_k,]$nip_inter,
                                     "Data")) %>%
                             rbind(c("SM",
                                     tck_dat[site_k,]$mice_infec_prev_val,
                                     tck_dat[site_k,]$mice_infec_prev_val - tck_dat[site_k,]$mice_infec_prev_int,
                                     tck_dat[site_k,]$mice_infec_prev_val + tck_dat[site_k,]$mice_infec_prev_int,
                                     "Data")) %>%
                             mutate(val=as.numeric(val), inf=as.numeric(inf), sup=as.numeric(sup),
                                    categ = factor(categ, levels=c("SM","Nymphs"),
                                                   labels=c("SM" = "Mice",
                                                            "Nymphs" = "Nymphs in\nenvironment"))) %>%
                             mutate(Site = site_k))
    return(tab_k)
  })
  tabplot_infec_prev <- do.call("rbind", tabplot_infec_prev)
  tabplot_infec_prev$categ2 <- paste0(tabplot_infec_prev$categ, "\n(", tabplot_infec_prev$Site, ")")
  
  p_infec_prev = ggplot(data = filter(tabplot_infec_prev,
                                      grepl("Mice", categ2) | (categ2 %in% c("Nymphs in\nenvironment\n(Center)","Nymphs in\nenvironment\n(South)"))),
                        aes(x=categ2, y=val, ymin=inf, ymax=sup, col=mod_or_data, shape=mod_or_data)) +
    ylim(0, NA) +
    geom_pointrange(position = position_dodge(width = 0.4)) +
    scale_color_manual(name=NULL, values=c("Model"="darkred", "Data"="royalblue4")) +
    scale_shape_manual(name=NULL, values=c("Model"=17, "Data"=16)) +
    xlab(NULL) + ylab("Infection\nprevalence") +
    theme_bw() +
    theme(legend.position = "right",
          legend.background=element_rect(colour=1),
          axis.text.x = element_text(angle=90, vjust=0.5, hjust=1))
  p_infec_prev
  
  ### Combine calibration figures
  
  library(patchwork)
  library(cowplot)
  
  cairo_pdf(file = "./res/fig_GoFo.pdf", width=9.5, height=6)
  plot_grid(p_pres_hosts,
            plot_grid(p_dens_tick, p_infec_prev, ncol=1, rel_heights=c(2.5,1), align="v", axis="l", labels=c("B","C"), label_y=c(0.09,0.2)),
            ncol=2, rel_widths=c(1,1), labels=c("A",NULL), label_y=0.06)
  dev.off()
}

##########################################################################

### Posterior intervals of host parameters

if(FALSE){
  area_site <- dim(ldsc)[c(1,2)] * res(ldsc)
  area_site <- area_site[1] * area_site[2]

  parmov_LM = paste0("./calib_param/resl_mov_param_LM_",area_stat_island,".rdata")
  parmov_MMU = paste0("./calib_param/resl_mov_param_MMy_",area_stat_island,".rdata")
  parmov_MMP = paste0("./calib_param/resl_mov_param_MMn_",area_stat_island,".rdata")
  
  poster_interv <- function(what_spec, spec_file, n_samp = 100){
    load(spec_file)
    
    max_gener = length(resl)
    while((max_gener>1) & (sum(is.na(resl[[max_gener]])) == length(resl[[max_gener]]))){
      max_gener = max_gener-1
    }
    
    rand_row <- sample(x = 1:nrow(resl[[max_gener]]), size = n_samp, replace=T)
    nb_spec = resl[[max_gener]][rand_row,"nb_spec"]
    h_spec_P = resl[[max_gener]][rand_row,"h_spec_P"]
    m_spec_P = resl[[max_gener]][rand_row,"m_spec_P"]
    
    print(area_stat_island)
    print(what_spec)
    print("Total abundance (median):")
    print(median(nb_spec))
    print("Density /ha:")
    val_abun <- 10000 * quantile(nb_spec, probs = c(0.025, 0.5, 0.975)) /area_site
    val_abun <- round(val_abun, 2)
    val_abun <- paste0(val_abun[2]," [", val_abun[1], "; ", val_abun[3], "]")
    print(val_abun)
    print("H:")
    val_H <- round(quantile(h_spec_P, probs = c(0.025, 0.5, 0.975)), 2)
    val_H <- paste0(val_H[2]," [", val_H[1], "; ", val_H[3], "]")
    print(val_H)
    print("m:")
    val_m <- round(quantile(m_spec_P, probs = c(0.025, 0.5, 0.975)), 2)
    val_m <- paste0(val_m[2]," [", val_m[1], "; ", val_m[3], "]")
    print(val_m)
  }
  
  poster_interv("LM", parmov_LM)
  poster_interv("MMP", parmov_MMP)
  poster_interv("MMU", parmov_MMU)
  print("SM in parks:")
  SM_dens[area_stat_island, "park_dens_per_ha"]
  print("SM in yards:")
  SM_dens[area_stat_island, "urb_dens_per_ha"]
}

### Posterior intervals of tick parameters

if(FALSE){
  load(paste0("./calib_param/resl_tick_param_Center.rdata"))
  
  max_gener = length(resl)
  while((max_gener>1) & (sum(is.na(resl[[max_gener]])) == length(resl[[max_gener]]))){
    max_gener = max_gener-1
  }
  partick <- resl[[max_gener]]
  
  rand_row <- sample(x = 1:nrow(partick), size = 100, replace=T)
  tickpar = partick[rand_row,]
  
  tickpar2 <- apply(X=tickpar, MARGIN=2, FUN = function(vec_k){
    quant_k <- round(quantile(vec_k, probs = c(0.025, 0.5, 0.975)), 2)
    quant_k <- paste0(quant_k[2]," [", quant_k[1], "; ", quant_k[3], "]")
    return(quant_k)
  })
  
  print(tickpar2)
  
  print("Lambda urban:")
  round(quantile(tickpar$lambda_urban, probs = c(0.025, 0.5, 0.975)), 3)
}

