library("NetLogoR")
library("quickPlot")
library("dplyr")
library("tidyr")
library("raster")
library("Hmisc")
library("ggplot2")
library("tmvtnorm")
library("RColorBrewer")
library("ggpubr")
library("pracma")

if(! exists("area_stat_island")){
  area_stat_island = "Center"
}
numb_steps_day = 4

tab_area_neighb = data.frame(neighb_name = c("Castleton Corners","Lighthouse Hill","Todt Hill","Princes Bay and Annadale","Tottenville and Charleston"),
                             area_isl = c("North", "Center", "Center", "South", "South"))

###############################################
### LOAD HOST AND TICK DATA
###############################################

### Host data:

datsum <- read.table("./datsum.csv", sep=";", header=T)

SM_dens <- data.frame(area_isl = c("Center", "North", "South"),
                      urb_dens_per_ha = c(15.8, 20.2, 8.9),
                      park_dens_per_ha = c(54.2, 113.4, 20.4))
rownames(SM_dens) <- SM_dens$area_isl

### Tick data:

tck_dat = data.frame(row.names = c("North", "Center", "South"),
                     nymp_dens_park_val = c(0.35, 13.2, 5.0),
                     nymp_dens_park_int = c(0.25, 3.9, 2.0),
                     nymp_dens_yard_val = c(0.03, 0.4, 0.2),
                     nymp_dens_yard_int = c(0.02, 0.2, 0.1),
                     nip_val = c(NA, 0.21, 0.23),
                     nip_inter = c(NA, 0.04, 0.04),
                     mice_infec_prev_val = c(0.26, 0.29, 0.30),
                     mice_infec_prev_int = c(0.13, 0.10, 0.11),
                     larv_burd_mice_inf = c(0, 1, 16),
                     larv_burd_mice_sup = c(19, 75, 104),
                     nymp_burd_mice_inf = c(0, 0, 1),
                     nymp_burd_mice_sup = c(2, 6, 29))

###############################################
### PREPARE SEASONALITY FUNCTIONS
###############################################

tim = 1:10000
day_year = tim %% 365

seaso_larv2 = dlnorm(day_year - 172, log(49), 0.2)
seaso_larv = seaso_larv2
seaso_larv = (seaso_larv /max(seaso_larv)) *0.75

seaso_nymp = dlnorm(day_year - 133, log(15), 0.7)
seaso_nymp = (seaso_nymp /max(seaso_nymp)) *0.75
seaso_nymp[seaso_larv > 0] = 0

seaso_adul = dlnorm(day_year, log(312) + 0.01^2, 0.01)
seaso_adul = (seaso_adul /max(seaso_adul)) *0.75

seaso_larv = rep(seaso_larv, each = numb_steps_day)
seaso_nymp = rep(seaso_nymp, each = numb_steps_day)
seaso_adul = rep(seaso_adul, each = numb_steps_day)
day_year = rep(day_year, each = numb_steps_day)

###############################################
### CREATION WORLD
###############################################

if(create_world){
  NLCD_aggr <- raster::raster(x = "./NLCD_aggr.gri")
  
  if(area_stat_island == "North"){
    xmin=1819000; xmax=xmin+35*90; ymin=2165500; ymax=ymin+35*90 # Castleton Corners
  }else if(area_stat_island == "Center"){
    xmin=1817900; xmax=xmin+40*90; ymin=2161500; ymax=ymin+40*90 # Lighhouse Hill + Todt Hill
  }else if(area_stat_island == "South"){
    xmin=1811200; xmax=xmin+70*90; ymin=2150800; ymax=ymin+70*90 # Princes Bay + Tottenville
  }
  e <- as(raster::extent(xmin, xmax, ymin, ymax), 'SpatialPolygons')
  raster::crs(e) <- raster::crs(NLCD_aggr)
  ldsc <- raster::crop(NLCD_aggr, e)
  side_cell = res_ldsc = unique(raster::res(ldsc))
  side_lands = max(dim(ldsc))
  N_cells <- length(ldsc)
  ldsc_with_NA = ldsc
  ldsc[is.na(ldsc)] = -1
  
  ### Calculation of urban cells distance to closest parks
  for_dist_urb <- ldsc
  raster::values(for_dist_urb)[raster::values(for_dist_urb) == 0] = NA
  raster_dist_park <- raster::distance(for_dist_urb)
  
  ### Calculation of park cells distance to closest urban cells
  for_dist_park <- ldsc
  raster::values(for_dist_park)[raster::values(for_dist_park) == 1] = NA
  raster_dist_urb <- raster::distance(for_dist_park)
  
  ### Raster with distance to edge (positive in parks, negative in urban)
  raster_dist_edge = raster_dist_urb
  raster_dist_edge[raster_dist_edge == 0] = -raster_dist_park[raster_dist_edge == 0]
  raster_dist_edge[is.na(ldsc_with_NA)] = NA
  
  ### Distance to park: categories
  raster_dist_cat_park <- as.factor(raster::cut(raster_dist_park, c(-1, 0.0001, side_cell*sqrt(2)+0.0001, 10^10)))

  raster::values(raster_dist_cat_park) <- factor(ifelse(raster::values(raster_dist_cat_park)==1,
                                                "in_park",
                                                ifelse(raster::values(raster_dist_cat_park)==2,
                                                       paste0("0_",side_cell),
                                                       ifelse(raster::values(raster_dist_cat_park)==3,
                                                              paste0(side_cell,"_",5*side_cell),
                                                              ifelse(raster::values(raster_dist_cat_park)==4,
                                                                     paste0(5*side_cell,"_max"),
                                                                     NA)))),
                                         levels = c("in_park", paste0("0_",side_cell), paste0(side_cell,"_",5*side_cell), paste0(5*side_cell,"_max")))
  
  ### Creation of empty rasters for different layers ('trash' and 'fences' rasters unused as of now)
  raster_trash = raster_fences = raster_ticks = ldsc
  raster::values(raster_trash) = raster::values(raster_fences) = raster::values(raster_ticks) = 0
  
  ### Creation of world layers
  
  land_type <- raster2world(ldsc)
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
  
  world <- stackWorlds(land_type, dist_edge, dist_park, dist_cat_park, S_hos_SM, I_hos_SM, V_hos_SM, S_eggs, S_larv_env, S_engor_larv, S_nymp_env, S_engor_nymp, S_adul_env, I_larv_env, I_engor_larv, I_nymp_env, I_engor_nymp, I_adul_env, S_larv_onSM, S_nymp_onSM, S_adul_onSM, I_larv_onSM, I_nymp_onSM, I_adul_onSM, land_trash, land_fences)
}

###############################################
### FUNCTION TO RUN MODEL
###############################################

runmod <- function(seed_i, t_max, numb_steps_day=numb_steps_day, world=world, res_ldsc=res_ldsc, ldsc=ldsc, ldsc_with_NA=ldsc_with_NA, N_cells=N_cells, side_cell=side_cell,
                   print_time=T, plot_world=F, plot_HR=F, condi_adult_pop=T,
                   par_LM_mov=NULL, par_MMU_mov=NULL, par_MMP_mov=NULL, LM_nb, MMU_nb, MMP_nb, LM_h_P, MMU_h_P, MMP_h_P, LM_m_P, MMU_m_P, MMP_m_P,
                   mu_SM_park = SM_dens[area_stat_island, "park_dens_per_ha"], mu_SM_urban = SM_dens[area_stat_island, "urb_dens_per_ha"],
                   target_nymp_dens_envt_park = tck_dat[area_stat_island,]$nymp_dens_park_val, target_nymp_dens_envt_urban = tck_dat[area_stat_island,]$nymp_dens_yard_val,
                   par_tick){
  
  ## Fixed host parameters:
  HR_LM=1827; HR_MMU=780; HR_MMP=411; sd_sec_hab_sel_LM=3; sd_sec_hab_sel_MMU=3; sd_sec_hab_sel_MMP=3;
  eta_LM=0.99; eta_MMU=0.037; eta_MMP=0.037; eta_SM=0.036; nu_SM=0.008;
  
  ## Fixed tick parameters:
  molt_proba = 0.4; lambda_park = 0.0047; gamma_SM_A = 0; beta_T_LM=0; alpha_L = 0.33; alpha_N = 0.2; alpha_A = 0.1;
  
  ## Unused parameters (for now):
  vac_rate_SM=0; m_LM_T=0; m_LM_F=0; m_MMU_T=0; m_MMU_F=0; m_MMP_T=0; m_MMP_F=0;
  
  ## Calibrated parameters:
  #####
  
  # Calibrated host movement parameters:
  # If all "par_mov" objects are not NULL and chains of characters, then they are R objects with calibrated values
  if (is.character(par_LM_mov) & is.character(par_MMU_mov) & is.character(par_MMP_mov)){ 
    
    load(par_LM_mov) # Imports R object for LM that is a list of ABC generations, and we take the last generation
    max_gener = length(resl)
    while((max_gener>1) & (sum(is.na(resl[[max_gener]])) == length(resl[[max_gener]]))){
      max_gener = max_gener-1
    }
    rand_row <- sample(x = 1:nrow(resl[[max_gener]]), size = 1)
    nb_LM = resl[[max_gener]][rand_row,"nb_spec"]; h_LM_P = resl[[max_gener]][rand_row,"h_spec_P"]; m_LM_P = resl[[max_gener]][rand_row,"m_spec_P"]
    
    load(par_MMU_mov) # Imports R object for MMU that is a list of ABC generations, and we take the last generation
    max_gener = length(resl)
    while((max_gener>1) & (sum(is.na(resl[[max_gener]])) == length(resl[[max_gener]]))){
      max_gener = max_gener-1
    }
    rand_row <- sample(x = 1:nrow(resl[[max_gener]]), size = 1)
    nb_MMU = resl[[max_gener]][rand_row,"nb_spec"]; h_MMU_P = resl[[max_gener]][rand_row,"h_spec_P"]; m_MMU_P = resl[[max_gener]][rand_row,"m_spec_P"]
    
    load(par_MMP_mov) # Imports R object for MMP that is a list of ABC generations, and we take the last generation
    max_gener = length(resl)
    while((max_gener>1) & (sum(is.na(resl[[max_gener]])) == length(resl[[max_gener]]))){
      max_gener = max_gener-1
    }
    rand_row <- sample(x = 1:nrow(resl[[max_gener]]), size = 1)
    nb_MMP = resl[[max_gener]][rand_row,"nb_spec"]; h_MMP_P = resl[[max_gener]][rand_row,"h_spec_P"]; m_MMP_P = resl[[max_gener]][rand_row,"m_spec_P"]
    
  }else{ # Otherwise, we take the movement parameters entered by hand
    nb_LM=LM_nb; nb_MMU=MMU_nb; nb_MMP=MMP_nb; h_LM_P=LM_h_P; h_MMU_P=MMU_h_P; h_MMP_P=MMP_h_P; m_LM_P=LM_m_P; m_MMU_P=MMU_m_P; m_MMP_P=MMP_m_P
  }

  # Calibrated tick parameters: Either the file name of an R object, or a table
  if(is.character(par_tick)){ # If "par_tick" is a chain of characters, then it is an R object with calibrated values
    load(par_tick) # Imports R object named "resl"
    if(is.list(resl)){ # If it a list of ABC generations, we take the last generation
      max_gener = length(resl)
      while((max_gener>1) & (sum(is.na(resl[[max_gener]])) == length(resl[[max_gener]]))){
        max_gener = max_gener-1
      }
      partick <- resl[[max_gener]]
    }
  }else if(is.matrix(par_tick) | is.data.frame(par_tick)){ # If "par_tick is already a table
    partick <- par_tick
  }
  # If there are several rows in the table of tick parameters, then we sample randomly one of them
  if(nrow(partick) > 1){
    partick <- partick[sample(x = 1:nrow(partick), size = 1),]
  }
  # Attributes parameter values
  gamma_LM_L = exp(partick[,"log_gamma_LM_L"]); gamma_LM_N = exp(partick[,"log_gamma_LM_N"]); gamma_LM_A = exp(partick[,"log_gamma_LM_A"]);
  gamma_MMU_L = exp(partick[,"log_gamma_MMU_L"]); gamma_MMU_N = exp(partick[,"log_gamma_MM_N"]); gamma_MMU_A = exp(partick[,"log_gamma_MM_A"]);
  gamma_MMP_L = exp(partick[,"log_gamma_MMP_L"]); gamma_MMP_N = exp(partick[,"log_gamma_MM_N"]); gamma_MMP_A = exp(partick[,"log_gamma_MM_A"]);
  gamma_SM_L = exp(partick[,"log_gamma_SM_L"]); gamma_SM_N = exp(partick[,"log_gamma_SM_N"]);
  lambda_urban = partick[,"lambda_urban"]; mult_fact_nb_eggs_per_adul = partick[,"mult_fact_nb_eggs_per_adul"];
  beta_HT = exp(partick[,"log_beta_HT"]); beta_T_SM = exp(partick[,"log_beta_T_SM"]); eps_T_MMU = partick[,"eps_T_MM"]; eps_T_MMP = partick[,"eps_T_MM"];
  #####
  
  ### We define what are the data sampling times and the year:
  samp_time = (1:ceil(t_max/4)) %% 365
  samp_time_june = ((samp_time > 145) & (samp_time < 175))
  samp_time_august = ((samp_time > 205) & (samp_time < 235))
  year_numb = (1:ceil(t_max/4)) %/% 365 +1
  
  samp_time = rep(samp_time, each = numb_steps_day)
  samp_time_june = rep(samp_time_june, each = numb_steps_day)
  samp_time_august = rep(samp_time_august, each = numb_steps_day)
  year_numb = rep(year_numb, each = numb_steps_day)
  
  ### Number of eggs per adult is not a parameter but is set in order to have a stable population in parks (hence the use of lambda_park)
  ### We also define a "true_n_eggs_per_adul" with a multiplicative factor
  n_surv_eggs_per_adul = exp(712*lambda_park) /(molt_proba^2)
  true_n_eggs_per_adul = round(mult_fact_nb_eggs_per_adul * n_surv_eggs_per_adul)
  
  ### Initial population of ticks in environment:
  world <- NLset(world=world, agents=NetLogoR::patches(world), var="S_larv_env", val=rpois(nrow(NetLogoR::patches(world)), 0))
  
  ### Creation of LM agents
  loc_prob_LM <- dlogis(x = as.vector(t(world$dist_edge)), location = h_LM_P * res_ldsc, scale = (sqrt(3)*sd_sec_hab_sel_LM*res_ldsc/3.142))
  loc_prob_LM[is.na(raster::values(ldsc_with_NA))] <- 0
  loc_prob_LM <- loc_prob_LM /sum(loc_prob_LM)
  rand_locat_LM <- as.data.frame(PxcorPycorFromCell(world=world, cellNum=sample(1:length(world$land_type), nb_LM, replace=T, prob=loc_prob_LM)))
  LM <- createTurtles(n = nb_LM,
                      coords = cbind(xcor = rand_locat_LM$pxcor, ycor = rand_locat_LM$pycor),
                      color = "green",
                      breed = "LM",
                      heading = sample(c(0,90,180,270), nb_LM, replace=T))
  
  ### Creation of MMU agents
  loc_prob_MMU <- dlogis(x=as.vector(t(world$dist_edge)), location = h_MMU_P * res_ldsc, scale = (sqrt(3)*sd_sec_hab_sel_MMU*res_ldsc/3.142))
  loc_prob_MMU[is.na(raster::values(ldsc_with_NA))] <- 0
  loc_prob_MMU <- loc_prob_MMU /sum(loc_prob_MMU)
  rand_locat_MMU <- as.data.frame(PxcorPycorFromCell(world=world, cellNum=sample(1:length(world$land_type), nb_MMU, replace=T, prob=loc_prob_MMU)))
  MMU <- createTurtles(n = nb_MMU,
                       coords = cbind(xcor = rand_locat_MMU$pxcor, ycor = rand_locat_MMU$pycor),
                       color = "red",
                       breed = "MMU",
                       heading = sample(c(0,90,180,270), nb_MMU, replace=T))
  
  ### Creation of MMP agents
  loc_prob_MMP <- dlogis(x=as.vector(t(world$dist_edge)), location = h_MMP_P * res_ldsc, scale = (sqrt(3)*sd_sec_hab_sel_MMP*res_ldsc/3.142))
  loc_prob_MMP[is.na(raster::values(ldsc_with_NA))] <- 0
  loc_prob_MMP <- loc_prob_MMP /sum(loc_prob_MMP)
  rand_locat_MMP <- as.data.frame(PxcorPycorFromCell(world=world, cellNum=sample(1:length(world$land_type), nb_MMP, replace=T, prob=loc_prob_MMP)))
  MMP <- createTurtles(n = nb_MMP,
                       coords = cbind(xcor = rand_locat_MMP$pxcor, ycor = rand_locat_MMP$pycor),
                       color = "blue",
                       breed = "MMP",
                       heading = sample(c(0,90,180,270), nb_MMP, replace=T))
  
  ### Initial conditions
  LM <- turtlesOwn(turtles = LM, tVar = "S_L", tVal = 0)
  LM <- turtlesOwn(turtles = LM, tVar = "S_N", tVal = 0)
  LM <- turtlesOwn(turtles = LM, tVar = "S_A", tVal = 0)
  LM <- turtlesOwn(turtles = LM, tVar = "I_L", tVal = 0)
  LM <- turtlesOwn(turtles = LM, tVar = "I_N", tVal = 0)
  LM <- turtlesOwn(turtles = LM, tVar = "I_A", tVal = 0)
  LM <- turtlesOwn(turtles = LM, tVar = "inf", tVal = 0)
  
  MMU <- turtlesOwn(turtles = MMU, tVar = "S_L", tVal = 0)
  MMU <- turtlesOwn(turtles = MMU, tVar = "S_N", tVal = 0)
  MMU <- turtlesOwn(turtles = MMU, tVar = "S_A", tVal = 0)
  MMU <- turtlesOwn(turtles = MMU, tVar = "I_L", tVal = 0)
  MMU <- turtlesOwn(turtles = MMU, tVar = "I_N", tVal = 0)
  MMU <- turtlesOwn(turtles = MMU, tVar = "I_A", tVal = 0)
  MMU <- turtlesOwn(turtles = MMU, tVar = "inf", tVal = 0)
  
  MMP <- turtlesOwn(turtles = MMP, tVar = "S_L", tVal = 0)
  MMP <- turtlesOwn(turtles = MMP, tVar = "S_N", tVal = 0)
  MMP <- turtlesOwn(turtles = MMP, tVar = "S_A", tVal = 0)
  MMP <- turtlesOwn(turtles = MMP, tVar = "I_L", tVal = 0)
  MMP <- turtlesOwn(turtles = MMP, tVar = "I_N", tVal = 0)
  MMP <- turtlesOwn(turtles = MMP, tVar = "I_A", tVal = 0)
  MMP <- turtlesOwn(turtles = MMP, tVar = "inf", tVal = 0)
  
  ### Fct of distance of each cell to individuals' Home Range center (which was randomly assigned):
  dist_to_HR_centre_LM = NLdist(agents = patchHere(world = world, turtles = LM),
                                agents2 = NetLogoR::patches(world),
                                allPairs = T)
  dist_to_HR_centre_LM[, which(is.na(raster::values(ldsc_with_NA)))] = HR_LM + 100000
  dist_to_HR_centre_LM = as.numeric(dist_to_HR_centre_LM <= HR_LM /res_ldsc)
  
  dist_to_HR_centre_MMU = NLdist(agents = patchHere(world = world, turtles = MMU),
                                 agents2 = NetLogoR::patches(world),
                                 allPairs = T)
  dist_to_HR_centre_MMU[, which(is.na(raster::values(ldsc_with_NA)))] = HR_MMU + 100000
  dist_to_HR_centre_MMU = as.numeric(dist_to_HR_centre_MMU <= HR_MMU /res_ldsc)
  
  dist_to_HR_centre_MMP = NLdist(agents = patchHere(world = world, turtles = MMP),
                                 agents2 = NetLogoR::patches(world),
                                 allPairs = T)
  dist_to_HR_centre_MMP[, which(is.na(raster::values(ldsc_with_NA)))] = HR_MMP + 100000
  dist_to_HR_centre_MMP = as.numeric(dist_to_HR_centre_MMP <= HR_MMP /res_ldsc)

  ### Initiation of SM populations (and their ticks)
  cell_nat <- of(world=world, agents=NetLogoR::patches(world), var="land_type")
  world <- NLset(world = world,
                 agents = NetLogoR::patches(world),
                 var = "S_hos_SM",
                 val = rpois(n=rep(1,length(cell_nat)), lambda = (mu_SM_park*cell_nat + mu_SM_urban*(1-cell_nat)) * (cell_nat >=0)))

  ### Number of engorged larvae at initiation to reach target nymphal density in park cells at t=142 (nymph peak)
  lar_engor_init_park = target_nymp_dens_envt_park * exp(lambda_park * 142)
  lar_engor_init_urban = target_nymp_dens_envt_urban * exp(lambda_urban * 142)
  eggs_init_park = true_n_eggs_per_adul * lar_engor_init_park * exp(-lambda_park * 350) * molt_proba
  eggs_init_urban = true_n_eggs_per_adul * lar_engor_init_urban * exp(-lambda_urban * 350) * molt_proba
  world <- NLset(world = world,
                 agents = NetLogoR::patches(world),
                 var = "S_eggs",
                 val = round(ifelse(cell_nat>=0, eggs_init_park * cell_nat + eggs_init_urban * (1-cell_nat), 0) * side_cell * side_cell /100))
  world <- NLset(world = world,
                 agents = NetLogoR::patches(world),
                 var = "S_engor_larv",
                 val = round(0.67 * ifelse(cell_nat>=0, lar_engor_init_park * cell_nat + lar_engor_init_urban * (1-cell_nat), 0) * side_cell * side_cell /100))
  world <- NLset(world = world,
                 agents = NetLogoR::patches(world),
                 var = "I_engor_larv",
                 val = round(0.33 * ifelse(cell_nat>=0, lar_engor_init_park * cell_nat + lar_engor_init_urban * (1-cell_nat), 0) * side_cell * side_cell /100))
  
  ### Matrix of neighbors (number of cells X number of cells ; =1 if cells are neighboors)
  mat_nei <- as.data.frame(neighbors(world=world, agents=NetLogoR::patches(world), nNeighbors=4))
  df_coord <- as.data.frame(NetLogoR::patches(world))
  df_coord$id_nei <- 1:nrow(df_coord)
  df_coord$coord <- paste(df_coord$pxcor, df_coord$pycor, sep=",")
  
  mat_nei <- as.data.frame(merge(x=mat_nei, y=df_coord, by=c("pxcor","pycor")) %>%
                             dplyr::select(id, id_nei) %>%
                             mutate(neighb=1) %>%
                             pivot_wider(id_cols=id, names_from=id_nei, values_from=neighb, values_fill=0) %>%
                             arrange(id))
  rownames(mat_nei) <- mat_nei$id
  mat_nei <- dplyr::select(mat_nei, -id)
  mat_nei <- as.matrix(mat_nei[,rownames(mat_nei)])
  diag(mat_nei) <- 1

  ### Matrix of parameters:
  mat_par_LM <- matrix(c(m_LM_P, m_LM_T, m_LM_F), N_cells, 3, byrow=T, dimnames=list(1:N_cells, c("m_LM_P","m_LM_T","m_LM_F")))
  mat_par_MMU <- matrix(c(m_MMU_P, m_MMU_T, m_MMU_F), N_cells, 3, byrow=T, dimnames=list(1:N_cells, c("m_MMU_P","m_MMU_T","m_MMU_F")))
  mat_par_MMP <- matrix(c(m_MMP_P, m_MMP_T, m_MMP_F), N_cells, 3, byrow=T, dimnames=list(1:N_cells, c("m_MMP_P","m_MMP_T","m_MMP_F")))
  
  mat_lands_char <- rbind(as.vector(t(world$land_type)),
                          as.vector(t(world$land_trash)),
                          as.vector(t(world$land_fences)))
  
  build_matrix_mov = function(mat_par){
    mat_mov <- mat_par %*% mat_lands_char
    mat_mov <- sweep(mat_mov, 1, -diag(mat_mov), "+")
    dimnames(mat_mov) <- dimnames(mat_nei)
    mat_mov
  }
  mat_mov_LM = build_matrix_mov(mat_par_LM)
  mat_mov_MMU = build_matrix_mov(mat_par_MMU)
  mat_mov_MMP = build_matrix_mov(mat_par_MMP)
  
  ### Initialize the output objects
  # Observation of hosts:
  obser_hosts_LM = nb_hosts_LM = data.frame(dist_cat = of(world = world, var = "dist_cat_park", agents = NetLogoR::patches(world)))
  obser_hosts_MMU = nb_hosts_MMU = data.frame(dist_cat = of(world = world, var = "dist_cat_park", agents = NetLogoR::patches(world)))
  obser_hosts_MMP = nb_hosts_MMP = data.frame(dist_cat = of(world = world, var = "dist_cat_park", agents = NetLogoR::patches(world)))
  # % hosts with ticks:
  prev_tick_carriage <- data.frame(time=1:t_max, LM=rep(NA, t_max), MMU=rep(NA, t_max), MMP=rep(NA, t_max))
  # Host infection prevalence:
  prev_inf_hosts <- data.frame(time=1:t_max, LM=rep(NA, t_max), MMU=rep(NA, t_max), MMP=rep(NA, t_max), SM=rep(NA, t_max))
  # Average tick density (in environment):
  tk_dens_urban = data.frame(time=1:t_max, type_land="Urban", Larvae=rep(0, t_max), Nymphs=rep(0, t_max), Adults=rep(0, t_max))
  tk_dens_park = data.frame(time=1:t_max, type_land="Park", Larvae=rep(0, t_max), Nymphs=rep(0, t_max), Adults=rep(0, t_max))
  tk_dens_urban2 = data.frame(time=1:t_max, type_land="Urban", Engor_larv=rep(NA, t_max), Engor_nymphs=rep(NA, t_max), Eggs=rep(NA, t_max))
  tk_dens_park2 = data.frame(time=1:t_max, type_land="Park", Engor_larv=rep(NA, t_max), Engor_nymphs=rep(NA, t_max), Eggs=rep(NA, t_max))
  # Average density of infected nymphs (in environment):
  DIN_tab = data.frame(time=rep(1:t_max, 2), categ=c(rep("Urban",t_max), rep("Park",t_max)), value=NA)
  # Tick infection prevalence (in environment):
  prev_inf_ticks <- data.frame(time=1:t_max, Larvae=rep(NA, t_max), Nymphs=rep(NA, t_max), Adults=rep(NA, t_max))
  # Distribution of the number of ticks on hosts:
  distr_tks_on_host = data.frame(time=as.numeric(NULL), spec=as.numeric(NULL), inf=as.numeric(NULL), median=as.numeric(NULL), sup=as.numeric(NULL))
  # Realized reservoir competence (proportion of infected engorged larvae for host types)
  real_res_comp = data.frame(time=as.numeric(NULL), categ=as.numeric(NULL), eng_S_larv=as.numeric(NULL), eng_I_larv=as.numeric(NULL))
  
  ## Functions used in the go procedure
  
  mvmt_step <- function(turtles, wrld, mat_mov, dist_to_HR_centre_spec){
    
    pHere <- as.data.frame(patchHere(world = wrld, turtles = turtles))
    id_pat <- cellFromPxcorPycor(world=wrld, pxcor=pHere$pxcor, pycor=pHere$pycor)
    
    prob_mvmt <- exp(mat_mov[id_pat,]) * mat_nei[id_pat,] * dist_to_HR_centre_spec
    prob_mvmt <- t(apply(X=prob_mvmt, MARGIN=1, FUN=function(vec){vec/sum(vec)}))

    actual_mvmt <- rMultinom(probs=prob_mvmt, m=1)
    turtles <- face(turtles = turtles, agents = NetLogoR::patches(wrld)[as.numeric(actual_mvmt),])
    turtles <- moveTo(turtles = turtles, agents = NetLogoR::patches(wrld)[as.numeric(actual_mvmt),])
    
    list(turtles, wrld)
  }
  
  ######
  drop_ticks <- function(turtles, wrld, alpha_L, alpha_N, alpha_A, molting_proba){
    pHere <- patchHere(world = wrld, turtles = turtles)

    ## Dropped larvae:
    dropped_S_larv <- rbinom(n=nrow(turtles), size=turtles$S_L, prob = alpha_L)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "S_engor_larv",
                  val = of(wrld, pHere, "S_engor_larv") + round(dropped_S_larv * molting_proba))
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_L", val = turtles$S_L - dropped_S_larv)
    
    dropped_I_larv <- rbinom(n=nrow(turtles), size=turtles$I_L, prob = alpha_L)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "I_engor_larv",
                  val = of(wrld, pHere, "I_engor_larv") + round(dropped_I_larv * molting_proba))
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_L", val = turtles$I_L - dropped_I_larv)
    
    ## Dropped nymphs:
    dropped_S_nymp <- rbinom(n=nrow(turtles), size=turtles$S_N, prob = alpha_N)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "S_engor_nymp",
                  val = of(wrld, pHere, "S_engor_nymp") + round(dropped_S_nymp * molting_proba))
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_N", val = turtles$S_N - dropped_S_nymp)
    
    dropped_I_nymp <- rbinom(n=nrow(turtles), size=turtles$I_N, prob = alpha_N)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "I_engor_nymp",
                  val = of(wrld, pHere, "I_engor_nymp") + round(dropped_I_nymp * molting_proba))
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_N", val = turtles$I_N - dropped_I_nymp)
    
    ## Dropped adults producing larvae (no vertical transmission):
    dropped_S_adul <- rbinom(n=nrow(turtles), size=turtles$S_A, prob = alpha_A)
    dropped_I_adul <- rbinom(n=nrow(turtles), size=turtles$I_A, prob = alpha_A)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "S_eggs",
                  val = of(wrld, pHere, "S_eggs") + true_n_eggs_per_adul * (dropped_S_adul + dropped_I_adul))
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_A", val = turtles$S_A - dropped_S_adul)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_A", val = turtles$I_A - dropped_I_adul)
    
    list(turtles, wrld, dropped_S_larv, dropped_I_larv)
  }
  
  drop_ticks_SM <- function(wrld, alpha_L, alpha_N, alpha_A, molting_proba){
    
    ## Dropped larvae:
    vec_S_lar_onSM = of(wrld, NetLogoR::patches(wrld), "S_larv_onSM")
    dropped_S_larv <- rbinom(n=length(vec_S_lar_onSM), size=vec_S_lar_onSM, prob = alpha_L)
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_engor_larv", "S_larv_onSM"),
                  val = cbind(S_engor_larv = of(wrld, NetLogoR::patches(wrld), "S_engor_larv") + round(dropped_S_larv * molting_proba),
                              S_larv_onSM = vec_S_lar_onSM - dropped_S_larv))
    
    vec_I_lar_onSM = of(wrld, NetLogoR::patches(wrld), "I_larv_onSM")
    dropped_I_larv <- rbinom(n=length(vec_I_lar_onSM), size=vec_I_lar_onSM, prob = alpha_L)
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("I_engor_larv", "I_larv_onSM"),
                  val = cbind(I_engor_larv = of(wrld, NetLogoR::patches(wrld), "I_engor_larv") + round(dropped_I_larv * molting_proba),
                              I_larv_onSM = vec_I_lar_onSM - dropped_I_larv))
    
    ## Dropped nymphs:
    vec_S_nym_onSM = of(wrld, NetLogoR::patches(wrld), "S_nymp_onSM")
    dropped_S_nymp <- rbinom(n=length(vec_S_nym_onSM), size=vec_S_nym_onSM, prob = alpha_N)
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_engor_nymp", "S_nymp_onSM"),
                  val = cbind(S_engor_nymp = of(wrld, NetLogoR::patches(wrld), "S_engor_nymp") + round(dropped_S_nymp * molting_proba),
                              S_nymp_onSM = vec_S_nym_onSM - dropped_S_nymp))
    
    vec_I_nym_onSM = of(wrld, NetLogoR::patches(wrld), "I_nymp_onSM")
    dropped_I_nymp <- rbinom(n=length(vec_I_nym_onSM), size=vec_I_nym_onSM, prob = alpha_N)
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("I_engor_nymp", "I_nymp_onSM"),
                  val = cbind(I_engor_nymp = of(wrld, NetLogoR::patches(wrld), "I_engor_nymp") + round(dropped_I_nymp * molting_proba),
                              I_nymp_onSM = vec_I_nym_onSM - dropped_I_nymp))
    
    ## Dropped adults producing eggs (no vertical transmission):
    vec_S_adu_onSM = of(wrld, NetLogoR::patches(wrld), "S_adul_onSM")
    dropped_S_adul <- rbinom(n=length(vec_S_adu_onSM), size=vec_S_adu_onSM, prob = alpha_A)
    vec_I_adu_onSM = of(wrld, NetLogoR::patches(wrld), "I_adul_onSM")
    dropped_I_adul <- rbinom(n=length(vec_I_adu_onSM), size=vec_I_adu_onSM, prob = alpha_A)
    
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_eggs", "S_adul_onSM", "I_adul_onSM"),
                  val = cbind(S_eggs = of(wrld, NetLogoR::patches(wrld), "S_eggs") + true_n_eggs_per_adul * (dropped_S_adul + dropped_I_adul),
                              S_adul_onSM = vec_S_adu_onSM - dropped_S_adul,
                              I_adul_onSM = vec_I_adu_onSM - dropped_I_adul))
    
    
    list(wrld, dropped_S_larv, dropped_I_larv)
  }
  
  pick_ticks <- function(turtles, wrld, gamma_L, gamma_N, gamma_A){
    pHere <- patchHere(world = wrld, turtles = turtles)

    ## Picked larvae
    vec_S_larv_env <- of(wrld, pHere, "S_larv_env")
    picked_S_larv <- rbinom(n=nrow(turtles), size=vec_S_larv_env, prob = gamma_L)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "S_larv_env",
                  val = vec_S_larv_env - picked_S_larv)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_L", val = turtles$S_L + picked_S_larv)

    ## Picked nymphs
    vec_S_nymp <- of(wrld, pHere, "S_nymp_env")
    vec_I_nymp <- of(wrld, pHere, "I_nymp_env")
    
    picked_S_nymp <- rbinom(n=nrow(turtles), size=vec_S_nymp, prob = gamma_N)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "S_nymp_env",
                  val = vec_S_nymp - picked_S_nymp)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_N", val = turtles$S_N + picked_S_nymp)
    
    picked_I_nymp <- rbinom(n=nrow(turtles), size=vec_I_nymp, prob = gamma_N)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "I_nymp_env",
                  val = vec_I_nymp - picked_I_nymp)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_N", val = turtles$I_N + picked_I_nymp)
    
    ## Picked adults
    vec_S_adul <- of(wrld, pHere, "S_adul_env")
    picked_S_adul <- rbinom(n=nrow(turtles), size=vec_S_adul, prob = gamma_A)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "S_adul_env",
                  val = vec_S_adul - picked_S_adul)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_A", val = turtles$S_A + picked_S_adul)
    
    vec_I_adul <- of(wrld, pHere, "I_adul_env")
    picked_I_adul <- rbinom(n=nrow(turtles), size=vec_I_adul, prob = gamma_A)
    wrld <- NLset(world = wrld,
                  agents = pHere,
                  var = "I_adul_env",
                  val = vec_I_adul - picked_I_adul)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_A", val = turtles$I_A + picked_I_adul)
    
    list(turtles, wrld)
  }
  
  pick_ticks_SM <- function(wrld, gamma_L, gamma_N, gamma_A){
    
    tab_pick = as.data.frame(of(wrld, NetLogoR::patches(wrld), c("S_hos_SM","I_hos_SM","V_hos_SM","S_larv_env","I_larv_env","S_nymp_env","I_nymp_env","S_adul_env","I_adul_env","S_larv_onSM","S_nymp_onSM","I_nymp_onSM")))
    total_pop_SM = tab_pick$S_hos_SM + tab_pick$I_hos_SM + tab_pick$V_hos_SM
    
    ## Picked larvae
    picked_S_larv <- rbinom(n=length(tab_pick$S_larv_env), size=tab_pick$S_larv_env, prob = 1-exp(-gamma_L * total_pop_SM))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_larv_env", "S_larv_onSM"),
                  val = cbind(S_larv_env = tab_pick$S_larv_env - picked_S_larv,
                              S_larv_onSM = tab_pick$S_larv_onSM + picked_S_larv))
    
    ## Picked nymphs
    picked_S_nymp <- rbinom(n=length(tab_pick$S_nymp_env), size=tab_pick$S_nymp_env, prob = 1-exp(-gamma_N * total_pop_SM))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_nymp_env", "S_nymp_onSM"),
                  val = cbind(S_nymp_env = tab_pick$S_nymp_env - picked_S_nymp,
                              S_nymp_onSM = of(wrld, NetLogoR::patches(wrld), "S_nymp_onSM") + picked_S_nymp))
    
    picked_I_nymp <- rbinom(n=length(tab_pick$I_nymp_env), size=tab_pick$I_nymp_env, prob = 1-exp(-gamma_N * total_pop_SM))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("I_nymp_env", "I_nymp_onSM"),
                  val = cbind(I_nymp_env = tab_pick$I_nymp_env - picked_I_nymp,
                              I_nymp_onSM = of(wrld, NetLogoR::patches(wrld), "I_nymp_onSM") + picked_I_nymp))
    
    ## Picked adults
    picked_S_adul <- rbinom(n=length(tab_pick$S_adul_env), size=tab_pick$S_adul_env, prob = 1-exp(-gamma_A * total_pop_SM))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_adul_env", "S_adul_onSM"),
                  val = cbind(S_adul_env = tab_pick$S_adul_env - picked_S_adul,
                              S_adul_onSM = of(wrld, NetLogoR::patches(wrld), "S_adul_onSM") + picked_S_adul))
    
    picked_I_adul <- rbinom(n=length(tab_pick$I_adul_env), size=tab_pick$I_adul_env, prob = 1-exp(-gamma_A * total_pop_SM))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("I_adul_env", "I_adul_onSM"),
                  val = cbind(I_adul_env = tab_pick$I_adul_env - picked_I_adul,
                              I_adul_onSM = of(wrld, NetLogoR::patches(wrld), "I_adul_onSM") + picked_I_adul))
    
    wrld
  }
  
  molt_hatch_ticks <- function(wrld){
    tab_molt = as.data.frame(of(wrld, NetLogoR::patches(wrld), c("S_eggs", "S_larv_env", "S_engor_larv", "S_nymp_env", "S_engor_nymp", "S_adul_env", "I_larv_env", "I_engor_larv", "I_nymp_env", "I_engor_nymp", "I_adul_env")))
    
    # Hatching eggs (only susceptible):
    eggs_to_quest_larv <- rbinom(n=nrow(tab_molt), size=tab_molt$S_eggs, prob = seaso_larv[time])
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_larv_env", "S_eggs"),
                  val = cbind(S_larv_env = tab_molt$S_larv_env + eggs_to_quest_larv,
                              S_eggs = tab_molt$S_eggs - eggs_to_quest_larv))
    
    # Susceptible engorged larvae molting into questing nymphs:
    S_larv_molt_nymp <- rbinom(n=nrow(tab_molt), size=tab_molt$S_engor_larv, prob = seaso_nymp[time])
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_nymp_env", "S_engor_larv"),
                  val = cbind(S_nymp_env = tab_molt$S_nymp_env + S_larv_molt_nymp,
                              S_engor_larv = tab_molt$S_engor_larv - S_larv_molt_nymp))
    
    # Infected engorged larvae molting into questing nymphs:
    I_larv_molt_nymp <- rbinom(n=nrow(tab_molt), size=tab_molt$I_engor_larv, prob = seaso_nymp[time])
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("I_nymp_env", "I_engor_larv"),
                  val = cbind(I_nymp_env = tab_molt$I_nymp_env + I_larv_molt_nymp,
                              I_engor_larv = tab_molt$I_engor_larv - I_larv_molt_nymp))
    
    # Susceptible engorged nymphs molting into questing adults:
    S_nymp_molt_adul <- rbinom(n=nrow(tab_molt), size=tab_molt$S_engor_nymp, prob = seaso_adul[time])
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("S_adul_env", "S_engor_nymp"),
                  val = cbind(S_adul_env = tab_molt$S_adul_env + S_nymp_molt_adul,
                              S_engor_nymp = tab_molt$S_engor_nymp - S_nymp_molt_adul))
    
    # Infected engorged nymphs molting into questing adults:
    I_nymp_molt_adul <- rbinom(n=nrow(tab_molt), size=tab_molt$I_engor_nymp, prob = seaso_adul[time])
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = c("I_adul_env", "I_engor_nymp"),
                  val = cbind(I_adul_env = tab_molt$I_adul_env + I_nymp_molt_adul,
                              I_engor_nymp = tab_molt$I_engor_nymp - I_nymp_molt_adul))
    
    wrld
  }
  
  transm <- function(turtles, beta_HT, beta_TH, eta_H){
    # Infection of hosts:

    host_inf_force <- 1-exp(- (beta_TH * (turtles$I_L + turtles$I_N + turtles$I_A)))
    host_inf_val <- rbinom(n=nrow(turtles), size=1-turtles$inf, prob=host_inf_force)
    
    host_recov_val <- rbinom(n=nrow(turtles), size=turtles$inf, prob=eta_H)
    
    larv_inf_val <- rbinom(n=nrow(turtles), size=turtles$S_L, prob = beta_HT * turtles$inf)
    nymp_inf_val <- rbinom(n=nrow(turtles), size=turtles$S_N, prob = beta_HT * turtles$inf)
    adul_inf_val <- rbinom(n=nrow(turtles), size=turtles$S_A, prob = beta_HT * turtles$inf)
    
    turtles <- NLset(turtles = turtles, agents = turtles, var = "inf", val = turtles$inf + host_inf_val - host_recov_val)
    
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_L", val = turtles$I_L + larv_inf_val)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_L", val = turtles$S_L - larv_inf_val)
    
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_N", val = turtles$I_N + nymp_inf_val)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_N", val = turtles$S_N - nymp_inf_val)
    
    turtles <- NLset(turtles = turtles, agents = turtles, var = "I_A", val = turtles$I_A + adul_inf_val)
    turtles <- NLset(turtles = turtles, agents = turtles, var = "S_A", val = turtles$S_A - adul_inf_val)
    
    turtles
  }
  
  transm_SM <- function(wrld, beta_HT, beta_TH, eta_H, nu_H){
    # Infection of SM hosts:
    
    tab_inf = as.data.frame(of(wrld, NetLogoR::patches(wrld), c("S_hos_SM","I_hos_SM","V_hos_SM","S_larv_onSM","S_nymp_onSM","S_adul_onSM","I_larv_onSM","I_nymp_onSM","I_adul_onSM")))
    
    host_inf_force <- 1-exp(- (beta_TH * (tab_inf$I_larv_onSM + tab_inf$I_nymp_onSM + tab_inf$I_adul_onSM)))
    host_inf_val <- rbinom(n=nrow(tab_inf), size=tab_inf$S_hos_SM, prob=host_inf_force)
    
    host_recov_death_infec_val <- rbinom(n=nrow(tab_inf), size=tab_inf$I_hos_SM, prob=eta_H+nu_H)
    host_death_vacc_val <- rbinom(n=nrow(tab_inf), size=tab_inf$V_hos_SM, prob=nu_H)
    
    larv_inf_val <- rbinom(n=nrow(tab_inf), size=tab_inf$S_larv_onSM, prob = 1-exp(-beta_HT * tab_inf$I_hos_SM))
    nymp_inf_val <- rbinom(n=nrow(tab_inf), size=tab_inf$S_nymp_onSM, prob = 1-exp(-beta_HT * tab_inf$I_hos_SM))
    adul_inf_val <- rbinom(n=nrow(tab_inf), size=tab_inf$S_adul_onSM, prob = 1-exp(-beta_HT * tab_inf$I_hos_SM))
    
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="I_hos_SM", val = tab_inf$I_hos_SM + host_inf_val - host_recov_death_infec_val)
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="V_hos_SM", val = tab_inf$V_hos_SM - host_death_vacc_val)
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="S_hos_SM", val = tab_inf$S_hos_SM - host_inf_val + host_recov_death_infec_val + host_death_vacc_val)
    
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="I_larv_onSM", val = tab_inf$I_larv_onSM + larv_inf_val)
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="S_larv_onSM", val = tab_inf$S_larv_onSM - larv_inf_val)
    
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="I_nymp_onSM", val = tab_inf$I_nymp_onSM + nymp_inf_val)
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="S_nymp_onSM", val = tab_inf$S_nymp_onSM - nymp_inf_val)
    
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="I_adul_onSM", val = tab_inf$I_adul_onSM + adul_inf_val)
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="S_adul_onSM", val = tab_inf$S_adul_onSM - adul_inf_val)
    
    wrld
  }
  
  vacc_SM <- function(wrld, vacc_rate_SM){
    # Vaccination of SM hosts:
    
    tab_vacc = as.data.frame(of(wrld, NetLogoR::patches(wrld), c("S_hos_SM","V_hos_SM")))
    
    host_vacc_force <- 1-exp(- (vacc_rate_SM * tab_vacc$S_hos_SM))
    host_vacc_val <- rbinom(n=nrow(tab_vacc), size=tab_vacc$S_hos_SM, prob=host_vacc_force)
    
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="S_hos_SM", val = tab_vacc$S_hos_SM - host_vacc_val)
    wrld <- NLset(world=wrld, agents=NetLogoR::patches(wrld), var="V_hos_SM", val = tab_vacc$V_hos_SM + host_vacc_val)
    
    wrld
  }
  
  ticks_surviv_env <- function(wrld, lambda_park, lambda_urban){

    tab_surv = as.data.frame(of(wrld, NetLogoR::patches(wrld), c("S_eggs", "S_larv_env", "S_engor_larv", "S_nymp_env", "S_engor_nymp", "S_adul_env", "I_larv_env", "I_engor_larv", "I_nymp_env", "I_engor_nymp", "I_adul_env")))
    
    ## Survival larvae (questing and engorged):
    dead_S_larv_env <- rbinom(n=nrow(tab_surv), size=tab_surv$S_larv_env, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "S_larv_env",
                  val = tab_surv$S_larv_env - dead_S_larv_env)
    
    dead_S_engor_larv <- rbinom(n=nrow(tab_surv), size=tab_surv$S_engor_larv, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "S_engor_larv",
                  val = tab_surv$S_engor_larv - dead_S_engor_larv)
    
    dead_I_engor_larv <- rbinom(n=nrow(tab_surv), size=tab_surv$I_engor_larv, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "I_engor_larv",
                  val = tab_surv$I_engor_larv - dead_I_engor_larv)
    
    ## Survival nymphs (questing and engorged):
    dead_S_nymp_env <- rbinom(n=nrow(tab_surv), size=tab_surv$S_nymp_env, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "S_nymp_env",
                  val = tab_surv$S_nymp_env - dead_S_nymp_env)
    
    dead_S_engor_nymp <- rbinom(n=nrow(tab_surv), size=tab_surv$S_engor_nymp, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "S_engor_nymp",
                  val = tab_surv$S_engor_nymp - dead_S_engor_nymp)
    
    dead_I_nymp_env <- rbinom(n=nrow(tab_surv), size=tab_surv$I_nymp_env, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "I_nymp_env",
                  val = tab_surv$I_nymp_env - dead_I_nymp_env)
    
    dead_I_engor_nymp <- rbinom(n=nrow(tab_surv), size=tab_surv$I_engor_nymp, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "I_engor_nymp",
                  val = tab_surv$I_engor_nymp - dead_I_engor_nymp)
    
    ## Survival adults:
    dead_S_adul_env <- rbinom(n=nrow(tab_surv), size=tab_surv$S_adul_env, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "S_adul_env",
                  val = tab_surv$S_adul_env - dead_S_adul_env)
    
    dead_I_adul_env <- rbinom(n=nrow(tab_surv), size=tab_surv$I_adul_env, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "I_adul_env",
                  val = tab_surv$I_adul_env - dead_I_adul_env)
    
    ## Survival eggs (only susceptible):
    dead_S_eggs <- rbinom(n=nrow(tab_surv), size=tab_surv$S_eggs, prob = pmax(lambda_park * cell_nat + lambda_urban * (1-cell_nat), (cell_nat<0)))
    wrld <- NLset(world = wrld,
                  agents = NetLogoR::patches(wrld),
                  var = "S_eggs",
                  val = tab_surv$S_eggs - dead_S_eggs)
    
    wrld
  }
  ######
  
  ## Go
  time <- 1
  world_at_DIN_peak = NA
  
  while(((time <= t_max) & !condi_adult_pop) | ((time <= t_max) & condi_adult_pop & (tk_dens_park$Adults[497*numb_steps_day] < 0.05))) {
    
    cat("\r", paste0("Time: ", time, "/", t_max))

    vacc_rate_SM = vac_rate_SM
    
    day_year = time %% 365
    
    numb_larv_on_LM = LM$S_L + LM$I_L
    numb_nymp_on_LM = LM$S_N + LM$I_N
    numb_adul_on_LM = LM$S_A + LM$I_A
    numb_larv_on_MMU = MMU$S_L + MMU$I_L
    numb_nymp_on_MMU = MMU$S_N + MMU$I_N
    numb_adul_on_MMU = MMU$S_A + MMU$I_A
    numb_larv_on_MMP = MMP$S_L + MMP$I_L
    numb_nymp_on_MMP = MMP$S_N + MMP$I_N
    numb_adul_on_MMP = MMP$S_A + MMP$I_A
    
    prev_inf_hosts[time,] <- c(time, mean(LM$inf), mean(MMU$inf), mean(MMP$inf), sum(world$I_hos_SM) /sum(world$S_hos_SM + world$I_hos_SM + world$V_hos_SM))
    prev_inf_ticks[time,] <- c(time,
                               ifelse(sum(world$S_larv_env + world$I_larv_env) >=50, sum(world$I_larv_env) /sum(world$S_larv_env + world$I_larv_env), NA), # Calculate infection prevalence only if more than 50 ticks
                               ifelse(sum(world$S_nymp_env + world$I_nymp_env) >=50, sum(world$I_nymp_env) /sum(world$S_nymp_env + world$I_nymp_env), NA), # Calculate infection prevalence only if more than 50 ticks
                               ifelse(sum(world$S_adul_env + world$I_adul_env) >=50, sum(world$I_adul_env) /sum(world$S_adul_env + world$I_adul_env), NA)) # Calculate infection prevalence only if more than 50 ticks
    
    world_df = as.data.frame(of(world = world, agents = NetLogoR::patches(world), var = c("land_type","S_larv_env","I_larv_env","S_nymp_env","I_nymp_env","S_adul_env","I_adul_env")))
    world_park = world_df[world_df$land_type == 1,] ; world_urban = world_df[world_df$land_type == 0,]
    tk_dens_park[time,3:5] <- c(sum(world_park$S_larv_env + world_park$I_larv_env), sum(world_park$S_nymp_env + world_park$I_nymp_env), sum(world_park$S_adul_env + world_park$I_adul_env)) *100/(side_cell*side_cell*nrow(world_park))
    tk_dens_urban[time,3:5] <- c(sum(world_urban$S_larv_env + world_urban$I_larv_env), sum(world_urban$S_nymp_env + world_urban$I_nymp_env), sum(world_urban$S_adul_env + world_urban$I_adul_env))  *100/(side_cell*side_cell*nrow(world_urban))
    ### DIN
    DIN_tab$value[which(DIN_tab$time==time & DIN_tab$categ=="Park")] <- sum(world_park$I_nymp_env) *100/(side_cell*side_cell*nrow(world_park))
    DIN_tab$value[which(DIN_tab$time==time & DIN_tab$categ=="Urban")] <- sum(world_urban$I_nymp_env) *100/(side_cell*side_cell*nrow(world_urban))
    if(time >= 3){
      DIN_park = DIN_tab$value[which(DIN_tab$time %in% c(time-2, time-1, time) & DIN_tab$categ=="Park")]
      if((DIN_park[1]<DIN_park[2]) & (DIN_park[2]>DIN_park[3])){
        world_at_DIN_peak = world
        turtles_at_DIN_peak = trtles
      }
    }
    
    ### Engorged ticks:
    world_df = as.data.frame(of(world = world, agents = NetLogoR::patches(world), var = c("land_type","S_engor_larv","I_engor_larv","S_engor_nymp","I_engor_nymp","S_eggs")))
    world_park = world_df[world_df$land_type == 1,] ; world_urban = world_df[world_df$land_type == 0,]
    tk_dens_park2[time,3:5] <- c(sum(world_park$S_engor_larv + world_park$I_engor_larv), sum(world_park$S_engor_nymp + world_park$I_engor_nymp), sum(world_park$S_eggs)) *100/(side_cell*side_cell*nrow(world_park))
    tk_dens_urban2[time,3:5] <- c(sum(world_urban$S_engor_larv + world_urban$I_engor_larv), sum(world_urban$S_engor_nymp + world_urban$I_engor_nymp), sum(world_urban$S_eggs))  *100/(side_cell*side_cell*nrow(world_urban))
    
    distr_tks_on_host = rbind(distr_tks_on_host, data.frame(time = rep(time, 12),
                                                            spec = c(rep("LM",3), rep("MMU",3), rep("MMP",3), rep("SM",3)),
                                                            categ = rep(c("Larvae","Nymphs","Adults"), 4),
                                                            inf = c(quantile(numb_larv_on_LM, 0.025), quantile(numb_nymp_on_LM, 0.025), quantile(numb_adul_on_LM, 0.025),
                                                                    quantile(numb_larv_on_MMU, 0.025), quantile(numb_nymp_on_MMU, 0.025), quantile(numb_adul_on_MMU, 0.025),
                                                                    quantile(numb_larv_on_MMP, 0.025), quantile(numb_nymp_on_MMP, 0.025), quantile(numb_adul_on_MMP, 0.025),
                                                                    rep(NA, 3)),
                                                            median = c(quantile(numb_larv_on_LM, 0.5), quantile(numb_nymp_on_LM, 0.5), quantile(numb_adul_on_LM, 0.5),
                                                                       quantile(numb_larv_on_MMU, 0.5), quantile(numb_nymp_on_MMU, 0.5), quantile(numb_adul_on_MMU, 0.5),
                                                                       quantile(numb_larv_on_MMP, 0.5), quantile(numb_nymp_on_MMP, 0.5), quantile(numb_adul_on_MMP, 0.5),
                                                                       sum(world$S_larv_onSM + world$I_larv_onSM) /sum(world$S_hos_SM + world$I_hos_SM),
                                                                       sum(world$S_nymp_onSM + world$I_nymp_onSM) /sum(world$S_hos_SM + world$I_hos_SM),
                                                                       sum(world$S_adul_onSM + world$I_adul_onSM) /sum(world$S_hos_SM + world$I_hos_SM)),
                                                            sup = c(quantile(numb_larv_on_LM, 0.975), quantile(numb_nymp_on_LM, 0.975), quantile(numb_adul_on_LM, 0.975),
                                                                    quantile(numb_larv_on_MMU, 0.975), quantile(numb_nymp_on_MMU, 0.975), quantile(numb_adul_on_MMU, 0.975),
                                                                    quantile(numb_larv_on_MMP, 0.975), quantile(numb_nymp_on_MMP, 0.975), quantile(numb_adul_on_MMP, 0.975),
                                                                    rep(NA, 3))))
    
    # LM moving
    process_mov_LM <- mvmt_step(LM, world, mat_mov=mat_mov_LM, dist_to_HR_centre_spec=dist_to_HR_centre_LM)
    LM <- process_mov_LM[[1]] ; world <- process_mov_LM[[2]]
    
    # MMU moving
    process_mov_MMU <- mvmt_step(MMU, world, mat_mov=mat_mov_MMU, dist_to_HR_centre_spec=dist_to_HR_centre_MMU)
    MMU <- process_mov_MMU[[1]] ; world <- process_mov_MMU[[2]]
    
    # MMP moving
    process_mov_MMP <- mvmt_step(MMP, world, mat_mov=mat_mov_MMP, dist_to_HR_centre_spec=dist_to_HR_centre_MMP)
    MMP <- process_mov_MMP[[1]] ; world <- process_mov_MMP[[2]]
    
    # Gather all "larger mammals" individuals in one object
    trtles <- rbind(LM, MMU, MMP)
    
    # LM, MMU and MMP picking ticks
    process_pick_largerM <- pick_ticks(trtles,
                                       world,
                                       gamma_L = c(rep(gamma_LM_L/numb_steps_day, nb_LM), rep(gamma_MMU_L/numb_steps_day, nb_MMU), rep(gamma_MMP_L/numb_steps_day, nb_MMP)),
                                       gamma_N = c(rep(gamma_LM_N/numb_steps_day, nb_LM), rep(gamma_MMU_N/numb_steps_day, nb_MMU), rep(gamma_MMP_N/numb_steps_day, nb_MMP)),
                                       gamma_A = c(rep(gamma_LM_A/numb_steps_day, nb_LM), rep(gamma_MMU_A/numb_steps_day, nb_MMU), rep(gamma_MMP_A/numb_steps_day, nb_MMP)))
    trtles <- process_pick_largerM[[1]] ; world <- process_pick_largerM[[2]]

    # SM picking ticks
    world <- pick_ticks_SM(world, gamma_L=gamma_SM_L/numb_steps_day, gamma_N=gamma_SM_N/numb_steps_day, gamma_A=gamma_SM_A/numb_steps_day)

    # Transmission between LM, MMU and MMP, and ticks
    trtles <- transm(trtles,
                     beta_HT = beta_HT/numb_steps_day,
                     beta_TH = c(rep(beta_T_LM/numb_steps_day, nb_LM), rep(eps_T_MMU * beta_T_SM/numb_steps_day, nb_MMU), rep(eps_T_MMP * beta_T_SM/numb_steps_day, nb_MMP)),
                     eta_H = c(rep(eta_LM/numb_steps_day, nb_LM), rep(eta_MMU/numb_steps_day, nb_MMU), rep(eta_MMP/numb_steps_day, nb_MMP)))

    # Transmission between SM and ticks
    world <- transm_SM(world, beta_HT=beta_HT/numb_steps_day, beta_TH=beta_T_SM/numb_steps_day, eta_H=eta_SM/numb_steps_day, nu_H=nu_SM/numb_steps_day)

    # Vaccination of SM (unused as of now)
    # world <- vacc_SM(world, vacc_rate_SM=vacc_rate_SM)

    # Ticks surviving in environment:
    world <- ticks_surviv_env(world, lambda_park=lambda_park/numb_steps_day, lambda_urban=lambda_urban/numb_steps_day)

    # LM, MMU and MMP dropping ticks
    process_drop_largerM <- drop_ticks(trtles, world, alpha_L=alpha_L/numb_steps_day, alpha_N=alpha_N/numb_steps_day, alpha_A=alpha_A/numb_steps_day, molting_proba=molt_proba)
    trtles <- process_drop_largerM[[1]] ; world <- process_drop_largerM[[2]]
    eng_S_lar_from_largerM <- process_drop_largerM[[3]] ; eng_I_lar_from_largerM <- process_drop_largerM[[4]]

    # SM dropping ticks
    process_drop_SM <- drop_ticks_SM(world, alpha_L=alpha_L/numb_steps_day, alpha_N=alpha_N/numb_steps_day, alpha_A=alpha_A/numb_steps_day, molting_proba=molt_proba)
    world <- process_drop_SM[[1]]
    eng_S_lar_from_SM <- process_drop_SM[[2]] ; eng_I_lar_from_SM <- process_drop_SM[[3]]

    # Ticks molting and eggs hatching:
    world <- molt_hatch_ticks(world)
    
    ### Redefine LM, MMU and MMP populations
    LM <- trtles[trtles$breed == "LM"]
    MMU <- trtles[trtles$breed == "MMU"]
    MMP <- trtles[trtles$breed == "MMP"]
    
    ### Output update
    ## Observation of LM hosts:
    where_LM <- as.data.frame(patchHere(world = world, turtles = LM))
    where_LM <- cellFromPxcorPycor(world=world, pxcor=where_LM$pxcor, pycor=where_LM$pycor)
    obser_hosts_LM[,as.character(time)] <- FALSE
    obser_hosts_LM[where_LM, as.character(time)] <- TRUE
    where_nb_LM <- as.data.frame(table(where_LM)) %>%
      mutate(where_LM = as.integer(as.character(where_LM))) %>%
      merge(y = data.frame(where_LM = as.integer(1:N_cells)), all.y=T) %>%
      replace_na(list(Freq = 0))
    nb_hosts_LM[,as.character(time)] <- where_nb_LM$Freq
    
    ## Observation of MMU hosts:
    where_MMU <- as.data.frame(patchHere(world = world, turtles = MMU))
    where_MMU <- cellFromPxcorPycor(world=world, pxcor=where_MMU$pxcor, pycor=where_MMU$pycor)
    obser_hosts_MMU[,as.character(time)] <- FALSE
    obser_hosts_MMU[where_MMU, as.character(time)] <- TRUE
    where_nb_MMU <- as.data.frame(table(where_MMU)) %>%
      mutate(where_MMU = as.integer(as.character(where_MMU))) %>%
      merge(y = data.frame(where_MMU = as.integer(1:N_cells)), all.y=T) %>%
      replace_na(list(Freq = 0))
    nb_hosts_MMU[,as.character(time)] <- where_nb_MMU$Freq
    
    ## Observation of MMP hosts:
    where_MMP <- as.data.frame(patchHere(world = world, turtles = MMP))
    where_MMP <- cellFromPxcorPycor(world=world, pxcor=where_MMP$pxcor, pycor=where_MMP$pycor)
    obser_hosts_MMP[,as.character(time)] <- FALSE
    obser_hosts_MMP[where_MMP, as.character(time)] <- TRUE
    where_nb_MMP <- as.data.frame(table(where_MMP)) %>%
      mutate(where_MMP = as.integer(as.character(where_MMP))) %>%
      merge(y = data.frame(where_MMP = as.integer(1:N_cells)), all.y=T) %>%
      replace_na(list(Freq = 0))
    nb_hosts_MMP[,as.character(time)] <- where_nb_MMP$Freq
    
    ## Realized reservoir competence (proportion of infected engorged larvae for host types):
    real_res_comp <- rbind(real_res_comp, data.frame(time = rep(time, 4),
                                                     categ = c("LM", "MMU", "MMP", "SM"),
                                                     nb_S_eng_larv = c(sum(eng_S_lar_from_largerM[1:nb_LM]), sum(eng_S_lar_from_largerM[(nb_LM+1):(nb_LM+nb_MMU)]), sum(eng_S_lar_from_largerM[(nb_LM+nb_MMU+1):(nb_LM+nb_MMU+nb_MMP)]), sum(eng_S_lar_from_SM)),
                                                     nb_I_eng_larv = c(sum(eng_I_lar_from_largerM[1:nb_LM]), sum(eng_I_lar_from_largerM[(nb_LM+1):(nb_LM+nb_MMU)]), sum(eng_I_lar_from_largerM[(nb_LM+nb_MMU+1):(nb_LM+nb_MMU+nb_MMP)]), sum(eng_I_lar_from_SM))))
    
    # Update the time
    time <- time + 1
    
    if(plot_world){

      dev()
      if(! plot_HR){
        Plot(world$land_type)
        Plot(world$S_larv_env)
        Plot(world$S_nymp_env)
        Plot(world$S_adul_env)
        Plot(world$I_larv_env)
        Plot(world$I_nymp_env)
        Plot(world$I_adul_env)
        Plot(world$S_hos_SM)
        Plot(world$I_hos_SM)
        Plot(world$S_larv_onSM)
        Plot(world$S_nymp_onSM)
        Plot(world$S_adul_onSM)
        Plot(world$I_larv_onSM)
        Plot(world$I_nymp_onSM)
        Plot(world$I_adul_onSM)
      }else if(time==2){
        Plot(world$land_type)
      }
      Plot(MMU, addTo = "world$land_type", pch = ifelse(MMU$inf==0, 16, 17)) # add the hosts on the land type layer
      Plot(MMP, addTo = "world$land_type", pch = ifelse(MMP$inf==0, 16, 17)) # add the hosts on the land type layer
      Plot(LM, addTo = "world$land_type", pch = ifelse(LM$inf==0, 16, 17)) # add the hosts on the land type layer
    }
    
  }
  cat("\n")
  
  ### Output datasets as long rather than wide data tables:
  prev_tick_carriage = as.data.frame(pivot_longer(prev_tick_carriage, cols=2:ncol(prev_tick_carriage), names_to="categ", values_to="value"))

  prev_inf_hosts = as.data.frame(pivot_longer(prev_inf_hosts, cols=2:ncol(prev_inf_hosts), names_to="categ", values_to="value"))
  prev_inf_hosts$tim_samp_june = samp_time_june[prev_inf_hosts$time]
  prev_inf_hosts$tim_samp_august = samp_time_august[prev_inf_hosts$time]
  prev_inf_hosts$year_num = year_numb[prev_inf_hosts$time]
  
  tk_dens = rbind(tk_dens_park, tk_dens_urban)
  tk_dens = as.data.frame(pivot_longer(tk_dens, cols=3:ncol(tk_dens), names_to="categ", values_to="value"))
  tk_dens$categ = factor(tk_dens$categ, levels=c("Larvae","Nymphs","Adults"))
  tk_dens$tim_samp_june = samp_time_june[tk_dens$time]
  tk_dens$tim_samp_august = samp_time_august[tk_dens$time]
  tk_dens = as.data.frame(tk_dens %>%
                            mutate(year_num = year_numb[time]) %>%
                            group_by(type_land, categ, year_num) %>%
                            mutate(year_max = (value == max(value))))
  
  tk_dens2 = rbind(tk_dens_park2, tk_dens_urban2)
  tk_dens2 = as.data.frame(pivot_longer(tk_dens2, cols=3:ncol(tk_dens2), names_to="categ", values_to="value"))
  tk_dens2$categ = factor(tk_dens2$categ, levels=c("Engor_larv","Engor_nymphs","Eggs"))
  tk_dens2$tim_samp_june = samp_time_june[tk_dens2$time]
  tk_dens2$tim_samp_august = samp_time_august[tk_dens2$time]
  tk_dens2$year_num = year_numb[tk_dens2$time]
  
  distr_tks_on_host$categ = factor(distr_tks_on_host$categ, levels=c("Larvae","Nymphs","Adults"))
  distr_tks_on_host$tim_samp_june = samp_time_june[distr_tks_on_host$time]
  distr_tks_on_host$tim_samp_august = samp_time_august[distr_tks_on_host$time]
  distr_tks_on_host = as.data.frame(distr_tks_on_host %>%
                                      mutate(year_num = year_numb[time]) %>%
                                      group_by(spec, categ, year_num) %>%
                                      mutate(year_max = (median == max(median))))
  
  prev_inf_ticks = as.data.frame(pivot_longer(prev_inf_ticks, cols=2:ncol(prev_inf_ticks), names_to="categ", values_to="value"))
  prev_inf_ticks$categ = factor(prev_inf_ticks$categ, levels=c("Larvae","Nymphs","Adults"))
  prev_inf_ticks$tim_samp_june = samp_time_june[prev_inf_ticks$time]
  prev_inf_ticks$tim_samp_august = samp_time_august[prev_inf_ticks$time]
  prev_inf_ticks$year_num = year_numb[prev_inf_ticks$time]
  
  real_res_comp$value = real_res_comp$nb_I_eng_larv /(real_res_comp$nb_S_eng_larv + real_res_comp$nb_I_eng_larv)
  real_res_comp$value[(real_res_comp$nb_S_eng_larv + real_res_comp$nb_I_eng_larv) < 50] = NA # If denominator <50, then the quotient is NA
  real_res_comp$tim_samp_june = samp_time_june[real_res_comp$time]
  real_res_comp$tim_samp_august = samp_time_august[real_res_comp$time]
  real_res_comp$year_num = year_numb[real_res_comp$time]
  
  obser_hosts = rbind(cbind(spec="LM", cell_ID=1:nrow(obser_hosts_LM), obser_hosts_LM),
                      cbind(spec="MMy", cell_ID=1:nrow(obser_hosts_MMU), obser_hosts_MMU),
                      cbind(spec="MMn", cell_ID=1:nrow(obser_hosts_MMP), obser_hosts_MMP))
  obser_hosts = as.data.frame(obser_hosts
                              %>% gather(key="time_step", value="present", "1":ncol(obser_hosts), convert=T)
                              
                              ## 3 lines to consider several-hour time steps instead of 1-day time steps
                              %>% mutate(time_step = 1 + time_step %/% numb_steps_day)
                              %>% group_by(spec, cell_ID, dist_cat, time_step)
                              %>% summarise(present = any(present))
                              
                              %>% group_by(spec, dist_cat, time_step)
                              %>% summarise(nb_cell_time_steps_present = sum(present),
                                            nb_cell_time_steps_tot = n(),
                                            value_prop_present = sum(present) /n())
                              %>% filter(time_step != min(time_step) & time_step != max(time_step)))
  
  nb_hosts = rbind(cbind(spec="LM", cell_ID=1:nrow(nb_hosts_LM), nb_hosts_LM),
                   cbind(spec="MMy", cell_ID=1:nrow(nb_hosts_MMU), nb_hosts_MMU),
                   cbind(spec="MMn", cell_ID=1:nrow(nb_hosts_MMP), nb_hosts_MMP))
  nb_hosts <- as.data.frame(nb_hosts %>%
                              gather(key="time_step", value="nb_indiv", "1":ncol(nb_hosts), convert=T) %>%
                              group_by(spec, dist_cat, time_step) %>%
                              summarise(nb_indiv = sum(nb_indiv)) %>%
                              mutate(day_tot = 1 + time_step %/% numb_steps_day) %>%
                              group_by(spec, dist_cat, day_tot) %>%
                              summarise(nb_indiv = mean(nb_indiv)))
  
  # If numb_steps_day >1, the day is not equal to the "time" variable
  prev_tick_carriage$day_tot = prev_tick_carriage$time %/% numb_steps_day
  prev_inf_hosts$day_tot = prev_inf_hosts$time %/% numb_steps_day
  tk_dens$day_tot = tk_dens$time %/% numb_steps_day
  prev_inf_ticks$day_tot = prev_inf_ticks$time %/% numb_steps_day
  distr_tks_on_host$day_tot = distr_tks_on_host$time %/% numb_steps_day
  tk_dens2$day_tot = tk_dens2$time %/% numb_steps_day
  real_res_comp$day_tot = real_res_comp$time %/% numb_steps_day
  DIN_tab$day_tot = DIN_tab$time %/% numb_steps_day
  
  return(list(obser_hosts = obser_hosts,
              prev_tick_carriage = prev_tick_carriage,
              prev_inf_hosts = prev_inf_hosts,
              tk_dens = tk_dens,
              prev_inf_ticks = prev_inf_ticks,
              distr_tks_on_host = distr_tks_on_host,
              tk_dens2 = tk_dens2,
              real_res_comp = real_res_comp,
              DIN_tab = DIN_tab,
              world_at_DIN_peak = world_at_DIN_peak,
              turtles_at_DIN_peak = turtles_at_DIN_peak,
              nb_hosts = nb_hosts))
}

