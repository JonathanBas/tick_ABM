library(ggplot2)
library(dplyr)
library(tidyr)

### Figures for observed and predicted curves of host density VS vegetation cover and percolation

cover_val = seq(0.1,0.9,0.01)
perco_val = seq(0.1,0.6,0.01)
tabpred_dens_cover = data.frame(prop_green = cover_val,
                                MMy = 0.27 - 0.27 * cover_val,
                                MMn = 0.32 * cover_val,
                                LM = 0.5 * cover_val,
                                SM_p = 140 - 140 * cover_val,
                                SM_u = 28 - 28 * cover_val)
tabpred_dens_cover = as.data.frame(pivot_longer(tabpred_dens_cover, cols=-1, names_to="species", values_to="predicted"))
tabpred_dens_cover$prop_green = round(tabpred_dens_cover$prop_green, 2)

tabpred_dens_perco = data.frame(perco_prob = perco_val,
                                MMy = 0.27 - 0.27 * perco_val,
                                MMn = 0.36 * perco_val,
                                LM = 0.5 * perco_val,
                                SM_p = 140 - 140 * perco_val,
                                SM_u = 28 - 28 * perco_val)
tabpred_dens_perco = as.data.frame(pivot_longer(tabpred_dens_perco, cols=-1, names_to="species", values_to="predicted"))
tabpred_dens_perco$perco_prob = round(tabpred_dens_perco$perco_prob, 2)

tabdens = data.frame(name_area = c(rep("North", 5), rep("South", 5), rep("Center", 5)),
                     prop_green = c(rep(0.234, 5), rep(0.363, 5), rep(0.523, 5)),
                     percol_prob = c(rep(0.275, 5), rep(0.305, 5), rep(0.469, 5)),
                     size_area_sqmeter = c(rep(9549900, 5), rep(25571700, 5), rep(12822300, 5)),
                     species = rep(c("LM","MMn","MMy","SM_u","SM_p"), 3),
                     median_dens = c(59, 125, 218, 20.2, 113.4,
                                     724, 413, 592, 8.9, 20.4,
                                     199, 170, 143, 15.8, 54.2))
tabdens$name_area = factor(tabdens$name_area, levels = c("North","South","Center"))
tabdens$dens_per_area_median = ifelse(tabdens$species %in% c("SM_u","SM_p"),
                                      tabdens$median_dens,
                                      10000* tabdens$median_dens /tabdens$size_area_sqmeter)

tabpred_dens_both <- expand.grid(prop_green = cover_val, perco_prob = perco_val) %>%
  mutate(prop_green = round(prop_green, 2),
         perco_prob = round(perco_prob, 2),
         MMy = 0.5 * (0.27 - 0.27 * prop_green) + 0.5 * (0.27 - 0.27 * perco_prob),
         MMn = 0.5 *(0.32 * prop_green) + 0.5 * (0.36 * perco_prob),
         LM = 0.5 * (0.5 * prop_green) + 0.5 * (0.5 * perco_prob),
         SM_p = 0.5 * (140 - 140 * prop_green) + 0.5 * (140 - 140 * perco_prob),
         SM_u = 0.5 * (28 - 28 * prop_green) + 0.5 * (28 - 28 * perco_prob))
tabpred_dens_both = as.data.frame(pivot_longer(tabpred_dens_both, cols=-(1:2), names_to="species", values_to="predicted"))

p_hos_dens_both_1 = ggplot() +
  geom_tile(data = filter(tabpred_dens_both, species %in% c("LM","MMn","MMy")),
            aes(x=prop_green, y=perco_prob, fill=predicted)) +
  scale_fill_gradientn(name="Density\nassumed in\nsimulations\n(/hectare):", colours = terrain.colors(10), lim = c(0,NA)) +
  scale_shape_manual(name="Staten Island\narea estimate:", values=c(21,22,24)) +
  facet_wrap(~species, ncol=1) +
  xlab(expression("Proportion of parks " ~ p[N])) + ylab(expression("Percolation probability " ~ p[P])) +
  theme_bw()

p_hos_dens_both_2 = ggplot() +
  geom_tile(data = filter(tabpred_dens_both, species %in% c("SM_u")),
            aes(x=prop_green, y=perco_prob, fill=predicted)) +
  scale_fill_gradientn(name="Density\nassumed in\nsimulations\n(/hectare):", colours = terrain.colors(10), lim = c(0,NA)) +
  scale_shape_manual(name="Staten Island\narea estimate:", values=c(21,22,24)) +
  facet_wrap(~species, ncol=1, labeller = as_labeller(c("SM_u"="SM in yards"))) +
  xlab(expression("Proportion of parks " ~ p[N])) + ylab(expression("Percolation probability " ~ p[P])) +
  theme_bw()

p_hos_dens_both_3 = ggplot() +
  geom_tile(data = filter(tabpred_dens_both, species %in% c("SM_p")),
            aes(x=prop_green, y=perco_prob, fill=predicted)) +
  scale_fill_gradientn(name="Density\nassumed in\nsimulations\n(/hectare):", colours = terrain.colors(10), lim = c(0,NA)) +
  scale_shape_manual(name="Staten Island\narea estimate:", values=c(21,22,24)) +
  facet_wrap(~species, ncol=1, labeller = as_labeller(c("SM_p"="SM in parks"))) +
  xlab(expression("Proportion of parks " ~ p[N])) + ylab(expression("Percolation probability " ~ p[P])) +
  theme_bw()

p_compar1 <- ggplot() +
  geom_line(data=tabpred_dens_both, aes(x=perco_prob, y=predicted, group=prop_green, col="Density\nassumed in\nsimulations")) +
  geom_point(data=tabdens, aes(x=percol_prob, y=dens_per_area_median, fill=name_area, shape=name_area), size=3) +
  scale_color_manual(name=NULL, values=c("Density\nassumed in\nsimulations"="grey80")) +
  scale_fill_brewer(name="Staten Island\narea estimate:", palette=2, type="qual") +
  scale_shape_manual(name="Staten Island\narea estimate:", values=c(21,22,24)) +
  facet_wrap(~species, ncol=1, scales="free_y") +
  xlab("Percolation probability") + ylab("Host density (per hectare)") +
  xlim(0, NA) + ylim(0, NA) +
  theme_bw()

p_compar2 <- ggplot() +
  geom_line(data=tabpred_dens_both, aes(x=prop_green, y=predicted, group=perco_prob, col="Density\nassumed in\nsimulations")) +
  geom_point(data=tabdens, aes(x=prop_green, y=dens_per_area_median, fill=name_area, shape=name_area), size=3) +
  scale_color_manual(name=NULL, values=c("Density\nassumed in\nsimulations"="grey80")) +
  scale_fill_brewer(name="Staten Island\narea estimate:", palette=2, type="qual") +
  scale_shape_manual(name="Staten Island\narea estimate:", values=c(21,22,24)) +
  facet_wrap(~species, ncol=1, scales="free_y") +
  xlab("Proportion of parks") + ylab("Host density (per hectare)") +
  xlim(0, 1) + ylim(0, NA) +
  theme_bw()

p_compar_both <- ggarrange(p_compar1, p_compar2, ncol=2, common.legend = T, labels = c("A","B"), label.y=0.08)
png(file = "./res/fig_simul_densit_supplem.png", res=200, width=14, height=14, units="cm")
plot(p_compar_both)
dev.off()

