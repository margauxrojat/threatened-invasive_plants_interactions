# Make and save figures ####
library(ggplot2)
library(gridExtra)
library(cowplot)
library(ggh4x)
library(ggridges)

# Figure 3 ####
data4ridges <- read.csv("outputs/outputs_difference_corr_tes_ias_pairs_vs_community.csv")

meanic <- function(x, ...) {
  mean <- mean(x)
  c(quantile(x, probs = c(0.025, 0.975))[1], mean, quantile(x, probs = c(0.025, 0.975))[2])
}

fig3 <- ggplot(data = data4ridges, aes(height = ..density..)) + 
  theme_ridges() +
  theme(legend.position = "none", axis.title.x.bottom = element_text(hjust = 0.5),
        axis.title.y.left = element_text(hjust = 0.5, size = 12),
        axis.title.x = element_text(hjust = 0.5, size = 12),
        plot.margin = margin(t = 20),
        plot.background = element_rect(fill = "white")) +
  xlab("Mean JSDM residual correlations") + ylab("Probability density") +
  
  stat_density_ridges(data = data4ridges, aes(x = values, y = name, fill = name), 
                      bandwidth = 0.012, linewidth = 0.7,
                      alpha = 0.75,
                      quantile_fun = meanic,
                      quantile_lines = TRUE) +
  scale_fill_manual(values = c("lightgray", "firebrick")) 

fig3

ggsave(plot = fig3, 
       filename = "fig3.tif",
       device = "tif",
       path = "figures/", 
       height = 10, width = 18, units = "cm")

# Figure 4 ####
data <- read.csv("outputs/outputs_models_antago_jsdms.csv")

fig4 <- ggplot(data = data, 
               aes(x = mod, y = coef)) +
  geom_point(size = 1.5, position = position_dodge(width = 1)) + 
  geom_errorbar(aes(ymin = `IC25`, ymax = `IC975`), width = 0.05, 
                position = position_dodge(width = 1)) + 
  
  geom_hline(yintercept = 0, linewidth = 0.1) + 
  
  scale_x_discrete(labels = c("All JSDM \n residual correlations",
                              "Negative JSDM \n residual correlations",
                              "Positive JSDM \n residual correlations")) +
  
  labs(x = "",
       y = "Species correlation effect") +
  theme_test() +
  theme(
    aspect.ratio = 1,
    legend.position = "bottom",
    strip.text.x = element_blank(),
    axis.title = element_text(size =9),
    plot.margin = unit(c(0,0.5,0,0), "lines"),
    strip.background = element_rect(fill="white")) +

  coord_flip()  

ggsave(filename = "fig4.png", 
       plot = fig4,
       path =  "figures/", dpi = 600,
       device = "png")

# Figure 5 ####
## load results from models ####
data <- read.csv("outputs/outputs_models_jsdms_traits.csv")
dataant <- read.csv("outputs/outputs_models_antago_traits.csv")

data$y <- "rescorr"
dataant$y <- "ant"

data <- rbind(data,dataant)

data$y <- factor(data$y, levels = c("rescorr", "ant"))

## make the figure ####
resgower <- data[data$type_dist == "Gower",]
res_a <- data[data$type_dist == "Absolute distance",]
res_h <- data[data$type_dist == "Hierarchical distance",]

resgower$type_dist <- "1. Gower"
res_a$type_dist <- "2. Functional difference"
res_h$type_dist <- "3. Functional hierarchy"

gggower <- ggplot(data = resgower, 
                  aes(x = variable, y = coef , color = type_random)) +
  
  geom_point(size = 1.5, position = position_dodge(width = 0.75)) +  
  geom_errorbar(aes(ymin = `IC25`, ymax = `IC975`), width = 0.05, 
                position = position_dodge(width = 0.75)) +  
  
  geom_hline(yintercept = 0, linewidth = 0.1) + 
  
  
  facet_grid(type_dist ~ factor(y, levels = c("rescorr", "ant"),
                               labels = c("A. JSDM residual correlations",
                                          "B. Expert-based antagonism status")),
             scale = "free_y",
             drop = TRUE) +
  scale_x_discrete(labels = "Gower's distance")+
  coord_flip() +  
  labs(x = "",
       y = "") +
  theme_test() +
  scale_y_facet(res_h$y == "ant", limits = c(-2.25, 2.25), breaks = NULL)  +
  
  theme(panel.spacing=unit(0.5, "lines"), legend.position = "none",
        plot.margin = unit(c(0.5,0.5,0,0), "lines"),
        strip.background = element_rect(fill="white")) +
  scale_color_manual(labels = c("IAS identity", "None", "TES identity"),
                     values = c("#440154FF", "#20A387FF", "#DCE319FF"))

gggower

gg_a <- ggplot(data = res_a, 
               aes(x = variable, y = coef, color = type_random)) +
  
  geom_point(size = 1.5, position = position_dodge(width = 0.75)) +  
  geom_errorbar(aes(ymin = `IC25`, ymax = `IC975`), width = 0.05, 
                position = position_dodge(width = 0.75)) +  
  
  geom_hline(yintercept = 0, linewidth = 0.1) + 
  
  facet_grid(type_dist ~ factor(y, levels = c("rescorr", "ant"),
                               labels = c("A. JSDM residual \n correlations",
                                          "B. Expert-based \n antagonism status")),
             scale = "free_y",
             drop = TRUE) +
  
  scale_x_discrete(labels = c(expression("| "*Hmax[IAS] - Hmax[TES]*" |"),
                              expression("| "*SM[IAS] - SM[TES]*" |"),
                              expression("| "*SLA[IAS] - SLA[TES]*" |"))) +
  
  coord_flip() +  
  labs(x = "",
       y = "") +
  theme_test() +
  theme(panel.spacing=unit(0.5, "lines"),
        strip.text.x = element_blank(),
        plot.margin = unit(c(0,0.5,0,0), "lines"),
        legend.position = "none",
        strip.background = element_rect(fill="white")) +
  scale_y_facet(res_h$y == "ant", limits = c(-2.25, 2.25), breaks = NULL) +
  scale_color_manual(labels = c("IAS identity", "None", "TES identity"),
                     values = c("#440154FF", "#20A387FF", "#DCE319FF"))


gg_a
gg_h <- ggplot(data = res_h, 
               aes(x = variable, y = coef, color = type_random)) +
  
  geom_point(size = 1.5, position = position_dodge(width = 0.75)) +  
  geom_errorbar(aes(ymin = `IC25`, ymax = `IC975`), width = 0.05,  
                position = position_dodge(width = 0.75)) + 
  
  geom_hline(yintercept = 0, linewidth = 0.1) + 
  
  facet_grid(type_dist ~ factor(y, levels = c("rescorr", "ant"),
                               labels = c("A. JSDM residual \n correlations",
                                          "B. Expert-based \n antagonism status")),
             scale = "free_y",
             drop = TRUE) +
  
  scale_x_discrete(labels = c(expression(Hmax[IAS] - Hmax[TES]),
                              expression(SM[IAS] - SM[TES]),
                              expression(SLA[IAS] - SLA[TES]))) +
  
  labs(x = "",
       y = "Functional distinctiveness effect") +
  theme_test() +
  theme(panel.spacing=unit(0.5, "lines"), legend.position = "bottom",
        strip.text.x = element_blank(),
        axis.title = element_text(size =10),
        plot.margin = unit(c(0,0.5,0,0), "lines"),
        strip.background = element_rect(fill="white")) + 
  scale_y_facet(res_h$y == "ant", limits = c(-2.25, 2.25))  + coord_flip() +
  scale_color_discrete(name = "Random effect", labels = c("IAS identity", "None", "TES identity")) +
  scale_color_manual(name = "Random effect",
                     labels = c("IAS identity", "None", "TES identity"),
                     values = c("#440154FF", "#20A387FF", "#DCE319FF")) 



gg_h


fig5 <- plot_grid(gggower, gg_a, gg_h, 
                  align = "v", 
                  nrow = 3, 
                  rel_heights = c(1/4, 1.2/4, 1.8/4))

fig5
ggsave(plot = fig5, 
       filename = "fig5.png",
       device = "png",
       path = "figures/", 
       dpi = 600, 
       height = 15, width = 22, units = "cm")
