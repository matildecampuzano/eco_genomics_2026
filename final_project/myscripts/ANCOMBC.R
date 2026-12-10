library(ANCOMBC)
library(DT)
library(tidyverse)
setwd("~/Projects/eco_genomics_2026/final_project/mydata/Qiimeoutput")

#subset data for later inputs into ancombc
#all treatments, by week (fix_function= WHAT, group= WHAT, just the whoel dataset?)
#for Ambient week run this before ANCOMBC
ps.WeekA <- subset_samples(ps.skin.rare, Week == "A") 
sample_data(ps.WeekA)$Treatment_main <- relevel(factor(sample_data(ps.WeekA)$Treatment_main),
                                            ref = "1_Norm_25")
levels(sample_data(ps.WeekA)$Treatment_main)   

#Stress week
ps.WeekS <- subset_samples(ps.skin.rare, Week == "S")
sample_data(ps.WeekS)$Treatment_main <- relevel(factor(sample_data(ps.WeekS)$Treatment_main),
                                                ref = "3_Norm_25")
levels(sample_data(ps.WeekS)$Treatment_main)  

#Recover week
ps.WeekR <- subset_samples(ps.skin.rare, Week == "R")
sample_data(ps.WeekR)$Treatment_main <- relevel(factor(sample_data(ps.WeekR)$Treatment_main),
                                                ref = "4_Norm_25")
levels(sample_data(ps.WeekR)$Treatment_main)  

#for treatments should I compare then to N25 throughout weeks? How? or to eahc other?(fix_fucntion= group= )
#comparing N25 week 1 to the rest of weeks, see if i can only use 1_Norm_25 as control for treatment subsetting
#N25 test
ps.N25test <- subset_samples(ps.skin.rare, Treatment == "N25")
sample_data(ps.N25test)$Treatment_main <- relevel(factor(sample_data(ps.N25test)$Treatment_main),
                                              ref = "1_Norm_25")
levels(sample_data(ps.N25test)$Treatment_main)  

#N35
ps.N35 <- subset_samples(ps.skin.rare, Treatment == "N35")
sample_data(ps.N35)$Treatment_main <- relevel(factor(sample_data(ps.N35)$Treatment_main),
                                                ref = "1_Norm_35")
levels(sample_data(ps.N35)$Treatment_main)  

#H25
ps.H25 <- subset_samples(ps.skin.rare, Treatment == "H25")
sample_data(ps.H25)$Treatment_main <- relevel(factor(sample_data(ps.H25)$Treatment_main),
                                              ref = "1_Hyp_25")
levels(sample_data(ps.H25)$Treatment_main)  

#H35
ps.H35 <- subset_samples(ps.skin.rare, Treatment == "H35")
sample_data(ps.H35)$Treatment_main <- relevel(factor(sample_data(ps.H35)$Treatment_main),
                                              ref = "1_Hyp_35")
levels(sample_data(ps.H35)$Treatment_main)  








#run ancombc function: using Family for graphs####
set.seed(123)
output = ancombc2(data = ps.WeekA, #change the ps.
                  assay_name = "counts", #use the count data
                  tax_level = "Order", #this can be switched, start at Order then Family
                  fix_formula = "Treatment_main", #treatment column in metadata
                  #rand_formula = NULL, #dont need random factor in model for now
                  p_adj_method = "holm", #a bunch of padj measure
                  #pseudo = TRUE, #adds pseudo count, pretend set of data as reference point, expected based on random chance
                  pseudo_sens = TRUE,
                  prv_cut = 0.10, 
                  lib_cut = 200, # defaultvalue to include libraries (should be larger), might increase to change cutoff
                  s0_perc = 0.05,
                  group = "Treatment_main", #discrete group - set to NULL if only two categories (for pairwise comparisons)
                  #struc_zero = TRUE, 
                  #neg_lb = TRUE, #recommended to reduce false discoveries in sparse data - set to true when collapsing to higher order?
                  alpha = 0.05, 
                  n_cl = 4, #parallel clusters
                  verbose = TRUE, #prints out what it's doing
                  #global = FALSE, 
                  #pairwise = FALSE, 
                  dunnet = TRUE, 
                  #trend = FALSE,
                  #iter_control = list(tol = 1e-5, max_iter = 20, 
                                      #verbose = FALSE),
                  #em_control = list(tol = 1e-5, max_iter = 100),
                  #lme_control = NULL, 
                  mdfdr_control = list(fwer_ctrl_method = "holm", B = 100)) 
                 # trend_control = NULL)

res_prim = output$res #save results of test
res_dunn <- output$res_dunn


str(res_dunn)

#testing across weeks
df <- res_dunn %>%
  select(taxon, matches("^(lfc|se|p|q)_Treatment_main4")) %>%
  pivot_longer(-taxon, names_to = c(".value", "contrast"),
               names_pattern = "^(lfc|se|p|q)_Treatment_main4_(.*)$") %>%
  mutate(contrast = factor(contrast, levels = c("Norm_35", "Hyp_25", "Hyp_35")),
         label = paste0(round(lfc, 2), ifelse(q < 0.05, "*", "")))

#Testing for treatment-wide comaprisons
df <- res_dunn %>%
  select(taxon, matches("^(lfc|se|p|q)_Treatment_main")) %>%
  pivot_longer(-taxon, names_to = c(".value", "contrast"),
               names_pattern = "^(lfc|se|p|q)_Treatment_main(.*)$") %>%
  mutate(contrast = factor(contrast, levels = c("3_Hyp_35", "4_Hyp_35")),
         label = paste0(round(lfc, 2), ifelse(q < 0.05, "*", "")))

# Diagnostic: number of significant orders 
df %>% group_by(contrast) %>% summarise(p05 = sum(p < 0.05), q05 = sum(q < 0.05))


# Keep orders with p < 0.05 in at least one contrast
df_plot <- df %>% group_by(taxon) %>% filter(any(p < 0.05)) %>% ungroup()

ggplot(df_plot, aes(contrast, reorder(taxon, lfc), fill = lfc)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 2.5) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  labs(x = NULL, y = NULL, fill = "LFC vs\nNorm_25") +
  theme_minimal(base_size = 8) +
  theme(axis.text.y = element_text(size = 8)) +
  ggtitle("Week 4 (Recovery)")

ggplot(df_plot, aes(lfc, reorder(taxon, lfc), fill = lfc > 0)) +
  geom_col(width = 1) +
  geom_errorbar(aes(xmin = lfc - se, xmax = lfc + se), width = 0.4) +
  geom_vline(xintercept = 0) +
  facet_wrap(~contrast) +
  scale_fill_manual(values = c("blue", "red"), limits = c(FALSE, TRUE),
                    labels = c("Lower", "Higher"), name = "vs Norm_25") +
  labs(x = "Log fold change (± SE)", y = NULL) +
  theme_bw(base_size = 6) +
  theme(axis.text.y = element_text(size = 8), strip.text = element_text(size = ))+
  ggtitle("Norm_25 Treatments vs 1_Norm_25")

WeekA
WeekS
WeekR

ggarrange("N25_Order.png", "N35_Order_Correct.png", "H25_Order.png", "N35_Order.png")

##Check p values and enable sensitivity analysis (avoid false pos)####, skip for now
#res_prim = output$res %>%
  #dplyr::transmute(taxon = taxon,
                  # p = p_Treatmentnorm, #need to figure out what to name these, do I add them up? confused
                   #ss_pass = passed_ss_Treatmentnorm) %>%
  #rowwise() %>%
  #mutate(
    #p_update = case_when(
      # For taxa with significant p-values that failed the sensitivity analysis,
      # we assign a random value uniformly drawn from the range [0.05, 1].
      #p < 0.05 & ss_pass == FALSE ~ runif(1, min = 0.05, max = 1),
      #TRUE ~ p 
   # )) %>%
  #ungroup()

#p_df_p = res_prim %>%
 # dplyr::select(p, p_update) %>%
  #pivot_longer(cols = p:p_update, names_to = "type", values_to = "value") 
#df_p$type = recode(df_p$type, 
 #                  `p` = "ANCOM-BC2 (Without Sensitivity Analysis)", 
  #                 `p_update` = "ANCOM-BC2 (With Sensitivity Analysis)")
#str(df_p)
#num_bins = 50
#fig_p = df_p %>%
  #ggplot(aes(x = value, fill = type)) +
  #geom_histogram(position = "identity", alpha = 0.5, bins = num_bins) +
  #geom_hline(yintercept = phyloseq::ntaxa(ps.skin.rare)/num_bins, linetype = "dashed") +
  #theme_minimal() +
  #ylim(0,45) +
  #labs(title = "Distribution of P-values",
   #    x = "P-value",
    #   y = "Frequency", 
     #  fill = NULL,
      # color = NULL) +
  #theme_bw() + 
  #theme(plot.title = element_text(hjust = 0.5),
   #     panel.grid.minor.y = element_blank(),
    #    legend.position = "bottom")
#fig_p

##Structural zeros (taxon presence/absence)
#tab_zero = output$zero_ind
#tab_zero %>%
 # datatable(caption = "The detection of structural zeros")