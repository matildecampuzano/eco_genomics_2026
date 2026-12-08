
sample_data(ps.skin.rare)

ps.S <- subset_samples(ps.skin.rare, Week == "S")




# Set the control
sample_data(ps.S)$Treatment_main <- relevel(factor(sample_data(ps.S)$Treatment_main),
                                            ref = "3_Norm_25")
levels(sample_data(ps.S)$Treatment_main)   

# Run
set.seed(123)
output <- ancombc2(data = ps.S,
                   assay_name = "counts",
                   tax_level = "Order",
                   fix_formula = "Treatment_main",
                   group = "Treatment_main",
                   p_adj_method = "holm",
                   pseudo_sens = TRUE,
                   prv_cut = 0.10,
                   lib_cut = 1000,
                   s0_perc = 0.05,
                   alpha = 0.05,
                   n_cl = 4,
                   verbose = TRUE,
                   dunnet = TRUE,          # each stressor vs Norm_25
                   mdfdr_control = list(fwer_ctrl_method = "holm", B = 100))

res_dunn <- output$res_dunn


str(res_dunn)

df <- res_dunn %>%
  select(taxon, matches("^(lfc|se|p|q)_Treatment_main")) %>%
  pivot_longer(-taxon, names_to = c(".value", "contrast"),
               names_pattern = "^(lfc|se|p|q)_Treatment_main3_(.*)$") %>%
  mutate(contrast = factor(contrast, levels = c("Hyp_25", "Norm_35", "Hyp_35")),
         label = paste0(round(lfc, 2), ifelse(q < 0.05, "*", "")))


# Diagnostic: number of significant orders
df %>% group_by(contrast) %>% summarise(p05 = sum(p < 0.05), q05 = sum(q < 0.05))

# Keep orders with p < 0.05 in at least one contrast
df_plot <- df %>% group_by(taxon) %>% filter(any(p < 0.05)) %>% ungroup()

ggplot(df_plot, aes(contrast, reorder(taxon, lfc), fill = lfc)) +
  geom_tile(color = "white") +
  geom_text(aes(label = label), size = 3) +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red") +
  labs(x = NULL, y = NULL, fill = "LFC vs\nNorm_25") +
  theme_minimal()

ggplot(df_plot, aes(lfc, reorder(taxon, lfc), fill = lfc > 0)) +
  geom_col() +
  geom_errorbar(aes(xmin = lfc - se, xmax = lfc + se), width = 0.2) +
  geom_vline(xintercept = 0) +
  facet_wrap(~contrast) +
  scale_fill_manual(values = c("blue", "red"), limits = c(FALSE, TRUE),
                    labels = c("Lower", "Higher"), name = "vs Norm_25") +
  labs(x = "Log fold change (± SE)", y = NULL) +
  theme_bw()
