#!/usr/bin/env Rscript
## 0. Setup, libraries, functions ----
### ... Variables
path <- here::here()

### ... Libraries
suppressPackageStartupMessages(library(tidyverse))
suppressPackageStartupMessages(library(stringr))
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggalluvial))
suppressPackageStartupMessages(library(ggsankey))





## 1. Loading data ----
### ... SLDB3 classified pairs: SL (1), non-SL (0), SR (2), SDL (3) and SDR (4)
allhuman_pairs <- readRDS(file.path(path, "002_input_data", "datafiles", "sldb3_pairs.rds"))


## 2. Plotting ----
ggplot(allhuman_pairs %>% add_count(Relation_abb, Source) %>% select(Relation_abb, Source, n) %>% unique.data.frame(),
       aes(x = Relation_abb, y = n, fill = Source)) + 
  geom_col(position = "dodge") +
  scale_fill_manual(values = turbo(12)) +
  theme_bw() +
  xlab("Relation") +
  ylab("Number of pairs") +
  geom_text(aes(label = n), position = position_dodge(width = 0.9), vjust = -0.2) +
  facet_wrap(~Relation_abb, scales = "free")

ggplot(allhuman_pairs %>% add_count(Relation_abb, Source_type) %>% select(Relation_abb, Source, n, Source_type) %>%
         unique.data.frame(),
       aes(x = Relation_abb, y = n, fill = as.factor(Source_type))) + 
  geom_col(position = "dodge") +
  scale_fill_manual("Source type", values = turbo(6)) +
  theme_bw() +
  xlab("Relation") +
  ylab("Number of pairs") +
  geom_text(aes(label = n), position = position_dodge(width = 0.9), vjust = -0.2) +
  facet_wrap(~Relation_abb, scales = "free")

ggplot(allhuman_pairs %>% add_count(FinalClass, Source),
       aes(x = FinalClass, y = n, fill = Source)) + 
  geom_col(position = "dodge") +
  scale_fill_manual(values = turbo(12)) +
  theme_bw() +
  geom_text(aes(label = n), position = position_dodge(width = 0.9), vjust = -0.2) +
  facet_wrap(~FinalClass, scales = "free")



allhuman_pairs_summ <- allhuman_pairs %>%
  add_count(Relation_abb, Source, FinalClass, name = "Freq") %>%
  add_count(Source, FinalClass, name = "FreqFinal") %>%
  add_count(Source, Relation_abb, name = "FreqInitial") %>%
  dplyr::select(Relation_abb, Source, FinalClass, Freq, FreqFinal, FreqInitial, CheckFinalClass) %>%
  unique.data.frame()


allhuman_pairs_summ3 <- allhuman_pairs %>%
  add_count(Relation_abb, FinalClass) %>%
  mutate(n2 = log10(n+1),
         n2 = round(ifelse(n2<3, n2+3, n2+1)),
         FinalClass = paste0("new_", FinalClass)) %>%
  dplyr::select(Relation_abb, FinalClass, n2) %>%
  setNames(c("Initial_class", "Final_class", "value")) %>%
  make_long(Initial_class, Final_class, value = value)

dagg <- allhuman_pairs_summ3 %>%
  dplyr::group_by(node)%>%
  tally()

allhuman_pairs_summ3 <- merge(allhuman_pairs_summ3, dagg,
                              by.x = 'node', by.y = 'node', all.x = TRUE) %>%
  mutate(node = gsub("new_", "", node),
         next_node = gsub("new_", "", next_node))

ggplot(allhuman_pairs_summ3,
       aes(x = x, next_x = next_x,
           node = node, next_node = next_node,
           fill = factor(node),
           color = factor(node),
           value = value,
           label = paste0(node," n=", n))) +
  geom_sankey() +
  geom_sankey_label(aes(color = factor(node), size = 4),
                    color = c("white", rep("black", 3), "white", "white", rep("black", 3), "white")) +
  theme_sankey(base_size = 16) +
  # theme_bw() +
  theme(legend.position = "none") +
  theme(title = element_text(size = 20), axis.title = element_blank(),
        axis.text.x = element_text(size = 15), axis.text.y = element_blank(),
        axis.ticks = element_blank(), panel.grid = element_blank()) +
  scale_fill_viridis_d(option = "turbo", drop = FALSE, begin = 0.1) +
  scale_color_viridis_d(option = "turbo", drop = FALSE, begin = 0.1) +
  ggtitle("SLDB3 reclassification of repeated pairs")
