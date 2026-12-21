# ______________________________________________________________________________
# PME13 analysis --------------------------------------------------------------- 
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# This script reproduces the figures for the paper: 
# A generalizable normalization framework to decouple protocol 
# and instrument effects: 
# Application to high-sensitivity proteomics multicentric study (PME13)

# 
# Load libraries
library(ggplot2)
library(stringr)
library(tidyr)
library(tidyverse)
library("ggrepel")
library(ggpubr)
library(ggupset)
library(MASS)
library(RColorBrewer)
library(scales)
library(future.apply)
plan(multisession, workers = 6)
library(ggupset)
library(arrow)
library(Polychrome)

# Create directories
# Getting the dir where this R script is located: mainDir
p_mainDir <- dirname(rstudioapi::getSourceEditorContext()$path)

# Setting mainDir as the current working dir
setwd(p_mainDir)

p_mainDir <-  paste0(p_mainDir,"/")
p_figures <-  paste0(p_mainDir,"figures/")
p_tables <-  paste0(p_mainDir,"tables/")

# Create figures and table folders
dir.create(file.path(p_figures), showWarnings=F)
dir.create(file.path(p_tables), showWarnings=F)

# ______________________________________________________________________________
# Import input parquet file ------------------------------------------------- 
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# Filter with all Q values in DIANN files. 
# Data is already normalized (intensity by file) and 
# filtered proteins with 2 or more peptides within dataset
dfraw <- read_parquet("PME13_CombinedTable.parquet")

# dfraw <- dfraw |> 
#   dplyr::select(
#     "file", "DB", "AC", "Sequence", "Modified.sequence", "z", "Proteins", "PG", 
#     "Protein.names", "Intensity", "Feature", "Name", "Annot", "Gene", 
#     "Description", "taxonomy", "totalInt", "normInt", "Pep_countPG", "lab",
#     "sample", "method", "ng", "rep", "Injection.order", "MS_newName", 
#     "labID", "Dataset", "Tier")


# ______________________________________________________________________________
# Calculate big numbers -----------------------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# Global total numbers
dfnum.global <- dfraw %>%
  filter(sample == "HS") %>%
  group_by(sample, taxonomy) %>% 
  summarise(PG = length(unique(na.omit(PG))),
            Pep = length(unique(na.omit(Sequence))),
            Feature = sum(Feature, na.rm = TRUE)) %>% 
  filter(Feature > 0) %>% 
  ungroup()

# By dataset
dfnum.ds <- dfraw %>%
  filter(sample == "HS", taxonomy == "Ecoli") %>%
  group_by(sample, taxonomy, Dataset, ng) %>% 
  summarise(PG = length(unique(na.omit(PG))),
            Pep = length(unique(na.omit(Sequence))),
            Feature = sum(Feature, na.rm = TRUE)) %>% 
  filter(Feature > 0) %>% 
  ungroup()

# Count global PSMs, peptides and protein groups 
dfnum.all <- dfraw %>%
  mutate(taxonomy = ifelse(is.na(taxonomy), "Cont", taxonomy)) %>% 
  group_by(sample, taxonomy, method) %>% 
  summarise(PG = length(unique(na.omit(PG))),
            Pep = length(unique(na.omit(Sequence))),
            Feature = sum(Feature, na.rm = TRUE)) %>% 
  filter(Feature > 0) %>% 
  ungroup()

# Count by sample ng PSMs, peptides and protein groups 
dfnum <- dfraw %>% 
  mutate(taxonomy = ifelse(is.na(taxonomy), "Cont", taxonomy)) %>% 
  group_by(taxonomy, DB, method, Tier, sample) %>% 
  summarise(PG = length(unique(na.omit(PG))),
            Pep = length(unique(na.omit(Sequence))),
            Feature = sum(Feature, na.rm = TRUE)) %>% 
  filter(Feature > 0) %>% 
  ungroup()

# PGs identified for the 50% of the datasets
dflab <- dfraw %>% 
  filter(DB == "Ecoli", sample == "HS") %>% 
  group_by(PG, method) %>% 
  summarise(Dataset_count = length(unique(Dataset))) %>% 
  ungroup() %>% 
  drop_na(PG) %>% 
  mutate(Dataset_count = factor(Dataset_count)) %>% 
  group_by(Dataset_count, method) %>% 
  summarise(PGs_count = n()) %>% 
  mutate(Dataset_count = as.numeric(Dataset_count))

dflab.dda15 <- dflab %>% 
  filter(method=="DDA", Dataset_count >= 15)  

sum(dflab.dda15$PGs_count)

dflab.dia9 <- dflab %>% 
  filter(method=="DIA", Dataset_count >= 9)  

sum(dflab.dia9$PGs_count)

# ______________________________________________________________________________
# Figure 1: General summary overview --------------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# Figure 1a: Big numbers ------
# Prepare table for Figure 1a
dfnum.t <- dfnum %>% 
  pivot_longer(cols = c("PG", "Pep", "Feature"), 
               names_to = "Quant.level",
               values_to = "value")

# Add ng_count column
dfnum.t$ng_count <- paste0(dfnum.t$Quant.level, " ",dfnum.t$Tier, "ng")
dfnum.t$ng_count <- factor(dfnum.t$ng_count,
                               levels=c("Feature 1ng", "Pep 1ng", "PG 1ng",
                                        "Feature 10ng", "Pep 10ng", "PG 10ng",
                                        "Feature 100ng", "Pep 100ng", "PG 100ng"))
dfnum.t$taxonomy <- factor(dfnum.t$taxonomy, levels = c("Cont", "Human", "Ecoli"))
dfnum.t$Quant.level <- factor(dfnum.t$Quant.level, levels = c("PG", "Pep", "Feature"))

# Plot big numbers
# Figure 1a
colors.ng <- c("100" = "#616161",  
               "10" = "grey",  
               "1" = "#f5f5f5")

plot.Fig1a <- ggplot(
  data = dfnum.t %>% filter(sample=="HS"),
  aes(x = taxonomy, y = value, fill = Tier)) +
  theme_bw() +
  geom_bar(position = "dodge", stat="identity", color="black", linewidth=0.1) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 12),
        legend.title = element_text(size = 12),
        axis.text.x = element_text(size = 12)) +
  labs(fill = "Tier (ng)") +
  xlab("") +
  ylab("Counts") +
  scale_fill_manual(values = colors.ng) +
  facet_grid(~Quant.level ~method, scales = "free_y") +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 12))
plot.Fig1a

ggsave(filename=paste0(p_figures, "Fig1a.png"), 
       plot.Fig1a,
       width=6, height=4, dpi=1200)

pdf(paste(p_figures, 'Fig1a.pdf', sep=''), width=6, height=8)
plot.Fig1a
dev.off()

# Figure 1b: Contaminant percentage -----
# Define color plots
colors.cont = c("Cont"="#d57e7e",
                "Human" = "darkred",
                "Ecoli"="#333333")

plot.Fig1b <- ggplot(
  data = dfraw %>% 
    filter(sample == "HS",
          DB != "Trypsin",
          !is.na(taxonomy)) %>% 
    mutate(
      taxonomy = factor(
        taxonomy,
        levels = c("Human", "Cont", "Ecoli")
      )
    ),
  aes(x = Tier, fill = taxonomy)) +
  geom_bar(position = "fill") +
  geom_text(
    stat = "count",
    aes(
      label = scales::percent(after_stat(count / sum(count)), accuracy = 0.01)
    ),
    position = position_fill(vjust = 0.5),
    size = 3,
    color = "white") +
  scale_y_continuous(labels = scales::percent) +
  theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank(),
    axis.text.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)) +
  ylab("Feature (%)") +
  xlab("Tier (ng)") +
  scale_fill_manual(values = colors.cont) +
  facet_grid(~method) +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 12))
plot.Fig1b

ggsave(filename=paste0(p_figures, "Fig1b.png"), 
       plot.Fig1b,
       width=5, height=4, dpi=1200)

pdf(paste(p_figures, 'Fig1b.pdf', sep=''), width=6, height=4)
plot.Fig1b
dev.off()

# Figure 1c: Upset -----
# Upset plot with common PG
# Prepare table for figure 1c
df.upset.p <- dfraw %>% 
  filter(sample == "HS") %>%
  mutate(taxonomy = ifelse(is.na(taxonomy), "Cont", taxonomy)) %>% 
  group_by(method, taxonomy, AC) %>% 
  summarise(count = length(unique(AC))) 

# Figure 1c
plot.Fig1c <- df.upset.p %>%
  group_by(AC, taxonomy) %>%
  summarize(method = list(method)) %>%
  ggplot(aes(x=method)) +
  theme_bw() +
  geom_bar(alpha=0.6) +
  geom_text(stat="count", aes(label=after_stat(count))) +
  facet_grid(rows=vars(taxonomy), scales="free") +
  scale_x_upset(scale_name=NULL) +
  ylab("PG") +
  xlab("Method") +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 12))
plot.Fig1c

ggsave(filename = paste0(p_figures, "Fig1c.png"), 
       plot.Fig1c,
       width = 3, height = 4, dpi = 1200)

pdf(paste(p_figures, 'Fig1c.pdf', sep=''), width=3, height=3.5)
plot.Fig1c
dev.off()

# Figure 1d: Global coefficient of variation -----
# Prepare table for figure 1d
dfprot.raw <- dfraw %>% 
  filter(DB=="Ecoli") %>%
  group_by(file, PG, DB, lab, labID, Dataset, sample, ng, method, rep) %>% 
  summarise(PSMs = sum(Feature, na.rm = TRUE),
            Pep_count = length(unique(na.omit(Sequence))),
            Int = sum(normInt),
            PG_count = length(unique(na.omit(PG)))) %>% 
  ungroup()

# Method color
color.method <- c("DIA" = "#7C9473",
                  "DDA" = "#CFDAC8")

# Calculate CV
dfprot.sum <- dfprot.raw %>% 
  group_by(lab, labID, Dataset, sample, ng, method, PG, DB) %>% 
  summarise(Int_mean = mean(Int, na.rm = TRUE),
            Int_sd = sd(Int, na.rm = TRUE)) %>% 
  mutate(Int_CV = (Int_sd / Int_mean) * 100,
         ng = factor(ng)) %>% 
  ungroup() %>% 
  drop_na(PG)

# Figure 1d
# Compare CV
plot.Fig1d <- ggplot(
  data = dfprot.sum %>% filter(sample=="HS"),
  aes(y = Int_CV, x = method, fill = "lightgray")) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=0, ymax=20, fill="green", alpha=0.1) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=20, ymax=30, fill="yellow", alpha=0.1) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=30, ymax=+Inf, fill="red", alpha=0.1) +
  # geom_violin() +
  geom_boxplot(outlier.shape = NA, position=position_dodge2(preserve='single')) +
  labs(x = "Method", y = "CV (%)") +
  theme_bw() +
  ylim(0,100) +
  theme(legend.position="none") +
  scale_fill_manual(values=color.method) +
  facet_grid(~ng ~method, scales = "free") +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 12))
plot.Fig1d

ggsave(filename=paste0(p_figures, "Fig1d.png"), 
       plot.Fig1d,
       width=3, height=4, dpi=1200)

pdf(paste(p_figures, 'Fig1d.pdf', sep=''), width=3, height=3.5)
plot.Fig1d
dev.off()

# ______________________________________________________________________________
# Figure 2: features by MS instrument ---------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# Meta data columns
cols.meta <- c("lab", "labID", "Dataset", "sample", "method", "ng", "rep",                            
               "Injection.order", "Tube.transfer", 
               "Reduction", "Reduction.reagent",
               "Alkylation", "Alkylation.Reagent", 
               "Enzyme", "Enzyme.amount..ng.",             
               "Digestion.Buffer", "Volume.of.digestion.buffer..uL.",
               "HPLC", "Gradient..min.", "Length..cm.","MS2.detector",
               "Injection.order..suggested.", 
               "MS_newName", "MS", "MS.instrument", "Notes")

# cols.meta <- c("lab", "labID", "Dataset", "sample", "method", "ng", "rep",                            
#                "Injection.order", "MS_newName")

# Set instrument order
ms_order <- c(
  "LTQ Orbitrap Velos Pro",
  "Q Exactive",
  "Q Exactive HF",
  "Q Exactive HF-X",
  "Exploris 240",
  "Exploris 480",
  "Orbitrap Lumos",
  "Orbitrap Eclipse",
  "Orbitrap Astral",
  "timsTOF-PRO",
  "timsTOF-FLEX",
  "timsTOF-HT",
  "timsTOF-PROII",
  "timsTOF-SCP",
  "TripleTOF 6600+",
  "ZenoTOF 7600"
)

# Prepare data for Figure 2
dfall <- dfraw %>% 
  group_by(file, DB, across(all_of(cols.meta))) %>% 
  summarise(
    PSMs = sum(Feature, na.rm = TRUE),
    Pep_count = length(unique(na.omit(Sequence))),
    Int = sum(normInt),
    PG_count = length(unique(na.omit(PG))),
    .groups = "drop")

dfall$log2Int <- ifelse(dfall$Int==0, NA, log2(dfall$Int))

df.plot.fig2 <- dfall %>% 
  filter(sample == "HS", DB == "Ecoli") %>%
  mutate(
    x_label = paste0(lab, "_", Dataset)
  ) %>%
  mutate(
    MS_newName = factor(MS_newName, levels = ms_order),
    MS_order = match(as.character(MS_newName), ms_order)) |> 
  arrange(MS_order) |>
  mutate(
    x_label = factor(x_label, levels = unique(x_label))
  )

# Figure 2
# Plot PSMs by instrument DDA
minor_breaks_log10 <- rep(1:9, 6)*(10^rep(1:6, each=9))

ms_levels <- levels(df.plot.fig2$MS_newName)

ms_colors <- setNames(
  Polychrome::palette36.colors(length(ms_levels)),
  ms_levels
)

# Replace the second color
ms_colors[3] <- "darkgreen"
ms_colors[2] <- "#F6222E"

plot.Fig2 <- ggplot(
  df.plot.fig2,
  aes(x = x_label, y = PSMs, color = MS_newName)
  ) +
  theme_bw() +
  geom_tile(
    aes(y = 1, fill = MS_newName),
    height = Inf,
    width = 0.95,
    alpha = 0.03,
    color = NA
  ) +
  geom_point(size = 2, alpha = 0.5) +
  scale_y_continuous(
    trans = "log10",
    minor_breaks = minor_breaks_log10
  ) +
  scale_color_manual(values = ms_colors) +
  scale_fill_manual(values = ms_colors) +
  guides(
    color = guide_legend(
      nrow = 3,
      override.aes = list(alpha = 1, size = 3)
    ),
    fill = "none"
  ) +
  facet_grid(~ ng ~ method, scales = "free") +
  labs(x = NULL, y = "Features", color = NULL) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.3, hjust = 1, size = 10),
    legend.position = "bottom",
    strip.text.x = element_text(size = 12),
    strip.text.y = element_text(size = 12)
  )
plot.Fig2

ggsave(filename=paste0(p_figures, "Fig2.png"), 
       plot.Fig2,
       width=12, height=6, dpi=1200)

pdf(paste(p_figures, 'Fig2.pdf', sep=''), width=12, height=6)
plot.Fig2
dev.off()

# ______________________________________________________________________________
# Figure 3: Recovery --------------------------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# Summarise at sample level
dfsum.t <- dfall %>% 
  group_by(lab, labID, Dataset, method, ng, DB, MS_newName) %>%
  drop_na(sample) |> 
  mutate(psm_med_all = median(PSMs, na.rm = TRUE), .groups = "drop") %>% 
  group_by(lab, labID, Dataset, sample, method, ng, DB, MS_newName) %>% 
  summarise(
    Int_median = median(Int, na.rm =  TRUE),
    pep_median = median(Pep_count, na.rm = TRUE),
    pep_mean = mean(Pep_count, na.rm = TRUE),
    pep_sd = sd(Pep_count, na.rm = TRUE),
    psm_median = median(PSMs, na.rm = TRUE),
    psm_mean = mean(PSMs, na.rm = TRUE),
    psm_sd = sd(PSMs, na.rm = TRUE),
    psm_med_all = max(psm_med_all),
    .groups = "drop") %>%
  mutate(
    Int_median = replace_na(Int_median, 0),
    psm_cv = (psm_sd / psm_mean) * 100
    )

# calculate recovery
dfsum <- dfsum.t %>% 
  filter(DB == "Ecoli") %>%
  dplyr::select(-psm_sd, -psm_mean, -psm_cv, -pep_mean, -pep_sd) %>% 
  pivot_wider(names_from = sample,
              values_from = c(Int_median, pep_median, psm_median)) |> 
              # values_fill = 0) %>% 
  # replace(is.na(.), 0) %>%
  mutate(recovery_Int = Int_median_HS / Int_median_Ref,
         recovery_pep = pep_median_HS / pep_median_Ref,
         recovery_psm = psm_median_HS / (psm_median_Ref)) %>% 
  group_by(ng) %>%
  mutate(psm_rescaled = rescale(psm_med_all, to = c(1, 10)), .groups = "drop") |> 
  mutate(recovery_valid = psm_median_HS < (1.2 * psm_median_Ref))
  
# Figure 3a: recovery HS vs Ref -----
# Plot HS vs Ref
# Prepare vector: 1 2 ... 9 10 20 ... 90 100 200 ... for incoming log-log scale
minor_breaks_log10 <- rep(1:9, 6)*(10^rep(1:6, each=9))

plot.Fig3a <- ggplot(
  data = dfsum %>% filter(DB == "Ecoli"), 
  aes(x = psm_median_Ref, y = psm_median_HS,
      color = recovery_valid, 
      label = Dataset)) +
  theme_bw() +
  geom_point(alpha=0.8) +
  theme(legend.position = "bottom",
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  scale_x_continuous(trans = "log10", minor_breaks = minor_breaks_log10) +
  scale_y_continuous(trans = "log10", minor_breaks = minor_breaks_log10) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1)) +
  facet_wrap(~method ~ng, nrow = 1) +
  ylab("HS median feature signal") +
  xlab("Ref median feature signal") +
  labs(color = expression(rho < 1.2)) +
  scale_color_manual(values = c("red", "blue")) +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 12))
plot.Fig3a

ggsave(filename = paste0(p_figures, "Fig3a.png"), 
       plot.Fig3a,
       width = 10, height = 10/3, dpi = 1200)

pdf(paste(p_figures, 'Fig3a.pdf', sep=''), width=10, height=10/3)
plot.Fig3a
dev.off()

# Figure 3b: Recovery by instrument -----
# Plot recovery by Instrument with only recovery valid points
df.plot.fig3b <- dfsum %>%
  filter(DB == "Ecoli") %>%
  mutate(
    MS_newName = factor(MS_newName, levels = ms_order),
    x_label = paste0(lab, "_", Dataset),
    x_label = forcats::fct_reorder(
      x_label,
      as.numeric(MS_newName),
      .fun = min
    )
  )

plot.fig3b <- ggplot(
  df.plot.fig3b,
  aes(x = x_label, y = recovery_psm)) +
  theme_bw() +
  # Colored background rectangles
  geom_tile(
    aes(y = 0.5, fill = MS_newName),
    height = Inf, width = 0.95, alpha = 0.2, color = NA
  ) +
  geom_point(
    aes(size = psm_rescaled, color = MS_newName),
    alpha = 0.8
  ) +
  scale_color_manual(values = ms_colors) +
  scale_fill_manual(values = ms_colors) +
  guides(
    color = guide_legend(nrow = 3, override.aes = list(alpha = 1, size = 3)),
    fill = "none"
  ) +
  facet_grid(~ ng ~ method, scales = "free") +
  labs(x = NULL, y = expression(rho), color = NULL, size = NULL) +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.3, hjust = 1, size = 10),
    legend.position = "bottom",
    strip.text.x = element_text(size = 12),
    strip.text.y = element_text(size = 12)
  ) +
  ylim(0,1.2)
plot.fig3b

ggsave(filename=paste0(p_figures, "Fig3b.png"), 
       plot.fig3b,
       width=10, height=5, dpi=1200)

pdf(paste(p_figures, 'Fig3b.pdf', sep=''), width=10, height=5)
plot.fig3b
dev.off()

# ______________________________________________________________________________
# Figure 4: Linear model -------------------------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾ 
# Prepare model data
dfmeta <- read.delim("PME13_metadata.txt", sep="\t", stringsAsFactors=TRUE)

dfmeta$file <- as.character(dfmeta$file)

# Preprocess and summarise metadata
dfmeta.sum <- dfmeta %>% 
  filter(sample == "Prot") %>% 
  dplyr::select(-file, -Injection.order, -Injection.order..suggested., 
                -sample, -Notes, -rep) %>% 
  distinct() %>% 
  drop_na(MS_newName)

# Add metadata info
dflm.all <- merge(dfsum, dfmeta.sum, 
                  by = c("labID", "Dataset","lab", "ng", "method", "MS_newName"), 
                  all.x = TRUE, sort = FALSE)

# Prepare table for the model
dflm <- dflm.all %>% 
  mutate(
    recovery_valid = (dflm.all$psm_median_HS < (1.2 * dflm.all$psm_median_Ref)) & 
      dflm.all$DB == "Ecoli"
  ) |> 
  filter(recovery_valid==TRUE) %>%
  mutate(Alkylation = factor(Alkylation),
         DDM = factor(DDM),
         Tube.transfer = factor(Tube.transfer)) %>% 
  filter(recovery_psm != 0, recovery_psm != Inf) %>% 
  filter(Length..cm. != "")

# Fit linear model
lmod <- lm(recovery_psm ~ log10(ng) + Alkylation + Enzyme + 
             Enzyme.amount..ng. + Tube.transfer + Volume.of.digestion.buffer..uL. +
             DDM,
           data=dflm)

summary(lmod)
shapiro.test(residuals(lmod))

# Plot residues
par(mfrow=c(2,2))
plot(lmod)
par(mfrow=c(1,1))
plot(lmod, which=6)

# Box cox transformation
b <- boxcox(lmod)

# Plot boxcox
boxcox(lmod)

# Calculate exact lambda
lambda <- b$x[which.max(b$y)]
print(lambda)

# Calculate recovery with boxcox transformation
dflm$recovery_boxcox <- (dflm$recovery_psm ^ lambda - 1) / lambda

# Fit the model with boxcox transformation
lmod2 <- lm(recovery_boxcox ~ log10(ng) + Alkylation + Enzyme + 
              Enzyme.amount..ng. + Tube.transfer + Volume.of.digestion.buffer..uL. +
              DDM,
            data=dflm)

summary(lmod2)
shapiro.test(residuals(lmod2))

# Plot residues
par(mfrow=c(2,2))
plot(lmod2)
par(mfrow=c(1,1))
plot(lmod2, which=6)

# Independency of the : lmresidues
n = length(residuals(lmod2))

plot(tail(residuals(lmod2), n-1) ~ head(residuals(lmod2), n-1))
abline(h=0, v=0)

# Test potential interactions
var <- c("Alkylation", "Enzyme", "Gradient..min.", "Enzyme.amount..ng.",
         "Tube.transfer", "Volume.of.digestion.buffer..uL.", 
         "Length..cm.", "DDM")

for (v in var){
  formula_lm <- as.formula(
    paste("recovery_boxcox ~ log10(ng) *", v)
  )
  
  lmod3 <- lm(formula_lm, data = dflm)
  print(summary(lmod3))
}

# Extract data from the model
df.coef <- data.frame(coef(summary(lmod2)))
df.coef$variable <- rownames(df.coef)

# Confident intervals
df.ci <- data.frame(confint(lmod2))
df.ci$variable <- rownames(df.ci)
dfres <- merge(df.coef, df.ci, by="variable")

# Adjust p value
dfres$padj <- p.adjust(dfres$Pr...t.., method='BH')

# Remove intercept
dfres <- dfres[-1,]

# rename column names
colnames(dfres)[5:7] <- c("p.value", "LCI", "UCI")

# Table 2 TFM: lm -----
# Add significance for the plot
dfres <- dfres %>%
  mutate(sign = case_when(
    p.value < 0.01 ~ "**",
    p.value < 0.05 ~ "*",
    TRUE ~ ""
  )) %>%
  arrange(Estimate) %>% 
  mutate(variable = factor(variable, levels = variable))

dfres <- dfres %>% 
  mutate(
    var_nice = c("Reduction & Alkylation", "Enz. (Tryp vs Tryp+LysC)", "Enzyme amount (ng)",
                 "Vol. dig. buffer (uL)", "Tube transfer", "Tier (ng)", 
                 "DDM"),
    var_nice = factor(var_nice, 
                      levels = c("Reduction & Alkylation", "Enz. (Tryp vs Tryp+LysC)", "Enzyme amount (ng)",
                                 "Vol. dig. buffer (uL)", "Tube transfer", "Tier (ng)", 
                                 "DDM"))
  )

# Figure 4a: Plot coefficients -----
plot.Fig4a <- ggplot(
  data = dfres,
  aes(Estimate, var_nice, 
      fill=var_nice, 
      label=format.pval(p.value,digits=2))
  ) + 
  geom_vline(xintercept=0, linetype="dashed") + 
  geom_errorbar(aes(xmin = LCI, xmax = UCI), 
                colour=1, 
                position = position_dodge()) + 
  geom_point(shape=23, size=3) +  
  theme_minimal() + 
  theme(legend.position = "none", 
        legend.box.background = element_rect(colour = "black", fill="white"), 
        legend.text = element_text(size=10), 
        axis.text.y = element_blank(),  
        panel.grid.major.y = element_blank(), 
        panel.background = element_rect(fill = NA, color = "black")) +
  geom_text(data=dfres,
            aes(Estimate+sign(Estimate)*0.08, var_nice, label=sign, group=var_nice),
            show.legend = FALSE, hjust="outward",
            size=8, vjust=0.8, position = position_dodge()) +
  facet_grid(var_nice~., scales="free") +
  ylab("Linear model variable") +
  theme(strip.text.y.right = element_text(angle = 0, hjust = 0))
plot.Fig4a

ggsave(filename=paste0(p_figures, "Fig4a.png"), 
       plot.Fig4a,
       width=6, height=4, dpi=1200)

pdf(paste(p_figures, 'Fig4a.pdf', sep=''), width=6, height=4)
plot.Fig4a
dev.off()

# Figure 4b: tier (ng) -----
plot.Fig4b <- ggplot(data = dflm,
                  aes(x = factor(ng), y = recovery_psm)) +
  theme_bw() +
  geom_boxplot() +
  geom_point(alpha=0.5, size=3) +
  xlab("Tier (ng)") +
  ylab(expression(rho)) +
  facet_grid(~ng, scales="free") +
  theme(strip.text.x = element_text(size = 12))
plot.Fig4b

ggsave(filename=paste0(p_figures, "Fig4b.png"), 
       plot.Fig4b,
       width=3, height=3, dpi=1200)

pdf(paste(p_figures, 'Fig4b.pdf', sep=''), width=3, height=3)
plot.Fig4b
dev.off()
  
# Figure 4c: reduction and alkylation -----
plot.Fig4c <- ggplot(data = dflm %>% 
                     mutate(
                       Alkylation = ifelse(
                         Alkylation == 0, "no", "yes")
                     ),
                   aes(x = Alkylation, y = recovery_psm)) +
  theme_bw() +
  geom_boxplot() +
  geom_point(alpha=0.5, size=3) +
  ylab(expression(rho)) +
  xlab("Reduction & Alkylation") +
  facet_grid(~ng, scales="free") +
  theme(strip.text.x = element_text(size = 12))
plot.Fig4c

ggsave(filename=paste0(p_figures, "Fig4c.png"), 
       plot.Fig4c,
       width=3, height=3, dpi=1200)

pdf(paste(p_figures, 'Fig4c.pdf', sep=''), width=3, height=3)
plot.Fig4c
dev.off()

# Figure 4d: DDM -----
plot.Fig4d <- ggplot(data = dflm, # %>% filter(method=="DDA"),
                   aes(x = DDM, y = recovery_psm)) +
  theme_bw() +
  geom_boxplot() +
  geom_point(alpha=0.5, size=3) +
  ylab(expression(rho)) +
  facet_grid(~ng, scales="free") +
  theme(strip.text.x = element_text(size = 12))
plot.Fig4d

ggsave(filename=paste0(p_figures, "Fig4d.png"), 
       plot.Fig4d,
       width=3, height=3, dpi=1200)

pdf(paste(p_figures, 'Fig4d.pdf', sep=''), width=3, height=3)
plot.Fig4d
dev.off()

# Rho sensitivity analysis -----
myRho <- c(1, 1.2, 1.4, 1.6, Inf)
list.res.lm <- list()
for (rho in myRho){
  dflm <- dflm.all %>% 
    mutate(
      recovery_valid = (dflm.all$psm_median_HS < (rho * dflm.all$psm_median_Ref)) & 
        dflm.all$DB == "Ecoli"
    ) |> 
    filter(recovery_valid==TRUE) %>%
    mutate(Alkylation = factor(Alkylation),
           DDM = factor(DDM),
           Tube.transfer = factor(Tube.transfer)) %>% 
    filter(recovery_psm != 0, recovery_psm != Inf) %>% 
    filter(Length..cm. != "")
  
  # Linera model
  lmod <- lm(recovery_psm ~ log10(ng) + Alkylation + Enzyme + 
               Enzyme.amount..ng. + Tube.transfer + Volume.of.digestion.buffer..uL. +
               DDM,
             data=dflm)
  
  # Box cox transformation
  b <- boxcox(lmod)
  
  # Calculate exact lambda
  lambda <- b$x[which.max(b$y)]
  
  # Calculate recovery with boxcox transformation
  dflm$recovery_boxcox <- (dflm$recovery_psm ^ lambda - 1) / lambda
  
  # New model with the tranformed recovery
  lmod2 <- lm(recovery_boxcox ~ log10(ng) + Alkylation + Enzyme + 
                Enzyme.amount..ng. + Tube.transfer + Volume.of.digestion.buffer..uL. +
                DDM,
              data=dflm)
  
  # Extract data from the model
  df.coef <- data.frame(coef(summary(lmod2)))
  df.coef$variable <- rownames(df.coef)
  
  # Confident intervals
  df.ci <- data.frame(confint(lmod2))
  df.ci$variable <- rownames(df.ci)
  df <- merge(df.coef, df.ci, by="variable")
  
  # Adjust p value
  df$padj <- p.adjust(df$Pr...t.., method='BH')
  
  # Remove intercept
  df <- df[-1,]
  
  # rename column names
  colnames(df)[5:7] <- c("p.value", "LCI", "UCI")
  
  # Add significance for the plot
  df <- df %>%
    mutate(sign = case_when(
      p.value < 0.01 ~ "**",
      p.value < 0.05 ~ "*",
      TRUE ~ ""
    )) %>%
    arrange(Estimate) %>% 
    mutate(variable = factor(variable, levels = variable))
  
  # Add rho column
  df$rho <- rho
  
  # Add data frame to list
  list.res.lm[[paste0("rho",rho)]] <- df
}

dfres.lm <-  do.call("rbind", list.res.lm)

rownames(dfres.lm) <- NULL

write.table(dfres.lm, sep='\t', quote=F, file=paste0(p_tables, 'TableS2.txt'), row.names = FALSE)

# Sensitivity plot
dfres.lm.sign <- dfres.lm |> 
  filter(
    variable == "Alkylation1" |
      variable == "log10(ng)" |
      variable == "DDMyes"
  ) |> 
  mutate(
    Significant = if_else(
      p.value < 0.05,
      "Significant",
      "Non-significant"
    ),
    rho = factor(rho, levels = c(1, 1.2, 1.4, 1.6, Inf))
  ) |> 
  mutate(
    variable = str_replace(variable, "Alkylation1", "Reduction & Alkylation"),
    variable = str_replace(variable, "DDMyes", "DDM"),
    variable = str_replace(variable, "log10\\(ng\\)", "Tier (ng)")
  )

plot.sensitivity <- ggplot(
  dfres.lm.sign,
  aes(
    x = rho,
    y = Estimate,
    colour = variable,
    group = variable
  )
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    colour = "grey50",
    linewidth = 0.5
  ) +
  geom_line(linewidth = 0.8) +
  geom_point(
    aes(shape = Significant),
    size = 3.5,
    stroke = 1.2
  ) +
  scale_shape_manual(
    values = c(
      "Significant" = 19,
      "Non-significant" = 1
    )
  ) +
  scale_colour_manual(
    values = c(
      "Reduction & Alkylation" = "#C0504D",
      "DDM" = "#29866C",
      "Tier (ng)" = "#3979B5"
    )
  ) +
  scale_x_discrete(
    breaks = c("1", "1.2", "1.4", "1.6", "Inf"),
    labels = c("1.0", "1.2", "1.4", "1.6", "No cutoff")
  ) +
  labs(
    x = expression("Upper " * rho * " threshold"),
    y = "Estimated regression coefficient",
    colour = NULL,
    shape = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    legend.box = "vertical",
    axis.title = element_text(face = "bold"),
    legend.text = element_text(size = 10)
  )
plot.sensitivity

# ______________________________________________________________________________
# Figure S2: Contaminants ------------------------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾

dfall.tax <- dfraw %>% 
  group_by(file, DB, taxonomy, across(all_of(cols.meta))) %>% 
  summarise(PSMs = sum(Feature, na.rm = TRUE),
            Pep_count = length(unique(na.omit(Sequence))),
            Int = sum(normInt),
            PG_count = length(unique(na.omit(PG)))) %>% 
  ungroup() %>% 
  mutate(
    taxonomy = ifelse(is.na(taxonomy), "Ecoli", taxonomy),
    taxonomy = factor(
      taxonomy,
      levels = c("Human", "Cont", "Ecoli")
    )
  )

# Define color plots
colors = c("Cont"="darkred",
           "Ecoli"="#333333",
           "Trypsin" = "#e6ebed")

dfall$col <- ifelse(dfall$sample == "Ref", "darkblue", "orange")

# Prepare vector: 1 2 ... 9 10 20 ... 90 100 200 ... for incoming log-log scale
minor_breaks_log10 <- rep(1:9, 6)*(10^rep(1:6, each=9))

# Figure S2a: contaminants DDA ------
# Contaminant plot DDA
plot.FigS2a <- 
  ggplot(data = dfall.tax %>% filter(method == "DDA", sample == "HS"),
         aes(x=paste0(sample,"_",rep), y=PSMs, fill=taxonomy, label=PSMs)) +
  geom_col(position = "stack") +
  theme_bw()+
  theme(axis.text.x  = element_text(angle=90, vjust= 0.3, hjust= 1, size=8),
        legend.position = "bottom", legend.title = element_blank()) +
  xlab("Replicate")+
  facet_grid(~ng ~paste0(labID, "\n", Dataset), scales = "free")+
  scale_fill_manual(values = colors.cont) +
  theme(strip.text.x = element_text(size = 10), strip.text.y = element_text(size = 16))
plot.FigS2a

ggsave(filename=paste0(p_figures, "FigS2a.png"), 
       plot.FigS2a,
       width=16, height=6, dpi=1200)

# Figure S2b: contaminants DIA ------
# Contaminant plot DIA
plot.FigS2b <- 
  ggplot(data=dfall.tax %>% filter(method=="DIA", sample == "HS"),
         aes(x=paste0(sample,"_",rep), y=PSMs, fill=taxonomy, label=PSMs)) +
  geom_col(position = "stack") +
  theme_bw()+
  theme(axis.text.x  = element_text(angle=90, vjust= 0.3, hjust= 1, size=6),
        legend.position = "bottom", legend.title = element_blank()) +
  xlab("Replicate")+
  ylab("Precursors") +
  facet_grid(~ng ~paste0(labID, "\n", Dataset), scales = "free")+
  scale_fill_manual(values=colors.cont) +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 16))
plot.FigS2b

ggsave(filename=paste0(p_figures, "FigS2b.png"), 
       plot.FigS2b,
       width=16, height=6, dpi=1200)

# ______________________________________________________________________________
# Figure S3: Coefficients of variation -----------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾

# Define colors for the plot
colors.ng <- c("100" = "#616161",  
               "10" = "grey",  
               "1" = "#f5f5f5")

# Figure S3a: CV DDA ------
plot.FigS3a <- ggplot(
  data = dfprot.sum %>% filter(method=="DDA", sample == "HS"),
  aes(y = Int_CV, x = paste0(labID, "_", Dataset), fill = ng)) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=0, ymax=20, fill="green", alpha=0.1) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=20, ymax=30, fill="yellow", alpha=0.1) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=30, ymax=+Inf, fill="red", alpha=0.1) +
  geom_boxplot(outlier.shape = NA, position=position_dodge2(preserve='single')) +
  labs(x = "", y = "CV (%)") +
  theme_bw() +
  theme(axis.text.x  = element_text(angle=90, vjust= 0.5, hjust= 1, size=12),
        legend.position="bottom") +
  labs(fill = "Tier (ng)") +
  scale_fill_manual(values = colors.ng) +
  facet_wrap(~method, scales = "free", ncol=1) +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 16))
plot.FigS3a

ggsave(filename=paste0(p_figures, "FigS3a.png"), 
       plot.FigS3a,
       width=12, height=6, dpi=1200)

# Figure S3b: CV DIA ------
plot.FigS3b <- ggplot(
  data = dfprot.sum %>% filter(method=="DIA", sample == "HS"),
  aes(y = Int_CV, x = paste0(labID, "_", Dataset), fill = ng)) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=0, ymax=20, fill="green", alpha=0.1) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=20, ymax=30, fill="yellow", alpha=0.1) +
  annotate(geom="rect", xmin=-Inf, xmax=+Inf, ymin=30, ymax=+Inf, fill="red", alpha=0.1) +
  geom_boxplot(outlier.shape = NA, position=position_dodge2(preserve='single')) +
  labs(x = "", y = "CV (%)") +
  labs(fill = "Tier (ng)") +
  theme_bw() +
  theme(axis.text.x  = element_text(angle=90, vjust= 0.5, hjust= 1, size=12),
        legend.position="bottom") +
  scale_fill_manual(values = colors.ng) +
  facet_grid(~method, scales = "free") +
  theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 16))
plot.FigS3b

ggsave(filename=paste0(p_figures, "FigS3b.png"), 
       plot.FigS3b,
       width=12, height=6, dpi=1200)

# ______________________________________________________________________________
# Figure S4: Analyse data by MS instrument --------------------------------------------
# ‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾‾
# Tidy data
dfall.t <- dfall %>% 
  dplyr::select(-Int) %>% 
  pivot_longer(cols = c("PSMs", "Pep_count", "PG_count"),
               names_to = "Quant.level",
               values_to = "value")

# factor quant level
dfall.t$Quant.level <- factor(dfall.t$Quant.level, 
                              levels = c("PSMs", "Pep_count", "PG_count"))

# Add ng_count column
dfall.t$ng_count <- paste0(dfall.t$Quant.level, " ",dfall.t$ng, "ng")
dfall.t$ng_count <- factor(dfall.t$ng_count,
                           levels=c("PSMs 1ng", "Pep_count 1ng", "PG_count 1ng",
                                    "PSMs 10ng", "Pep_count 10ng", "PG_count 10ng",
                                    "PSMs 100ng", "Pep_count 100ng", "PG_count 100ng"))

# Prepare data for the for loop
myMethod <- unique(dfall.t$method)
myMS <- unique(dfall.t$MS_newName)
ls.plots <- list()
ls.meta <- list()
ls.quant <- list()
col.sample <- c("Ref" = "#00008B", # darkblue
                "HS" = "#FFA500") # orange


for (met in myMethod){
  for(ms in myMS) {
    # Filter data for current method and MS_newName
    temp <- dfall.t %>% filter(MS_newName == ms, method == met, DB=="Ecoli")
    
    if (nrow(temp)>0){
      # Plot data
      ls.plots[[paste(met, ms, sep = "_")]] <- ggplot(
        data = temp, 
        aes(x = paste0(labID, "_", Dataset), y = value, color = sample)) +
        geom_boxplot(position = position_dodge(0.8)) +
        geom_jitter(position = position_dodge(0.8), alpha = 0.5, size = 2) +
        theme_bw() +
        ggtitle(unique(temp$MS_newName)) +
        theme(axis.text.x = element_text(angle=90, vjust= 0.3, hjust= 1, size=12),
              legend.position = "bottom") +
        xlab("") +
        scale_color_manual(values = col.sample) +
        # facet_grid(~ng ~ Quant.level, scales = "free") +
        facet_wrap(~ng_count, scales = "free_y") +
        theme(strip.text.x = element_text(size = 12), strip.text.y = element_text(size = 16))
      
      # Extract quant data
      temp.quant <- temp %>% 
        dplyr::select(lab, file, sample, Quant.level, value) %>% 
        pivot_wider(names_from = Quant.level,
                    values_from = value)
      
      # Extract meta data
      temp.meta <- temp %>%
        filter(sample == "HS") %>% 
        dplyr::select(lab, all_of(cols.meta), -rep, -Injection.order, 
                      -Injection.order..suggested., -sample, -method) %>%
        distinct()
      if (nrow(temp.meta)>0){
        # Transpose data
        temp.meta <- t(temp.meta)
        
        # Convert to dataframe
        temp.meta <- data.frame(temp.meta)
        
        # Create column names
        colnames(temp.meta) <- paste0(temp.meta[1,], "_", temp.meta[2,])
        
        # Delete the first two rows
        temp.meta <- temp.meta[3:nrow(temp.meta),]
        
        # Add row names column
        temp.meta <- cbind(Exp = rownames(temp.meta), temp.meta)
        
        # Create folder
        path <- paste0(p_figures, met, "_",ms, "/")
        dir.create(file.path(p_figures), showWarnings=F)
        dir.create(file.path(path), showWarnings=F)
        
        # write tables
        write.table(temp.meta, sep='\t', quote=F, file=paste0(path, "metaData_", met, "_", ms, '.txt'), row.names = FALSE)
        write.table(temp.quant, sep='\t', quote=F, file=paste0(path, "quantData_", met, "_", ms, '.txt'), row.names = FALSE)
        
        # save plot
        ggsave(paste0(path, "_", met, "_", ms, '.png'),
               ls.plots[[paste(met, ms, sep = "_")]], width=6, height=6, dpi=1200)
        
        # save data in a list
        ls.meta[[paste(met, ms, sep = "_")]] <- temp.meta
        ls.quant[[paste(met, ms, sep = "_")]] <- temp.quant
      }  
      
      # Print method and MS to follow the loop
      print(paste(met, ms))
    }
  }
}


# Save main tables -----
# write.table(dfraw, sep='\t', quote=F, file=paste0(p_tables,'HarmonizedData.txt'), row.names = FALSE)
# write.table(dfsum, sep='\t', quote=F, file=paste0(p_tables,'SummarisedData.txt'), row.names = FALSE)
# write.table(dflm, sep='\t', quote=F, file=paste0(p_tables,'lm_Data.txt'), row.names = FALSE)


