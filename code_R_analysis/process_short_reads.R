library(dplyr)
library(ggplot2)
library(gridExtra)
library(tidyverse)
library(RColorBrewer)
library(ggpattern)
library(grid)
library(Cairo)
library(cowplot)
library(scales)
library(ggbreak)
library(ggnewscale)
library(patchwork)
library(tidyr)
library(stringr)
library(rdflib)
library(stringr)
library(jsonlite)

################################################################################################################################################
# working directory
setwd("~/Documents/GitHub/arg_compare/")


# OLS
# lower ontology is the preferred level, for example 
# anything within (with lower ontology) antibiotic target modifying enzyme 
# ARO:3000519 will be assigned ARO:3000519, except for 
# Erm 23S ribosomal RNA methyltransferase ARO:3000560

higher_ontology <- paste0("ARO:", c("3000557", "0000010", "3000519", "3000185", "3000381", "3000159", "3000012"))
lowest_ontology <- c(paste0("ARO:", c("3000341", "3000322", "3000345", "3004257", "3007419", "3004276", "3004275", "3000229", "3000225", "3000228",
                                      "3000128", "3000127", "3000126", "3000155", "3000151", "3000154", "3000153", "3004260", "3000078", "3000004", 
                                      "3000076", "3000075", "3007074", "3000122", "3000249", "3004467", "3004064", "3000342", "3003025", "3000221", 
                                      "3000320", "3000458", "3000333", "3007103", "3000576", "3000233", "3000869", "3000036", "3004261", "3000231", 
                                      "3000234", "3007428", "0000031", "3000560", "3004469", "3000419", "3000507", "3005086", "0000002", "3003425", 
                                      "3001208", "3000210", "3004238", "3003040", "0016002", "3003580", "3003768", "3001207", "3000492", "3007610", 
                                      "3000160", "3007429", "3000270", "3000451", "3002976", "3007425", "3004916", "3004268")))

ontologies <- c(lowest_ontology, higher_ontology)
### short read analysis 

g <- rdf_parse("data/aro.owl", format = "rdfxml")
# necessary namespaces
rdfs_ns <- "http://www.w3.org/2000/01/rdf-schema#"

# Parent-Child Relationships**
query_parents <- paste0("PREFIX rdfs: <", rdfs_ns, "> ",
                        "SELECT ?child ?parent WHERE { ?child rdfs:subClassOf ?parent }")
parent_map <- rdf_query(g, query_parents)  # DataFrame with columns "child" and "parent"

# Convert URIs to ARO:XXXX format
parent_map <- parent_map %>%
  mutate(Child_ID = str_extract(child, "ARO_[0-9]+") %>% str_replace_all("_", ":"),
         Parent_ID = str_extract(parent, "ARO_[0-9]+") %>% str_replace_all("_", ":")) %>%
  dplyr::select(Child_ID, Parent_ID) %>%
  filter(!is.na(Child_ID) & !is.na(Parent_ID))  # Remove NA values

# Preload Labels**
query_labels <- paste0("PREFIX rdfs: <", rdfs_ns, "> ",
                       "SELECT ?term ?label WHERE { ?term rdfs:label ?label }")
label_map <- rdf_query(g, query_labels)

# Convert URIs to ARO format
label_map <- label_map %>%
  mutate(Term_ID = str_extract(term, "ARO_[0-9]+") %>% str_replace_all("_", ":"),
         Term_Label = label) %>%
  dplyr::select(Term_ID, Term_Label) %>%
  filter(!is.na(Term_ID))

get_parents_fast <- function(term_id, parent_map) {
  parents <- parent_map %>% filter(Child_ID == term_id) %>% pull(Parent_ID)
  all_parents <- parents
  while (length(parents) > 0) {
    parents <- parent_map %>% filter(Child_ID %in% parents) %>% pull(Parent_ID)
    all_parents <- unique(c(all_parents, parents))
  }
  return(all_parents)
}

process_terms_fast <- function(term_list, parent_map, label_map) {
  results <- data.frame(Term_ID = character(), Term_Label = character(),
                        Parent_ID = character(), Parent_Label = character(),
                        stringsAsFactors = FALSE)
  for (term_id in term_list) {
    term_label <- label_map %>% filter(Term_ID == term_id) %>% pull(Term_Label)
    term_label <- ifelse(length(term_label) > 0, term_label, "Unknown")
    parents <- get_parents_fast(term_id, parent_map)
    for (parent_id in parents) {
      parent_label <- label_map %>% filter(Term_ID == parent_id) %>% pull(Term_Label)
      parent_label <- ifelse(length(parent_label) > 0, parent_label, "Unknown")
      results <- rbind(results, data.frame(Term_ID = term_id, Term_Label = term_label,
                                           Parent_ID = parent_id, Parent_Label = parent_label,
                                           stringsAsFactors = FALSE))
    }
  }
  return(results)
}


options(dplyr.summarise.inform = FALSE)
source("code_R_analysis/helper.R")

# Sourced gene classes 

general_size <- 6
lab_fn <- function(x) {
  x <- gsub("-", "-\n", x)
  x <- gsub(" ", "\n", x)
  x <- gsub("/", "/\n", x)
  x
}

# FORMAT PLOTS 
pal_7 <- brewer.pal(8, "Dark2")
pal_7 <- pal_7[-8]
pal_7 <- pal_7[c(1,2,3,4,6,5,7)]

pal_10_q <- pal_7[c(1,2,3,4,5,5,6,6,7,7)]
pal_10_q <- pal_7[c(5,5,6,6,7,7,3,4,2,1)]

pal_7 <- pal_7[c(5,6,7,3,4,2,1)]
#pal_10_complete <- brewer.pal(7, "Dark2")
pal_10_complete <- pal_7

# pattern for plots

pattern_density <- 0.001 
pattern_spacing <- 0.025
pattern_fill <- "black"
pattern_size <- 0.12

# all HABITATS
EN <- c("human gut", "human oral",  "human skin", 
        "human nose", "human vagina", 
        "dog gut", "cat gut", "mouse gut", 
        "pig gut", "wastewater", "marine", 
        "freshwater", "soil" )

# SOURCE FOR EACH HABITAT

SO <- c(rep("humans", 5), rep("mammals", 4),  
        "wastewater", "marine", "freshwater", "soil")

names(SO) <- EN

# tools compared in the paper 

basic_tools <- c(
  "RGI-DIAMOND", "ABRicate-CARD","AMRFinderPlus", "ABRicate-NCBI",
  "ResFinder", "ABRicate-ResFinder", 
  "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG" )

basic_tools <- c(
  "RGI-DIAMOND", "ABRicate-CARD","AMRFinderPlus", "ABRicate-NCBI",
  "ResFinder", "ABRicate-ResFinder",
  "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG")

# all tool levels
tools_levels <- c(
  "RGI-DIAMOND", "ABRicate-CARD","AMRFinderPlus", "ABRicate-NCBI",
  "ResFinder", "ABRicate-ResFinder", "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG",
  "DeepARG70","DeepARG80","DeepARG90",
  "RGI-DIAMOND70","RGI-DIAMOND80","RGI-DIAMOND90",
  "DeepARG-aa", "RGI-BLAST", "RGI-DIAMOND-aa", "fARGene-aa", "AMRFinderPlus-nt")

# tag reference genes 

tag_to_tool <- c(
  "resfinder"          = "ResFinder",
  "abricate-resfinder" = "ABRicate-ResFinder",
  "abricate-argannot"  = "ABRicate-ARGANNOT",
  "abricate-megares"   = "ABRicate-MEGARes",
  "abricate-card"      = "ABRicate-CARD",
  "abricate-ncbi"      = "ABRicate-NCBI",
  "deeparg"            = "DeepARG",
  "rgi-card"           = "RGI-DIAMOND",
  "amrfinderplus"      = "AMRFinderPlus",
  "fargene" = "fARGene"
)


tool_map <- c(
  "abricate-argannot" = "ABRicate-ARGANNOT" ,
  "abricate-card"      = "ABRicate-CARD",
  "abricate-megares"   = "ABRicate-MEGARes",
  "abricate-ncbi"      =  "ABRicate-NCBI",
  "abricate-resfinder" = "ABRicate-ResFinder",
  "amrfinderplus"      = "AMRFinderPlus",
  "deeparg"            = "DeepARG",
  "resfinder"          = "ResFinder",
  "rgi-card"        = "RGI-DIAMOND",
  "fargene" = "fARGene"
)

tool_map_all <- c(
  "abricate.argannot.norm"  = "ABRicate-ARGANNOT",
  "abricate.card.norm"      = "ABRicate-CARD",
  "abricate.megares.norm"   = "ABRicate-MEGARes",
  "abricate.ncbi.norm"      = "ABRicate-NCBI",
  "abricate.resfinder.norm" = "ABRicate-ResFinder",
  "deeparg.norm"            = "DeepARG",
  "resfinder.norm"          = "ResFinder",
  "rgi.diamond"             = "RGI-DIAMOND",
  "fargene"                 = "fARGene",
  "amrfinder.norm.prot"     = "AMRFinderPlus",
  "amrfinder.norm"          = "AMRFinderPlus (nt)",
  "deeparg.norm.prot"       = "DeepARG (aa)",
  "rgi.diamond.prot"        = "RGI-DIAMOND (aa)",
  "rgi.blast"               = "RGI-BLAST",
  "fargene.prot"            = "fARGene (aa)",
  # unions
  "union_rgi"               = "RGI (all setups)",
  "union_abricate_all"      = "ABRicate (all 5 databases)",
  "union_abricate_noMEGA"   = "ABRicate (excl. MEGARes)"
)


# add the name of each tool to the color palet 
names(pal_10_q) <- basic_tools

# repeat the color for the different thresholds in deeparg and rgi

da <- rep(pal_10_q["DeepARG"],3)
names(da) <- c("DeepARG70","DeepARG80","DeepARG90")
rgi <- rep(pal_10_q["RGI-DIAMOND"],3)
names(rgi) <- c("RGI-DIAMOND70","RGI-DIAMOND80","RGI-DIAMOND90")
other <- c(pal_10_q["DeepARG"], pal_10_q["RGI-DIAMOND"],
           pal_10_q["RGI-DIAMOND"],pal_10_q["fARGene"],pal_10_q["AMRFinderPlus"])
names(other) <- c("DeepARG-aa", "RGI-BLAST", 
                  "RGI-DIAMOND-aa", "fARGene-aa","AMRFinderPlus-nt")

pal_10_q <- c(pal_10_q, da, rgi, other)
rm(da, rgi, other)

# The name of eaach pipeline in the plots
tools_labels <- c(
  "RGI", "ABRicate-\nCARD", "AMRFinder-\nPlus", "ABRicate-\nNCBI",
  "ResFinder", "ABRicate-\nResFinder",
  "ABRicate-\nARGANNOT", "ABRicate-\nMEGARes", "fARGene", "DeepARG", 
  "DeepARG-70%","DeepARG-80%","DeepARG-90%","RGI-70%","RGI-80%","RGI-90%",
  "DeepARG-aa", "RGI/nBLAST", "RGI-aa", "fARGene-aa", "AMRFinder-\nPlus-nt")

names(tools_labels) <- tools_levels

# add factor for ordering the tools within plots 

tools_labels_factor <- c(
  "RGI", "ABRicate-\nCARD", "AMRFinder-\nPlus", "ABRicate-\nNCBI",
  "ResFinder", "ABRicate-\nResFinder",
  "ABRicate-\nARGANNOT", "ABRicate-\nMEGARes", "fARGene" , "DeepARG", 
  "DeepARG-70%","DeepARG-80%","DeepARG-90%",
  "RGI-70%","RGI-80%","RGI-90%",
  "DeepARG-aa", "RGI/nBLAST", "RGI-aa", "fARGene-aa", "AMRFinder-\nPlus-nt")

# one space for DeepARG
# two spaces for fARGene

tools_db <- c(  "CARD", "CARD","NCBI","NCBI", 
                "ResFinder","ResFinder","   ", "    ", "  ", " ",
                " "," "," ", "CARD","CARD","CARD",
                " ", "CARD", "CARD", "  ", "NCBI")

# 
# two spaces for fARGene, one space for DeepARG
tools_db_factor <- c("CARD", "NCBI", "ResFinder", "   ", "    ",
                     "  ", " ")

tools_texture <- c("ABRicate-CARD", "ABRicate-NCBI", "ABRicate-ResFinder")

shape_tools <- rep(21, length(tools_labels[tools_levels %in% basic_tools]))
shape_tools[tools_levels[tools_levels %in% basic_tools] %in% tools_texture] <- 24


##


################################################################################################

# vector to encode the texture of the bars - 
# striped for abricate with card, ncbi, and resfinder

tools_texture_code <- rep("none", length(tools_labels))
tools_texture_code[tools_levels %in% tools_texture] <- "stripe"

tool_lv <- c("RGI", "ABRicate-CARD", "AMRFinderPlus", "ABRicate-NCBI", "ResFinder",
             "ABRicate-ResFinder", "ABRicate-ARGANNOT", "ABRicate-MEGARes", "fARGene", "DeepARG")  # your order
pal_tool <- setNames(pal_10_q[seq_along(tool_lv)], tool_lv)
names(pal_tool) <- gsub("^(ABRicate|AMRFinder)-", "\\1-\n", names(pal_tool))
names(pal_tool)[names(pal_tool) == "AMRFinderPlus"] <- "AMRFinder-\nPlus"


# base format for the plots 

theme1 <- theme_minimal() +
  theme(
    legend.position = "none",
    text = element_text(size = general_size, color = "black"),
    title = element_text(size = general_size + 2, face = "bold"),
    axis.title = element_text(size = general_size , face = "bold"),
    strip.text = element_text(size = general_size, angle = 0),
    panel.background = element_blank(),
    axis.text.x = element_text(size = general_size, angle = 90,
                               vjust = 0.5, hjust = 1),
    axis.text.y = element_text(size = general_size),
    panel.border = element_rect(color =  "black"),
    plot.margin = margin(0, 0, 0, 0, unit = "pt"),
    legend.box.margin = margin(0, 0, 0, 0, unit = "pt"),
    legend.margin = margin(0, 0, 0, 0, unit = "pt"),
    panel.spacing = unit(0, "pt"),
    legend.text = element_text(size = general_size),
    panel.grid.minor.y = element_blank(),
    legend.spacing.y = unit(0, "cm"),
    legend.spacing.x = unit(0.1, "cm"),
    legend.key.height = unit(0.35, "cm"),
    legend.key.width  = unit(0.35, "cm"),
    legend.box.spacing = unit(0.1, "cm"))



################################################################################
################################################################################
## DATASETS 
unigenes_per_habitat <-  read.delim("data/abundances/args_by_habitat.tsv")

# gene classes 

ARO <- read.csv("code_R_analysis/output_abundance_diversity_resistome/conversion_ARO_parent_new_level.csv")

# results per individual tool 

#lst0 <- readRDS("code_R_analysis/output_abundance_diversity_resistome/results_tools_all_GMGC.rds")
lst <- readRDS("code_R_analysis/output_abundance_diversity_resistome/results_tools.rds")
lst <- lst[c(1,4,6,9,10,11,12,13,14,15)]

# metagenomes' metadata
metadata1 <- read.delim("data/metadata_GMGC10.sample.meta.tsv")
metadata <- read.delim("data/metadata_GMGC10.sample.meta.tsv")
metadata <- metadata %>% filter(!habitat %in% c("amplicon", "isolate", "built-environment"))

# metadata0 will be merged with abundance 
metadata0 <- metadata %>% dplyr::select(sample_id, habitat) %>% rename(sample = sample_id)

abundance <- readRDS("code_R_analysis/output_abundance_diversity_resistome/abundance_diversity.rds")
#abundance <- abundance %>% filter(tool %in% basic_tools)

# convert MFS to efflux pump
abundance <- abundance %>% mutate(gene = ifelse(gene == "MFS efflux pump", "efflux pump", gene),
                                  new_level = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level))
abundance <- abundance %>% group_by(sample, gene, aggregation, tool, new_level) %>% 
  summarise(richness = sum(richness), abundance = sum(abundance), richness_no_rarified = sum(richness_no_rarified))

metadata0 <- metadata0 %>% left_join(abundance, by = "sample")

# we add one class to avoid NA values and to be able to "complete" for all classes later
# we add one tool to avoid NA values and to be able to "complete" for all tools later

metadata0$gene[is.na(metadata0$gene)] <- "efflux pump"
metadata0$tool[is.na(metadata0$tool)] <- "DeepARG"
metadata0$abundance[is.na(metadata0$abundance)] <- 0
metadata0$richness[is.na(metadata0$richness)] <- 0
metadata0$richness_no_rarified[is.na(metadata0$richness_no_rarified)] <- 0


abundance <- metadata0 %>%
  mutate(habitat = factor(habitat, levels = EN),
         tool = factor(tool, levels = tools_levels)) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor)) 


# total abundance per sample

abundance_tool_sample <- abundance %>% 
  ungroup() %>%
  group_by(tool, sample, habitat) %>%  
  summarise(abundance = sum(abundance), richness = sum(richness)) %>% 
  ungroup() %>% 
  complete(sample, tool) %>% # complete all samples for all tools with NAs
  left_join(abundance %>% dplyr::select(sample, habitat) %>% 
              distinct(), by = "sample") %>% 
  mutate(habitat  = coalesce(habitat.x, habitat.y)) %>%
  dplyr::select(-habitat.x, -habitat.y) %>% 
  mutate(abundance = replace_na(abundance, 0)) %>%  
  mutate(richness = replace_na(richness, 0)) %>% 
  arrange(tool, sample) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor))

# abundance per sample and gene class

abundance_class <- abundance %>% 
  ungroup() %>% 
  dplyr::select(-c(richness_no_rarified)) %>%
  mutate(gene = factor(gene), sample = factor(sample), 
         tool = factor(tool, levels = tools_levels)) %>%
  complete( sample, gene, tool, 
            fill = list(abundance = 0,  richness = 0)) %>% 
  mutate(gene = as.character(gene),
         habitat = metadata$habitat[match(sample, metadata$sample_id)])  %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor))

## CORE RESISTOME 

core <- readRDS(file = "code_R_analysis/output_abundance_diversity_resistome/core_resistome.rds") %>% 
  mutate(new_level = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level)) %>% 
  filter(tool %in% basic_tools) %>% 
  filter(habitat %in% EN) %>% 
  mutate(habitat = factor(habitat, levels = EN), 
         tool = factor(tool, levels =  tools_levels)) %>% 
  mutate(tool = factor(tool, levels = tools_levels)) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor))


pan <- readRDS(file = "code_R_analysis/output_abundance_diversity_resistome/pan_resistome.rds") %>% 
  mutate(new_level = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level)) %>% 
  filter(tool %in% basic_tools) %>% 
  filter(habitat %in% EN) %>% 
  mutate(habitat = factor(habitat, levels = EN), 
         tool = factor(tool, levels =  tools_levels)) %>% 
  mutate(tool = factor(tool, levels = tools_levels)) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor))

## unigenes identified by tool

unigenes <- tibble(readRDS(file = "code_R_analysis/output_abundance_diversity_resistome/unigenes_per_tool.rds")) %>% 
  # convert MFS to efflux pump
  mutate(gene_class = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level)) %>%  
  mutate(tool = factor(tool, levels = tools_levels)) %>%
  mutate(tools_labels = factor(tools_labels[tool], levels = tools_labels_factor),
         texture = ifelse(tool %in% tools_texture, "yes", "no"),
         tools_db = factor(tools_db[tool], levels = tools_db_factor)) %>% 
  filter(tool %in% basic_tools)

## database_clusters
db_cluster <- read.delim("db_cluster/nested_with_coverage_out/nested_cluster_membership.tsv") 


db_cluster <- db_cluster %>% mutate(tool = sapply(strsplit(protein_id, split = "@@@"), function(x) x[1]),
                                    gene = sapply(strsplit(protein_id, split = "@@@"), function(x) x[2])) %>% 
  mutate(tool = factor(tool_map[tool], levels = basic_tools)) 


db_cluster <- db_cluster %>% mutate(tool = sapply(strsplit(protein_id, split = "@@@"), function(x) x[1]),
                                    gene = sapply(strsplit(protein_id, split = "@@@"), function(x) x[2]))

norm_prime <- function(x) {
  x <- gsub("###", "'", x, fixed = TRUE)
  x <- gsub("\u2019", "'", x, fixed = TRUE)
  x <- gsub("\u2032", "'", x, fixed = TRUE)
  trimws(x)
}

db_cluster <- db_cluster %>%
  mutate(gene_revised = ifelse(tool %in% "rgi-card", 
                               as.numeric(sub(".*\\|ID:([0-9]+)\\|.*", "\\1", gene)),
                               NA))

db_cluster <- db_cluster %>%
  mutate(gene_revised = ifelse(tool %in% c("abricate-argannot", "abricate-card","abricate-ncbi", "abricate-megares","abricate-resfinder"), 
                               sapply(strsplit(gene, split = "~~~", fixed = TRUE), `[`, 2),gene_revised)) %>%
  mutate(gene_revised = case_when(
    tool == "abricate-argannot"  ~ sub("\\([^)]*\\)", "", gene_revised),
    tool == "abricate-resfinder" ~ sub("_[0-9]+$", "", gene_revised),
    TRUE ~ gene_revised
  ))

extract_resfinder_accession <- function(x) {
  refseq_style <- str_extract(x, "[A-Z]{1,4}_[0-9A-Za-z.]+$")
  ifelse(!is.na(refseq_style), refseq_style, sub(".*_", "", x))
}

db_cluster <- db_cluster %>%
  mutate(gene = trimws(gene)) %>%
  mutate(gene_revised = ifelse(tool %in% c("resfinder"), extract_resfinder_accession(gene), gene_revised)) %>%
  mutate(gene_revised = ifelse(tool == "resfinder" & grepl("^fosA", gene), sub("_.*", "", gene), gene_revised)) %>% 
  mutate(gene_revised = ifelse(tool %in% c("resfinder") & gene_revised == "Y15705", "1_Y15705", gene_revised)) %>%
  mutate(gene_revised = ifelse(tool %in% c("resfinder") & gene_revised == "Y15704", "1_Y15704", gene_revised))

db_cluster <- db_cluster %>%
  mutate(gene_revised = ifelse(tool %in% c("resfinder"), trimws(extract_resfinder_accession(gene)), gene_revised))

db_cluster$gene_revised[db_cluster$tool == "resfinder" & db_cluster$gene_revised == "Y15704"] <- "1_Y15704"
db_cluster$gene_revised[db_cluster$tool == "resfinder" & db_cluster$gene_revised == "Y15705"] <- "1_Y15705"

db_cluster <- db_cluster %>%
  mutate(gene_revised = ifelse(tool %in% "amrfinderplus", 
                               sapply(strsplit(gene, split = "|", fixed = TRUE), function(x) x[2]),
                               gene_revised))

db_cluster <- db_cluster %>%
  mutate(gene_revised = ifelse(tool %in% "deeparg", gene, gene_revised))

db_cluster <- db_cluster %>% mutate(gene_revised = ifelse(tool %in% "fargene", norm_prime(gene), gene_revised))

db_cluster$tool <- as.vector(tag_to_tool[db_cluster$tool])


#unigenes <- unigenes %>% filter(tool %in% c("DeepARG", "RGI-DIAMOND", "ResFinder","fARGene"))
#abundance_class <- abundance_class %>% filter(tool %in% c("DeepARG", "RGI-DIAMOND", "ResFinder","fARGene"))
#abundance_tool_sample <- abundance_tool_sample %>% filter(tool %in% c("DeepARG", "RGI-DIAMOND", "ResFinder","fARGene"))



#######

################################################################################################
# 0. RGI table
################################################################################################
rgi <- read.delim("short_reads/results/rgi_all.tsv")

count_diff <- function(s){
  if (is.na(s) || s == "") return(NA_real_)
  x   <- strsplit(s, "; ", fixed = TRUE)[[1]]
  x   <- x[!grepl("<->", x, fixed = TRUE)]                 # indel entries left out
  ref <- substr(x, 1, 1); alt <- toupper(substring(x, nchar(x)))
  sum(grepl("^[ACGT]$", ref) & grepl("^[ACGT]$", alt) & ref != alt)   # base differs from reference
}

rgi_n_diff   <- vapply(rgi$SNPs, count_diff, numeric(1), USE.NAMES = FALSE)
rgi_identity <- 160 * (1 - rgi_n_diff / rgi$Length.Coverage..bp.)

rgi$identity <- rgi_identity

rgi <- rgi[, -25]
rgi$original_name <- rgi$sample
rgi$sample <- metadata1$sample_id[match(rgi$original_name, metadata1$original_name)]
rgi$ARO.Accession <- paste0("ARO:", rgi$ARO.Accession)



################################################################################################
# 1. card.json: model order + AMR Gene Family flag
################################################################################################
card <- fromJSON("check_missing_annot/card.json", simplifyVector = FALSE)
card <- card[!grepl("^_", names(card))]

card_tbl <- tibble(
  pos = seq_along(card),
  ARO = paste0("ARO:", vapply(card, function(x) x$ARO_accession, "")),
  has_family = vapply(card, function(x)
    any(vapply(x$ARO_category, function(k) identical(k$category_aro_class_name, "AMR Gene Family"), logical(1))),
    logical(1)))

card_first <- card_tbl %>% filter(has_family) %>% group_by(ARO) %>%
  summarise(card_pos = min(pos), .groups = "drop")

pick_aro_card <- function(tbl) tbl %>%
  left_join(card_first, by = "ARO") %>%
  group_by(gene) %>%
  arrange(is.na(card_pos), card_pos, desc(n_entries), ARO, .by_group = TRUE) %>%
  summarise(ARO = first(ARO), n_candidates = n(), n_in_card = sum(!is.na(card_pos)), .groups = "drop")

################################################################################################
# 2. DeepARG: gene table (merged.quant), depth from mapping.ARG, ARO from lst then the mapping
################################################################################################

deep <- read.delim("short_reads/results/deeparg_all.tsv")          # merged.quant: used for gene lengths and the gene list
deep$original_name <- deep$sample
deep$sample <- metadata1$sample_id[match(deep$original_name, metadata1$original_name)]

# NEW: depth from mapping.ARG = aligned amino acids / gene length (amino acids)
deeparg_map <- read.delim("short_reads/results/deeparg_map_all.tsv")

deeparg_len <- deep %>% distinct(gene, gene_length_aa)
deep %>% group_by(gene) %>% summarise(n = n_distinct(gene_length_aa)) %>% filter(n > 1)   # should be empty

deeparg_map <- deeparg_map %>% left_join(deeparg_len, by = "gene") %>%
  mutate(depth = aligned_aa / gene_length_aa)

deeparg_map$original_name <- deeparg_map$sample
deeparg_map$sample <- metadata1$sample_id[match(deeparg_map$original_name, metadata1$original_name)]
sum(is.na(deeparg_map$depth))      # genes without a length
sum(is.na(deeparg_map$sample))     # folder names not found in metadata1

m <- bind_rows(read_tsv("short_reads/results/deeparg_ARO_mapping.tsv", show_col_types = FALSE) %>%
                 mutate(ARO = paste0("ARO:", ARO), gene = toupper(sub(".*\\|", "", `Original ID`))),
               read_tsv("short_reads/results/deeparg_curation.tsv", show_col_types = FALSE) %>%
                 mutate(ARO = paste0("ARO:", ARO), gene = toupper(sub(".*\\|", "", `Original ID`))))

lst_map <- lst$deeparg.norm %>%
  distinct(best.hit, ARO) %>%
  mutate(gene = toupper(sub(".*\\|", "", best.hit))) %>%
  filter(!is.na(ARO)) %>%
  count(gene, ARO, name = "n_entries")

m_map <- m %>% filter(!is.na(ARO)) %>% count(gene, ARO, name = "n_entries")

from_lst <- pick_aro_card(lst_map) %>% mutate(aro_source = "lst$deeparg.norm")
from_m   <- pick_aro_card(m_map) %>% filter(!gene %in% from_lst$gene) %>%
  mutate(aro_source = "deeparg_ARO_mapping")

gene_aro  <- bind_rows(from_lst, from_m)
deep.norm <- deep %>% left_join(gene_aro, by = "gene")
sum(is.na(deep.norm$ARO))                                  # MVAT, TETU expected (1,728 rows)

################################################################################################
# 3. Ontology (aro.owl), ancestor lookup, and the ARO2 helper
################################################################################################

g <- rdf_parse("data/aro.owl", format = "rdfxml")

parent_map <- rdf_query(g, "PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#> SELECT ?child ?parent WHERE { ?child rdfs:subClassOf ?parent }") %>%
  mutate(Child_ID  = str_extract(child,  "ARO_[0-9]+") %>% str_replace_all("_", ":"),
         Parent_ID = str_extract(parent, "ARO_[0-9]+") %>% str_replace_all("_", ":")) %>%
  dplyr::select(Child_ID, Parent_ID) %>%
  filter(!is.na(Child_ID) & !is.na(Parent_ID)) %>% distinct()

label_map <- rdf_query(g, "PREFIX rdfs: <http://www.w3.org/2000/01/rdf-schema#> SELECT ?term ?label WHERE { ?term rdfs:label ?label }") %>%
  mutate(Term_ID = str_extract(term, "ARO_[0-9]+") %>% str_replace_all("_", ":"), Label = label) %>%
  dplyr::select(Term_ID, Label) %>% filter(!is.na(Term_ID)) %>% distinct(Term_ID, .keep_all = TRUE)

ancestors_dist <- function(term, parent_map){
  frontier <- term; seen <- term
  out <- tibble(Parent_ID = character(), dist = integer()); d <- 0
  while(length(frontier) > 0){
    d <- d + 1
    nxt <- parent_map %>% filter(Child_ID %in% frontier) %>% pull(Parent_ID) %>% unique() %>% setdiff(seen)
    if(length(nxt) == 0) break
    out <- bind_rows(out, tibble(Parent_ID = nxt, dist = d)); seen <- c(seen, nxt); frontier <- nxt
  }
  out
}

add_to_ARO2 <- function(aros, ARO2, ARO, parent_map, label_map){
  aros <- unique(aros)
  aros <- aros[!is.na(aros) & aros != "ARO:NA"]
  todo <- setdiff(aros, c(ARO$Term_ID, ARO2$Term_ID))
  if(length(todo) == 0){ message("nothing new"); return(ARO2) }
  nearest <- bind_rows(lapply(todo, function(a) ancestors_dist(a, parent_map) %>% mutate(Term_ID = a))) %>%
    filter(Parent_ID %in% unique(ARO$Parent_ID)) %>%
    group_by(Term_ID) %>% filter(dist == min(dist)) %>% ungroup()
  rows <- nearest %>% arrange(Term_ID, Parent_ID) %>% group_by(Term_ID) %>% slice(1) %>% ungroup() %>%
    left_join(label_map %>% rename(Term_Label = Label), by = "Term_ID") %>%
    left_join(label_map %>% rename(Parent_ID = Term_ID, Parent_Label = Label), by = "Parent_ID") %>%
    dplyr::select(Term_ID, Term_Label, Parent_ID, Parent_Label)
  rows$new_level <- ARO$new_level[match(rows$Parent_ID, ARO$Parent_ID)]
  for (cn in setdiff(names(ARO), names(rows))) rows[[cn]] <- rep(ARO[[cn]][NA_integer_], nrow(rows))
  rows <- rows[, names(ARO)]
  ties <- nearest %>% count(Term_ID) %>% filter(n > 1) %>% pull(Term_ID)
  message(length(todo), " new AROs; ", nrow(rows), " got a parent; no parent: ",
          paste(setdiff(todo, rows$Term_ID), collapse = ", "),
          "; tied parents (first kept): ", paste(ties, collapse = ", "))
  bind_rows(ARO2, rows)
}

################################################################################################
# 4. Update ARO2, one tool at a time (ARO2 only; ARO is never touched)
################################################################################################
ARO2 <- ARO[0, ]        # start empty with the same columns as ARO; run this line once

ARO2 <- add_to_ARO2(deep.norm$ARO,     ARO2, ARO, parent_map, label_map)   # DeepARG
ARO2 <- add_to_ARO2(rgi$ARO.Accession, ARO2, ARO, parent_map, label_map)   # RGI

################################################################################################
# 5. ResFinder: ARO from lst, then argNorm, then manual lists, then card.json
################################################################################################
resfinder <- read.delim("~/Documents/GitHub/arg_compare/short_reads/results/resfinder_all.tsv")
resfinder$original_name <- resfinder$sample
resfinder$sample <- metadata1$sample_id[match(resfinder$original_name, metadata1$original_name)]

dim(resfinder)
resfinder <- resfinder %>% filter(identity >=80, coverage >= 60) # mathcing the output ResFinder_results_tab.txt.gz which filters by coverage and identity

sum(resfinder$depth)
sum(resfinder$depth[resfinder$identity>=80 & resfinder$coverage >= 60])

res_key <- function(x) sub("^(.*?)_[0-9]+_(.+)$", "\\1_\\2", x)   # gene_N_accession -> gene_accession

lst_res <- lst$resfinder.norm %>%
  mutate(key = paste0(gene, "_", Accession.no.)) %>%
  filter(!is.na(ARO), ARO != "") %>%
  distinct(key, ARO)
lst_res %>% count(key) %>% filter(n > 1)        # should be empty

resfinder$key        <- res_key(resfinder$template)
resfinder$ARO        <- lst_res$ARO[match(resfinder$key, lst_res$key)]
resfinder$aro_source <- ifelse(!is.na(resfinder$ARO), "lst$resfinder.norm", NA)

rf_map <- bind_rows(
  read_tsv("short_reads/results/resfinder_curation.tsv",    show_col_types = FALSE) %>% mutate(ARO = paste0("ARO:", ARO)),
  read_tsv("short_reads/results/resfinder_ARO_mapping.tsv", show_col_types = FALSE) %>% mutate(ARO = paste0("ARO:", ARO))) %>%
  filter(!is.na(ARO), ARO != "ARO:NA")
rf_map <- rf_map %>% distinct(`Original ID`, .keep_all = TRUE)    # curation comes first, so it wins

miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- rf_map$ARO[match(resfinder$template[miss], rf_map$`Original ID`)]
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "argNorm"

colistin <- cbind(c("mcr-3.38", "mcr-3.36", "mcr-8.2", "mcr-3.33", "mcr-10.2"),
                  c("ARO:3007251", "ARO:3007257", "ARO:3007229", "ARO:3007248", "ARO:3007277"))
colistin_abricate <- cbind(c("mcr-3.38_1", "mcr-8.2_1", "mcr-3.33_1", "mcr-10.2", "mcr-3.27_1", "mcr-9.1_1", "mcr-9.3_1", "mcr-9_1"),
                           c("ARO:3007251", "ARO:3007229", "ARO:3007248", "ARO:3007277", "ARO:3007253", "ARO:3004684", "ARO:3004684", "ARO:3004684"))
col_map <- tibble(base = c(colistin[, 1], colistin_abricate[, 1]),
                  ARO  = c(colistin[, 2], colistin_abricate[, 2])) %>% distinct()

t_base  <- sub("^(.*?)_[0-9]+_.+$", "\\1", resfinder$template)
t_base1 <- sub("^(.*?_[0-9]+)_.+$",  "\\1", resfinder$template)
miss <- is.na(resfinder$ARO)
a <- col_map$ARO[match(t_base[miss],  col_map$base)]
b <- col_map$ARO[match(t_base1[miss], col_map$base)]
resfinder$ARO[miss] <- ifelse(!is.na(a), a, b)
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "manual colistin list"

mcr_card <- c("mcr-1.15" = "ARO:3007279", "mcr-1.26" = "ARO:3007280", "mcr-10.3" = "ARO:3007275",
              "mcr-3.35" = "ARO:3007267", "mcr-1.24" = "ARO:3007243", "mcr-4.7"  = "ARO:3007533",
              "mcr-5.4"  = "ARO:3007281")
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- unname(mcr_card[t_base[miss]])
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "card.json by name"

mcr_stand_in <- c("mcr-3.30" = "ARO:3007272", "mcr-3.42" = "ARO:3005221", "mcr-8.5" = "ARO:3007228")
miss <- is.na(resfinder$ARO)
resfinder$ARO[miss] <- unname(mcr_stand_in[t_base[miss]])
resfinder$aro_source[miss & !is.na(resfinder$ARO)] <- "card.json stand-in (neighbouring variant)"

sum(is.na(resfinder$ARO))                        # expect 0
table(resfinder$aro_source, useNA = "ifany")

resfinder.norm <- resfinder
ARO2 <- add_to_ARO2(resfinder.norm$ARO, ARO2, ARO, parent_map, label_map)   # ResFinder

# manual parent (user decision): EstDL136_1_JN242251, ARO:3000557, class phenicol -> parent ARO:3000270
manual_row <- tibble(
  Term_ID      = "ARO:3000557",
  Term_Label   = label_map$Label[match("ARO:3000557", label_map$Term_ID)],
  Parent_ID    = "ARO:3000270",
  Parent_Label = ARO$Parent_Label[match("ARO:3000270", ARO$Parent_ID)],
  new_level    = ARO$new_level[match("ARO:3000270", ARO$Parent_ID)])
for (cn in setdiff(names(ARO), names(manual_row))) manual_row[[cn]] <- rep(ARO[[cn]][NA_integer_], 1)
manual_row <- manual_row[, names(ARO)]
if (!"ARO:3000557" %in% c(ARO$Term_ID, ARO2$Term_ID)) ARO2 <- bind_rows(ARO2, manual_row)

################################################################################################
# 6. Final check, then merge
################################################################################################

all_aro <- unique(c(deep.norm$ARO, rgi$ARO.Accession, resfinder.norm$ARO))
all_aro <- all_aro[!is.na(all_aro) & all_aro != "ARO:NA"]
setdiff(all_aro, c(ARO$Term_ID, ARO2$Term_ID))     # should be character(0)

ARO_all <- bind_rows(ARO, ARO2) %>% distinct()
ARO_all %>% count(Term_ID) %>% filter(n > 1)       # only marA (ARO:3000263) expected
sum(ARO2$Term_ID %in% ARO$Term_ID)                 # should be 0
setdiff(ARO2$Parent_ID, ARO$Parent_ID)             # should be character(0)

################################################################################################
# 7. Parent ARO per tool (the term-level ARO is kept in ARO_term / ARO.Accession)
################################################################################################

rgi.norm <- rgi
rgi.norm$ARO <- ARO_all$Parent_ID[match(rgi.norm$ARO.Accession, ARO_all$Term_ID)]
sum(is.na(rgi.norm$ARO))

deep.norm$ARO_term <- deep.norm$ARO
deep.norm$ARO      <- ARO_all$Parent_ID[match(deep.norm$ARO_term, ARO_all$Term_ID)]
sum(is.na(deep.norm$ARO))

resfinder.norm$ARO_term <- resfinder.norm$ARO
resfinder.norm$ARO      <- ARO_all$Parent_ID[match(resfinder.norm$ARO_term, ARO_all$Term_ID)]
sum(is.na(resfinder.norm$ARO))

################################################################################################
# 8. new_level (your vector, unchanged)
################################################################################################
new_level <- c("MCR phosphoethanolamine transferase", "mcr",
               "chloramphenicol phosphotransferase", "cpt",
               "ciprofloxacin phosphotransferase", "crpP",
               "viomycin phosphotransferase", "vph",
               "major facilitator superfamily (MFS) antibiotic efflux pump", "MFS efflux pump",
               "class C beta-lactamase", "class C beta-lactamase",
               "aminoglycoside bifunctional resistance protein", "bifunctional aminoglycoside",
               "streptothricin acetyltransferase (SAT)", "sat",
               "AAC(2')", "aac",
               "AAC(6')", "aac",
               "AAC(3)", "aac",
               "APH(3')", "aph",
               "APH(6)" , "aph",
               "class A beta-lactamase", "class A beta-lactamase",
               "macrolide phosphotransferase (MPH)", "mph",
               "class B (metallo-) beta-lactamase", "class B beta-lactamase",
               "class D beta-lactamase", "class D beta-lactamase",
               "quinolone resistance protein (qnr)", "qnr",
               "Erm 23S ribosomal RNA methyltransferase", "erm",
               "APH(2'')", "aph",
               "tetracycline inactivation enzyme", "tet enzyme",
               "tetracycline-resistant ribosomal protection protein", "tet RPG",
               "gene(s) or protein(s) associated with a glycopeptide resistance cluster", "van",
               "protein(s) and two-component regulatory system modulating antibiotic efflux", "efflux pump",
               "fosfomycin inactivation enzyme", "fos",
               "antibiotic resistant dihydrofolate reductase", "dfr",
               "rifampin-resistant RNA polymerase-binding protein", "rifampin Rbp",
               "antibiotic resistant gene variant or mutant", "variant or mutant",
               "gene involved in antibiotic sequestration", "antibiotic sequestration",
               "gene modulating beta-lactam resistance", "beta-lactam modulation resistance",
               "rifampin inactivation enzyme", "rifampin inactivation enzyme",
               "nitroimidazole reductase", "nim",
               "cpa acetyltransferase", "cpa",
               "protein(s) conferring resistance via host-dependent nutrient acquisition", "host-dependent nutrient acquisition",
               "protein modulating permeability to antibiotic", "permeability modulation",
               "chloramphenicol acetyltransferase (CAT)", "cat",
               "streptogramin inactivation enzyme", "vat",
               "gene altering cell wall charge", "cell wall charge",
               "ANT(2'')", "ant",
               "ANT(9)", "ant",
               "ANT(4')", "ant",
               "APH(3'')", "aph",
               "lincosamide nucleotidyltransferase (LNU)", "lnu",
               "ANT(3'')", "ant",
               "gene involved in self-resistance to antibiotic", "self-resistance",
               "ANT(6)", "ant",
               "APH(9)", "aph",
               "APH(7'')", "aph",
               "sulfonamide resistant sul", "sul",
               "ABC-F ATP-binding cassette ribosomal protection protein", "abcF",
               "macrolide glycosyltransferase", "mgt",
               "macrolide esterase", "mel",
               "fusidic acid inactivation enzyme", "fai",
               "Bah amidohydrolase", "bah",
               "Target protecting FusB-type protein conferring resistance to Fusidic acid", "fusB-type",
               "APH(4)", "aph",
               "gene conferring resistance via absence", "resistance by absence",
               "glycopeptide resistance gene cluster", "van",
               "beta-lactam resistant penicillin-binding proteins", "PBP",
               "Edeine acetyltransferase", "edeQ",
               "rifamycin-resistant beta-subunit of RNA polymerase (rpoB)", "rpoB",
               "efflux pump complex or subunit conferring antibiotic resistance", "efflux pump",
               "protein(s) conferring antibiotic resistance via molecular bypass", "molecular bypass",
               "antibiotic target modifying enzyme", "target-modifying enzyme",
               "antibiotic inactivation enzyme", "antibiotic inactivation enzyme",
               "capreomycin phosphotransferase", "cph")

odd_vals  <- new_level[seq(1, length(new_level), by = 2)]
even_vals <- new_level[seq(2, length(new_level), by = 2)]
new_level_df <- data.frame(old = odd_vals, new = even_vals)
rm(new_level, even_vals, odd_vals)

ARO_all <- ARO_all %>% mutate(new_level = new_level_df$new[match(Parent_Label, new_level_df$old)])

################################################################################################
# 9. NEW: DeepARG per-sample table with the depth from mapping.ARG and the parent ARO
################################################################################################
deep_aro_map <- deep.norm %>% distinct(gene, ARO, ARO_term)       # ARO here is the parent (section 7)
deep.norm2   <- deeparg_map %>% left_join(deep_aro_map, by = "gene")

nrow(deep.norm2)
sum(is.na(deep.norm2$depth))      # genes without a length
sum(is.na(deep.norm2$ARO))        # genes without an ARO (MVAT and TETU should now have one if you assigned it)
sum(is.na(deep.norm2$sample))     # folder names not found in metadata1

################################################################################################
# 10. One table for the three tools (replaces the old section 10)
################################################################################################

short <- bind_rows(
  rgi.norm       %>% transmute(sample, tool = "RGI",       gene = ARO.Term, aro_term = ARO.Accession,
                               depth = Depth, length_bp = Reference.Length, ARO),
  deep.norm2     %>% transmute(sample, tool = "DeepARG",   gene = gene,     aro_term = ARO_term,
                               depth = depth, length_bp = 3 * gene_length_aa, ARO),
  resfinder.norm %>% transmute(sample, tool = "ResFinder", gene = template, aro_term = ARO_term,
                               depth = depth, length_bp = template_length, ARO)) %>%
  filter(!is.na(sample))

short$new_level <- ARO_all$new_level[match(short$ARO, ARO_all$Parent_ID)]
short <- short %>% mutate(new_level = ifelse(new_level == "MFS efflux pump", "efflux pump", new_level))
short$insertsHQ     <- metadata1$insertsHQ[match(short$sample, metadata1$sample_id)]
short$basepairsHQ <- metadata1$basepairsHQ[match(short$sample, metadata1$sample_id)]
short$bp_per_insert <- short$basepairsHQ / short$insertsHQ
short$abundance     <- short$depth / short$insertsHQ * 1e6

short0 <- short

short <- short %>% 
  filter(!is.na(abundance)) %>% 
  filter(sample %in% 
           (short %>% group_by(sample) %>% 
              summarise(to = n_distinct(tool)) %>% 
              filter(to == 3) %>% pull(sample))) %>% 
  filter(sample %in% abundance_class$sample) %>% 
  filter(sample %in% metadata$sample_id) %>% 
  mutate(habitat = metadata1$habitat[match(sample, metadata1$sample_id)])


short0 %>% group_by(tool) %>% summarise(n_samples = n_distinct(sample))
short %>% group_by(tool) %>% summarise(n_samples = n_distinct(sample))

left_join(metadata %>% group_by(habitat) %>% summarise(nsample_unigenes = n_distinct(sample_id)),
short %>% group_by(habitat) %>% summarise(nsample_shortreads = n_distinct(sample)), by = "habitat") %>% 
  mutate(p = nsample_shortreads /nsample_unigenes)

################################################################################################
# 11. Rarefaction
################################################################################################
sum(is.na(rgi.norm$Depth))
sum(!is.na(rgi.norm$Depth))


target <- 5e6
rarefy_hits <- function(counts, pool, target){
  pool <- max(pool, sum(counts))                 # estimated counts can exceed insertsHQ
  size <- min(target, pool)
  p    <- c(counts, pool - sum(counts)) / pool   # last category = inserts that are not an ARG
  as.vector(rmultinom(1, size, p))[seq_along(counts)]
}

set.seed(2028)
short_rare <- short %>% filter(!is.na(depth), depth > 0) %>%
  mutate(reads = pmax(1, round(depth * length_bp / bp_per_insert))) %>%
  group_by(sample, tool) %>%
  mutate(reads_rare = rarefy_hits(reads, first(insertsHQ), target)) %>%   # one draw per sample and tool
  ungroup()

richness_class <- short_rare %>% filter(!is.na(new_level)) %>%
  group_by(sample, tool, new_level) %>%
  summarise(richness_full = n_distinct(gene),
            richness_rare = n_distinct(gene[reads_rare > 0]), .groups = "drop") %>%
  complete(nesting(sample, tool), new_level, fill = list(richness_full = 0, richness_rare = 0))


short_abundance_class <- short %>%
  filter(!is.na(abundance)) %>% 
  group_by(sample, tool, new_level) %>%
  summarise(abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>% 
  #complete( sample, new_level, tool, 
  #          fill = list(abundance = 0)) %>% 
  mutate(habitat = metadata$habitat[match(sample, metadata$sample_id)])

short_abundance_class %>% 
  filter(habitat %in% "human gut", tool %in% 'RGI') %>% 
  ggplot(aes(x = new_level, y = abundance)) + 
  geom_boxplot(outliers = F)

abundance_class %>% 
  filter(sample %in% short_abundance$sample) %>% 
  filter(habitat %in% "human gut", tool %in% 'RGI-DIAMOND') %>% 
  ggplot(aes(x = new_level, y = abundance)) + 
  geom_boxplot(outliers = F)



short_abundance <- short_abundance_class %>% 
  group_by(tool, sample, habitat) %>% 
  summarise(abundance = sum(abundance))

short_abundance %>% filter(habitat %in% "human gut") %>% 
  ggplot(aes(x = tool, y = log(abundance+1), fill = tool)) +
  geom_boxplot()

ab_all <- bind_rows(abundance_tool_sample %>% filter(tool %in% c("DeepARG", "RGI-DIAMOND","ResFinder")) %>% 
  filter(sample %in% short_abundance$sample) %>% mutate(d = "unigenes", tool = as.character(tool), trh = "") %>% 
    mutate(tool = ifelse(tool == "RGI-DIAMOND", "RGI", tool)),
  abundance_tool_sample %>% filter(tool %in% c("DeepARG80", "RGI-DIAMOND80")) %>% 
    filter(sample %in% short_abundance$sample) %>% mutate(d = "unigenes", tool = as.character(tool), trh = "80") %>% 
    mutate(tool = ifelse(tool == "RGI-DIAMOND80", "RGI", ifelse(tool %in% "DeepARG80", "DeepARG", tool))),
  short_abundance %>% filter( tool %in% c("DeepARG", "RGI","ResFinder")) %>% 
    filter(sample %in% abundance_tool_sample$sample) %>% mutate(d = "shortread", trh = "")) %>% 
  select(-c(richness, texture, tools_db, tools_labels))


ab_all_class <- bind_rows(abundance_class %>% filter(tool %in% c("DeepARG", "RGI-DIAMOND","ResFinder")) %>% 
                      filter(sample %in% short_abundance$sample) %>% mutate(d = "unigenes", tool = as.character(tool), trh = "") %>% 
                      mutate(tool = ifelse(tool == "RGI-DIAMOND", "RGI", tool)),
                      abundance_class %>% filter(tool %in% c("DeepARG80", "RGI-DIAMOND80")) %>% 
                      filter(sample %in% short_abundance$sample) %>% mutate(d = "unigenes", tool = as.character(tool), trh = "80") %>% 
                      mutate(tool = ifelse(tool == "RGI-DIAMOND80", "RGI", ifelse(tool %in% "DeepARG80", "DeepARG", tool))),
                    short_abundance_class %>% filter( tool %in% c("DeepARG", "RGI","ResFinder")) %>% 
                      mutate(gene = new_level) %>% 
                      filter(sample %in% abundance_tool_sample$sample) %>% mutate(d = "shortread", trh = "")) %>% 
  select(-c(richness, texture, tools_db, tools_labels))

p1 <- ab_all %>% 
  ggplot(aes(x = paste(d, trh), y = abundance, alpha = paste(d, trh), fill = tool)) +
  geom_boxplot(outliers = F) +
  #scale_alpha_manual(values = c("shortread" = 0.5, "unigenes" = 1), name = "data source") +
  facet_grid(. ~ habitat ) +
  theme(axis.text = element_text(angle = 90))


ab_all_wide <- ab_all %>% 
  pivot_wider(names_from = c(tool, d, trh), values_from = abundance)

ab_all_wide_class <- ab_all_class %>% dplyr::select(-aggregation, -new_level) %>% 
  pivot_wider(names_from = c(tool, d, trh), values_from = abundance)


cors1 <- ab_all_wide %>%
  dplyr::group_by(habitat) %>%
  dplyr::summarise(
    r = cor(log(RGI_unigenes_ + 1), log(RGI_shortread_ + 1), use = "complete.obs"),
    n = sum(!is.na(RGI_unigenes_) & !is.na(RGI_shortread_)),
    .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r = %.2f\nn = %d", r, n))

cors2 <- ab_all_wide %>%
  dplyr::group_by(habitat) %>%
  dplyr::summarise(
    r = cor(log(DeepARG_unigenes_ + 1), log(DeepARG_shortread_ + 1), use = "complete.obs"),
    n = sum(!is.na(DeepARG_unigenes_) & !is.na(DeepARG_shortread_)),
    .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r = %.2f\nn = %d", r, n))

cors3 <- ab_all_wide %>%
  dplyr::group_by(habitat) %>%
  dplyr::summarise(
    r = cor(log(ResFinder_unigenes_ + 1), log(ResFinder_shortread_ + 1), use = "complete.obs"),
    n = sum(!is.na(ResFinder_unigenes_) & !is.na(ResFinder_shortread_)),
    .groups = "drop") %>%
  dplyr::mutate(label = sprintf("r = %.2f\nn = %d", r, n))

pcor1 <- ab_all_wide %>%
  ggplot(aes(x = log(RGI_unigenes_ + 1), y = log(RGI_shortread_ + 1))) +
  geom_point(size = 1) +
  geom_text(data = cors1, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.2, inherit.aes = FALSE) +
  facet_grid(. ~ habitat) +
  ggtitle("RGI") +
  xlab("log unigenes abundance") +
  ylab("log short read abundance")

pcor2 <- ab_all_wide %>%
  ggplot(aes(x = log(DeepARG_unigenes_ + 1), y = log(DeepARG_shortread_ + 1))) +
  geom_point(size = 1) +
  geom_text(data = cors2, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.2, inherit.aes = FALSE) +
  facet_grid(. ~ habitat) +
  ggtitle("DeepARG") +
  xlab("log unigenes abundance") +
  ylab("log short read abundance")

pcor3 <- ab_all_wide %>%
  ggplot(aes(x = log(ResFinder_unigenes_ + 1), y = log(ResFinder_shortread_ + 1))) +
  geom_point(size = 1) +
  geom_text(data = cors3, aes(x = -Inf, y = Inf, label = label),
            hjust = -0.1, vjust = 1.2, inherit.aes = FALSE) +
  facet_grid(. ~ habitat) +
  ggtitle("ResFinder") +
  xlab("log unigenes abundance") +
  ylab("log short read abundance")


pclass3 <- ab_all_wide_class %>%
  ggplot(aes(y = gene, x = log(ResFinder_unigenes_ +1) - log(ResFinder_shortread_+1))) +
  geom_boxplot(outliers = F) +
  facet_grid( .~ habitat) +
  ggtitle("ResFinder")+
  xlab("log(unigenes abundance) - log(short read abundance)") +
  ylab("Gene class")

pclass1 <- ab_all_wide_class %>%
  ggplot(aes(y = gene, x = log(RGI_unigenes_ +1) - log(RGI_shortread_+1))) +
  geom_boxplot(outliers = F) +
  facet_grid( .~ habitat) +
  ggtitle("RGI")+
  xlab("log(unigenes abundance) - log(short read abundance)") +
  ylab("Gene class")

pclass2 <- ab_all_wide_class %>%
  ggplot(aes(y = gene, x = log(DeepARG_unigenes_ +1) - log(DeepARG_shortread_+1))) +
  geom_boxplot(outliers = F) +
  facet_grid( .~ habitat) +
  ggtitle("DeepARG")+
  xlab("log(unigenes abundance) - log(short read abundance)") +
  ylab("Gene class")

ggsave("short_reads/plots/abundance_boxplot.svg", p1, width = 260, height = 160, unit = "mm")
ggsave("short_reads/plots/correlation_RGI.svg", pcor1, width = 260, height = 160, unit = "mm")
ggsave("short_reads/plots/correlation_DeepARG.svg", pcor2, width = 260, height = 160, unit = "mm")
ggsave("short_reads/plots/correlation_ResFinder.svg", pcor3, width = 260, height = 160, unit = "mm")
ggsave("short_reads/plots/difference_abundance_class_RGI.svg", pclass1, width = 300, height = 240, unit = "mm")
ggsave("short_reads/plots/difference_abundance_class_DeepARG.svg", pclass2, width = 300, height = 240, unit = "mm")
ggsave("short_reads/plots/difference_abundance_class_ResFinder.svg", pclass3, width = 300, height = 240, unit = "mm")






