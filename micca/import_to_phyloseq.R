## Rscript
## script to normalize the filtered OTU table

#############################################################################
## This script is mainly meant to be run locally
## where R packages can more easily be installed/updated
#############################################################################

# if (!require("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")

# BiocManager::install("metagenomeSeq")

## SET UP
library("ape")
library("tools")
library("phyloseq")
library("tidyverse")
library("data.table")
library("metagenomeSeq")

## PARAMETERS
args = commandArgs(trailingOnly=TRUE)
if (length(args) >= 1) {
  
  #loading the parameters
  if (file_ext(args[1]) %in% c("r","R")) {
    
    source(args[1])
    # source("Analysis/hrr/config.R")
  } else {
    
    load(args[1])
  }

} else {
  #this is the default configuration, used for development and debug
  writeLines('Using default config')
  
  #this dataframe should be always present in config files, and declared
  #as follows
  config = NULL
  config = rbind(config, data.frame(
    #base_folder = '~/Documents/SMARTER/Analysis/hrr/',
    #genotypes = "Analysis/hrr/goat_thin.ped",
    repo = "Documents/cremonesi/metabrcoding",
    prjfolder = "Documents/ciampolini/api",
    analysis_folder = "Analysis",
    fname = "otu_table_filtered.biom",
    conf_file = "Config/mapping_file_pro-bee-otic.csv",
    suffix = "",
    prefix = "sample", ## for sample IDs, if any
    nfactors = 3, ## n. of design variables (e.g. treatment and timpoint --> nfactors = 2)
    min_tot_n = 10,
    min_sample = 3,
    project = "", ## USE ONLY FOR SUBSETTING !!
    treatment_column = "treatment",
    sample_column = "sample_id",
    subset_variable = "",
    subset_group = "", ## subset data by sample variable (e.g. experiment, group, sex, etc.),
    force_overwrite = FALSE
  ))
}

HOME <- Sys.getenv("HOME")
repo = file.path(HOME, config$repo)
prjfolder = file.path(HOME, config$prjfolder)
analysis_folder = file.path(prjfolder,config$analysis_folder)
fname = config$fname

dir.create(analysis_folder, showWarnings = FALSE)
config_fname = file.path(analysis_folder, "import_phyloseq.config.RData")
save(config, file = config_fname)

writeLines(" - reading the filtered (OTU-wise) biom file into phyloseq")
## both the OTU table and the taxonomic classification are available from the biom file (qiime 1.9)
fname = file.path(prjfolder, config$analysis_folder, fname)
biom_otu_tax <- phyloseq::import_biom(BIOMfilename = fname)
otu = otu_table(biom_otu_tax, taxa_are_rows = TRUE)
nrow(otu)
ncol(otu)

writeLines(" - removing samples with too few total counts")
biom_otu_tax = prune_samples(sample_sums(biom_otu_tax) >= config$min_tot_n, biom_otu_tax)

otu = otu_table(biom_otu_tax, taxa_are_rows = TRUE)
ncol(otu)

taxa = tax_table(biom_otu_tax)
taxa <- gsub("^.*__","",taxa) ## to remove taxonomies with format k__* p__* etc. if any

print(paste("N. of OTUs read from biom file is:", nrow(otu)))
print(paste("N .of samples retained after filtering is:", ncol(otu)))

if (config$prefix != "")  colnames(otu) <- paste(config$prefix,colnames(otu),sep="-")
print(head(otu))

writeLines(" - change the names of taxonomic levels to Kngdom, Class etc.")
nranks = (length(colnames(taxa))-8) ## 1-8: Kingdom - Strain
taxa_levels = c("Kingdom","Phylum","Class","Order","Family","Genus", "Species", "Strain") 
taxa_levels = c(taxa_levels, paste("Rank",seq(9,9+nranks-1), sep=""))
colnames(taxa) <- taxa_levels #if number does not fit, add "" as blank spaces to solve the problem
# colnames(taxa) <- c("Kingdom","Phylum","Class","Order","Family","Genus") #from RDP
print(head(taxa))

### modify taxa table (UNCOMMENT IF NEEDED) ##################
# ranks = c("Species", "Strain", paste("Rank",seq(9,9+nranks-1), sep=""))
# species = taxa@.Data |> as_tibble() |>
#   unite(col = "Species", sep = " ", all_of(ranks)) |>
#   pull(Species)
# 
# tax <- as.data.frame(taxa)
# tax <- tax[, !(colnames(tax) %in% ranks)]
# tax$Species <- species
# taxa <- tax_table(as.matrix(tax))
###############################################################

## metadata
writeLines(" - reading the metadata")
fname = file.path(prjfolder, config$conf_file)
if (file_ext(config$conf_file) == "xlsx") {
  
  metadata = readxl::read_xlsx(fname, sheet = 1, col_names = TRUE)
} else metadata = fread(fname, header = TRUE)

#metadata = metadata |> rename(`sample-id` = id) |> relocate(`sample-id`)
names(metadata)[1] <- "sample-id"
if (config$treatment_column != "treatment") metadata <- dplyr::rename(metadata, 'treatment' = !!config$treatment_column)
if (config$prefix != "") metadata$`sample-id` = paste(config$prefix, metadata$`sample-id`, sep="-") 
if(is.numeric(metadata$`sample-id`)) metadata$`sample-id` = paste("sample",metadata$`sample-id`,sep="-") # in case your sample-id are not only numeric, remove or comment if(is.numeric(metadata$`sample-id`))
metadata <- as.data.frame(metadata)
row.names(metadata) <- metadata$`sample-id`
metadata$`sample-id` <- NULL
if("timepoint" %in% names(metadata)) metadata$timepoint = as.factor(metadata$timepoint)
metadata$treatment = as.factor(metadata$treatment)

## read into phyloseq
writeLines(" - add metadata to the phyloseq object")
samples = sample_data(metadata)

# identical(
#   taxa_names(biom_otu_tax),
#   rownames(taxa)
# )

otu_tax_sample = phyloseq(otu,taxa,samples)
sample_data(otu_tax_sample) |> head()
sample_data(otu_tax_sample) |> nrow()
otu_table(otu_tax_sample) |> nrow()
tax_table(otu_tax_sample)

## subset data if needed
if (!(is.null(config$treatment_column) | config$subset_variable == "") & !(is.null(config$subset_group) | config$subset_group == "")) {
  
  subset_group = config$subset_group
  print(paste("subsetting data by", subset_group))
  otu_tax_sample <- subset_samples(otu_tax_sample, get(eval(config$subset_variable)) == subset_group)
  # otu_tax_sample <- subset_samples(otu_tax_sample, week == subset_group)
  print("n. of samples left after subsetting")
  sample_data(otu_tax_sample) |> nrow() |> print()
}

## remove samples if treatment or timepoint is missing
if("timepoint" %in% names(metadata)) otu_tax_sample <- subset_samples(otu_tax_sample, !(is.na(timepoint)))
otu_tax_sample <- subset_samples(otu_tax_sample, !(is.na(treatment)))
sample_data(otu_tax_sample) |> nrow()

## save phyloseq object
dir.create(file.path(analysis_folder), showWarnings = FALSE)
fname = file.path(analysis_folder, "phyloseq.RData")
save(otu_tax_sample, file = fname)

