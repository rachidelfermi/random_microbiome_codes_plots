# --- Load required libraries ---
source("/home/bio/Genomics/dada2_github/EasyMicrobiomeR/4.The_best_practice_R_pipeline/function/runRefBlast2.R")
library(phyloseq)
path<-"/home/bio/Genomics/dada2_github/soukaina_pasteur_salsabil/results_merge" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
list.files()

result_path <- paste(path,"/result_and_plot/",sep = "")
fs::dir_create(result_path)
funcpath <- paste(result_path,"/Tax4Fun2",sep = "")
fs::dir_create(funcpath)


physeq_obj <- base::readRDS("phyloseq_obj_full_silva_preferd.rds")
otu_table(physeq_obj)


library(Tax4Fun2)


# # 首先配置数据库-可能会经常失败，建议使用这里的备份库
# buildReferenceData(path_to_working_directory = '.', use_force = FALSE, install_suggested_packages = TRUE)
path_to_reference_data = "/home/bio/Genomics/dada2_github/EasyMicrobiomeR/Tax4Fun2_ReferenceData_v2"

# blast_bin = file.path(path_to_reference_data, "blast_bin/bin/blastn.exe")
# res = system(command = paste(blast_bin, "-help"), intern = T)

otudir = funcpath

# Load the package
library(Tax4Fun2)

# Taxonomic annotation
# Specify the OTU representative sequences, Tax4Fun2 database path, reference database version,
# number of threads for sequence alignment (blastn), etc.
runRefBlast2(
  path_to_otus = './dada2/asvs.fa',
  path_to_reference_data = path_to_reference_data,
  path_to_temp_folder = otudir,
  database_mode = 'Ref100NR',
  use_force = TRUE,
  num_threads = 4
)

# Predict community functions
# Specify the OTU abundance table, Tax4Fun2 database path, reference database version,
# and path to the previous taxonomic annotation result
makeFunctionalPrediction(
  path_to_otu_table = './dada2/asv_table.tsv',
  path_to_reference_data = path_to_reference_data,
  path_to_temp_folder = otudir,
  database_mode = 'Ref100NR',
  normalize_by_copy_number = FALSE,
  min_identity_to_reference = 0.97,
  normalize_pathways = FALSE,
  write_counts = TRUE
)

###################################################################################################
#############################################################################
library(KEGGREST) # Optional for annotation
ko_table <- read.delim(paste0(funcpath, "/functional_prediction.txt"), row.names = 1, check.names = FALSE)
edit(Tax4Fun2::makeFunctionalPrediction)



# Example: get mapping of all KOs
kegg_ko_map <- keggList("ko")  # Named vector: names = KO ID, values = description

# Convert to data.frame
kegg_df <- data.frame(KO = gsub("ko:", "", names(kegg_ko_map)),
                      Description = kegg_ko_map,
                      stringsAsFactors = FALSE)

head(kegg_df)
