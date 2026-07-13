
rm(list=ls())

path<-"~/Genomics/dada2_github/Manal_Mhada/Data/DATA/Tassaout" # CHANGE ME to the directory containing the fastq files after unzipping.

setwd(path)
merge_files <- function(pattern) {
  # Adjust the pattern to match files that exactly start with 'B' and possibly followed by a number, then '_R1'
  file_pattern <- sprintf("^%s[0-9]*(_L001|_001)?_R1_.*\\.fastq\\.gz$", pattern)
  
  # List all files matching the pattern for R1
  files_to_merge <- list.files(pattern = file_pattern, full.names = TRUE)
  
  # Print found files for debugging
  print(paste("Found R1 files for pattern:", pattern))
  print(files_to_merge)
  
  # Merge files if any are found
  if (length(files_to_merge) > 0) {
    message("Merging R1 files for pattern: ", pattern)
    
    # Read all files and concatenate the contents
    file_contents <- lapply(files_to_merge, function(f) {
      readLines(gzfile(f))
    })
    
    # Concatenate all lines into one large character vector
    all_lines <- unlist(file_contents)
    
    # Write merged content to a new gzipped file
    output_file_path <- file.path(output_dir, paste0(pattern, "_R1_merged.fastq.gz"))
    write_lines <- gzfile(output_file_path, "w")
    writeLines(all_lines, write_lines)
    close(write_lines)
    
    message("Output written to: ", output_file_path)
  } else {
    message("No files found for pattern: ", pattern)
  }
}

# Define the output directory for merged files
output_dir <- "merged_fastqd"
dir.create(output_dir, showWarnings = FALSE)

# Define patterns
patterns <-c("B", "C", "SB", "SBT", "Blk")

# Loop through each pattern and merge R1 files
for (pattern in patterns) {
  merge_files(pattern)
}

message("Merging of R1 completed.")
