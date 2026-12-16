# Script to quickly process Aqualog instrument exports for visual QAQC checks
# No DOC required - these outputs are not the "final" output since they don't have
# DOC concentrations attached and are used to decide if any Aqualog reruns are necessary

# This script uses the R package eemanalyzeR to process the EEMs and absorbance data

library(eemanalyzeR)
#pak::pkg_install("r-box/boxrdrive") #install boxrdrive from github the first time
library(boxrdrive)

#helper function to get location of Aqualog in Box Drive
get_aqualog_path <- function(){
  path1 <- file.path(boxrdrive::box_drive(),"Lab-work/Aqualog")
  path2 <- file.path(boxrdrive::box_drive(),"FEWS_Box/Lab-work/Aqualog")

  if(file.exists(path1)){return(path1)}
  if(file.exists(path2)){return(path2)}
  stop("Path couldn't be found, please check that Box Drive is running on the computer")
}

# Manually set the working directory
setwd(get_aqualog_path())

# Name the directories you want to process
process_dirs <- file.path(
  getwd(),
  "instrument-exports",
  "12_LSCS",
  c(
    "2026-12-11"
  )
)
##########################################################
# Double check all these directories exist
stopifnot(all(dir.exists(process_dirs)))

# Modify the directories so they output to the right spot
output_dirs <- gsub("instrument-exports", "postrun-checks", process_dirs)
# Create these output directories if they don't exist
lapply(output_dirs, dir.create)

# Create a tempdir for output debugging
#output_dirs_debug <- tempdir()

# Process the data in a loop (for multiple directories if applicable)
for (i in seq_along(process_dirs)) {
  print(i)

  run_eems(
    input_dir = process_dirs[i],
    output_dir = output_dirs[i],
    qaqc_checks = TRUE
  )
}
