## code to pull blanks and tea standards into a file per project to use as QA/QC standards

# specify the project to create files for
  #note: currently only option is "WWS_200nm-800nm"
  method <- "WWS_200nm-800nm"
  project <- "3_WWS" #the name of the Aqualog folder with the data

#step 0: load libraries/functions ------
  library(eemanalyzeR)
  library(pbapply)
  library(dplyr)
  library(readxl)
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

  #functions to extract samples to create standards
  get_qaqc_samps <- function(file, output_dir, type = c("blank", "tea-std")){
    type <- match.arg(type) # Defaults to "fast" (the first value)

    if(type == "blank"){
      pattern <- "blk.*\\.dat|BLK.*\\.dat|Blk.*\\.dat"
    }else if(type == "tea-std"){
      pattern <- "postTea.*\\.dat|preTea.*\\.dat"
    }

    #get info about samples and metadata
    matched_files <- list.files(file.path(dir, file),pattern, recursive = TRUE)

    meta_name <- list.files(file.path(dir, file), "Metatable_manual_[0-9]{4}", recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    if(length(meta_name) > 0){
      meta_file <- readxl::read_xlsx(meta_name)
      #print(file)

      #get metadata just for blanks
      meta_file <- meta_file[sapply(meta_file$data_identifier, function(x){any(grepl(x, matched_files))}),]
      meta_file <- meta_file[meta_file$data_identifier != "BLK",] #remove any samples with JUST BLK I don't want to deal
      meta_file <- meta_file[!(duplicated(meta_file$data_identifier) | duplicated(meta_file$data_identifier, fromLast = TRUE)), ]

      if(nrow(meta_file) > 0 && all(!is.na(meta_file$RSU_area_1s))){
        #make unique name based on folder name (if run morn/even samples are replicated)
        meta_file$long_term_name <- paste(file, meta_file$data_identifier, sep="_")

        samp_names <- matched_files
        for(x in 1:nrow(meta_file)){
          match <- grepl(paste0(meta_file$data_identifier[x]), samp_names)
          samp_names[match] <- gsub("B[0-9]+S[0-9]+", "", samp_names[match])
          samp_names[match] <- gsub(meta_file$data_identifier[x],
                                   meta_file$long_term_name[x], samp_names[match])

        }

        samp_name <- basename(samp_names)

        #copy files to new location
        abs <- grepl("ABS", matched_files)
        eem <- grepl("SEM|BEM", matched_files)

        file.copy(file.path(dir, file, matched_files[abs]), file.path(output_dir, type, "abs", samp_name[abs]), overwrite = TRUE)
        file.copy(file.path(dir, file, matched_files[eem]), file.path(output_dir, type, "eem", samp_name[eem]), overwrite = TRUE)

        #write metadata
        meta_file <- meta_file %>% mutate(data_identifier = long_term_name) %>%
          dplyr::select(analysis_date, data_identifier, replicate_no, integration_time_s, dilution, RSU_area_1s) %>%unique()

        write.csv(meta_file, file.path(output_dir, type, "metadata", paste0(file, "_metadata.csv")), row.names = FALSE)

      }}
}

  #helper to set up file for new method (if needed)
  file_setup <- function(method){
    dir <- file.path("QAQC-files/Lab/EEMs/long-term-standards", method)

    #create files
    create <- sapply(file.path(dir, c("blank/abs", "tea-std/abs",
                                      "blank/eem", "tea-std/eem",
                                      "blank/metadata", "tea-std/metadata")), dir.create, recursive=TRUE, showWarnings=FALSE)

    return(dir)
  }

#pull blank files from Aqualog folder and put in raw data (can take a few minutes to run) -----
  dir <- file.path(get_aqualog_path(), "instrument-exports", project)
  dates <- list.files(dir, "[0-9]{4}_[0-9]{2}_[0-9]{2}|[0-9]{4}-[0-9]{2}-[0-9]{2}")

  #days with problems, obv blank cont. weird stuff
    #started doing to 200 nm on 2025_11_10 run
  #date_rm <- c("2023_12_15", "2022_11_08", "2023_09_15b", "2023_03_24b", "2024_05_08", "2023_09_17", "2023_12_15b")
  date_rm <- c("2026_03_05b")
  dates <- c("2025_11_10", "2025_11_10b","2025_11_12","2025_11_13","2025_11_14","2025_12_21","2025_12_21b","2025_12_22","2026_03_03",
             "2026_03_04","2026_03_04b","2026_03_05", "2026_03_05b")
  if(length(date_rm) > 0){dates <- dates[!(dates %in% date_rm)]}
  output_dir <- file_setup(method)
  copy_files <- pblapply(dates, get_qaqc_samps, output_dir=output_dir, type = "blank")

  #combine metadata and save
  meta <- list.files(file.path(output_dir, "blank", "metadata"))
  metadata <- lapply(meta, function(x){read.csv(file.path(output_dir, "blank", "metadata", x))}) %>% dplyr::bind_rows() %>%
    mutate(sample_type="sblank")
  write.csv(metadata, file.path(output_dir, "blank", "merged-blk-metadata.csv"), row.names=FALSE)


#do the same for the tea samples (can take a few minutes to run)-----
  dir <- file.path(get_aqualog_path(), "instrument-exports", project)
  dates <- list.files(dir, "[0-9]{4}_[0-9]{2}_[0-9]{2}|[0-9]{4}-[0-9]{2}-[0-9]{2}")

  #days with problems, obv blank cont. weird stuff
  #date_rm <- c("2023_12_15", "2022_11_08", "2023_09_15b", "2023_03_24b", "2024_05_08", "2023_09_17", "2023_12_15b")
  date_rm <- c()
  dates <- c("2025_11_10", "2025_11_10b","2025_11_12","2025_11_13","2025_11_14","2025_12_21","2025_12_21b","2025_12_22","2026_03_03",
             "2026_03_04","2026_03_04b","2026_03_05", "2026_03_05b")
  if(length(date_rm) > 0){dates <- dates[!(dates %in% date_rm)]}
  output_dir <- file_setup(method)
  copy_files <- pblapply(dates, get_qaqc_samps, output_dir=output_dir, type = "tea-std")

  #combine metadata and save
  meta <- list.files(file.path(output_dir,  "tea-std", "metadata"))
  metadata <- lapply(meta, function(x){read.csv(file.path(output_dir,  "tea-std", "metadata", x))}) %>% dplyr::bind_rows() %>%
    mutate(sample_type="check")
  write.csv(metadata, file.path(output_dir, "tea-std", "merged-tea-metadata.csv"), row.names=FALSE)
