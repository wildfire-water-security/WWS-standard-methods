#used to create and save MDL and check standard files to a user's computer for the
 #qaqc checks for eemanalyzeR (https://katiewampler.github.io/eemanalyzeR/)

#DIRECTIONS:
  # 1. ensure you are in the WWS-standard-methods project
  # 2. run the following lines of code

library(eemanalyzeR)

method <- "WWS_200nm-800nm"

#make mdl file for eemanalyzeR
create_mdl(file.path("QAQC-files/Lab/EEMs/long-term-standards", method, "blank"),
           method =method,
           recursive = TRUE, type="eem")

create_mdl(file.path("QAQC-files/Lab/EEMs/long-term-standards", method, "blank"),
           method =method,
           recursive = TRUE, type="abs")


#make std file for eemanalyzeR
create_std(file.path("QAQC-files/Lab/EEMs/long-term-standards", method, "tea-std"),
           method = method,,abs_pattern = "ABS",
           recursive = TRUE, type="eem")

create_std(file.path("QAQC-files/Lab/EEMs/long-term-standards", method, "tea-std"),
           method = method,abs_pattern = "ABS",
           recursive = TRUE, type="abs")
