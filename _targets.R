library('targets')
library('tarchetypes')
library(crew)
tar_option_set(controller = crew_controller_local(workers = 10)) 
tar_option_set(seed = 11042012)
Sys.setenv(VROOM_CONNECTION_SIZE = as.character(10 * 1024 * 1024)) #For any large datasets

tar_option_set(packages = 
                 c(
                   "dplyr", "tidyr", "tibble", "readr", "data.table", "bit64", 
                   "foreign", "quarto", "rlang", "purrr", "rcompanion", "knitr", "gtsummary", "labelled",
                   "kableExtra", "gt", "cli", "quarto", "sandwich", "lme4", "lmerTest", "ggplot2", "glmnet", "fastDummies", 
                   "doParallel", "fs", "vroom", "stringr", "MicrobiomeStat", "rbiom", "vegan", "phyloseq", "phyloseqGraphTest"
                   )
               )

#####tar_source("/media/Analyses/MILES-Microbiome-Glucose-Homeostasis/R")

tar_source("/Users/lekki/Desktop/Recreate-me/R")

list(
  
  #---------------------------------------------------------------------------------------#
  #--------------------------------1. Read in data ---------------------------------------#
  #---------------------------------------------------------------------------------------#
  
  #----------Microbiome data-------
  tar_target(path_MILES_MB_RelAb, "/media/RawData/MILES/Microbiome/metaphlan3.allkingdoms.RelAb.biom", format = "file"),
  tar_target(path_MILES_MB_RelAb, "/media/RawData/MILES/Microbiome/metaphlan3.allkingdoms.EstCount.biom", format = "file"),
 
   #--- Microbiome info 
  tar_target(path_MILES_meta1, "/media/RawData/MILES/Microbiome/MILES_WGS_BatchInfo.csv", format = "file"),
  tar_target(path_MILES_meta2, "/media/RawData/MILES/Microbiome/ReadStats.txt", format = "file"),
  
  #--- Microbiome bridge files 
  tar_target(path_bridge, "/media/RawData/MILES/Microbiome/MILES Blood and Microbiome Sample Summary 3.30.23_CMMRID.csv", format = "file"),
  
  #--- Phenotype files 
  #Drugs v1
  tar_target(path_pheno1, "/media/RawData/MILES/Phenotypes/miles_prelimdataset4 8.18.20.csv", format = "file"),
  #Drugs v2
  tar_target(path_pheno2, "/media/RawData/MILES/Phenotypes/exam2_databaseDXLb.csv", format = "file"),
  #Drugs v3
  tar_target(path_pheno2, "/media/RawData/MILES/Phenotypes/exam3_databaseDXLb.csv", format = "file"),
  #Glucose
  tar_target(path_gluc, "/media/RawData/MILES/Phenotypes/exam3_databaseDXLb.csv", format = "file"),




  #---------------------------------------------------------------------------------------#
  #--------------------------------2. Create db and phenos -------------------------------#
  #---------------------------------------------------------------------------------------#
  
  #Build the traits
  tar_target(build_db, build_db_function
             (
               path_MILES_MB_RelAb = path_MILES_MB_RelAb,
               path_MILES_MB_Count = path_MILES_MB_Count,
               path_MILES_meta1 = path_MILES_meta1,
               path_MILES_meta2 = path_MILES_meta2,
               path_bridge = path_bridge,
               path_pheno1 = path_pheno1,
               path_pheno2 = path_pheno2,
               path_pheno3 = path_pheno3,
               path_gluc = path_gluc
               )
             ),
  
  tar_target(composition_db, build_db_function$meta.data2),
  
  #---------------------------------------------------------------------------------------#
  #--------------------------------2. Composition analysis -------------------------------#
  #---------------------------------------------------------------------------------------#
  
  #Model 1
  
  tar_target(composition_analysis_model1, composition_analysis_function(
    composition_db = composition_db,
    continuous_covariates = c("time", "age", "Final_reads"),
    binary_covariates = c("sex2", "race2", "Pool", "exam")
  )
  
)