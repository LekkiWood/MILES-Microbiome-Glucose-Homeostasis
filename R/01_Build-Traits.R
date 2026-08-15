#rm(list=ls())
#library(tidyverse)
#library(rbiom)
#library(phyloseq)
#library(reshape2)
#library(magrittr)
#path_MILES_MB_RelAb =  "/media/RawData/MILES/Microbiome/metaphlan3.allkingdoms.RelAb.biom"
#path_MILES_MB_RelAb = "/media/RawData/MILES/Microbiome/metaphlan3.allkingdoms.EstCount.biom"
#path_MILES_meta1 = "/media/RawData/MILES/Microbiome/MILES_WGS_BatchInfo.csv"
#path_MILES_meta2 = "/media/RawData/MILES/Microbiome/ReadStats.txt"
#path_bridge = "/media/RawData/MILES/Microbiome/MILES Blood and Microbiome Sample Summary 3.30.23_CMMRID.csv"
#path_pheno1 = "/media/RawData/MILES/Phenotypes/miles_prelimdataset4 8.18.20.csv"
#path_pheno2 = "/media/RawData/MILES/Phenotypes/exam2_databaseDXLb.csv"
#path_pheno2 = "/media/RawData/MILES/Phenotypes/exam3_databaseDXLb.csv"
#path_gluc = "/media/RawData/MILES/Phenotypes/exam3_databaseDXLb.csv"

build_db_function <- function(
    path_MILES_MB_RelAb, path_MILES_MB_Count, path_MILES_meta1, path_MILES_meta2, 
    path_bridge,
    path_pheno1, path_pheno2, path_pheno3, 
    path_gluc)
  
{
  #----------------------------
  #------------Microbiome data
  #----------------------------
  
  MILES_MB_RelAb <- rbiom::as_rbiom(path_MILES_MB_RelAb)
  MILES_MB_Count <- rbiom::as_rbiom(path_MILES_MB_Count)
  
  MILES_OTU_Count <- as.data.frame(counts(MILES_MB_Count))
  MILES_Taxonomy <- as.data.frame(MILES_MB_Count$taxonomy)
  
  #----------------------------
  #--- Microbiome info 
  #----------------------------
  
  MILES_meta <- read.table(path_MILES_meta2, header=TRUE) |>
    dplyr::mutate(
      CMMR_ID  = SampleID
    ) |>
    dplyr::full_join(
      read.csv(path_MILES_meta1), by = dplyr::join_by(CMMR_ID)
      )
  
  #----------------------------
  #-----Bridge files
  #----------------------------
  
  MILES_Bridge <-read.csv(path_bridge)
  
  Bridge_ID <- read.csv(path_pheno1) |>
    dplyr::select(participantid, miles_id) |>
    setNames(c("participantid", "milesid"))
  
  #----------------------------
  #-----Drugs E1
  #----------------------------
  
  MILES_pheno1_long <- read.csv(path_pheno1) |>
    dplyr::select(
      miles_id, lipiddrug1, htndrug1, mh_diabetesrx1, modMetminwk1c, vigMetminwk1c
    ) |>
    setNames(
      c(
        "milesid", "lipid_rx", "htn_rx", "diabetes_rx", "modMetminwk", "vigMetminwk"
        )
      ) |>
    dplyr::mutate(
      abx_rx = 0,
      exam = 1
    ) |>
    dplyr::full_join(
      Bridge_ID, 
      by= dplyr::join_by(milesid)
      )
  
  #----------------------------
  #-----Drugs E2
  #----------------------------

  MILES_pheno2_long <- read.csv(path_pheno2) |>
    dplyr::full_join(
      Bridge_ID, 
      by = dplyr::join_by(participantid)
      ) |>
    dplyr::mutate(
      abx = dplyr::case_when(
        medcatex2_drug1=="abx" | 
          medcatex2_drug1=="abx" | 
          medcatex2_drug3=="abx" | 
          medcatex2_drug4=="abx" | 
          medcatex2_drug5=="abx" | 
          medcatex2_drug6=="abx" | 
          medcatex2_drug7=="abx" | 
          medcatex2_drug8=="abx" | 
          medcatex2_drug9=="abx" | 
          medcatex2_drug10=="abx" | 
          medcatex2_drug11=="abx" | 
          medcatex2_drug12=="abx" | 
          medcatex2_drug14=="abx" | 
          medcatex2_drug15=="abx" | 
          medcatex2_drug16=="abx" ~ 1, 
        TRUE ~ 0)
    ) |>
    dplyr::select(
      milesid, choldrug2c, bpdrug2c, dmdrug2c, modMetminwk2c, vigMetminwk2c, abx
      ) |>
    setNames(
      c(
        "milesid", "lipid_rx", "htn_rx", "diabetes_rx", "modMetminwk", "vigMetminwk", "abx_rx"
        )
      ) |>
    dplyr::mutate(
      exam = 2 
      ) |>
    dplyr::full_join(
      Bridge_ID, 
      by=dplyr::join_by(milesid)
    )
  
  #----------------------------
  #-----Drugs E3
  #----------------------------
  
  MILES_pheno3_long <- read.csv(path_pheno3) |>
    dplyr::full_join(
      Bridge_ID, 
      by = dplyr::join_by(participantid)
      ) |>
    dplyr::mutate(
      abx = dplyr::case_when(
        medcatex3_drug1=="abx" | 
          medcatex3_drug1=="abx" | 
          medcatex3_drug3=="abx" | 
          medcatex3_drug4=="abx" | 
          medcatex3_drug5=="abx" | 
          medcatex3_drug6=="abx" | 
          medcatex3_drug7=="abx" | 
          medcatex3_drug8=="abx" | 
          medcatex3_drug9=="abx" | 
          medcatex3_drug10=="abx" | 
          medcatex3_drug11=="abx" | 
          medcatex3_drug12=="abx" | 
          medcatex3_drug14=="abx" | 
          medcatex3_drug15=="abx" | 
          medcatex3_drug16=="abx" ~ 1, 
        TRUE ~ 0)
    ) |>
    dplyr::select(
      milesid, choldrug3c, bpdrug3c, dmdrug3c, modMetminwk3c, vigMetminwk3c, abx
      ) |>
    setNames(
      c(
        "milesid", "lipid_rx", "htn_rx","diabetes_rx", "modMetminwk", "vigMetminwk", "abx_rx"
        ) 
      )|>
    dplyr::mutate(
      exam = 3 
      ) |>
    dplyr::full_join(
      Bridge_ID, 
      by=dplyr::join_by(milesid)
    )

  #----------------------------
  #-----Glucose v1
  #----------------------------                

  MILES_pheno4_long <- read.csv(path_gluc) |>
    dplyr::select(
      milesid, Visit1finaldate, visit1age, GLU_V1_0, GLU_V1_30, GLU_V1_120, 
      INS_V1_0, INS_V1_30, INS_V1_120, 
      CPEP_V1_0, CPEP_V1_30, CPEP_V1_120, 
      AUC_G_V1, AUC_I_V1, AUC_Cp_V1, 
      ISI_V1, AUC_I30_G30_V1, DI_30_V1, AUC_Cp_I_V1
    ) |>
    setNames(
      c(
        "milesid", "Visit_date", "age", 
        "GLU_0", "GLU_30", "GLU_120", 
        "INS_0", "INS_30", "INS_120", 
        "CPEP_0", "CPEP_30", "CPEP_120", 
        "AUC_G", "AUC_I", "AUC_Cp", 
        "ISI", "AUC_I30_G30", "DI_30", "AUC_Cp_I"
        ) 
      ) |>
    dplyr::mutate(
      time = 1,
      exam = 1
    )

  #----------------------------
  #-----Glucose v2
  #----------------------------                  
MILES_pheno5_long <- read.csv(path_gluc) |>
    dplyr::select(milesid, Visit2finaldate, visit2age, 
                  GLU_V2_0, GLU_V2_30, GLU_V2_120, 
                  INS_V2_0, INS_V2_30, INS_V2_120, 
                  CPEP_V2_0, CPEP_V2_30, CPEP_V2_120, 
                  AUC_G_V2, AUC_I_V2, AUC_Cp_V2, ISI_V2, AUC_I30_G30_V2, 
                  DI_30_V2, AUC_Cp_I_V2, 
                  Interval1_2) |>
    setNames(
      c("milesid", "Visit_date", "age", 
             "GLU_0", "GLU_30", "GLU_120", 
             "INS_0", "INS_30", "INS_120", 
             "CPEP_0", "CPEP_30", "CPEP_120", 
             "AUC_G", "AUC_I", "AUC_Cp", 
             "ISI", "AUC_I30_G30", "DI_30", "AUC_Cp_I", "time"
        )
      )|>
    dplyr::mutate(
      exam = 2
    )

  #----------------------------
  #-----Glucose v3
  #----------------------------                 
MILES_pheno6_long <- read.csv(path_gluc) |>
    dplyr::select(
      milesid,  Visit3finaldate, visit3age, 
      GLU_V3_0, GLU_V3_30, GLU_V3_120, 
      INS_V3_0, INS_V3_30, INS_V3_120, 
      CPEP_V3_0, CPEP_V3_30, CPEP_V3_120, 
      AUC_G_V3, AUC_I_V3, AUC_Cp_V3, 
      ISI_V3, AUC_I30_G30_V3, DI_30_V3, AUC_Cp_I_V3, 
      Interval1_3
      ) |>
    setNames(
      c("milesid", "Visit_date", "age", 
        "GLU_0", "GLU_30", "GLU_120", 
        "INS_0", "INS_30", "INS_120", 
        "CPEP_0", "CPEP_30", "CPEP_120", 
        "AUC_G", "AUC_I", "AUC_Cp", "ISI", "AUC_I30_G30", 
        "DI_30", "AUC_Cp_I", 
        "time")
    ) |>
    dplyr::mutate(
      exam = 3 
    )
  
  #----------------------------
  #-----non-time varying covariates
  #----------------------------
  MILES_pheno7 <- read.csv(path_pheno1) |>
    dplyr::select(
      miles_id, female, dem_educ1, race1c
    ) |>
    setNames(
      c(
        "milesid", "sex", "educ", "race"
        )
    )
  
  #----------------------------
  #-----Merge
  #----------------------------
  
  MILES_E1 <- MILES_pheno1_long |>
    dplyr::full_join(MILES_pheno4_long, 
                     by= dplyr::join_by(milesid, exam)
                     ) |>
    dplyr::full_join(MILES_pheno7_long,
                     by= dplyr::join_by(milesid)
    )
  
    MILES_E2 <- MILES_pheno2_long |>
    dplyr::full_join(MILES_pheno5_long, 
                     by= dplyr::join_by(milesid, exam)
                     ) |>
    dplyr::full_join(MILES_pheno7_long,
                     by= dplyr::join_by(milesid)
    )
    
    MILES_E3 <- MILES_pheno3_long |>
    dplyr::full_join(MILES_pheno6_long, 
                     by= dplyr::join_by(milesid, exam)
                     ) |>
    dplyr::full_join(MILES_pheno7_long,
                     by= dplyr::join_by(milesid)
    )
    
    MILES_long <- MILES_E1
    dplyr::bind_rows(
      MILES_E2, MILES_E3
      )
    
    
  #----------------------------
  #-----Clean up bridge IDs
  #----------------------------
    
    #Convert QC info into instructions for R to link to correct ID
    #table(Bridge$QC.Note)
    
    MILES_Bridge <- MILES_Bridge |>
      dplyr::mutate(
        StoolID_V1_temp = dplyr::case_when(
          QC.Note=="Use V1 Redo" ~ Stool_V1Redo_CMMRID, 
          TRUE ~ MILES_Bridge$Stool_V1_CMMRID
          ),
        StoolID_V2_temp = dplyr::case_when(
          QC.Note=="Use V2 Redo" ~Stool_V2Redo_CMMRID, 
          TRUE ~ Stool_V2_CMMRID
          ),
        StoolID_V3_temp = dplyr::case_when(
          QC.Note=="Use V3 Redo" | QC.Note=="Blood corresponding to 22001909701751 was lost. Reassigned 22210481001093 from V3 original to V2_QC. Use V3 Redo for last visit." ~ Stool_V3Redo_CMMRID, 
          TRUE ~ Stool_V3_CMMRID
          ),
        V1_info  = substr(StoolID_V1_temp, start = 1, stop = 1),
        V2_info = substr(StoolID_V2_temp, start = 1, stop = 1),
        V3_info = substr(StoolID_V3_temp, start = 1, stop = 1), 
        StoolID_V1 = dplyr::case_when(
          is.na(V1_info) | V1_info=="" ~ NA_character_, 
          V1_info=="p" ~ StoolID_V1_temp, 
          TRUE ~ paste0("X", StoolID_V1_temp)
          ) |>
          StoolID_V2 = dplyr::case_when(
            is.na(V2_info) | V2_info=="" ~ NA_character_, 
            V2_info=="p" ~ StoolID_V2_temp, 
            TRUE ~ paste0("X", MILES_Bridge$StoolID_V2_temp)
            ),
        StoolID_V3 = dplyr::case_when(
          is.na(V3_info) | V3_info=="" ~ NA_character_, 
          V3_info=="p" ~ StoolID_V3_temp, 
          TRUE ~ paste0("X", MILES_Bridge$StoolID_V3_temp)
          ),
        #Clean up IDs - Kristi and Mark / Alains do not match
        #Keep Kristi's
        StoolID_V1  = stringr::str_replace_all(StoolID_V1, "p912.", "p912-"),
        StoolID_V2  = stringr::str_replace_all(StoolID_V2, "p912.", "p912-"),
        StoolID_V3  = stringr::str_replace_all(StoolID_V3, "p912.", "p912-")
      ) |>
      dplyr::select(
        milesid, StoolID_V1 , StoolID_V2, StoolID_V3
        )

MILES_Bridge_E1 <- MILES_Bridge |>
  dplyr::select(milesid, StoolID_V1) |>
  setNames(
    c("milesid", "CMMR_ID")
  ) |>
  dplyr::mutate(
    exam = 1
  )

MILES_Bridge_E2 <- MILES_Bridge |>
  dplyr::select(milesid, StoolID_V2) |>
  setNames(
    c("milesid", "CMMR_ID")
  ) |>
  dplyr::mutate(
    exam = 2
  )

MILES_Bridge_E3 <- MILES_Bridge |>
  dplyr::select(milesid, StoolID_V3) |>
  setNames(
    c("milesid", "CMMR_ID")
  ) |>
  dplyr::mutate(
    exam = 3
  )


MILES_Bridge_long <- MILES_Bridge_E1 |>
  dplyr::bind_rows(MILES_Bridge_E2, MILES_Bridge_E3)

#----------------------------
#-----Make pheno data
#----------------------------

MILES_long <- MILES_long |>
  dplyr::full_join(
    MILES_Bridge_long, 
    by=dplyr::join_by(milesid, exam)
    ) |>
#In MILES meta, need to put "X" infrom of numeric CMMR_IDs
  dplyr::mutate(
    CMMR_ID  = stringr::str_replace_all(CMMR_ID, "X", "")
  ) |>
  dplyr::full_join(
    MILES_meta, 
    by=dplyr::join_by("CMMR_ID")
  ) |>
  dplyr::mutate(
    lipid_rx2 = as.factor(
      dplyr::case_when(
      is.na(lipid_rx) ~ NA_real_, 
      lipid_rx==0 ~ 0,
      TRUE ~ 1)
      ),
    htn_rx2 = as.factor(
      dplyr::case_when(
        is.na(htn_rx) ~ NA, 
        htn_rx==0 ~ 0,
        TRUE ~ 1
        )
      ),
    diabetes_rx2 = as.factor(
      dplyr::case_when(
        is.na(diabetes_rx) ~ NA_real_, 
        diabetes_rx==0 ~ 0,
        TRUE ~ 1
        )
      ),
    abx_rx2 = as.factor(
      dplyr::case_when(
        is.na(abx_rx) ~ NA_real_, 
        abx_rx==0 ~0,
        TRUE ~ 1
        )
      )
  )

#----------------------------
#-----Make phyloseq data
#----------------------------

meta.data <- MILES_long |>
  tidyr::drop_na(CMMR_ID) |>
  dplyr::filter(CMMR_ID %in% MILES_meta$CMMR_ID) |>

  
row.names(meta.data) <- ifelse(startsWith(meta.data$CMMR_ID, "2"), paste("X", meta.data$CMMR_ID, sep=""), meta.data$CMMR_ID)

meta.data <- meta.data |>
  dplyr::mutate(
    lipid_rx2 = factor(
      dplyr::case_when(
      is.na(lipid_rx2) ~ 0,
      TRUE ~ lipid_rx2
    ),
    levels = c(0,1),
    labels="No lipid-lowering rx", "Lipid lowering rx"
    ),
    htn_rx2 = factor(
      dplyr::case_when(
      is.na(htn_rx2) ~ 0,
      TRUE ~ htn_rx2
    ),
    levels = c(0,1),
    labels=c("No htn rx", "Htn rx")
    ),
    abx_rx2 = factor(
      dplyr::case_when(
      is.na(abx_rx2) ~ 0,
      TRUE ~ abx_rx2
    ),
    levels = c(0,1),
    labels=c("No antibiotics", "On antibiotics")
    ),
    diabetes_rx2 = factor(
      dplyr::case_when(
      is.na(diabetes_rx2) ~ 0,
      TRUE ~ diabetes_rx2
    ),
    levels = c(0,1),
    labels=c("No diabetes rx", "Diabetes rx")
    ),
    sex2 = factor(
      sex, 
      levels = c(0,1),
      labels=c("male", "female")
      ),
    race2 <- factor(
      race, 
      levels = c(1,2),
      labels=c("white", "black")
      ),
    exam2 = factor(
      exam, 
      levels = c(1,2,3),
      labels =c("exam 1", "exam 2", "exam 3")
      )
  )
                          
#----------------------------
#-----Make Taxonomy
#----------------------------
taxonomy.data <- MILES_Taxonomy
row.names(taxonomy.data) <- taxonomy.data$".otu"
taxonomy.data$".otu" <- NULL

#Feature data
feature.data.count <- MILES_OTU_Count
names(feature.data.count) <- ifelse(startsWith(names(feature.data.count), "2"), paste("X", names(feature.data.count), sep=""), names(feature.data.count))

##Make for longitudinal data with no missing

feature.data.longitudinal.count <- as.data.frame(feature.data.count)
feature.data.longitudinal.count <- feature.data.longitudinal.count[,which(names(feature.data.longitudinal.count) %in% all_data_CMMRID)]
feature.data.longitudinal.count <-  as.matrix(feature.data.longitudinal.count)

meta.data$CMMR_ID2 <- ifelse(startsWith(meta.data$CMMR_ID, "2"), paste("X", meta.data$CMMR_ID, sep=""), meta.data$CMMR_ID)
meta.data.longitudinal <- meta.data[which(meta.data$milesid %in% all_data_milesid),] 

OTU = phyloseq::otu_table(as.matrix(feature.data.count), taxa_are_rows = TRUE)
TAX = phyloseq::tax_table(as.matrix(taxonomy.data))
samples = phyloseq::sample_data(meta.data.longitudinal)
  
Phyloseq_MILES_Counts <- phyloseq::phyloseq(OTU, TAX, samples)

#----------------------------
#-----Make Taxonomy
#----------------------------

MILES_Shannon_div <- phyloseq::estimate_richness(Phyloseq_MILES_Counts, split = TRUE, measure = "Shannon") |>
  tibble::rownames_to_column(var = "CMMR_ID2") |>
  dplyr::mutate(
    CMMR_ID2 = factor(CMMR_ID2)
  )

meta.data.2 <- phyloseq::sample_data(Phyloseq_MILES_Counts) |> 
 unclass() |>
 data.frame() |>
 dplyr::left_join(MILES_Shannon_div, by = dplyr::join_by(CMMR_ID2)) |>
 reshape2::melt(measure.vars = "Shannon",
                variable.name = "diversity_measure",
                value.name = "Shannon_diversity")

MILES_Simpson_div <- phyloseq::estimate_richness(Phyloseq_MILES_Counts, split = TRUE, measure = "InvSimpson")|>
  tibble::rownames_to_column(var = "CMMR_ID2") |>
  dplyr::mutate(
    CMMR_ID2 = factor(CMMR_ID2)
  )

meta.data.2 <- meta.data.2 %>%
 unclass() %>%
 data.frame() %>%
  dplyr::left_join(
    MILES_Simpson_div, by = dplyr::join_by(CMMR_ID2)
    ) |>
 reshape2::melt(measure.vars = "InvSimpson",
                variable.name = "diversity_measure2",
                value.name = "InvSimpson_diversity")

MILES_Observed_div <- phyloseq::estimate_richness(Phyloseq_MILES_Counts, split = TRUE, measure = "Observed")|>
  tibble::rownames_to_column(var = "CMMR_ID2") |>
  dplyr::mutate(
    CMMR_ID2 = factor(CMMR_ID2)
  )

meta.data.2 <- meta.data.2 |>
 unclass() |>
 data.frame() |>
 dplyr::left_join(
   MILES_Observed_div, 
   by = dplyr::join_by(CMMR_ID2) 
   ) |> 
 reshape2::melt(measure.vars = "Observed",
                variable.name = "diversity_measure3",
                value.name = "ObservedOTU_diversity"
 ) |>
  dplyr::mutate(
    PA  = modMetminwk + vigMetminwk 
  )

list(
    meta.data2 = meta.data.2
    
)
  }