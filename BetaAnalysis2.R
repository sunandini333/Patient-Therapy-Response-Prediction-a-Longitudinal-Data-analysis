#download all the packages
library(vegan)
library(ade4)
library(dplyr)
library(stringr)
library(tibble)
#species profile has 46 rows i.e. 23 subjects 
species <- read.csv("pdb_species_profile.csv", row.names = 1, check.names = FALSE)
#meta also has 23 same subjects 
meta    <- read.csv("pbd_copy_filtered_2.csv", row.names = 1, check.names = FALSE)
#creating new sample meta data to filterout our main tasks to do
sample_meta <- data.frame(
  SampleID = rownames(species),
  Patient  = sub("_[BF]$", "", rownames(species)),
  Time     = ifelse(grepl("_B$", rownames(species)), "Baseline", "Followup")
)

# Attach FCP correctly with sample_meta
sample_meta$FCP <- ifelse(
  sample_meta$Time == "Baseline",
  meta[sample_meta$Patient, "FCP_b"],
  meta[sample_meta$Patient, "FCP_final"]
)

rownames(sample_meta) <- sample_meta$SampleID
#Converts the column Time from character ("Baseline", "Followup") into a factor (categorical variable).
sample_meta$Time <- factor(sample_meta$Time)

#PERMANOVA cannot handle missing values 
keep <- !is.na(sample_meta$FCP)
keep #2 rows having NA values 
species <- species[keep, ] #only 44 entries now
sample_meta <- sample_meta[keep, ] #only 44 entries now


#expressed as relative abundance
species_tss <- species / rowSums(species)
#Replaceing NA values with 0 bcz Distance methods (Bray–Curtis, Kendall) cannot work with NA
species_tss[is.na(species_tss)] <- 0

#meta and species both have same number of entries 44, 21 subject with both B&F and 2 suject only with B
identical(rownames(species_tss), rownames(sample_meta))



#Baseline------- bray
base_idx <- sample_meta$Time == "Baseline"
base_idx
species_base <- species_tss[base_idx, ] #taking out baseline from SP

dim(species_base)
meta_base <- sample_meta[base_idx, ] #taking out baseline from MD
meta_base
dim(meta_base) #all 23 patients has baseline values
bray_base <- vegdist(species_base, method = "bray")
adonis2(bray_base ~ FCP, data = meta_base)


#Baseline------- kendal
kendall_base <- as.dist(1 - cor(t(species_base), method = "kendall"))
adonis2(kendall_base ~ FCP, data = meta_base)




#Follow-up----------- braay
follow_idx <- sample_meta$Time == "Followup"
species_follow <- species_tss[follow_idx, ]
dim(species_follow)
meta_follow <- sample_meta[follow_idx, ]
dim(meta_follow) # 21 patient has Follow up FCP values
bray_follow <- vegdist(species_follow, method = "bray")
adonis2(bray_follow ~ FCP, data = meta_follow)

#Follow-up----------- kendall
kendall_follow <- as.dist(1 - cor(t(species_follow), method = "kendall"))
adonis2(kendall_follow ~ FCP, data = meta_follow)


#Baseline vs Follow-up
bray_all <- vegdist(species_tss, method = "bray")
adonis2(bray_all ~ Time, data = sample_meta)
#Baseline vs Follow-up--- kendall
kendall_all <- as.dist(1 - cor(t(species_tss), method = "kendall"))
adonis2(kendall_all ~ Time, data = sample_meta)




#modified not sure#############################################
species_tss_mod<- species_tss
species_tss_mod <- subset(species_tss_mod, !rownames(species_tss_mod) %in% c("CD38_B", "CD27_B"))
#bcz they dont have both 
sample_meta_mod <- sample_meta
sample_meta_mod <- subset(sample_meta_mod, !rownames(sample_meta_mod) %in% c("CD38_B", "CD27_B"))
#Baseline vs Follow-up (modified)
bray_all <- vegdist(species_tss_mod, method = "bray")
adonis2(bray_all ~ Time, data = sample_meta_mod)
#Baseline vs Follow-up--- kendall
kendall_all <- as.dist(1 - cor(t(species_tss_mod), method = "kendall"))
adonis2(kendall_all ~ Time, data = sample_meta_mod)
#modified not sure############################################


#PBD vs CD
meta$Diet <- factor(meta$Rand_code, 
                    levels = c(1, 2),
                    labels = c("PBD", "CD"))
sample_meta$Diet <- meta[sample_meta$Patient, "Diet"]
table(sample_meta$Diet, sample_meta$Time)
#baseline and followup spliting (already done b4)
species_base <- species_tss[sample_meta$Time == "Baseline", ] 
species_follow <- species_tss[sample_meta$Time == "Followup", ]
meta_base <- sample_meta[sample_meta$Time == "Baseline", ]
meta_follow <- sample_meta[sample_meta$Time == "Followup", ]

common_patients <- intersect(meta_base$Patient, meta_follow$Patient)
common_patients #21 patiests
#making paired data for both MD and SP
species_base_paired <- species_base[meta_base$Patient %in% common_patients, ]
species_follow_paired <- species_follow[meta_follow$Patient %in% common_patients, ]
meta_base_paired <- meta_base[meta_base$Patient %in% common_patients, ]
meta_follow_paired <- meta_follow[meta_follow$Patient %in% common_patients, ]

ord_base <- order(meta_base_paired$Patient)
ord_follow <- order(meta_follow_paired$Patient)
species_base_paired <- species_base_paired[ord_base, ]
species_follow_paired <- species_follow_paired[ord_follow, ]
meta_base_paired <- meta_base_paired[ord_base, ]
meta_follow_paired <- meta_follow_paired[ord_follow, ]

identical(meta_base_paired$Patient, meta_follow_paired$Patient)

delta_species <- species_follow_paired - species_base_paired
delta_species
delta_FCP <- meta_follow_paired$FCP - meta_base_paired$FCP
delta_FCP
delta_meta <- data.frame(
  Patient = meta_base_paired$Patient,
  delta_FCP = delta_FCP,
  Diet = meta_base_paired$Diet
)

rownames(delta_meta) <- rownames(species_base_paired)
bray_delta <- vegdist(delta_species, method = "bray")
adonis2(bray_delta ~ Diet, data = delta_meta, permutations = 999)

#same done for kendal
kendall_delta <- as.dist(1 - cor(t(delta_species), method = "kendall"))
adonis2(kendall_delta ~ Diet, data = delta_meta, permutations = 999)

