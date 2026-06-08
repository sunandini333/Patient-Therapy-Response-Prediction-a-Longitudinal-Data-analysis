getwd()
setwd('C://Users//kkart//Desktop//PBD_CD')

library(vegan)
library(beanplot)
library(dplyr)
library(stringr)

metadata <- read.csv("pbd_copy_filtered.csv", check.names = FALSE)
row_ids <- sub("_.*$", "", rownames(PBD_CD_SpeciesProf))
PBD_CD_SpeciesProf_Filtered <- PBD_CD_SpeciesProf[row_ids %in% metadata$`Trial no.`, ]

# Optional: Check how many rows were removed
print(paste("Original rows:", nrow(PBD_CD_SpeciesProf)))
print(paste("Filtered rows:", nrow(PBD_CD_SpeciesProf_Filtered)))

### 1. DATA PREPROCESSING & SORTING ###

# Ensure we are using the filtered species profile
species_prof_final <- PBD_CD_SpeciesProf_Filtered

# 1.1 Match Metadata and Species Profile
# Extract ID (e.g., "CD1") from "CD1_B"
row_ids <- str_extract(rownames(species_prof_final), "^[^_]+")
# Filter metadata to match available species rows
metadata_final <- metadata[metadata$`Trial no.` %in% row_ids, ]
# Remove duplicates in metadata (since metadata has 1 row per patient, but species has 2)
metadata_final <- metadata_final[!duplicated(metadata_final$`Trial no.`), ]
rownames(metadata_final) <- metadata_final$`Trial no.`

# 1.2 Ordering the samples properly (Critical for Paired Tests)
# We need to ensure CD1_B is immediately followed by CD1_F, or sort two lists identically
base_ids <- str_extract(rownames(species_prof_final), "^[^_]+")
is_followup <- grepl("_F$", rownames(species_prof_final))

# Sort by Patient ID then by Timepoint (B then F)
sorted_order <- order(base_ids, is_followup)
species_prof_sorted_final <- species_prof_final[sorted_order, ]

### 2. NORMALIZATION ###

# Normalization of Species Profile (TSS - Total Sum Scaling)
# Used for Shannon and Pielou
species_prof_tss <- species_prof_sorted_final / rowSums(species_prof_sorted_final)
species_prof_tss[is.na(species_prof_tss)] <- 0

### 3. ALPHA DIVERSITY CALCULATIONS ###

# A. Shannon diversity 
shannon_index <- diversity(species_prof_tss, index = "shannon")

# B. Pielou Evenness index
calculate_pielou <- function(abundance) {
  H <- diversity(abundance, index = "shannon") 
  S <- sum(abundance > 0)                      
  if (S > 1) {
    E <- H / log(S)                           
  } else {
    E <- NA                              
  }
  return(E)
}

# Apply row-wise
pielou_index <- apply(species_prof_tss, 1, calculate_pielou)

# C. Chao1 Index
# Note: Chao1 requires INTEGERS (Rounding as per your reference)
chao_species_profile <- as.data.frame(lapply(species_prof_sorted_final, round))
rownames(chao_species_profile) <- rownames(species_prof_sorted_final)

# Calculate Chao1 (extracting "S.chao1")
chao1_index <- round(estimateR(chao_species_profile)["S.chao1", ], 2)

### 4. DATAFRAME CONSTRUCTION ###

diversity_df <- data.frame(
  shannon = shannon_index,
  pielou = pielou_index,
  chao1 = chao1_index
)

# Extract Metadata info from rownames
diversity_df$PatientID <- str_extract(rownames(diversity_df), "^[^_]+")
diversity_df$time_point <- ifelse(grepl("_F$", rownames(diversity_df)), "follow_up", "baseline")

# Create a dummy "category" column for the beanplot (Since we just have one group of patients)
diversity_df$category <- "All_Patients" 

alpha_diversity_df <- diversity_df


#####################BOXPLOT################

library(ggplot2)
library(tidyr)
library(dplyr)

# 1. Update Labels (Baseline -> B, Follow-up -> F)
# We update the dataframe directly so the plot inherits these names
plot_df <- alpha_diversity_df
plot_df$time_point <- factor(plot_df$time_point, 
                             levels = c("baseline", "follow_up"), 
                             labels = c("B", "F"))

# 2. Calculate P-values & Y-positions for Labels
# We need a separate dataframe to tell ggplot where to put the "p=0.05" text
metrics <- c("shannon", "pielou", "chao1")
ann_list <- list()

for (m in metrics) {
  # Run Test (B vs F)
  res <- wilcox.test(plot_df[plot_df$time_point == "B", m],
                     plot_df[plot_df$time_point == "F", m],
                     paired = TRUE, exact = FALSE)
  
  # Format P-value
  p_txt <- paste0("p = ", format.pval(res$p.value, digits = 2))
  
  # Find max y-value to position the text above the highest box/dot
  max_y <- max(plot_df[[m]], na.rm = TRUE)
  
  # Store in a list
  ann_list[[m]] <- data.frame(
    Metric = m,
    Value = max_y,  # We will add a small buffer in the plot
    Label = p_txt
  )
}
# Combine into one annotation dataframe
ann_text <- do.call(rbind, ann_list)

# 3. Prepare Long Data for Plotting
long_data <- plot_df %>%
  select(PatientID, time_point, shannon, pielou, chao1) %>%
  pivot_longer(cols = c(shannon, pielou, chao1), 
               names_to = "Metric", 
               values_to = "Value")

# 4. Generate the Plot
metric_names <- c(
  "shannon" = "Shannon Index",
  "pielou" = "Pielou Evenness",
  "chao1" = "Chao1 Index"
)

ggplot(long_data, aes(x = time_point, y = Value, fill = time_point)) +
  # Boxplot & Dots
  geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.5) +
  geom_jitter(width = 0.1, size = 1.5, alpha = 0.6) +
  geom_line(aes(group = PatientID), color = "gray50", alpha = 0.3) +
  
  # Add P-value Text
  # We use 'data = ann_text' to place specific labels in specific panels
  geom_text(data = ann_text, aes(x = 1.5, y = Value * 1.1, label = Label), 
            inherit.aes = FALSE, size = 3.5) +
  
  # Faceting
  facet_wrap(~Metric, scales = "free_y", labeller = as_labeller(metric_names)) +
  
  # Colors & Theme
  scale_fill_manual(values = c("B" = "gold", "F" = "cornflowerblue")) +
  theme_bw() +
  labs(title = "Alpha Diversity: Baseline vs Follow-up", y = "Score", x = NULL) +
  theme(
    legend.position = "none",
    # Reduced Font Sizes:
    strip.text = element_text(size = 9, face = "bold"), # Title of each box (Shannon, etc.)
    axis.text.x = element_text(size = 10, face = "bold"), # B and F labels
    plot.title = element_text(size = 11, hjust = 0.5)
  )