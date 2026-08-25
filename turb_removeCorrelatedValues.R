
library(ggplot2)
library(tidyverse)
library(dplyr)
library(dunn.test)
library(cowplot)
library(devtools)
library(vegan)  # yes
library(car)
library(MASS)

#  import data 
turb <- read.csv("~/Dropbox/0 - NSF Timing Project 2025-27/abi-and-spencer/abi-and-spencer-paper/abi-and-spenser-paper/Turb_traits.csv")

# removes space behind fringe  
turb <- turb %>%
  mutate(Reef_area = str_trim(Reef_area))

## NMDS #######################################################################

turb <- turb %>%
  mutate(Teeth_avg = rowMeans(dplyr::select(., 
                                            Bottom_total_teeth, 
                                            Middle_total_teeth, 
                                            Top_total_teeth), 
                              na.rm = TRUE))

# filters for samples only on tops of bommies (bottoms at midreef)
turb1 <- turb %>% 
  filter(Bommie =="Top")

turb1$SA_WW <- turb1$SA_cm2/turb1$Wet_weight_g
turb1$WW_H <- turb1$Wet_weight_g/turb1$Height_cm


# excludes extreme outlier in midreef (n = 9)
traits <- turb1[-30, ]

colnames(turb1)

# traits <- turb1[, c(8:14,19,26,27,30,32, 33, 35)]
traits <- turb1[, c(10,12,13,33,35,27,26,37,38)]


# dataframe with only traits measurements
#traits <- turb1[, c(8,10,11,12,13,26,32,33,35)]


# values with only reef zones
reef <- turb1[,2]

# performs nMDS - used Euclidean as these are continuous variables (BC is more 
# commonly used with count, discrete data)
NMDS <- metaMDS(traits, k = 3, trymax = 1000, distance = "euclidean")

# converged on solution 

# prints nMDS results; stress = 0.085
NMDS

# plots stress plot; linear fit, R^2 = 0.987
stressplot(NMDS)

# extracts points from NMDS 
mds_df <- as.data.frame(NMDS$points)

# creates column group with associated reef zone
mds_df$group <- factor(turb1$Reef_area)

# function to extract ellipses using dataEllipse
ellipfunc <- function(sppname){
  dataEllipse(mds_df |> filter(group == sppname) |> pull(MDS1), 
              mds_df |> filter(group == sppname) |> pull(MDS2),
              levels= 0.50, 
              draw=FALSE)
}

# creates ellipses for each reef zone and transforms into dataframe
ellipse1 <- data.frame(ellipfunc("Crest"))
ellipse2 <- data.frame(ellipfunc("Fringe")) 
ellipse3 <- data.frame(ellipfunc("Mid")) 

# ggplot of nMDS - 50% CONFIDENCE INTERVAL  
ggplot(mds_df, aes(x = MDS1, y = MDS2, color = group)) +
  scale_color_manual(name = "Reef Zone",
                     values = c("#e9d600", "#6d006b", "#40ebe1")) +
  geom_point() +
  geom_path(data = ellipse1, aes(x = x, y = y), size = 1, col = "#e9d600") +
  geom_path(data = ellipse2, aes(x = x, y = y),size = 1,  col = "#6d006b") +
  geom_path(data = ellipse3, aes(x = x, y = y),size = 1,  col = "#40ebe1") +
  theme_minimal()

## PERMANOVA ##################################################################

# bray curtis dissimilarity used for patterns of clustering 
reef.dist <- vegdist(traits, method = "bray")
reef.result.adonis <- adonis2(reef.dist ~ turb1$Reef_area)
reef.result.adonis


## PCA all vars ########################################################################

# information: all PC have a mean of 0 and sd of 1 to standardize the data 
# performs a PCA using vegan package 
traits_pca <- rda(traits, scale = TRUE)


# Print summary 
head(summary(traits_pca))

# PC 1-3 explain 84.74% of the variance while PC 1-4 explain 92.74%
# Use the eigenvalues to determine which PC's to keep  (>1)
summary(traits_pca)

# Kaiser-Guttman Criterion:
# saves eigenvalues from PCA
# retain the PC with the eigenvalues > 1
traits.eigen <- traits_pca$CA$eig
head(traits.eigen)

# bar plot of eigenvalues with average eigenvalue line denoting which PC's are 
# worth retaining 
barplot(traits.eigen, main = "Eigenvalues", las = 2)
abline(h = mean(traits.eigen), col = "red")


legend("topright", "Average eigenvalue", lwd = 2, col = "red3",
       bty = "n")

# Scaling Types
par(mfrow = c(1, 2))
biplot(traits_pca, scaling = 1, main = "Type 1 Scaling")
biplot(traits_pca, scaling = 2, main = "Type 2 Scaling")

# gives the scores per trait characteristics 
loadings <- scores (traits_pca, display = 'species', scaling = 0)
loadings

# assigns PC scores to each sample
site_scores <- scores(traits_pca, display = "sites", scaling = 2)  # Type 2 scaling

# extracts PC scores for site (reef area) and species (functional traits)
site_scores <- scores(traits_pca, display = "sites", scaling = 2)
species_scores <- scores(traits_pca, display = "species", scaling = 2)

# Convert species into a  dataframe
species_df <- as.data.frame(species_scores)

#adds column "variable" and assigns corresponding variable to score  
species_df$Variable <- rownames(species_df)

# Create label positions with offset for clearer text labels
label_offset <- 1.2
species_df$label_x <- species_df$PC1 * label_offset
species_df$label_y <- species_df$PC2 * label_offset

# Builds data frame fore site (reef area)
site_df <- as.data.frame(site_scores)

# creates columns reef_areas and assigns corresponding reef area to each point
site_df$Reef_area <- turb1$Reef_area  

# adds column ID with replicate numbers 
site_df$SampleID <- rownames(site_df)  

site_df$Reef_area <- factor(site_df$Reef_area, 
                        levels = c("Crest", "Mid", "Fringe"))

# plots PCA with traits and groups
ggplot(site_df, aes(x = PC1, y = PC2)) +
  geom_point(aes(fill = Reef_area), shape = 23, size = 3) +
  xlim(-2,2) +
  geom_segment(data = species_df,
               aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.2, "cm")), 
               color = "black") +
  geom_text(data = species_df, 
            aes(x = label_x, y = label_y, label = Variable),
            color = "black", size = 3.5) +
  stat_ellipse(level = 0.50, aes(fill = Reef_area), 
               geom = "polygon", alpha = 0.2, show.legend = FALSE) +
  theme_minimal() +
  labs(x = "PC1", y = "PC2") +
  scale_fill_manual(name = "Reef Zone",
                    labels = c("Crest", "Mid", "Fringe"),
                    values = c("Crest" = "#E69F00", 
                               "Mid" = "#56B4E9", 
                               "Fringe" = "#009E73"))


##############################################################33

# contribution of each variable to PC1 and PC2
species_df$contrib_PC1 <- 100 * (species_df$PC1^2 / sum(species_df$PC1^2))
species_df$contrib_PC2 <- 100 * (species_df$PC2^2 / sum(species_df$PC2^2))

# long format for plotting
contrib_df <- species_df %>%
  dplyr::select(Variable, contrib_PC1, contrib_PC2) %>%
  tidyr::pivot_longer(cols = starts_with("contrib"),
                      names_to = "Axis",
                      values_to = "Contribution",
                      names_prefix = "contrib_")

# order traits by PC1 contribution so both panels match
trait_order <- species_df %>%
  arrange(desc(contrib_PC1)) %>%
  pull(Variable)

contrib_df$Variable <- factor(contrib_df$Variable, levels = trait_order)

# average expected contribution line
avg_contrib <- 100 / nrow(species_df)

p_pca <- ggplot(site_df, aes(x = PC1, y = PC2)) +
  geom_point(aes(fill = Reef_area), shape = 23, size = 3) +
  geom_segment(data = species_df,
               aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.2, "cm")),
               color = "black") +
  geom_text(data = species_df,
            aes(x = label_x, y = label_y, label = Variable),
            color = "black",
            size = 3.5) +
  stat_ellipse(aes(fill = Reef_area),
               level = 0.50,
               geom = "polygon",
               alpha = 0.2,
               show.legend = FALSE) +
  theme_minimal() +
  scale_fill_manual(name = "Reef Zone",
                    values = c("Crest" = "#E69F00",
                               "Mid" = "#56B4E9",
                               "Fringe" = "#009E73"))

## CONTRIBUTION BAR PLOT ######################################################

p_bar <- ggplot(contrib_df,
                aes(x = Variable, y = Contribution)) +
  geom_col(fill = "grey40") +
  geom_hline(yintercept = avg_contrib,
             linetype = 2,
             color = "red") +
  facet_wrap(~Axis, nrow = 1, scales = "free_y") +
  theme_minimal() +
  labs(x = NULL,
       y = "Contribution (%)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text = element_text(face = "bold"))


