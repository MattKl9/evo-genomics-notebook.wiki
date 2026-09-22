## Week 1: Environment Setup
- **Date:** 8/24/26
- **OS Environment:** Windows WSL Ubuntu

### Completed Tasks
- Installed Unix terminal tools and configured Conda.
- Initialized `evo-genomics-notebook` GitHub repository.






## Week 3: R & RStudio Setup, Basic R Operations, & Population Genomics Analysis
- **Date:** 9/07/26
- **OS Environment:** R and Rstudio

### Completed Tasks
- Installed Rtools
- Installed R packages for population genomic analysis
- Practed basic R code and plotting using ggplot and iris data
- Formatted data for genomic analysis
- Calculated population and locus specific genetic diversity metrics (Ho, He, Fis)
- Used principal components analysis
- Plotted PCA results

### R code 
```{r}
# install and load packages
install.packages('vcfR')
install.packages('adegenet')

library(tidyverse)
library(vcfR)
library(adegenet)


#################################################################################
# USING GGPLOT
#################################################################################
data(iris)

fig.iris.scatter = ggplot(iris, aes(x = Sepal.Length, y = Sepal.Width, color = Species))+
  geom_point()+
  theme_minimal()+
  labs(title = 'Sepal Dimensions by Iris Species',
       x = 'Sepal Length (cm)',
       y = 'Sepal Width (cm)')+
  theme(panel.grid.minor = element_blank())

fig.iris.scatter

ggsave("iris_sepal_scatter.pdf", fig.iris.scatter, width = 6, height = 4.5)



#################################################################################
# BASIC POPULATION GENETICS AND POPULATION STRUCTURE ANALYSIS
#################################################################################

# Observed Heterozygosity (Ho): The proportion of individuals in a sample that are heterozygous at a given locus.

# Expected Heterozygosity (He or Hs): The proportion of heterozygosity expected under Hardy-Weinberg Equilibrium given population allele frequencies.

# Inbreeding Coefficient (Fis): Measures the extent of individual inbreeding relative to the subpopulation, defined as Fis = (He - Ho)/He.

# Positive values indicate a deficiency of heterozygotes (inbreeding or population structure/Wahlund effect), while negative values indicate excess heterozygosity.

# Principal Component Analysis (PCA): A non-parametric dimensionality reduction technique that summarizes high-dimensional SNP allele dosage data into orthogonal axes (PCs) capturing maximal genetic variance without requiring dynamic population model assumptions (Patterson et al., 2006).


#################################################################################
# ESTIMATION OF Ho, He, Fis, and PRINCIPLE COMPONENTS ANALYSIS
#################################################################################

# using genetic data on Scutellaria saxitilis, a rare member of the mint family with a patchy distribution throughout the eastern USA. We sample populations in OH, VA, and WV

# install and load additional packages:
install.packages('hierfstat')
install.packages('ggsci')

library(vcfR)
library(adegenet)
library(hierfstat)
library(tidyverse)
library(ggsci)


### 1. Load data and Metadata alignment ###
meta = read.csv("master_metadata_scut_2026_07_27.csv", stringsAsFactors = FALSE)
vcf = read.vcfR(file.choose(), verbose = F)


# Convert VCF object to genind structure
genind_obj <- vcfR2genind(vcf)

# Align metadata sample order with VCF genind order
sample_names <- indNames(genind_obj)
meta <- meta[match(sample_names, meta$name_in_vcf), ]


?indNames

# Assign population strata
strata(genind_obj) <- data.frame(
  State = meta$state,
  Pop = meta$pop,
  Subpop = meta$subpop)

pop(genind_obj) <- meta$state


### 2. Genetic Diversity Metrics (Ho, He, Fis) ###

# Convert genind to hierfstat structure
hf_obj = genind2hierfstat(genind_obj, pop = meta$state)

# Compute basic statistics (Ho, Hs/He, Fis per locus and population)
pop_stats = basic.stats(hf_obj)

# Summarize per-population metrics
diversity_summary <- data.frame(
  State = names(colMeans(pop_stats$Ho, na.rm = TRUE)),
  Ho    = colMeans(pop_stats$Ho, na.rm = TRUE),
  He    = colMeans(pop_stats$Hs, na.rm = TRUE),
  Fis   = colMeans(pop_stats$Fis, na.rm = TRUE))

print(diversity_summary)

# estimate ho/he ratio and add as new column
diversity_summary$Ho_He_ratio = diversity_summary$Ho / diversity_summary$He

diversity_summary



### 3. Principal Components Analysis and Outlier Data Filtering ###

# Impute missing locus values with mean allele frequency for initial PCA pass
?tab
gen_imputed = tab(genind_obj, NA.method = "mean")

# Pass 1: Perform initial PCA to identify extreme outliers
?dudi.pca
pca_pass1 = dudi.pca(gen_imputed, scannf = F, nf = 2)

# Identify outliers based on PC2 coordinates (PC2 > 25 or PC2 < -10)
outliers = rownames(pca_pass1$li)[pca_pass1$li$Axis2 > 25 | pca_pass1$li$Axis2 < -10] # identify greater than 25 or less than -10

# Repeat filtering loop to catch secondary outliers driven by updated axes
genind_clean = genind_obj[!indNames(genind_obj) %in% outliers, ] # subset remove row names containing the outlier names

gen_imputed_pass2 = tab(genind_clean, NA.method = "mean")  # access allele frequencies
pca_pass2 = dudi.pca(gen_imputed_pass2, scannf = FALSE, nf = 2) # run second PCA 

# Identify any additional outlier after re-scaling
outliers_pass2 = (rownames(pca_pass2$li)[pca_pass2$li$Axis2 > 25]) # find outliers greater then 25
all_outliers = (unique(c(outliers, outliers_pass2))) # combine all unique outliers 

# Filter genind and metadata objects for final clean run
genind_clean = (genind_obj[!indNames(genind_obj) %in% all_outliers, ]) # subset remove based on all outliers

meta_clean = (meta[!meta$name_in_vcf %in% all_outliers, ]) # remove outliers from meta names in vcf

# Final PCA on cleaned dataset
gen_imputed_final = (tab(genind_clean, NA.method = "mean")) # acess allele frequencies using cleaned data from outlier removal

pca_res = (dudi.pca(gen_imputed_final, scannf = FALSE, nf = 4)) # run final PCA

# Calculate variance explained
pca_res$eig
percent_var = (pca_res$eig / sum(pca_res$eig)) * 100

# Store clean PC coordinates
meta_clean$PC1 = pca_res$li$Axis1
meta_clean$PC2 = pca_res$li$Axis2

# Print removed sample names to console for record-keeping
cat("Removed Outlier Samples:", paste(all_outliers, collapse = ", "), "\n")


### Step 4: Plot & Export Cleaned PCA Results ###

p_pca = ggplot(meta_clean, aes(x = PC1, y = PC2, fill = subpop, shape = state)) +
  geom_point(size = 3.5, stroke = 0.3, color = "black") +
  scale_shape_manual(values = c("OH" = 21, "VA" = 22, "WV" = 24)) +
  scale_fill_igv() +
  labs(
    title = "Principal Component Analysis (PCA - Outliers Removed)",
    x = paste0("PC1 (", round(percent_var[1], 1), "% Var)"),
    y = paste0("PC2 (", round(percent_var[2], 1), "% Var)"),
    fill = "Subpopulation",
    shape = "State") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank()) +
  guides(
    fill = guide_legend(override.aes = list(shape = 21, size = 3.5, color = "black")))

p_pca

# Save figure output
ggsave("Figure1_PCA_Ordination_Cleaned.pdf", p_pca, width = 8, height = 6)


### Save entire R session ###
save.image(file = "population_genomic_analysis.RData")

```



### Questions and answers from genomic analysis
1. How would you characterize these populations at the state/regional level, in terms of Ho, He, and Fis?

WV populations have the highest genetic diversity and lowest inbreeding. WV has the highest expected and observed heterozygosity, with the lowest inbreeding coefficient.
OH and VA populations are similar in observed heterozygosity, despite expected heterozygosity being higher in the VA populations. However, for both OH and VA observed
heterozygosity is much lower than expected. Consequently, they both have much higher inbreeding coefficients relative to the WV populations

2. Can you come up with some R code, on your own (use any resources at your disposal), to calculate the ratio of Ho/He? Can you then use an R command to add those values as an extra column in the table below?

```{r}
# R code used: 
diversity_summary$Ho_He_ratio = diversity_summary$Ho / diversity_summary$He

# > diversity_summary
   State         Ho         He       Fis Ho_He_ratio
OH    OH 0.03450745 0.07198302 0.4687619   0.4793832
VA    VA 0.03671553 0.08497867 0.4264113   0.4320558
WV    WV 0.05583188 0.06413520 0.1307114   0.8705342
```

3. Examine the PCA output. How would you describe the population structure of S. saxatilis, if there is any? Are there any patterns of distinctness among states or localities (subpopulations)?
There is fairly robust clustering of WV points between 4-10 for PC1, with little variation in PC2. This points to minimal differentiation between WV subpopulations, more recent shared ancestory, and less structure 
compared to the OH and VA populations. Most variation in OH and VA subpopulations is occuring across PC1, with some unfiltered outliers remaining that are creating variation in PC2. 
One OH subpopulation, OH-LV, appears distinct from most other OH subpopulations, with large variation across PC1 compared to the remaining OH subpopulations
that are heavily clustered with the WV cluster. The VA subpopulations have the most varation across both principal components, with multiple subpopulations
scattered widely compared to the clustering of WV and most OH subpopulations. This points to more genetic separation/isolation and distinct populations between 
VA populations. 





## Week 5: Reading Paper on Phylogenomic Methods 
# Barrett et al. (2016). An introduction to plant phylogenomics with a focus on palms
- **Date:** 9/22/26
- **OS Environment:** R and Rstudio
