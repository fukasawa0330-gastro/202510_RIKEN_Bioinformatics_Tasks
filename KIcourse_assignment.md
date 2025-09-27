

```r
##202510 RIKEN

##Task4
# 1. Square root of 10
sqrt(10)
```

```
## [1] 3.162278
```

```r
# 2. Logarithm base 2 of 32
log2(32)
```

```
## [1] 5
```

```r
# 3. Sum of numbers from 1 to 1000
sum(1:1000)
```

```
## [1] 500500
```

```r
# 4. Sum of even numbers from 2 to 1000
sum(seq(2, 1000, by = 2))
```

```
## [1] 250500
```

```r
# 5. Number of pairwise comparisons among 100 genes (combinations)
choose(100, 2)
```

```
## [1] 4950
```

```r
# 6. Number of permutations choosing 3 genes from 100
factorial(100) / factorial(97)
```

```
## [1] 970200
```

```r
##Task5
# 1. Load built-in CO2 dataset
data(CO2)
head(CO2)
```

```
## Grouped Data: uptake ~ conc | Plant
##   Plant   Type  Treatment conc uptake
## 1   Qn1 Quebec nonchilled   95   16.0
## 2   Qn1 Quebec nonchilled  175   30.4
## 3   Qn1 Quebec nonchilled  250   34.8
## 4   Qn1 Quebec nonchilled  350   37.2
## 5   Qn1 Quebec nonchilled  500   35.3
## 6   Qn1 Quebec nonchilled  675   39.2
```

```r
# 2. Check documentation of CO2 dataset
# ?CO2
# → Data from an investigation of CO2 uptake. Columns include Plant, Type, Treatment, conc, uptake.

# 3. Compare average and median CO2 uptake between Quebec and Mississippi
library(dplyr)
CO2 %>%
  group_by(Type) %>%
  summarise(
    mean_uptake = mean(uptake),
    median_uptake = median(uptake)
  )
```

```
## # A tibble: 2 × 3
##   Type        mean_uptake median_uptake
##   <fct>             <dbl>         <dbl>
## 1 Quebec             33.5          37.2
## 2 Mississippi        20.9          19.3
```

```r
##Task6
# 1. Function to compute ratio of mean to median
mean_median_ratio <- function(x) {
  mean(x) / median(x)
}

# 2. Function to compute mean after removing min and max
mean_trimmed <- function(x) {
  x_sorted <- sort(x)
  mean(x_sorted[-c(1, length(x_sorted))])
}

# 3. Explanation of pipe usage (within 300 characters, no spaces)
pipe_explanation <- "Pipes(%>%)makecodecleanandreadablebychainingoperations,butshouldnotbeusedforcomplicatedorambiguouslogic."

# 4. Explanation of usefulness of apply-family functions (within 300 characters, no spaces)
apply_explanation <- "applyfamilyfunctionsallowefficientrow/column-wiseoperationsonmatricesorlists,reducingloopingneeds."

##Task7
# Load magic_guys.csv and inspect
library(ggplot2)
magic <- read.csv("/home/naoto.f/Riken/magic_guys.csv")
glimpse(magic)
```

```
## Rows: 100
## Columns: 4
## $ uniqId  <chr> "p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p9", "p10", "p11", "p12", "p13", "p14", "p15", "p16", "p17"…
## $ species <chr> "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jedi", "jed…
## $ length  <dbl> 174.6, 252.2, 229.8, 176.2, 213.3, 112.5, 67.1, 228.7, 153.2, 101.7, 131.0, 180.2, 203.8, 110.8, 168.0, 115.…
## $ weight  <dbl> 71.3, 70.8, 70.7, 80.4, 82.0, 64.2, 71.8, 75.0, 74.3, 72.8, 70.5, 82.8, 57.3, 80.3, 60.0, 80.3, 82.2, 74.1, …
```

```r
# Base R histogram for each species
hist(
  magic$length[magic$species == "jedi"],
  main = "Height Distribution - Jedi",
  xlab = "Height (cm)", col = "skyblue", breaks = 20
)
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-1.png)

```r
hist(
  magic$length[magic$species == "sith"],
  main = "Height Distribution - Sith",
  xlab = "Height (cm)", col = "lightpink", breaks = 20
)
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-2.png)

```r
# Boxplot of height by species using ggplot2
ggplot(magic, aes(x = species, y = length, fill = species)) +
  geom_boxplot() +
  labs(title = "Height Boxplot by Species", x = "Species", y = "Height (cm)") +
  theme_minimal()
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-3.png)

```r
# Save histogram plot in PNG/PDF/SVG formats
p <- ggplot(magic, aes(x = length, fill = species)) +
  geom_histogram(alpha = 0.6, position = "identity", bins = 30) +
  labs(title = "Histogram of Height", x = "Height (cm)", y = "Count") +
  theme_minimal()

ggsave("hist_plot.png", plot = p, width = 6, height = 4, dpi = 300)
ggsave("hist_plot.pdf", plot = p, width = 6, height = 4)
ggsave("hist_plot.svg", plot = p, width = 6, height = 4)

# File format usage:
# - png: Suitable for slides or web
# - pdf: Suitable for papers or high-resolution printing
# - svg: Editable vector format (can be adjusted in Illustrator, etc.)

# Load and process microarray data
expr <- read.table(
  "/home/naoto.f/Riken/microarray_data.tab",
  header = TRUE,
  sep = "\t",
  row.names = NULL,
  check.names = FALSE
)

# Count and plot missing values per gene
na_per_gene <- rowSums(is.na(expr))
hist(na_per_gene, main = "Missing Values per Gene", xlab = "Number of NA", col = "tomato")
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-4.png)

```r
# Identify genes with >10% missing values and impute with row mean
threshold <- 0.1
high_na <- expr[rowSums(is.na(expr)) > ncol(expr) * threshold, ]

library(dplyr)
expr_imputed <- expr %>%
  mutate(across(where(is.numeric), ~ ifelse(is.na(.), mean(., na.rm = TRUE), .)))


# Visualize CO2 uptake by concentration and treatment
ggplot(CO2, aes(x = conc, y = uptake, color = Type)) +
  geom_point() +
  geom_smooth(method = "lm") +
  facet_wrap(~Treatment) +
  labs(title = "CO2 Uptake by Concentration", x = "CO2 Concentration", y = "Uptake") +
  theme_minimal()
```

```
## `geom_smooth()` using formula = 'y ~ x'
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-5.png)

```r
##Task8
# Load tidybiology and datasets
# devtools::install_github("hirscheylab/tidybiology")
library(tidybiology)
library(ggplot2)
library(dplyr)

data("chromosome")
data("proteins")

# a. Summary stats for variations, coding genes, and miRNAs
chromosome %>%
  summarise(
    mean_var   = mean(variations),
    median_var = median(variations),
    max_var    = max(variations),
    
    mean_gene   = mean(protein_codinggenes),
    median_gene = median(protein_codinggenes),
    max_gene    = max(protein_codinggenes),
    
    mean_mirna   = mean(mi_rna),
    median_mirna = median(mi_rna),
    max_mirna    = max(mi_rna)
  )
```

```
## # A tibble: 1 × 9
##   mean_var median_var  max_var mean_gene median_gene max_gene mean_mirna median_mirna max_mirna
##      <dbl>      <dbl>    <dbl>     <dbl>       <dbl>    <int>      <dbl>        <dbl>     <int>
## 1 6484572.    6172346 12945965      850.         836     2058       73.2           75       134
```

```r
# b. Distribution of chromosome sizes (mm and base pairs)
ggplot(chromosome, aes(x = length_mm)) +
  geom_histogram(bins = 15, fill = "steelblue", color = "black") +
  labs(title = "Distribution of Chromosome Lengths (mm)", x = "Length (mm)", y = "Count") +
  theme_minimal()
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-6.png)

```r
ggplot(chromosome, aes(x = basepairs)) +
  geom_histogram(bins = 15, fill = "darkorange", color = "black") +
  scale_x_log10() +
  labs(title = "Distribution of Chromosome Size (Base Pairs)", x = "Base pairs (log10)", y = "Count") +
  theme_minimal()
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-7.png)

```r
# c. Correlation between chromosome size and gene/miRNA count
ggplot(chromosome, aes(x = basepairs, y = protein_codinggenes)) +
  geom_point(color = "forestgreen", size = 3) +
  geom_smooth(method = "lm", color = "black") +
  labs(title = "Protein Coding Genes vs Chromosome Size", x = "Base pairs", y = "Protein coding genes") +
  theme_light()
```

```
## `geom_smooth()` using formula = 'y ~ x'
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-8.png)

```r
ggplot(chromosome, aes(x = basepairs, y = mi_rna)) +
  geom_point(color = "purple", size = 3) +
  geom_smooth(method = "lm", color = "black") +
  labs(title = "miRNAs vs Chromosome Size", x = "Base pairs", y = "miRNAs") +
  theme_light()
```

```
## `geom_smooth()` using formula = 'y ~ x'
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-9.png)

```r
# d. Summary and visualization of protein length and mass
proteins %>%
  summarise(
    mean_length  = mean(length),
    median_length = median(length),
    max_length    = max(length),
    
    mean_mass  = mean(mass),
    median_mass = median(mass),
    max_mass    = max(mass)
  )
```

```
## # A tibble: 1 × 6
##   mean_length median_length max_length mean_mass median_mass max_mass
##         <dbl>         <dbl>      <dbl>     <dbl>       <dbl>    <dbl>
## 1        557.           414      34350    62061.      46140.  3816030
```

```r
ggplot(proteins, aes(x = length, y = mass)) +
  geom_point(alpha = 0.6, color = "dodgerblue", size = 2) +
  geom_smooth(method = "lm", se = FALSE, color = "black") +
  labs(title = "Protein Length vs Mass", x = "Protein Length", y = "Protein Mass") +
  theme_bw(base_size = 13)
```

```
## `geom_smooth()` using formula = 'y ~ x'
```

![plot of chunk unnamed-chunk-1](figure/unnamed-chunk-1-10.png)

