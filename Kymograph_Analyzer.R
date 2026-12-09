
# Kymograph Analyzer
# Written by: Laurel Kastner
# Created on: 12/09/26
#
# This code combines kymograph measurements, calculates useful
# mitochondrial motility and size-change metrics, and generates graphs.

library(tidyverse)
library(ggpubr)

# Create results folder if it does not already exist
dir.create("results", showWarnings = FALSE)

# neuropil glia analysis

# Import KymoButler summary CSV files
files <- list.files(
  path = "data/motility",
  pattern = "\\.csv$",
  full.names = TRUE
)

combined_raw <- files %>%
  map_dfr(~ read_csv(.x, skip = 1) %>%
            mutate(filename = basename(.x)))

# Remove false-positive tracks with displacement <= 14 um
combined <- combined_raw %>%
  filter(`track total displacement [um]` > 14)

# Assign treatment groups based on filename
combined <- combined %>%
  mutate(treatment = case_when(
    str_detect(filename, regex("mivacurium", ignore_case = TRUE)) ~ "Mivacurium",
    str_detect(filename, regex("tricaine", ignore_case = TRUE)) ~ "Tricaine"
  ))

# Compare total displacement between treatments
ggplot(data = combined, aes(x = treatment, y = `track total displacement [um]`)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.5) +
  ggtitle("Distance Traveled by Treatment") +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Mivacurium", "Tricaine")),
    label = "p"
  ) +
  theme_classic()

# Compare average mitochondrial velocity
ggplot(data = combined, aes(x = treatment, y = `Av frame2frame velocity [um/sec]`)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.5) +
  ggtitle("Average Velocity by Treatment") +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Mivacurium", "Tricaine")),
    label = "p"
  ) +
  scale_y_log10() +
  theme_classic()

# Calculate mobile fraction for each input file
file_counts <- combined_raw %>%
  group_by(filename) %>%
  summarise(
    total_points = n(),
    points_over_14 = sum(`track total displacement [um]` > 14, na.rm = TRUE)
  )

file_counts <- file_counts %>%
  mutate(treatment = case_when(
    str_detect(filename, regex("mivacurium", ignore_case = TRUE)) ~ "Mivacurium",
    str_detect(filename, regex("tricaine", ignore_case = TRUE)) ~ "Tricaine"
  ))

file_counts <- file_counts %>%
  mutate(mobileFraction = points_over_14 / total_points)

# Graph mobile fraction
ggplot(data = file_counts, aes(x = treatment, y = mobileFraction)) +
  geom_boxplot() +
  geom_jitter(width = 0.15, alpha = 0.5) +
  ggtitle("Mobile Fraction by Treatment") +
  stat_compare_means(
    method = "wilcox.test",
    comparisons = list(c("Mivacurium", "Tricaine")),
    label = "p"
  ) +
  scale_y_log10() +
  theme_classic()

# Save motility analysis tables
write_csv(file_counts, "results/file_counts.csv")
write_csv(combined, "results/combined_data.csv")


#Radial Glia Analysis:

# Set input directories
tricaine_folder <- "data/tricaine_length"
miv_folder <- "data/mivacurium_length"

# Load Tricaine length measurements
tricaine_files <- list.files(
  path = tricaine_folder,
  pattern = "\\.csv$",
  full.names = TRUE
)

tricaine_data <- tricaine_files %>%
  lapply(read_csv, show_col_types = FALSE) %>%
  bind_rows(.id = "mitochondrion") %>%
  mutate(
    mitochondrion = paste("Tricaine", mitochondrion)
  )

# Load Mivacurium length measurements
miv_files <- list.files(
  path = miv_folder,
  pattern = "\\.csv$",
  full.names = TRUE
)

miv_data <- miv_files %>%
  lapply(read_csv, show_col_types = FALSE) %>%
  bind_rows(.id = "mitochondrion") %>%
  mutate(
    mitochondrion = paste("Mivacurium", mitochondrion)
  )

# Combine both treatment groups
all_mitos <- bind_rows(tricaine_data, miv_data)

# Calculate fold change for each mitochondrion
mito_fold_change <- all_mitos %>%
  group_by(mitochondrion) %>%
  arrange(Y, .by_group = TRUE) %>%
  summarise(
    initial_length = first(Length),
    final_length = last(Length),
    fold_change = final_length / initial_length,
    treatment = if_else(
      str_detect(first(mitochondrion), "Tricaine"),
      "Tricaine",
      "Mivacurium"
    )
  )

# Graph mitochondrial fold change
ggplot(mito_fold_change, aes(
  x = treatment,
  y = fold_change,
  fill = treatment
)) +
  geom_boxplot(alpha = 0.4, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 3) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  stat_compare_means(
    comparisons = list(c("Tricaine", "Mivacurium")),
    method = "wilcox.test",
    label = "p.format"
  ) +
  labs(
    title = "Mitochondrial Size Fold Change",
    x = "Treatment",
    y = "Fold change in mitochondrial length"
  ) +
  theme_classic() +
  theme(legend.position = "none")

# Calculate magnitude of mitochondrial size change
mito_fold_change <- mito_fold_change %>%
  mutate(
    magnitude_change = abs(log2(fold_change))
  )

# Summarize magnitude of size changes by treatment
mito_fold_change %>%
  group_by(treatment) %>%
  summarise(
    median_change = median(magnitude_change),
    mean_change = mean(magnitude_change),
    number_of_mitos = n()
  )

# Graph magnitude of mitochondrial size change
ggplot(mito_fold_change, aes(
  x = treatment,
  y = magnitude_change,
  fill = treatment
)) +
  geom_boxplot(alpha = 0.4, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 3) +
  stat_compare_means(
    comparisons = list(c("Tricaine", "Mivacurium")),
    method = "wilcox.test",
    label = "p.format"
  ) +
  labs(
    title = "Magnitude of Mitochondrial Size Change",
    x = "Treatment",
    y = "Absolute log2 fold change"
  ) +
  theme_classic() +
  theme(legend.position = "none")

