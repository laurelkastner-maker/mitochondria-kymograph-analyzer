# Mitochondria Kymograph Analyzer

**Author:** Laurel Kastner  
**Created:** December 9, 2026  
**Language:** R

## Project Overview
This repository contains an R-based analysis pipeline for quantifying mitochondrial movement and changes in mitochondrial length using kymograph-derived measurements.

The pipeline is designed to analyze mitochondrial behavior in radial glial projections and compare experimental treatment groups, currently Mivacurium and Tricaine.

The code processes CSV files generated from kymograph analysis, combines measurements across multiple samples, calculates quantitative metrics, performs statistical comparisons, and generates visualizations.

The analysis is divided into two main workflows:

1. **Mitochondrial motility analysis:** Quantifies mitochondrial displacement, velocity, and mobile fraction.
2. **Mitochondrial size-change analysis:** Quantifies changes in mitochondrial length over time and compares the magnitude of size changes between treatments.

## Repository Contents

The repository currently contains:

- `Kymograph_Analyzer.R`: Main R script containing the analysis pipeline.
- `README.md`: Project description, data requirements, and instructions for running the analysis.
- `.gitattributes`: Git configuration file.

Input data and generated results are not currently included in the GitHub repository.

## Data Sources and Input Requirements

The pipeline uses experimentally generated mitochondrial kymograph measurements.

Input files are CSV summary files exported from KymoButler following kymograph analysis.

Each CSV contains measurements for individual mitochondrial tracks. The first row contains kymograph metadata rather than column headers, so it is skipped during import.

Multiple CSV files are combined into a single dataset. Original filenames are retained to identify individual samples and assign treatment groups.


The second workflow uses CSV files containing mitochondrial length measurements over time.

Separate datasets are used for Tricaine-treated and Mivacurium-treated samples. Each file contains measurements of mitochondrial length at successive time points.

The data are organized by individual mitochondria to calculate changes in length over the measurement period.

