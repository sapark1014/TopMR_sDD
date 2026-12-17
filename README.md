# TopMR & sDD: Topological Malignant Region and Signed Distance-Density Analysis

A computational framework for spatial analysis of tumor microenvironments using topological data analysis (TDA) and spatial metrics. This tool identifies **Topological Malignant Region (TopMR)** and computes **signed distance-density (sDD)** features to characterize malignant-immune cell interactions in point cloud data.

---

## Table of Contents

1. [Overview](#overview)
2. [Key Features](#key-features)
3. [Installation](#installation)
4. [Project Structure](#project-structure)
5. [Pipeline Workflow](#pipeline-workflow)
6. [Usage](#usage)
   - [Basic Usage](#basic-usage)
   - [Custom Input/Output Paths](#custom-inputoutput-paths)
   - [Multiple Phenotype Pairs](#multiple-phenotype-pairs)
   - [Custom Phenotype Mapping](#custom-phenotype-mapping)
7. [Input Data Format](#input-data-format)
8. [Output Files](#output-files)
9. [Computational Details](#computational-details)
10. [Citation](#citation)
11. [License](#license)
12. [Contact](#contact)

---

## Overview

This repository implements the TopMR-sDD spatial analysis method for characterizing tumor microenvironments. The method:

1. **TopMR Detection**: Uses persistent homology to identify topologically significant malignant cell regions
2. **Spatial Feature Extraction**: Computes signed distance and density maps for analyzing immune cell distributions relative to TopMR boundaries
3. **sDD Analysis**: Generates signed distance-density diagrams and extracts quantitative spatial features

---

## Key Features

- **Topological Data Analysis (TDA)**: Identifies persistent homological features in malignant cell distributions
- **Fast Marching Method (FMM)**: Computes signed distance fields from TopMR boundaries
- **Kernel Density Estimation**: Calculates spatial density maps of malignant cells
- **Principal Component Analysis**: Extracts low-dimensional representations of sDD distributions
- **Batch Processing**: Analyzes multiple samples automatically
- **Flexible Phenotype Mapping**: Supports custom cell type classifications

---

## Installation

### Prerequisites

- Python 3.8+
- Required packages:

```bash
pip install numpy pandas matplotlib scipy scikit-learn gudhi opencv-python scikit-fmm --break-system-packages
```

### Clone Repository

```bash
git clone https://github.com/sapark1014/TopMR_sDD.git
cd TopMR_sDD
```

---

## Project Structure

```
TopMR_sDD/
├── main_all.py                          # Main entry point for complete pipeline
├── functions/
│   ├── batch_TopMR.py                   # Batch processing for TopMR analysis
│   ├── compute_TopMR.py                 # Core TopMR computation
│   ├── TDA.py                           # Topological data analysis functions
│   ├── dist.py                          # Distance map computation (FMM)
│   ├── feature.py                       # Feature extraction (density, sDD)
│   ├── PCA_DistDen.py                   # PCA analysis of sDD features
│   ├── QuadtreeNode.py                  # Quadtree spatial indexing
│   ├── save_as_fig.py                   # Visualization utilities
│   ├── vis_sim_comp.py                  # Simplicial complex visualization
│   ├── uni_const.py                     # Global constants and parameters
│   └── phenotype_mapping.json           # Default phenotype mapping
├── aggregate_data_comparison/           # Example input data (optional)
└── result_TopMR/                        # Output directory (created automatically)
```

---

## Pipeline Workflow

The complete analysis pipeline consists of two main stages:

```
Input Data (TSV files)
    ↓
┌─────────────────────────────────────────┐
│  Stage 1: TopMR Analysis                │
│  (batch_TopMR.py)                       │
│                                         │
│  1. Load cell coordinates by phenotype  │
│  2. Compute persistent homology         │
│  3. Identify TopMR                      │
│  4. Calculate signed distance maps      │
│  5. Compute density maps                │
│  6. Generate sDD planes                 │
│  7. Save features and visualizations    │
└─────────────────────────────────────────┘
    ↓
┌─────────────────────────────────────────┐
│  Stage 2: PCA Analysis                  │
│  (PCA_DistDen.py)                       │
│                                         │
│  1. Aggregate sDD features              │
│  2. Perform PCA on the sDD plane        │
│  3. Extract principal components        │
│  4. Save feature tables                 │
└─────────────────────────────────────────┘
    ↓
Output: Feature tables, visualizations, distance/density maps
```

---

## Usage

### Basic Usage

Run the complete pipeline with default settings:

```bash
python main_all.py --all
```

This will:
- Process all `.txt` files in `aggregate_data_comparison/`
- Analyze `Malignant` vs `MP` (CD163+) cell interactions
- Save results to `result_TopMR/`

---

### Cell Diameter Configuration

The analysis uses cell diameter to automatically configure spatial parameters. The default is 25 pixels, but this can be customized:
```bash
python main_all.py --all --cell_diameter 30
```

**Parameters affected by cell diameter:**
- `LENGTH_LIMIT` = 2 × cell_diameter (triangle edge length threshold)
- `kernel_window_size` = 8 × cell_diameter (density estimation kernel)

**Example for different cell sizes:**
```bash
# Default (DLBCL malignant cells, ~25 μm)
python main_all.py --all --cell_diameter 25

# Small cells 
python main_all.py --all --cell_diameter 15

# Large cells
python main_all.py --all --cell_diameter 30
```

**Combined with other options:**
```bash
python main_all.py --all \
    --cell_diameter 20 \
    --phenotype_pairs "Malignant:MP,Malignant:CD8+ T" \
    --input_dir my_data \
    --output_dir my_results
```

---

### Custom Input/Output Paths

Specify custom directories:

```bash
python main_all.py --all \
    --input_dir /path/to/your/data \
    --output_dir /path/to/save/results
```

---

### Multiple Phenotype Pairs

Analyze multiple phenotype combinations:

```bash
# Single pair
python main_all.py --all --phenotype_pairs "Malignant:MP"

# Multiple pairs (comma-separated)
python main_all.py --all --phenotype_pairs "Malignant:MP,Malignant:CD8+ T,Malignant:CD8- T"
```

**Format**: `Source:Target` where:
- `Source`: Region-forming phenotype (typically malignant cells)
- `Target`: Phenotype for which spatial distribution is analyzed

---

### Custom Phenotype Mapping

Use a custom JSON file to map display names to column values:

```bash
python main_all.py --all --phenotype_mapping custom_mapping.json
```

**Example `custom_mapping.json`:**

```json
{
    "Malignant": "PAX5+",
    "CD8+ T": "CD3+CD8+",
    "CD8- T": "CD3+CD8-",
    "MP": "CD163+"
}
```

---

### Advanced: Running Stages Independently

**Stage 1 only (TopMR Analysis):**

```bash
python functions/batch_TopMR.py \
    --input_dir aggregate_data_comparison \
    --output_dir result_TopMR \
    --phenotype_pairs "Malignant:MP"
```

**Stage 2 only (PCA Analysis):**

```bash
python functions/PCA_DistDen.py \
    --root_dir result_TopMR \
    --label_src Malignant \
    --save_figures True
```

---

## Input Data Format

Input files must be **tab-separated values (TSV)** with the following required columns:

| Column Name         | Description                          | Example    |
|---------------------|--------------------------------------|------------|
| `Cell X Position`   | X-coordinate of cell centroid        | 12345.67   |
| `Cell Y Position`   | Y-coordinate of cell centroid        | 23456.78   |
| `Phenotype`         | Cell phenotype label                 | PAX5+      |

**Example file structure:**

```
Cell X Position    Cell Y Position    Phenotype
16989.23          43294.56           PAX5+
17012.45          43301.89           CD163+
17034.67          43315.12           CD3+CD8+
...
```

**File naming convention:**

```
Reads all `.txt` files from input_dir
```

Example: `116_[16989,43294].txt`

---

## Output Files

For each sample and phenotype pair, the following files are generated:

### Visualization Files

```
result_TopMR/
└── <SampleID>/
    └── <Source>_<Target>/
        ├── ptcloud.png                      # Point cloud visualization
        ├── <Source>.png                     # Simplicial complex overlay
        ├── mask.png                         # TopMR mask
        ├── dist.png                         # Signed distance map
        ├── distance.png                     # Distance map with boundaries
        ├── <Source>_DistMap_<Target>.png    # Distance map + target cells
        ├── <Source>_DenMap_<Target>.png     # Density map + target cells
        ├── dist_vs_den.png                  # sDD scatter plot
        ├── pca_plot.png                     # PCA visualization
        ├── barcode.png                      # Persistence barcode
        └── diagram.png                      # Persistence diagram
```

### Feature Files

```
result_TopMR/
└── <SampleID>/
    └── <Source>_<Target>/
        ├── dist_vs_den_feature.txt          # Raw sDD coordinates
        └── feature_table.txt                # PCA features and statistics
```

**feature_table.txt format:**

| Column      | Description                              |
|-------------|------------------------------------------|
| Sample ID   | Sample identifier                        |
| mean x      | Mean signed distance                     |
| mean y      | Mean density                             |
| e1 x, e1 y  | First principal component (vector)       |
| e2 x, e2 y  | Second principal component (vector)      |
| ptx_min     | Minimum signed distance                  |
| ptx_max     | Maximum signed distance                  |

---

## Computational Details

### Cell Diameter

Configurable via `--cell_diameter` (default: 25 pixels). This parameter should match the average diameter of cells in your images. In the current implementation, **1 pixel = 1 μm** (micrometer). 

### Topological Resolution

The topological resolution parameter `ε` is automatically computed as:

```
ε = 3 × √(A / N)
```

where:
- `A` = total area of the image
- `N` = number of malignant cells

### Distance Computation

Signed distance `d(x)` is computed using the Fast Marching Method:

```
d(x) = { -dist(x, ∂R)  if x ∈ R
       {  dist(x, ∂R)  if x ∉ R
       {  0            if x ∈ ∂R
```

where:
- `R` = TopMR
- `∂R` = boundary of TopMR
- `dist(x, ∂R)` = Euclidean distance to boundary

### Density Estimation

Density `ρ(x)` is computed using Gaussian kernel density estimation:

```
ρ(x) = Σᵢ K_σ(||x - xᵢ||)
```

where:
- `K_σ` = Gaussian kernel with bandwidth `σ = 40` pixels (In the case of DLBCL described in the manuscript, σ = 0.2 × 4 × φ)
- `xᵢ` = malignant cell positions

---

## Citation

If you use this code in your research, please cite:

Park, S. A., Gurnari, D., Dłotko, P., Kim, Y. & Hahn, J. Spatial analysis of malignant-immune cell interactions in the tumor microenvironment using topological data analysis. *npj Syst. Biol. Appl.* **12**, 141 (2026). https://doi.org/10.1038/s41540-026-00763-7

```bibtex
@article{park2026spatial,
  title={Spatial analysis of malignant-immune cell interactions in the tumor microenvironment using topological data analysis},
  author={Park, Seol Ah and Gurnari, Davide and D{\l}otko, Pawe{\l} and Kim, Yongsoo and Hahn, Jooyoung},
  journal={npj Systems Biology and Applications},
  volume={12},
  pages={141},
  year={2026},
  doi={10.1038/s41540-026-00763-7}
}
```

---

## License

This code is released under the MIT License. See [LICENSE](LICENSE).

---

## Contact

For questions or issues, please:
- Open an issue on GitHub
- Contact: standup1014@gmail.com, seol.park@stuba.sk

---

## Troubleshooting

### Common Issues

**Issue 1: `ModuleNotFoundError: No module named 'gudhi'`**

Solution:
```bash
pip install gudhi --break-system-packages
```

**Issue 2: `FileNotFoundError: [Errno 2] No such file or directory`**

Solution: Ensure input files are in TSV format with required columns (`Cell X Position`, `Cell Y Position`, `Phenotype`).

**Issue 3: Empty output folders**

Solution: Check that:
1. Phenotype labels in `--phenotype_pairs` match those in your phenotype mapping
2. Input files contain cells with the specified phenotypes

---

## Acknowledgments

This work uses the following open-source libraries:
- [GUDHI](https://gudhi.inria.fr/) for topological data analysis
- [scikit-fmm](https://github.com/scikit-fmm/scikit-fmm) for fast marching method
- [scikit-learn](https://scikit-learn.org/) for PCA analysis
