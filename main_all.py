import argparse
import subprocess
import os

def run_all(input_dir, output_dir, phenotype_pairs, save_figures, phenotype_mapping, cell_diameter):
    print("\n[1] Running TopMR analysis...")
    # Pass arguments to batch_TopMR.py
    cmd = [
        "python", "functions/batch_TopMR.py",
        "--input_dir", input_dir,
        "--output_dir", output_dir,
        "--phenotype_pairs", phenotype_pairs,
        "--cell_diameter", str(cell_diameter)  # Add this
    ]
    
    # Add phenotype mapping if specified
    if phenotype_mapping:
        cmd.extend(["--phenotype_mapping", phenotype_mapping])
    
    subprocess.run(cmd, check=True)
    
    print("\n[2] Running PCA analysis for TopMR results...")
    # Pass arguments to PCA_DistDen.py
    cmd = [
        "python", "functions/PCA_DistDen.py",
        "--root_dir", output_dir,
        "--save_figures", str(save_figures)
    ]
    subprocess.run(cmd, check=True)


def main():
    parser = argparse.ArgumentParser(
        description="Unified runner for TopMR pipeline (batch_TopMR + PCA_DistDen)."
    )
    
    # Main command
    parser.add_argument(
        "--all", 
        action="store_true", 
        help="Run TopMR pipeline (batch_TopMR + PCA_DistDen)"
    )
    
    # Input/Output paths
    parser.add_argument(
        "--input_dir",
        type=str,
        default="aggregate_data_comparison",
        help="Input folder containing data files (default: aggregate_data_comparison)"
    )
    
    parser.add_argument(
        "--output_dir",
        type=str,
        default="result_TopMR",
        help="Output folder for results (default: result_TopMR)"
    )
    
    # Phenotype analysis options
    parser.add_argument(
        "--phenotype_pairs",
        type=str,
        default="Malignant:MP",
        help="Phenotype pairs to analyze, separated by comma. Format: 'Source1:Target1,Source2:Target2' (default: Malignant:MP)"
    )
    
    parser.add_argument(
        "--phenotype_mapping",
        type=str,
        default=None,
        help="Path to JSON file containing phenotype mapping (optional). If not provided, uses default mapping."
    )
    
    # Cell diameter parameter
    parser.add_argument(
        "--cell_diameter",
        type=float,
        default=25.0,
        help="Average cell diameter in pixels (default: 25). Affects LENGTH_LIMIT (2×diameter) and density kernel size (8×diameter)."
    )
    
    # Figure saving option
    parser.add_argument(
        "--save_figures",
        type=bool,
        default=True,
        help="Whether to save visualization figures (default: True)"
    )

    args = parser.parse_args()
    
    # Parse phenotype pairs
    pairs = []
    for pair_str in args.phenotype_pairs.split(','):
        p1, p2 = pair_str.strip().split(':')  
        pairs.append((p1.strip(), p2.strip()))

    if args.all:
        run_all(
            input_dir=args.input_dir,
            output_dir=args.output_dir,
            phenotype_pairs=args.phenotype_pairs,
            save_figures=args.save_figures,
            phenotype_mapping=args.phenotype_mapping,
            cell_diameter=args.cell_diameter  
        )
    else:
        print("Please specify --all to run the pipeline")
        parser.print_help()

if __name__ == "__main__":
    main()