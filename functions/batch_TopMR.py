import os
import pandas as pd
from compute_TopMR import run_analysis
import argparse
import json
import sys
import uni_const

def load_phenotype_mapping(mapping_file):
    """
    Load phenotype mapping from JSON file
    
    Args:
        mapping_file: Path to JSON file containing phenotype mapping
        
    Returns:
        Dictionary mapping display names to column values
    """
    with open(mapping_file, 'r') as f:
        mapping = json.load(f)
    return mapping

def main(input_dir="aggregate_data_comparison", 
         output_dir="result_TopMR", 
         phenotype_pairs=None,
         phenotype_mapping_file=None):
    """
    Main function for batch TopMR analysis
    
    Args:
        input_dir: Input folder containing data files
        output_dir: Output folder for results
        phenotype_pairs: List of tuples, e.g., [("Malignant", "MP")]
        phenotype_mapping_file: Path to JSON file with phenotype mapping
    """
    
    # Default phenotype pairs if not specified
    if phenotype_pairs is None:
        phenotype_pairs = [("Malignant", "MP")]
    
    # Load phenotype mapping
    if phenotype_mapping_file is None:
        # Default mapping
        phenotype_mapping = {
            "Malignant": "PAX5+",
            "CD8+ T": "CD3+CD8+",
            "CD8- T": "CD3+CD8-",
            "MP": "CD163+"
        }
    else:
        phenotype_mapping = load_phenotype_mapping(phenotype_mapping_file)
    
    print(f"Using phenotype mapping: {phenotype_mapping}")
    
    # Get script directory and set up output path
    script_dir = os.path.dirname(os.path.abspath(__file__))
    parent_dir = os.path.dirname(script_dir)
    
    # Handle relative/absolute paths
    if not os.path.isabs(input_dir):
        input_folder = os.path.join(parent_dir, input_dir)
    else:
        input_folder = input_dir
        
    if not os.path.isabs(output_dir):
        output_root = os.path.join(parent_dir, output_dir)
    else:
        output_root = output_dir
    
    os.makedirs(output_root, exist_ok=True)

    # Get list of input files
    file_list = [f for f in os.listdir(input_folder) if f.endswith(".txt")]
    
    print(f"Processing {len(file_list)} files from {input_folder}")

    for fname in file_list:
        df = pd.read_csv(os.path.join(input_folder, fname), sep="\t")

        # Extract coordinates for each phenotype using the mapping
        phenos = {}
        for display_name, column_value in phenotype_mapping.items():
            coords = df[df["Phenotype"] == column_value][["Cell X Position", "Cell Y Position"]].dropna().values
            phenos[display_name] = coords
            print(f"  {display_name} ({column_value}): {len(coords)} cells")

        # Prepare result folder
        sample_name = fname.replace(".txt", "")
        base_folder = os.path.join(output_root, sample_name)
        os.makedirs(base_folder, exist_ok=True)

        # Analyze each combination (skip if empty)
        for p1, p2 in phenotype_pairs:
            if p1 not in phenos or p2 not in phenos:
                print(f"SKIP {sample_name} {p1}-{p2} (phenotype not found in mapping)")
                continue
                
            pts1 = phenos[p1]
            pts2 = phenos[p2]
            
            if len(pts1) == 0 or len(pts2) == 0:
                print(f"SKIP {sample_name} {p1}-{p2} (empty)")
                continue
                
            subfolder = os.path.join(base_folder, f"{p1}_{p2}")
            run_analysis(pts1, pts2, subfolder, label_1=p1, label_2=p2)
            print(f"Completed: {sample_name} [{p1} vs {p2}]")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Batch TopMR analysis on multiple samples"
    )
    
    parser.add_argument(
        "--input_dir",
        type=str,
        default="aggregate_data_comparison",
        help="Input folder containing data files"
    )
    
    parser.add_argument(
        "--output_dir",
        type=str,
        default="result_TopMR",
        help="Output folder for results"
    )
    
    parser.add_argument(
        "--phenotype_pairs",
        type=str,
        default="Malignant:MP", 
        help="Phenotype pairs to analyze. Format: 'Source1:Target1,Source2:Target2'"  
    )
    
    parser.add_argument(
        "--phenotype_mapping",
        type=str,
        default=None,
        help="Path to JSON file containing phenotype mapping (optional)"
    )
    
    parser.add_argument(
        "--cell_diameter",
        type=float,
        default=25.0,
        help="Average cell diameter in pixels (default: 25)"
    )
    
    args = parser.parse_args()
    
    if args.cell_diameter != 25.0:
        print(f"\n[Parameter Configuration]")
        uni_const.set_cell_diameter(args.cell_diameter)
    
    # Parse phenotype pairs
    pairs = []
    for pair_str in args.phenotype_pairs.split(','):
        try:
            p1, p2 = pair_str.strip().split(':')
            pairs.append((p1.strip(), p2.strip()))
        except ValueError:
            print(f"Error: Invalid pair format '{pair_str}'")
            print("Expected format: 'Phenotype1:Phenotype2'")
            print("Example: 'Malignant:MP' or 'Malignant:CD8+ T'")
            sys.exit(1)
    
    main(
        input_dir=args.input_dir,
        output_dir=args.output_dir,
        phenotype_pairs=pairs,
        phenotype_mapping_file=args.phenotype_mapping
    )