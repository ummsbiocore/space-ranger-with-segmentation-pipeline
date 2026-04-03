#!/usr/bin/env python3

import argparse
from pathlib import Path
import scanpy as sc

def merge_h5ads(input_files: list[Path], output_file: Path) -> None:
    """
    Merge multiple H5AD files into one.

    Args:
        input_files (list[Path]): List of input H5AD file paths.
        output_file (Path): Output file path for the merged H5AD.
    """
    adatas = [sc.read_h5ad(str(file)) for file in input_files]
    combined = adatas[0].concatenate(*adatas[1:])
    combined.write(output_file)
    print(f"Merged H5AD saved to {output_file}")

def parse_args() -> argparse.Namespace:
    """
    Parse command-line arguments.

    Returns:
        argparse.Namespace: Parsed arguments.
    """
    parser = argparse.ArgumentParser(
        description="Merge multiple H5AD files into one."
    )
    parser.add_argument(
        "-i", "--input", 
        nargs="+", 
        type=Path, 
        required=True, 
        help="Input H5AD file paths."
    )
    parser.add_argument(
        "-o", "--output", 
        type=Path, 
        required=True, 
        help="Output file path for the merged H5AD."
    )
    return parser.parse_args()

def main() -> None:
    """
    Main function to execute the script.
    """
    args = parse_args()
    
    # Ensure all input files exist
    for file in args.input:
        if not file.exists():
            raise FileNotFoundError(f"Input file not found: {file}")
    
    # Create output directory if it doesn't exist
    args.output.parent.mkdir(parents=True, exist_ok=True)
    
    merge_h5ads(args.input, args.output)

if __name__ == "__main__":
    main()
