#!/usr/bin/env python

import loompy as lp
import argparse
import os

def combine_loom_files(input_files, output_file):
    """
    Combine multiple loom files into a single loom file.

    Args:
        input_files (list): List of paths to input loom files
        output_file (str): Path to the output combined loom file
    """
    # Check if input files exist
    for file in input_files:
        if not os.path.exists(file):
            raise FileNotFoundError(f"Input file not found: {file}")

    # Create output directory if it doesn't exist
    output_dir = os.path.dirname(output_file)
    if output_dir and not os.path.exists(output_dir):
        os.makedirs(output_dir, exist_ok = True)

    # Combine the loom files
    print(f"Combining {len(input_files)} loom files...")
    lp.combine(input_files, output_file)
    print(f"Successfully combined loom files into: {output_file}")

def main():
    parser = argparse.ArgumentParser(description='Combine multiple loom files into a single file')
    parser.add_argument('--input', '-i', nargs='+', required=True,
                      help='Input loom files to combine')
    parser.add_argument('--output', '-o', required=True,
                      help='Output loom file path')

    args = parser.parse_args()

    try:
        combine_loom_files(args.input, args.output)
    except Exception as e:
        print(f"Error: {str(e)}")
        exit(1)

if __name__ == "__main__":
    main()
