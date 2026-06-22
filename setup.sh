#!/bin/bash
# MIS Design installation script for Linux / WSL2
set -e

echo "Installing MIS Design..."

# Install system dependencies (Ubuntu/Debian)
# sudo apt-get update && sudo apt-get install -y python3 python3-pip

# Create conda environment (optional)
# mamba create -n mis-design python=3.11 -y
# mamba activate mis-design

# Install the package
pip install -e .

# Download AlphaFold2 params if not present
if [ ! -f params/done.txt ]; then
    echo "Downloading AlphaFold2 parameters..."
    mkdir -p params
    # Users must download AF2 params from https://github.com/google-deepmind/alphafold
    echo "Place AlphaFold2 params in ./params/ and touch params/done.txt"
fi

echo ""
echo "MIS Design installed."
echo "Run 'mis-design' to start the interactive CLI."
echo ""
echo "External tools required before running:"
echo "  - RFdiffusion (set rfdiffusion_path)"
echo "  - ColabDesign (set colabdesign_path)"
echo "  - AlphaFold2 params (in ./params/)"
