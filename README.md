# SmolDock

Protein folding and molecular docking pipeline using state-of-the-art deep learning models.

## Overview

SmolDock provides a streamlined pipeline that:
1. **Folds proteins** from amino acid sequences using [Boltz-1](https://github.com/jwohlwend/boltz)
2. **Prepares ligands** from SMILES strings using [Gypsum-DL](https://github.com/durrantlab/gypsum_dl)
3. **Docks molecules** using [DiffDock](https://github.com/gcorso/DiffDock)

## Features

- **High accuracy**: Uses Boltz-1 (AlphaFold3-level accuracy) and DiffDock (state-of-the-art blind docking)
- **Automated enumeration**: Generates ionization states, tautomers, and conformers via Gypsum-DL
- **Blind docking**: No binding site information required
- **Simple CLI**: Easy-to-use command-line interface
- **Modular**: Run individual steps or the complete pipeline

## Installation

### Prerequisites

- Python 3.10+
- NVIDIA GPU with CUDA support (A100/H100 80GB recommended)
- [DiffDock](https://github.com/gcorso/DiffDock) installed separately

### Install SmolDock

```bash
pip install smoldock
```

Or from source:

```bash
git clone https://github.com/sness23/smoldock.git
cd smoldock
pip install -e .
```

### Install DiffDock

DiffDock must be installed separately:

```bash
# Clone DiffDock
git clone https://github.com/gcorso/DiffDock.git
cd DiffDock

# Create conda environment
conda env create -f environment.yml
conda activate diffdock

# Set environment variable
export DIFFDOCK_PATH=/path/to/DiffDock
```

Add the export to your `~/.bashrc` or `~/.zshrc` to make it permanent.

## Usage

### Full Pipeline

Run the complete fold → prepare → dock pipeline:

```bash
smoldock dock \
  --sequence "QLEDSEVEAVAKGLEEMYANGVTEDNFKNYVKNNFAQQEISSVEEELNVNISDSCVANKIKDEFFAM" \
  --smiles "CC(=O)Oc1ccccc1C(=O)O" \
  --output ./results/
```

Or with a FASTA file:

```bash
smoldock dock \
  --sequence-file protein.fasta \
  --smiles "CCO" \
  --output ./results/
```

### Individual Steps

#### Fold protein only

```bash
smoldock fold \
  --sequence "MKTIIALSYIFCLVFA..." \
  --output ./folding_results/
```

#### Prepare ligand only

```bash
smoldock prepare \
  --smiles "N[C@@H](Cc1ccc(O)cc1)C(=O)O" \
  --output ./ligand_results/ \
  --ph-min 7.0 \
  --ph-max 7.8
```

#### Dock only (pre-folded + pre-prepared)

```bash
smoldock dock-only \
  --protein protein.pdb \
  --ligand ligand.sdf \
  --output ./docking_results/ \
  --samples 20
```

### Skip Steps

Use existing structures to skip steps:

```bash
# Skip folding (use existing PDB)
smoldock dock \
  --skip-folding existing_protein.pdb \
  --smiles "CCO" \
  --output ./results/

# Skip ligand prep (use existing SDF)
smoldock dock \
  --sequence "MKTII..." \
  --skip-ligand-prep existing_ligand.sdf \
  --output ./results/
```

## Output Structure

```
results/
├── protein/
│   ├── input.yaml              # Boltz input
│   ├── protein_model_0.cif     # Boltz output
│   └── protein.pdb             # Converted PDB
├── ligand/
│   ├── input.smi               # Original SMILES
│   ├── variant_0.sdf           # Gypsum output
│   └── ...
├── docking/
│   ├── variant_0/
│   │   ├── rank1_confidence0.95.sdf
│   │   ├── rank2_confidence0.82.sdf
│   │   └── ...
│   └── ...
└── summary.json                # Combined results
```

## Configuration Options

| Option | Default | Description |
|--------|---------|-------------|
| `--no-msa` | False | Disable MSA server (faster but less accurate) |
| `--ph-min` | 7.0 | Minimum pH for ionization enumeration |
| `--ph-max` | 7.8 | Maximum pH for ionization enumeration |
| `--max-variants` | 5 | Maximum ligand variants to generate |
| `--samples` | 10 | Docking poses per ligand variant |

## Python API

```python
from smoldock import run_pipeline, PipelineConfig

config = PipelineConfig(
    use_msa_server=True,
    min_ph=7.0,
    max_ph=7.8,
    docking_samples=20,
)

result = run_pipeline(
    protein_sequence="QLEDSEVEAVAK...",
    smiles="CC(=O)Oc1ccccc1C(=O)O",
    output_dir="./results",
    config=config,
)

# Access results
print(f"Best pose: {result.best_poses[0]}")
print(f"Protein pTM: {result.folding_result.ptm_score}")
```

## Interpreting Results

### Confidence Scores (DiffDock)

DiffDock provides confidence scores that indicate prediction quality (not binding affinity):

| Score | Interpretation |
|-------|----------------|
| > 0 | High confidence |
| -1.5 to 0 | Moderate confidence |
| < -1.5 | Low confidence |

### Folding Quality (Boltz)

- **pTM score**: Predicted TM-score (0-1), higher is better
- **pLDDT**: Per-residue confidence (0-100), higher is better

## Hardware Requirements

| Configuration | GPU | Notes |
|--------------|-----|-------|
| Minimum | RTX 3080 (10GB) | Limited to smaller proteins |
| Recommended | A100 (40GB) | Full capability |
| Optimal | A100/H100 (80GB) | Large complexes supported |

## Citations

If you use SmolDock in your research, please cite:

- **Boltz-1**: Wohlwend et al. "Boltz-1: Democratizing Biomolecular Interaction Modeling"
- **DiffDock**: Corso et al. "DiffDock: Diffusion Steps, Twists, and Turns for Molecular Docking"
- **Gypsum-DL**: Ropp et al. "Gypsum-DL: an open-source program for preparing small-molecule libraries"

## License

MIT License
