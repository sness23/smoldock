# SmolDock Development Summary

## Project Overview

SmolDock is a Python CLI tool that provides an end-to-end pipeline for computational drug discovery:

1. **Protein Folding**: Predict 3D structure from amino acid sequence using Boltz-1
2. **Ligand Preparation**: Convert SMILES to 3D structures with ionization/tautomer enumeration using Gypsum-DL
3. **Molecular Docking**: Dock ligands to proteins using DiffDock

This project was created to provide a streamlined workflow for taking a protein sequence and a small molecule (in SMILES format) through the complete process of structure prediction and molecular docking.

## Technology Selection

After extensive research into available tools (documented in `docs/RESEARCH.md`), the following were selected for "best accuracy":

### Protein Structure Prediction: Boltz-1
- **Why**: State-of-the-art accuracy, commercially permissive MIT license
- **Alternatives considered**: AlphaFold3 (restrictive license), ESMFold (faster but less accurate), Chai-1 (new, less proven)
- **Trade-off**: Slower than ESMFold but more accurate

### Ligand Preparation: Gypsum-DL
- **Why**: Comprehensive enumeration of protonation states, tautomers, and stereoisomers
- **Alternatives considered**: RDKit (simpler), OpenBabel (less comprehensive)
- **Key feature**: pH-dependent ionization state prediction

### Molecular Docking: DiffDock
- **Why**: State-of-the-art blind docking without requiring binding site specification
- **Alternatives considered**: AutoDock Vina (traditional, requires binding site), GNINA (CNN-based scoring)
- **Key feature**: Works on entire protein without pocket specification

## Architecture

```
smoldock/
├── pyproject.toml              # Package configuration with dependencies
├── .gitignore                  # Git ignore patterns
├── README.md                   # User documentation
├── smoldock/
│   ├── __init__.py             # Package init, version info
│   ├── cli.py                  # Click CLI with 4 commands
│   ├── pipeline.py             # Main orchestration logic
│   ├── folding/
│   │   ├── __init__.py
│   │   └── boltz.py            # Boltz-1 wrapper
│   ├── ligand/
│   │   ├── __init__.py
│   │   └── gypsum.py           # Gypsum-DL wrapper
│   ├── docking/
│   │   ├── __init__.py
│   │   └── diffdock.py         # DiffDock wrapper
│   └── utils/
│       ├── __init__.py
│       └── io.py               # File I/O helpers
├── tests/                      # Unit tests (52 tests)
│   ├── test_folding.py
│   ├── test_ligand.py
│   ├── test_docking.py
│   ├── test_pipeline.py
│   └── test_utils.py
└── docs/
    ├── RESEARCH.md             # Tool research and comparison
    └── DEVELOPMENT.md          # This file
```

## Component Details

### 1. Protein Folding (`smoldock/folding/boltz.py`)

Uses **Boltz-1** for structure prediction via the `boltz` CLI.

**Key Functions:**

```python
def fold_protein(
    sequence: str,
    output_dir: Path,
    use_msa_server: bool = True,
    recycling_steps: int = 10,
    diffusion_samples: int = 200,
) -> FoldingResult:
    """
    Fold a protein sequence using Boltz-1.

    Args:
        sequence: Amino acid sequence (e.g., "MKTIIALSYIFCLVFA...")
        output_dir: Directory for output files
        use_msa_server: Use ColabFold MSA server (recommended)
        recycling_steps: Number of recycling iterations
        diffusion_samples: Number of diffusion samples (affects quality)

    Returns:
        FoldingResult with:
        - cif_path: Path to CIF structure file
        - pdb_path: Path to converted PDB file
        - ptm_score: Predicted TM score (0-1, higher is better)
        - plddt_mean: Mean per-residue confidence
    """
```

**Process:**
1. Creates YAML input file for Boltz
2. Runs `boltz predict` with MSA server
3. Finds CIF output in `boltz_results_<name>/predictions/<name>/`
4. Converts CIF to PDB using BioPython
5. Parses confidence metrics from JSON

### 2. Ligand Preparation (`smoldock/ligand/gypsum.py`)

Uses **Gypsum-DL** Python API directly for 3D structure generation.

**Key Functions:**

```python
def prepare_ligand(
    smiles: str,
    output_dir: Path,
    name: str = "ligand",
    min_ph: float = 7.0,
    max_ph: float = 7.8,
    pka_precision: float = 0.1,
    max_variants: int = 5,
    thoroughness: int = 10,
    separate_files: bool = True,
) -> LigandResult:
    """
    Convert SMILES to 3D structures with ionization/tautomer enumeration.

    Args:
        smiles: SMILES string (e.g., "CC(=O)Oc1ccccc1C(=O)O" for aspirin)
        output_dir: Directory for output files
        min_ph/max_ph: pH range for ionization states
        max_variants: Maximum conformers to generate
        thoroughness: Conformer search thoroughness (1-100)

    Returns:
        LigandResult with:
        - input_smiles: Original SMILES
        - sdf_files: List of generated SDF files
        - num_variants: Number of variants generated
    """
```

**Process:**
1. Writes SMILES to input file (format: `SMILES name`)
2. Calls Gypsum-DL Python API with parameters
3. Filters output to exclude `gypsum_dl_params.sdf` metadata file
4. Returns list of actual ligand SDF files

### 3. Molecular Docking (`smoldock/docking/diffdock.py`)

Uses **DiffDock** via conda environment for GPU-accelerated docking.

**Key Functions:**

```python
def dock_ligand(
    protein_pdb: Path,
    ligand_sdf: Path,
    output_dir: Path,
    samples_per_complex: int = 10,
    inference_steps: int = 20,
    actual_steps: int = 19,
    conda_env: str = "diffdock",
) -> DockingResult:
    """
    Dock a ligand to a protein using DiffDock.

    Args:
        protein_pdb: Path to protein PDB file
        ligand_sdf: Path to ligand SDF file
        samples_per_complex: Number of poses to generate
        inference_steps: Diffusion inference steps
        conda_env: Name of conda environment with DiffDock

    Returns:
        DockingResult with:
        - poses: List of DockingPose objects
        - best_pose: Top-ranked pose by confidence
    """
```

**Process:**
1. Validates DIFFDOCK_PATH environment variable
2. Detects conda environment availability
3. Runs `inference.py` via `conda run`
4. Parses confidence scores from output filenames
5. Returns ranked poses

### 4. Pipeline Orchestration (`smoldock/pipeline.py`)

Coordinates all three steps with skip options.

```python
def run_pipeline(
    protein_sequence: str,
    smiles: str,
    output_dir: Path,
    config: PipelineConfig = None,
    skip_folding: Path = None,
    skip_ligand_prep: Path = None,
) -> PipelineResult:
    """
    Run complete fold -> prepare -> dock pipeline.

    Args:
        protein_sequence: Amino acid sequence
        smiles: SMILES string for ligand
        output_dir: Base output directory
        config: Pipeline configuration options
        skip_folding: Path to existing PDB to skip folding
        skip_ligand_prep: Path to existing SDF to skip ligand prep
    """
```

## CLI Commands

```bash
# Install the package
pip install -e .

# Full pipeline - fold protein, prepare ligand, dock
smoldock dock --sequence "MKTIIALSYIFCLVFA..." --smiles "CCO" --output ./results/

# With configuration options
smoldock dock \
  --sequence "MKTII..." \
  --smiles "CC(=O)Oc1ccccc1C(=O)O" \
  --output ./results/ \
  --ph-min 6.5 \
  --ph-max 8.0 \
  --samples 20

# Skip folding with pre-computed structure
smoldock dock \
  --smiles "CCO" \
  --output ./results/ \
  --skip-folding existing_protein.pdb

# Skip ligand prep with pre-computed conformer
smoldock dock \
  --sequence "MKTII..." \
  --output ./results/ \
  --skip-ligand-prep existing_ligand.sdf

# Individual steps
smoldock fold --sequence "MKTII..." --output ./protein/
smoldock fold --sequence "MKTII..." --output ./protein/ --no-msa  # Skip MSA (not recommended)

smoldock prepare --smiles "CCO" --output ./ligand/
smoldock prepare --smiles "CCO" --output ./ligand/ --ph-min 6.5 --ph-max 8.0

smoldock dock-only --protein protein.pdb --ligand ligand.sdf --output ./docking/
```

## Environment Setup

### Prerequisites

1. **Python 3.10+**
2. **CUDA-capable GPU** (8GB+ VRAM recommended for DiffDock)
3. **Conda** (for DiffDock environment)

### Installation

```bash
# Clone and install smoldock
git clone <repository>
cd smoldock
pip install -e .

# Clone DiffDock
git clone https://github.com/gcorso/DiffDock.git ~/DiffDock

# Set environment variables
export DIFFDOCK_PATH=~/DiffDock
export CONDA_EXE=/path/to/anaconda3/bin/conda
```

### DiffDock Conda Environment

DiffDock requires its own conda environment with specific dependencies:

```bash
# Create environment from DiffDock's environment.yml
cd ~/DiffDock
conda env create -f environment.yml

# Or install manually
conda create -n diffdock python=3.10
conda activate diffdock
pip install torch torchvision --index-url https://download.pytorch.org/whl/cu121
pip install torch_geometric torch-scatter torch-sparse torch-cluster \
    -f https://data.pyg.org/whl/torch-2.1.0+cu121.html
pip install e3nn fair-esm networkx scikit-learn torchmetrics prody
pip install pyyaml numpy scipy pandas
```

**Important:** If you have `esm` 3.0.0 installed in `~/.local/lib/python3.10/site-packages/`, remove it as it conflicts with `fair-esm` 2.0.0 that DiffDock requires:

```bash
rm -rf ~/.local/lib/python3.10/site-packages/esm*
```

## Bug Fixes Applied During Development

### 1. Confidence Score Regex (diffdock.py)

**Problem:** Regex pattern `r"confidence(-?[\d.]+)"` captured trailing period before `.sdf` extension.

**Example:** Filename `rank1_confidence0.95.sdf` was parsed as confidence `0.95.` (with period).

**Solution:** Changed to `r"confidence(-?\d+\.?\d*)"` which properly handles decimal numbers.

```python
# Before (buggy)
match = re.search(r"confidence(-?[\d.]+)", filename)

# After (fixed)
match = re.search(r"confidence(-?\d+\.?\d*)", filename)
```

### 2. Gypsum-DL Integration (gypsum.py)

**Problem:** Running `gypsum_dl` as subprocess failed with "command not found" even when installed.

**Root cause:** Gypsum-DL doesn't install a shell command, only a Python module.

**Solution:** Changed from subprocess to direct Python API:

```python
# Before (didn't work)
subprocess.run(["gypsum_dl", "--source", ...])

# After (works)
from gypsum_dl.Start import prepare_molecules
prepare_molecules(args)
```

### 3. SMILES File Format (io.py)

**Problem:** Gypsum-DL expects SMILES files in format `SMILES name` but code wrote `name SMILES`.

**Symptoms:** Only `gypsum_dl_params.sdf` (metadata) was created, no actual ligand files.

**Solution:** Fixed `write_smiles_file()`:

```python
# Before (wrong order)
f.write(f"{name} {smiles}\n")

# After (correct order)
f.write(f"{smiles} {name}\n")
```

### 4. Gypsum Output Filtering (gypsum.py)

**Problem:** The `gypsum_dl_params.sdf` file (metadata only) was being returned as a ligand file.

**Solution:** Filter out metadata file when collecting outputs:

```python
sdf_files = sorted(
    f for f in output_dir.glob("*.sdf")
    if f.name != "gypsum_dl_params.sdf"
)
```

### 5. Boltz Output Directory (boltz.py)

**Problem:** Code expected output at `predictions/<name>/` but Boltz creates `boltz_results_<name>/predictions/<name>/`.

**Solution:** Updated path logic to check the correct location:

```python
# Boltz creates output in boltz_results_<input_stem>/ directory
input_stem = yaml_path.stem
predictions_dir = output_dir / f"boltz_results_{input_stem}" / "predictions" / input_stem

# Fall back to older directory structure if not found
if not predictions_dir.exists():
    predictions_dir = output_dir / "predictions" / input_stem
```

### 6. Conda Executable Path (diffdock.py)

**Problem:** `conda` is a shell function, not an executable. Subprocess calls failed with "Permission denied".

**Solution:** Use `$CONDA_EXE` environment variable which points to actual executable:

```python
conda_exe = os.environ.get("CONDA_EXE", "conda")
cmd = [conda_exe, "run", "-n", conda_env, "--no-capture-output"] + cmd
```

### 7. ESM Package Conflict

**Problem:** `esm` 3.0.0 (newer ESM3 package) in user site-packages conflicts with `fair-esm` 2.0.0 that DiffDock requires. Python was importing the wrong package.

**Symptoms:** Import errors about missing modules like `esm.models.esm3`, `biotite.structure.io.npz`.

**Solution:** Remove conflicting package:

```bash
rm -rf ~/.local/lib/python3.10/site-packages/esm*
```

## Test Coverage

52 unit tests covering all modules:

### test_folding.py
- YAML creation with correct structure
- Boltz command building
- CIF to PDB conversion
- Confidence metric parsing
- Error handling for missing files

### test_ligand.py
- Successful ligand preparation
- Input file creation
- pH parameter passing
- Max variants configuration
- Failure handling
- Output file detection

### test_docking.py
- DiffDock path validation
- Confidence parsing from filenames
- Results directory finding
- Pose ranking by confidence
- Error handling

### test_pipeline.py
- Full pipeline execution
- Skip folding option
- Skip ligand prep option
- Output directory structure creation
- Summary generation

### test_utils.py
- Directory creation (ensure_dir)
- SMILES file writing
- FASTA file reading
- SDF file finding

Run tests:
```bash
pytest tests/ -v
pytest tests/ -v --tb=short  # Shorter output
pytest tests/test_ligand.py -v  # Single file
```

## Output Structure

```
results/
├── protein/
│   ├── input.yaml                    # Boltz input configuration
│   ├── boltz_results_input/
│   │   ├── predictions/
│   │   │   └── input/
│   │   │       ├── input_model_0.cif           # Best structure
│   │   │       └── confidence_input_model_0.json
│   │   ├── msa/                      # MSA data
│   │   └── processed/                # Processed features
│   └── protein.pdb                   # Converted PDB (used for docking)
├── ligand/
│   ├── input.smi                     # Original SMILES
│   ├── ligand__input1.sdf            # Generated 3D conformer
│   ├── ligand__input2.sdf            # Additional variant (if any)
│   └── gypsum_dl_params.sdf          # Metadata (not a ligand)
├── docking/
│   └── variant_0/
│       └── complex_0/
│           ├── rank1_confidence0.95.sdf   # Best pose
│           ├── rank2_confidence0.82.sdf   # Second best
│           └── ...
└── summary.json                      # Pipeline results summary
```

### Summary JSON Format

```json
{
  "timestamp": "2026-01-10T08:45:53.210240",
  "input": {
    "protein_sequence": "GIQSYCTPPYSVLQDPPQPVV",
    "protein_length": 21,
    "smiles": "CC(=O)Oc1ccccc1C(=O)O"
  },
  "config": {
    "use_msa_server": true,
    "min_ph": 7.0,
    "max_ph": 7.8,
    "docking_samples": 10
  },
  "results": {
    "folding": {
      "pdb_path": "results/protein/protein.pdb",
      "ptm_score": 0.259,
      "plddt_mean": 75.5
    },
    "ligand_variants": 2,
    "docking_runs": 2,
    "best_poses": [
      {
        "ligand": "results/ligand/ligand__input1.sdf",
        "pose": "results/docking/variant_0/complex_0/rank1.sdf",
        "confidence": 0.95,
        "rank": 1
      }
    ]
  }
}
```

## Known Limitations

1. **GPU Memory**: DiffDock requires significant GPU memory (~8GB+ VRAM). Will fail with "CUDA out of memory" on smaller GPUs or when GPU is in use by other processes.

2. **Boltz MSA Server**: Requires internet access to ColabFold MSA server. For offline use, pre-computed MSAs must be provided.

3. **Conda Environment**: DiffDock must run in its own conda environment due to specific dependency versions.

4. **Single Ligand**: Currently processes one ligand at a time. Batch processing would require parallelization.

5. **No Pocket Specification**: DiffDock does blind docking on entire protein. For known binding sites, alternative docking tools might be more efficient.

## Future Improvements

- [ ] Batch processing for multiple ligands
- [ ] Async/parallel docking for multiple variants
- [ ] Visualization output (PyMOL scripts, 3Dmol.js)
- [ ] Support for alternative folding (ESMFold for speed, AlphaFold3 when available)
- [ ] Support for alternative docking (AutoDock Vina with binding site)
- [ ] Docker container for reproducible environment
- [ ] Web interface
- [ ] Progress bars for long-running operations

## Development Timeline

This project was developed in a single session with the following progression:

1. **Research Phase**: Evaluated protein folding options (AlphaFold, ESMFold, Boltz-1, Chai-1), ligand preparation tools (RDKit, Gypsum-DL), and docking methods (AutoDock Vina, GNINA, DiffDock)

2. **Design Phase**: Created implementation plan prioritizing accuracy over speed, selecting Boltz-1 + Gypsum-DL + DiffDock

3. **Implementation Phase**: Built core modules, CLI interface, and pipeline orchestration

4. **Testing Phase**: Created 52 unit tests, encountered and fixed 7 bugs

5. **Integration Testing**: Verified protein folding, ligand preparation, and docking individually, then as pipeline

## Acknowledgments

- **Boltz-1**: MIT License, from the Boltz team
- **Gypsum-DL**: Apache 2.0 License, from Durrant Lab
- **DiffDock**: MIT License, from Corso et al.
