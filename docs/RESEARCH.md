# Research: Protein Structure Prediction, Molecule 3D Conversion, and Molecular Docking

This document provides a comprehensive overview of available tools and options for building a pipeline that:
1. Takes a protein sequence and folds it into a 3D structure
2. Converts a SMILES string into a 3D molecular structure
3. Docks the molecule to the protein

---

## Table of Contents

1. [Protein Structure Prediction](#1-protein-structure-prediction)
2. [SMILES to 3D Conversion](#2-smiles-to-3d-conversion)
3. [Molecular Docking](#3-molecular-docking)
4. [End-to-End Pipelines](#4-end-to-end-pipelines)
5. [Recommendations](#5-recommendations)

---

## 1. Protein Structure Prediction

### Overview

Protein structure prediction has been revolutionized by deep learning models, particularly AlphaFold. The main options differ in accuracy, speed, and computational requirements.

### Comparison Table

| Tool | Accuracy (TM-score) | Speed | MSA Required | License | GPU Required |
|------|---------------------|-------|--------------|---------|--------------|
| AlphaFold 3 | Highest (~0.85+) | Slow | Yes (best results) | CC-BY-NC-SA 4.0 | Yes (A100/H100) |
| AlphaFold 2 | High (~0.85) | Slow | Yes | Apache 2.0 | Yes |
| ColabFold | High (~0.85) | Medium (40-60x faster than AF2) | Yes (MMseqs2) | MIT | Yes |
| ESMFold | Good (~0.68) | Fast (60x faster) | No | MIT | Yes |
| Boltz-1/2 | High (AF3-level) | Medium | Optional | MIT | Yes |
| Chai-1 | High (AF3-level) | Medium | Optional | Apache 2.0 | Yes |
| OmegaFold | Good | Fast | No | Apache 2.0 | Yes |

### Detailed Tool Descriptions

#### AlphaFold 3 (Google DeepMind)
- **Description**: The latest and most accurate protein structure prediction model. Can predict protein complexes with DNA, RNA, ligands, and ions.
- **Performance**: 50% improvement over previous methods for protein-molecule interactions
- **Requirements**: Linux, NVIDIA A100/H100 80GB GPU, up to 1TB disk for databases
- **Installation**: Docker-based, weights available upon request from Google
- **Limitations**: Non-commercial license (CC-BY-NC-SA 4.0), academic use requires weight request
- **Links**: [GitHub](https://github.com/google-deepmind/alphafold3) | [Installation Docs](https://github.com/google-deepmind/alphafold3/blob/main/docs/installation.md)

#### ColabFold / LocalColabFold
- **Description**: Combines MMseqs2 fast homology search with AlphaFold2. 40-60x faster than standard AlphaFold2.
- **Performance**: Comparable to AlphaFold2, enables ~1000 structures/day on single GPU
- **Requirements**: CUDA 12.1+, GPU with sufficient VRAM
- **Installation**:
  ```bash
  # Via pip
  pip install "colabfold[alphafold] @ git+https://github.com/sokrypton/ColabFold"

  # Via conda
  conda install bioconda::colabfold
  ```
- **Command Line Usage**:
  ```bash
  colabfold_search input.fasta /path/to/db msas
  colabfold_batch msas predictions
  ```
- **Links**: [GitHub](https://github.com/sokrypton/ColabFold) | [LocalColabFold](https://github.com/YoshitakaMo/localcolabfold) | [Downloads](https://colabfold.mmseqs.com/)

#### ESMFold (Meta AI)
- **Description**: Language model-based structure prediction from Meta. Does not require MSA, making it significantly faster.
- **Performance**: TM-score ~0.68; excels for orphan proteins with limited homologs
- **Best For**: Rapid screening, metagenomic analysis, sequences with limited evolutionary information
- **Requirements**: GPU with CUDA support
- **Installation**:
  ```bash
  pip install fair-esm
  ```
- **API Limitations**: 400-768 residue limit for online API, single-chain only
- **Links**: [GitHub](https://github.com/facebookresearch/esm) | [ChimeraX Tool](https://www.cgl.ucsf.edu/chimerax/docs/user/tools/esmfold.html)

#### Boltz-1 / Boltz-2 (MIT)
- **Description**: First fully open-source model matching AlphaFold3 accuracy. MIT license allows commercial use.
- **Boltz-2 Features**: Joint modeling of complex structures and binding affinities, approaches FEP accuracy at 1000x speed
- **Requirements**: GPU with CUDA and bfloat16 support (A100/H100/L40S recommended)
- **Installation**:
  ```bash
  pip install boltz
  # or from source
  git clone https://github.com/jwohlwend/boltz.git
  cd boltz && pip install .
  ```
- **Usage**:
  ```bash
  boltz predict input.yaml --out_dir predictions/
  ```
- **Links**: [GitHub](https://github.com/jwohlwend/boltz) | [Paper](https://gcorso.github.io/assets/boltz1.pdf)

#### Chai-1 (Chai Discovery)
- **Description**: Multi-modal foundation model for proteins, small molecules, DNA, RNA, and glycosylations.
- **Performance**: Matches or exceeds AlphaFold3 on many benchmarks
- **Features**: Can use experimental restraints, single-sequence mode available
- **Requirements**: Linux, Python 3.10+, GPU with CUDA and bfloat16 (A100/H100/L40S/RTX 4090)
- **Installation**:
  ```bash
  pip install chai_lab==0.6.1
  ```
- **Links**: [GitHub](https://github.com/chaidiscovery/chai-lab) | [HuggingFace](https://huggingface.co/chaidiscovery/chai-1)

#### OpenFold3
- **Description**: Fully open-source reproduction of AlphaFold3 from Columbia University/AlQuraishi Lab
- **License**: Apache 2.0 (academic and commercial use)
- **Links**: [GitHub](https://github.com/aqlaboratory/openfold-3)

---

## 2. SMILES to 3D Conversion

Converting a SMILES string to 3D molecular coordinates is essential for docking. The main considerations are:
- Conformer quality
- Protonation state handling
- Tautomer enumeration
- Stereochemistry handling

### Comparison Table

| Tool | Method | Protonation | Tautomers | Language | License |
|------|--------|-------------|-----------|----------|---------|
| RDKit | ETKDG | Limited | Yes | Python/C++ | BSD |
| OpenBabel | Force Field | Yes (pH-based) | Yes | Python/C++ | GPL-2 |
| Gypsum-DL | RDKit + enumeration | Yes | Yes | Python | Apache 2.0 |
| Meeko | RDKit-based | No (pre-process) | No | Python | LGPL |
| Uni-Mol | Deep Learning | No | No | Python | MIT |

### Detailed Tool Descriptions

#### RDKit
- **Description**: Industry-standard cheminformatics toolkit. Default ETKDG method uses torsion angle preferences from Cambridge Structural Database.
- **3D Generation**:
  ```python
  from rdkit import Chem
  from rdkit.Chem import AllChem

  mol = Chem.MolFromSmiles("CCO")
  mol = Chem.AddHs(mol)
  AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())
  AllChem.MMFFOptimizeMolecule(mol)  # Optional optimization
  ```
- **Limitations**: ~20% of molecules may fail to generate; no pH-based protonation
- **Links**: [Documentation](https://www.rdkit.org/docs/GettingStartedInPython.html)

#### OpenBabel
- **Description**: Universal chemistry toolkit supporting 100+ file formats with built-in protonation.
- **Command Line**:
  ```bash
  obabel input.smi -O output.sdf --gen3d --p 7.4
  ```
- **Python API**:
  ```python
  from openbabel import pybel
  mol = pybel.readstring("smi", "CCO")
  mol.make3D()
  mol.write("sdf", "output.sdf", overwrite=True)
  ```
- **Advantages**: pH-based protonation, broad format support
- **Links**: [Website](https://openbabel.org/) | [GitHub](https://github.com/openbabel/openbabel)

#### Gypsum-DL
- **Description**: Advanced preparation tool that enumerates ionization, tautomeric, chiral, cis/trans, and ring conformations.
- **Performance**: Outperforms OpenBabel in binding pose prediction benchmarks
- **Usage**:
  ```bash
  python gypsum_dl/run_gypsum_dl.py --source input.smi --output_folder output/
  ```
- **Links**: [GitHub](https://github.com/durrantlab/gypsum_dl)

#### Meeko
- **Description**: AutoDock suite tool for preparing ligands from SMILES to PDBQT format.
- **Key Feature**: Direct SMILES to docking without intermediate files
- **Installation**:
  ```bash
  pip install meeko
  ```
- **Command Line**:
  ```bash
  mk_prepare_ligand.py -i ligand.sdf -o ligand.pdbqt
  ```
- **Python API**:
  ```python
  from meeko import MoleculePreparation, PDBQTWriterLegacy
  from rdkit import Chem

  mol = Chem.MolFromSmiles("CCO")
  mol = Chem.AddHs(mol)
  AllChem.EmbedMolecule(mol)

  mk_prep = MoleculePreparation()
  molsetup = mk_prep(mol)[0]
  pdbqt_string = PDBQTWriterLegacy.write_string(molsetup)
  ```
- **Note**: Requires pre-computed 3D coordinates and explicit hydrogens
- **Links**: [GitHub](https://github.com/forlilab/Meeko) | [Documentation](https://meeko.readthedocs.io/)

#### Uni-Mol
- **Description**: Deep learning framework for molecular 3D conformation prediction and refinement.
- **Method**: Iteratively refines RDKit conformations toward DFT equilibrium using neural networks
- **Installation**:
  ```bash
  pip install unimol-tools
  ```
- **Links**: [GitHub](https://github.com/deepmodeling/Uni-Mol)

---

## 3. Molecular Docking

Molecular docking predicts the binding pose and affinity of a ligand to a protein target.

### Comparison Table

| Tool | Type | Speed | Accuracy | Blind Docking | License |
|------|------|-------|----------|---------------|---------|
| AutoDock Vina | Physics-based | Fast | Good | No | Apache 2.0 |
| AutoDock-GPU | Physics-based | Very Fast | Good | No | Apache 2.0 |
| GNINA | DL + Physics | Medium | Very Good | No | Apache 2.0 |
| smina | Physics-based | Fast | Good | No | Apache 2.0 |
| DiffDock | Deep Learning | Medium | Excellent | Yes | MIT |
| Boltz-2 | Deep Learning | Fast | Excellent | Yes | MIT |

### Detailed Tool Descriptions

#### AutoDock Vina
- **Description**: Most widely used open-source docking software. Fast and effective for drug-like ligands.
- **Performance**: ~2 orders of magnitude faster than AutoDock 4, good accuracy
- **Installation**:
  ```bash
  # Via conda
  conda install -c conda-forge vina

  # Via pip (Python bindings)
  pip install vina
  ```
- **Command Line**:
  ```bash
  vina --receptor protein.pdbqt --ligand ligand.pdbqt \
       --center_x 0 --center_y 0 --center_z 0 \
       --size_x 20 --size_y 20 --size_z 20 \
       --out docked.pdbqt
  ```
- **Python API**:
  ```python
  from vina import Vina

  v = Vina(sf_name='vina')
  v.set_receptor('protein.pdbqt')
  v.set_ligand_from_file('ligand.pdbqt')
  v.compute_vina_maps(center=[0, 0, 0], box_size=[20, 20, 20])
  v.dock(exhaustiveness=32, n_poses=20)
  v.write_poses('docked.pdbqt', n_poses=5)
  ```
- **Limitations**: Struggles with flexible ligands, requires defined binding box
- **Links**: [Website](https://vina.scripps.edu/) | [Documentation](https://autodock-vina.readthedocs.io/)

#### GNINA
- **Description**: AutoDock Vina fork with CNN-based scoring functions. Version 1.3 (2025) uses PyTorch backend.
- **Features**: CNN scoring, covalent docking, knowledge-distilled models for HTS
- **Installation**:
  ```bash
  # Build from source
  git clone https://github.com/gnina/gnina.git
  cd gnina && mkdir build && cd build
  cmake .. && make && make install

  # Or use Docker
  docker pull gnina/gnina
  ```
- **Usage**:
  ```bash
  gnina -r protein.pdb -l ligand.sdf \
        --autobox_ligand ref_ligand.sdf \
        -o docked.sdf --cnn_scoring rescore
  ```
- **Links**: [GitHub](https://github.com/gnina/gnina) | [PyTorch Models](https://github.com/RMeli/gnina-torch)

#### smina
- **Description**: AutoDock Vina fork focused on scoring and minimization. 10-20x faster for minimization workflows.
- **Features**: OpenBabel integration, multi-ligand files (SDF), custom scoring functions
- **Installation**: Download from [SourceForge](https://sourceforge.net/projects/smina/)
- **Usage**:
  ```bash
  smina -r protein.pdb -l ligands.sdf \
        --autobox_ligand ref_ligand.pdb \
        -o docked.sdf
  ```
- **Links**: [GitHub](https://github.com/mwojcikowski/smina) | [SourceForge](https://sourceforge.net/projects/smina/)

#### DiffDock
- **Description**: Diffusion-based deep learning model for blind docking (no binding site required).
- **Performance**: 38% top-1 success rate (RMSD<2Å) on PDBBind vs 23% for traditional methods
- **Key Feature**: Works on computationally folded structures where traditional methods fail
- **Installation**:
  ```bash
  git clone https://github.com/gcorso/DiffDock.git
  cd DiffDock
  pip install -e .
  ```
- **Online Access**: [Tamarind Bio](https://www.tamarind.bio/tools/diffdock) | [NVIDIA NIM](https://docs.nvidia.com/nim/bionemo/diffdock/latest/overview.html)
- **Links**: [GitHub](https://github.com/gcorso/DiffDock) | [Paper](https://arxiv.org/abs/2210.01776)

#### OpenDock
- **Description**: PyTorch-based framework supporting multiple scoring functions and sampling methods.
- **Features**: Modular design, simulated annealing, Monte Carlo optimization
- **Links**: [Paper](https://academic.oup.com/bioinformatics/article/40/11/btae628/7829142)

---

## 4. End-to-End Pipelines

### Existing Frameworks

#### EasyDock
- **Description**: Fully automatic pipeline for molecular docking using Vina, GNINA, or smina.
- **Links**: [Paper](https://jcheminf.biomedcentral.com/articles/10.1186/s13321-023-00772-2)

#### PLIDflow
- **Description**: Galaxy-based workflow for protein-ligand complex analysis, from binding site identification to pose prediction.
- **Links**: [Paper](https://academic.oup.com/bioinformatics/article/36/14/4203/5838184)

#### ABCFold
- **Description**: Unified interface for running AlphaFold 3, Boltz-1, and Chai-1 with standardized input.
- **Links**: [Paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12287924/)

### Recommended Pipeline Architecture

```
┌─────────────────┐     ┌─────────────────┐     ┌─────────────────┐
│ Protein Sequence│     │  SMILES String  │     │                 │
│    (FASTA)      │     │                 │     │                 │
└────────┬────────┘     └────────┬────────┘     │                 │
         │                       │              │                 │
         ▼                       ▼              │                 │
┌─────────────────┐     ┌─────────────────┐     │                 │
│ Structure       │     │ 3D Conversion   │     │                 │
│ Prediction      │     │ (RDKit/OBabel)  │     │                 │
│ (ESMFold/Boltz) │     │                 │     │                 │
└────────┬────────┘     └────────┬────────┘     │                 │
         │                       │              │                 │
         ▼                       ▼              │                 │
┌─────────────────┐     ┌─────────────────┐     │                 │
│ Protein PDB     │     │ Ligand Prep     │     │    Results      │
│                 │     │ (Meeko/PDBQT)   │     │                 │
└────────┬────────┘     └────────┬────────┘     │                 │
         │                       │              │                 │
         └───────────┬───────────┘              │                 │
                     │                          │                 │
                     ▼                          │                 │
            ┌─────────────────┐                 │                 │
            │   Docking       │                 │                 │
            │ (Vina/GNINA/    │─────────────────►    Poses +      │
            │  DiffDock)      │                 │    Scores       │
            └─────────────────┘                 │                 │
                                               └─────────────────┘
```

---

## 5. Recommendations

### For Speed (Rapid Prototyping / Screening)

| Component | Tool | Reason |
|-----------|------|--------|
| Folding | ESMFold | 60x faster, no MSA required |
| 3D Conversion | RDKit (ETKDG) | Fast, reliable for most molecules |
| Docking | AutoDock Vina | Well-established, fast |

**Example Python workflow:**
```python
# Minimal dependencies: fair-esm, rdkit, meeko, vina

# 1. Fold protein with ESMFold
import esm
# ... fold sequence ...

# 2. Convert SMILES to 3D
from rdkit import Chem
from rdkit.Chem import AllChem
mol = Chem.MolFromSmiles(smiles)
mol = Chem.AddHs(mol)
AllChem.EmbedMolecule(mol, AllChem.ETKDGv3())

# 3. Prepare and dock
from meeko import MoleculePreparation
from vina import Vina
# ... prepare and dock ...
```

### For Accuracy (Drug Discovery)

| Component | Tool | Reason |
|-----------|------|--------|
| Folding | Boltz-1/Chai-1 | AlphaFold3-level accuracy, MIT license |
| 3D Conversion | Gypsum-DL | Enumerates all relevant states |
| Docking | DiffDock or GNINA | State-of-the-art deep learning scoring |

### For Commercial Use

| Component | Tool | License |
|-----------|------|---------|
| Folding | Boltz-1 or Chai-1 | MIT / Apache 2.0 |
| 3D Conversion | RDKit + OpenBabel | BSD / GPL-2 |
| Docking | AutoDock Vina or GNINA | Apache 2.0 |

**Note:** AlphaFold 3 official weights are restricted to non-commercial academic use.

### Hardware Requirements Summary

| Configuration | GPU | RAM | Disk |
|--------------|-----|-----|------|
| Minimal | RTX 3080 (10GB) | 32GB | 100GB |
| Recommended | A100 (40GB) | 64GB | 500GB |
| Full AlphaFold3 | A100/H100 (80GB) | 128GB | 1TB |

---

## Sources

### Protein Structure Prediction
- [AlphaFold3 GitHub](https://github.com/google-deepmind/alphafold3)
- [ColabFold GitHub](https://github.com/sokrypton/ColabFold)
- [ESMFold GitHub](https://github.com/facebookresearch/esm)
- [Boltz GitHub](https://github.com/jwohlwend/boltz)
- [Chai-1 GitHub](https://github.com/chaidiscovery/chai-lab)
- [OpenFold3 GitHub](https://github.com/aqlaboratory/openfold-3)
- [Benchmarking AlphaFold2, ESMFold, OmegaFold](https://www.biorxiv.org/content/10.1101/2025.06.20.660709v1)
- [310.ai Benchmarking](https://310.ai/blog/benchmarking-machine-learning-methods-for-protein-folding-a-comparative-study-of-esmfold-omegafold-and-alphafold)

### SMILES to 3D Conversion
- [RDKit Documentation](https://www.rdkit.org/docs/GettingStartedInPython.html)
- [OpenBabel](https://openbabel.org/)
- [Meeko Documentation](https://meeko.readthedocs.io/)
- [Meeko GitHub](https://github.com/forlilab/Meeko)
- [Gypsum-DL](https://github.com/durrantlab/gypsum_dl)
- [Uni-Mol GitHub](https://github.com/deepmodeling/Uni-Mol)

### Molecular Docking
- [AutoDock Vina](https://vina.scripps.edu/)
- [GNINA GitHub](https://github.com/gnina/gnina)
- [GNINA 1.3 Paper](https://link.springer.com/article/10.1186/s13321-025-00973-x)
- [DiffDock GitHub](https://github.com/gcorso/DiffDock)
- [DiffDock Paper](https://arxiv.org/abs/2210.01776)
- [smina SourceForge](https://sourceforge.net/projects/smina/)
- [OpenDock Paper](https://academic.oup.com/bioinformatics/article/40/11/btae628/7829142)
- [GNINA vs Vina Benchmarking](https://pmc.ncbi.nlm.nih.gov/articles/PMC12388557/)

### Pipeline Tools
- [ABCFold](https://pmc.ncbi.nlm.nih.gov/articles/PMC12287924/)
- [EasyDock](https://jcheminf.biomedcentral.com/articles/10.1186/s13321-023-00772-2)
- [PLIDflow](https://academic.oup.com/bioinformatics/article/36/14/4203/5838184)
