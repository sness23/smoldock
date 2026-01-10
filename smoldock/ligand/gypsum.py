"""Gypsum-DL ligand preparation wrapper."""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from smoldock.utils.io import ensure_dir, write_smiles_file


@dataclass
class LigandResult:
    """Result from ligand preparation."""

    input_smiles: str
    sdf_files: list[Path] = field(default_factory=list)
    num_variants: int = 0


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
        smiles: SMILES string of the molecule
        output_dir: Output directory for results
        name: Molecule name
        min_ph: Minimum pH for ionization state enumeration
        max_ph: Maximum pH for ionization state enumeration
        pka_precision: pKa precision for ionization
        max_variants: Maximum variants per compound
        thoroughness: Conformer search thoroughness (1-100)
        separate_files: Output separate files per variant

    Returns:
        LigandResult with paths to generated SDF files

    Raises:
        RuntimeError: If Gypsum-DL fails
    """
    output_dir = ensure_dir(Path(output_dir))

    # Write input SMILES file
    smiles_file = output_dir / "input.smi"
    write_smiles_file(smiles, smiles_file, name)

    try:
        from gypsum_dl.Start import prepare_molecules
    except ImportError as e:
        raise RuntimeError(f"Failed to import gypsum_dl: {e}")

    # Build args dictionary for Gypsum-DL
    args = {
        "source": str(smiles_file),
        "output_folder": str(output_dir) + "/",  # Gypsum expects trailing slash
        "min_ph": min_ph,
        "max_ph": max_ph,
        "pka_precision": pka_precision,
        "max_variants_per_compound": max_variants,
        "thoroughness": thoroughness,
        "job_manager": "serial",
        "num_processors": 1,
        "separate_output_files": separate_files,
        # Defaults
        "skip_adding_hydrogen": False,
        "skip_making_tautomers": False,
        "skip_enumerate_chiral_mol": False,
        "skip_enumerate_double_bonds": False,
        "skip_optimize_geometry": False,
        "skip_alternate_ring_conformations": False,
        "let_tautomers_change_chirality": False,
        "use_durrant_lab_filters": True,
        "2d_output_only": False,
        "cache_prerun": False,
        "test": False,
        "add_html_output": False,
        "add_pdb_output": False,
    }

    try:
        prepare_molecules(args)
    except Exception as e:
        raise RuntimeError(f"Gypsum-DL failed: {e}")

    # Find output SDF files (exclude the params file)
    sdf_files = sorted(
        f for f in output_dir.glob("*.sdf")
        if f.name != "gypsum_dl_params.sdf"
    )

    if not sdf_files:
        default_output = output_dir / "gypsum_dl_output.sdf"
        if default_output.exists():
            sdf_files = [default_output]

    if not sdf_files:
        raise RuntimeError(f"No SDF output found in {output_dir}")

    return LigandResult(
        input_smiles=smiles,
        sdf_files=sdf_files,
        num_variants=len(sdf_files),
    )
