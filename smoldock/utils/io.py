"""File I/O utilities for SmolDock."""

from pathlib import Path
from typing import Optional

from Bio.PDB import MMCIFParser, PDBIO


def cif_to_pdb(cif_path: Path, pdb_path: Optional[Path] = None) -> Path:
    """
    Convert a CIF file to PDB format.

    Args:
        cif_path: Path to input CIF file
        pdb_path: Path for output PDB file (default: same name with .pdb extension)

    Returns:
        Path to the created PDB file
    """
    cif_path = Path(cif_path)
    if pdb_path is None:
        pdb_path = cif_path.with_suffix(".pdb")
    else:
        pdb_path = Path(pdb_path)

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("protein", str(cif_path))

    io = PDBIO()
    io.set_structure(structure)
    io.save(str(pdb_path))

    return pdb_path


def read_fasta(fasta_path: Path) -> tuple[str, str]:
    """
    Read a FASTA file and return the header and sequence.

    Args:
        fasta_path: Path to FASTA file

    Returns:
        Tuple of (header, sequence)
    """
    fasta_path = Path(fasta_path)
    header = ""
    sequence_lines = []

    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                header = line[1:]
            else:
                sequence_lines.append(line)

    sequence = "".join(sequence_lines)
    return header, sequence


def write_smiles_file(smiles: str, output_path: Path, name: str = "ligand") -> Path:
    """
    Write a SMILES string to a file.

    Args:
        smiles: SMILES string
        output_path: Path for output file
        name: Molecule name

    Returns:
        Path to the created file
    """
    output_path = Path(output_path)
    with open(output_path, "w") as f:
        # Gypsum-DL expects format: SMILES<space>name
        f.write(f"{smiles} {name}\n")
    return output_path


def parse_sdf_files(directory: Path) -> list[Path]:
    """
    Find all SDF files in a directory.

    Args:
        directory: Directory to search

    Returns:
        List of paths to SDF files, sorted by name
    """
    directory = Path(directory)
    return sorted(directory.glob("*.sdf"))


def ensure_dir(path: Path) -> Path:
    """
    Ensure a directory exists, creating it if necessary.

    Args:
        path: Directory path

    Returns:
        The same path
    """
    path = Path(path)
    path.mkdir(parents=True, exist_ok=True)
    return path
