"""Boltz-1 protein folding wrapper."""

import json
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Optional

import yaml

from smoldock.utils.io import cif_to_pdb, ensure_dir


@dataclass
class FoldingResult:
    """Result from protein folding."""

    cif_path: Path
    pdb_path: Path
    confidence: dict
    ptm_score: Optional[float] = None
    plddt_mean: Optional[float] = None


def create_boltz_yaml(
    sequence: str,
    output_path: Path,
    chain_id: str = "A",
) -> Path:
    """
    Create a YAML input file for Boltz prediction.

    Args:
        sequence: Amino acid sequence
        output_path: Path for output YAML file
        chain_id: Chain identifier

    Returns:
        Path to created YAML file
    """
    config = {
        "version": 1,
        "sequences": [
            {
                "protein": {
                    "id": chain_id,
                    "sequence": sequence,
                }
            }
        ],
    }

    output_path = Path(output_path)
    with open(output_path, "w") as f:
        yaml.dump(config, f, default_flow_style=False)

    return output_path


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
        sequence: Amino acid sequence
        output_dir: Output directory for results
        use_msa_server: Use MMseqs2 server for MSA generation
        recycling_steps: Number of recycling iterations
        diffusion_samples: Number of diffusion samples

    Returns:
        FoldingResult with paths and confidence metrics

    Raises:
        RuntimeError: If Boltz prediction fails
    """
    output_dir = ensure_dir(Path(output_dir))

    yaml_path = output_dir / "input.yaml"
    create_boltz_yaml(sequence, yaml_path)

    cmd = [
        "boltz",
        "predict",
        str(yaml_path),
        "--out_dir",
        str(output_dir),
        "--recycling_steps",
        str(recycling_steps),
        "--diffusion_samples",
        str(diffusion_samples),
    ]

    if use_msa_server:
        cmd.append("--use_msa_server")

    result = subprocess.run(cmd, capture_output=True, text=True)

    if result.returncode != 0:
        raise RuntimeError(f"Boltz prediction failed: {result.stderr}")

    # Boltz creates output in boltz_results_<input_stem>/ directory
    input_stem = yaml_path.stem
    predictions_dir = output_dir / f"boltz_results_{input_stem}" / "predictions" / input_stem

    # Fall back to older directory structure if not found
    if not predictions_dir.exists():
        predictions_dir = output_dir / "predictions" / input_stem

    cif_files = list(predictions_dir.glob("*_model_0.cif"))

    if not cif_files:
        cif_files = list(predictions_dir.glob("*.cif"))

    if not cif_files:
        raise RuntimeError(f"No CIF output found in {predictions_dir}")

    cif_path = cif_files[0]
    pdb_path = cif_to_pdb(cif_path, output_dir / "protein.pdb")

    confidence = {}
    ptm_score = None
    plddt_mean = None

    # Confidence file follows pattern: confidence_<input_stem>_model_0.json
    confidence_file = predictions_dir / f"confidence_{input_stem}_model_0.json"
    if not confidence_file.exists():
        # Fall back to older naming
        confidence_file = predictions_dir / f"{input_stem}_confidence.json"
    if confidence_file.exists():
        with open(confidence_file) as f:
            confidence = json.load(f)
            ptm_score = confidence.get("ptm")
            if "plddt" in confidence:
                plddt_values = confidence["plddt"]
                plddt_mean = sum(plddt_values) / len(plddt_values)

    return FoldingResult(
        cif_path=cif_path,
        pdb_path=pdb_path,
        confidence=confidence,
        ptm_score=ptm_score,
        plddt_mean=plddt_mean,
    )
