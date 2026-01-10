"""Pipeline orchestration for SmolDock."""

import json
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path
from typing import Optional

from smoldock.docking.diffdock import DockingResult, dock_ligand
from smoldock.folding.boltz import FoldingResult, fold_protein
from smoldock.ligand.gypsum import LigandResult, prepare_ligand
from smoldock.utils.io import ensure_dir


@dataclass
class PipelineConfig:
    """Configuration for the docking pipeline."""

    use_msa_server: bool = True
    recycling_steps: int = 10
    diffusion_samples: int = 200
    min_ph: float = 7.0
    max_ph: float = 7.8
    pka_precision: float = 0.1
    max_ligand_variants: int = 5
    ligand_thoroughness: int = 10
    docking_samples: int = 10
    inference_steps: int = 20


@dataclass
class PipelineResult:
    """Result from the complete pipeline."""

    output_dir: Path
    folding_result: Optional[FoldingResult] = None
    ligand_result: Optional[LigandResult] = None
    docking_results: list[DockingResult] = field(default_factory=list)
    summary: dict = field(default_factory=dict)

    @property
    def best_poses(self) -> list:
        """Get the best pose from each docking run, sorted by confidence."""
        poses = []
        for dr in self.docking_results:
            if dr.best_pose:
                poses.append(
                    {
                        "ligand_variant": dr.ligand_path.name,
                        "pose_path": str(dr.best_pose.sdf_path),
                        "confidence": dr.best_pose.confidence,
                        "interpretation": dr.best_pose.confidence_interpretation,
                    }
                )
        return sorted(poses, key=lambda x: -x["confidence"])


def run_pipeline(
    protein_sequence: str,
    smiles: str,
    output_dir: Path,
    config: Optional[PipelineConfig] = None,
    skip_folding: Optional[Path] = None,
    skip_ligand_prep: Optional[Path] = None,
) -> PipelineResult:
    """
    Run the complete fold -> prepare -> dock pipeline.

    Args:
        protein_sequence: Amino acid sequence of the protein
        smiles: SMILES string of the ligand
        output_dir: Output directory for all results
        config: Pipeline configuration (uses defaults if None)
        skip_folding: Path to existing PDB to skip folding step
        skip_ligand_prep: Path to existing SDF to skip ligand preparation

    Returns:
        PipelineResult with all intermediate and final results
    """
    if config is None:
        config = PipelineConfig()

    output_dir = ensure_dir(Path(output_dir))
    result = PipelineResult(output_dir=output_dir)

    protein_dir = ensure_dir(output_dir / "protein")
    ligand_dir = ensure_dir(output_dir / "ligand")
    docking_dir = ensure_dir(output_dir / "docking")

    if skip_folding is not None:
        protein_pdb = Path(skip_folding)
        result.folding_result = None
    else:
        result.folding_result = fold_protein(
            sequence=protein_sequence,
            output_dir=protein_dir,
            use_msa_server=config.use_msa_server,
            recycling_steps=config.recycling_steps,
            diffusion_samples=config.diffusion_samples,
        )
        protein_pdb = result.folding_result.pdb_path

    if skip_ligand_prep is not None:
        ligand_files = [Path(skip_ligand_prep)]
        result.ligand_result = None
    else:
        result.ligand_result = prepare_ligand(
            smiles=smiles,
            output_dir=ligand_dir,
            min_ph=config.min_ph,
            max_ph=config.max_ph,
            pka_precision=config.pka_precision,
            max_variants=config.max_ligand_variants,
            thoroughness=config.ligand_thoroughness,
        )
        ligand_files = result.ligand_result.sdf_files

    for i, ligand_sdf in enumerate(ligand_files):
        variant_dir = ensure_dir(docking_dir / f"variant_{i}")

        docking_result = dock_ligand(
            protein_pdb=protein_pdb,
            ligand_sdf=ligand_sdf,
            output_dir=variant_dir,
            samples_per_complex=config.docking_samples,
            inference_steps=config.inference_steps,
        )
        result.docking_results.append(docking_result)

    result.summary = _generate_summary(
        result, protein_sequence, smiles, config
    )
    _save_summary(result.summary, output_dir / "summary.json")

    return result


def _generate_summary(
    result: PipelineResult,
    protein_sequence: str,
    smiles: str,
    config: PipelineConfig,
) -> dict:
    """Generate a summary dictionary of the pipeline run."""
    summary = {
        "timestamp": datetime.now().isoformat(),
        "input": {
            "protein_sequence": protein_sequence,
            "protein_length": len(protein_sequence),
            "smiles": smiles,
        },
        "config": {
            "use_msa_server": config.use_msa_server,
            "min_ph": config.min_ph,
            "max_ph": config.max_ph,
            "docking_samples": config.docking_samples,
        },
        "results": {
            "folding": None,
            "ligand_variants": 0,
            "docking_runs": len(result.docking_results),
            "best_poses": result.best_poses,
        },
    }

    if result.folding_result:
        summary["results"]["folding"] = {
            "pdb_path": str(result.folding_result.pdb_path),
            "ptm_score": result.folding_result.ptm_score,
            "plddt_mean": result.folding_result.plddt_mean,
        }

    if result.ligand_result:
        summary["results"]["ligand_variants"] = result.ligand_result.num_variants

    return summary


def _save_summary(summary: dict, path: Path) -> None:
    """Save summary to JSON file."""
    with open(path, "w") as f:
        json.dump(summary, f, indent=2)
