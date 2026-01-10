"""DiffDock molecular docking wrapper."""

import os
import re
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from smoldock.utils.io import ensure_dir


@dataclass
class DockingPose:
    """A single docking pose."""

    sdf_path: Path
    rank: int
    confidence: float

    @property
    def confidence_interpretation(self) -> str:
        """Interpret confidence score."""
        if self.confidence > 0:
            return "high"
        elif self.confidence > -1.5:
            return "moderate"
        else:
            return "low"


@dataclass
class DockingResult:
    """Result from molecular docking."""

    protein_path: Path
    ligand_path: Path
    output_dir: Path
    poses: list[DockingPose] = field(default_factory=list)

    @property
    def best_pose(self) -> Optional[DockingPose]:
        """Return the top-ranked pose."""
        return self.poses[0] if self.poses else None


def get_diffdock_path() -> Path:
    """
    Get the DiffDock installation path from environment variable.

    Returns:
        Path to DiffDock installation

    Raises:
        EnvironmentError: If DIFFDOCK_PATH is not set
    """
    diffdock_path = os.environ.get("DIFFDOCK_PATH")
    if not diffdock_path:
        raise EnvironmentError(
            "DIFFDOCK_PATH environment variable not set. "
            "Please set it to your DiffDock installation directory:\n"
            "  export DIFFDOCK_PATH=/path/to/DiffDock"
        )
    path = Path(diffdock_path)
    if not path.exists():
        raise EnvironmentError(f"DIFFDOCK_PATH directory does not exist: {path}")
    return path


def _parse_confidence_from_filename(filename: str) -> Optional[float]:
    """Extract confidence score from DiffDock output filename."""
    # Match confidence score, being careful not to include trailing period before .sdf
    match = re.search(r"confidence(-?\d+\.?\d*)", filename)
    if match:
        return float(match.group(1))
    return None


def _find_results_dir(output_dir: Path, protein_pdb: Path) -> Path:
    """Find the results directory created by DiffDock."""
    complex_name = protein_pdb.stem.replace("_protein", "").replace("_processed", "")

    # Try standard location first
    results_dir = output_dir / complex_name
    if results_dir.exists() and any(results_dir.glob("*.sdf")):
        return results_dir

    # Try with index suffix
    for suffix in ["", "_0", "_1"]:
        candidate = output_dir / f"{complex_name}{suffix}"
        if candidate.exists() and any(candidate.glob("*.sdf")):
            return candidate

    # Search for any directory with SDF files
    for subdir in output_dir.iterdir():
        if subdir.is_dir() and any(subdir.glob("*.sdf")):
            return subdir

    # Fall back to output_dir itself
    return output_dir


def dock_ligand(
    protein_pdb: Path,
    ligand_sdf: Path,
    output_dir: Path,
    samples_per_complex: int = 10,
    inference_steps: int = 20,
    actual_steps: int = 19,
    conda_env: Optional[str] = "diffdock",
) -> DockingResult:
    """
    Dock a ligand to a protein using DiffDock.

    Args:
        protein_pdb: Path to protein PDB file
        ligand_sdf: Path to ligand SDF file
        output_dir: Output directory for results
        samples_per_complex: Number of poses to generate
        inference_steps: Diffusion inference steps
        actual_steps: Actual diffusion steps
        conda_env: Conda environment name for DiffDock (default: "diffdock")

    Returns:
        DockingResult with ranked poses and confidence scores

    Raises:
        EnvironmentError: If DIFFDOCK_PATH is not set
        RuntimeError: If docking fails
    """
    diffdock_path = get_diffdock_path()
    protein_pdb = Path(protein_pdb).resolve()
    ligand_sdf = Path(ligand_sdf).resolve()
    output_dir = ensure_dir(Path(output_dir).resolve())

    # Build the command
    inference_script = diffdock_path / "inference.py"
    if not inference_script.exists():
        raise RuntimeError(f"DiffDock inference.py not found at {inference_script}")

    cmd = [
        "python",
        str(inference_script),
        "--protein_path", str(protein_pdb),
        "--ligand_description", str(ligand_sdf),
        "--out_dir", str(output_dir),
        "--samples_per_complex", str(samples_per_complex),
        "--inference_steps", str(inference_steps),
        "--actual_steps", str(actual_steps),
        "--no_final_step_noise",
    ]

    # Check if we should use conda run
    env = os.environ.copy()
    use_conda = False
    conda_exe = os.environ.get("CONDA_EXE", "conda")

    # Try to detect if diffdock conda env exists
    try:
        result = subprocess.run(
            [conda_exe, "env", "list"],
            capture_output=True,
            text=True,
        )
        if conda_env in result.stdout:
            use_conda = True
    except FileNotFoundError:
        pass

    if use_conda:
        cmd = [conda_exe, "run", "-n", conda_env, "--no-capture-output"] + cmd

    # Run DiffDock
    try:
        result = subprocess.run(
            cmd,
            cwd=str(diffdock_path),
            capture_output=True,
            text=True,
            env=env,
        )
    except Exception as e:
        raise RuntimeError(f"Failed to run DiffDock: {e}")

    if result.returncode != 0:
        # Check if it's just a warning or actual error
        if "error" in result.stderr.lower() or not any(output_dir.rglob("*.sdf")):
            raise RuntimeError(
                f"DiffDock inference failed (exit code {result.returncode}):\n"
                f"STDOUT: {result.stdout}\n"
                f"STDERR: {result.stderr}"
            )

    # Find results
    results_dir = _find_results_dir(output_dir, protein_pdb)

    poses = []
    sdf_files = sorted(results_dir.glob("*.sdf"))

    if not sdf_files:
        # Also check subdirectories
        sdf_files = sorted(results_dir.rglob("rank*.sdf"))

    for sdf_file in sdf_files:
        confidence = _parse_confidence_from_filename(sdf_file.name)
        if confidence is None:
            confidence = 0.0

        rank_match = re.search(r"rank(\d+)", sdf_file.name)
        rank = int(rank_match.group(1)) if rank_match else len(poses) + 1

        poses.append(
            DockingPose(
                sdf_path=sdf_file,
                rank=rank,
                confidence=confidence,
            )
        )

    # Sort by confidence (descending) then rank (ascending)
    poses.sort(key=lambda p: (-p.confidence, p.rank))

    # Re-assign ranks after sorting
    for i, pose in enumerate(poses, 1):
        pose.rank = i

    return DockingResult(
        protein_path=protein_pdb,
        ligand_path=ligand_sdf,
        output_dir=output_dir,
        poses=poses,
    )
