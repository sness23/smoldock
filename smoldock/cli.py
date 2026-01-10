"""Command-line interface for SmolDock."""

from pathlib import Path
from typing import Optional

import click

from smoldock import __version__
from smoldock.docking.diffdock import dock_ligand, get_diffdock_path
from smoldock.folding.boltz import fold_protein
from smoldock.ligand.gypsum import prepare_ligand
from smoldock.pipeline import PipelineConfig, run_pipeline
from smoldock.utils.io import read_fasta


@click.group()
@click.version_option(version=__version__)
def main():
    """SmolDock: Protein folding and molecular docking pipeline.

    Uses Boltz-1 for protein folding, Gypsum-DL for ligand preparation,
    and DiffDock for blind molecular docking.
    """
    pass


@main.command()
@click.option(
    "--sequence",
    "-s",
    type=str,
    help="Protein amino acid sequence",
)
@click.option(
    "--sequence-file",
    "-f",
    type=click.Path(exists=True, path_type=Path),
    help="FASTA file containing protein sequence",
)
@click.option(
    "--smiles",
    "-m",
    required=True,
    type=str,
    help="SMILES string of the ligand molecule",
)
@click.option(
    "--output",
    "-o",
    required=True,
    type=click.Path(path_type=Path),
    help="Output directory for results",
)
@click.option(
    "--skip-folding",
    type=click.Path(exists=True, path_type=Path),
    help="Skip folding and use existing PDB file",
)
@click.option(
    "--skip-ligand-prep",
    type=click.Path(exists=True, path_type=Path),
    help="Skip ligand preparation and use existing SDF file",
)
@click.option(
    "--no-msa",
    is_flag=True,
    help="Disable MSA server for faster (but less accurate) folding",
)
@click.option(
    "--ph-min",
    type=float,
    default=7.0,
    help="Minimum pH for ligand ionization (default: 7.0)",
)
@click.option(
    "--ph-max",
    type=float,
    default=7.8,
    help="Maximum pH for ligand ionization (default: 7.8)",
)
@click.option(
    "--max-variants",
    type=int,
    default=5,
    help="Maximum ligand variants to generate (default: 5)",
)
@click.option(
    "--samples",
    type=int,
    default=10,
    help="Number of docking poses per ligand variant (default: 10)",
)
def dock(
    sequence: Optional[str],
    sequence_file: Optional[Path],
    smiles: str,
    output: Path,
    skip_folding: Optional[Path],
    skip_ligand_prep: Optional[Path],
    no_msa: bool,
    ph_min: float,
    ph_max: float,
    max_variants: int,
    samples: int,
):
    """Run the complete fold -> prepare -> dock pipeline."""
    if sequence is None and sequence_file is None and skip_folding is None:
        raise click.UsageError(
            "Either --sequence, --sequence-file, or --skip-folding is required"
        )

    if sequence_file is not None:
        _, sequence = read_fasta(sequence_file)

    if sequence is None and skip_folding is None:
        raise click.UsageError("No protein sequence provided")

    _validate_diffdock()

    config = PipelineConfig(
        use_msa_server=not no_msa,
        min_ph=ph_min,
        max_ph=ph_max,
        max_ligand_variants=max_variants,
        docking_samples=samples,
    )

    click.echo(f"Starting SmolDock pipeline...")
    click.echo(f"  Output directory: {output}")

    if skip_folding:
        click.echo(f"  Protein: {skip_folding} (pre-folded)")
    else:
        click.echo(f"  Protein: {len(sequence)} residues")

    if skip_ligand_prep:
        click.echo(f"  Ligand: {skip_ligand_prep} (pre-prepared)")
    else:
        click.echo(f"  Ligand: {smiles}")

    result = run_pipeline(
        protein_sequence=sequence or "",
        smiles=smiles,
        output_dir=output,
        config=config,
        skip_folding=skip_folding,
        skip_ligand_prep=skip_ligand_prep,
    )

    click.echo("\nPipeline complete!")
    click.echo(f"Summary saved to: {output}/summary.json")

    if result.best_poses:
        click.echo("\nTop poses by confidence:")
        for i, pose in enumerate(result.best_poses[:5], 1):
            click.echo(
                f"  {i}. {pose['ligand_variant']}: "
                f"confidence={pose['confidence']:.2f} ({pose['interpretation']})"
            )


@main.command()
@click.option(
    "--sequence",
    "-s",
    type=str,
    help="Protein amino acid sequence",
)
@click.option(
    "--sequence-file",
    "-f",
    type=click.Path(exists=True, path_type=Path),
    help="FASTA file containing protein sequence",
)
@click.option(
    "--output",
    "-o",
    required=True,
    type=click.Path(path_type=Path),
    help="Output directory for results",
)
@click.option(
    "--no-msa",
    is_flag=True,
    help="Disable MSA server for faster (but less accurate) folding",
)
def fold(
    sequence: Optional[str],
    sequence_file: Optional[Path],
    output: Path,
    no_msa: bool,
):
    """Fold a protein sequence using Boltz-1."""
    if sequence is None and sequence_file is None:
        raise click.UsageError("Either --sequence or --sequence-file is required")

    if sequence_file is not None:
        _, sequence = read_fasta(sequence_file)

    click.echo(f"Folding protein ({len(sequence)} residues)...")

    result = fold_protein(
        sequence=sequence,
        output_dir=output,
        use_msa_server=not no_msa,
    )

    click.echo(f"\nFolding complete!")
    click.echo(f"  PDB file: {result.pdb_path}")
    if result.ptm_score:
        click.echo(f"  pTM score: {result.ptm_score:.3f}")
    if result.plddt_mean:
        click.echo(f"  Mean pLDDT: {result.plddt_mean:.1f}")


@main.command()
@click.option(
    "--smiles",
    "-m",
    required=True,
    type=str,
    help="SMILES string of the ligand molecule",
)
@click.option(
    "--output",
    "-o",
    required=True,
    type=click.Path(path_type=Path),
    help="Output directory for results",
)
@click.option(
    "--ph-min",
    type=float,
    default=7.0,
    help="Minimum pH for ionization (default: 7.0)",
)
@click.option(
    "--ph-max",
    type=float,
    default=7.8,
    help="Maximum pH for ionization (default: 7.8)",
)
@click.option(
    "--max-variants",
    type=int,
    default=5,
    help="Maximum variants to generate (default: 5)",
)
def prepare(
    smiles: str,
    output: Path,
    ph_min: float,
    ph_max: float,
    max_variants: int,
):
    """Prepare a ligand from SMILES using Gypsum-DL."""
    click.echo(f"Preparing ligand: {smiles}")

    result = prepare_ligand(
        smiles=smiles,
        output_dir=output,
        min_ph=ph_min,
        max_ph=ph_max,
        max_variants=max_variants,
    )

    click.echo(f"\nLigand preparation complete!")
    click.echo(f"  Generated {result.num_variants} variant(s):")
    for sdf in result.sdf_files:
        click.echo(f"    - {sdf}")


@main.command("dock-only")
@click.option(
    "--protein",
    "-p",
    required=True,
    type=click.Path(exists=True, path_type=Path),
    help="Path to protein PDB file",
)
@click.option(
    "--ligand",
    "-l",
    required=True,
    type=click.Path(exists=True, path_type=Path),
    help="Path to ligand SDF file",
)
@click.option(
    "--output",
    "-o",
    required=True,
    type=click.Path(path_type=Path),
    help="Output directory for results",
)
@click.option(
    "--samples",
    type=int,
    default=10,
    help="Number of docking poses to generate (default: 10)",
)
def dock_only(
    protein: Path,
    ligand: Path,
    output: Path,
    samples: int,
):
    """Dock a pre-prepared ligand to a protein using DiffDock."""
    _validate_diffdock()

    click.echo(f"Docking {ligand.name} to {protein.name}...")

    result = dock_ligand(
        protein_pdb=protein,
        ligand_sdf=ligand,
        output_dir=output,
        samples_per_complex=samples,
    )

    click.echo(f"\nDocking complete!")
    click.echo(f"  Generated {len(result.poses)} pose(s)")

    if result.best_pose:
        click.echo(f"\n  Best pose:")
        click.echo(f"    Path: {result.best_pose.sdf_path}")
        click.echo(f"    Confidence: {result.best_pose.confidence:.2f}")
        click.echo(f"    Interpretation: {result.best_pose.confidence_interpretation}")


def _validate_diffdock():
    """Validate that DiffDock is properly configured."""
    try:
        get_diffdock_path()
    except EnvironmentError as e:
        raise click.ClickException(str(e))


if __name__ == "__main__":
    main()
