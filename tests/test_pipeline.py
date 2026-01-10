"""Tests for pipeline orchestration module."""

import json
import pytest
from pathlib import Path
from unittest.mock import patch, MagicMock

from smoldock.pipeline import (
    run_pipeline,
    PipelineConfig,
    PipelineResult,
    _generate_summary,
    _save_summary,
)
from smoldock.folding.boltz import FoldingResult
from smoldock.ligand.gypsum import LigandResult
from smoldock.docking.diffdock import DockingResult, DockingPose


class TestPipelineConfig:
    """Tests for PipelineConfig dataclass."""

    def test_default_values(self):
        """Test default configuration values."""
        config = PipelineConfig()

        assert config.use_msa_server is True
        assert config.min_ph == 7.0
        assert config.max_ph == 7.8
        assert config.docking_samples == 10

    def test_custom_values(self):
        """Test custom configuration."""
        config = PipelineConfig(
            use_msa_server=False,
            min_ph=6.5,
            max_ph=8.5,
            docking_samples=20,
        )

        assert config.use_msa_server is False
        assert config.min_ph == 6.5
        assert config.max_ph == 8.5
        assert config.docking_samples == 20


class TestPipelineResult:
    """Tests for PipelineResult dataclass."""

    def test_best_poses_empty(self, tmp_path):
        """Test best_poses with no docking results."""
        result = PipelineResult(output_dir=tmp_path)
        assert result.best_poses == []

    def test_best_poses_sorted(self, tmp_path):
        """Test best_poses are sorted by confidence."""
        pose1 = DockingPose(tmp_path / "p1.sdf", 1, 0.5)
        pose2 = DockingPose(tmp_path / "p2.sdf", 1, 0.9)

        dr1 = DockingResult(
            protein_path=tmp_path / "prot.pdb",
            ligand_path=tmp_path / "lig1.sdf",
            output_dir=tmp_path,
            poses=[pose1],
        )
        dr2 = DockingResult(
            protein_path=tmp_path / "prot.pdb",
            ligand_path=tmp_path / "lig2.sdf",
            output_dir=tmp_path,
            poses=[pose2],
        )

        result = PipelineResult(
            output_dir=tmp_path,
            docking_results=[dr1, dr2],
        )

        best = result.best_poses
        assert len(best) == 2
        assert best[0]["confidence"] == 0.9  # Higher confidence first
        assert best[1]["confidence"] == 0.5


class TestGenerateSummary:
    """Tests for _generate_summary function."""

    def test_summary_structure(self, tmp_path):
        """Test summary has correct structure."""
        result = PipelineResult(output_dir=tmp_path)
        config = PipelineConfig()

        summary = _generate_summary(
            result=result,
            protein_sequence="MKTII",
            smiles="CCO",
            config=config,
        )

        assert "timestamp" in summary
        assert "input" in summary
        assert "config" in summary
        assert "results" in summary
        assert summary["input"]["protein_sequence"] == "MKTII"
        assert summary["input"]["smiles"] == "CCO"
        assert summary["input"]["protein_length"] == 5

    def test_summary_with_folding(self, tmp_path):
        """Test summary includes folding results."""
        folding_result = FoldingResult(
            cif_path=tmp_path / "test.cif",
            pdb_path=tmp_path / "test.pdb",
            confidence={},
            ptm_score=0.85,
            plddt_mean=80.0,
        )
        result = PipelineResult(
            output_dir=tmp_path,
            folding_result=folding_result,
        )
        config = PipelineConfig()

        summary = _generate_summary(result, "MKTII", "CCO", config)

        assert summary["results"]["folding"]["ptm_score"] == 0.85
        assert summary["results"]["folding"]["plddt_mean"] == 80.0


class TestSaveSummary:
    """Tests for _save_summary function."""

    def test_saves_json(self, tmp_path):
        """Test saving summary as JSON."""
        summary = {"test": "data", "number": 42}
        output = tmp_path / "summary.json"

        _save_summary(summary, output)

        assert output.exists()
        with open(output) as f:
            loaded = json.load(f)
        assert loaded == summary


class TestRunPipeline:
    """Tests for run_pipeline function."""

    @patch("smoldock.pipeline.fold_protein")
    @patch("smoldock.pipeline.prepare_ligand")
    @patch("smoldock.pipeline.dock_ligand")
    def test_full_pipeline(
        self, mock_dock, mock_prepare, mock_fold, tmp_path
    ):
        """Test running full pipeline."""
        # Setup mocks
        mock_fold.return_value = FoldingResult(
            cif_path=tmp_path / "test.cif",
            pdb_path=tmp_path / "test.pdb",
            confidence={},
            ptm_score=0.85,
        )
        mock_prepare.return_value = LigandResult(
            input_smiles="CCO",
            sdf_files=[tmp_path / "lig.sdf"],
            num_variants=1,
        )
        mock_dock.return_value = DockingResult(
            protein_path=tmp_path / "test.pdb",
            ligand_path=tmp_path / "lig.sdf",
            output_dir=tmp_path,
            poses=[DockingPose(tmp_path / "pose.sdf", 1, 0.9)],
        )

        result = run_pipeline(
            protein_sequence="MKTII",
            smiles="CCO",
            output_dir=tmp_path / "output",
        )

        assert isinstance(result, PipelineResult)
        assert result.folding_result is not None
        assert result.ligand_result is not None
        assert len(result.docking_results) == 1
        mock_fold.assert_called_once()
        mock_prepare.assert_called_once()
        mock_dock.assert_called_once()

    @patch("smoldock.pipeline.prepare_ligand")
    @patch("smoldock.pipeline.dock_ligand")
    def test_skip_folding(self, mock_dock, mock_prepare, tmp_path):
        """Test skipping folding step."""
        existing_pdb = tmp_path / "existing.pdb"
        existing_pdb.touch()

        mock_prepare.return_value = LigandResult(
            input_smiles="CCO",
            sdf_files=[tmp_path / "lig.sdf"],
            num_variants=1,
        )
        mock_dock.return_value = DockingResult(
            protein_path=existing_pdb,
            ligand_path=tmp_path / "lig.sdf",
            output_dir=tmp_path,
            poses=[],
        )

        result = run_pipeline(
            protein_sequence="",
            smiles="CCO",
            output_dir=tmp_path / "output",
            skip_folding=existing_pdb,
        )

        assert result.folding_result is None
        mock_prepare.assert_called_once()

    @patch("smoldock.pipeline.fold_protein")
    @patch("smoldock.pipeline.dock_ligand")
    def test_skip_ligand_prep(self, mock_dock, mock_fold, tmp_path):
        """Test skipping ligand preparation."""
        existing_sdf = tmp_path / "existing.sdf"
        existing_sdf.touch()

        mock_fold.return_value = FoldingResult(
            cif_path=tmp_path / "test.cif",
            pdb_path=tmp_path / "test.pdb",
            confidence={},
        )
        mock_dock.return_value = DockingResult(
            protein_path=tmp_path / "test.pdb",
            ligand_path=existing_sdf,
            output_dir=tmp_path,
            poses=[],
        )

        result = run_pipeline(
            protein_sequence="MKTII",
            smiles="CCO",
            output_dir=tmp_path / "output",
            skip_ligand_prep=existing_sdf,
        )

        assert result.ligand_result is None
        mock_fold.assert_called_once()

    @patch("smoldock.pipeline.fold_protein")
    @patch("smoldock.pipeline.prepare_ligand")
    @patch("smoldock.pipeline.dock_ligand")
    def test_creates_output_structure(
        self, mock_dock, mock_prepare, mock_fold, tmp_path
    ):
        """Test that output directory structure is created."""
        mock_fold.return_value = FoldingResult(
            cif_path=tmp_path / "test.cif",
            pdb_path=tmp_path / "test.pdb",
            confidence={},
        )
        mock_prepare.return_value = LigandResult(
            input_smiles="CCO",
            sdf_files=[],
            num_variants=0,
        )

        output_dir = tmp_path / "output"
        run_pipeline(
            protein_sequence="MKTII",
            smiles="CCO",
            output_dir=output_dir,
        )

        assert (output_dir / "protein").exists()
        assert (output_dir / "ligand").exists()
        assert (output_dir / "docking").exists()
        assert (output_dir / "summary.json").exists()
