"""Tests for molecular docking module."""

import os
import pytest
from pathlib import Path
from unittest.mock import patch, MagicMock

from smoldock.docking.diffdock import (
    get_diffdock_path,
    dock_ligand,
    DockingPose,
    DockingResult,
    _parse_confidence_from_filename,
    _find_results_dir,
)


class TestGetDiffdockPath:
    """Tests for get_diffdock_path function."""

    def test_returns_path_when_set(self, tmp_path, monkeypatch):
        """Test returning path when env var is set."""
        monkeypatch.setenv("DIFFDOCK_PATH", str(tmp_path))

        result = get_diffdock_path()

        assert result == tmp_path

    def test_raises_when_not_set(self, monkeypatch):
        """Test raising error when env var not set."""
        monkeypatch.delenv("DIFFDOCK_PATH", raising=False)

        with pytest.raises(EnvironmentError, match="DIFFDOCK_PATH"):
            get_diffdock_path()

    def test_raises_when_path_not_exists(self, monkeypatch):
        """Test raising error when path doesn't exist."""
        monkeypatch.setenv("DIFFDOCK_PATH", "/nonexistent/path")

        with pytest.raises(EnvironmentError, match="does not exist"):
            get_diffdock_path()


class TestParseConfidenceFromFilename:
    """Tests for _parse_confidence_from_filename function."""

    def test_positive_confidence(self):
        """Test parsing positive confidence."""
        result = _parse_confidence_from_filename("rank1_confidence0.95.sdf")
        assert result == pytest.approx(0.95)

    def test_negative_confidence(self):
        """Test parsing negative confidence."""
        result = _parse_confidence_from_filename("rank2_confidence-1.23.sdf")
        assert result == pytest.approx(-1.23)

    def test_no_confidence(self):
        """Test filename without confidence."""
        result = _parse_confidence_from_filename("rank1.sdf")
        assert result is None

    def test_zero_confidence(self):
        """Test zero confidence."""
        result = _parse_confidence_from_filename("rank1_confidence0.00.sdf")
        assert result == pytest.approx(0.0)


class TestFindResultsDir:
    """Tests for _find_results_dir function."""

    def test_finds_standard_location(self, tmp_path):
        """Test finding results in standard location."""
        protein_pdb = tmp_path / "protein.pdb"
        results_dir = tmp_path / "protein"
        results_dir.mkdir()
        (results_dir / "rank1.sdf").touch()

        result = _find_results_dir(tmp_path, protein_pdb)

        assert result == results_dir

    def test_finds_with_suffix_removed(self, tmp_path):
        """Test finding results with _protein suffix removed."""
        protein_pdb = tmp_path / "test_protein.pdb"
        results_dir = tmp_path / "test"
        results_dir.mkdir()
        (results_dir / "rank1.sdf").touch()

        result = _find_results_dir(tmp_path, protein_pdb)

        assert result == results_dir

    def test_falls_back_to_output_dir(self, tmp_path):
        """Test falling back to output directory."""
        protein_pdb = tmp_path / "protein.pdb"

        result = _find_results_dir(tmp_path, protein_pdb)

        assert result == tmp_path


class TestDockingPose:
    """Tests for DockingPose dataclass."""

    def test_high_confidence(self, tmp_path):
        """Test high confidence interpretation."""
        pose = DockingPose(
            sdf_path=tmp_path / "test.sdf",
            rank=1,
            confidence=0.5,
        )
        assert pose.confidence_interpretation == "high"

    def test_moderate_confidence(self, tmp_path):
        """Test moderate confidence interpretation."""
        pose = DockingPose(
            sdf_path=tmp_path / "test.sdf",
            rank=1,
            confidence=-0.5,
        )
        assert pose.confidence_interpretation == "moderate"

    def test_low_confidence(self, tmp_path):
        """Test low confidence interpretation."""
        pose = DockingPose(
            sdf_path=tmp_path / "test.sdf",
            rank=1,
            confidence=-2.0,
        )
        assert pose.confidence_interpretation == "low"


class TestDockingResult:
    """Tests for DockingResult dataclass."""

    def test_best_pose(self, tmp_path):
        """Test best_pose property."""
        poses = [
            DockingPose(tmp_path / "rank1.sdf", 1, 0.9),
            DockingPose(tmp_path / "rank2.sdf", 2, 0.5),
        ]
        result = DockingResult(
            protein_path=tmp_path / "protein.pdb",
            ligand_path=tmp_path / "ligand.sdf",
            output_dir=tmp_path,
            poses=poses,
        )

        assert result.best_pose == poses[0]
        assert result.best_pose.confidence == 0.9

    def test_empty_poses(self, tmp_path):
        """Test best_pose with no poses."""
        result = DockingResult(
            protein_path=tmp_path / "protein.pdb",
            ligand_path=tmp_path / "ligand.sdf",
            output_dir=tmp_path,
            poses=[],
        )

        assert result.best_pose is None


class TestDockLigand:
    """Tests for dock_ligand function."""

    @patch("smoldock.docking.diffdock.subprocess.run")
    def test_successful_docking(self, mock_run, tmp_path, monkeypatch):
        """Test successful docking."""
        # Setup environment
        diffdock_path = tmp_path / "DiffDock"
        diffdock_path.mkdir()
        (diffdock_path / "inference.py").touch()
        monkeypatch.setenv("DIFFDOCK_PATH", str(diffdock_path))

        # Setup mock
        mock_run.return_value = MagicMock(returncode=0, stderr="", stdout="")

        # Create input files
        protein = tmp_path / "protein.pdb"
        protein.touch()
        ligand = tmp_path / "ligand.sdf"
        ligand.touch()

        # Create output
        output_dir = tmp_path / "output"
        output_dir.mkdir()
        results_dir = output_dir / "protein"
        results_dir.mkdir()
        (results_dir / "rank1_confidence0.95.sdf").touch()
        (results_dir / "rank2_confidence0.80.sdf").touch()

        result = dock_ligand(
            protein_pdb=protein,
            ligand_sdf=ligand,
            output_dir=output_dir,
        )

        assert isinstance(result, DockingResult)
        assert len(result.poses) == 2
        assert result.best_pose.confidence == pytest.approx(0.95)

    @patch("smoldock.docking.diffdock.subprocess.run")
    def test_missing_inference_script(self, mock_run, tmp_path, monkeypatch):
        """Test error when inference.py is missing."""
        diffdock_path = tmp_path / "DiffDock"
        diffdock_path.mkdir()
        # Don't create inference.py
        monkeypatch.setenv("DIFFDOCK_PATH", str(diffdock_path))

        protein = tmp_path / "protein.pdb"
        protein.touch()
        ligand = tmp_path / "ligand.sdf"
        ligand.touch()

        with pytest.raises(RuntimeError, match="inference.py not found"):
            dock_ligand(
                protein_pdb=protein,
                ligand_sdf=ligand,
                output_dir=tmp_path / "output",
            )
