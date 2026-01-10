"""Tests for ligand preparation module."""

import pytest
from pathlib import Path
from unittest.mock import patch, MagicMock

from smoldock.ligand.gypsum import (
    prepare_ligand,
    LigandResult,
)


class TestPrepareLigand:
    """Tests for prepare_ligand function."""

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_successful_preparation(self, mock_prepare, tmp_path):
        """Test successful ligand preparation."""
        # Setup mock
        mock_prepare.return_value = None

        # Create fake output files
        (tmp_path / "ligand.sdf").touch()
        (tmp_path / "ligand_1.sdf").touch()

        result = prepare_ligand(
            smiles="CCO",
            output_dir=tmp_path,
            name="ethanol",
        )

        assert isinstance(result, LigandResult)
        assert result.input_smiles == "CCO"
        assert result.num_variants == 2
        assert len(result.sdf_files) == 2
        mock_prepare.assert_called_once()

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_creates_input_file(self, mock_prepare, tmp_path):
        """Test that SMILES input file is created."""
        mock_prepare.return_value = None
        (tmp_path / "test.sdf").touch()

        prepare_ligand(smiles="CCO", output_dir=tmp_path)

        input_file = tmp_path / "input.smi"
        assert input_file.exists()
        content = input_file.read_text()
        assert "CCO" in content

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_ph_parameters(self, mock_prepare, tmp_path):
        """Test pH parameters are passed correctly."""
        mock_prepare.return_value = None
        (tmp_path / "test.sdf").touch()

        prepare_ligand(
            smiles="CCO",
            output_dir=tmp_path,
            min_ph=6.5,
            max_ph=8.0,
        )

        # Check args passed to prepare_molecules
        call_args = mock_prepare.call_args[0][0]
        assert call_args["min_ph"] == 6.5
        assert call_args["max_ph"] == 8.0

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_max_variants(self, mock_prepare, tmp_path):
        """Test max_variants parameter."""
        mock_prepare.return_value = None
        (tmp_path / "test.sdf").touch()

        prepare_ligand(
            smiles="CCO",
            output_dir=tmp_path,
            max_variants=10,
        )

        call_args = mock_prepare.call_args[0][0]
        assert call_args["max_variants_per_compound"] == 10

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_failure_handling(self, mock_prepare, tmp_path):
        """Test handling of Gypsum-DL failure."""
        mock_prepare.side_effect = Exception("Error processing molecule")

        with pytest.raises(RuntimeError, match="Gypsum-DL failed"):
            prepare_ligand(smiles="invalid", output_dir=tmp_path)

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_default_output_file(self, mock_prepare, tmp_path):
        """Test handling of default Gypsum output file."""
        mock_prepare.return_value = None

        # Create default output file
        default_output = tmp_path / "gypsum_dl_output.sdf"
        default_output.touch()

        result = prepare_ligand(
            smiles="CCO",
            output_dir=tmp_path,
            separate_files=False,
        )

        assert len(result.sdf_files) >= 1

    @patch("gypsum_dl.Start.prepare_molecules")
    def test_no_output_raises_error(self, mock_prepare, tmp_path):
        """Test that missing output raises error."""
        mock_prepare.return_value = None
        # Don't create any output files

        with pytest.raises(RuntimeError, match="No SDF output found"):
            prepare_ligand(smiles="CCO", output_dir=tmp_path)


class TestLigandResult:
    """Tests for LigandResult dataclass."""

    def test_dataclass_creation(self, tmp_path):
        """Test creating LigandResult."""
        sdf_files = [tmp_path / "mol.sdf"]
        result = LigandResult(
            input_smiles="CCO",
            sdf_files=sdf_files,
            num_variants=1,
        )

        assert result.input_smiles == "CCO"
        assert result.num_variants == 1
        assert len(result.sdf_files) == 1

    def test_empty_result(self):
        """Test LigandResult with defaults."""
        result = LigandResult(input_smiles="CCO")

        assert result.sdf_files == []
        assert result.num_variants == 0
