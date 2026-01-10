"""Tests for protein folding module."""

import pytest
from pathlib import Path
from unittest.mock import patch, MagicMock
import json

from smoldock.folding.boltz import (
    create_boltz_yaml,
    fold_protein,
    FoldingResult,
)


class TestCreateBoltzYaml:
    """Tests for create_boltz_yaml function."""

    def test_creates_yaml_file(self, tmp_path):
        """Test creating a YAML input file."""
        output = tmp_path / "test.yaml"
        sequence = "MKTIIALSYI"

        result = create_boltz_yaml(sequence, output)

        assert result == output
        assert output.exists()

    def test_yaml_content(self, tmp_path):
        """Test YAML content structure."""
        import yaml

        output = tmp_path / "test.yaml"
        sequence = "MKTIIALSYI"
        chain_id = "B"

        create_boltz_yaml(sequence, output, chain_id=chain_id)

        with open(output) as f:
            data = yaml.safe_load(f)

        assert data["version"] == 1
        assert len(data["sequences"]) == 1
        assert data["sequences"][0]["protein"]["id"] == "B"
        assert data["sequences"][0]["protein"]["sequence"] == sequence


class TestFoldProtein:
    """Tests for fold_protein function."""

    @patch("smoldock.folding.boltz.subprocess.run")
    @patch("smoldock.folding.boltz.cif_to_pdb")
    def test_successful_folding(self, mock_cif_to_pdb, mock_run, tmp_path):
        """Test successful protein folding."""
        # Setup mock
        mock_run.return_value = MagicMock(returncode=0, stderr="", stdout="")

        # Create fake output structure
        predictions_dir = tmp_path / "predictions" / "input"
        predictions_dir.mkdir(parents=True)
        cif_file = predictions_dir / "input_model_0.cif"
        cif_file.touch()

        # Create confidence file
        confidence_data = {"ptm": 0.85, "plddt": [80, 85, 90]}
        with open(predictions_dir / "input_confidence.json", "w") as f:
            json.dump(confidence_data, f)

        pdb_path = tmp_path / "protein.pdb"
        mock_cif_to_pdb.return_value = pdb_path

        # Run
        result = fold_protein(
            sequence="MKTIIALSYI",
            output_dir=tmp_path,
            use_msa_server=True,
        )

        # Verify
        assert isinstance(result, FoldingResult)
        assert result.cif_path == cif_file
        assert result.ptm_score == 0.85
        assert result.plddt_mean == pytest.approx(85.0)
        mock_run.assert_called_once()

    @patch("smoldock.folding.boltz.subprocess.run")
    def test_folding_failure(self, mock_run, tmp_path):
        """Test handling of folding failure."""
        mock_run.return_value = MagicMock(
            returncode=1,
            stderr="Error: Something went wrong",
            stdout="",
        )

        with pytest.raises(RuntimeError, match="Boltz prediction failed"):
            fold_protein(
                sequence="MKTIIALSYI",
                output_dir=tmp_path,
            )

    @patch("smoldock.folding.boltz.subprocess.run")
    def test_msa_flag(self, mock_run, tmp_path):
        """Test MSA server flag is passed correctly."""
        mock_run.return_value = MagicMock(returncode=0)

        # Create minimal output structure
        predictions_dir = tmp_path / "predictions" / "input"
        predictions_dir.mkdir(parents=True)
        (predictions_dir / "input_model_0.cif").touch()

        with patch("smoldock.folding.boltz.cif_to_pdb"):
            try:
                fold_protein(
                    sequence="MKTII",
                    output_dir=tmp_path,
                    use_msa_server=True,
                )
            except:
                pass

        # Check that --use_msa_server was in the command
        call_args = mock_run.call_args[0][0]
        assert "--use_msa_server" in call_args
