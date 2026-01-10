"""Tests for utility functions."""

import tempfile
from pathlib import Path

import pytest

from smoldock.utils.io import (
    ensure_dir,
    parse_sdf_files,
    read_fasta,
    write_smiles_file,
)


class TestEnsureDir:
    """Tests for ensure_dir function."""

    def test_creates_new_directory(self, tmp_path):
        """Test creating a new directory."""
        new_dir = tmp_path / "new_subdir"
        assert not new_dir.exists()

        result = ensure_dir(new_dir)

        assert new_dir.exists()
        assert new_dir.is_dir()
        assert result == new_dir

    def test_existing_directory(self, tmp_path):
        """Test with existing directory."""
        result = ensure_dir(tmp_path)
        assert result == tmp_path

    def test_nested_directories(self, tmp_path):
        """Test creating nested directories."""
        nested = tmp_path / "a" / "b" / "c"
        result = ensure_dir(nested)

        assert nested.exists()
        assert result == nested


class TestWriteSmilesFile:
    """Tests for write_smiles_file function."""

    def test_writes_smiles(self, tmp_path):
        """Test writing SMILES to file."""
        output = tmp_path / "test.smi"
        smiles = "CCO"
        name = "ethanol"

        result = write_smiles_file(smiles, output, name)

        assert result == output
        assert output.exists()
        content = output.read_text()
        assert "ethanol" in content
        assert "CCO" in content

    def test_default_name(self, tmp_path):
        """Test with default molecule name."""
        output = tmp_path / "test.smi"
        write_smiles_file("CCO", output)

        content = output.read_text()
        assert "ligand" in content


class TestReadFasta:
    """Tests for read_fasta function."""

    def test_reads_simple_fasta(self, tmp_path):
        """Test reading a simple FASTA file."""
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">protein1\nMKTIIALSYI\nFCLVFADYKD\n")

        header, sequence = read_fasta(fasta)

        assert header == "protein1"
        assert sequence == "MKTIIALSYIFCLVFADYKD"

    def test_reads_multiline_sequence(self, tmp_path):
        """Test reading FASTA with multiple sequence lines."""
        fasta = tmp_path / "test.fasta"
        fasta.write_text(">test|description\nAAA\nBBB\nCCC\n")

        header, sequence = read_fasta(fasta)

        assert header == "test|description"
        assert sequence == "AAABBBCCC"


class TestParseSdfFiles:
    """Tests for parse_sdf_files function."""

    def test_finds_sdf_files(self, tmp_path):
        """Test finding SDF files in directory."""
        (tmp_path / "mol1.sdf").touch()
        (tmp_path / "mol2.sdf").touch()
        (tmp_path / "other.txt").touch()

        result = parse_sdf_files(tmp_path)

        assert len(result) == 2
        assert all(f.suffix == ".sdf" for f in result)

    def test_empty_directory(self, tmp_path):
        """Test with empty directory."""
        result = parse_sdf_files(tmp_path)
        assert result == []

    def test_sorted_results(self, tmp_path):
        """Test that results are sorted."""
        (tmp_path / "z_mol.sdf").touch()
        (tmp_path / "a_mol.sdf").touch()

        result = parse_sdf_files(tmp_path)

        assert result[0].name == "a_mol.sdf"
        assert result[1].name == "z_mol.sdf"
