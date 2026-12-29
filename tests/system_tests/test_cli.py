"""These tests verify that the crema CLI works as expected."""

from pathlib import Path
import subprocess


def test_cli_basic(basic_tide_txt, tmp_path):
    """Test that the basic cli works."""
    cmd = ["crema", "assign-confidence", "--output_dir", tmp_path]
    cmd += ["-e", "0.5", basic_tide_txt]
    subprocess.run(cmd, check=True)
    assert Path(tmp_path, "crema.psms.txt").exists()
    assert Path(tmp_path, "crema.peptides.txt").exists()
    assert Path(tmp_path, "crema.proteins.txt").exists()
    assert Path(tmp_path, "crema.log.txt").exists()


def test_cli_custom_root(basic_tide_txt, tmp_path):
    """Test that the cli works with custom file root."""
    cmd = ["crema", "assign-confidence", "-o", tmp_path]
    cmd += ["-f", "myFileRoot", "-e", "0.5"]
    cmd.append(basic_tide_txt)
    subprocess.run(cmd, check=True)
    assert Path(tmp_path, "myFileRoot.crema.psms.txt").exists()
    assert Path(tmp_path, "myFileRoot.crema.peptides.txt").exists()
    assert Path(tmp_path, "myFileRoot.crema.proteins.txt").exists()
    assert Path(tmp_path, "myFileRoot.crema.log.txt").exists()


def test_real(real_tide_txt, tmp_path):
    """Test that crema works on real Crux results"""
    cmd = [
        "crema",
        "assign-confidence",
        "--output_dir",
        tmp_path,
        *real_tide_txt,
    ]
    subprocess.run(cmd, check=True)
    assert Path(tmp_path, "crema.psms.txt").exists()
    assert Path(tmp_path, "crema.peptides.txt").exists()
    assert Path(tmp_path, "crema.proteins.txt").exists()
    assert Path(tmp_path, "crema.log.txt").exists()


def test_cli_requires_subcommand(basic_tide_txt):
    """The old form, without a subcommand, must be rejected."""
    cmd = ["crema", basic_tide_txt]
    result = subprocess.run(cmd, capture_output=True, text=True)
    assert result.returncode == 2
    assert "invalid choice" in result.stderr
