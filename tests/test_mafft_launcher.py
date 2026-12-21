import os

import pytest

from src.analysis.mafft_adapter import _run_mafft


@pytest.mark.skipif(os.name != "nt", reason="Windows batch launcher")
def test_batch_launcher_runs_without_current_directory_search(tmp_path, monkeypatch):
    launcher = tmp_path / "fake.bat"
    launcher.write_text("@echo off\r\necho v7.526\r\n", encoding="ascii")
    monkeypatch.setenv("NoDefaultCurrentDirectoryInExePath", "1")
    assert "v7.526" in _run_mafft(launcher, ["--version"], 30).stdout
