# Windows setup for BLAST+ and MAFFT

Run these commands in PowerShell from the repository root after creating the Python environment in the [README](../README.md).

## BLAST+ 2.17.0+

Use the official NCBI x64 Windows archive. The checksum supplied by NCBI checks the download for corruption. The commands install the binaries under the local virtual environment directory.

```powershell
$root = New-Item -ItemType Directory -Force '.venv/blast-tool'
$archive = Join-Path $root.FullName 'ncbi-blast-2.17.0+-x64-win64.tar.gz'
$url = 'https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/ncbi-blast-2.17.0+-x64-win64.tar.gz'
Invoke-WebRequest $url -OutFile $archive
Invoke-WebRequest "$url.md5" -OutFile "$archive.md5"
$expected = [regex]::Match((Get-Content -Raw "$archive.md5"), '[a-fA-F0-9]{32}').Value
if ((Get-FileHash -Algorithm MD5 $archive).Hash -ne $expected) { throw 'BLAST+ archive checksum mismatch' }
tar.exe -xzf $archive -C $root.FullName
if ($LASTEXITCODE -ne 0) { throw 'BLAST+ extraction failed' }
$env:BLAST_BIN = (Resolve-Path '.venv/blast-tool/ncbi-blast-2.17.0+/bin').Path
foreach ($tool in 'blastn','makeblastdb','blastdbcmd') { & (Join-Path $env:BLAST_BIN "$tool.exe") -version }
```

For an existing installation, set `BLAST_BIN` to the directory containing `blastn.exe`, `makeblastdb.exe` and `blastdbcmd.exe`.

## MAFFT 7.526

See the [MAFFT installation and reproduction commands](phylogenetic_analysis.md#historical-p10-setup-and-reproduction). Set `MAFFT_EXE` to the installed `mafft.bat` launcher and verify it with `& $env:MAFFT_EXE --version`.
