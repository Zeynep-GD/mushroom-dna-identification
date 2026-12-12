# P04-R ITSx run evidence

The `p04r.*` files are the profile caller's raw outputs for the verified 300-record archive. The four FASTAs are intermediate profile evidence. The project validates them against the positions table and the original GenBank records before extracting exact ITS intervals.

- Upstream ITSx 1.1.3 archive SHA-256 `6f6d7ff6350f82439dee5348f6e8bda512be25193c603d4e56cc215c520091bf`.
- Upstream fungal `F.hmm` SHA-256 `a8c38c5c82b7ef680595bb8c22e6437d1b591a6ae22cbe13d29f6988ec2aed37`.
- Exported input FASTA SHA-256 `690e982038a951f2e368b95405f768324782e103b1ccc3eb510a934f5d3330f8`.
- Windows HMMER 3.3.2 bundle SHA-256 `19ce00c5dcdead0cdcb1f89cfafac299521afa79296e9a671baf73a64b7385eb`, verified against its published release digest.

The checked run used Git for Windows Bash and Perl. In the ignored workspace scratch directory containing the release, HMMER bundle and exported `archive.fasta`, the Windows test ran the following commands. The two changed shell probes do not change the profiles or search commands. The default search mode calls real `hmmsearch`. This command leaves profile-index reset off.

```bash
export PATH="$PWD/hmmer:$PATH"
sed -E 's/which (hmmscan|hmmpress)`/which hmmsearch`/g' ITSx_1.1.3/ITSx > ITSx_1.1.3/ITSx-local
perl ITSx_1.1.3/ITSx-local -p ITSx_1.1.3/ITSx_db/HMMs -i archive.fasta -o archive \
  -t F --complement T --save_regions ITS1,5.8S,ITS2 --only_full T --preserve T --positions T --cpu 2
```

The included outputs were captured with prefix `archive` and copied into the repository under prefix `p04r`. The [preprocessing guide](../../docs/data_preprocessing.md#itsx-workflow-and-reproducibility) also gives a supported WSL/Ubuntu installation and an unmodified upstream command. [Official ITSx release](https://microbiology.se/software/itsx/) · [Windows HMMER release](https://github.com/CompMetEng/toolbox-assets/releases/tag/hmmer-3.3.2)

## P04-R4 / P04-FINAL combined 330-record ITSx evidence

The `p04r4.*` files archive the completed ITSx 1.1.3 (`-t F --complement T --save_regions ITS1,5.8S,ITS2 --only_full T --preserve T --positions T`) run over all **330 verified GenBank records** (the 300 frozen P03 records plus the 30 supplementary *Chlorophyllum molybdites* records collected in P04-R4). Both *Amanita muscaria* (50 historical records) and *Chlorophyllum molybdites* (30 supplementary records) remain archived for full offline audit reproducibility, while the final five-species benchmark publishes only active catalog species.

- Input sequences: `330` (ITS detected: `327`, chimeric: `0`, finished `Sat Dec 12 18:16:46 2026`).
- `p04r4.5_8S.fasta` SHA-256 `2c1fd68ae76a4674c3343962f9bd315a5290c62f4c2813d39ef83e5251507977`
- `p04r4.full.fasta` SHA-256 `1a539b1846da6084d615612906cdb0b537481d74fe740adc0a77c2a728a524b6`
- `p04r4.ITS1.fasta` SHA-256 `352195120212c2b5f2d3855ac3232868fea102402e34ebec21ee40512159cc6c`
- `p04r4.ITS2.fasta` SHA-256 `71f9301f5cea0bb536e1568f4b5ba0b7af07c0845abcd480d1b838070e551adf`
- `p04r4.positions.txt` SHA-256 `544d89ea88d13d0cf28fd41048aed31b2b1cc48361c31c2dfa0ea664ee913d8e`
- `p04r4.summary.txt` SHA-256 `fe87a1002f8c0f3f0cfac4d1ca24579b4d5474f43aa2577ce5de496c6a1276f3`
