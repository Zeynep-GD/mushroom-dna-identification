# Pre-P14-FINAL release

Snapshot of dataset publication artifacts, P09 and P10, and Duhan's P13 benchmark from
`88f643d` before the approved reference revision. Paths below this directory mirror
their original repository locations. The root `data/raw/` and `results/itsx/` archives
are shared with the active release and remain in place.

- **Historical 71** includes QB044644.1. P09/P10 use the `A_full` scenario tag.
  Unsuffixed P13 prediction scenario names in this archive use 71 specimens.
- **Historical 70 sensitivity** drops QB044644.1. P09 subsets the full matrix and P10
  realigns independently (`B_without` tags). P13 uses `without_QB044644.1` suffixes and
  fold-specific calibration.
- **Active 70** is published under root `data/processed/` and root `results/`. Its
  fold manifests were regenerated. The application-policy benchmark is distinct from the
  fold-calibrated track. P09 and P10 reuse validated historical reduced numerical evidence.

The original code, configuration and installed-tool instructions remain available at
`88f643d`. At that revision NW/SW used +2/−1/−2, the application threshold fields were
unset, and P13 tuned thresholds within folds. Historical benchmark and MAFFT environment
records are included with the results. [Finalization report](../../../docs/final_dataset_and_blast_validation.md)
