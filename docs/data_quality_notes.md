# Data quality notes for joint review

Written by Duhan on 15 December 2026 while preparing the benchmark. The dataset was **not** changed.
Zeynep owns the dataset, and each point below needs a joint decision.

## 1. `QB044644.1` looks mislabelled

The record is labelled *Pleurotus ostreatus* (isolate BBC-PO1, unpublished direct submission).

| Evidence | Result |
| --- | --- |
| NW identity to the other 13 *P. ostreatus* records | about 67 % (those 13 share at least 98.3 % with each other) |
| Identity by region against a typical *P. ostreatus* | ITS1 53.7 %, 5.8S 94.3 %, ITS2 65.5 % |
| Orientation | normal, so a reversed sequence does not explain the difference |
| NCBI `blastn` against `core_nt`, 15 December 2026 | 97–99 % identity to several *Chalciporus rubinellus* records (EU685111: 99.05 %) |
| Only 100 % hit | OM779115, which is also labelled *P. ostreatus* |

**What this supports.** The sequence does not fit the other *P. ostreatus* records. A wrong label or a
contaminated sample is likely.

**What it does not prove.** BLAST hits cannot establish the true species or the cause without the
voucher specimen. GenBank labels can be wrong too.

**Effect on the results.** It is the only full-length error of all three methods. They report it as
*unknown*. All main results keep the record (71 queries). A separate sensitivity analysis leaves it
out (70 queries). Removing a record after seeing that it causes an error can only raise the score, so
the 70-query result must not replace the main one.

**Decision needed.** Keep it and explain it (current state), or exclude it with a documented rule that
does not refer to the benchmark result.

## 2. Records are not independent

- The 71 records contain 33 different sequences in 32 haplotype groups. Repeated haplotypes are
  counted several times, also in LOHO.
- In LOSO, 48 of 71 queries still have their haplotype among the references. That is the intended
  "known barcode" case, and it is easier than meeting a new haplotype. Report both groups.
- 53 of 71 GenBank records cite no published article, including all 12 *Agaricus xanthodermus* records.

## 3. Line endings broke the raw data check on Windows

With `core.autocrlf=true`, Git converted the 30 files in `data/raw/supplementary/` to CRLF. Their
SHA-256 values then differed from the manifest and `python -m scripts.prepare_data --publish-final`
stopped. `.gitattributes` now protects this folder in the same way as `data/raw/ncbi/`.

An existing clone still has the converted files. After getting the fix, delete and restore them once:

```powershell
Remove-Item data/raw/supplementary/*.gb
git checkout -- data/raw/supplementary
```
