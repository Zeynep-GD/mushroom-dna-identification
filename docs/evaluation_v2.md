# Evaluation v2: decision policy calibration and independent test

Written on 2026-12-21, **before** any calibration run of this round and before any
independent test record was aligned. Changes after this date are listed under
"Amendments" with a reason.

## Scope

NW, SW and local BLAST+ are unchanged, including scoring (+2/-1, gap -2) and ranking.
Only the decision policy may change: minimum identity, minimum query coverage,
minimum margin and a new minimum query length. The baseline policy 95 / 80 / 1 / 0
is reported next to every new policy.

## Outcomes and rates

| Query | Outcome | Name |
| --- | --- | --- |
| Species in the reference set | named correctly | correct identification |
| Species in the reference set | named wrongly | wrong species |
| Species in the reference set | UNKNOWN or AMBIGUOUS | withheld |
| Species not in the reference set | UNKNOWN or AMBIGUOUS | correct rejection |
| Species not in the reference set | any name | false acceptance |

False acceptance rate = named outside-reference queries / all outside-reference
queries. AMBIGUOUS is always counted separately as well. Rates used for selection
give every species the same weight and, inside a species, every haplotype the same
weight. Raw counts are reported too.

## Calibration data (already seen)

* The 70 library records. A known-species query is compared without its own
  haplotype and specimen group. An outside-reference query is compared without
  every record of its species.
* Fragments of the library records: 25, 50 and 75 percent, each at the start,
  middle, end and the seeded position of the existing benchmark.
* Fixed lengths 50, 75, 100, 125, 150, 175, 200, 250, 300, 400 and 500 bp at the
  start, middle and end.
* Real partial GenBank records of the five species that quality control rejected.
* Real records of *Amanita muscaria* and *Chlorophyllum molybdites* (outside
  reference), including the two pilot records OR058506.1 and PZ466444.1.

Fragments of one record are not independent observations.

## Selection rule

Strata: `full`, `frag75`, `frag50`, `frag25`, `real`, and `bp` (the fixed lengths).

1. **Constraint:** the false acceptance rate is at most 5 percent in *every* stratum.
   A pooled rate is not enough, because easy strata would hide a bad one.
2. **Objective:** maximise the mean correct identification rate over `full`,
   `frag75`, `frag50`, `frag25` and `real`.
3. Ties: smallest minimum length, then smallest margin, then smallest coverage,
   then the middle of the longest run of identity values.
4. Wrong-species names among known-species queries are reported. A candidate that
   raises their rate above the baseline is rejected.

Grid: identity 80-100 in steps of 0.5; coverage 50-100 in steps of 5; margin 0,
0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 5, 7.5, 10; minimum length 0, 50, 75, 100, 125,
150, 175, 200, 225, 250, 300, 350, 400. Margin units stay as they are: rank-score
points for NW/SW, relative bit-score lead in percent for BLAST+.

**Common or per-method policy.** One shared policy is preferred. A per-method
policy is proposed only if, under the same constraint, it raises the objective by
at least 5 points for that method. NW and SW share a margin unit; BLAST+ does not,
so a different BLAST+ margin is allowed under the same 5-point rule.

**Stability check.** The selection is repeated with one species left out (both as a
query species and as a reference) and then applied to that species.

**If no setting meets the constraint,** this is reported as the result. The target
is not relaxed silently.

## Independent test

New GenBank records that no earlier step of the project or of this evaluation has
aligned. Outside-reference species are different from the calibration species.
The records stay in `data/external/` and never enter the reference library.

Acceptance criteria for a record, fixed before download:

* organism name equals the target species; definition names the internal transcribed
  spacer; not marked UNVERIFIED;
* a specimen voucher, strain, isolate or culture collection entry;
* ITS1, 5.8S and ITS2 covered; extracted interval between 450 and 900 bp;
* only A, C, G, T in the extracted interval;
* accession not present anywhere in the existing project files.

The first records returned by the NCBI query that pass are taken, up to 5 per
species, without looking at any identification result. No record is removed because
of its result.

The frozen policy and the baseline are run once on this set (full ITS and 25, 50,
75 percent fragments). No threshold is changed afterwards. Counts and Wilson 95
percent intervals are reported.

## Robustness experiments (report only, not used for selection)

Substitutions, insertions and deletions at 0.5, 1, 2, 3 and 5 percent (5 seeds),
fragment position effects, haplotype-balanced scores, the suspect record QB044644.1
as a sensitivity run, and runtime.

## Limits

Five species, 32 distinct reference sequences and a few dozen external records
cannot establish general species-identification performance. A false acceptance
rate measured here applies to the sampled species only.

## Amendments

### A1 (2026-12-21, before any calibration run)

These replace the corresponding text above.

* **Weighting.** Positions are averaged inside a record, records inside their
  haplotype group, groups inside their species, species inside a stratum. The same
  weighting is used for correct identification, false acceptance and wrong-species
  rates and for the baseline. Real records are grouped by `specimen_group`.
* **Strata.** Known species: `full`, `frag75`, `frag50`, `frag25`, `real`, `bp`.
  Outside reference: the same six for species removed from the library
  (`removed:*`) and, separately, `full`, `frag75/50/25`, `bp` and `real` for the
  genuine outside species (`outsider:*`). The 5 percent constraint applies to each
  outside stratum on its own.
* **Against rejecting everything.** `bp` is part of the objective (the mean is over
  six known-species strata). A candidate is rejected if its `full` correct rate is
  more than 1 point below the baseline.
* **Margins** are chosen separately for NW, SW and BLAST+. BLAST+ results with a
  single species hit pass any margin; they are counted and reported.
* **Minimum length** means submitted query bases.
* **Uncertainty.** The 5 percent figure is an empirical constraint on these
  queries, not a population guarantee. Fragments are not independent, so intervals
  are bootstrap intervals that resample haplotype groups (calibration) or records
  (test); per-species counts are also listed.
* **Test independence.** A test record is also excluded if its specimen voucher
  appears in the earlier project files. A test sequence identical to a library
  sequence is kept but reported separately as a previously seen barcode. The test
  species list and the retrieval order are fixed in `data/external/README.md`
  before download.

### A2 (2026-12-21, after calibration, before the independent test was run)

The grid search returned: NW 93.5 / 50 / 0 / 0, SW 96.5 / 50 / 1.5 / 0 and BLAST+
96.5 / 50 / 7.5 / 0 (identity / coverage / margin / minimum length). The frozen
policy departs from it in three places. All three depart towards more caution or
towards the baseline, and were decided without any test result.

| Method | Frozen policy | Why it differs from the grid result |
| --- | --- | --- |
| NW | 95 / 80 / 1 / 50 | The selected setting gains only 0.4 points over the baseline (3 real records), far below the 5-point rule, so NW is left as it was. |
| SW | 96.5 / 80 / 1.5 / 50 | see below |
| BLAST+ | 96.5 / 80 / 7.5 / 50 | see below |

* **Coverage stays at 80.** The grid preferred 50 for a gain of 0.11 points (one
  real record). The calibration has no chimeric or partly unrelated query, so it
  cannot test what the coverage gate protects against.
* **Minimum length 50 bp.** No calibration query is shorter than 50 bp, so there is
  no evidence about shorter ones and the application names no species for them.
  This changes no calibration result. The data did *not* show that a longer cut-off
  is needed to reach the target.

**Stability warning.** When one of the two *Agaricus* species is left out of the
selection, the search picks a much lower identity threshold (86-87.5), which then
names almost every sequence of the left-out species as its sister species (about
90-100 percent false acceptance). The 96.5 percent threshold therefore rests on
this one pair of close relatives. It cannot be expected to reject an outside
species that is closer than that to a library species.

## Saved results and interpretation

[Held-out predictions and summaries](../results/tables/evaluation_v2/) · [Figures](../results/figures/evaluation_v2/) · [Report, sections 7.11–8.5](report/CENG461_Term_Project_Report.pdf)

The sequencing-error runs used three seeds per error condition, as recorded in the
saved results. The independent panel showed two different summaries. The Wilson
intervals are for raw event counts. The bootstrap intervals resample records for
the species-weighted estimates. Neither treats fragments of the same record as
independent biological samples.

For context on fungal ITS variation and interpretation, see
[Vu et al. (2019)](https://pmc.ncbi.nlm.nih.gov/articles/PMC6020082/),
[Nilsson et al. (2008)](https://pmc.ncbi.nlm.nih.gov/articles/PMC2614188/) and
[Raja et al. (2017)](https://pmc.ncbi.nlm.nih.gov/articles/PMC5368684/).
These studies cover different fungal groups and do not validate the project thresholds.
