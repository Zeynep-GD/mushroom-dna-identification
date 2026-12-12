# P02 · Species research and dataset feasibility

**Project** · Comparative DNA Sequence Analysis and Molecular Identification of Edible and Poisonous Mushrooms  
**Course** · CENG461 Bioinformatics  
**Task owner** · Zeynep Gerçekdoğan  
**Evidence checked** · 10 December 2026

## Objective and provisional decision

Assess whether six proposed mushrooms have enough traceable public fungal ITS records for a balanced species-identification experiment. The names and literature categories in [the species catalog](../data/species.csv) are verified. Inclusion in the collection remains provisional. The current evidence supports retaining five candidates for further work and asking the team whether to keep *Amanita caesarea* at a lower sample target or assess an edible replacement. The labels are academic attributes of named taxa. Never use this project to decide whether a mushroom is safe to eat.

## Biological background

DNA barcoding compares a standardized DNA region from an unknown specimen with identified reference material. In the fungal nuclear ribosomal repeat, **ITS1** lies between the 18S and 5.8S rRNA genes. **ITS2** lies between 5.8S and the large-subunit rRNA gene. The full ITS region used in this project comprises ITS1, 5.8S and ITS2, with the outer rRNA flanks trimmed after boundaries are established. Conserved rRNA regions help anchor the sequence, and the faster-evolving spacers often distinguish fungal species. Schoch et al. supported ITS as the primary fungal barcode based on its discriminatory power and practical coverage across fungi. Close species can share ITS variants, one organism can carry multiple variants, and public identifications can be wrong. Additional loci or expert specimen evidence may be needed. [Schoch et al. (2012), PNAS 109, 6241–6246](https://doi.org/10.1073/pnas.1117018109)

A partial record may cover only ITS2 or truncate either spacer, even if the title names all three components. Global alignment compares end to end, so missing spacers or extra flanks can change gap counts and identity. Local alignment can find a strong short match, so interpret identity with coverage. Genetic distances from global alignments are comparable when the sequences represent the same biological interval.

A GenBank accession identifies a record. The suffix in its accession.version increases when the sequence changes. A specimen is a physical sample. A voucher is preserved material with a traceable identifier. An isolate is material separated from a source sample, and a strain is a named line or culture. Several records can come from a single specimen or lineage, and different specimens can carry identical sequences. [NCBI sample GenBank record](https://trace.ncbi.nlm.nih.gov/genbank/samplerecord/)

## Taxonomy, categories and identification risks

NCBI Taxonomy EFetch confirmed the current scientific names, families and synonyms. The genus is the first word of each species name. This project follows the current NCBI record label *Agaricus xanthodermus*. Its spelling variant *A. xanthoderma* appears in taxonomy and the clinical literature and should be included in the name audit. [NCBI taxonomy entry](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=83518&mode=node) · [Index Fungorum name record](https://www.indexfungorum.org/names/namesrecord.asp?RecordID=356766)

| Current name | Family | Relevant synonym or variant | Category evidence | Identification and selection considerations |
| --- | --- | --- | --- | --- |
| *Agaricus bisporus* | Agaricaceae | *A. brunnescens*, *Psalliota hortensis* f. *bispora* | Edible. [Cultivated mushroom review](https://doi.org/10.3390/molecules26092463) | Well-documented cultivated comparator. Review close *Agaricus* species such as *A. bitorquis* and repeated cultivar submissions. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=5341&mode=node) · [Agaricus ITS phylogeny](https://doi.org/10.1080/00275514.1999.12061086) |
| *Pleurotus ostreatus* | Pleurotaceae | *Agaricus ostreatus* | Edible. [Cultivated mushroom review](https://doi.org/10.3390/molecules26092463) | Prefer vouchers and published identifications. Close relatives such as *P. pulmonarius* and commercial strain labels can complicate a single-locus identification. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=5322&mode=node) · [Multilocus phylogeny](https://doi.org/10.1186/s43008-020-00031-1) |
| *Amanita caesarea* | Amanitaceae | *Agaricus caesareus* | Edible. [Study of Caesar’s mushroom](https://doi.org/10.3109/13880209.2013.768272) | Useful same-genus comparison with *A. phalloides*. Historical Asian uses of the name can refer to relatives such as *A. caesareoides*. Review vouchers and geography. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=67695&mode=node) · [Caesareae revision](https://doi.org/10.1007/s11557-025-02032-z) · [IUCN assessment](https://redlist.info/iucn/species_view/208468) |
| *Amanita phalloides* | Amanitaceae | *Agaricus phalloides* | Poisonous. [Clinical case series](https://doi.org/10.1002/fsn3.3793) | Reported low ITS variation can limit distinct split groups. *A. subjunquillea* is a documented discrimination challenge. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=67723&mode=node) · [Population and ITS study](https://doi.org/10.1111/j.1469-8137.2009.03097.x) · [Closely related Amanita](https://pmc.ncbi.nlm.nih.gov/articles/PMC6626908/) |
| *Agaricus xanthodermus* | Agaricaceae | *A. xanthoderma*, *Psalliota xanthoderma* | Poisonous. [Clinical case series](https://doi.org/10.1002/fsn3.3793) | Useful same-genus comparison with *A. bisporus*. Verify section Xanthodermatei labels against related yellow stainers such as *A. moelleri*. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=83518&mode=node) · [Section phylogeny](https://doi.org/10.1080/15572536.2006.11832737) |
| *Omphalotus olearius* | Omphalotaceae | *Agaricus olearius* | Poisonous. [Clinical case series](https://doi.org/10.1002/fsn3.3793) | Adds a separate family. *O. illudens* is distinct and has a history of confusion with *O. olearius*. Check older assignments. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/Taxonomy/Browser/wwwtax.cgi?command=show&id=72120&mode=node) · [ITS-based species comparison](https://micocat.org/UNCINULA09/rcmPdf/RCM24_2002/215-223_Omphalotus_illudens_species.pdf) |

## GenBank search and screening

The [feasibility table](../results/tables/species_feasibility.csv) records the exact expanded queries for all six taxa. Substitute the scientific name for NAME, and submit to Entrez ESearch with db=nuccore. The noexp modifier avoids expansion to child taxa.

```text
Primary:
"NAME"[Organism:noexp] AND ("internal transcribed spacer"[Title] OR ITS1[Title] OR ITS2[Title])

Both spacers in the title:
<Primary> AND ((ITS1[Title] AND ITS2[Title]) OR ("internal transcribed spacer 1"[Title] AND "internal transcribed spacer 2"[Title]))

Ribosomal-title sensitivity check:
"NAME"[Organism:noexp] AND ("ribosomal RNA"[Title] OR "ribosomal DNA"[Title] OR rDNA[Title] OR ITS[Title])

RefSeq within the primary search:
<Primary> AND srcdb_refseq[PROP]
```

The exploratory search `"Agaricus bisporus"[Organism] AND "internal transcribed spacer"[Title]` returned 567 hits. It used a different taxon scope and title filter. A second experiment appended `AND "complete sequence"[Title] AND NOT "internal transcribed spacer 1, partial sequence"[Title] AND NOT "internal transcribed spacer 2, partial sequence"[Title]` to the both-spacer query. Entrez warned that the two quoted partial-sequence phrases were unrecognized and altered the translation. That filter was discarded.

For each species, the first five distinct both-spacer matches in the server’s order were reviewed. The first four primary hits repeated IDs in this sample. From the first 50 both-spacer summaries, two additional records per species were selected because their titles claimed full ITS. EFetch GenBank XML supplied the 42 accession versions, lengths, titles, feature locations, source qualifiers and supporting references. The screening also checked raw bases for non-ACGT symbols and hashed uppercased raw bases to detect exact raw-sequence matches. This sample favors records with likely ITS coverage, so its pass rate cannot estimate the QC yield of the whole search pool. The sequence bases were omitted from both evidence files. [NCBI Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/) · [E-utilities guide](https://www.nlm.nih.gov/dataguide/eutilities/utilities.html)

| Species | Primary title hits | Both spacers in title | Ribosomal-title hits | Inspected | Preliminary suitable | Feasibility for ~30 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| *A. bisporus* | 342 | 311 | 366 | 7 | 5 | `feasible` · large pool, published cultures and voucher evidence |
| *P. ostreatus* | 845 | 778 | 891 | 7 | 5 | `feasible` · large pool and vouchers, with complex-level names and duplicates to check |
| *A. caesarea* | 17 | 16 | 25 | 7 | 2 | `insufficient_data` for this target · overlapping search pools are small, and partials and uncertain taxonomy further limit yield |
| *A. phalloides* | 122 | 112 | 159 | 7 | 6 | `conditionally_feasible` · promising provenance and coverage, with identical records and low ITS diversity |
| *A. xanthodermus* | 126 | 119 | 165 | 7 | 1 | `conditionally_feasible` · promising volume, but the first five inspected records report partial ITS |
| *O. olearius* | 34 | 34 | 50 | 7 | 4 | `conditionally_feasible` · the primary pool leaves little margin for attrition |

The both-spacer count is a proxy for potentially relevant records and includes explicit partials. The three counts overlap. The RefSeq filter returned zero within the primary title results for all six candidates. Well-documented submitted references include CBS cultures, collection vouchers and records linked to published datasets. Of 42 records, 23 advanced for QC, 10 were explicitly partial, 8 were held for review, and 1 was excluded as an exact duplicate of an otherwise suitable record. The final usable and independent counts remain unknown.

### Representative accession evidence

The [accession table](../results/tables/inspected_accessions.csv) contains all 42 record titles, versioned URLs, lengths, feature notes and locations, available specimen fields, references, and individual decisions.

| Accession | Raw bp | Preliminary assessment |
| --- | ---: | --- |
| [MH863182.1](https://www.ncbi.nlm.nih.gov/nuccore/MH863182.1) | 755 | *A. bisporus*, CBS:122262. Published barcode survey and full-ITS claim supported by an aggregate feature. Advance for QC. |
| [MH395969.1](https://www.ncbi.nlm.nih.gov/nuccore/MH395969.1) | 702 | *P. ostreatus*, a Tennessee herbarium voucher linked to an ICMP culture. Advance for taxonomy and boundary review. |
| [KU714579.1](https://www.ncbi.nlm.nih.gov/nuccore/KU714579.1) | 696 | *A. caesarea*, HKAS:62895. Separate features place ITS1 at 178–331, 5.8S at 332–493 and ITS2 at 494–634. Advance for QC. |
| [PV987790.1](https://www.ncbi.nlm.nih.gov/nuccore/PV987790.1) | 614 | Submitted as *A. caesarea*, voucher LB012 from Viet Nam. Hold for taxonomic review because the documented range centers on the Mediterranean and Black Sea. |
| [PZ466496.1](https://www.ncbi.nlm.nih.gov/nuccore/PZ466496.1), [PZ382592.1](https://www.ncbi.nlm.nih.gov/nuccore/PZ382592.1) | 672 each | *A. phalloides*, different iNaturalist identifiers with identical raw bases. Advance one sequence group. |
| [QB382436.1](https://www.ncbi.nlm.nih.gov/nuccore/QB382436.1), [QB382339.1](https://www.ncbi.nlm.nih.gov/nuccore/QB382339.1) | 672 each | *P. ostreatus*, different observations with identical raw bases and non-ACGT symbols. Hold for alphabet and boundary checks. |
| [PZ454679.1](https://www.ncbi.nlm.nih.gov/nuccore/PZ454679.1) | 1,664 | *A. xanthodermus*, full-ITS title with one aggregate feature and unspecified internal boundaries. Hold to establish the homologous interval. |
| [MH857427.1](https://www.ncbi.nlm.nih.gov/nuccore/MH857427.1), [MH856796.1](https://www.ncbi.nlm.nih.gov/nuccore/MH856796.1) | 683 / 762 | *O. olearius* CBS barcodes from one publication. The first has explicitly partial spacers. The second claims complete ITS. Both appear in UNITE's INSD listings. |

## UNITE findings

The public **Species Hypotheses** search was exercised for version **10.2**, **1.0% gap**, **All SHs**, with each exact species selected using autocomplete. The sub-taxa and extra true-singleton checkboxes were left unselected. The **Sequences** search was run for the exact species under both **UNITE sequences** and **INSD sequences**. An SH is a versioned ITS cluster at a specified distance setting. Its name can reflect an expert reference or assignments among member records and can change with curation. Counts therefore depend on the release, gap and search mode. [UNITE search](https://unite.ut.ee/search.php) · [UNITE FAQ](https://unite.ut.ee/faq.php)

| Species | Named SHs | UNITE-origin rows | INSD rows | Example SH |
| --- | ---: | ---: | ---: | --- |
| *A. bisporus* | 3 | 11 | 441 | [SH1082298.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1082298.10FU) |
| *P. ostreatus* | 49 | 15 | 962 | [SH1165313.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1165313.10FU) |
| *A. caesarea* | 2 | 0 | 27 | [SH1287233.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1287233.10FU) |
| *A. phalloides* | 8 | 14 | 170 | [SH1376687.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1376687.10FU) |
| *A. xanthodermus* | 3 | 6 | 137 | [SH1082361.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1082361.10FU) |
| *O. olearius* | 4 | 4 | 48 | [SH1195806.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1195806.10FU) |

Rows under UNITE sequences can still carry INSD cross-references, such as *A. phalloides* UDB000084 paired with AJ889921. INSD listings included *A. caesarea* accessions MZ005548 and JF907759, and an accession search confirmed the *O. olearius* overlap at MH857427. Counts from both repositories cannot be added. UNITE-origin rows are supplementary leads for five candidates and require the same provenance and completeness checks as GenBank records. [UNITE sequence search](https://unite.ut.ee/search.php#panel2) · [Confirmed INSD overlap](https://unite.ut.ee/bl_forw.php?id=2573680)

Individual retrieval works without a collection download. An *O. olearius* UNITE page displayed the sequence and fruitbody entry for UDB07675404, and the *A. caesarea* SH page loaded separately. P03 can use these targeted pages and record each UDB ID, linked INSD accession, voucher, SH identifier, gap and source. The 20 November 2026 **General FASTA for Fungi v10.2** is an optional reference export containing representative and expert reference sequences per SH. PlutoF release metadata confirms **CC BY 4.0**. For redistributed subsets, preserve attribution, cite the release DOI and license, indicate modifications, and check the terms for independently obtained records and media. Only the release metadata was retrieved. [Verified individual record](https://unite.ut.ee/bl_forw.php?id=17017868) · [Repository releases](https://unite.ut.ee/repository.php) · [Release license metadata](https://api.plutof.ut.ee/v1/public/dois/?identifier=10.15156%2FBIO%2F3671841)

## Criteria and handoff

| Stage | Criteria |
| --- | --- |
| **P03 collection** | Keep accession versions, submitted and accepted names, retrieval dates, source links, citations and voucher or culture identifiers. Prefer documented full ITS and traceable specimens. Flag partials, generic isolates, taxonomic conflicts, possible contamination, shared sample IDs and linked UNITE/INSD entries. Preserve provenance for review. |
| **P04 QC** | Confirm homologous ITS1–5.8S–ITS2 boundaries, trim flanks, orient consistently, and evaluate clean sequence length and alphabet. Justify any length and ambiguity cutoffs using the collected data. Review contamination and questionable assignments. Group repeats, linked specimens, repeated isolates and exactly identical normalized sequences. Quarantine identical sequences with conflicting labels for review. |
| **P04 splitting** | Keep connected specimen and sequence groups entirely within reference, validation or test. Use seed 42 and aim for a grouped, species-stratified 60%/20%/20% split. At 30 independent sequences, the approximate allocation is 18/6/6 per species. Record achieved counts, and use validation for tuning and test for held-out evaluation. |

Keep the six entries in the catalog as the investigated candidate list. Approximately 180 records across three edible and three poisonous species remains the planning target. A lower balanced count can be considered after assessing independent QC-passing groups. The priority for P03 is to resolve *A. caesarea* with the team, audit *O. olearius* using vouchers and UNITE leads, find stronger complete records for *A. xanthodermus*, and estimate distinct ITS groups for *A. phalloides*. Search inventories can change, and final usable counts remain unknown.

| Possible change requiring team approval | Advantage | Trade-off |
| --- | --- | --- |
| Screen edible *Lentinula edodes* in place of *A. caesarea* if keeping ~30 per species is the priority. The same primary query returned 1,037 hits. | Preserves category balance and provides a larger search pool. | Loses the same-genus *Amanita* comparison. Cultivar repeats and lineages still need checking. [Edible mushrooms review](https://doi.org/10.3390/molecules26092463) · [Lentinula phylogeny](https://pubmed.ncbi.nlm.nih.gov/35490968/) |
| Screen poisonous *Chlorophyllum molybdites* if *O. olearius* falls short. The same primary query returned 137 hits. | Preserves category balance with a larger pool. | Loses the Omphalotaceae comparison. *O. illudens* keeps the genus but returned only 39 primary hits and has a documented name-confusion risk. [Clinical review](https://pubmed.ncbi.nlm.nih.gov/1406900/) · [Omphalotus comparison](https://micocat.org/UNCINULA09/rcmPdf/RCM24_2002/215-223_Omphalotus_illudens_species.pdf) |

For P03, use GenBank as the primary source and use UNITE for taxonomic cross-checks and traceable supplementary candidates. Record query translations and dates. Batch accession requests and read required contact information and optional API credentials from the environment. The alternatives have title counts only. Their sequence quality and independence remain open. [NCBI usage guidance](https://eutilities.github.io/site/API_Key/usageandkey/)

## References

- Schoch et al. (2012), *Nuclear ribosomal internal transcribed spacer (ITS) region as a universal DNA barcode marker for Fungi*. PNAS 109, 6241–6246. [Publication](https://doi.org/10.1073/pnas.1117018109)
- NCBI, *Nucleotide*, *Taxonomy*, *Sample GenBank Record*, and E-utilities reference. The tables include versioned record sources, taxonomy entries and exact per-species queries. [Nucleotide](https://www.ncbi.nlm.nih.gov/nuccore/) · [Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy) · [Sample entry](https://trace.ncbi.nlm.nih.gov/genbank/samplerecord/) · [API reference](https://www.ncbi.nlm.nih.gov/books/NBK25499/)
- *Edible Mushrooms as Functional Ingredients for Development of Healthier and More Sustainable Muscle Foods*. Molecules 26, 2463 (2021). [Publication](https://doi.org/10.3390/molecules26092463)
- *Biological activity and fatty acid composition of Caesar's mushroom*. Pharmaceutical Biology (2013). [Publication](https://doi.org/10.3109/13880209.2013.768272)
- La Rosa et al. (2024), *Epidemiology and clinical aspect of mushroom poisonings in South Sardinia*. Food Science & Nutrition. [Publication](https://doi.org/10.1002/fsn3.3793)
- *Building of an Internal Transcribed Spacer (ITS) Gene Dataset to Support the Italian Health Service in Mushroom Identification*. Foods 10, 1193 (2021). [Publication](https://doi.org/10.3390/foods10061193)
- Vu et al. (2019), *Large-scale generation and analysis of filamentous fungal DNA barcodes*. Studies in Mycology 92, 135–154. [Publication record](https://pubmed.ncbi.nlm.nih.gov/29955203/)
- Abarenkov et al. (2024), *The UNITE database for molecular identification and taxonomic communication of fungi and other eukaryotes*. Nucleic Acids Research. [Publication](https://doi.org/10.1093/nar/gkad1039)
- Abarenkov, Zirk, Piirmann, Pöhönen, Ivanov, Nilsson and Kõljalg (2026), *UNITE general FASTA release for Fungi*, version 20.11.2026. UNITE Community. [Dataset DOI](https://doi.org/10.15156/BIO/3671841) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

The species and alternatives tables link the additional phylogeny and clinical references used for those assessments.

## P02-R · Species selection refinement, 11 December 2026

### Decision for team review

**Recommend Option B, replacing *Amanita caesarea* with *Lentinula edodes* and targeting 15 records per species (90 total) for collection planning.** This keeps six species, three with each academic category, and the original *Agaricus* comparison. The evidence is stronger for sourcing traceable shiitake than for obtaining even ten comparable *A. caesarea* groups. The loss of the same-genus *Amanita* comparison reduces the project's ability to study that contrast. The 90-record target is conditional. *O. olearius* and *A. phalloides* remain the main constraints on independent split groups. Both team members must approve the species and target before P03. The catalog still contains the original provisional candidates. The heading and conclusions above this section record the 10 December P02 snapshot.

### P02 verification and new search

The three P02 CSVs are tracked on `zeynep` and passed an explicit Git ignore check. Their original schemas, six candidates, and counts agree with the 10 December findings. The original 42 accession rows comprise 23 preliminary passes, 10 explicit partials, eight holds and one exact duplicate exclusion. Their values and ordering were retained. The local `main` and `zeynep` refs both contained P01/P02 at `aff623e` when inspected. That proves the local Git baseline and leaves Duhan's setup confirmation open.

On 11 December I used NCBI Taxonomy EFetch to verify the scientific labels and taxon IDs, then used Nucleotide ESearch, ESummary and bounded GenBank XML EFetch batches. The [feasibility CSV](../results/tables/species_feasibility.csv) contains the exact expanded query strings, dates and separate counts. The stable taxon IDs use the `[Organism:noexp]` qualifier. The primary and both-spacer title filters use the same title terms as P02. The expanded filter combines the taxon and verified older names with the terms below. The RefSeq query adds `AND srcdb_refseq[PROP]` to this expanded filter. The expanded and primary counts overlap.

```text
AND ("internal transcribed spacer"[Title] OR ITS[Title] OR ITS1[Title] OR ITS2[Title]
     OR "ribosomal RNA"[Title] OR "ribosomal DNA"[Title] OR rDNA[Title])
```

The small *A. caesarea* review covered the union of the plausible Nucleotide results and all 27 accession leads from the prior exact-name UNITE INSD listing, including out-of-locus leads. For the other four species, I ranked record summaries by title support for the full interval and specimen metadata, diversified the initial 15 by accession prefix, and inspected eight targeted leads beyond those samples. The eight include the single shiitake RefSeq hit and seven *O. olearius* records from UNITE's INSD list. Prefix variety is a sampling heuristic. Voucher, culture and source evidence determine whether specimens could be independent. Historical records were reread for duplicate comparisons as needed and were excluded from the new inspection counts. A transient NCBI connection reset for a combined lookup was resolved using separate batches.

A preliminary pass requires a traceable sample and credible support for ITS1, 5.8S and ITS2 in the same record. Separate contiguous annotations carry more weight than an aggregate feature. Explicit partials and other loci were excluded. Raw non-ACGT symbols, conflicting labels, questionable provenance and uncertain internal boundaries were recorded as holds where applicable. Submitted raw strings were compared in both orientations, and explicitly bounded ITS intervals were checked for exact matches within other records. This catches some identical ITS hidden by differing flanks. It does not establish the normalized boundaries or orientation of all records. No numerical QC thresholds or final sequence counts are set here. Use the accession rows to reproduce individual judgments. [NCBI E-utilities guide](https://www.nlm.nih.gov/dataguide/eutilities/utilities.html) · [Accession evidence](../results/tables/inspected_accessions.csv)

| Species | Primary ITS title hits | Both-spacer title hits | Expanded hits | New inspected | New preliminary passes | Assessment for a balanced target |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| *A. bisporus* | 342¹ | 311¹ | — | 0 | 0 | P02 feasible assessment carried forward |
| *P. ostreatus* | 845¹ | 778¹ | — | 0 | 0 | P02 feasible assessment carried forward |
| *A. caesarea* | 17 | 16 | 27 | 22 | 2 | Insufficient evidence for even 10 independent full-ITS groups |
| *L. edodes* | 1,037 | 1,003 | 1,264 | 16 | 7 | Conditionally feasible replacement with specimen and culture evidence |
| *A. xanthodermus* | 126 | 119 | 167 | 15 | 9 | Stronger complete-region evidence, with exact duplicates and taxonomy to resolve |
| *O. olearius* | 34 | 34 | 50 | 22 | 2 | Conditional with substantial attrition and limited evidence for a balanced target |
| *A. phalloides* | 122 | 112 | 165 | 15 | 4 | Conditional because distinct specimens can share the same ITS interval |
| **P02-R GenBank total** | — | — | — | **90** | **24** | Final QC and independent counts remain unknown |

¹ Historical 10 December values. The other counts reflect 11 December. The combined table has 132 accession rows. Historical and new passes are screening decisions and cannot be summed to estimate normalized unique sequences. For example, *A. phalloides* has ten marked passes across the dates, but those collapse to **at most six candidate sequence groups in this sample** after applying the confirmed interval match. Similar sequences, unrecognized duplicate vouchers and previous labels may reduce the count further.

### *Amanita caesarea*

NCBI Taxonomy lists *Amanita caesarea* (Scop.) Pers. in Amanitaceae, taxon 67695, with the basionym *Agaricus caesareus*. That basionym was tested in the expanded query. The combined search and UNITE leads yielded 22 additional records, including eight partial ITS records and 11 other-locus records. One LSU-annotated record, AF024443.1, was held because an ITS comparison in the literature references that accession. Its GenBank annotation does not substantiate using it as complete ITS. Older Asian usage of *A. caesarea* can refer to related species such as *A. caesareoides*. The prior Viet Nam record remains a taxonomic hold. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/67695) · [Caesareae revision](https://doi.org/10.47371/mycosci.2023.12.001) · [Literature comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC4731645/) · [AF024443.1](https://www.ncbi.nlm.nih.gov/nuccore/AF024443.1)

The two new passes, LC056763.1 (strain BL-1, Bulgaria) and LC056762.1 (strain SP-1, Spain), contain separate features for all three components with 18S and LSU flanks. Their corresponding beta-tubulin records are evidence about the same strains. This raises the sample to four marked passes across both dates. These could support a qualitative within-genus demonstration after QC, but the search cannot support a balanced 10-per-species experiment. There were zero RefSeq hits under the expanded query and zero entries in UNITE's native sequence listing under the exact name. Its two named SHs and 27 INSD entries supplied accession leads, including records already represented in GenBank. [LC056763.1](https://www.ncbi.nlm.nih.gov/nuccore/LC056763.1) · [LC056762.1](https://www.ncbi.nlm.nih.gov/nuccore/LC056762.1) · [SH1287233.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1287233.10FU)

### *Lentinula edodes* as a provisional replacement

NCBI Taxonomy lists *Lentinula edodes* (Berk.) Pegler, genus *Lentinula*, family Omphalotaceae, taxon 5353, and synonyms *Agaricus edodes* and *Lentinus edodes*. The two synonyms were included in the expanded query. Published literature supports the edible academic label. Among 16 records, seven passed preliminarily, including two distinct published CBS cultures from Japan, vouchers HMAS280242 and YU0294 from China, and traceable isolates from India and Thailand. Separate source identifiers provide leads for independent specimens. Several sequences were held for clone or culture provenance, ambiguous bases, or uncertain introduced or cultivated origin. The one RefSeq hit is a ribosomal RNA assembly protein mRNA and was excluded. UNITE showed 59 named SHs and 618 INSD rows, with an expert-reference SH of 167 members. There were zero rows in the exact-name UNITE-origin search. Review voucher-backed lineages when selecting references, since phylogenomic work and population sampling show shiitake ITS polymorphism and diversity in the species complex. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/5353) · [Edible mushrooms review](https://www.mdpi.com/1420-3049/26/9/2463) · [Phylogenomics](https://pubmed.ncbi.nlm.nih.gov/36848567/) · [ITS polymorphism study](https://pubmed.ncbi.nlm.nih.gov/42930700/) · [SH1178572.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1178572.10FU)

The *Amanita rubescens* complex was considered for preserving the genus comparison. A multilocus revision found cryptic lineages and geographic naming problems. This review found no vetted same-genus replacement with evidence strong enough to propose as a third option. If *O. olearius* later falls short, the prior *Chlorophyllum molybdites* lead remains a title-count-only fallback and would require its own specimen and coverage review before any change. [Rubescens complex revision](https://pubmed.ncbi.nlm.nih.gov/38913569/)

### Three other conditional species

- **Agaricus xanthodermus.** All 15 prioritized submissions claimed complete ITS, so the low P02 yield reflected explicit partials in the earlier sample and the limits of title hit counts. Nine distinct candidates advanced. OM859367.1 has three separately bounded components. PP998784.1, PP594841.1, PX334243.1 and PV816038.1 have identical raw bases and were represented by one accession. Scope includes the verified spelling variant *A. xanthoderma*. Confirm vouchers in the yellow-stainer complex. [OM859367.1](https://www.ncbi.nlm.nih.gov/nuccore/OM859367.1) · [Section phylogeny](https://doi.org/10.1080/15572536.2006.11832737)
- **Omphalotus olearius.** Two of 22 additional records passed, namely the fully annotated, differently numbered cultures AY313277.1 and AY313278.1. AY313276.1 shares its exact bounded ITS interval with historical candidate MH856796.1. CBS16355 and CBS:163.55 identify the same culture in two submissions, and the Sample37 voucher links an LSU record with a separate partial ITS record. The breadth of results cannot be read as sample diversity. [AY313277.1](https://www.ncbi.nlm.nih.gov/nuccore/AY313277.1) · [AY313278.1](https://www.ncbi.nlm.nih.gov/nuccore/AY313278.1) · [Omphalotus phylogeny](https://pubmed.ncbi.nlm.nih.gov/21148949/)
- **Amanita phalloides.** Four of 15 new records passed, including the ITS-bounded Italy accession KT003193.1. Its 594-bp bounded ITS is present exactly in 14 other inspected amplicons across both dates, including records from different countries and vouchers. This supports a shared sequence group even when physical specimens are different. Nine new records were assigned to that group and two were held for raw ambiguity or taxonomic review. Wider geography alone is insufficient evidence of barcode diversity. [KT003193.1](https://www.ncbi.nlm.nih.gov/nuccore/KT003193.1) · [Population and ITS study](https://doi.org/10.1111/j.1469-8137.2009.03097.x)

### UNITE and cross-source checks

The 11 December searches used v10.2, 1.0% gap and exact taxon names. Counts can change with release and curation. The SH and individual sequence searches index different objects. Species names on member records and the label of a clustered SH may disagree. A cluster or reservoir of INSD hits cannot be used as a count of extra biological specimens. [UNITE search](https://unite.ut.ee/search.php) · [UNITE database paper](https://doi.org/10.1093/nar/gkad1039)

| Exact species | Named SH rows | UNITE-origin rows | INSD rows |
| --- | ---: | ---: | ---: |
| *A. caesarea* | 2 | 0 | 27 |
| *L. edodes* | 59 | 0 | 618 |
| *A. xanthodermus* | 3 | 6 | 137 |
| *O. olearius* | 4 | 4 | 48 |
| *A. phalloides* | 8 | 14 | 170 |

Four *O. olearius* UNITE fruitbody records were inspected separately from the GenBank accession table. Each displayed ITS1, 5.8S and ITS2 as sequenced regions and had a distinct voucher. None displayed an INSD cross-reference, and the raw strings showed no whole-record exact or containment match against the 29 examined GenBank records, including reverse-complement orientation. These are potentially additional specimens, with independence from the full GenBank pool unproven. Exact quoted voucher searches in Nucleotide returned no indexed results and raised unrecognized-phrase warnings. The voucher search cannot rule out a GenBank alias. All four vouchers also fell into an SH labeled *O. subilludens* at 1.0% and into an *O. olearius* SH at 0.5%. That difference calls for taxonomic review. The 560-bp record is contained exactly in two of the longer UNITE sequences and may share their ITS group. Keep the four as leads pending coverage, taxonomy and specimen reconciliation.

| UNITE record | Voucher | Submitted bp | Preliminary finding |
| --- | --- | ---: | --- |
| [UDB07675404](https://unite.ut.ee/bl_forw.php?id=17017868) | TUF137792 | 942 | Italy. Hold for group and SH review. |
| [UDB07676555](https://unite.ut.ee/bl_forw.php?id=17754191) | TUF141121 | 1,057 | Slovakia. Hold for boundary and SH review. |
| [UDB07676792](https://unite.ut.ee/bl_forw.php?id=17958186) | TUF143047 | 560 | Italy. Sequence contained in UDB07675404 and UDB07676793. Verify full coverage. |
| [UDB07676793](https://unite.ut.ee/bl_forw.php?id=17958187) | TUF143048 | 972 | Italy. Same collection date and area as TUF143047. Verify biological and ITS independence. |

### Balanced dataset sizes and evaluation

All rows assume six balanced species and three species in each academic category. They assume the nominal 60/20/20 split and one independent record per group. Connected specimen and identical-ITS groups must stay in a single split. Actual class counts and group counts should be reported alongside all metrics.

| Per species | Total | Ref / validation / test per species | Test total | One missed specimen changes per-class recall by | Test-to-reference alignments per algorithm² | Feasibility and interpretation |
| ---: | ---: | --- | ---: | ---: | ---: | --- |
| 10 | 60 | 6 / 2 / 2 | 12 | 50 points | 432 | Small reference library. Very sparse threshold tuning and test. Exploratory only and still unsupported for original *A. caesarea*. |
| 15 | 90 | 9 / 3 / 3 | 18 | 33.3 points | 972 | Conditional target with shiitake. Audit the two limiting poisonous species first. Suitable for a pilot if grouped counts hold. |
| 20 | 120 | 12 / 4 / 4 | 24 | 25 points | 1,728 | Higher reference coverage and fewer brittle validation decisions. Requires more distinct groups than the present audit supports. |
| 25 | 150 | 15 / 5 / 5 | 30 | 20 points | 2,700 | Better class coverage, but still sensitive to one error. Consider only after the lower targets are supported. |
| 30 | 180 | 18 / 6 / 6 | 36 | 16.7 points | 3,888 | Stretch target with improved coverage and modest test precision. Current evidence cannot justify planning around it. |

² Counts assume that each test sequence is aligned to every reference sequence once. Dynamic-programming work also depends on the two sequence lengths, and repeats for validation, algorithms and experimental conditions increase workload. Runtime has not been measured. With two or three independent test observations per species, a single classification can move macro metrics considerably and give an unstable confusion matrix. Report integer counts, group sizes and uncertainty where feasible. Tune thresholds only on validation data and keep the test groups sealed. If a class cannot support evaluation in all three splits, return the design to the team for a smaller exploratory experiment or a separately validated substitution. Adding duplicates to fill a split would inflate scores.

### Options and P03 prerequisites

| Strategy | Six-species change | Nominal target | Scientific and technical trade-off |
| --- | --- | --- | --- |
| **A · Keep original six** | Keep *A. bisporus*, *P. ostreatus*, *A. caesarea*, *A. phalloides*, *A. xanthodermus* and *O. olearius*. | 10 each / 60 exploratory | Keeps the *Agaricus* and *Amanita* comparisons. Four preliminary *A. caesarea* passes do not substantiate the target, and the 6/2/2 split gives weak validation and testing. |
| **B · Recommend for approval** | Keep the other five, and replace *A. caesarea* with *L. edodes*. | 15 each / 90 conditional | Preserves 3/3 balance and the *Agaricus* comparison. Shiitake is supported by traceable sample evidence, with cultivar and ITS risks. The *Amanita* comparison is lost. The 9/3/3 split remains a pilot, and *O. olearius* and *A. phalloides* could reduce the achievable total. |

The [strategy CSV](../results/tables/species_selection_options.csv) records both proposals. After Zeynep and Duhan approve the scope, update the catalog within its existing schema and then start P03. First reconcile INSD and UNITE accession aliases, specimen vouchers and culture identifiers. Prioritize the *O. olearius* coverage/SH conflicts and search for *A. phalloides* groups with distinct full intervals. Collect provenance across submissions, especially wild and cultivated *L. edodes* groups, and retain explicit uncertainty tags. Revisit the target with the team if the limiting classes cannot support three independent splits. P04 will establish final boundaries, quality rules and normalized grouping. [NCBI API usage guidance](https://eutilities.github.io/site/API_Key/usageandkey/)

## P02-R2 · Final species recommendation, 12 December 2026

**Recommend Option C for joint approval.** Retain *Agaricus bisporus*, *Pleurotus ostreatus* and *Lentinula edodes* as the three edible taxa. Retain *Agaricus xanthodermus* and *Amanita phalloides* and add narrowly identified *Amanita muscaria* as the third poisonous taxon, replacing *Omphalotus olearius* from Option B. The *Agaricus* pair provides a same-genus comparison across the literature categories. The two *Amanita* species add a within-category comparison. Category labels are for academic analysis and must never guide consumption decisions.

Plan for **15 independent usable sequences per species (90 total)**. Prefer **20–30 per species (120–180 total)** only if provenance, homologous ITS coverage and grouped splits support the increase. The comparison sample did not establish any final yield. In the earlier *A. phalloides* audit, ten marked passes across two dates reduced to at most six candidate sequence groups. That species remains a priority for auditing genuine ITS diversity. The earlier *O. olearius* searches found 34 primary hits, six passes across both rounds and four provisional UNITE voucher leads with taxon or region questions. *A. muscaria* offers a larger searchable pool and expert-reference SHs, with four traceable preliminary passes in this round. This is evidence for a better collection prospect, with specimen and lineage verification still required.

The earlier *A. bisporus* and *P. ostreatus* screens support carrying them forward, with cultivar repeats and oyster-mushroom assignments to check. Keep *A. xanthodermus* for the cross-category contrast and audit its known exact duplicates. Keep *A. phalloides* because the prior audit provides an annotated full-ITS anchor and traceable vouchers, while the new poisonous reserves have regional or species-complex issues of their own. The 15-per-species target yields a nominal 9 reference, 3 validation and 3 test records per species. Each test error changes that class's recall by about 33 percentage points. Reports should show the achieved counts for each split and interpret small samples as pilot results.

### Taxonomy and category evidence

The table uses current NCBI scientific names and taxon IDs. Names in GenBank are submitted annotations. The supporting taxonomic literature defines the distinctions needed for screening.

| Candidate | Current family in NCBI and academic category | Species concept and identification risk |
| --- | --- | --- |
| *Amanita muscaria* (L.) Lam., taxon 41956 | Amanitaceae · poisonous | The broad fly-agaric name encompasses geographically structured and cryptic lineages. Prioritize vouchers assigned to the narrow species concept and check North American submissions against their regional relatives. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/41956) · [Clinical category](https://pubmed.ncbi.nlm.nih.gov/1347320/) · [Fly-agaric phylogeography](https://pubmed.ncbi.nlm.nih.gov/16367842/) |
| *Amanita pantherina* (DC.) Krombh., taxon 67721 | Amanitaceae · poisonous | Geographic lineages and historical names complicate assignments. Prefer published voucher evidence, especially for Asian and North American panther-cap records. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/67721) · [Clinical category](https://pubmed.ncbi.nlm.nih.gov/1347320/) · [Phylogeny of both Amanita candidates](https://pubmed.ncbi.nlm.nih.gov/15449593/) |
| *Galerina marginata* (Batsch) Kühner, taxon 109633 | Galerinaceae in NCBI · poisonous | Literature also places the group in Hymenogastraceae. The broad name covers several putative species and labels have changed. Do not pool *G. venenata*, *G. castaneipes* or *G. unicolor* into a narrow *G. marginata* label. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/109633) · [Clinical category](https://www.ncbi.nlm.nih.gov/books/NBK431052/) · [Voucher-based taxonomic analysis](https://doi.org/10.1371/journal.pone.0246575) |
| *Boletus edulis* Bull., taxon 36056 | Boletaceae · edible | Porcini names can conceal misidentifications and geographically structured lineages. Keep published vouchers and cross-check close species. A larger edible pool alone does not resolve the current poisonous-class constraints. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/36056) · [Edible porcini and lineages](https://pubmed.ncbi.nlm.nih.gov/39034770/) |
| *Flammulina velutipes* (Curtis) Singer, taxon 38945 | Physalacriaceae · edible | Distinguish European winter mushroom from East Asian commercial enoki, *F. filiformis*, and from regional relatives. Keep as an edible reserve. [NCBI Taxonomy](https://www.ncbi.nlm.nih.gov/taxonomy/38945) · [Edible label](https://manu40.magtech.com.cn/Jwxb/CN/10.13346/j.mycosystema.150080) · [Species delimitation](https://scixplorer.org/abs/2018MycPr..17.1013W/abstract) |

### NCBI and UNITE evidence

Nucleotide ESearch used exact NCBI taxon IDs with `[Organism:noexp]`. The primary, both-spacer, expanded ribosomal and nested RefSeq queries are recorded verbatim in the [feasibility CSV](../results/tables/species_feasibility.csv). All expanded RefSeq queries returned zero under these filters. For each species, I ranked Entrez summaries by full-ITS title evidence and sample identifiers, diversified the sample across accession prefixes, and inspected 14 GenBank XML records. I supplemented the two possible poisonous replacements where the sample left an important uncertainty.

- *A. muscaria* used the both-spacer query with one appended country clause per run, `AND "France"[All Fields]`, `AND "Germany"[All Fields]`, `AND "Finland"[All Fields]` and `AND "Sweden"[All Fields]`. The queries returned 14, 3, 1 and 4 hits respectively, with one new record inspected from each. These are indexed search terms. A matched term does not establish the specimen's collection country.
- The *G. marginata* follow-up used direct EFetch on MH862132.1, DQ192182.1, OQ569484.1 and OP795715.1, from published discussions of the complex. MH862132.1 is filed under its current submitted name *G. unicolor* in the evidence CSV. It is counted as a separate taxonomic cross-check. The other three are included in the 17 *G. marginata* inspections. [Published Galerina comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC11214013/) · [NCBI E-utilities](https://www.nlm.nih.gov/dataguide/eutilities/utilities.html)

The screen checked reported completeness, feature locations, voucher or isolate metadata, raw ambiguity and exact sequence matches in either orientation. Where all three features could be bounded, I checked the bounded ITS interval for exact containment in other records. Uncertain geography, conflicting labels and unresolved coverage were held for review. Accession prefixes and raw lengths cannot establish specimen independence, and unequal raw strings may share the same trimmed ITS. The [accession evidence](../results/tables/inspected_accessions.csv) records the specific reason for each decision.

| Candidate | NCBI primary / both-spacer / expanded hits | Inspected / passed | UNITE SH / UNITE-origin / INSD rows |
| --- | --- | --- | --- |
| *A. muscaria* | 346 / 316 / 440 | 18 / 4 | 8 / 13 / 529 |
| *A. pantherina* | 120 / 85 / 133 | 14 / 4 | 6 / 15 / 153 |
| *G. marginata* | 232 / 213 / 257 | 17 / 1 | 3 / 25 / 243 |
| *B. edulis* | 358 / 332 / 407 | 14 / 6 | 1 / 17 / 390 |
| *F. velutipes* | 206 / 194 / 227 | 14 / 6 | 5 / 5 / 223 |

The new accession file has 78 rows, including the taxonomic cross-check, and 21 preliminary passes. The total historical and new evidence is 210 accession rows. UNITE used exact taxon names, v10.2 and the default 1.0% SH gap. Its three columns count different search objects. Expert-named *A. muscaria* hypotheses include SH1336974.10FU and SH1336993.10FU. Keep the SH assignment as provenance and reconcile UDB/INSD records at accession, specimen and normalized sequence levels before counting any supplementary group. [UNITE search](https://unite.ut.ee/search.php) · [SH1336974.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1336974.10FU) · [SH1336993.10FU](https://unite.ut.ee/bl_forw_sh.php?sh_name=SH1336993.10FU)

### Examples that determine the decision

- *A. muscaria* includes the French Vosges voucher ACNV19H with a full-region claim and the study-linked UP500 with individually annotated ITS components. The Canadian voucher MF908458.1 and Australian OQ200154.1 share the former record's exact bounded 583-bp interval and require lineage review. Keep a geographically and taxonomically vetted set. [MW589123.1](https://www.ncbi.nlm.nih.gov/nuccore/MW589123.1) · [DQ658859.1](https://www.ncbi.nlm.nih.gov/nuccore/DQ658859.1) · [MF908458.1](https://www.ncbi.nlm.nih.gov/nuccore/MF908458.1)
- *A. pantherina* includes traceable French vouchers and two differently identified Korean records sharing an exact full ITS interval. It remains a poisonous reserve with a smaller primary pool and unresolved regional assignments. *G. marginata* has a larger pool, but the cross-check found GenBank currently labels CBS 339.88 as *G. unicolor*, and the published analysis places it with *G. venenata*. This taxonomic disagreement makes it a weaker choice for a six-species assignment. [KJ609156.1](https://www.ncbi.nlm.nih.gov/nuccore/KJ609156.1) · [KF017944.1](https://www.ncbi.nlm.nih.gov/nuccore/KF017944.1) · [MH862132.1](https://www.ncbi.nlm.nih.gov/nuccore/MH862132.1)
- *B. edulis* records PP436532.1 and PV911431.1 have different observations and identical raw bases. *F. velutipes* has defensible reference leads such as French culture CBS 136.47, while submissions from East Asia need review against *F. filiformis*. Neither edible reserve provides a strong reason to replace the already documented *L. edodes*. [PP436532.1](https://www.ncbi.nlm.nih.gov/nuccore/PP436532.1) · [PV911431.1](https://www.ncbi.nlm.nih.gov/nuccore/PV911431.1) · [MH856185.1](https://www.ncbi.nlm.nih.gov/nuccore/MH856185.1)

Options A and B remain in the [strategy table](../results/tables/species_selection_options.csv) as dated historical proposals. On approval of Option C, update the provisional catalog and first audit *A. phalloides* diversity and *A. muscaria* narrow assignments. If the two species cannot support 15 independent usable sequences each and all three grouped splits, return the target or reserve choice to the team before freezing the design. The methodology proposal and Windows feasibility are recorded in the [project plan](../PROJECT_PLAN.md) and [decision log](decisions.md).

## P04-R4 · *Chlorophyllum molybdites* replacement research, 12 December 2026

### Reason for replacement and team decision

After P04-R3 re-audited all 300 frozen GenBank records, *Amanita muscaria* yielded only **1** verified narrow-lineage specimen (`OR058506.1`, voucher `BJTC L491`) with **49** taxonomy holds, leaving both LOSO and LOHO infeasible (`0/1`). Zeynep and Duhan jointly approved replacing *Amanita muscaria* with ***Chlorophyllum molybdites*** as the third poisonous species, subject to actual GenBank retrieval and P04-R3 biological feasibility verification (≥8 verified independent full-ITS specimens) before finalizing `data/species.csv`.

### Taxonomy, toxicity, and ITS barcoding suitability

- **Accepted scientific name:** *Chlorophyllum molybdites* (G. Mey.) Massee (1898), type species of genus *Chlorophyllum*, family Agaricaceae (same family as *Agaricus*, adding a meaningful within-family edible-vs.-poisonous comparison alongside *A. bisporus* and *A. xanthodermus*). [NCBI Taxonomy ID 34430](https://www.ncbi.nlm.nih.gov/taxonomy/34430)
- **Basionym & historical synonyms:** *Agaricus molybdites* G. Mey. (1818); *Lepiota molybdites* (G. Mey.) Sacc. (1887); *Lepiota morganii* Peck (1887); *Leucocoprinus molybdites* (G. Mey.) Pat. (1899); *Macrolepiota molybdites* (G. Mey.) G. Moreno, Bañares & Heykoop (1995).
- **Documented poisonous category:** Widely documented as a leading cause of severe acute gastrointestinal mushroom poisoning (vomiting, profuse diarrhea, abdominal cramping, and occasionally gastrointestinal hemorrhage) across North America, Asia, Europe, South America, and tropical/subtropical regions. [Lehmann & Khazan (1992), PMID 1406900](https://pubmed.ncbi.nlm.nih.gov/1406900/) · [Stenklyft & Augenstein (1990), PMID 2118963](https://pubmed.ncbi.nlm.nih.gov/2118963/) · [Viganò et al. (2022), PMID 36128971](https://pubmed.ncbi.nlm.nih.gov/36128971/) · [Maillot et al. (2023), PMID 38072316](https://pubmed.ncbi.nlm.nih.gov/38072316/)
- **Close-relative discrimination & taxonomic risk:** Unlike the *Amanita muscaria* cryptic species complex, multi-gene phylogenetic analysis (nrITS, nrLSU, *rpb2*, *tef1*) by Ge et al. (2018) cleanly separates *C. molybdites* (green spore print; *Chlorophyllum* sect. *Chlorophyllum*) from closely related *C. globosum*, *C. palaeotropicum*, *C. pseudoglobosum*, *C. hortense*, *C. brunneum*, and *C. rhacodes*, as well as edible look-alikes in *Macrolepiota*. UNITE maps verified *C. molybdites* vouchers cleanly to a dedicated species hypothesis (e.g., `SH1045107.09FU`). Voucher-backed accessions from peer-reviewed phylogenetic studies still must be verified at QC against mislabeled *C. globosum* or *Macrolepiota* submissions.

### Peer-reviewed studies and curated candidate accessions

All curated candidate leads are archived in [p04r4_chlorophyllum_candidates.csv](../data/p04r4_chlorophyllum_candidates.csv) (**22 verified GenBank ITS accession stems** across five continents plus **9 Thailand voucher leads** from Study 1):

1. **Study 1 — Parnmen et al. (2025), *Novel SCAR markers for accurate diagnosis of toxic Chlorophyllum molybdites and C. globosum*, *Food Chemistry: Molecular Sciences* 10: 100252 ([PMC11905836](https://pmc.ncbi.nlm.nih.gov/articles/PMC11905836/), DOI `10.1016/j.fochms.2025.100252`):**
   - Verified directly in the open-access JATS XML Table 1: nine independently collected poisonous *C. molybdites* Thailand vouchers — `D21` (2015, Sisaket), `SWU-C01` (2016, Sisaket), `D328` (2018, Phitsanulok), `D357` (2018, Mahasarakham), `D392` (2018, Ubon Ratchathani), `D407` (2018, Loei), `D449` (2018, Phra Nakhon Si Ayutthaya), `SWU-C02` (2019, Bangkok), and `SWU-C03` (2021, Sisaket).
   - The main article XML confirms all 35 samples were verified by ITS phylogeny, but does not print GenBank accession numbers in the main text (supplementary specimen data are in `mmc1.docx`, which was not retrievable through automated HTTP because PMC's web front-end returned a JS challenge). No accession numbers were invented; all nine vouchers are recorded with `resolution_mode = voucher_query` for live NCBI voucher lookup once `NCBI_EMAIL` is provided.
2. **Study 2 — Ge et al. (2018), *A multi-gene phylogeny of Chlorophyllum (Agaricaceae, Basidiomycota): new species, new combination and infrageneric classification*, *MycoKeys* 32: 65–90 ([PMC5904524](https://pmc.ncbi.nlm.nih.gov/articles/PMC5904524/), DOI `10.3897/mycokeys.32.23831`):**
   - Verified directly in Table 1 (all five backed by 4-locus sequences: nrITS, nrLSU, *rpb2*, *tef1*): `MG741985` (`HKAS 45051`, China: Hunan), `MG741987` (`Z. W. Ge 3146`, China: Yunnan), `MG741988` (`HKAS 101322`, Italy), `MG741992` (`Z. W. Ge 3377`, USA: Florida), `MG741993` (`Z. W. Ge 3381`, USA: Florida).
   - Additional vouchers from the Ge et al. *Chlorophyllum* ITS dataset: `MG741990` (`HMAS 250973`, China), `MG741991` (`HMAS 63069`, China), `MG741994` (`HKAS 101319`, Thailand), `MG741986` (USA, R. W. Kerrigan), and `MG741984`.
3. **Additional peer-reviewed herbarium datasets (cited in Study 1 and *Chlorophyllum* revisions):**
   - **Sysouphanthong / Rizal (Thailand, `MFLU`):** `KJ524557` (`MFLU 12-1772`), `KJ524558` (`MFLU 12-1775`), `KJ524559` (`MFLU 12-1765`).
   - **Dutta et al. (2020, India: West Bengal, `CUH`):** `MT181061` (`CUH AM704`), `KM190077` (`CUH AM150`).
   - **Maubet et al. (2022/2023, Paraguay, `FACEN`):** `OQ060564` (`FACEN 004302`), `OQ060565` (`FACEN 004889`), `OQ060566` (`FACEN 004890`), `OQ060567` (`FACEN 004891`).
   - **Other herbarium references:** `KP012712` (`MEL:2382837`, Australia), `MF773607` (`MCJ0001` / `TENN`, USA), `U85303` (Johnson & Vilgalys 1998 / Vellinga, USA).

Actual ITS completeness, sequence quality, specimen independence, and haplotype diversity were then verified by live GenBank retrieval, ITSx 1.1.3 extraction, and P04-R3 offline QC.

## P04-FINAL · Five-species scope closure, 12 December 2026

### Live *Chlorophyllum molybdites* feasibility outcome

All **30** curated and complete-flank supplementary *C. molybdites* candidates were downloaded cleanly into `data/raw/supplementary/` (0 failures, 0 SHA-256 mismatches) and processed with ITSx 1.1.3 across the combined 330-record archive (`results/itsx/p04r4.*`, 327 fungal ITS detections, 0 chimeras):

- **20 rejected** (`partial_its` × 19; `partial_its; specimen_provenance_unresolved` × 1) — trimmed phylogenetic deposits lacking intact SSU and/or LSU flanking boundaries.
- **9 held on review** (`unresolved_boundaries`) — neither GenBank component annotations nor ITSx validated a contiguous SSU–ITS1–5.8S–ITS2–LSU cassette.
- **1 accepted** (`PZ466444.1`, 667 bp, 1 verified specimen, 1 haplotype `hap_c77153030755`).

Because a single verified specimen cannot support either LOSO (`0/1`) or LOHO (`0/1`), the guarded `--finalize-replacement` gate properly rejected replacing *Amanita muscaria* with *Chlorophyllum molybdites*.

### Final approved five-species catalog

To close data preparation on a scientifically defensible foundation before downstream algorithm development (P09–P14), the team approved revising the active benchmark catalog (`data/species.csv`) to **five verified species**:

| Species | Academic category | Verified specimens | Unique full-ITS haplotypes | Active benchmark status |
| --- | --- | ---: | ---: | --- |
| *Agaricus bisporus* | edible | 12 | 6 | Active |
| *Pleurotus ostreatus* | edible | 14 | 10 | Active |
| *Lentinula edodes* | edible | 9 | 7 | Active |
| *Agaricus xanthodermus* | poisonous | 12 | 5 | Active |
| *Amanita phalloides* | poisonous | 24 | 4 | Active |
| *Amanita muscaria* | poisonous | 1 | 1 | `historical_inactive` (50 raw files preserved) |
| *Chlorophyllum molybdites* | poisonous | 1 | 1 | `historical_inactive` (30 raw files preserved) |

- **Study-scope limitation:** Moving from 3+3 to **3 edible + 2 poisonous** species introduces a category-count imbalance, and *Amanita phalloides* contributes more verified specimens (24) than *Lentinula edodes* (9). The active catalog preserves the key within-genus edible-vs.-poisonous *Agaricus* contrast (*A. bisporus* vs. *A. xanthodermus*) alongside three distinct basidiomycete genera (*Pleurotus*, *Lentinula*, *Amanita*), and all five active species meet or exceed the 8–12 verified specimen target with 100% LOSO and LOHO coverage. Downstream evaluation reports per-species metrics and macro-averaged precision/recall/F1 to account for class-size differences, and the system remains an academic species-identification tool rather than a toxicity predictor or edibility advisor.
