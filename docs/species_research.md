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
