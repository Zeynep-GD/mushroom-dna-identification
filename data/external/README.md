# Independent evaluation records (evaluation v2)

These GenBank records are used **only** for the final, one-time test described in
`docs/evaluation_v2.md`. They never enter the reference library.

## Species list and retrieval order (fixed before download, 2026-12-21)

* In the library (up to 8 records each): *Agaricus bisporus*, *Agaricus xanthodermus*,
  *Amanita phalloides*, *Lentinula edodes*, *Pleurotus ostreatus*.
* Outside the library (up to 5 records each): *Agaricus campestris*, *Agaricus
  arvensis*, *Agaricus subrufescens*, *Amanita virosa*, *Amanita pantherina*,
  *Amanita verna*, *Pleurotus eryngii*, *Pleurotus pulmonarius*, *Lentinula
  boryana*, *Lentinula novae-zelandiae*, *Galerina marginata*, *Boletus edulis*.

Records are taken in the order NCBI returns them (the first 600 hits) for
`"<species>"[Organism] AND internal transcribed spacer[Title] AND 400:1500[SLEN]`,
skipping those that fail the acceptance criteria in the protocol. The ITS interval
is the annotated ITS1 to ITS2 span; without coordinates it is cut after the 18S end
motif `ATCATTA` and before the 28S start motif `TTGACCTC`. Records where neither
works are skipped. `manifest.csv` records every accepted record and `skipped.csv`
every skipped accession with its reason.
