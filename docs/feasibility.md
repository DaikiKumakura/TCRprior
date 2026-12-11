# TCRprior — M0 feasibility record

Date of record: 2026-12-04. All numbers below were produced by commands run locally
on this machine and are reproducible with the scripts in `tools/`. Nothing here is
estimated or recalled; every figure is an observed output. Where a question remains
unanswered it is marked **unresolved**.

## 1. Verdict against the pre-registered gate

The go/no-go criterion was fixed **before** any measurement (see §5): using the most
favourable publicly available query set, a coverage below 20% would mean the DeWitt
index cannot serve as the product core; 20–50% means developer preview only; above
50% means it may serve as the core.

| Measurement | Result | Band |
|---|---|---|
| Coverage, junction-only identity | **45.14%** (1,477 / 3,272) | 20–50% |
| Coverage, junction + V-family identity | **34.31%** (1,105 / 3,221) | 20–50% |
| V-family mapping success (IEDB V call → `V01`..`V30`) | **98.20%** (6,071 / 6,182) | — |

**Verdict: developer preview only.** DeWitt is not unusable, but it cannot carry a
0.1 release claim on its own. Both coverage figures are *optimistic upper bounds*
by construction (§5), so the rate on real user input is expected to be lower.

## 2. The reference: what it actually is

Source: DeWitt et al. 2018, eLife 38358 (<https://doi.org/10.7554/eLife.38358>).
Archive: Zenodo record 1248193 (<https://doi.org/10.5281/zenodo.1248193>),
single file `pubtcrs_data_v1.tgz`, **license CC BY 4.0**.

Verified on download:

- md5 **matches** the Zenodo-published value `bce34deb5b6260f3d2ed5b228c16e8e6`.
- 402 archive members, 1,513,277,021 bytes uncompressed. No path traversal, no
  symlinks, no special members.
- 386 of 402 member names contain `:` (HLA allele names) and **cannot be written on
  Windows**. Extraction must sanitize names; `tarfile.extractall` fails with
  `OSError: [Errno 22]`. This is a real portability requirement for any installer.

Key files (sizes as extracted):

| file | size | content |
|---|---|---|
| `pubtcrs_matrix.txt` | 810.8 MiB | the occurrence matrix M, one line per public TCR |
| `pubtcrs_info.tsv` | 624.5 MiB | per-TCR V-family+CDR3, Pgen, subject_count, clonal expansion index |
| `HLA_features.txt` | 406.2 KiB | per-allele donor index lists (positives / negatives) |
| `HLA_v2_features.txt` | 479.7 KiB | DQ/DP alpha-beta pairs and five DR/DQ haplotype triples |
| `CMV_features.txt` | 2.5 KiB | CMV serostatus donor index lists |
| `HLA_associated_TCRs.tsv` | 790.5 KiB | HLA-associated TCRs with association p-values |

`pubtcrs_matrix.txt` line format, observed:

```
tcr: V01,CTFQETQYF num_subjects: 2 of: 666 subjects: 2 265
```

So K, N and the **donor index list** are all explicit per row. Measured over the
whole file: **11,053,785 rows**, N is **666 on every row**, K ranges **2 to 640**,
28 distinct V-families (`V01`–`V30`). For all 11,053,785 rows the declared
`num_subjects` equalled the length of the donor list — an independent consistency
check that passed with zero mismatches.

`HLA_features.txt` line format, observed:

```
feature: HLA-A*33:01 num_positives: 11 positives: 25 64 ... num_negatives: 618 negatives: 0 1 2 ...
```

Note 11 + 618 = 629, not 666: **37 donors are untyped for that allele**. Carrier and
non-carrier denominators are therefore given directly by the source, and untyped
donors must be excluded rather than counted as negative. CMV: 289 positives.

Provenance per the archive's own `README.txt`: the data were derived from Emerson
et al. 2017 (Nature Genetics 49(5):659-65), "generously made publicly available by
Adaptive Biotechnologies (<http://dx.doi.org/10.21417/B7001Z>)". Repertoire indices
0–665 map to the Adaptive `*.tsv` files sorted in numerically increasing order.

## 3. The blocking limitation

The index retains only chains observed in **at least two donors**. From the paper:

> Of the 80 million unique TCR β chains (defined by V-gene family and CDR3 sequence)
> in the 666 cohort repertoires, about 11 million chains are found in at least two
> individuals and referred to here as public chains.

Consequences, which are structural and cannot be engineered away:

1. **`zero_observed` is unobtainable.** A query absent from M may have been seen in
   zero donors or in exactly one. Absence must map to `not_in_index` (K, p, CI all
   NA). The "observed 0 with a Clopper–Pearson upper bound" output that the
   specification treats as a core deliverable cannot be produced from this source.
2. **K = 1 is unrepresentable**, so the index is not merely truncated at the bottom;
   it is censored.
3. **The smallest reportable rate is 2/666 ≈ 0.30%**, and **50.69% of all indexed
   chains sit exactly at that boundary** (5,603,093 of 11,053,785 have K = 2).
4. **Identity level mismatch.** The index key is CDR3 amino acid sequence plus
   V-gene *family* (`TRBV6-4*01` → `TRBV06`). The specification's `identity_level`
   enum offers only `junction` and `junction_vj` (gene level); neither describes the
   actual data. A third value is required.

What *is* obtainable: donor detection counts and HLA-stratified detection counts for
chains that are in the index, with explicit denominators, explicit untyped-donor
exclusion, and genuine 4-digit class I and class II HLA on the same 666 donors. The
HLA-stratified comparison in §7.3 of the specification is implementable as written,
subject to the post-selection caveat (all CIs are conditioned on the publicness
threshold and are descriptive, not unconditional).

## 4. Query-set construction

Source: IEDB receptor export `receptor_full_v3.zip` (10.2 MiB), retrieved
2026-12-04 from `https://www.iedb.org/downloader.php?file_name=doc/receptor_full_v3.zip`;
contains `tcr_full_v3.csv` (169,267,837 bytes, 305,628 data rows).
IEDB terms: <https://www.iedb.org/terms_of_use_v3.php> — **not re-read at this
retrieval; unresolved** whether the export may be redistributed in derived form.
Nothing from IEDB is redistributed by this repository.

Useful structural finding: the export carries `CDR3 Curated`, `CDR3 Calculated` and
**`Junction Calculated` as separate columns**, so the anchor-inclusive/exclusive
ambiguity that §2.2 of the specification warns about is resolvable from the source
rather than by guessing. `Junction Calculated` was used throughout.

Second finding: IEDB mixes IMGT (`TRBV7-9*01`) and Adaptive (`TCRBV6-5*01`)
nomenclature in the same V-gene columns. A parser accepting only `TRBV` silently
drops the Adaptive-style rows; handling both raised V-family mapping from 97.91% to
98.20%. The remaining 111 failures are rows with no V call at all, not parse errors,
and 0 rows were ambiguous across families.

"Cancer-related" was defined explicitly and conservatively *before* measuring, in
`tools/build_query_set.py`: established tumour antigens (WT1, MART-1, NY-ESO-1,
gp100/PMEL, MAGE-A3, MAGE-A10, NUF2, LY6K) plus oncoviruses whose antigens are the
transforming proteins (HPV E6/E7, Merkel cell polyomavirus, HTLV-1). Human
self-antigens of autoimmune disease present in the same export (insulin, orexin,
GAD, MBP, collagen, vimentin, aggrecan and others) were deliberately excluded.

Result: 10,756 cancer-related rows → 6,275 beta chains present → 93 with no
junction → **3,311 unique (junction, V-family) keys over 3,272 unique junctions**.

## 5. Why these coverage numbers are an upper bound

Every publicly available query source is selected for being *shared*:

- IEDB entries are curated because they were observed and published, typically in
  more than one study.
- Jackson et al. 2026 (Sci Transl Med 18(874), DOI 10.1126/scitranslmed.aeh8192)
  found its 11 TCR families by screening ~26 million chains from >150,000 patients
  specifically for receptors *recurring* across patients sharing a tumour antigen —
  the strongest possible upward bias.

The specification's intended user supplies 20–10,000 candidate chains from TILs or
single-cell V(D)J, which are expected to be far more private. **This expectation is
an assumption and remains unverified**; an unbiased estimate needs an independent
cohort (for example GEO TIL/scV(D)J repertoires, with donor non-overlap against
Emerson/DeWitt confirmed). The 45.14% figure therefore functions as a one-sided
test only: it rules out the "clearly broken" case and does not establish adequacy.

## 6. Coverage by antigen

Breakdown guards against the result being an artefact of WT1, which supplies
2,166 of the 3,272 queries. Median K is the union over V-families, out of N = 666.

| antigen | queries | hits | coverage | median K |
|---|---|---|---|---|
| WT1 | 2,166 | 1,007 | 46.5% | 33 |
| MART-1 | 302 | 134 | 44.4% | 15 |
| HTLV-1 Tax | 276 | 105 | 38.0% | 27 |
| MCPyV LT | 244 | 84 | 34.4% | 21 |
| gp100/PMEL | 94 | 57 | 60.6% | 50 |
| NUF2 | 75 | 38 | 50.7% | 32 |
| NY-ESO-1 | 48 | 20 | 41.7% | 25 |
| HPV E7 | 30 | 14 | 46.7% | 18 |
| MAGE-A10 | 15 | 9 | 60.0% | 153 |
| HPV E6 | 11 | 5 | 45.5% | 14 |
| LY6K | 8 | 6 | 75.0% | 116 |
| MAGE-A3 | 6 | 1 | 16.7% | 291 |
| **total** | **3,272** | **1,477** | **45.1%** | **30** |

Excluding WT1 entirely: 473 / 1,109 = **42.65%**. The result is not a WT1 artefact.
Coverage is 34–61% for every antigen with more than 30 queries.

Among the 1,477 junction-only hits, 163 have union K = 2 — the censoring boundary —
and the median is K = 30 (30/666 ≈ 4.5%).

## 7. Competitors, re-checked

- **Public.Match** (<https://github.com/KarchinLab/Public.Match>) does cross-database
  single and paired matching over IEDB, VDJdb and McPAS. The repository presents
  itself as a hackathon entry and its install instructions point at a different
  GitHub account, so maintenance and ownership are **unresolved**. It performs
  matching, not donor-denominator frequency estimation.
- **TCR2HLA** (PLOS Comput Biol 2025) infers HLA genotype from a TCRβ repertoire —
  the opposite direction to this package's HLA-stratified lookup.
- **tcrdist3** is Python and distance/metaclonotype oriented.
- ~~No tool was found that returns donor-level detection frequency with an
  explicit denominator and HLA stratification from a candidate CSV. CRAN and
  Bioconductor were **not** searched directly; this is **unresolved**.~~
  **SEARCHED 2026-12-04 — see §22. The novelty claim above was too strong and
  is withdrawn.**

## 8. Unresolved items

1. ~~**immuneACCESS terms of use.**~~ **RESOLVED 2026-12-04 — see §19.** The
   terms were readable after all, via the page's own public
   `/support/getPublicBlurbHtml` route; the earlier "empty body" was a retrieval
   failure. Data are "supplied to you solely for personal, research-only use",
   rights not expressly granted are reserved, and access by means other than the
   provided interfaces is prohibited. Redistribution of a derived index is
   therefore **not cleared** and scripted bulk download is **not permitted**, so
   the Emerson route — the only identified path to a complete-observed index and
   hence to valid zeros — is **blocked on terms**, not merely unknown.
2. **IEDB redistribution terms** at this release, as noted in §4.
3. ~~**Unbiased coverage** on independent TIL/scV(D)J input (§5).~~
   **RESOLVED 2026-12-04 — see §20.** 47.90% (95% CI 38.66-57.25%) at junction
   identity on 119 TIL-derived chains independent of the reference and of IEDB;
   36.13% at junction + V-family. The pre-registered 50% floor was **not met**,
   and the README's primary claim was rewritten accordingly. Still open: this
   is two tumour types and n = 119, and scV(D)J input was not tested.
4. **Jackson et al. data availability** — the paper is confirmed to exist but no
   usable accession has been verified; the package has no dependency on it.
5. ~~**Package name availability** on CRAN/Bioconductor/GitHub — not checked.~~
   **PARTLY RESOLVED 2026-12-04 — see §22.** `TCRprior` is unused across 25,921
   CRAN and 2,540 Bioconductor packages. GitHub was not checked.
6. **User validation** with 3–5 intended researchers — not started.

## 9. Required specification changes

Consequences of §3 that must be reflected before implementation proceeds:

1. Remove `zero_observed` from the P0 claim set for any DeWitt-backed reference, and
   state in user-facing documentation that absence means NA, never zero.
2. Add a V-family identity level to `identity_level`; do not silently coerce it to
   `junction` or `junction_vj`.
3. Declare the DeWitt cohort `coverage_mode = filtered_index` with
   `selection_rule = "observed in >= 2 donors"`, and mark all CIs as
   selection-conditioned and descriptive.
4. Record that the installer must sanitize `:` in archive member names.
5. Keep 0.1 labelled a developer preview until an unbiased coverage estimate exists
   or a complete-observed source is cleared.

## 10. Reproduction

```sh
# reference (348.8 MB, CC BY 4.0)
curl -L -o pubtcrs_data_v1.tgz "https://zenodo.org/records/1248193/files/pubtcrs_data_v1.tgz?download=1"
md5sum pubtcrs_data_v1.tgz          # bce34deb5b6260f3d2ed5b228c16e8e6
# extraction must sanitize ':' in member names on Windows

# query set
curl -L -o receptor_full_v3.zip "https://www.iedb.org/downloader.php?file_name=doc/receptor_full_v3.zip"
python -I tools/build_query_set.py tcr_full_v3.csv query_cancer_trb.tsv
python -I tools/measure_coverage.py query_cancer_trb.tsv pubtcrs_matrix.txt coverage_hits.tsv
```

Downloaded reference and query data are kept under `refdata/` and are **not** part of
the package or of version control.

---

# M0b — product reframe and its first validation

Date of record: 2026-12-04, same session. Added after the §1 verdict prompted a
change of product definition.

## 11. Why the product was reframed

The §3 limitation (no valid zeros) is fatal only to a design that treats
*absence* as information. Reframed as a deprioritization screen the asymmetry
reverses: a hit is an actionable flag ("this candidate is common in healthy
donors"), a miss asserts nothing and the user proceeds as planned. The index's
censoring at K >= 2 removes exactly the private chains that would never be
flagged, so the selection bias now aligns with the purpose instead of defeating
it, and 45% coverage of *published* sequences is expected rather than deficient.

Target user, defined: a translational immuno-oncology scientist who has ranked
10-200 expanded clonotypes from patient tumours and must pick 5-20 to synthesize
and test functionally. Published evidence that this decision is the real
bottleneck: bystander TILs are 20-80% of infiltrate and are often specific for
CMV, EBV or influenza (Simoni et al., Nature 2018, doi 10.1038/s41586-018-0130-2);
clonal expansion and expression signatures do not reliably separate reactive from
bystander; and predicTCR (Nat Biotechnol 2024, doi 10.1038/s41587-024-02161-y)
reports that cost pushes labs to test only clonotypes already presumed reactive,
and that more clonotypes were predicted reactive than could be manufactured.

## 12. Validation dataset: what was and was not obtainable

A labelled set is only valid here if its labels are **not** derived from database
matching. A screen that is itself a database/cohort lookup, validated against
DB-derived labels, confirms itself. On that basis:

| source | labels | sequences | usable |
|---|---|---|---|
| TRTpred, Nat Biotechnol 2024 (doi 10.1038/s41587-024-02232-0) | experimental autologous-tumour reactivity, 112 vs 123 | **none** — 0 CDR3-like strings and 0 TRBV strings in all supplementary and source-data files | no |
| Lowery et al., Science 2022 (doi 10.1126/science.abl5447) | categories incl. neoantigen-reactive | reported to exist | **blocked** — science.org returns 403 to every supplement URL |
| Frontiers 2026 ccRCC; Cancer Cell 2023 | bystander defined by IEDB/VDJdb match | yes | **no — circular** |
| **Scheper et al., Nat Med 2019 (doi 10.1038/s41591-018-0266-5)** | CD137 induction against autologous tumour | **yes**, Supplementary Table 4 | **yes** |

Scheper supplementary files are openly retrievable from
`static-content.springer.com` even though the article is paywalled; the same host
served the TRTpred tables when PMC returned an interstitial page. They are used
locally only and are not redistributed.

Label reconstruction: Supplementary Table 4 `*_single_cells` sheets give
`CDR3beta aa sequence`, `TRBV` and a `Functionally tested` flag; the reactive TCR
identities come from the Supplementary Information text ("tumor reactivity was
observed for OVC21-17 but not for any of the other TCRs"; "tumor-reactive TCRs
CRC11-1, -5, -7, -8 or 9a"). The reconstruction reproduces the paper's own
reported reactive fractions, which is an independent check that it is correct:

| patient | reconstructed | paper |
|---|---|---|
| OVC21 | 1/18 = 0.06 | 0.05 |
| OVC48 | 0/21 = 0.00 | 0 |
| CRC11 | 5/15 = 0.33 | 0.31 |
| CRC15 | 0/19 = 0.00 | 0 |

Result: 67 non-reactive, 6 reactive, 49 untested (label unknown). V-family
mapping succeeded for 122/122 rows. Mel083 (reactive fraction 0.60) has no
sequences in the supplementary tables and is excluded.

## 13. Pre-registered test and result

Fixed before computing: flag = junction-only match in the index with union
K >= 10 (the threshold already used in §6, not newly chosen); **fail if fewer
than 10% of experimentally non-reactive TCRs are flagged**.

Flag rate, junction-only identity:

| label | n | K>=2 | K>=10 | K>=50 |
|---|---|---|---|---|
| non-reactive | 67 | 29 (43%) | **24 (36%)** | 12 (18%) |
| reactive | 6 | 2 (33%) | 1 (17%) | **0 (0%)** |
| untested | 49 | 29 (59%) | 19 (39%) | 13 (27%) |

Junction + V-family identity: non-reactive 24 (36%) / 15 (22%) / 6 (9%);
reactive 1 (17%) / 1 (17%) / 0 (0%).

**The pre-registered gate passes: 36% versus a 10% floor.**

Experimentally non-reactive chains carrying the strongest flags:

| TCR | CDR3beta | detected in |
|---|---|---|
| CRC11-10 | CASSPGTGTYEQYF | 552/666 (83%) |
| CRC15-14 | CASSFGGTDTQYF | 539/666 (81%) |
| CRC15-13 | CASSSLNTEAFF | 512/666 (77%) |
| OVC48-2 | CASSLSGGNEQFF | 367/666 (55%) |
| OVC48-8 | CASSLAENTGELFF | 250/666 (38%) |

The six experimentally tumour-reactive chains: OVC21-17 K = 20, CRC11-5 K = 6,
and CRC11-1, -7, -8, -9a absent from the index (K = 0). None reaches K >= 50.

## 14. What this does and does not establish

**Established:** the flag fires on a practically useful fraction (36%) of chains
that were experimentally confirmed non-reactive, and the chains it flags most
strongly are present in 38-83% of 666 healthy donors — information a user cannot
get from the existing tools reviewed in §7.

**Not established:** that the flag is *specific* to bystanders. Non-reactive 36%
versus reactive 17% gives Fisher two-sided **p = 0.657**; 0/6 reactive at K >= 50
has a one-sided 95% upper bound of about 39%. With 6 reactive chains the
comparison is underpowered, and that comparison was the original acceptance
criterion.

**Correction, 2026-12-04.** `p = 0.406` appeared in five places across
`docs/feasibility.md`, `README.md` and `MEMO.md`. That figure is not
reproducible from the counts in §13 and was wrong. The
correct two-sided value is **0.657** (one-sided greater, 0.324), confirmed by
`stats::fisher.test` and by an independent exact hypergeometric sum that agree
to 1e-6; `tools/specificity_power.R` recomputes both so the number is never
quoted from memory again. The correction makes the position **weaker**, not
stronger: 0.657 is less evidence of a difference than 0.406 suggested. The
`39%` bound in the same sentence was checked and is correct.

**How underpowered: power = 0.108.** At the observed rates the comparison had
roughly a 1-in-9 chance of reaching significance even if that difference is
real. So `p = 0.657` means *uninformative*, not *no difference*, and must never
be read or cited as evidence that the flag is non-specific. Detecting 36% vs
17% at 80% power needs **82 chains per group** (109 at 90% power); a true
reactive rate of 10% would need 41, and 5% would need 26. Scheper supplies 6
reactive chains, so no reanalysis of this set can settle the question — a
different labelled source is required (§12 lists what was and was not
obtainable). It was deliberately abandoned on power grounds in favour of the floor
test above, so the reduced criterion passed while the original one remains open.

**Confounded:** all four patients are ovarian or colorectal; Scheper reports much
higher reactivity in melanoma (0.60 for Mel083), whose sequences are unavailable.
Flag rates may differ by tumour type.

**To establish specificity** an adequately powered, non-circular labelled set is
needed. Lowery et al. was the identified candidate and is blocked at the
publisher; **§23 records a search that found and retrieved an adequate
alternative** (Caushi et al. 2021: 72 reactive, 85 virus-specific, power 0.78).
That removes the data obstacle only. No acceptance criterion is registered, no
measurement has been run, and the confounds in §23.6 apply.

Until a result exists, no claim of bystander specificity may appear in any
user-facing text; the output must remain "detected in K of 666 healthy donors",
never "bystander".

## 15. M1 implementation: the real reference, built and cross-checked

Everything in §§1–14 was measured with standalone Python scripts in `tools/`.
This section records what happened when the R package itself was built and run
against the same archive. The headline is that an independent implementation
reproduced the coverage figure exactly, which §5's caveats do not weaken but
which does rule out a parsing or counting error in either one.

Reproduce with:

```sh
Rscript data-raw/ingest_dewitt.R refdata/dewitt_zenodo_1248193/extracted refdata/dewitt_reference
Rscript data-raw/benchmark_real.R refdata/dewitt_reference
```

### 15.1 The built reference

| Quantity | Value |
|---|---|
| Rows ingested | 11,053,785 |
| Independent row count (`grep -c '^tcr: '`) | 11,053,785 |
| Donors (N, declared on every row) | 666 |
| K range | 2–640 |
| Rows at K = 2 | 5,603,093 (50.69%) |
| `reference.sqlite` | 1,765.9 MiB |
| `sqlite_sha256` | `9c70a3882b7b2700d53b2fd6efaa5e2e1ed5d932de6bc94bddfb24f353a15113` |
| Parse + append wall time | 840 s (≈78 s per million rows) |
| HLA strata stored | 173 |
| Donor-group strata stored | 1 (CMV) |

Every figure in the first five rows matches §2, which was measured by different
code. The checksum describes this build only: `ANALYZE` rewrites SQLite's
statistics pages, so it is not a reproducible build identifier (MEMO revision
0.3 item 4).

### 15.2 Invariants checked during and after the build

All four passed with zero violations. The build aborts on any of them.

1. **Declared versus actual donor count, every row.** `num_subjects` equals the
   length of the donor list for all 11,053,785 rows. This checks the parser and
   the file together without relying on the paper.
2. **No row below the documented censoring.** No row has K < 2.
3. **Stored versus streamed.** The database's `COUNT`, `MIN`, `MAX` and
   `SUM(n_detected = 2)` equal the values tabulated while streaming.
4. **Stored count versus stored set.** Checked in SQL against the rows
   themselves: `n_detected` equals the number of donor indices in `donor_set`
   for every row. This is the only one of the four that can catch a count taken
   before the set was canonicalised, because the other three compare two
   quantities derived from the same parsed counts. 0 of 11,053,785 rows
   violated it.

### 15.3 Semantics confirmed on real data, not on the fixture

| Check | Result |
|---|---|
| A chain absent from the index | `not_in_index`, with K, rate and CI all `NA`, N still 666 |
| Junction-level K is a union across V-families | `CASSLGETQYF`: 19 V-family rows, largest single-family K = 640, sum of families = 4,283, junction-level K = **665**. A union must lie in [640, 4283] and not exceed 666. |
| HLA-A\*02:01 denominators | 268 carriers + 361 confirmed non-carriers + 37 untyped = 666 |
| CMV denominators | 289 positive + 352 negative + 25 untyped = 666, matching `CMV_features.txt`'s own declared 289/352 |
| Typing coverage across the 174 features | 472–641 of 666 donors, median 630 |

The untyped remainder is real for every feature and is excluded from the
stratum denominator rather than counted as negative. This is what MEMO
revision 0.3 item 1 records: the archive gives carrier **and confirmed
non-carrier** sets directly, so stratification needed no assumption about
typing coverage at the locus.

### 15.4 Coverage, reproduced by a second implementation

The pre-registered cancer-related TRB query set (§4, 3,311 keys / 3,272
distinct junctions) run through the package's own query path:

| Threshold | Chains | Share of 3,272 queries |
|---|---|---|
| In the index at all (K ≥ 2) | 1,477 | **45.14%** |
| K ≥ 5 | 1,203 | 36.77% |
| K ≥ 10 | 1,032 | 31.54% |
| K ≥ 25 | 793 | 24.24% |
| K ≥ 50 | 630 | 19.25% |
| K ≥ 100 | 426 | 13.02% |

45.14% is the figure §1 and §6 report from the Python measurement, to the
digit. K among the 1,477 found chains: min 2, Q1 6, median 30, mean 101.5,
Q3 123, max 665.

This is a cross-implementation check on the counting, not new evidence about
the product. Every caveat in §5 still applies: the query set is deliberately
biased toward well-studied antigens, so 45.14% is an **upper bound** on
coverage for an arbitrary candidate list, and the gate verdict stays
"developer preview" (§1).

### 15.5 Performance

3,272 candidates against the 11,053,785-row reference: **45.2 s**, or 13.8 ms
per candidate, single-threaded, on the machine in §10. An earlier revision took
66.3 s; indexing the matched rows once instead of scanning per query removed a
third of it, with byte-identical results. Peak memory during the build is set
by the chunk size (250,000 rows), not by the row count, which is why an 11M-row
reference builds on a laptop with ~5 GB free.

The remaining cost is dominated by assembling one data frame per candidate per
stratum. It was left alone: the stated user screens a shortlist, and a minute
for three thousand candidates is not the binding constraint. A 50,000-chain
repertoire would take roughly ten minutes, which is worth knowing before anyone
points this at a whole repertoire.

### 15.6 Package state

| Item | State |
|---|---|
| `R CMD check --as-cran` | 0 errors, 0 warnings, 2 NOTEs |
| The 2 NOTEs | placeholder maintainer address; development version suffix `0.1.0.9000`; plus "unable to verify current time" when offline |
| Test suite | 252 assertions, 0 failures, run under `R CMD check` |
| Examples | run offline against the synthetic fixture |
| `install_reference()` | errors by design; no reviewed artifact has been published |

Two of my own errors were caught by the suite and are recorded because they
were real: the one-sided bound constant was written to too many digits in a
test (the function was right: 1 − 0.05^(1/100) = 0.02951305), and
`n_detected` was computed before the donor set was canonicalised, which would
have overstated K for any donor index appearing twice. The second is now a
build-aborting error rather than a silent correction, and §15.2's fourth
invariant exists because of it.

## 16. Curated antigen evidence: the pre-registered go/no-go

The criteria below were fixed before the measurement was run (grill Q12–Q14).
The script is `tools/measure_curated_hits.py`, which prints them in its own
docstring so the registration travels with the code.

| Registered item | Value |
|---|---|
| Denominator | the 67 Scheper et al. 2019 chains functionally tested and found **non-reactive** to autologous tumour |
| Gate quantity | share with ≥1 exact CDR3β match to an IEDB record whose epitope source is **non-tumour** |
| Granularity | junction only; a no-go floor test must use the most permissive definition. V-family concordance reported descriptively |
| Gate | 0/67 → no-go, citing the one-sided 95% upper bound 4.4%. ≥1 → nonzero, implement **experimental only**; promotion deferred, because 2/67 has a 95% CI of roughly 0.4–10.4% |
| Non-tumour | source organism neither human nor an oncovirus. An HPV- or MCPyV-specific TCR in a tumour is on-target, not a bystander. Oncovirus list unchanged from `tools/build_query_set.py` |

Why not the existing 3,311-chain query set: it was built **from** IEDB, so its
match rate is 100% by construction — the same circularity that disqualified two
datasets in §12. Scheper's labels come from experimental reactivity against
autologous tumour, which is independent of database membership.

### 16.1 Matching machinery, checked before trusting a zero

A zero would have been uninformative if the lookup were broken, so a positive
control ran first: `CASSYLGNTGELFF` returns 3 IEDB beta records with source
organism `Homo sapiens` and epitope `SLLMWITQC`, matching that chain's row in
the query set (`Cancer/testis antigen 1`, NY-ESO-1). Column positions, the
beta-chain filter and the organism/epitope fields are therefore all correct.
A second control sequence written from memory was correctly **not** found.

IEDB `tcr_full_v3.csv`: 305,628 records, 243,110 beta chains, `Assay / Type`
uniformly `T cell` (so no evidence-quality weighting by assay type is
possible). Source organisms: SARS-CoV-2 51%, EBV 17%, CMV 8.7%, influenza A
6.9%, `Homo sapiens` 5.5%.

### 16.2 Result

| | non-reactive (n = 67) | reactive (n = 6) |
|---|---|---|
| any curated beta record | 8 | 0 |
| **non-tumour antigen record (gate)** | **8 (11.94%)** | 0 |
| of those, V-family also concordant | 5 | 0 |
| tumour/self antigen record | 2 | 0 |

**Verdict: gate passed as nonzero.** The leg may be implemented, as
experimental only. Promotion to a core feature stays deferred to a larger
independent set, as registered.

The 0 of 6 on functionally reactive chains points the right way, but n = 6
cannot establish that the flag spares true positives. This is the same power
limit as §14's Fisher p = 0.657 (power 0.108) and is not repaired by this
measurement.

### 16.3 The result also argues against ever asserting specificity

Three of the eight hits have **SARS-CoV-2 as their only non-tumour evidence**
(`OVC48-2`, `OVC48-8`, `OVC48-18`). Scheper et al. was published in 2019, so
those tumours were sampled before SARS-CoV-2 existed. The annotation cannot be
the TIL's actual specificity. What those matches show is that the CDR3β is a
commonly generated public sequence — which is informative, but it is the
population-frequency signal, not an antigen assignment.

Removing those three leaves **5 of 67 (7.46%)** with temporally coherent
non-tumour evidence. This is a validity adjustment based on publication date,
a fact independent of the outcome, not a post-hoc filter chosen to move the
number.

A second pattern points the same way. `CRC15-13` (`CASSSLNTEAFF`) matches five
mutually exclusive epitopes — EBV BZLF1 `RAKFKQLL`, EBV BRLF1 `YVLDHLIVV`, and
three coronavirus replicase epitopes — plus a human orexin record. One receptor
cannot be specific to all of them. V-family concordance is only 5 of 8, and
`OVC48-18` (`CASSYHYEQYF`, 11 aa, short and therefore high-probability)
matches a record carrying `TRBV28` while the query chain is `TRBV6-5`.

Binding consequence for the output contract: a curated hit is reported as
**the record that exists** — organism, source molecule, epitope, MHC, V call,
and whether the V-family agrees — and never as "this receptor recognises X".
This mirrors the population leg, where a hit is "detected in K of 666 donors"
and nothing more. The evidence here is strong enough to justify showing the
record and far too weak to justify assigning a specificity.

### 16.4 Still blocking before any adapter ships

IEDB and CEDAR terms of use have **not** been audited; §§1–15 never needed
them because IEDB was used only for local measurement. Nothing may be shipped,
redistributed, or declared a reference source until that audit is recorded
here. The likely outcome is the DeWitt pattern — a local build script, no
redistribution — which this codebase already supports, but that is an
expectation, not a finding.

## 17. IEDB and CEDAR rights audit

Accessed 2026-12-04. The terms pages render their body from JavaScript, so a
plain fetch returns only the title; three automated attempts recovered nothing.
The operative text lives in `TERMSOFUSE_CONTENT` inside
`https://iedb.org/scripts/core/definitions_full.js`, which the page's
`scripts/widgets/termsofuse.js` reads. CEDAR serves the **same text** from
`https://cedar.iedb.org/scripts/core/definitions_full.js`, so one audit covers
both. This retrieval route is recorded because the terms are not reachable by
reading `https://iedb.org/terms_of_use_v3.php` directly.

### 17.1 The operative text, verbatim

From the "Copyright Information" section (identical on both sites):

> The IEDB was designed to provide and encourage access within the scientific
> community to sources of current and comprehensive information. Government
> information available from the IEDB Web site is within the public domain.
> Public domain information may be freely distributed and copied. However, it
> is requested that in any subsequent use of this work, IEDB be given
> appropriate acknowledgement. **NIAID places no restrictions on the use or
> distribution of the data contained within the IEDB.** However, this site may
> contain material contributed or licensed by individuals, companies, or
> organizations that may be protected by U.S. and foreign copyright laws.
> Submitters of the original data may claim patent, copyright, or other
> intellectual property rights in all or a portion of the data they have
> submitted. **NIAID is not in a position to assess the validity of such
> claims and, therefore, cannot provide comment or unrestricted permission
> concerning the use, copying, or distribution of the information contained in
> the IEDB. All persons reproducing, redistributing, or making commercial use
> of this information are expected to adhere to the terms and conditions
> asserted by the copyright holder.** Transmission or reproduction of
> protected items beyond that allowed by fair use as defined in the copyright
> laws, requires the written permission of the copyright owners.

(Emphasis added.)

### 17.2 What this does and does not permit

| Question | Answer from the primary source |
|---|---|
| Named licence | **None.** The terms name no licence. They assert public-domain status for *government information* only, with a carve-out for submitter-held rights |
| Local use and analysis | **Permitted.** "NIAID places no restrictions on the use or distribution of the data contained within the IEDB" |
| Redistribution in a package | **Not cleared.** NIAID "cannot provide comment or unrestricted permission" and redistributors "are expected to adhere to the terms and conditions asserted by the copyright holder" — a holder that is not identified per record and that TCRprior cannot enumerate for 305,628 records |
| Commercial use | Same condition as redistribution, and so equally uncleared |
| Attribution | **Requested**, not stated as required: "it is requested that in any subsequent use of this work, IEDB be given appropriate acknowledgement" |
| Third-party rights | Explicitly possible: submitters "may claim patent, copyright, or other intellectual property rights in all or a portion of the data they have submitted" |

The two statements are not in conflict once read carefully: NIAID imposes no
restriction *of its own*, while declining to grant permission on behalf of
submitters who may hold rights. The practical consequence is that a blanket
redistribution right cannot be derived from this text.

A data.gov catalogue entry lists the IEDB under the Open Data Commons ODbL.
That is **third-party metadata and is not supported by IEDB's own terms**,
which name no licence at all. The primary source governs; the ODbL claim is
recorded here only so that nobody later cites it as clearance.

### 17.3 Binding decision

IEDB and CEDAR are usable, and **only** on the DeWitt pattern already
implemented:

1. No IEDB-derived data is bundled in the package, committed to the
   repository, or published. `refdata/` stays gitignored.
2. The user downloads IEDB themselves and builds the index locally with a
   `data-raw/` script, exactly as `data-raw/ingest_dewitt.R` works.
3. `install_reference()` continues to refuse, because there is still nothing
   that may legally be distributed.
4. The source record carries `license = "no named licence; see IEDB terms of
   use"`, `redistribution = "not cleared"`, `commercial_use = "not cleared"`,
   and a note naming the submitter-rights carve-out, so the constraint travels
   with every result through `provenance.json`.
5. IEDB is acknowledged in the package documentation and in the source record,
   as the terms request.

This is strictly more restrictive than the population reference, where
Zenodo 1248193 is CC BY 4.0 and redistribution is permitted with attribution.
The asymmetry must not be flattened in documentation.

Not audited, because it was not needed for this decision: the IEDB download
page's own per-file notices, if any, and the terms applying to IEDB's
prediction tools and API rather than its data exports.

## 18. Curated leg implemented and cross-checked on real data

Built with `Rscript data-raw/ingest_iedb.R <tcr_full_v3.csv> <out>`. The store
stays local; nothing is bundled or published (§17.3).

### 18.1 The built store

| Quantity | Value |
|---|---|
| Export rows read | 305,628 |
| Chain records extracted (alpha + beta) | 338,151 |
| After collapsing repeated assay rows | 262,162 |
| TRB: non-tumour / tumour / unknown | 179,441 / 9,199 / 6,972 |
| TRA: non-tumour / tumour / unknown | 54,322 / 7,317 / 4,911 |

Column positions are resolved from the two-row header by group and field name,
not hard-coded, and the script aborts if a name does not resolve to exactly one
column. A silently wrong column would return zero hits, which would look like a
finding rather than a bug. For the same reason the ingest ends with a positive
control: `CASSYLGNTGELFF` must be found, and it is — one tumour-antigen record,
V-family concordant with the query's `TRBV6-5`. The absent control returns
`no_curated_record` with concordance `NA`, not `FALSE`.

### 18.2 Cross-implementation agreement

The R query path was run over the same 67 independently labelled non-reactive
chains that `tools/measure_curated_hits.py` measured in §16, with no shared
code between them.

| Quantity | Python (§16.2) | R package | Agrees |
|---|---|---|---|
| non-tumour record (the gate) | 8 | 8 | yes |
| of those, V-family concordant | 5 | 5 | yes |
| tumour/self record | 2 | 2 | yes |
| reactive chains with any record (n = 6) | 0 | 0 | yes |

This is the second time an independent reimplementation reproduced a measured
figure exactly; §15.4 did the same for the 45.14% population coverage. It
checks the counting, not the product.

### 18.3 What the package surfaces that the script did not count

**Four of the eight hits carry mutually exclusive annotations** — that is half
of them.

| chain | records | non-tumour | distinct source organisms | V-family concordant |
|---|---|---|---|---|
| `CSARDRVGNTIYF` | 11 | 10 | 2 | yes |
| `CASSLSGGNEQFF` | 2 | 2 | 1 | yes |
| `CASSLAENTGELFF` | 1 | 1 | 1 | no |
| `CASSYHYEQYF` | 1 | 1 | 1 | no |
| `CASSRGPDTQYF` | 1 | 1 | 1 | no |
| `CASSPGTGTYEQYF` | 4 | 4 | 2 | yes |
| `CASSSLNTEAFF` | 21 | 20 | 4 | yes |
| `CASSYGGPLADTQYF` | 3 | 3 | 2 | yes |

(Record counts exceed §16's because the store collapses on a key that includes
MHC restriction, so one receptor can contribute several rows. The gate
quantities are unaffected.)

`CASSSLNTEAFF` has 21 records spanning 4 source organisms. No ranking can
choose among them: `Assay / Type` is uniform across the whole export, so the
`curated_annotation_conflicting` flag is the only honest output, and
MEMO revision 0.4 item 3 is a necessary clause rather than a defensive one.
Three of the eight are V-family discordant, so `curated_v_family_discordant`
is likewise load-bearing.

### 18.4 Status

`experimental`. The gate was passed as nonzero, not as adequate; promotion
needs a larger independent labelled set (§16.2). The leg asserts no
specificity, resolves no conflict, produces no score, and is never used to
label or validate the population leg (MEMO revision 0.4 items 1, 3, 6).

## 19. immuneACCESS rights audit (resolves §8 item 1)

§8 item 1 recorded the immuneACCESS terms as **unknown** because
`clients.adaptivebiotech.com/terms-of-use` "renders client-side; a plain fetch
returns an empty body". That was a retrieval failure, not an absence of terms,
and it is the same failure mode defeated for IEDB in §17. Retrieved
2026-12-04.

### 19.1 How the text was obtained

The page's body is two empty divs, `#blurbTitle` and `#blurbContent`, filled by
an inline script:

```js
$.get(commonJSRoutes.com.adaptive.common.controller.Support
        .getPublicBlurbHtml(blurb).url, function(data) { ... });
```

The route table is served at `/commonClientRouter`, which defines that call as
`GET /support/getPublicBlurbHtml?title=<title>`. Requesting
`title=Terms of Use` returns the full text (18,724 bytes; 15,182 characters of
prose), headed `Last Updated: [March 20, 2023]`. No account is needed: the
endpoint is named `getPublicBlurbHtml` and it is what the browser itself calls.

This is a **different document** from the corporate "Terms of Service" at
`www.adaptivebiotech.com/terms-of-use/` (Last Updated: March 21, 2023). The
`clients.*` footer links to its own `/terms-of-use`, so the Platform document
below is the governing one; both were read.

### 19.2 The operative clauses, quoted

Platform Terms of Use, §2(a)(ii):

> Data are supplied to you solely for personal, research-only use.

§4(b), Our Rights:

> Except as expressly permitted by these Terms, no part of the Platform may be
> copied, reproduced, distributed, republished, displayed, posted, transmitted,
> modified or mirrored in any form or by any means. You agree not to access the
> Platform by any means other than through the interfaces that we make
> available for your use. Any rights not expressly granted in these Terms are
> reserved by us.

§4(a), Your Rights:

> As between you and us, Data submitted to the Platform by you or on your
> behalf will be owned exclusively by you.

§2(a)(i) names only two categories of data: "Data" generated by Adaptive
through its own research services, assay kits and reagents, and "COVID-19 Data"
from immuneRACE, which is governed by separate IR Terms at
`immunerace.adaptivebiotech.com/data-terms-of-use`.

The corporate Terms of Service, for completeness, limits downloads to

> a single copy of a reasonable amount of these websites for your
> informational, non-commercial use

and states that Content

> may not be redistributed for any purpose, without our express written
> permission,

and separately prohibits any "automated system, including without limitation,
'robots,' 'spiders,' or 'offline readers'" that requests more than a human
could through a conventional browser.

### 19.3 What follows, separated from what is quoted

Facts: there is no open-data licence. A published dataset such as Emerson et
al. 2017 is not a third category with its own grant; by §4(a) its submitter
owns it, and by §4(b) rights not expressly granted are reserved. The Emerson
DOI `10.21417/B7001Z` resolves to
`clients.adaptivebiotech.com/pub/emerson-2017-natgen`, which renders nothing
without sign-in.

Inference, not legal advice: the grant of "personal, research-only use" is
narrower in two ways that matter here.

1. **Redistribution of a derived index is not granted.** So the route cannot
   produce a reference artifact that TCRprior ships, publishes or bundles —
   even an aggregate one — without express written permission.
2. **Scripted bulk retrieval is excluded by the interface clause.** An
   ~18.53 GB download driven by a script is not access "through the interfaces
   that we make available".

Whether a hand-retrieved local build for one researcher's own work falls inside
"personal, research-only use" is a judgement for the user and their
institution, not for this document or for me. What is settled is that it cannot
be automated here and cannot be redistributed.

### 19.4 Consequence for the package

§8 item 1 moves from **unknown** to **blocked on terms**. This is a worse
outcome than "unknown" being resolved favourably, but a better state than not
knowing: the Emerson route was the only identified path to a
`complete_observed` index, and therefore to a valid zero, so

- `coverage_mode = "complete_observed"` stays implemented and tested but has no
  real cleared data source, and
- `not_in_index` with `n_detected = NA` remains the only honest answer the
  shipped package can give for an unobserved chain.

MEMO revision 0.2 item 1 removed valid zeros from P0 on the basis that no
source was available. That decision is now supported by the terms themselves
rather than by a failed fetch. `install_reference()` continues to error.

No data were downloaded in this audit. Only the terms pages and the public
route table were fetched.

## 20. Coverage on an independent candidate set (resolves §8 item 3)

The 45.14% in §15 came from an IEDB-derived query set: chains selected because
a database already held them, which is a favourable upper bound, not an
estimate of what a user would see. §8 item 3 recorded the honest figure as
unmeasured. Measured 2026-12-04 with `tools/measure_coverage.R`, which carries
the pre-registration in its header.

### 20.1 Pre-registration, fixed before the run

| Item | Value |
|---|---|
| Query set | all 119 unique junctions in `refdata/scheper_labels.tsv` (122 rows) |
| Source | Scheper et al. Nat Med 2019, TIL-derived TCRbeta, ovarian + colorectal |
| Labels used | none; coverage is label-independent, so the 49 reactivity-untested chains are included |
| Primary measure | junction identity, exact union of donor sets across V-families |
| Secondary | junction + V-family identity |
| Interval | Clopper-Pearson two-sided 95% |
| Gate shape | disqualifying floor only, **no promotion threshold** |
| Floor | primary coverage ≥ 50% |

Two choices are worth recording with their reasons.

**Floor only.** Coverage is necessary but not sufficient. The blocking unknown
is whether the flag is *specific* (§14, Fisher p = 0.657, power 0.108); a
coverage number may
never promote an unvalidated claim. A promotion threshold would have let a
descriptive statistic discharge a gate it cannot speak to. MEMO revision 0.2
item 5 says 0.1 stays a developer preview "until an unbiased coverage estimate
exists", which is satisfied by *any* number — that wording is gameable and is
amended by revision 0.6.

**The floor is grounded in claims accuracy, not utility.** A utility floor is
hard to defend: running the query costs nothing, so even low coverage adds
information. What does break is the advertised description. The README said the
package "tells you how many reference donors the exact chain was detected in".
Below half, every individual row is still honest and that sentence is not.

"Independent" means independent of the reference's construction and of IEDB.
It is not a random sample: two tumour types, n = 119.

### 20.2 Result — the floor was not met

A positive control ran first, since an absence is indistinguishable from a
broken query path: `CASSLGQETQYF` → observed, K = 622/666; a deliberately
absent chain → `not_in_index`.

| Measure | Covered | Rate | 95% CI |
|---|---|---|---|
| junction identity (primary) | 57/119 | **47.90%** | 38.66–57.25% |
| junction + V-family | 43/119 | 36.13% | 27.53–45.45% |

K among the 57 covered chains: min 2, median 30, max 552; 5 at K = 2, 42 at
K ≥ 10.

**FLOOR NOT MET**, by 2.1 points. The 95% interval straddles 50%, so the point
estimate decides the pre-registered call while the interval shows how little
that call is worth as evidence about coverage beyond these 119 chains. The
pre-registered consequence was applied: the README's opening claim now states
that the package answers a minority of candidate chains and presents
`not_in_index` as the default response rather than an edge case.

Two secondary observations:

- The drop to 36.13% at junction + V-family reproduces the direction and rough
  size of the §15 pair (45.14% → 34.31%) on an independent set.
- The covered chains are mostly strongly public (median K = 30, only 5 at the
  K = 2 censoring boundary), so for the minority it can answer, the reference
  is not answering mostly from its noise floor.

### 20.3 A measurement bug found in the first run, and what was not a bug

The first run reported the secondary measure as 47.90% — identical to the
primary. Identical figures from two supposedly different measures were treated
as a defect rather than a coincidence, and checked before being reported: the
same junction was queried with V05, V20 and V28, and all three returned
K = 622.

The cause was in the measurement script, not the package. `assess_tcr()` takes
`identity` as an explicit argument defaulting to `"junction"`; adding a
`v_gene` column does not change the matching level, because inferring the level
from the presence of a column is exactly the silent switch MEMO §287 forbids.
The script had omitted `identity = "v_family"` and so measured the primary
quantity twice. With the argument passed, V05 → K = 498, V20 → `not_in_index`,
V28 → K = 90, and a missing V-family → `unsupported_identity`, which is correct
on all four.

The script now warns if the two measures agree exactly, so the same mistake
cannot pass silently again.

One reporting hazard remains and is documented rather than changed: at the
default identity the result table shows a parsed `v_family` next to a `K` that
ignored it. The identity actually used is recorded in `result$arguments`.

## 21. Numeric audit of the documents

### 21.1 Why

Five numeric slips had occurred, every one of them when a figure produced
during a long working session was later transcribed by hand: the
Clopper-Pearson test constant (wrong twice), the index size in README
(11,053,786 for 11,053,785), an ingest probe that asserted equality where a
range was correct, a coverage measure that silently repeated another because
`identity = "v_family"` was not passed, and the Fisher p reported as 0.406 in
five places when it is 0.657. That is a pattern. Since the documents are this
project's whole value, their numbers must be re-derivable on demand rather
than trusted.

### 21.2 Design

`tools/audit_claims.R` recomputes each load-bearing figure from the local
artifacts and makes **two** independent assertions per claim:

1. the expected literal actually occurs in the named document — so a figure
   mistyped into the audit script is caught, not propagated; and
2. the value recomputed from the artifact renders to that same literal.

A check passes only when the script, the document and the data all agree. A
script holding a hand-copied expected value would reproduce exactly the
transcription risk it exists to catch.

### 21.3 Result: 37 claims audited, 0 documentation errors

The first run reported six disagreements. **All six were defects in the audit
script, not in the documents**, which is worth recording because the obvious
next move — "correct the docs to match the audit" — would have introduced five
errors into text that was right:

| Reported disagreement | Actual cause |
|---|---|
| typing coverage max 641 vs 630 | the documented range spans *all* strata; the 173 HLA patterns alone are 472–630 and the CMV group is 641. The script filtered to HLA. |
| non-reactive flagged 24 vs 23 | §13's denominators of 67 and 6 count **rows**; the script deduplicated junctions. |
| query set 3,272 vs 3,311 | the file has 3,311 rows and **3,272 distinct junctions**; the documented figure is the distinct count, which is the correct denominator for a rate. |
| coverage 45.14% vs 45.15% | follows from the row above. |
| `0.02951305` vs `0.03621669` | the documented constant is the **one-sided** bound for an observed zero; `clopper_pearson(0, 100)` returns the two-sided upper limit, a different quantity. |
| `39.3` absent from the document | the document says "about 39%". The script's literal was more precise than the claim. |

After those fixes: **37 claims, 0 disagreements.**

That count is the record of this run and is left as it stands. The audit has
grown since: it covers **54 claims** as of 2026-12-11, the additions being
§24's measurement figures. README's copy of the count had meanwhile drifted —
it still said 37 when the audit was already at 44, which is the same
transcription failure mode this script was written to catch, in the one number
the script did not check. It now checks its own total against README.

This establishes that every figure recomputable from the local artifacts agrees
with them. It does not establish that all 422 distinct numbers in these
documents are correct, and the script names what it cannot reach: wall-clock
timings, remote archive sizes, the Scheper reactive-fraction cross-check
against the publication, and every quoted licence sentence (§17, §19).

### 21.4 One substantive finding

Two of the 67 experimentally non-reactive rows carry a repeated junction
(`CAWSVLGDEQFF`, `CAWETNNSPLHF`), so the 67 used as a denominator in §13 and
§14 contains 65 distinct chains. The same junction twice is not two
independent observations. Deduplicating gives 23/65 (35.4%) instead of 24/67
(35.8%), moves Fisher two-sided p from 0.6571 to 0.6563 and power from 0.108
to 0.106. **Immaterial, but checked rather than assumed**, and the row-level
convention is now stated in the audit script instead of being implicit.

No junction carries both labels, which would have been a genuine problem.

## 22. CRAN and Bioconductor, searched directly (resolves §7 and §8 item 5)

§7 closed with "No tool was found that returns donor-level detection frequency
with an explicit denominator and HLA stratification from a candidate CSV", and
admitted in the same breath that the two registries where such a tool would
live had never been searched. `tools/survey_registries.R` now searches them
against their own indexes — `tools::CRAN_package_db()`, which includes every
Description, and Bioconductor's release `VIEWS` — rather than against a web
search, which can miss a package that a registry cannot. Output:
`docs/registry_survey.md`.

Scanned 2026-12-04: **25,921 CRAN packages and 2,540 Bioconductor packages.**
13 CRAN and 16 Bioconductor packages describe themselves in terms of TCR,
CDR3, AIRR or immune repertoire. The name `TCRprior` is unused in both
registries, which answers §8 item 5 for CRAN and Bioconductor; GitHub was not
checked.

### 22.1 The novelty claim in §7 was too strong and is withdrawn

Three near neighbours were read rather than judged from their titles, and two
of them overlap materially. Facts below are from each package's own manual
pages, fetched 2026-12-04.

**`immunarch` 0.11.0 (CRAN)** exports a substantial public-repertoire
machinery: `pubRep`, `pubRepStatistics`, `public_matrix`, `make_public_filter`,
`vdj_public`, and `annotate_public`. `annotate_public` adds per-receptor
publicness metrics including `imd_public_incidence` and
`imd_public_incidence_prop`, **and per-stratum versions of the same metrics**
when `imd_strata_id` is present. So "incidence across repertoires, with
strata" is existing, published functionality, not something this package
introduces.

`immunarch` also exports `annotate_with_database`, which joins an external
sequence database such as VDJdb and adds a label column. **That is the same
mechanism as this package's curated antigen leg.**

**`immReferent` (Bioconductor)** serves germline reference sequences from IMGT,
IPD-IMGT/HLA and OGRDB. Reference *gene* data, not donor occurrence — distinct.

**`ClustIRR`** clusters receptors by CDR similarity and models differential
community occupancy between repertoires; **`powerTCR`** models the clone-size
distribution. Both distinct.

### 22.2 What is left that is actually distinct

Narrower than §7 implied, and the statistics are not the distinct part:

1. **A shipped external donor panel with an explicit eligible-donor
   denominator.** `annotate_public` computes incidence over *the user's own*
   aggregated repertoires; it needs the repertoires in hand. The task here is
   screening a candidate list of 10–200 chains against someone else's 666
   donors, which requires the reference itself, its donor count, and its
   eligibility rules to travel with the result.
2. **A declared `coverage_mode` that forbids absence from becoming zero.** A
   join returns no row for a miss. Nothing in the neighbours distinguishes "0
   of 666 donors" from "below this index's K >= 2 threshold", which is the
   distinction §9 exists for.
3. **Refusal semantics on the curated side.** `annotate_with_database` adds one
   `label_col` by a join. The leg here reports every matching record, flags
   mutually exclusive annotations instead of choosing one, separates tumour
   from non-tumour, and asserts no specificity — because §16.3 measured why
   choosing one label would be fabrication.

Point 1 is a packaging and provenance difference, points 2 and 3 are semantic.
None of the three is a new statistic. Any future claim of novelty must be
stated at this resolution.

### 22.3 What this search still does not establish

A keyword scan of titles and descriptions shows which packages describe
themselves in these terms. It cannot show that no package performs the function
under other wording, and it says nothing about quality or maintenance. Only
three candidates were read in full; the other 26 were judged from their titles
and could still overlap. Python tools, which is where much of this field lives,
are outside both registries and were not scanned here (§7 covers tcrdist3 and
Public.Match).

## 23. A labelled source that could settle specificity (§14 unblocked, not resolved)

§14 established that specificity cannot be settled from the Scheper set at any
level of analytical care: 6 reactive chains give power 0.108, and 82 per group
are needed at the observed gap. §12 recorded that the one previously known
adequate source (Lowery et al. 2022) has supplements the publisher returns 403
for. This section records a systematic search for an alternative, and what it
found. **No measurement has been run. Specificity remains unestablished.**

### 23.1 Route in

A search for experimentally labelled tumour-reactivity datasets surfaced
**TRACE** (Monteiro et al., *Tumor reactivity assessment using clonal
expression reveals tumor reactive CD8+ T cell heterogeneity across solid
tumors*, Front Immunol 2026;17:1815974, CC BY, KSQ Therapeutics). It is a
**different paper** from the Frontiers 2026 ccRCC study §12 rejected as
circular; that was verified before relying on it.

TRACE's own compilation is **not usable here**, and the reason is the §12
hazard exactly:

| TRACE class | clones | label provenance | usable for us |
|---|---|---|---|
| TRT (reactive) | 274 | original authors' assays | yes |
| non-TRT, experimentally validated | 240 | original authors' assays | yes |
| non-TRT, VDJdb-matched | 2,270 | **database matching** | **no — circular** |
| non-TRT, PBMC-assumed | 13,681 | assumed healthy | no |

This package's flag *is* a database/cohort lookup, so 15,951 of TRACE's 16,191
negatives would make an evaluation self-confirming. TRACE's value was as an
index: it names the six source studies and their per-study counts, which let
each **original** paper be checked directly. Going to the originals also avoids
depending on TRACE's data-availability statement, which says only that data
"can be found in the article/Supplementary Material"; its Zenodo deposit
(10.5281/zenodo.19096905) covers only an in-house co-culture sample.

### 23.2 Every source assessed, including the ones that failed

The binding question is not whether labels exist but whether **CDR3β sequences**
exist alongside them. §12 records the failure mode: TRTpred had labels and
**zero** CDR3-like strings in all supplementary and source-data files.

| source | exp. non-TRT | sequences obtainable? |
|---|---|---|
| Pétremand et al. 2025, Nat Biotechnol | 96 | **no** — this *is* TRTpred (confirmed via the Author Correction, doi 10.1038/s41587-024-02318-9); §12 already verified no CDR3 |
| Oliveira et al. 2021, Nature 596:119 | 92 | **no** — verified here, see §23.3 |
| Meng et al. 2023, Sci Transl Med | 52 | **unchecked** — no PMCID, not open access, AAAS (the publisher that returned 403 in §12) |
| Lowery et al. 2022, Science | 45 TRT | **no** — the 403 recorded in §12 |
| Hanada et al. 2022, Cancer Cell | 0 | negatives are VDJdb-matched only: circular |
| **Caushi et al. 2021, Nature 596:126** | — | **yes**, see §23.4 |

### 23.3 Oliveira 2021 carries no receptor sequences

nature.com redirects automated fetches to `idp.nature.com`, and Europe PMC
refuses the full text and supplementary files of PMC9187974 ("not open access
one"). The supplements are nevertheless openly served by
`static-content.springer.com`, as §12 found for Scheper. Three files exist
(MOESM1.pdf 1.8 MB, MOESM2.pdf 4.8 MB, MOESM3.xlsx 956 KB). All 11 sheets of
MOESM3 were scanned for CDR3-shaped strings and for TRBV/TRAV strings:

* **0 CDR3 sequences.** The amino-acid strings present are **epitopes**:
  neoantigen peptides (Supplementary Table 9, 684 rows), MAA peptides (Table
  10), and cognate antigens of "deorphanized TCRs" (Table 11). Antigens, not
  receptors.
* The only TRBV/TRAV hits are **gene names inside differential-expression
  lists** (Tables 4, 6, 8) — 2 cells each, not sequence data.
* Table 3's title mentions "TCR clonotype information" but the sheet is a
  20-row per-sample metrics summary.

So Oliveira is the TRTpred failure repeated: 92 experimentally validated
non-reactive clones whose sequences are not in the supplements.

### 23.4 Caushi 2021 carries both, and the labels are assay-derived

> Caushi JX et al. Transcriptional programs of neoantigen-specific TIL in
> anti-PD-1-treated lung cancers. Nature 2021;596:126-132.
> doi:10.1038/s41586-021-03752-4. Open access (PMC8338555).

**Supplementary Table 8** (in MOESM8, openly served by
`static-content.springer.com`) is titled "Antigen-specific TCR clonotypes
identified by the MANAFEST and viraFEST assays" and carries, per clonotype: the
CDR3β amino-acid sequence, the patient, the antigen class, the epitope, the
antigen protein, and — in a **separate column** — any VDJdb match.

| | rows | unique sequences |
|---|---|---|
| MANA (neoantigen-specific = tumour-reactive) | 72 | 72 |
| Viral (Influenza) | 52 | — |
| Viral (CMV, EBV, Influenza A) | 33 | — |
| **viral total (non-tumour-reactive)** | **85** | **79** |

8 patients. `tools/fetch_caushi_labels.py` reproduces this from the public URL
and writes `refdata/caushi/caushi_labels.tsv`; the counts are asserted against
the published 72/85 so a changed file is caught rather than absorbed.

Two properties matter:

1. **The labels come from functional assays** (MANAFEST, viraFEST) run by the
   original authors, not from sequence matching. The VDJdb column is populated
   for only 13 of 157 rows and is preserved in the output precisely so any
   analysis can show it was not used for labelling. This is what makes the set
   non-circular for a lookup-based flag.
2. **The negative class has a known cause.** A viraFEST-confirmed
   influenza-specific TIL is an experimentally identified bystander, which is
   sharper than Scheper's negative class ("did not induce CD137 against
   autologous tumour", i.e. not reactive for any reason).

No sequence carries both a reactive and a non-reactive label. Six sequences
appear on two rows each, both times under a *viral* annotation, so they agree
on the binary label; rows (85) and unique sequences (79) therefore differ, and
an analysis must state which denominator it used.

### 23.5 Power now available

Computed with `power.prop.test` at the gap observed in §13 (35.8% of
non-reactive vs 16.7% of reactive chains flagged), two-sided alpha 0.05, using
the geometric mean of the two group sizes as the equal-n approximation:

| comparison | n | power |
|---|---|---|
| Scheper, §14 | 67 vs 6 | **0.108** |
| Caushi, rows | 85 vs 72 | **0.783** |
| Caushi, unique sequences | 79 vs 72 | **0.768** |

At 80% power the set can detect a gap of about 19.5 points or more. So the
arithmetic obstacle recorded in §14 is removed. **That is all it is.** The
limitations below are not resolved by sample size.

### 23.6 What a result on this set would and would not mean

* **The negative class is virus-specific, not "bystander in general."** A
  significant result would speak to virus-specific bystanders only. It would
  say nothing about bystanders of unknown specificity, which is a large part of
  what a user's candidate list contains.
* **Confound, stated plainly: influenza-specific TCRs are known to be shared
  across individuals.** A high flag rate on them is therefore partly expected
  from publicness alone. That is the product's own asserted mechanism rather
  than an artefact, but it means such a test measures whether the screen
  separates virus-specific from neoantigen-specific chains — not whether
  publicness is causally related to reactivity. Any write-up must say so.
* **One tumour type.** All 8 patients have lung cancer; the Scheper set was
  ovarian and colorectal. Neither is a sample of anything wider.
* **No acceptance criterion has been registered.** §13 pre-registered the
  *flag definition* (junction-only match, union K >= 10). It never registered
  what would count as establishing specificity, and the original criterion was
  abandoned as underpowered. Deciding that after seeing the numbers is the
  failure this project has already made twice (§21): the wrong Fisher p, and
  the identity argument that silently measured one quantity twice.
* Per MEMO revision 0.6 item 1, a successful specificity result **alone** would
  still not leave developer preview: the coverage floor (§20, 47.90%, not met)
  is a separate and additional requirement.

### 23.7 Status

Unblocked, not resolved. The data are retrieved and reproducible; the
measurement is not registered and has not been run. Meng et al. 2023 remains
unchecked and would add 52 experimentally validated non-reactive clones if its
supplements prove reachable.

The limits in §23.6 are **binding, not advisory**: they were written into the
contract as `MEMO.md` revision 0.7 (§0f) before any measurement existed,
specifically so that they cannot later read as discounting a result. In
particular §0f item 1 clarifies that revision 0.6 item 1(b) requires
specificity against a *named* negative class, so a result here could establish
at most that the flag separates virus-specific from neoantigen-specific chains,
and the ban on the word "bystander" in user-facing text survives it.

## 24. Locked Caushi check and independent coverage replay (2026-12-10)

Before lookup, the local protocol fixed junction-only identity, the observed
flag threshold, handling of duplicate junctions, and the exact one-sided
comparison conditional on patient. The rule required a positive conditional
effect and p < 0.05.

The protocol file itself was not retained in the repository, and the SHA-256
this section originally cited for it was 63 hex characters, so it could not
have identified any file. Both the digest and the file are gone; the citation
has therefore been removed rather than corrected. What the protocol fixed is
restated above from this section's own text.

The flag threshold is **K >= 10**, the union detection count pre-registered in
section 13. An earlier wording here read "at least 10 eligible DeWitt donors",
which names `n_eligible` — the denominator, not the count. The two readings are
not interchangeable: on this query set K >= 10 flags 54 of 151 chains and
`n_eligible >= 10` flags 75 of 151. The section 13 reading governs and is the
one every figure below uses.

* Of 151 distinct assay-labelled junctions in the Caushi lung cancer set,
  31/79 viraFEST-confirmed viral chains and 23/72 MANAFEST-confirmed
  neoantigen chains were flagged. The corresponding descriptive **exact
  binomial (Clopper-Pearson)** intervals are 28.44–50.87% and 21.44–43.99%.
  An earlier wording here called these Wilson intervals; they are not. The
  Wilson intervals for the same counts are 29.21–50.27% and 22.33–43.39%.
* Three distinct junctions occurred in more than one patient. The locked
  tie rule assigned those sequences before lookup. Four of eight patients
  contributed a conditional comparison. The viral flagged count was
  1.9493 below its conditional null expectation (one-sided exact p = 0.8667).
  The contrast did not meet the support rule in this sample.
* The separate Scheper replay returned 57/119 (47.90%; 95% exact interval
  38.66–57.25%) at junction-only identity and 43/119 (36.13%) at junction
  plus V-family identity. The point estimate did not reach the locked 50%
  coverage floor. The interval includes 50%.

The developer preview remains in force. This evaluation concerns one named
comparison in a lung cancer sample. Chain publicness is a possible confounder
and the outcome does not adjudicate a broader specificity claim. A new
evaluation needs an independent labelled cohort, a named comparison, and
criteria locked before lookup.

### 24.1 Reproduction, and what it does and does not establish (2026-12-11)

As first written, this section reported figures that no committed code could
regenerate: there was no measurement script, where every other measurement in
this document has one. `tools/measure_specificity.R` now exists and states its
protocol in the file. Re-running it reproduced every figure above exactly:
31/79 and 23/72, the two intervals, four of eight informative strata, the
conditional deficit of 1.9493 and the one-sided p of 0.8667.

The conditional figures agreeing is informative rather than incidental. The
original tie rule for the three cross-patient junctions was not recorded, so
the script states its own: assign each to the first patient id in sort order.
Reversing it gives a deficit of 1.4926, so the rule does change the result —
and the stated rule nevertheless reproduced the original number.

Two limits on what this reproduction settles.

1. **It corroborates the computation, not the locking.** The protocol file is
   gone, so "fixed before lookup" cannot be checked by anyone, including the
   author. And `tools/measure_specificity.R` is not a substitute: it was
   written on 2026-12-11 by an author who had already seen the figures it
   recomputes, which is the defect section 0f item 3 names when it says a
   criterion chosen after the number is not a criterion. Neither the original
   nor the reconstruction is a clean pre-registration of this comparison.
2. **MEMO revision 0.6 item 1(b) is therefore still unmet**, and nothing here
   moves it. Satisfying it needs a fresh measurement on an independent
   labelled cohort with criteria registered before any lookup. The outcome
   recorded above — no support, with the effect not even in the hypothesised
   direction — is a failure to support and not evidence that the flag is
   uninformative: four informative strata and one tumour type cannot carry
   either conclusion.

Reproduced under R 4.5.3 in the conda environment `TCRprior`, whose
specification is committed as `environment.yml`. Incidentally, coverage on
these 151 chains was 75/151 = 49.67%, a third independent set below the 50%
floor of revision 0.6 item 2; it is not a registered coverage measurement and
does not replace one.
