# TCRprior

**Developer preview.** Screens candidate TCR chains against a donor-level
healthy-population reference. For a chain the reference contains, it reports
how many reference donors the exact chain was detected in, with the denominator
and an exact binomial interval.

**It answers a minority of candidate chains.** On 119 tumour-infiltrating
TCRbeta chains independent of the reference's construction, 47.9% got a
frequency (95% CI 38.7-57.3%); the other 52.1% came back `not_in_index` with
`n_detected = NA`. At junction + V-family identity it was 36.1%. So
`not_in_index` is the **default response, not an edge case**, and the only
cleared reference is a filtered index that can never yield a valid zero
(`docs/feasibility.md` §20). Plan on using this to act on hits, not to clear
candidates.

A hit is an observation you can act on. Absence from a filtered reference index
is reported as unknown, never as zero. The package draws no conclusion about
antigen specificity, bystander status or safety, and computes no score.

## Input: two columns

```csv
junction_aa,chain
CASSLGQETQYF,TRB
CAVRDSNYQLIW,TRA
```

`junction_aa` is the anchor-inclusive AIRR junction. Optional columns:
`query_id`, `receptor_id`, `v_gene`, `j_gene`, `hla`, `target_peptide`,
`sample_id`, `label`.

## Run it offline, now

```r
# install from a local checkout
# install.packages(".", repos = NULL, type = "source")
library(TCRprior)

ref <- load_reference(demo_reference())   # synthetic, labelled as such
x   <- read_tcr(demo_candidates_path())
res <- assess_tcr(x, ref, cohorts = "syn_complete")

summary(res)
strata_table(res)        # HLA carrier / non-carrier, donor groups
plot(res, type = "prevalence")
write_results(res, "tcrprior_results")
close_reference(ref)
```

Everything above runs with no network access. The demo reference is synthetic:
every sequence and donor in it is invented, every cohort is flagged
`is_synthetic`, and the exported `README.txt` says so in capitals.

## Reading the output

| status | meaning |
|---|---|
| `observed` | detected in `n_detected` of `n_eligible` donors |
| `zero_observed` | not detected in an index proven complete for this scope; `n_detected` is 0 |
| `not_in_index` | absent from a **filtered** index, which conflates zero donors with fewer than the selection threshold; `n_detected` is `NA` |
| `unsupported_chain` | the cohort does not index this chain |
| `unsupported_identity` | the cohort cannot answer at the identity level requested |
| `no_eligible_donors` | the stratum has no eligible donors |

**0 and NA are never interchangeable.** A 0 means the reference looked and found
nothing. An NA means the reference cannot answer.

Donors whose status is unknown — untyped at an HLA locus, for instance — are
excluded from that stratum's denominator and counted in `n_excluded`. They are
never counted as negative.

## Curated antigen evidence (experimental)

A second, independent lookup: does any curated record report this exact chain
with an antigen? It is reported alongside the population frequency and never
mixed with it.

```r
cu  <- load_curated(demo_curated())     # synthetic, labelled as such
res <- curated_evidence(read_tcr(demo_candidates_path()), cu, invalid = "drop")
res$summary[, c("junction_aa", "curated_status", "n_records", "flags")]
res$records                              # every matching record, unresolved
close_curated(cu)
```

**A record is not a specificity.** The output states the record that exists —
source organism, source molecule, epitope, MHC, V call, and whether the
V-family agrees — and never that the candidate recognises that epitope. The
measurement behind this is in `docs/feasibility.md` §16.3: on 67 independently
labelled chains, three of the eight hits had SARS-CoV-2 as their only
non-tumour evidence although the samples predate SARS-CoV-2, half the hits
carried mutually exclusive annotations, and one chain matched 21 records across
4 source organisms. Conflicts are shown, never resolved: `Assay / Type` is
uniform across the whole IEDB export, so no evidence-quality ranking exists and
inventing one would be fabrication.

`no_curated_record` means the reference cannot answer. IEDB is 51% SARS-CoV-2,
17% EBV, 8.7% CMV and 5.5% human — a record of what has been studied, not of
what exists. It never means "no known specificity" or "tumour-specific".

Tumour and oncoviral records (`curated_tumour_antigen_record`) are a separate
category and are **not** a deprioritization signal: an HPV-specific receptor in
a cervical tumour is on-target. Whether such a hit should drive a positive
recommendation is out of scope for 0.1.

Build it from a local IEDB export with `data-raw/ingest_iedb.R`. Nothing is
bundled: IEDB names no licence, and NIAID "cannot provide comment or
unrestricted permission" because submitters may hold rights, so redistribution
and commercial use are recorded as **not cleared** and that limit travels into
every `provenance.json` (`docs/feasibility.md` §17). This is stricter than the
CC BY 4.0 population reference.

## Building your own reference

`build_reference()` takes ordinary data frames: `cohorts`, `donors`,
`observations`, and optionally `hla_calls` and `groups`. A cohort must declare
its `identity_level` (`junction`, `v_family` or `junction_vj`), its
`coverage_mode` (`complete_observed`, `filtered_index` or `aggregate_only`) and
its `selection_rule` in words. Those declarations are what let the query layer
refuse to turn absence into a zero. See `R/demo.R` for a worked example.

`observations` comes in either of two shapes:

- **long**: one row per donor and chain (`donor_id`, `junction_aa`, `chain`).
  Repeated rows for one donor collapse, so multiple samples cannot inflate K.
- **pre-aggregated**: one row per chain, with `donor_set`, a string of 0-based
  donor indices. A donor index repeated inside one set is rejected rather than
  collapsed, because it usually means two samples of one donor were never
  merged upstream.

For a source too large to hold in memory, build with `observations = NULL`,
append chunks with `append_observations()`, then call `finalize_reference()`,
which builds the query indexes and stamps the manifest checksum. A reference
is not fit to query until it has been finalized.

Strata (`groups`) are also a pair of donor sets per name: `positive`,
`negative`, and everything else unknown. Set `stratum_type = "hla"` to have a
stratum matched against a candidate's target allele. Use this rather than
`hla_calls` when the source gives carriers and confirmed non-carriers
directly — as the DeWitt archive's `HLA_features.txt` and `CMV_features.txt`
do — since then no assumption about typing coverage at the locus is needed and
the untyped remainder stays unknown.

`install_reference()` always errors: no reviewed reference artifact has been
published, and the function will not pretend to download one.

For the DeWitt et al. 2018 public-TCR reference (666 donors, CC BY 4.0,
Zenodo 1248193) see `data-raw/ingest_dewitt.R`, which builds it from the archive
on your own machine:

```sh
Rscript data-raw/ingest_dewitt.R <extracted_dir> <output_dir>
```

It streams the matrix, so memory is bounded by the chunk size rather than by
the 11 million rows, and it ingests the archive's 173 single-allele HLA
patterns and CMV serostatus as strata. It re-derives K from each donor list and
checks it against the count the file declares, then checks the stored values
against what it measured while parsing; any disagreement aborts the build. Pass
a row limit as a third argument for a smoke test — a truncated build labels
itself as not a valid reference.

That index is `filtered_index`: it retains only chains observed in at least two
donors, so it can never produce a valid zero.

**No cleared source for a valid zero exists.** `coverage_mode =
"complete_observed"` is implemented and tested, but the only identified real
source — the Emerson et al. 2017 repertoires on Adaptive's immuneACCESS — is
blocked on its terms, not merely undocumented. Those terms supply data "solely
for personal, research-only use", reserve all rights not expressly granted, and
prohibit access "by any means other than through the interfaces that we make
available"; a published dataset is owned by its submitter rather than licensed
to users. So no index derived from it may be shipped or published here, and no
script in this repository downloads from it (`docs/feasibility.md` §19). Until
that changes, `not_in_index` with `n_detected = NA` is the only honest answer
this package can give for a chain it does not find.

## Status

Four states, one row per capability. **Every row names the section of
`docs/feasibility.md` that justifies it**: a status may not be changed without
changing its evidence. `blocked` means an identified external obstacle, not
unfinished work.

| Capability | Status | Evidence |
|---|---|---|
| Donor detection frequency `K/N` with an exact binomial interval, junction identity | complete | §15 |
| V-family identity queries (`identity = "v_family"`) | complete | §20.3 |
| `0` vs `NA` discipline: a filtered index never emits a zero | complete | §9, tests |
| HLA and CMV strata as explicit positive/negative donor sets | complete | §15 |
| Streaming build of an 11M-row reference with build-aborting invariants | complete | §15 |
| Curated antigen evidence from a local IEDB export | **experimental** | §16, §18 |
| Valid zeros (`coverage_mode = "complete_observed"`) | **blocked** — implemented and tested, but no cleared data source exists; the immuneACCESS terms grant personal research-only use and reserve all other rights | §19 |
| `install_reference()` / a published reference artifact | **blocked** — same rights obstacle; the function errors by design | §19 |
| Specificity of the flag for non-tumour-reactive receptors | **blocked, but no longer for want of data** — Fisher p = 0.657 at power 0.108 on 67 vs 6 chains was uninformative, not negative, and 82 reactive chains per group are needed. An adequate non-circular set has since been retrieved: Caushi et al. 2021 supplies 72 assay-confirmed tumour-reactive and 85 assay-confirmed virus-specific CDR3β chains, giving power 0.78. A measurement **has** since been run on that set and found **no support**: stratified by patient, the viral flagged count fell 1.9493 below its conditional null expectation (one-sided exact p = 0.8667), so the effect was not even in the hypothesised direction. It reproduces exactly via `tools/measure_specificity.R`, but it is **not** a clean pre-registration — the original protocol file was not retained and the script postdates the figures it recomputes — so it does not discharge the requirement. Four informative strata and one tumour type cannot support the converse either. The negative class is virus-specific rather than bystanders in general, and influenza-specific receptors are known to be shared between people, which confounds the reading | §12–§14, §23, §24 |
| Coverage adequacy on independent input | **measured, floor not met** — 47.90% against a 50% floor fixed before the run | §20 |
| Comparison against existing tools | **partly done** — both registries searched (25,921 CRAN + 2,540 Bioconductor packages); three near neighbours read. `immunarch` already computes per-stratum publicness and annotates against external databases, so the earlier novelty claim was withdrawn; 26 further candidates were judged only by title, and Python tools are outside both registries | §22 |
| User task validation with intended researchers | deferred — not started | §8 item 6 |
| Prioritize-direction output for tumour-antigen hits | deferred — out of scope for 0.1 by decision, not by obstacle | MEMO rev 0.4 item 5 |
| Coverage on scV(D)J input | deferred — not tested; the independent measurement used bulk TCRbeta | §20 |

Every figure in this README and in `docs/feasibility.md` that can be
recomputed from the local artifacts is checked against them by
`Rscript tools/audit_claims.R`: 54 claims, 0 disagreements. It reports what it
cannot reach — wall-clock timings, remote archive sizes, and quoted licence
text (§21).

**Reproducing it.** No data is redistributed here; you fetch each source
yourself and rebuild with `data-raw/` and `tools/`. `tools/input_hashes.tsv`
records the SHA-256 of every input file and of the intermediate files built
from them. `Rscript tools/verify_reproduction.R` first checks that your files
are those bytes — so a later disagreement can be attributed to code rather than
to a different data snapshot — and only then runs the audit. After fetching and
before building, `--inputs-only` confirms you hold the same sources. The two
SQLite stores embed their build time, so their hashes are reported but are not
a pass/fail criterion; the audited claims are. Open the stores from a local
disk: SQLite can fail on some network or virtual-machine mounts.

**Leaving developer preview requires both** the coverage floor to be met on an
independent set **and** specificity to be established. Neither alone suffices,
and no coverage figure can discharge the second (MEMO rev 0.6).

### Measured numbers

Quantities rather than statuses, all reproducible from `docs/feasibility.md`:

- the DeWitt index holds 11,053,785 chains over 666 donors, K from 2 to 640,
  and 50.69% of its rows sit at K = 2
- what is distinct here is **not** the statistic: `immunarch::annotate_public()`
  already reports publicness incidence with per-stratum variants. What this
  package adds is a shipped external donor panel whose denominator and
  eligibility rules travel with the answer, a declared `coverage_mode` that
  refuses to turn absence into a zero, and a curated leg that reports every
  conflicting record instead of joining one label (§22)
- coverage of the most favourable public query set: 45.14% at junction identity,
  34.31% at junction + V-family. The 45.14% was measured twice, by a standalone
  Python script and by this package's own query path, and agrees to the digit
- coverage of an independent set of 119 TIL-derived chains (Scheper et al. 2019,
  independent of both the reference and IEDB): 47.9% (95% CI 38.7-57.3%) at
  junction identity, 36.1% at junction + V-family. The interval straddles the
  50% floor, so n = 119 settles nothing beyond these chains
- of those 57 covered chains, 5 sit at K = 2 and 42 at K >= 10 (median K = 30),
  so the chains this reference can answer for are mostly strongly public
- on 67 experimentally non-tumour-reactive chains from the same study, the
  K >= 10 flag fired on 36%; on the 6 reactive chains, on 17%. Fisher two-sided
  p = 0.657 at power 0.108 — uninformative, not negative; 82 chains per group
  would be needed to detect that gap (`tools/specificity_power.R`)
- on the larger Caushi et al. 2021 set (151 distinct assay-labelled chains,
  lung cancer), the K >= 10 flag fired on 31 of 79 virus-specific chains
  (39.24%, exact 95% CI 28.44-50.87%) and 23 of 72 neoantigen-specific chains
  (31.94%, 21.44-43.99%). Stratified by patient, which is the comparison that
  counts because flag rate and label mix both vary by patient, the viral count
  fell 1.9493 below its conditional null expectation, one-sided exact
  p = 0.8667, on four informative strata of eight patients
  (`tools/measure_specificity.R`)
- coverage on those same 151 chains was 75/151 = 49.67%, a third independent
  set below the 50% floor; it is not a registered coverage measurement
- the reference builds in 840 s and answers 3,272 candidates in 45 s on a
  laptop; peak build memory is set by the chunk size, not by the 11M rows

No output or document here says "bystander", and none will until the
specificity row above stops saying `blocked`.

Research use only. Commonness is not proof of irrelevance, and rarity is not
proof of specificity.

## Citation

Kumakura D. *TCRprior 0.1.0* (2026). Zenodo.
<https://doi.org/10.5281/zenodo.25116523> (this version);
<https://doi.org/10.5281/zenodo.25116522> (all versions).
