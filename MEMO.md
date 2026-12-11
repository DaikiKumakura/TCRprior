# TCRprior — Claude Code implementation specification

Version: draft 0.7 / 2026-12-05. Package name is provisional. M1 is implemented; this document remains the contract, and the package is a developer preview, not a validated scientific method. Read the whole document before editing. User-facing documentation and source code should be in English. Development reports may be in Japanese.

## 0a. Revision 0.2 — binding changes from the M0 feasibility measurement

Draft 0.1 was written before any reference artifact was inspected. The M0 audit has
since been executed and its evidence is in `docs/feasibility.md`; several of 0.1's
requirements turned out to demand outputs the available data cannot produce. The
following changes are binding and override any contradicting text later in this
document.

1. **No valid zeros from a filtered index.** The DeWitt/Zenodo reference (the only
   population source cleared for use; CC BY 4.0) retains only chains observed in
   **at least two of 666 donors** — 11,053,785 of 80 million. A query absent from it
   may have been seen in zero donors or in exactly one, so `zero_observed` is
   unobtainable and `K = 1` is unrepresentable. Absence maps to `not_in_index` with
   K, p and CI all NA. `zero_observed` stays in the status vocabulary for a future
   `complete_observed` source but is **removed from the P0 deliverables**.
2. **A third identity level exists.** The reference keys clonotypes by CDR3 amino
   acid sequence plus V-gene **family** (`TRBV6-4*01` reduced to `TRBV06`). Add
   `v_family` to `identity_level`; never coerce it to `junction` or `junction_vj`.
3. **Product reframed as a deprioritization screen.** See the replaced §1. A hit is
   an actionable flag; a miss asserts nothing. This makes the index's selection bias
   align with the purpose rather than defeat it.
4. **Installer must sanitize archive member names.** 386 of 402 members of
   `pubtcrs_data_v1.tgz` contain `:` (HLA allele names) and cannot be written on
   Windows; `tarfile`/`untar` fails with an invalid-argument error.
5. **0.1 is a developer preview**, not a release, until an unbiased coverage estimate
   exists or a complete-observed source is cleared. **Amended by revision 0.6:
   this wording is gameable and is superseded — see §0e.** Measured coverage of the most
   favourable public query set was 45.14% (junction-only) and 34.31%
   (junction + V-family).
6. **No bystander claim.** The flag's specificity for non-tumour-reactive receptors
   is **not** established (`docs/feasibility.md` §14: Fisher p = 0.657 on 67 vs 6
   experimentally labelled chains). User-facing text and output columns state
   "detected in K of N healthy donors" and never "bystander". **This item is
   not lifted by a result on the Caushi set** — see §0f item 1, which is the
   binding scope limit on any specificity measurement.

## 0b. Revision 0.3 — binding changes from the M1 implementation

M1 was implemented and the real DeWitt reference was built from the archive. The
following corrects or extends revision 0.2 and overrides contradicting text later.

1. **HLA and group stratification are feasible on the real reference, and
   exactly.** Revision 0.2 left this open. `HLA_features.txt` (173 single-allele
   patterns) and `CMV_features.txt` give, per feature, explicit **carrier and
   confirmed non-carrier** donor-index sets; the remainder are genuinely untyped.
   Typing coverage is 472–641 of 666 donors (median 630), so the untyped
   remainder is real and must be excluded from the denominator, never counted as
   negative. Strata are therefore specified as a pair of donor sets per name
   (`positive` / `negative` / everything else unknown), not as donor-level allele
   calls, because per-allele coverage differs and a per-locus coverage assumption
   would corrupt the denominators.
2. **Observations have two accepted shapes, and the pre-aggregated one is
   primary for real data.** `donor_set`, a string of 0-based donor indices, is
   the archive's own representation. A donor index repeated inside one set is
   **rejected**, not collapsed: in the long form repeated rows legitimately mean
   two samples of one donor and must collapse, but in the pre-aggregated form a
   repeat means an upstream merge failure, and collapsing it would leave
   `n_detected` overstating the number of donors.
3. **Large references must be built by streaming.** Holding 11,053,785 rows in
   memory and then copying them for insertion exceeds a typical laptop. The
   required path is `build_reference(observations = NULL)` →
   `append_observations()` per chunk → `finalize_reference()`, which creates the
   query indexes after the rows are in and stamps the manifest. A reference is
   not fit to query until finalized.
4. **`sqlite_sha256` is not a reproducible build identifier.** It describes the
   file as it stands, which is what detects corruption or tampering. `ANALYZE`
   rewrites SQLite's statistics pages, so re-finalizing may change it, and two
   independent builds of the same reference are not expected to agree. Do not
   compare it across machines or treat a difference as evidence of a data
   difference.
5. **Refinement of revision 0.2 item 4.** The `:`-in-member-name problem is real
   but confined to the companion clustering directory; the four files the ingest
   actually reads (`pubtcrs_matrix.txt`, `pubtcrs_info.tsv`,
   `HLA_features.txt`, `CMV_features.txt`) are top-level and extract on Windows
   unchanged. Sanitization remains required for a full extraction, not for the
   build path.
6. **Donor identity.** The archive ships no subject-identifier list. Its README
   states the mapping: indices 0–665 are the Adaptive `*.tsv` files of Emerson
   et al. sorted numerically. Those filenames are not in the archive, so donors
   are named by index. The index is the only identifier the dataset provides;
   do not invent donor ids that imply more.

## 0c. Revision 0.4 — binding output contract for curated antigen evidence

The curated-evidence leg passed its pre-registered gate (`docs/feasibility.md`
§16: 8 of 67 independently labelled non-reactive chains, 11.94%) and its rights
audit (§17). The same measurement produced three findings that constrain what
the output may say. These clauses are binding and override contradicting text
later in this document.

1. **A curated hit reports a record, never a specificity.** The output states
   the record that exists — source organism, source molecule, epitope, MHC
   restriction, V call, IEDB receptor id — and never that the candidate
   receptor recognises that epitope. No column, flag or label may read as an
   antigen assignment. The evidence justifies showing the record and does not
   justify assigning a specificity.

   The measurement establishes this rather than merely asserting it. Three of
   the eight hits have **SARS-CoV-2 as their only non-tumour evidence**, yet
   the Scheper et al. samples predate SARS-CoV-2, so those annotations cannot
   be the receptor's specificity. And `CASSSLNTEAFF` matches five mutually
   exclusive epitopes (EBV BZLF1, EBV BRLF1, three coronavirus replicase
   epitopes) plus a human orexin record; one receptor is not specific to all
   of them.

2. **Match granularity is part of the result, not a footnote.** Every hit
   carries the level at which it matched and whether the V-family agrees. Only
   5 of the 8 hits were V-family concordant, and `CASSYHYEQYF` (11 residues,
   high generation probability) matched a `TRBV28` record while the query
   carried `TRBV6-5`. A discordant hit is reported with
   `curated_v_family_discordant`, not silently equated with a concordant one.

3. **Conflicting annotations are shown, never resolved.** When a chain matches
   records of two or more mutually exclusive source organisms, all are
   reported and the row is flagged `curated_annotation_conflicting`. The
   package must not pick a most-frequent, most-recent or best-supported
   annotation: `Assay / Type` is uniformly `T cell` across all 305,628
   records, so no evidence-quality ranking is available, and inventing one
   would be a fabricated ordering.

4. **Absence of a curated record is non-informative, exactly as in the
   population leg.** IEDB's composition is 51% SARS-CoV-2, 17% EBV, 8.7% CMV,
   6.9% influenza A and 5.5% human; it is a record of what has been studied,
   not of what exists. `no_curated_record` therefore means the reference
   cannot answer, and must never be rendered as "no known specificity", "not a
   bystander" or "tumour-specific". The 0-versus-NA rule of revision 0.2
   item 1 applies unchanged.

5. **Tumour and oncoviral antigens are a separate category and are not a
   deprioritization signal.** A human self/tumour antigen record, or an
   oncoviral one (HPV, MCPyV, HTLV), is flagged
   `curated_tumour_antigen_record` and kept distinct from
   `curated_antigen_record`. An HPV-specific receptor in a cervical tumour is
   on-target. Whether a tumour-antigen hit should drive a positive
   recommendation is **out of scope for 0.1**: the product is a hit-only
   deprioritization screen (revision 0.2 item 3) and adding a prioritize
   direction is a separate product decision requiring its own evidence.

6. **Curated evidence may never be used to validate the population flag.**
   Using an IEDB match as a bystander label is the circularity that
   disqualified two datasets in `docs/feasibility.md` §12. The two legs are
   reported side by side and are never used to score or confirm each other.

7. **Experimental status.** The leg ships as experimental. Promotion to a core
   feature requires a larger independent labelled set; n = 67 cannot
   distinguish a useful rate from a marginal one (2/67 has a 95% CI of roughly
   0.4–10.4%). The status table must say `experimental`, and user-facing text
   must not present it as validated.

8. **Rights: local build only, and the constraint travels with the result.**
   IEDB and CEDAR name no licence, and NIAID "cannot provide comment or
   unrestricted permission" because submitters may hold rights
   (`docs/feasibility.md` §17). No IEDB-derived data is bundled, committed or
   published. The user downloads and builds locally via `data-raw/`, as with
   DeWitt. The source record carries `redistribution = "not cleared"` and
   `commercial_use = "not cleared"` so the limit reaches every
   `provenance.json`. This is stricter than the CC BY 4.0 population
   reference, and documentation must not flatten the difference.

## 0. Instructions to Claude Code

Act as a senior R/Bioconductor developer, statistical geneticist and immunoinformatics researcher. Build a small, usable, reproducible R package, not a speculative platform. Inspect the current repository first; preserve unrelated work. Do not merely generate a skeleton, mock a download, or leave the main functionality as TODO. Implement, execute tests, inspect actual data when permitted, document failures, and iterate. Never claim that data were downloaded or benchmarked unless they actually were. Never fabricate accessions, file names, licenses, citations, performance results, or example biological results. All synthetic fixtures must be visibly labeled synthetic. Do not transmit user TCR sequences, clinical metadata or query results to any remote service. Do not publish, push, install system-wide dependencies, accept restricted data licenses or initiate large downloads without the user's authorization. Use local files and public metadata for initial development. Do not require a proprietary API key, Python, Java, GPU, Docker or Shiny for the main workflow.

Start with `docs/feasibility.md`: identify reference data actually available and legal to use; inspect actual schemas and match semantics; compare existing tools; record evidence URLs, access date, snapshot version, file sizes, checksum and outstanding blockers. Then build the local/custom reference path end-to-end. Only promote external adapters that pass their real-data validation gates. Implement no unsupported feature as though it works. Keep a status table of complete / experimental / blocked / deferred. **It lives in README.md under "Status", and only there** (2026-12-04): the states are what a prospective user needs before trusting the tool, and a second copy would drift out of step with the first. Every row must name the `docs/feasibility.md` section that justifies it, so a status cannot be changed without changing its evidence. `blocked` is reserved for an identified external obstacle; unfinished work is `deferred`. If a critical source cannot be used, deliver the working local reference engine and explain what is missing, but do not market it as a validated ready-to-use reference atlas. Use small commits if the user permits Git changes; no remote pushes without explicit approval.

## 0d. Revision 0.5 — binding change from the immuneACCESS rights audit

1. **Valid zeros are blocked on terms, not on availability, and the block is
   binding until written permission exists.** The immuneACCESS Platform Terms
   of Use were read in full (`docs/feasibility.md` §19, retrieved 2026-12-04;
   the earlier "unknown" was a retrieval failure, not an absence of terms).
   Data are "supplied to you solely for personal, research-only use", rights
   not expressly granted are reserved, a published dataset is owned by its
   submitter rather than licensed to users, and accessing the Platform "by any
   means other than through the interfaces that we make available" is
   prohibited. Consequently: no derived index built from immuneACCESS may be
   shipped, bundled, committed or published by this project; no script in this
   repository may download from immuneACCESS; and revision 0.2 item 1, which
   removed `complete_observed` from P0, now rests on the terms themselves. Do
   not reopen the Emerson route on the belief that the terms are merely
   unread. Whether a hand-retrieved local build is within "personal,
   research-only use" is the user's and their institution's judgement, not a
   determination this project may make on their behalf. `install_reference()`
   keeps erroring, and `not_in_index` with `n_detected = NA` remains the only
   honest answer the shipped package can give for an unobserved chain.

## 0e. Revision 0.6 — binding change from the independent coverage measurement

1. **Revision 0.2 item 5 is superseded.** "Until an unbiased coverage estimate
   exists" is satisfied by any number, including a catastrophic one, so as
   written it gates nothing. Leaving developer preview now requires **both**
   of the following, and neither alone suffices: (a) the coverage floor is met
   on a candidate set independent of the reference's construction and of the
   curated databases, and (b) the flag's specificity is established on an
   adequately powered, non-circular labelled set. Coverage is necessary and not
   sufficient: a reference could answer for every chain and the flag still mean
   nothing. No coverage figure may ever discharge (b).

2. **The coverage floor is a disqualifying floor, never a promotion
   threshold, and it is grounded in claims accuracy rather than utility.** A
   utility floor is indefensible here because running the query costs nothing,
   so even low coverage adds information; what breaks below half is the
   advertised description, not the arithmetic. The floor stands at 50% of
   candidate rows receiving a non-NA frequency.

3. **The floor was measured and not met: 47.90% (95% CI 38.66–57.25%) on 119
   independent TIL-derived chains** (`docs/feasibility.md` §20). The
   pre-registered consequence is now in force and may not be quietly reversed:
   user-facing text states that the package answers a minority of candidate
   chains, and presents `not_in_index` as the default response rather than an
   edge case. The interval straddles the floor, so a later measurement on a
   larger or broader set may move the figure either way; such a measurement
   must be pre-registered before it is run, and a figure above 50% still only
   satisfies (a).

4. **Do not infer the matching identity level from the presence of a column.**
   `assess_tcr(identity = )` stays an explicit argument defaulting to
   `"junction"`; supplying `v_gene` must never silently switch the query to
   V-family level (§287). The first version of `tools/measure_coverage.R`
   omitted the argument and measured the primary quantity twice, reporting two
   identical figures as two measures. Any script measuring at a non-default
   identity must pass it explicitly and must flag an exact agreement between
   two measures as a suspected defect rather than a coincidence.

## 0f. Revision 0.7 — binding limits on what a specificity result may claim

Written **before any specificity measurement exists**, and for that reason.
`docs/feasibility.md` §23 records that the data obstacle in revision 0.6 item
1(b) has been removed: Caushi et al. 2021 supplies 72 assay-confirmed
tumour-reactive and 85 assay-confirmed virus-specific CDR3β chains, giving
power 0.78 where the Scheper set gave 0.108. Nothing has been measured. The
limits below are fixed now because after a significant number exists, adding
them would read as discounting the result rather than as stating its scope —
the same reason revision 0.6 item 3 forbids quietly reversing the coverage
consequence.

**Update 2026-12-11, and the sentence above is left standing deliberately.**
"Nothing has been measured" was true when this revision was written, which is
what makes the limits below pre-dated rather than retrofitted; rewriting it
would destroy that evidence. A measurement has since been run and is recorded
in `docs/feasibility.md` §24, with its reproduction and scope in §24.1. It
found **no support**: the conditional effect was not in the hypothesised
direction (deficit 1.9493, one-sided p = 0.8667). It is reproducible via
`tools/measure_specificity.R` but is not a clean pre-registration of this
comparison, because the original protocol file was not retained and the script
was written after its figures were known. Item 3 below therefore still binds
any future specificity measurement, and revision 0.6 item 1(b) is still unmet.

1. **Revision 0.6 item 1(b) requires specificity against a *named* negative
   class, not "bystanders" in general.** As written, 1(b) asks only for "an
   adequately powered, non-circular labelled set", and the Caushi set satisfies
   that phrase literally — which is the same gameable-wording defect that
   revision 0.6 item 1 was created to fix on the coverage side. Clarified: a
   result on the Caushi set can establish at most that **the flag separates
   virus-specific chains from neoantigen-specific chains**. The negative class
   there is virus-specific by assay, not "not tumour-reactive for any reason",
   and a user's candidate list is largely bystanders of unknown specificity.
   Any statement of the form "the flag identifies bystanders" remains
   unsupported by such a result, and **revision 0.2 item 6 is not lifted by
   it**: user-facing text and output columns keep saying "detected in K of N
   healthy donors" and never "bystander".

2. **The publicness confound must be reported with any result, not only in
   the feasibility document.** Influenza-specific receptors are known to be
   shared between individuals. A high flag rate on them is therefore partly
   expected from publicness alone. That is this product's own asserted
   mechanism rather than an artefact, so the result is still worth having — but
   it means the measurement cannot distinguish "the screen detects
   non-reactivity" from "the screen detects public chains, and virus-specific
   chains happen to be public". Wherever the result is stated, that limit is
   stated with it.

3. **The measurement is pre-registered before it is run.** Revision 0.6 item 3
   already requires this of any later coverage measurement; it binds here
   equally and for the stronger reason that no acceptance criterion for
   specificity has ever been registered. Section 13 pre-registered the flag
   *definition* (junction-only match, union K ≥ 10) and nothing about what
   would count as success; the original criterion was abandoned as underpowered.
   The registration must fix, before any number is seen: the hypothesis
   direction, the test, the denominator (157 rows or 151 unique sequences —
   they differ because six sequences appear twice, both times under a viral
   annotation), and what result would count as failure. A criterion chosen
   after the number is not a criterion.

4. **Also binding: one tumour type.** All 8 Caushi patients have lung cancer,
   where the Scheper set was ovarian and colorectal. Neither set is a sample of
   anything wider, and §14's tumour-type confound is not resolved by the larger
   n.

5. **Do not re-search the sources already excluded.** `docs/feasibility.md`
   §23.2 records, with evidence, that Pétremand et al. 2025 is the same paper
   as TRTpred and carries no CDR3; that Oliveira et al. 2021 has zero CDR3 in
   all eleven supplementary sheets; that Lowery et al. 2022 is blocked at the
   publisher; and that Hanada et al. 2022 and TRACE's own 15,951 negatives are
   VDJdb-matched and therefore circular for a lookup-based flag. Meng et al.
   2023 is the only unchecked candidate.

## 1. Product definition and non-goals

**TCRprior: Deprioritization screening of T-cell receptor candidates against a healthy-donor population reference.**

Primary user: a translational immuno-oncology scientist who has produced single-cell V(D)J or bulk TCRβ data from patient tumors, has ranked 10–200 expanded clonotypes, and must choose **5–20** to synthesize and test functionally. Each test costs weeks and reagents; they cannot test all. They already work in R. They do not own a large multi-omic reference cohort.

The decision they are making is **which candidates to drop before spending money**. Published evidence that this is the real bottleneck: bystander TILs are 20–80% of the infiltrate and are often specific for CMV, EBV or influenza (Simoni et al., Nature 2018, doi 10.1038/s41586-018-0130-2); clonal expansion and expression signatures do not reliably separate reactive from non-reactive; and predicTCR (Nat Biotechnol 2024, doi 10.1038/s41587-024-02161-y) reports that cost pushes labs to test only clonotypes already presumed reactive, and that more clonotypes were predicted reactive than could be manufactured.

The key question is therefore: *How often is this exact chain detected in a defined healthy-donor reference, with what denominator and uncertainty, and is its detection associated with a target HLA allele or with CMV serostatus?*

**The output asymmetry is the design.** A hit is an actionable flag — "this candidate is detected in K of N healthy donors" — which the user can act on by deprioritizing or by demanding more evidence. A miss asserts nothing: the user proceeds as planned. Because the reference index is censored at K ≥ 2, the chains it omits are exactly the private ones that would never be flagged, so the selection bias aligns with the purpose. The package draws no conclusion about bystander status, tumor specificity or safety; it reports observations and their denominators, and the user reasons from them.

A database cross-search alone is insufficient. Differentiation is the combination of (1) explicit single-chain versus paired receptor evidence and evidence conflicts; (2) reproducible donor-level detection frequencies with denominators and coverage-aware missingness; (3) a user-defined HLA/target context, HLA-stratified reference observations when supported; (4) an auditable, assay-oriented evidence report, offline after reference installation. A second genuinely useful route is to compare detection rates in two explicitly defined donor groups within a compatible reference cohort. It must not imply that blood-versus-tumor differences prove tumor specificity.

Out of scope for 0.1: de novo binding prediction, cancer specificity probability, therapeutic efficacy or safety prediction, clinical decision support, automatic αβ pairing inference, HLA genotype prediction, whole repertoire diversity, raw FASTQ assembly, machine learning, pan-cancer multiomics discovery, sequence-similarity transfer of specificity, arbitrary weighted scores, UI dashboards, cloud backend. The original Jackson et al. study is inspiration, not a dataset we possess or a method we reproduce. Do not use the phrase “cancer-specific TCR discovery” to advertise this package.

Research use only. Shared chain, observed frequency, HLA association, antigen binding and functional recognition are different propositions; neither commonness nor rarity proves cancer specificity or lack thereof. Do not infer bystander status or off-target safety from database results.

## 2. User experience: mandatory minimal workflow

The default input is an ordinary CSV or data.frame. One row = one observed candidate chain, not one donor or antigen. The two required fields are `junction_aa` and `chain`.

```csv
junction_aa,chain
CASSLGQETQYF,TRB
CASSIRSSYEQYF,TRB
CAVRDSNYQLIW,TRA
```

These are illustrative strings; no biological annotations are claimed. Design the default workflow to be:

```r
library(TCRprior)
# One-time installation, only when a reviewed reference is available:
ref <- install_reference("core", version = "<verified-release>")
x <- read.csv("tcr.csv", stringsAsFactors = FALSE)
res <- assess_tcr(x, reference = ref)
res$summary
plot(res)
write_results(res, "tcrprior_results")
```

`<verified-release>` is a placeholder to replace with an actual verified release ID in the published README. If a core artifact does not exist, don't expose an apparently functioning installer for it: error clearly, offer `demo_reference()` and `build_reference()`, and mark the release blocked. A fully offline first example using synthetic data must work immediately after installation. A user-supplied reference path must also work without downloads. `install_reference()` is explicit; `assess_tcr()` and plotting never fetch anything silently. A cached, pinned reference can be opened via `load_reference()`.

### 2.1 Candidate table contract

| column | required | type | meaning |
|---|---|---|---|
| junction_aa | yes | character | anchor-inclusive amino-acid V(D)J junction; AIRR junction_aa |
| chain | yes | character | TRA or TRB; accept documented aliases alpha/beta, TCRA/TCRB and normalize |
| query_id | no | character | unique row ID; auto-generate stable Q000001 etc. by input order |
| receptor_id | no | character | links exactly one TRA and one TRB in a known pair; use unique IDs across samples |
| v_gene | no | character | IMGT V call, e.g. TRBV7-9*01 |
| j_gene | no | character | IMGT J call |
| hla | no | character | one user-specified target HLA class I allele, not inferred genotype |
| target_peptide | no | character | user-specified peptide AA sequence; exact comparison only |
| sample_id | no | character | opaque sample label carried through; not used in the default statistics |
| label | no | character | optional display label |

Example of paired input, still one table:

```csv
query_id,receptor_id,junction_aa,chain,v_gene,j_gene,hla,target_peptide
Q1,R1,CAVRDSNYQLIW,TRA,TRAV12-2,TRAJ33,HLA-A*02:01,GILGFVFTL
Q2,R1,CASSLGQETQYF,TRB,TRBV7-9,TRBJ2-5,HLA-A*02:01,GILGFVFTL
Q3,,CASSIRSSYEQYF,TRB,TRBV19,TRBJ2-7,,
```

Illustrative only; the rows do not assert that the listed pair recognizes the given peptide or allele. `receptor_id` singleton is allowed and flagged unpaired. More than one TRA or more than one TRB per receptor_id is ambiguous: do not guess, fail validation with instructions to split known pairs or drop receptor_id. Conflicting HLA/peptide across the two rows: error. One nonmissing context value may propagate to the other chain in that receptor with an audit flag. Same sequence repeated under different query IDs must retain all input rows but use cached computation. No automatic pairing from sample_id, same cell label without a validated adapter, or independent chain hits.

### 2.2 Validation and normalization

- Human only in 0.1; TRA and TRB only. Reject TRG/TRD, BCR, nucleotide sequences provided as AA (pure A/C/G/T strings flagged as ambiguous, not translated automatically), empty/NA required fields, invalid chain, nonstandard AA characters, stop codons, duplicated query IDs. Allowed AA alphabet ACDEFGHIKLMNPQRSTVWY. Normalize case/outer whitespace; preserve raw values in diagnostics. Internal whitespace is an error. Warn on unusual junction length or unusual anchor residues (not a biological proof of invalidity); no silent sequence trimming/extension. Reject obviously anchor-exclusive input when known from its declared format, not by guessing from the sequence. Length limits for resource protection must be documented separately from biological QC.
- **AIRR convention:** `junction_aa` includes two conserved flanking residues; `cdr3_aa` in strict AIRR does not. Some software uses `cdr3` for anchor-inclusive sequences. `read_tcr(format="airr")` must use `junction_aa` and `locus`; if only `cdr3_aa` exists, error with actionable message unless a separately verified conversion based on actual sequence/coordinates is implemented. `format="10x"` maps documented Cell Ranger `cdr3` after checking file version, filters productive/high-confidence/is_cell where applicable, and reports excluded counts. Never blindly add C/F or strip anchors. Document which version/fields are supported. Do not infer chains from motif alone.
- V/J allele calls retain raw and normalized allele/gene forms. Compare at gene level by default; don't confuse gene-level match with allele-level match. Multi-calls are ambiguous; don't choose the first. Chain-incompatible V/J calls are errors for clearly incompatible mappings; unusual or unresolved calls are flagged, not silently remapped (TRA/TRD shared genes require care). Missing calls are unknown, not mismatches. Exact junction-only matches with conflicting known V/J are visible in the detailed table but never promoted to V/J concordant or high-confidence paired context.
- HLA normalized class I two-field names (e.g. A*02:01 → HLA-A*02:01). Preserve original and higher resolution; don't infer a specific allele from A2 or A*02, don't remove null/low-expression suffixes into a functional allele. Unsupported class II, serotypes and ambiguity remain visible as `unsupported`/`unknown`, not mismatches. HLA locus and allele validation must be explicit; normalization is not proof of true typing. `hla` is target context only, not proof the receptor is restricted by it. No implicit class II matching or binding predictions.
- Provide `validate_tcr()` with structured row-level problems and `read_tcr()` with explicit format choices. Error messages name field, row and solution. `assess_tcr()` stops on fatal invalid input by default; an explicit `invalid="drop"` may be supported with excluded rows in diagnostics. Never silently drop valid rows. Extra columns are preserved as input metadata or explicitly listed as ignored.

## 3. Scope and priorities

P0 (mandatory 0.1): input contract, local reference build, synthetic demo, exact single chain and known pair evidence, cohort donor detection frequency with uncertainty and coverage status, HLA-specific detection frequency when eligible, detailed provenance and conflicting evidence, summary/plot/export, offline tests, one real reference feasibility report and real-data integration validation before public launch. **`zero_observed` is not a P0 deliverable** (revision 0.2 item 1): with a `filtered_index` reference, absence is `not_in_index` and the only P0 requirement is that the two be distinguishable in the output. P1 (include if data support and tests pass): reviewed IEDB or CEDAR adapter, DeWitt adapter, explicit reference group comparison, 10x/AIRR adapters, usable reference installation. P0 and at least one meaningful real population reference path are the product gate; a synthetic demo alone is not a product. P2 (deferred): near-match search with validated metrics, Pgen, additional cohort harmonization, adjusted HLA association, multiple testing across discovery screens, assay prioritization learning, Bioconductor integration, source updates automation. Never mark P2 as necessary to use 0.1.

## 4. Reference datasets, source audit and license policy

Distinguish curated antigen evidence (not prevalence denominator) from donor-level repertoires (not experimental antigen evidence). Never use database record counts as donor counts. Maintain `inst/extdata/reference_catalog.tsv` (metadata only) with source, version, official URL, archive URL if verified, DOI/PMID, checksum algorithm/value, retrieval timestamp, dataset scope, license URL, license text hash, commercial_use, redistribution, derived_data_redistribution, review status, approval notes. Use controlled values allowed/restricted/unknown and default unknown. Code license separate from data licenses. Package code may use MIT (user approval before final publication). No default redistribution of reference data with unknown rights; no commercial use of NC material by default. Explicit license acceptance is not a substitute for required rights. Do not scrape restricted endpoints or bypass access controls. No opaque URL to a floating latest release in reproducible analysis.

### 4.1 Verified leads (verify actual files/terms again before implementing)

1. **DeWitt et al. eLife 2018** DOI https://doi.org/10.7554/eLife.38358 ; archive https://zenodo.org/records/1248193 (DOI https://doi.org/10.5281/zenodo.1248193). Zenodo lists `pubtcrs_data_v1.tgz`, 348.8 MB, MD5 `bce34deb5b6260f3d2ed5b228c16e8e6`, CC BY 4.0. Code: https://github.com/phbradley/pubtcrs . First inspect archive listing, documented occurrence matrix, donor ID crosswalk, clonotype definition, HLA and CMV metadata, missingness, inclusion threshold and denominator. Published data relate to public TCRs; it is NOT established that the archive is a complete repertoire for every donor. If the index only retains public clones, unknown sequences are `not_in_index` (NA count/rate), not 0. If an indexed clone has exact counts, use only a verified identity definition and eligible donor denominator. Never sum donor counts from multiple rows without donor-level union. Check cohort/subject rights and attribution before publishing a derived reference. This is the top population source to investigate.
2. **Emerson et al. Nature Genetics 2017** https://clients.adaptivebiotech.com/pub/Emerson-2017-NatGen ; https://doi.org/10.1038/ng.3822 . Website lists full dataset ~18.53 GB; not a default download. Audit immuneACCESS terms, download/auth requirements, rights for derived aggregate redistribution/commercial use, sample manifest, sequence definition and matching donor IDs. Published work has HLA-linked data for 666 individuals (verify eligible N after actual linkage, not a hardcoded denominator). Emerson and DeWitt overlap; not independent replication cohorts. If full dataset is approved, stream one donor at a time into a local index; avoid memory-loading the full archive. Do not call participants universally healthy or CMV-naive without metadata evidence.
3. **IEDB** official export https://www.iedb.org/database_export_v3.php ; AIRR format documented at https://discuss.iedb.org/t/tcr-and-bcr-antibody-sequence-data/168 ; terms https://www.iedb.org/terms_of_use_v3.php ; 2026 receptor update https://doi.org/10.1093/nar/gkag1120 . AIRR export `airr_full.zip` is documented; inspect actual download, column headers, receptor/epitope/assay relation, HLA, positivity and evidence IDs. IEDB reports data are publicly available for commercial and noncommercial uses in its CoreTrustSeal application (https://discuss.iedb.org/t/iedb-coretrustseal-approved-application/205), but inspect current terms and third-party rights at the actual release; no blanket guarantee for all records or other tools. If AIRR export lacks assay outcome/method, use a documented linked receptor/assay export or classify evidence as unspecified, never invent it. Do not infer pair identity from database row proximity. A primary curated reference candidate.
4. **CEDAR** cancer-focused epitope resource https://cedar.iedb.org/ ; terms https://cedar.iedb.org/terms_of_use_v3.php (third-party IP restrictions explicitly noted). Investigate receptor-level export and compatibility with IEDB; deduplicate overlapping primary records. Do not assume a specific download filename/API. Good candidate for cancer-focused curated evidence only after schema and rights review.
5. **VDJdb** https://github.com/antigenomics/vdjdb-db/releases ; docs https://github.com/antigenomics/vdjdb-db/blob/master/docs/outputs.md ; https://github.com/antigenomics/vdjdb-db/blob/master/docs/using-vdjdb.md ; original DOI https://doi.org/10.1093/nar/gkx760 . Current repository LICENSE https://github.com/antigenomics/vdjdb-db/blob/master/LICENSE states CC BY-NC-ND 4.0; verify the exact pinned release/license and applicability. **Restricted optional adapter only**, not bundled, not default for commercial research. Require actual appropriate permission, not a checkbox that overrides the license. Known legacy `vdjdb.txt` columns include `complex.id`, `gene`, `cdr3`, `v.segm`, `j.segm`, `species`, `mhc.a`, `mhc.b`, `mhc.class`, `antigen.epitope`, `antigen.gene`, `antigen.species`, `reference.id`, `vdjdb.score`, `method`, `meta`. `cdr3` is anchor-inclusive per docs. Pair only when documented complex identifiers link two chains of the same receptor; validate release-specific semantics, don't pair every `complex.id` 0. Source confidence score is source-specific, not an affinity or comparable universal confidence. Use original evidence IDs and source score separately. Do not ship transformed restricted datasets.
6. **NeoTCR** curated database https://github.com/lyotvincent/NeoTCR ; data/schema/license unresolved. Not the same as Sun-lab/neo-TCR association code (https://github.com/Sun-lab/neo-TCR/). Optional only after verification. McPAS-TCR https://friedmanlab.weizmann.ac.il/McPAS-TCR/ likewise optional; pathology association is not proof of antigen recognition.
7. **TCRdb 2.0** https://doi.org/10.1093/nar/gkaf876 ; https://github.com/GuoBioinfoLab/TCRdb . ~700 million reported sequences, but this does not imply an accessible deduplicated complete donor index or commercial redistribution rights. Investigate later; no dependency on remote web search per query.
8. **TCGA PanImmune** https://gdc.cancer.gov/about-data/publications/panimmune ; https://doi.org/10.1016/j.immuni.2018.03.023 ; file-level access rules; mixed sequencing technologies. Deferred. Do not bypass controlled access or publish protected data. Use compatible groups and a documented assay before any comparisons. **GSE156728** https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE156728 ; paired T-cell atlas potential validation source, not a validated antigen specificity dataset. Deferred.
9. **Jackson et al.** https://doi.org/10.1126/scitranslmed.aeh8192 ; https://pubmed.ncbi.nlm.nih.gov/42981429/ ; ~150,000 tumor samples and chains associated with cancer antigens (HPV, mutant KRAS, CT83). Full text, supplement, raw data and usable accessions not verified in this planning session. No source dependency, no claim of access to Tempus. Audit supplements separately if obtainable.

Source URLs above are leads, not evidence that every file has been downloaded. Document exact actual artifact version and license at ingestion. If permission or provenance remains unresolved, leave that source inactive.

## 5. Competition and go/no-go decision

Compare against IEDB TCRMatch (https://www.iedb.org/), VDJmatch/VDJdb, tcrdist3 (https://github.com/kmayerb/tcrdist3), immunarch (https://immunarch.com/), scRepertoire (https://github.com/BorchLab/scRepertoire), TCRdb 2.0, pubtcrs, and especially Public.Match (https://github.com/KarchinLab/Public.Match). Public.Match explicitly implements cross-database matching of single and paired receptors and returns epitope/HLA annotations and match scores; being implemented in R is not enough differentiation. `immundapter` (https://immunomind.github.io/immundapter/) also exposes VDJdb annotation from R. Verify current features, published availability, licenses and exact data coverage before claiming a gap. Create a reproducible comparison on the same inputs and legally usable reference snapshots where feasible. If competitors already provide all of our core use cases with equivalent quality, stop and propose a narrower donor-frequency QC tool rather than another search wrapper.

User validation gate: seek feedback from 3–5 intended researchers using realistic anonymized or public candidate CSVs. Ask them to complete the same task with their existing workflow and this package; record time, mistakes, unavailable information, actionable decisions and willingness to reuse. This is a proposed study, not a completed survey. No unsupported market-size or adoption claims. Success target (provisional): most users can run the example and interpret evidence/absence without assistance; they identify a specific decision or substantial time saving not available from their current tool. If user testing cannot be conducted, state it as a release risk, not a pass.

## 6. Reference input contract and local database

Provide a public, easy-to-document custom reference interface independent of third-party data. It is more detailed than the candidate CSV because it is for reference builders, not routine users. Accept data.frames or paths to UTF-8 CSV/TSV files. A reference may have only curated evidence or only population data; report capabilities. For full production use both are required. Use RSQLite/DBI for on-disk indexed lookup (or an equally justified backend), with a versioned JSON manifest and no arbitrary R object deserialization. All identifiers character, counts nonnegative integers, logical flags explicit, dates ISO 8601. `NA` means unknown; empty string normalized to missing except IDs and mandatory fields. Define keys and foreign-key validation; use transactions, atomic writes and read-only query connections.

### 6.1 Curated antigen evidence: `evidence`

One row = one *reported assay/evidence record*, with chain(s) on the same row only when their pairing is documented. Required columns: `evidence_id`, `source_id`, `source_record_id`, `species`, `junction_aa_tra`, `junction_aa_trb` (at least one), `peptide` (may be NA for a non-epitope-specific record), `hla` (may be NA), `assay_type`, `assay_outcome`, `citation_id`. Optional: `v_gene_tra`, `j_gene_tra`, `v_gene_trb`, `j_gene_trb`, `receptor_pair_verified` (TRUE/FALSE/NA; default unknown), `antigen_gene`, `antigen_species`, `antigen_class`, `source_confidence`, `assay_detail`, `study_id`, `donor_id` (only if permissible, never exported by default), `citation_url`, `hla_raw`, `peptide_raw`. All nullable fields explicit. Allowed assay_type: `functional`, `binding`, `association`, `other`, `unknown`; `assay_outcome`: `positive`, `negative`, `indeterminate`, `unknown`. More granular assay descriptions retained in assay_detail (cytokine, cytotoxicity, multimer, SPR, etc.). A negative functional assay pertains to its exact experimental conditions, not universal non-recognition. Do not convert pathology association into binding; do not convert curated inclusion into experimental proof. Assay type mappings require source-specific documentation and tests.

Deduplicate only demonstrably identical source/primary assay records. A shared sequence/peptide/publication does not guarantee that two experiments are identical. Maintain many-to-many source crosswalk, `primary_evidence_key` where reliably known, and show distinct source records plus distinct citations. Cross-database entries are not independent experimental replications. Missing primary IDs imply unknown independence; avoid invented hashes as evidence of independence. Keep all conflicting assay outcomes and target annotations. If both junctions are present but pairing is not documented, treat as separate chain-level evidence, not paired evidence.

### 6.2 Population reference: `cohorts`, `donors`, `observations`, `hla_calls`

`cohorts` (one row per independently defined dataset or assay stratum):
- required `cohort_id`, `source_id`, `label`, `species`, `tissue`, `assay`, `chain`, `identity_level`, `coverage_mode`, `selection_rule`, `version`; optional `clinical_context`, `description`, `depth_unit`, `min_depth`, `reference_citation`, `cohort_overlap_group`.
- `identity_level`: `junction`, `v_family` (CDR3 amino acid sequence plus V-gene family, e.g. `TRBV06`; the level the DeWitt reference actually uses) or `junction_vj` (gene level); no silent switch, and no coercion between them. A `v_family` index can serve a junction-only query by taking the **union of donors across V-families**, which is exact because the index stores the donor set per row; it cannot serve a `junction_vj` query at all. `coverage_mode`: `complete_observed` (all observed productive clonotypes within the declared assay/QC and chain scope are indexed, not all biological sequences); `filtered_index` (e.g. public clones only); `aggregate_only` (limited precomputed estimates). For filtered index document how selection was made and whether all indexed clones have full eligible donor occurrence vectors. If incomplete or unverified, counts and prevalence are unavailable. A junction_vj filtered index cannot provide valid junction-only donor totals unless the union and completeness are separately established.

`donors` (one row per cohort/donor): `cohort_id`, `donor_id`, `eligible` (TRUE/FALSE; unknown is ineligible with documented reason), `group` (optional categorical, e.g. CMV_pos/CMV_neg/NA), `depth` (optional, with documented units), `qc_reason`, optionally `sample_count`, `hla_typing_status`. Eligibility is determined without conditioning on whether the queried sequence was seen. Separate assay strata if chain-specific eligibility differs. Donor IDs unique within cohort, and only internal; no patient-level records in default export. Define how multiple samples from the same donor are collapsed: a pre-specified sample per donor, or any detection among pre-specified comparable samples; document the increased detection opportunity. Do not count reads, cells or sample count as independent donors.

`observations` (one row per observed donor/clonotype): `cohort_id`, `donor_id`, `chain`, `junction_aa`, optional `v_gene`, `j_gene`, `read_count` (not donor count). Only positive observations; unique by donor plus clonotype identity after dedup. Unknown/unproductive calls handled by declared QC. No requirement for read counts. Record observed receptor pairs separately if available in future; P0/P1 population estimates are single-chain only. Never multiply two marginal prevalences to estimate paired receptor prevalence. Aggregate-only sources need a separate table keyed by exact identity and stratum with `n_detected`, `n_eligible`, denominator definition, selection rule, CI applicability and provenance; disable HLA/group recalculation unless explicit compatible counts are provided. Reject missing denominator, K>N, mixed counting units, or duplicate keys. No arbitrary prevalence computation from curated evidence.

`hla_calls`: `cohort_id`, `donor_id`, `locus`, `allele`, `typing_status` and optional `method`, `resolution`. Dedup homozygous alleles for carrier analyses. A known target allele present = carrier even if second allele unknown; absence = confirmed noncarrier only if the target locus is fully and unambiguously typed with compatible resolution. Unknown/ambiguous/no call = excluded from that allele-specific denominator, never classified negative. Record counts excluded and the typing rule. If source supplies verified carrier lists rather than diploid genotypes, use the documented eligible denominator and don't infer noncarriers beyond that scope. No pooled HLA rates across incompatible cohorts.

### 6.3 Storage and performance

Suggested schema: `sources`, `evidence`, `evidence_chains`, `cohorts`, `donors`, `observations`, `hla_calls`, optional `aggregate_counts`. Index `evidence_chains(chain,junction_aa)`; index observations `(cohort_id,chain,junction_aa,donor_id)` and optional V/J key; index `(cohort_id,allele,donor_id)` for HLA. Build a normalized junction-only index only if complete for that identity level. Use batched parameterized queries or temporary query tables; avoid constructing SQL from untrusted strings, all-pairs edit distance, repeated full reference reads. Preserve references read-only, use temporary or in-memory DB for query-side operations if required. Allow a reference path in a writable user cache or explicitly supplied path; use checksums to verify downloaded archives; safe extraction (reject path traversal, symlinks when unsafe, oversized archives), **sanitize member names that the host filesystem cannot represent — `:` in HLA allele names makes 386 of 402 members of the DeWitt archive unwritable on Windows — and record the mapping**, atomic rename after validation. Handle corrupted cache and concurrent installs. Use no global session side effects.

## 7. Statistical and matching methods

### 7.1 Matching and evidence semantics

Exact equality of normalized chain and junction is the minimum match criterion. Same sequence on another chain is not a match. For each curated hit return `match_type`, `v_concordance`, `j_concordance`, `hla_concordance`, `peptide_concordance`, `assay_type`, `assay_outcome`, `source_id`, `source_record_id`, `citation_id`.

Match hierarchy (a description of identity, not a probability of antigen recognition): `paired_junction_vj_exact` (both chains match, all four known V/J calls agree at gene level, same documented reference pair); `paired_junction_exact` (both junctions match a documented pair, V/J unknown but none conflict); `paired_junction_vj_conflict` (both junctions but known conflicting calls, not strong evidence); `single_junction_vj_exact`; `single_junction_exact`; `single_junction_vj_conflict`; `no_match`. For V/J flags use `concordant`, `discordant`, `unknown`, `ambiguous`. Require known agreement in all necessary fields for vj_exact. For paired query with only independently matching alpha and beta, return two single hits; never upgrade to pair. For exact pair, full receptor variable-region and full sequence identity is not established solely by CDR3/V/J gene names. Use HLA and target peptide comparison as separate fields (`match`, `mismatch`, `unknown`, `not_requested`, `unsupported`). A mismatch does not disprove cross-reactivity; no assumed equivalent peptide variants, gene names or HLA supertypes. Keep negative and discordant records visible. Never report no hits as antigen-negative. No approximate matching in 0.1; future near matches always explicitly separate, never transfer assay outcome to query.

Evidence summary has separate `n_pair_hits`, `n_single_hits`, `n_functional_positive_pair_hits`, `n_binding_positive_pair_hits`, `n_functional_positive_chain_hits`, `n_conflicting_assay_contexts`, distinct citation counts. Count unique primary evidence when known, otherwise source records explicitly named; do not sum chain and pair counts as if independent. Conflict for the same comparable receptor identity/peptide/HLA context includes positive and negative evidence, but preserve assay categories and experimental conditions; if contexts differ, label multiple targets or heterogeneous evidence instead of direct contradiction. Multiple peptides can reflect real cross-reactivity, not error. Do not classify based on antigen gene/species keywords alone. Source-curated `antigen_class` optional, unknown otherwise.

### 7.2 Donor-level observed detection frequency (core)

For a fixed cohort, chain, exact clonotype identity and optional stratum, define eligibility first. K = number of distinct eligible donors with at least one observation, N = eligible donors (including all observed-zero donors). Estimate p_hat = K/N. Use exact binomial Clopper–Pearson two-sided 95% interval by default (`stats::binom.test(K,N,conf.level=.95)`), with explicit boundary cases. For N=0 return NA, reason `no_eligible_donors`. Report K,N,p_hat,ci_low,ci_high,confidence level, CI method, detection_scope, identity_level, coverage_mode, tissue, assay, selection_rule and source. All probabilities internally 0–1, percentages only in presentation.

For K=0 and N>0 in an eligible complete-observed index, report observed 0 and two-sided interval (upper 1-(alpha/2)^(1/N)). If separately requested, provide one-sided upper 95% bound 1-alpha^(1/N) in its own clearly labeled column; do not confuse it with the two-sided interval. E.g. 0/100, two-sided upper ~0.03622, one-sided upper ~0.02951. For K=N, lower=(alpha/2)^(1/N), upper 1. For numerical stability use `-expm1(log(alpha)/N)` for one-sided zero case. Do not compute CI for unknown K or N. Independence and shared ascertainment assumptions must be documented; the binomial interval is uncertainty for observed detection under the reference's sampling scheme, not true underlying biological prevalence. For filtered public index, indexed positive estimates may be selection-conditioned and CIs are nominal/descriptive, not unconditional post-selection inference; flag this and describe threshold and known count scope. A zero for a missing clone in a filtered/aggregate index is not valid even if N is known. Keep distinct status codes:
- `observed`, `zero_observed`, `not_in_index`, `unsupported_identity`, `unsupported_chain`, `no_eligible_donors`, `incomplete_occurrence_data`, `reference_unavailable`, `not_requested`. A `filtered_index` cohort must never emit `zero_observed`; the builder records `selection_rule` and the query layer refuses to convert absence into a zero (revision 0.2 item 1).
- `not_in_index` = K,p,CI all NA, N may remain known; `zero_observed` = K=0 with proven complete observation index and matching scope. Source lacking V/J must not return zero for a V/J-specific query. Default frequency identity is junction+chain, clearly labeled. If query includes V/J, optionally request stricter identity only when a reference supports it; no silent fallback. Query paired frequency is not available in 0.1.

### 7.3 HLA-stratified detection (core when data support it)

For each user-specified target allele, estimate p+ = K+/N+ among confirmed carriers, p- = K-/N- among confirmed noncarriers, with separate intervals and count of untyped donors. Compute rates over the same cohort and identity; don't use HLA restriction from database to assign HLA genotype to cohort donors. No HLA target supplied: do not scan all alleles by default; show curated HLA context separately. Low N, small K, filtered selection and incomplete typing flagged. This is descriptive evidence of HLA-associated detection, not proof of antigen specificity or causal HLA restriction.

P1 optional inference: `compare_detection()` on pre-specified query list and two disjoint groups from the same compatible cohort (HLA carrier status or donor group). Table [[K1,N1-K1],[K0,N0-K0]], Fisher exact test two-sided, conditional OR and exact CI from `fisher.test`, absolute risk difference (p1-p0), group rates and CIs; handle structural zeros, N=0, all detected/all absent as no estimable association; allow infinite OR, do not silently add pseudocounts. Use explicit `reference_group`, `comparison_group`, scope, test_status and no `significant` label by default. Default no p-values for filtered/selected index unless a separately justified inference procedure exists; show descriptive counts with warning. For tests actually enabled, adjust within explicit pre-specified family (cohort/group contrast/identity and unique query keys) using BH (`p.adjust`) with family size and number testable reported; map results back to repeated query rows. Document that BH requires suitable dependence conditions; optional BY for arbitrary dependence. Do not infer a broad HLA association from one allele selected after seeing results. Confounding by depth, ancestry, CMV, study selection and HLA LD remains; P1 not adjusted regression. Do not compare tissue or technology across cohorts as if randomized. P2 would require stratified or covariate-adjusted inference and validated null calibration.

### 7.4 Assay-oriented triage (not a numeric score)

Summarize evidence as transparent flags rather than an arbitrary ranking: `documented_pair_functional_evidence`, `documented_pair_binding_evidence`, `chain_only_evidence`, `discordant_sequence_context`, `multiple_reported_targets`, `assay_outcome_conflict`, `no_curated_match`, `reference_coverage_limited`, and for the population screen `detected_in_reference_population`, `hla_associated_detection`, `group_associated_detection`, `not_in_reference_index`. Every population flag names its own numbers in the accompanying column (K, N, rate, CI); a flag is a pointer to an observation, never a verdict. Use a list of explicit rule IDs (versioned) and recommended *next evidence to collect*: confirm known pair, verify target/HLA context, test peptide recognition, test natural processing/presentation, clarify discordant assays, or characterize an unannotated receptor. For chain-only hit, the next step is pairing/functional verification, not claim of antigen specificity. For population frequency only, describe detection and context; do not recommend exclusion based on commonness. No automatic cancer-specific / bystander / safe / unsafe flags. For truly new sequences, absence of evidence is not evidence of absence. `order_candidates()` if included should use explicit user-selected observable sort criteria (e.g. context-matched pair evidence count), never hidden composite scores. Report `rules_version`.

## 8. Public API and output contract

Keep exported functions small; don't expose internal helpers. Function signatures below are proposed stable 0.1 contract; if changed, document reasons in `docs/decisions.md` and keep examples/tests consistent.

```r
read_tcr(path, format = c("table", "airr", "10x"), ...)
validate_tcr(x)
build_reference(path, evidence = NULL, cohorts = NULL, donors = NULL,
                observations = NULL, hla_calls = NULL, sources,
                aggregate_counts = NULL, overwrite = FALSE)
demo_reference(path = tempfile("tcrprior-demo-"))
list_references(cache_dir = NULL)
install_reference(name, version, cache_dir = NULL, ...)
load_reference(path)
assess_tcr(x, reference, conf_level = 0.95,
           identity = c("junction", "junction_vj"), cohorts = NULL,
           hla = NULL, target_peptide = NULL, invalid = c("error", "drop"))
compare_detection(x, reference, cohort, group1, group0,
                  by = c("group", "hla"), hla = NULL, test = FALSE,
                  conf_level = 0.95, adjust = c("BH", "BY"))
write_results(x, path, overwrite = FALSE)
```

Implement `print.tcrprior_result`, `summary.tcrprior_result`, `plot.tcrprior_result`. `hla` and `target_peptide` function arguments fill missing per-query context, but conflicting nonmissing values must error rather than silently override. `compare_detection` P1 only; public API may be postponed until supported. `install_reference` cannot pretend a remote artifact exists. Use S3 list with simple data.frames, no S4 construction or mandatory tidyverse. `read_tcr()` returns ordinary data.frame; validation diagnostics separate. No hidden use of `getwd()` or global options. Inputs not mutated.

### 8.1 Result tables

`res$summary` exactly one row per valid input query_id (original order), including no hits. Columns: `query_id`, `receptor_id`, `junction_aa`, `chain`, `v_gene`, `j_gene`, `hla`, `target_peptide`, `best_identity_match`, `n_pair_hits`, `n_single_hits`, `n_distinct_citations`, `evidence_flags`, `next_evidence`, `n_population_cohorts_available`, `population_status`, `is_synthetic`. For pairs, same pair info can be shown on two chain rows but `res$pairs` one row per receptor_id is canonical for pair counts. Include a concise `summary` column describing evidence without making biological certainty claims. Never choose a default cohort by most favorable result. If exactly one eligible cohort or user explicitly selects a named primary cohort, optional K/N/p/CI summary columns may be populated along with `primary_cohort_id`; otherwise refer to full `prevalence` table. Do not average frequencies across cohorts. No hit vs no source loaded distinguished.

`res$evidence`: long table of all curated hits keyed by query_id/evidence_id, with fields defined in §7.1, raw source values, pairing flag, original source/citation links, and evidence scope (`chain`/`pair`). A no-hit case appears in summary but need not generate fake evidence row. Pair hits canonical in `res$pair_evidence` or a documented pair-level key; chain summary counts refer to those keys, not duplicates.

`res$prevalence`: one row per query_id × requested reference cohort × eligible stratum (including explicit unsupported/missing states). `query_id`, `cohort_id`, `stratum_type`, `stratum_value`, `chain`, `identity_level`, `n_detected`, `n_eligible`, `detection_rate`, `ci_low`, `ci_high`, `ci_method`, `conf_level`, `one_sided_upper` (optional), `status`, `coverage_mode`, `selection_rule`, `ci_interpretation`, `n_excluded`, `tissue`, `assay`, `source_id`, `version`. No synthetic data in a real analysis; mark synthetic throughout demo.

`res$pairs`: known input pairs/singletons and pairing QC; paired evidence flags. `res$diagnostics`: issue code, severity, query_id or reference scope, field, message, action. `res$provenance`: package version, R version, schema version, rules version, reference manifest with checksum, exact arguments, UTC timestamp, source citations and license info; no user absolute paths or donor IDs by default. Optional `res$comparison` separate if group comparison is implemented.

Illustrative summary (fictional, not actual antigen results):

| query_id | best_identity_match | evidence_flags | primary_cohort | K/N | next_evidence |
|---|---|---|---|---|---|
| Q1 | single_junction_exact | chain_only_evidence | demo | 2/10 | verify paired receptor |
| Q2 | no_match | no_curated_match | demo | 0/10 | characterize receptor experimentally |
| Q3 | no_match | reference_coverage_limited | filtered_demo | NA | obtain complete reference |

`write_results()` outputs `summary.csv`, `evidence.csv`, `prevalence.csv`, `pairs.csv`, `pair_evidence.csv` (when applicable), `diagnostics.csv`, `provenance.json`, `README.txt` explaining fields and missingness. Include all expected tables even when empty with correct headers; if optional comparison not run say so. UTF-8; NA representation documented. Avoid overwriting files without explicit permission, reject unsafe paths, use atomic output if feasible. Optional `xlsx` export only as future feature. CSV formula injection from user metadata must be addressed in a documented spreadsheet-safe mode without silently changing primary machine-readable data.

### 8.2 Plots

`plot(res, type="prevalence", cohort=..., max_queries=...)`: donor detection rates and intervals, facet by cohort/stratum, show n/N, use log scale only when zero and missing handled explicitly. `type="evidence"`: matrix of pair/single evidence and context flags with a distinct NA/unknown color; never label heatmap cancer probability. `type="coverage"`: number of queries with valid frequency, valid zero, not in index, unsupported, etc. `type="comparison"` optional effect-size forest plot when estimable. Return ggplot objects, publication-friendly themes, accessible palette, no dependence on external rendering services. Add meaningful no-data plot messages or errors; deterministic ordering and a documented max_queries truncation warning. Export figures optional, user controls format.

## 9. Package architecture and engineering

Use standard R package layout, R >= 4.2 as tentative baseline (verify actual dependencies); Imports `DBI`, `RSQLite`, `ggplot2`, `jsonlite`, `digest` plus base R stats/utils; consider `data.table` only if benchmark justifies. `testthat` (edition 3), `knitr`, `rmarkdown`, `roxygen2`, `pkgdown`, `bench` in Suggests/dev tools as appropriate. Avoid mandatory tidyverse, Bioconductor installation and external languages. Prefer SQL/R over premature C++ optimization. Do not pin unnecessarily old dependencies. Test supported OSes before release.

```
TCRprior/
  DESCRIPTION
  NAMESPACE
  LICENSE
  README.md
  NEWS.md
  CITATION (prefer inst/CITATION)
  R/
    input.R                 # read_tcr, validate_tcr
    normalize.R             # sequence/gene/HLA normalization
    reference.R             # build/load/demo
    reference_catalog.R     # rights/version/checksum
    ingest_iedb.R           # only after validation
    ingest_dewitt.R         # only after validation
    match_exact.R
    prevalence.R
    compare_detection.R    # P1 if validated
    assess.R
    result.R
    plot.R
    export.R
  inst/extdata/             # small synthetic fixture + metadata-only catalog
  inst/schema/              # schemas and version migration contract
  inst/CITATION
  man/                      # generated roxygen documentation
  tests/testthat/
  vignettes/
    quickstart.Rmd
    custom-reference.Rmd
    interpretation.Rmd
  data-raw/                 # reproducible reviewed source build scripts; no data checked in
  benchmarks/               # deterministic simulations and real-data benchmark scripts
  docs/
    feasibility.md
    decisions.md
    validation.md
    data-dictionary.md
    release-checklist.md
  .github/workflows/R-CMD-check.yaml
```

No heavy reference in package tarball or git history. Use `.gitignore`/`.Rbuildignore` appropriately, keep fixtures <1 MB and package reasonably small. Code MIT tentative; document third-party attribution and separate data terms. Use read-only DB operations, `on.exit` cleanup, parameterization, stable output schema/types, structured errors. Progress for long operations optional and suppressible. No internet access in tests or examples; no hidden startup downloads. Use explicit seeds in simulations. Provide reference schema version, compatibility errors, migration only when tested. Cache path via `tools::R_user_dir()` or explicit directory. Cache metadata cannot change in place for an existing pinned reference. Provide cache removal instructions rather than deleting silently. Check package name availability on CRAN/Bioconductor/GitHub before release; it is not yet verified.

## 10. Test suite and scientific validation

### 10.1 Deterministic synthetic fixtures (mandatory)

Create a synthetic evidence table, one complete cohort (e.g. 10 donors), one filtered cohort (e.g. index only sequences observed >=2 donors), one incomplete or unsupported scope, plus two HLA groups, a donor with missing HLA, duplicate sample observations, and a repeated query. All synthetic; never use actual published labels to imply validity. Use distinct synthetic sequence identifiers/valid AA strings. Expected values calculated independently from implementation.

Unit/integration cases:
1. Required column errors, empty input, invalid AA, unknown chain, unsupported format, whitespace, case, duplicated query ID, duplicated sequence (retains rows), receptor_id singleton and ambiguous dual alpha, context conflict, malformed HLA, low-res/null allele, V/J mismatch/missing/multi-calls, AIRR junction convention. CSV row ordering round-trip.
2. Exact same chain matches; same junction on wrong chain doesn't; known V/J discordance cannot be concordance; paired identity only if both chains same verified complex; independently matched chains don't pair; multiple epitopes/assay conflicts preserved; source dedup and primary ID uncertainty; no hits, no loaded curated source distinguished.
3. K distinct donors not rows; multiple samples and repeated reads do not inflate counts; denominator includes eligible nondetections; N=0, K=0, K=N; missing filtered clone => NA, complete clone missing => zero; no fallback from junction_vj to junction. Index with missing chain returns unsupported, not zero. Compare CIs against `stats::binom.test()` and zero formulas. Test confidence level validation. Verify rates under different stratum denominators.
4. HLA carrier and confirmed noncarrier vs unknown; homozygotes not doubled; missing allele copy handling; no pooled HLA. Fisher p-values and OR compare with base R where estimable; all-zero/all-one tables don't produce false precision. Deduplicated query family size and BH/BY verified; filtered index inference disabled.
5. SQL injection-like input metadata safely handled; corrupt/mismatched manifest, checksums, path traversal, missing reference, overwrite FALSE, atomic error handling; no real network calls. Export stable headers/types, 0 vs NA distinct, no donor IDs; synthetic label present. Plots return ggplot and render for no-data/zero/unknown scenarios.
6. End-to-end fresh R session: build demo reference, read minimal CSV, assess, plot, export, rerun with same reference and args and compare all analytic fields (ignore UTC timestamp). User data frame unchanged. Tests pass on Windows/macOS/Linux where CI available. No mandatory internet for any example/vignette.

### 10.2 Real-data validation (release gate)

Do not skip with “data unavailable” and then declare release complete. For DeWitt/another approved population source: record archive schema, actual N and filters, identity mapping and index completeness. Compare at least 50 preselected observed clones with independent count calculation from the original occurrence data (include high/low publicness and multiple HLA groups where possible); compare at least 20 missing/unsupported queries against the verified index semantics. Demand exact agreement of K,N and status on the test cases. Include independent cross-check of several published HLA/CMV-associated clones if source supports it, with appropriate group metadata; do not tune thresholds to recover them and call that external validation. If Emerson/DeWitt share donors, they are not independent validation. Document what source records were excluded and why.

For approved curated source: inspect at least 50 diverse records including paired, single, conflicting, multi-HLA, unknown and negative if available; independent manual/source comparison of chain/peptide/HLA/assay mapping; demand exact concordance for fields with ground truth, record ambiguous fields. Compare to baseline exact join on the same reference, not an unrelated database snapshot. Hold out sources or primary studies for any later predictive features; duplicates across databases and shared donors must be separated. Exact matching on reference records is mapping validation, not predictive validation. Unknown TCRs are not true negatives. No AUROC/AUPRC on presumed negatives; no biological performance claims without independent experimental ground truth.

For statistical validation: deterministic simulations of binomial detection with known p, N, group differences; test confidence coverage under ideal independent Bernoulli assumptions (nominal exact CI conservative) and demonstrate how variable depth, differential sampling and selection violate assumptions. If optional p-values enabled, check null calibration across simulated independent/group-compatible settings and discuss dependence. Do not falsely claim depth adjustment: show stratified diagnostics or limitation. Use fixed seeds and Monte Carlo uncertainty (e.g. 2,000 simulations as starting point, justified). No invented p-values or performance results in README.

### 10.3 Performance targets (provisional, not measured)

Target normal laptop, CPU only. Measure cold and warm cache separately with hardware/R/reference size disclosed, median of >=3 runs. Initial synthetic benchmark of 100, 1,000, 10,000 query chains against at least 1 million synthetic donor observations, later actual approved reference. Target 1,000 exact queries <10 s and 10,000 <60 s warm, peak incremental RSS <1 GB on representative 8–16 GB machine; these are engineering goals, adjust based on actual data. Use batches, index checks and no full reference loading. Report build time/disk size separately. Benchmark simple base join/data.table and SQL approach with equal semantics; test correctness before speed. Do not claim performance superiority unless measured.

## 11. Documentation and deliverables

README first screen: 1 sentence value proposition, two-column input example, install instructions (local install first, GitHub URL only after repository exists), 3-line analysis workflow after reference setup, sample output with synthetic label, actual available reference capabilities and license restrictions, limits and research-use disclaimer. Include minimal CSV file and documented real reference example only if approved. Add vignettes: 5-minute quickstart; own reference creation from clear 3–5 tables; paired receptor input; interpretation of 0 vs NA, denominator/CI; HLA/group scope; source provenance and rights. Explain exactly what is measured and not measured. Provide package documentation generated by roxygen, citation file with package and reference citations; no invented DOI for package. `docs/data-dictionary.md` documents all columns, keys, types, missingness, units and examples. `docs/validation.md` reports real runs, results and failures; source files and seed recorded. `docs/decisions.md` documents architectural changes and trade-offs. `NEWS.md` records supported/unsupported features.

CLI commands to run locally (adapt to repository and installed tools):

```sh
Rscript -e 'roxygen2::roxygenise()'
Rscript -e 'testthat::test_local()'
R CMD build .
R CMD check --as-cran TCRprior_0.1.0.tar.gz
```

Run actual checks; do not present commands as successful execution. Require no errors/warnings and resolve or explicitly document notes (including environmental notes); check tarball install and offline example in clean library. GitHub Actions matrix Linux/Windows/macOS, release and supported R versions as practical, offline fixture tests. Separate optional manual real-data checks from CI; do not download large sources in CI. Record dependency versions. Test `R CMD check` without access to private reference files. If R is not installed, report blocker and never claim tests passed.

## 12. Implementation milestones and stop rules

M0 Feasibility (first): verify original paper status, source terms, source file listing/schemas, competitor capabilities; write short go/no-go memo. Identify at least one usable occurrence dataset with donor denominator and one curated source with tractable provenance, or mark blocked. Decide whether filtered-only coverage provides sufficient user value; if most candidate queries become NA, prioritize a verified complete-observed reference instead. Never use restricted data to rescue the project silently. Ask approval only for genuinely needed external permissions, costly downloads, or major product decisions.

M1 Vertical slice: minimal CSV → validated candidate rows → local synthetic reference → exact evidence + detection rates → plot/export. This must actually run; include automated tests and a minimal README. No external dependencies or fancy plots until core works.

M2 Real-data source ingestion: start with DeWitt audit, then IEDB/CEDAR or alternative approved curated source; implement adapters and verify actual data counts and scope. Produce manifest and source-specific validation report. If sources don't support claimed features, narrow supported use cases; no invented default reference or public release URL. Add reviewed core installation only when a real artifact can legally be distributed or an approved on-device build path is available. If approval for a large download is not available, document command and stop at the gate, not an imaginary result.

M3 Statistical and usability validation: real-data agreement, HLA stratification, optional group comparison, CI tests, benchmarks, baseline tool comparison, user task validation. Improve speed after measurement. Keep scientific claims calibrated. Investigate whether complete-observed coverage and query hit rates are adequate on realistic independent candidate sets; report fractions with valid frequencies and valid zero vs NA. Do not tune on evaluation set. No arbitrary acceptance threshold for cancer specificity because this is not a classifier.

M4 Release: complete documentation, checks, CI, install from clean session, versioned reference or documented reproducible local build, license and privacy review, comparison with existing tools. Release 0.1 only if real population plus curated evidence path both demonstrated, user has a straightforward reference setup, and the distinctive output works. Otherwise label as developer preview, not release. CRAN/Bioconductor submission later only after actual acceptance requirements checked; do not submit automatically.

### Definition of done

- [ ] 2-column input runs through the entire core workflow, no manual format conversion for standard CSV.
- [ ] No data loss, explicit IDs, single-chain/pair identity and 0/NA distinction tested.
- [ ] Reproducible count + denominator + interval, provenance, assay context and missingness exported.
- [ ] At least one real authorized population source and one real authorized curated source validated; actual references are usable by intended users, including clear commercial-use restrictions. If not, mark release blocked.
- [ ] Independent count verification and curated mapping verification passed, with documented scope and errors.
- [ ] Benchmark and competitor comparison measured, not fabricated; adoption/utility limitations stated.
- [ ] No unsupported clinical/biological claims or unlicensed redistributed data; no query uploads.
- [ ] All automated tests and R CMD check executed, results reported; README/vignettes runnable offline.
- [ ] Package name, code license, citation, reference release process and maintenance ownership settled before public publication.

At each milestone, report: files changed, exact commands run, test outputs, real data verified, remaining blockers, decisions made, and next highest-priority work. Do not expand the scope to hide lack of genuine utility. The most important outcome is an empirically useful reference-based donor-detection and evidence tool, not the number of functions.

## 13. Quick initial instruction (copy into Claude Code after placing this file in the repository)

Read `TCRprior_SPEC.md` completely and treat it as the development contract. Inspect the repository and R environment. Start by creating `docs/feasibility.md` with source/rights/schema/competitor audit and explicit go/no-go conditions. Then implement M1 end-to-end with synthetic fixtures and real unit tests, and run R package checks. Continue to M2 only for sources whose actual schema and use permissions can be verified, requesting authorization before restricted/large downloads or publication. Keep the primary input exactly `junction_aa,chain` and the primary output a reproducible donor-frequency/evidence report with counts, denominators, intervals, source and coverage-aware missingness. Do not build a generic database search wrapper, fabricate a reference release, or add a cancer specificity score. Record all incomplete items and evidence of tests. If implementation reveals a better design, document the scientific and user-experience reason before changing the public contract.

Claude Codeに渡すための、**Rパッケージ&#x20;**`TCRprior`**&#x20;の実装仕様書**を作成します。単なるアイデアや機能一覧ではなく、科学的な妥当性、入力・出力仕様、参照データ、アルゴリズム、アーキテクチャ、テスト、ベンチマーク、リリース条件まで定義します。

今回、追加調査を踏まえて前案を一部修正します。

- **入力は原則1テーブル、必須2カラム**とする。
- 癌特異性をブラックボックスのスコアで予測するのではなく、候補TCRの評価に必要なエビデンスを定量化する。
- 単なるデータベース検索ではなく、集団内検出率、HLA別検出率、統計的不確実性、配列一致の信頼性を統合する。
- 参照データの商用利用・再配布条件を厳格に管理する。
- 実際に利用可能なデータで性能を実証できない機能は、正式版に含めない。

特に重要なのはライセンスです。現行のVDJdbリポジトリには **CC BY-NC-ND 4.0** のライセンスが記載されています。製薬企業での利用を想定する以上、商用利用や加工済みデータの再配布が可能であると安易に仮定してはいけません。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub



一方、DeWittらのTCR出現パターンに関するZenodoデータはCC BY 4.0で公開されており、348.8 MBのアーカイブが存在することを確認できました。こちらは集団統計機能を開発する上で有力な参照データです。

[image](https://www.google.com/s2/favicons?domain=https://zenodo.org\&sz=32)

Zenodo



もう一点、AIRR標準ではアンカー残基を含む `junction_aa` と、含まない `cdr3_aa` が区別されています。前案の入力カラム名はこの点で不正確だったため、正式仕様では `junction_aa` を採用します。

[image](https://www.google.com/s2/favicons?domain=https://docs.airr-community.org\&sz=32)

AIRR Standards 2.0 documentation+1



# **Claude Code用の実装仕様書**

**TCRprior_SPEC.md**

Markdown形式・333行・約7,400英単語

実装仕様書をダウンロード⁠

Claude Codeが直接読み込んで実装できるよう、技術仕様は英語で記載しています。

## **1. Claude Codeへの指示**

ダウンロードしたファイルを開発リポジトリのルートディレクトリに配置し、Claude Codeに以下のプロンプトを渡してください。

Read `TCRprior_SPEC.md` completely and treat it as the authoritative development specification.

Develop a production-quality, scientifically rigorous R package called TCRprior.

The primary objective is to create a genuinely useful tool that researchers would voluntarily adopt, rather than another generic TCR annotation package.

Follow these principles:

- Prioritize scientific validity, practical utility, usability, and reproducibility.
- Require only two columns for the basic user input: `junction_aa` and `chain`.
- Minimize the preparation required from end users.
- Implement population-level TCR detection frequencies, uncertainty estimation, HLA-stratified analysis, and evidence-aware receptor matching.
- Explicitly distinguish single-chain evidence from paired receptor evidence.
- Distinguish true observed zeros from missing or incomplete reference coverage.
- Verify actual reference datasets, schemas, licenses, and commercial-use restrictions.
- Do not fabricate data availability, benchmark results, biological annotations, or scientific claims.
- Do not implement arbitrary cancer specificity scores.
- Avoid unnecessary dependencies and architectural complexity.

First, inspect the repository and development environment. Conduct the feasibility and competitor audit defined in the specification.

Then implement the complete minimal workflow using synthetic fixtures, followed by actual authorized reference datasets.

Execute unit tests, integration tests, statistical validation, performance benchmarks, and R CMD check.

Continue implementing and improving the package according to the milestones and acceptance criteria in the specification. Do not stop at generating a package skeleton or development plan.

Document all design decisions, verified data sources, executed tests, unresolved limitations, and remaining blockers.

If the proposed functionality is already adequately covered by existing tools, or if suitable reference datasets cannot be obtained, explicitly reconsider the product scope rather than developing a redundant or scientifically unsupported package.

## **2. 仕様書に含めた内容**

| セクション                | 定義した内容               |
| -------------------- | -------------------- |
| Product definition   | 開発目的、想定ユーザー、解決する研究課題 |
| User experience      | 入力テーブル、必須・任意カラム、実行方法 |
| Input validation     | 配列、V/J、HLA、αβペアの検証   |
| Reference datasets   | データソース、DOI、URL、利用条件  |
| Competition          | 既存ツールとの差別化、開発中止条件    |
| Reference schema     | 参照データベースのテーブル構造      |
| Statistical methods  | 検出率、信頼区間、HLA別解析      |
| Evidence matching    | 配列一致、ペア一致、実験的根拠の分類   |
| Public API           | 関数名、引数、戻り値           |
| Output specification | 出力テーブルの全カラム          |
| Visualization        | ggplot2による標準可視化      |
| Architecture         | ディレクトリ構成、依存関係、DB設計   |
| Validation           | 単体テスト、実データ検証、統計的妥当性  |
| Benchmark            | 計算速度、メモリ、既存手法との比較    |
| Release criteria     | 公開可能と判断するための合格基準     |

## **3. 最終的に目指すパッケージ**

# **TCRprior**

Deprioritization screening of T-cell receptor candidates against a healthy-donor population reference

**INPUT**

| junction_aa   | chain |
| ------------- | ----- |
| CASSLGQETQYF  | TRB   |
| CASSIRSSYEQYF | TRB   |
| CAVRDSNYQLIW  | TRA   |

**TCRprior analysis**

**Population detection**

参照集団におけるドナー単位の検出頻度

**Antigen evidence**

既知抗原・実験的根拠・文献情報

**HLA stratification**

HLA保有者・非保有者別の検出率

**Receptor identity**

単鎖・αβペア・V/J一致の区別

**Uncertainty assessment**

信頼区間・欠測・参照範囲の評価

**OUTPUT**

**Candidate summary**

候補別評価結果

**Evidence table**

実験・文献エビデンス

**Population statistics**

検出率・信頼区間

**Next evidence**

次に必要な検証

## **4. 最も重要な差別化機能**

追加調査で、[Public.Match](https://github.com/KarchinLab/Public.Match?utm_source=chatgpt.com) という、複数のTCRデータベースを横断して単鎖・ペア配列を検索するツールが既に開発されていることも確認しました。

[image](https://www.google.com/s2/favicons?domain=https://github.com\&sz=32)

GitHub



したがって、TCRpriorの価値は検索ではなく、以下のような定量的評価に置きます。

### **TCR population detection profile**

実装する可視化の例。数値はすべて架空。

#### **HLA-stratified detection**

同一TCRのHLA保有状況別検出頻度

HLA-A\*02:01 positive

24 / 200

12%

HLA-A\*02:01 negative

3 / 400

0.75%

この機能であれば、既知抗原との配列照合だけでは得られない情報を提供できます。

## **5. 実装する主要関数**

```
library(TCRprior)

# 入力
tcr <- read_tcr("candidates.csv")

# 参照データ
ref <- load_reference("reference/")

# 基本解析
res <- assess_tcr(tcr, reference = ref)

# 候補別評価
res$summary

# 集団内検出頻度
res$prevalence

# 抗原・実験的根拠
res$evidence

# ペア情報
res$pairs

# 可視化
plot(res, type = "prevalence")

# 結果出力
write_results(res, "results/")
```

これらは仕様として定義したAPIであり、まだ実装済みではありません。

結果は標準的な `data.frame` と `ggplot` オブジェクトで返す設計とし、ユーザーに独自の複雑なデータ構造の習得を要求しません。

## **6. 開発時の優先順位**

**M0**

**実現可能性の検証**

実データ・ライセンス・競合・ユーザー価値の確認

**M1**

**最小限の動作するパッケージ**

2カラム入力、参照データ照合、集団統計、出力

**M2**

**実データの統合**

DeWitt、IEDB、CEDARなど利用可能な参照データ

**M3**

**科学的・技術的検証**

統計的妥当性、実データ照合、速度、利用者評価

**M4**

**正式リリース**

README、Vignette、CI、R CMD check、データ利用条件

仕様書には、開発完了と判断するための具体的なテストケースや合格基準も記載しています。

## **7. 開発を進める上での最大の懸念**

コードそのものより、**十分な情報量と適切な利用条件を持つ参照データを確保できるか**が重要です。

特に、DeWittの公開データがpublic TCRに限定されたインデックスである場合、未知のTCRについて「参照集団で0件」と判定することはできません。単にインデックスの収録対象外である可能性があるためです。

仕様書では、こうしたケースを明確に区別するよう指示しています。

| 状態               | 出力値         |
| ---------------- | ----------- |
| 完全な観測インデックスで検出あり | 検出率・信頼区間    |
| 完全な観測インデックスで検出なし | 0・信頼区間      |
| 部分インデックスで収録なし    | NA          |
| 対象鎖の参照データなし      | NA          |
| 分母となるドナー数が不明     | NA          |
| HLA情報が不足         | 該当する層別解析は不可 |

現時点では参照データ本体の全ファイルの取得・検証、商用利用条件の確定、パッケージ名の登録状況、実際のユーザー需要の調査までは完了していません。これらをClaude Codeによる開発の初期段階で確認する設計です。

**単に動作するRパッケージを完成させるのではなく、既存ツールでは得にくい情報を、簡潔な入力から科学的に妥当な方法で取得できることを開発成功の基準としています。**