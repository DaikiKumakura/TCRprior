# Handoff — state at the move into `genai/software/`

Written 2026-12-11, before the directory was moved out of `genai/independent/`.
Not part of the package: excluded by `.Rbuildignore`. Delete it once the items
under "Remaining work" are done.

This file carries the decisions that are **not** recoverable from the code,
the documents or `git log`. Everything else is in `README.md`, `MEMO.md` and
`docs/feasibility.md`, which remain the contract — read those, not a summary
of them.

## How to run anything here

Installs and analysis run inside the conda environment, never against a system
R. miniforge lives at `%USERPROFILE%\miniforge3` and is **not** on `PATH`;
call `condabin\conda.bat` or `Scripts\conda.exe` directly.

    conda env create -f environment.yml          # first time
    conda run -n TCRprior Rscript tools/audit_claims.R
    conda run -n TCRprior R CMD check --as-cran <tarball>

`environment.yml` pins `r-base=4.5.3` and says why in the file. The short
version: it is the R that produced every recorded measurement, and conda-forge
has no `r46` build of `r-rsqlite`, a hard Imports, so 4.6.x would force a CRAN
Windows binary against a different R. Do not relax the pin to get a newer R
without reading that comment. HTML Tidy is `tidy-html5` on conda-forge; there
is no `tidy` or `html-tidy` package there.

Checking the package on current R (4.6.x) is **open and unaddressed**.

## Verified state at the time of writing

* `R CMD check --as-cran`: **1 NOTE** (CRAN incoming feasibility only —
  placeholder maintainer, new submission, four-component version).
* Test suite: 0 failures.
* `tools/audit_claims.R`: 54 claims, 0 disagreements.
* Pre-publication content audit: 76 tracked files, 621 KB; `refdata/` is
  untracked, so the DeWitt and Caushi data stay local (see the rights note under
  "Open, not blocking"); no
  personal name, address or local absolute path appears in any tracked file.

## Decisions taken, with the reasons

1. **WITHDRAWN 2026-12-11 (see "Publication plan").** ~~The maintainer email stays `tcrprior@example.invalid`.~~ Deliberate, not
   an oversight. R rejects a maintainer with no email (verified:
   "Authors@R field gives no person with maintainer role, valid email address
   and non-empty name"), so some address must be present. `.invalid` is the
   RFC-reserved way to say "this is not an address". A GitHub
   `users.noreply.github.com` address was rejected because it cannot receive
   mail while looking as though it can. The contact path is to be
   `BugReports`, not email.
2. **The author and copyright holder are to become a real name.** Both are
   currently the placeholder `TCRprior authors`. This was agreed but the name
   was never supplied, so nothing was changed. Do not infer it from a file
   path, a git config or an email address — ask.
3. **Section 24 is kept, with its "locked before lookup" wording intact.**
   The alternative — withdrawing the pre-registration claim — was considered
   and declined. What was added instead is §24.1, which states plainly that
   the reproduction corroborates the computation and not the locking, and that
   neither the original nor `tools/measure_specificity.R` is a clean
   pre-registration of that comparison.
4. **Developer preview stays in force.** Specificity is unestablished (the
   conditional effect was not even in the hypothesised direction, one-sided
   p = 0.8667) and the coverage floor is unmet (47.90%, and 49.67% on the
   Caushi chains). MEMO revision 0.6 item 1(b) needs a fresh measurement on an
   independent labelled cohort with criteria registered **before** any lookup.
   Nothing in the publication steps below changes this, and no user-facing
   text may say "bystander" (MEMO revision 0.2 item 6).

## Remaining work

1. `DESCRIPTION`: replace `person("TCRprior", "authors", ...)` with the real
   name, split into given and family. Note that if the intent is an
   organisation rather than a person, the correct form is a single
   `given = "..."` argument, not the current two-argument split.
2. `LICENSE`: replace `COPYRIGHT HOLDER: TCRprior authors`, and confirm
   `YEAR: 2026` is the right first-publication year.
3. `DESCRIPTION`: add `URL` and `BugReports` once the repository URL exists.
   Decision 1 above depends on `BugReports` being present, so this is not
   optional cosmetics.
4. CRAN only, not needed for GitHub: a three-component version in place of
   `0.1.0.9000`, and a deliverable maintainer address.

After editing `DESCRIPTION` or `LICENSE`, re-run the audit and the check in
the environment. `tools/audit_claims.R` holds a hand-written literal for its
own total claim count; adding or removing a check means editing that literal
and `README.md` together. That is deliberate — see the comment at the call.

## Publication plan agreed 2026-12-11 (supersedes "Remaining work" above where they conflict)

Agreed with the owner in a grill session. Next agent: Claude Code.

Decisions:

* **Purpose: a research record, not a tool offered for use.** Developer
  preview and the negative results (one-sided p = 0.8667, coverage 47.9%)
  stay stated as they are. Decision 4 above is unchanged.
* **Reproducibility by procedure, data not redistributed.** A third party
  fetches each source themselves and rebuilds the reference with the
  published scripts (`data-raw/`, `tools/`). `refdata/` stays untracked.
* **Acceptance criterion for a reproduction:** record the SHA-256 of every
  input file; a verification script first checks the inputs match, then that
  the `tools/audit_claims.R` claims (54) agree exactly. Without the input
  check, a mismatch cannot be attributed to data version vs code.
* **Archive: public GitHub repository, tagged release, Zenodo DOI** (the
  bayespk flow). The DOI is irreversible: mint it only after the verification
  above passes and metadata is final.
* **Author: `person("Daiki", "Kumakura", role = c("aut", "cre"), email =
  "55353329+DaikiKumakura@users.noreply.github.com")`**, matching bayespk,
  bulkdeconv, ENGINE, geneticValidity and miRSpec. **Decision 1 above is
  withdrawn**: consistency with the owner's five other packages was preferred;
  the "looks deliverable" concern is answered by `BugReports`.
  `URL: https://github.com/DaikiKumakura/TCRprior`,
  `BugReports: https://github.com/DaikiKumakura/TCRprior/issues`.
  `LICENSE` copyright holder: Daiki Kumakura.

Open, not blocking:

* ~~Docs conflict on DeWitt rights~~ — resolved 2026-12-11. Only this file used
  the loose phrase "rights-restricted"; README, MEMO and `docs/feasibility.md`
  were already consistent. The facts: Zenodo 1248193 is labelled CC BY 4.0 (the
  build manifest records `redistribution = "allowed with attribution"`), but
  the archive is derived from the Emerson et al. repertoires on immuneACCESS,
  whose terms reserve all other rights (MEMO rev 0.5, feasibility §19). The
  project's binding position is therefore not to publish any index built from
  it, and whether the CC BY label cleared the upstream terms is **unresolved**.
  `refdata/` stays untracked for that reason, not because the label is wrong.
  Caushi is an open-access supplement kept as a local working copy only;
  IEDB names no licence.
* `LICENSE` YEAR 2026 not yet confirmed. R 4.6.x check still out of scope.

Next actions:

1. Edit `DESCRIPTION`, `LICENSE`; mark Decision 1 withdrawn.
2. Record input SHA-256s and add the verification script (update the
   audit's claim-count literal and README together if checks change).
3. Re-run `tools/audit_claims.R` and `R CMD check --as-cran` in the conda
   env. Expected: 0 disagreements; only CRAN-incoming NOTEs.
4. Create the GitHub repo, push, tag, Zenodo DOI — **ask the owner for
   explicit approval immediately before each**; they are outward-facing.

## Done 2026-12-11 (Claude Code, Next actions 1-3)

* `DESCRIPTION`: author `Daiki Kumakura` (aut, cre, GitHub noreply address),
  `URL` and `BugReports` added. `LICENSE`: copyright holder `Daiki Kumakura`;
  `YEAR: 2026` still unconfirmed.
* `tools/input_hashes.tsv` (30 files, roles source / extracted / derived /
  snapshot) and `tools/verify_reproduction.R` added; README documents them. The
  audit is unchanged, so its 54-claim literal and README still agree.
  Verification run: all 30 files match; the two build manifests' recorded
  `sqlite_sha256` agree with the stores; `audit_claims.R` gives 54 claims,
  0 disagreements.
* Caveats. (a) That run used R 4.5.3 from conda-forge on **Linux** (micromamba),
  not the Windows miniforge env; the numbers are identical, but the recorded
  Windows run remains the primary one. (b) The Springer supplement URLs for
  Scheper, Oliveira and TRTpred were not recorded in the repository and could
  not be re-fetched from the Linux session (proxy 403); the table says so in its
  `origin` column. Only Caushi, DeWitt and IEDB have exact URLs. (c) The
  `derived` hashes are expected to reproduce on a rebuild but no rebuild has been
  run to confirm.
* `R CMD check --as-cran` (same Linux env, `--no-manual`, remote URL checks off,
  `_R_CHECK_FORCE_SUGGESTS_=false` because the env has no ggplot2/knitr/
  rmarkdown): tests, examples, Rd and HTML manual OK; 2 NOTEs — CRAN incoming
  (four-component version, maintainer line) and "unable to verify current
  time" (sandbox clock). With the URL check on, `DESCRIPTION`'s `URL` is
  flagged until the GitHub repository exists, so re-check after creating it.
  The PDF manual could not be built here (no `inconsolata.sty`): a TeX font gap
  in the sandbox, not a package fault; the earlier Windows run covered it.
  R 4.6.x is still unchecked.
* Nothing has been committed. Still to do: GitHub repository, push, tag, Zenodo
  DOI — each needs the owner's explicit approval immediately before.


## Windows re-run 2026-12-12 (Claude Code)

Closes caveat (a) above. Windows miniforge env `TCRprior`, R 4.5.3. `conda run`
crashed inside conda itself (plugin error, unrelated to the package), so the
env's `Rscript`/`R` were called directly with the env's `bin`, `Library\bin`,
`Lib\R\bin\x64` on `PATH` (`bin` holds `tidy.exe`).

* `tools/verify_reproduction.R`: inputs match; 54 claims, 0 disagreements;
  "REPRODUCED".
* `R CMD build` + `R CMD check --as-cran` (PDF and HTML manual included):
  **Status: 1 NOTE** — CRAN incoming (new submission, maintainer, four-component
  version). No URL complaint was reported for `DESCRIPTION`'s `URL`; still
  re-check once the GitHub repository exists.
* Still to do: GitHub repository, push, tag, Zenodo DOI — each needs the
  owner's explicit approval immediately before. `LICENSE` YEAR and R 4.6.x
  remain open.

## Release prep 2026-12-12

GitHub repository created and pushed by the owner (public, `main`). Owner
confirmed `LICENSE` YEAR 2026 and release version **0.1.0** (DESCRIPTION
updated; older docs keep `0.1.0.9000` as historical records). Re-verified on
Windows: `verify_reproduction.R` REPRODUCED; `R CMD check --as-cran` on
`TCRprior_0.1.0.tar.gz`: 1 NOTE (new submission, maintainer), no URL complaint
now that the repository exists. Remaining: tag `v0.1.0`, GitHub release,
Zenodo DOI — each with the owner's approval immediately before.

## Released 2026-12-12

Tag `v0.1.0` (commit `f2c3871`), GitHub release
https://github.com/DaikiKumakura/TCRprior/releases/tag/v0.1.0, Zenodo record
https://zenodo.org/records/25116523 — version DOI 10.5281/zenodo.25116523,
concept DOI 10.5281/zenodo.25116522. README gained a Citation section.
Zenodo filled the record's licence with its default CC BY 4.0; corrected to
**MIT** by editing the record's metadata the same day (DOI unchanged, API shows
`mit-license`). `.zenodo.json` (title, software, MIT, creator) now fixes this
for later releases; it is in `.Rbuildignore`. Remaining open: R 4.6.x check.
