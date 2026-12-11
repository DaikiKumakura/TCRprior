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
  untracked, so the rights-restricted DeWitt and Caushi data stay local; no
  personal name, address or local absolute path appears in any tracked file.

## Decisions taken, with the reasons

1. **The maintainer email stays `tcrprior@example.invalid`.** Deliberate, not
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
