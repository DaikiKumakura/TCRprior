# Windows packaging check

On 2026-12-10 UTC, TCRprior 0.1.0.9000 built and passed a packaging-only
check on Windows 11 x64 with R 4.6.2 (ucrt). The source tarball and check
directory were created under a unique temporary directory, not in this checkout.

From an empty directory, using R 4.6.2 and its installed package dependencies:

```text
R CMD build --no-build-vignettes --no-manual <absolute-path-to-TCRprior>
R CMD check --no-tests --no-examples --no-vignettes --no-manual TCRprior_0.1.0.9000.tar.gz
```

Result: `Status: OK` (0 errors, warnings, or notes). Package installation,
namespace loading, and metadata and Rd checks passed. Tests, examples,
vignettes and manual generation were excluded. This result supersedes
neither the earlier full/CRAN-style check nor a release or biological-validation
gate. The version and package metadata were not changed.
