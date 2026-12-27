# TreeArchi 0.2.0 development checks

The package is being prepared for its first CRAN submission. No submission
has been made. The incoming feasibility check can report "New submission".

## Test coverage

The Windows development checks use R 4.5.1. All nine test scripts run with
`NOT_CRAN=true`. The longer report, mixed-model, resampling and widget
integration tests are skipped on CRAN. GitHub Actions uses R release on
Windows, macOS and Linux, plus R-devel on Linux.

## Local check environment

The restricted Windows environment could not resolve external hosts when
checking repository indexes and the two GitHub URLs in DESCRIPTION. The
incoming feasibility note reflects this DNS limitation. The repository and
issue tracker are the project's intended URLs. The local timestamp check
can also report "unable to verify current time" when the time service is
unreachable. Windows may disallow temporary directory junctions during
installation. R then copies the dependencies into its check library.

The analysis script and visual references are excluded from the package.
The vignette and tests use synthetic observations and temporary output
directories.
