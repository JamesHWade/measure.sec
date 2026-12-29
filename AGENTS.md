# AGENTS.md

This file provides guidance to coding agents working in this repository.
Claude Code reads it only when there is no `CLAUDE.md` or
`CLAUDE.local.md`, so keep all instructions here.

## ⚠️ CRITICAL: Worktree Requirement for Parallel Agents

**Multiple agents MUST use separate git worktrees.** Working in the same
directory causes file conflicts.

``` bash
# BEFORE starting work, check if you're in a worktree or the main repo
git rev-parse --show-toplevel

# If another agent might be working, create your own worktree:
git worktree add ../measure.sec-<issue-id> -b feat/<short-description>
cd ../measure.sec-<issue-id>
```

**Why this matters**: Without worktrees, parallel agents modify the same
files, causing: - Uncommitted changes from one agent appearing in
another’s work - Merge conflicts within the same working directory -
Lost or mixed work between features

## ⚠️ CRITICAL: Feature Branch Workflow

**NEVER commit directly to main.** Before starting ANY implementation
work:

``` bash
# 1. ALWAYS create a feature branch FIRST (in a worktree if parallel)
git checkout -b feat/<short-description>
# or: git checkout -b fix/<short-description>

# 2. Then claim the issue and start work
gh issue edit <number> --add-assignee @me
```

This is mandatory even for small changes. The only commits to main
should be merge commits from PRs.

## Package Overview

`measure.sec` is an R package that extends the `measure` package with
preprocessing steps specific to Size Exclusion Chromatography (SEC) and
Gel Permeation Chromatography (GPC). It provides a recipes-style
interface for SEC/GPC data processing, calibration, and molecular weight
calculations.

This is a “technique pack” that registers with the `measure` package
registry system.

## Development Commands

``` r

# Generate documentation from roxygen2 comments
devtools::document()

# Run all tests
devtools::test()

# Run a single test file (filter matches test-*.R files)
devtools::test(filter = "conventional")  # runs test-step-conventional-cal.R

# Full CRAN-like package check
devtools::check()

# Test coverage
covr::package_coverage()

# Rebuild README.md from README.Rmd
devtools::build_readme()

# Build pkgdown site
pkgdown::build_site()
```

## Architecture

### Recipe Step Pattern

Every preprocessing step follows the recipes framework with three
required methods:

``` r
# Constructor function
step_sec_*() → calls recipes::add_step()

# Three S3 methods required:
prep.step_sec_*()   # Learn parameters from training data
bake.step_sec_*()   # Apply transformation to new data
tidy.step_sec_*()   # Return step parameters as tibble
```

Step implementations are in `R/` with naming convention:
`step_sec_{operation}.R`

### Internal Data Format

The package uses the `measure` package’s S3 class hierarchy:

- **`measure_tbl`**: Single measurement (tibble with `location` and
  `value` columns)
- **`measure_list`**: Collection of measurements stored as a list column

Key helper functions from `measure`: - `find_measure_cols()`: Detect
measure columns by class - `check_for_measure()`: Validation utilities -
`new_measure_tbl()` / `new_measure_list()`: Constructors

### File Organization

**Detector Processing:** - `step_sec_ri.R`: RI detector with dn/dc
conversion - `step_sec_uv.R`: UV detector with extinction coefficient -
`step_sec_mals.R`: Multi-angle light scattering -
`step_sec_viscometer.R`: Viscometer detector -
`step_sec_detector_delay.R`: Inter-detector delay correction

**Calibration:** - `step_sec_conventional_cal.R`: Narrow standard
calibration (polynomial fits) - `step_sec_universal_cal.R`: Universal
calibration with Mark-Houwink parameters

**Molecular Weight Calculations:** - `step_sec_mw_averages.R`: Mn, Mw,
Mz, dispersity - `step_sec_mw_fractions.R`: MW fraction analysis -
`step_sec_mw_distribution.R`: MW distribution curves

**Signal Processing:** - `step_sec_baseline.R`: SEC-optimized baseline
correction - `step_sec_concentration.R`: Signal to concentration
conversion

**Analysis:** - `step_sec_aggregates.R`: Aggregate/fragment analysis -
`step_sec_composition.R`: Copolymer composition -
`step_sec_uv_ri_ratio.R`: UV/RI ratio for composition -
`step_sec_intrinsic_visc.R`: Intrinsic viscosity calculation

**Supporting Files:** - `qc-functions.R`: QC metrics (plate count,
asymmetry, resolution) - `polymer-analysis.R`: Polymer characterization
(branching, M-H parameters) - `export-functions.R`: Summary table and
slice table exports - `data.R`: Dataset documentation

## Testing

Tests use testthat edition 3. Test files mirror the source files: -
`tests/testthat/test-step-*.R`: Step-specific tests -
`tests/testthat/test-edge-cases.R`: Edge case coverage -
`tests/testthat/test-qc-functions.R`: QC function tests

## Code Style

- Tidyverse style guide
- Roxygen2 with Markdown syntax for documentation
- All exported functions need `@export` tag
- S3 methods should include
  [`print()`](https://rdrr.io/r/base/print.html) and `tidy()` methods

## Linting & Formatting

The project uses two complementary code quality tools:

``` bash
# Linter - catches logic/efficiency issues
jarl check .        # Check for issues
jarl check . --fix  # Auto-fix issues

# Formatter - enforces consistent code style
air format .        # Format all R files
```

**jarl** catches: - `vector_logic`: Using `|` instead of `||` in `if()`
statements - Other potential bugs and inefficiencies

**air** enforces: - 2-space indentation in function signatures - One
argument per line for long function calls - Closing parenthesis on own
line for multi-line constructs - Consistent line length limits

Run both before committing to pass CI checks.

## PR Workflow

Before creating a pull request, run the following checks:

``` bash
# 1. Format all R files (including tests)
air format .

# 2. Check for linting issues and auto-fix
jarl check . --fix

# 3. Generate/update documentation
R -e 'devtools::document()'

# 4. Run full package check (should pass with 0 errors, 0 warnings)
R -e 'devtools::check()'

# 5. Build pkgdown site to verify documentation renders correctly
R -e 'pkgdown::build_site()'
```

When adding new exported functions, ensure they are included in
`_pkgdown.yml` under the appropriate reference section.

## Technique Pack Registration

The package registers with `measure` in `R/zzz.R`:

``` r

.onLoad <- function(libname, pkgname) {

measure::register_measure_pack(
    pack_name = pkgname,
    technique = "SEC/GPC",
    description = "Size Exclusion / Gel Permeation Chromatography"
  )
  # ... register individual steps
}
```

Users can discover available steps with:

``` r

measure::measure_steps(techniques = "SEC/GPC")
```

## Dependencies

- **measure**: Core package providing `measure_tbl`/`measure_list`
  classes and registry
- **recipes**: tidymodels preprocessing framework
- **tibble**, **dplyr**, **purrr**, **rlang**: tidyverse infrastructure
- **cli**: User-friendly messages and warnings

## Calibration Quality Metrics

The
[`step_sec_conventional_cal()`](https://jameshwade.github.io/measure.sec/reference/step_sec_conventional_cal.md)
provides comprehensive diagnostics:

- **Per-standard**: residuals, % deviation, prediction intervals
- **Overall**: R², adjusted R², RMSE, residual standard error
- Access via `tidy(prepped_recipe, number = step_number)`
- Nested `standard_results` tibble contains per-standard diagnostics

## Issue Tracking

Track bugs, feature requests, and follow-up work in [GitHub
Issues](https://github.com/JamesHWade/measure.sec/issues). Search open
and closed issues before filing one. Link the issue from its pull
request and close it when the work lands.

``` bash
gh issue list                              # Browse the open backlog
gh issue list --state all --search "RI"    # Search open and closed issues
gh issue view <number>                     # Read the issue
gh issue edit <number> --add-assignee @me  # Claim work
gh issue create                            # File a bug, feature, or follow-up
gh issue close <number>                    # Close completed work
```

Work that spans packages belongs in the [measure
backlog](https://github.com/JamesHWade/measure/issues). Filter it with
the `area: sec` label.

Commits from before December 2026 cite IDs from the old tracker, such as
`measure.sec-r9z`. Its
[archive](https://github.com/JamesHWade/measure.sec/tree/573ad1ceb8d0fa014defa045372ed9455ae9d059/.beads)
holds all 54 records, all closed.

## Feature Branch + PR Workflow

### 1. Find Work and Create Worktree + Feature Branch

**⚠️ IMPORTANT: Create a worktree and feature branch BEFORE claiming the
issue or writing any code.**

``` bash
gh issue list                         # Find available work
gh issue view <number>                # Review issue details

# CHECK: Is another agent working in this directory?
git status                            # Any uncommitted changes = another agent!

# CREATE WORKTREE (required for parallel work)
git worktree add ../measure.sec-<issue-id> -b feat/<short-description>
cd ../measure.sec-<issue-id>

# OR if you're the only agent, just create a branch:
git checkout -b feat/<short-description>

gh issue edit <number> --add-assignee @me  # Now claim the work
```

**Rule**: If `git status` shows ANY uncommitted changes you didn’t make,
STOP and create a worktree.

### 2. Run Quality Gates

``` bash
air format .                          # Format R files
jarl check . --fix                    # Lint and fix
R -e 'devtools::document()'           # Generate docs
R -e 'devtools::check()'              # Full package check
```

### 3. Create PR

When code is complete and ready for review:

``` bash
git add <files>
git commit -m "feat: description"
git push -u origin HEAD
gh pr create --title "..." --body "Closes #<number>"
```

Use `Closes #<number>` when the PR finishes the issue, so that merging
closes it. Use `Refs #<number>` when work remains.

### 4. Human Reviews and Merges PR

Agents create PRs but **do not merge them**. Humans review and merge PRs
to main.

### 5. After PR Merged (Cleanup)

``` bash
git checkout main
git pull
git branch -d feat/<short-description>
```

## Session Completion Protocol

**CRITICAL**: Before ending a session, complete ALL steps. Work is NOT
complete until `git push` succeeds.

### Mandatory Checklist (Feature Branch Workflow)

``` bash
# 1. Verify you're on a feature branch (NOT main!)
git branch --show-current  # Should NOT be 'main'

# 2. File issues for remaining work
gh issue create --title "Follow-up task" --body "..."

# 3. Run quality gates (if code changed)
air format .
jarl check . --fix
R -e 'devtools::check()'

# 4. Update issue status
gh issue comment <number> --body "..."  # Record what remains, if unfinished

# 5. Commit and push
git add <files>
git commit -m "feat: description"
git push -u origin HEAD

# 6. Create PR (if not already created)
gh pr create --title "..." --body "Closes #<number>"

# 7. Verify
git status  # Should show "up to date with origin"
```

### Critical Rules

- **NEVER commit directly to main** - always use feature branches
- **CHECK `git status` FIRST** - if you see uncommitted changes you
  didn’t make, create a worktree
- **Use worktrees for parallel work** - multiple agents = multiple
  worktrees
- Work is NOT complete until `git push` succeeds
- NEVER stop before pushing—that leaves work stranded locally
- NEVER say “ready to push when you are”—YOU must push
- If push fails, resolve and retry until it succeeds
- Always link the GitHub issue from the PR

## Parallel Sessions & Worktrees (MANDATORY)

**Worktrees are REQUIRED when multiple agents work simultaneously.**

### Why Worktrees Are Required

Without worktrees, parallel agents: - Share the same working directory
files - See each other’s uncommitted changes - Accidentally commit each
other’s work - Create merge conflicts locally (before even pushing)

### Creating Worktrees for Each Feature

``` bash
# From main repo, create worktree for YOUR feature
git worktree add ../measure.sec-<issue-id> -b feat/<short-description>
cd ../measure.sec-<issue-id>

# Verify you're in the worktree
pwd  # Should show ../measure.sec-<issue-id>
```

### Cleanup After PR Merged

``` bash
git worktree remove ../measure.sec-<issue-id>
git worktree prune
```
