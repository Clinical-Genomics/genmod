# Change Log
All notable changes to this project will be documented in this file.
This project adheres to [Semantic Versioning](http://semver.org/).

About changelog [here](https://keepachangelog.com/en/1.0.0/)

Please add a new candidate release at the top after changing the latest one. Feel free to copy paste from the "squash and commit" box that gets generated when creating PRs

Try to use the following format:

## [unreleased]
### Added
- Support for SnpEff annotated VCFs (the `ANN` field). `genmod models --snpeff` and `genmod compound --snpeff` take the genes of a variant from `ANN`, like `--vep` does from `CSQ`. Rank model plugins can score an ANN field with `info_key = ANN` and `csq_key = <ANN field>` ([#240](https://github.com/Clinical-Genomics/genmod/pull/240))

### Changed
- Refactored how VEP annotations are read: `get_vep_dict` is replaced by the format-agnostic `parse_annotations`, `check_vep_annotation` by `get_annotated_genes`, and the per-transcript annotations are no longer kept on each variant while batching. Removed the unused `vep` argument of `VariantAnnotator`. No change in behaviour ([#240](https://github.com/Clinical-Genomics/genmod/pull/240))
- `record_rule_on = value | score` plugin option for numeric (`integer`/`float`) plugins. With `record_rule_on = score` the `record_rule` (`min`/`max`) chooses between several annotation values by their score instead of by the value itself. The default, `value`, keeps the existing behaviour ([#239](https://github.com/Clinical-Genomics/genmod/pull/239))
- Issue templates for bug reports and feature requests ([#211](https://github.com/Clinical-Genomics/genmod/pull/211))
### Changed
- Added `AGENTS.md`, a guide to the code layout, commands and conventions for coding agents, imported by `CLAUDE.md` ([#242](https://github.com/Clinical-Genomics/genmod/pull/242))

### Fixed
- Docs no longer say that string rules choose by "priority / score"; they choose by `priority` ([#239](https://github.com/Clinical-Genomics/genmod/pull/239))
- `genmod score --skip_plugin_check` no longer crashes with `UnboundLocalError: csq_column` when a rank model scores a CSQ column that is missing from the VEP annotation. The column is scored as not reported ([#238](https://github.com/Clinical-Genomics/genmod/pull/238))
- Compound check was skipped for single-sample families, so cis pairs (same PS) in phased singletons were annotated as `AR_comp` ([#246](https://github.com/Clinical-Genomics/genmod/pull/246))
- With `genmod models --phased`, compound pairs with unphased calls (`0/1`) or missing PS values (`.`) were treated as being on the same haplotype and lost `AR_comp`. Pairs are now only ruled out when both calls are phased, share a valid PS and are on the same haplotype ([#246](https://github.com/Clinical-Genomics/genmod/pull/246))
- `genmod models --vep` and `genmod compound --vep` no longer crash with a `KeyError` on a variant without a `CSQ` annotation, and no longer add an empty gene for a transcript without a `Gene` ([#240](https://github.com/Clinical-Genomics/genmod/pull/240))

## [3.13.0]
### Added
- Documented rank model interval bounds (`lower` inclusive, `upper` exclusive) ([#206](https://github.com/Clinical-Genomics/genmod/issues/206)) and `&` as the separator for multiple VEP consequences ([#205](https://github.com/Clinical-Genomics/genmod/issues/205)) in the score variants docs
- A `RELEASE.md` instruction for creating releases ([#210](https://github.com/Clinical-Genomics/genmod/pull/210))

### Changed
- Added type hints to `get_file_handle`, which reads gzipped files with `gzip.open` in text mode instead of the deprecated `codecs` reader
- Removed an unreachable duplicate `##fileformat` branch (`filedate` was never set) in `HeaderParser.print_header`
- `genmod models` now adds its INFO headers with the shared `add_*_header` helpers, and `add_model_score_header` now describes ModelScore as it is written (`Number=.`, `Type=String`, `family_id:score` pairs, previously `Number=1`, `Type=Integer`)
- Removed the unused `analyze` and `summarize_variants` command modules (not registered in the CLI and depending on the missing `vcf_parser` package)
- Added type hints to `add_metadata`, `print_headers`, `print_variant` and `sort_variants` and their modules. `add_metadata` no longer has the unused `version` and `command_line_string` arguments and rejects metadata types other than `info`, `print_variant` raises a `ValueError` when given neither a line nor a dictionary, and `sort_variants` rejects unknown sort modes instead of running plain `sort`
- Added type hints to `get_batches`, which no longer has the unused `results_queue` argument and returns no `None` chromosome for a VCF without variants
- Moved `check_individuals` from `genmod.utils` to `genmod.pedigree.check_individuals_in_vcf`, added type hints, and let its error name the individuals missing from the VCF
- Replaced the unmaintained `ped_parser` dependency (last release 2017, and it pulled in `pytest` for every install) with a `genmod.pedigree` module with the same behaviour for the `ped`, `fam`, `alt`, `cmms` and `mip` family types. Unknown family types and malformed ped lines now raise `ValueError` and `WrongLineFormat` instead of silently reading nothing or raising `SyntaxError`. An individual id that is used more than once (in the same family, or in two families, since ids are matched against the VCF sample names) now raises `PedigreeError` instead of the last line silently winning
- Removed the unused `six` dependency and the `importlib_resources` backport (`importlib.resources` in the standard library is used instead), and the unused Python 3.7 `importlib_metadata` import fallback
- Removed the `intervaltree` dependency: region annotation (`genmod annotate --regions`) now uses a small built-in `RegionIndex`, and numeric rank model intervals use `bisect`. Overlapping numeric intervals in a rank model are now an error when the model is loaded, instead of silently using one of them
- Added `&` to the `MostSevereConsequence` separators in the bundled rank models (`rank_model_cmms_v1.7`, `v1.9`, `genmod_test.v1.5`), so that multiple VEP consequences joined by `&` are all scored with whole-token matching ([#205](https://github.com/Clinical-Genomics/genmod/issues/205))
- Docs are now built with Zensical instead of mkdocs/mkdocs-material and deployed with the official GitHub Pages actions; bumped GitHub Actions to Node 24 versions ([#220](https://github.com/Clinical-Genomics/genmod/issues/220))
- Vendored the `Plugin` class and `split_strings` from the unmaintained `extract_vcf` package into `genmod.plugin` and removed the `extract_vcf` dependency. No change in behaviour
- Replaced the `pytabix` dependency with `pysam`, which ships prebuilt wheels ([#223](https://github.com/Clinical-Genomics/genmod/issues/223)). Minimum supported Python is now 3.11 (3.9 and 3.10 are end-of-life)
- Refreshed `uv.lock` so it only resolves for Python >= 3.11, and removed the unused `black`/`isort` config and `lint` dependency group ([#221](https://github.com/Clinical-Genomics/genmod/issues/221))
- **Scoring behaviour change:** `data_type = string` rules in rank models are now matched against whole tokens (the value split on the plugin's `separators`, a trailing VEP `(score)` ignored, for CSQ plugins only the `csq_key` column is searched) instead of as substrings of the raw value. This fixes e.g. `Pathogenic` matching `Likely_pathogenic` and `Conflicting_classifications_of_pathogenicity` ([#87](https://github.com/Clinical-Genomics/genmod/issues/87)). Rank models that relied on substring matching, e.g. a rule `AD` also matching `AD_dn`, will score differently. Set `exact_match = false` on a string plugin to keep the old substring matching for it

### Fixed
- Compound pairs are no longer missed when a parent has no call (`./.`) for one of the variants, e.g. when the mother is only called for one variant and the father only for the other ([#99](https://github.com/Clinical-Genomics/genmod/issues/99))

## [3.12.0]
### Changed
- Changed to use PS-tag instead of intervals to check for variants in phase with `genmod models --phased` ([#197](https://github.com/Clinical-Genomics/genmod/pull/197))
- Refactored the implementation of `check_compounds()` to improve maintainability ([#197](https://github.com/Clinical-Genomics/genmod/pull/197))
- Removed haploblock interval tree code and the `interval_tree` dependency in favour of PS-tag phasing check ([#197](https://github.com/Clinical-Genomics/genmod/pull/197))

### Fixed
- Models giving KeyError with `--phased` when variants lack region annotation ([#197](https://github.com/Clinical-Genomics/genmod/pull/197))


## [3.11.0]
### Added
- Pre-commit hooks with ruff for automatic check and format ([#200](https://github.com/Clinical-Genomics/genmod/pull/200))
### Changed
- Compounds `print_variant()` to use `cat` which provides significant speedups for large variants ([#189](https://github.com/Clinical-Genomics/genmod/pull/189))
- Return phased genotype string from Genotype class if variant is phased ([#195](https://github.com/Clinical-Genomics/genmod/pull/195))
- Slightly more readable Genotype class ([#195](https://github.com/Clinical-Genomics/genmod/pull/195))
- Logging to use standard hierarchy instead of stderr ([#203](https://github.com/Clinical-Genomics/genmod/pull/203))
- Multiprocessing `Manager` to `Queue` in score compounds ([#203](https://github.com/Clinical-Genomics/genmod/pull/203))
### Fixed
- Sorting command more inclusive for e.g. BusyBox sort for containers built with Bioconda ([#198](https://github.com/Clinical-Genomics/genmod/pull/198))
- Fix symbolic SVs being silently dropped when sharing the same CHROM,POS and REF  ([#191](https://github.com/Clinical-Genomics/genmod/pull/191))
- Print header in `genmod models` when running with `--processes 1` ([#199](https://github.com/Clinical-Genomics/genmod/pull/199))
- Fixed duplicate parameter `-s` in genmod models ([#202](https://github.com/Clinical-Genomics/genmod/pull/202))

## [3.10.2]
### Fixed
- Add scoring normalisation for flag lookup mode ([#177](https://github.com/Clinical-Genomics/genmod/pull/177))
- Fix crash on test for missing annotation key for phased mode ([#178](https://github.com/Clinical-Genomics/genmod/pull/178))
- Bugfixes related to multiprocessing stability and error handling ([#183](https://github.com/Clinical-Genomics/genmod/pull/183) and [#186](https://github.com/Clinical-Genomics/genmod/pull/186))
- Removed unused dependency ([#182](https://github.com/Clinical-Genomics/genmod/pull/182))

## [3.10.1]
### Fixed
- Documentation formatting for more modern mkdocs (pages to nav) ([#168](https://github.com/Clinical-Genomics/genmod/pull/168))
- Stable sort in bioconda (BusyBox sort) not recognizing long options ([#170](https://github.com/Clinical-Genomics/genmod/pull/170))
- Unstable `Annotation=` order in `genmod annotate --regions` ([#173](https://github.com/Clinical-Genomics/genmod/pull/173))

## [3.10]
### Changed
- Use `uv` with `hatchling` to build and publish ([#104](https://github.com/Clinical-Genomics/genmod/issues/143))
- Automation for Docker publish and mkdocs githubio ([#161](https://github.com/Clinical-Genomics/genmod/issues/161))
### Fixed
- The optional fields Source and Version are allowed in the VCF header([#106](https://github.com/Clinical-Genomics/genmod/pull/106))
- Released the constraint on Python 3.8 (collections, pkg_resources to importlib, tests) ([#142](https://github.com/Clinical-Genomics/genmod/pull/142))
- Update annotation examples ([#144](https://github.com/Clinical-Genomics/genmod/pull/144))
- Updated documentation with warning about compounds only being scored within the first family in the VCF ([#151](https://github.com/Clinical-Genomics/genmod/pull/151))
- Fixed sorting of variants ([#152](https://github.com/Clinical-Genomics/genmod/pull/152))
- genmod annotate for mitochondrial variants when using the `chrM` notation ([#157](https://github.com/Clinical-Genomics/genmod/pull/157))
- Fix linting issues ([#154](https://github.com/Clinical-Genomics/genmod/issues/154))
- genmod models adds headers to VCF even if it contains no variants ([#160](https://github.com/Clinical-Genomics/genmod/pull/160))

## [3.9]
- Fixed wrong models when chromosome X was named `chrX` and not `X` ([#135](https://github.com/Clinical-Genomics/genmod/pull/135))
- Added GitHub Actions workflows for automatic publishing to PyPI on release, and keep a changelog reminder ([#136](https://github.com/Clinical-Genomics/genmod/pull/136))
- Optional user defined threshold and penalty for compound scoring ([#138](https://github.com/Clinical-Genomics/genmod/pull/138))
- Update README with current github.io docs page ([#140](https://github.com/Clinical-Genomics/genmod/pull/140))

## [3.8.3]
- Fixed unstable compounds order in models output ([#134](https://github.com/Clinical-Genomics/genmod/pull/134))
- Added `six` to requirements.txt and setup.py ([#134](https://github.com/Clinical-Genomics/genmod/pull/134))

## [3.8.0]
- Rank score normalisation

## [3.7.4]

### Fixed
- OSError crashes due to socket address conflicts when using containers

## [x.x.x]

### Changed
- Adds support for escaped characters in FORMAT description header strings

### Fixed
- Documentation about cli options `strict` and `phased`
