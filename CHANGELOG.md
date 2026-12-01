# Changelog

## v1.2-r9 (code structure and syntenic diversity fixes) (2026-12-01)

### Added

- `--version` for all programs.
- Bash Tab completion (`completion/syndiv.bash`; automatic in conda).
- User documentation on Read the Docs (https://syndiv.readthedocs.io), linked from the README.

### Changed

- Syntenic diversity results change because of the fixes below.
- Clearer code layout and one log format for all programs; each `SynDiv_c` step keeps its log in its step directory.
- Invalid options and duplicate sample names stop with an error at start.
- `multiinter` intervals no longer share their boundary base and have a 0/1 column for every sample.

### Fixed

- `cal`: chromosomes after the first could use the alignments of another chromosome, so multi-chromosome genomes got wrong values.
- `cal`: wrong values after a shared inversion and after the last syntenic interval of a chromosome.
- `multiinter`: wrong samples at interval ends; a hang or crash when a sample has no SYNAL.
- `coor`: a sample was taken as non-syntenic in an interval inside a deletion of its syntenic alignment, or where another of its alignments overlaps the start.
- `no_syn`: the query sequence before the first syntenic interval was missing.
- `window`: each window was shifted one base to the left.
- A failed command or step did not stop the run; its sample pairs were counted as non-syntenic.
- `genome2SynDiv_config` put failed samples into the configuration and exited 0.
- Long options such as `--reference` and `--config` were rejected.
- Chromosome names with `_` or `#`, FASTA headers with a description, blank lines and some `.gz` inputs were not handled.
