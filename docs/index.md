# SynDiv

SynDiv measures syntenic diversity: at every base of a reference genome, the share of genome pairs (the reference and the query genomes) that are not syntenic there. It works from whole-genome alignments (show-aligns `.aligns`) and SyRI results (`syri.out`) of each query genome against the reference, and also gives window averages and a syntenic Fst between groups of genomes.

## How it works

`SynDiv` runs these steps in one command:

1. `multiinter`: the reference intervals where each set of query genomes is syntenic (SyRI `SYNAL`).
2. `coor`: the coordinates of those intervals on every query genome.
3. `no_syn`: the query regions outside them.
4. `no_syn_alignment`: aligns these regions between query genomes (minimap2) to find query–query synteny.
5. `cal`: the syntenic diversity of each reference base.
6. `window`: the average in sliding windows.

## Which page to read

- Installing: [Installation](installation.md).
- Preparing the reference and the configuration file, or making them from genomes: [Input files](input.md).
- Running the whole pipeline and choosing options: [Usage](usage.md).
- Running single steps, or computing Fst between groups: [Running the steps](steps.md).
- What each output file contains: [Output files](output.md).
- Common problems: [FAQ](faq.md).
- What changed in each version: [Changelog](changelog.md).

## Getting help

Every program prints its options with `-h` and its version with `--version`: `SynDiv`, `SynDiv_p`, `genome2SynDiv_config` and `SynDiv_c`. `SynDiv_c <command> -h` shows the options of one step.

## Citation

Du, ZZ., He, JB. & Jiao, WB. SynDiv: An efficient tool for chromosome collinearity-based population genomics analyses. Plant Communications (2024).

```{toctree}
:hidden:

installation
input
usage
steps
output
faq
changelog
```
