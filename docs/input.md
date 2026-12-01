# Input files

## Reference genome

A FASTA file, plain or gzip. Its chromosome names must be the ones used in the `.aligns` and `syri.out` files, and the query genomes must name their chromosomes the same way.

## Configuration file

One line per query genome, four tab-separated columns:

```
sample1    sample1.fa    sample1.aligns    sample1.syri.out
sample2    sample2.fa    sample2.aligns    sample2.syri.out
```

- Sample name, without `_` (SynDiv joins sample names with `_` in its file names); every name must be different and not `reference`.
- Genome FASTA of the sample. Plain or bgzip (`bgzip`, not plain `gzip`, because samtools reads regions from it); SynDiv writes `.fai` (and `.gzi`) next to it if missing, so the directory must be writable.
- `.aligns`: the show-aligns output of the sample against the reference, the sections of all chromosomes in one file, in the order of the reference FASTA.
- `syri.out`: the SyRI output of the same alignment.

Relative paths are relative to the directory where you start SynDiv. Empty lines and lines starting with `#` are skipped. The `.aligns` and `syri.out` files may be gzip-compressed.

## Making the configuration file from genomes

`genome2SynDiv_config` aligns each genome to the reference and writes the configuration file:

```shell
genome2SynDiv_config -r refgenome.fa -c genomes.txt -o SynDiv.config --jobs 3 --threads 10
```

`genomes.txt` has two columns, sample name and genome FASTA. For each sample it runs, in `nucmer_syri/`:

```shell
nucmer -l 40 -g 90 -c 100 -b 200 -t THREADS -p SAMPLE refgenome.fa SAMPLE.fa
delta-filter -1 -i 90 -l 100 SAMPLE.delta > SAMPLE.filter.delta
show-coords -THrd SAMPLE.filter.delta > SAMPLE.coords
show-aligns -r SAMPLE.filter.delta CHR CHR > SAMPLE.CHR.aligns     # for each reference chromosome
cat SAMPLE.*.aligns > SAMPLE.aligns                                 # in reference order
syri -c SAMPLE.coords -d SAMPLE.filter.delta -r refgenome.fa -q SAMPLE.fa --nc 5 --all --prefix SAMPLE.
```

It needs MUMmer4 (`nucmer`, `delta-filter`, `show-coords`, `show-aligns`) and SyRI on `PATH`. `--jobs` samples run at the same time, each nucmer with `--threads` threads. A gzip reference or genome is first decompressed into `nucmer_syri/`, because nucmer cannot read gzip; the configuration file keeps the original genome paths.
