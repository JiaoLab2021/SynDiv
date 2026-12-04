# Usage

```shell
SynDiv cal -r FILE -g FILE ... [options]  # compute syntenic diversity
SynDiv window -i FILE [options]           # average a cal result in other windows
```

## cal

```shell
SynDiv cal -t 16 -r ref.fa -g genomes.txt
SynDiv cal -t 16 -r ref.fa -g genomes.txt --groups groups.tsv --ins --whole cen.bed
```

`-h` shows the common options, `-H` all of them:

```
Usage: SynDiv cal -r FILE -g FILE ... [options]

Compute syntenic diversity at each reference position

Author: Zezhen Du
Contact: dzz0539@gmail.com or dzz0539@163.com

Input/Output:
  -r, --reference    FILE        reference genome (FASTA)
  -g, --genomes      FILE ...    genomes: FASTA files, or files listing one path per line
  --groups           FILE        sample<TAB>group per line; also compute Fst between the groups
  --whole            FILE        BED of regions compared as whole sequences, e.g. centromeres
  --skip             FILE        BED of regions to leave out
  -p, --prefix       STR         prefix of the output files in 02-result/ [out]
                                  * <prefix>.{cal,ins,win,fst}.bed.gz
                                  * <prefix>.html

Index options:
  -k, --kmer         INT         k-mer length of the minimizers [19]
  -w, --window       INT         minimizer window [19]

Alignment options:
  -x, --preset       STR         minimap2 preset: asm5, asm10 or asm20 [asm10]
  -z, --zdrop        INT         stop extending an alignment where its score drops INT below the best [200]
  -K, --batch        NUM         minibatch size for alignment [2G]
  --min_freq         FLOAT       ignore the most repetitive FLOAT fraction of minimizers [0.0002]
  --max_occ          INT         ignore minimizers seen more than INT times [100]

Diversity options:
  --ins                          also compute the diversity of inserted sequences
  --win_size         INT         window size in bp [5000]
  --win_step         INT         step size in bp [1000]

Syntenic options:
  --min_iden         FLOAT       min identity of a syntenic block [0.9]
  --whole_cov        FLOAT       min share of two --whole sequences in syntenic blocks to count as syntenic [0.17]
  --max_tests        INT         test each base against at most INT representatives; 0: no limit [4]
  --max_pairs        INT         representatives to align each sequence to; 0: all [16]
  --win_flank        INT         after the first alignment, align only INT bp around the tested bases; 0 aligns whole sequences [1000]

General options:
  -t, --threads      INT         number of threads [10]
  --resume                       reuse the files an earlier run finished
  -d, --debug                    print debug messages
  -h, --help                     show this help
  -H, --advanced                 also show the advanced options
```

Notes:

- `-x`: `asm5`, `asm10` and `asm20` suit about 0.1%, 1% and 5% divergence. The same options map the genomes to the reference and align the samples to each other.
- `-K`, `-t`: lower values use less memory; the results stay the same.
- `--whole`: for tandem repeat arrays such as centromeres, where base-by-base synteny means little. See [Whole and skipped regions](steps.md#whole-and-skipped-regions).
- `--min_iden`: as in SyRI; used for all alignments, including the `--whole` chains.
- `--whole_cov`: tandem arrays change fast, so even related samples share only part of them. On Arabidopsis CEN1, samples of one array type scored 0.29 to 0.88 and other pairs at most 0.10.
- `--max_pairs`, `--max_tests`, `--win_flank`: bound the work of grouping; `0` removes each limit. See [Grouping caps](steps.md#grouping-caps).
- Windows are `[i × step, min(i × step + size, L))`; a window is the length-weighted mean of its rows with pairs.

## window

```shell
SynDiv window -i 02-result/out.cal.bed.gz --win_size 10000 --win_step 5000 -o out_10k.win.bed.gz
```

```
Usage: SynDiv window -i FILE [options]

Average syntenic diversity in sliding windows

Input/Output:
  -i, --input     FILE    <prefix>.cal.bed.gz from cal
  -o, --output    FILE    output file [out.win.bed.gz]

Diversity options:
  --win_size      INT     window size in bp [5000]
  --win_step      INT     step size in bp [1000]

General options:
  -h, --help              show this help
```

The values are the same as `cal` gives with the same `--win_size` and `--win_step`.

## Re-running

`cal` writes `00-fai/` (FASTA indexes), `01-paf/` (alignments) and `02-result/` in the current directory. Files are written as `.tmp` and renamed when complete.

With `--resume`, it reuses the finished indexes and alignments, and the `cal` and `ins` results if the inputs and options that affect them are unchanged (`-t`, `-K` and `-d` do not count); otherwise the log says `Recomputing`. Windows and Fst are always rewritten. Use it after an interruption or to change only the windows.

Use one directory per analysis.
