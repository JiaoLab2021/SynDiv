# Output files

`SynDiv` writes into `--dir`; `SynDiv` below stands for `--prefix`. Each step directory also has `SynDiv.<step>.log`, the messages of that step's `SynDiv_c` command. All coordinates are 1-based and inclusive.

## Results

`cal/SynDiv.cal.out`
: One line per reference base: `#CHROM`, `POS`, `All_States` (genome pairs, n(n+1)/2 for n query genomes plus the reference), `Syntenic_States` (pairs syntenic at this base) and `Syntenic_Diversity` = 1 − Syntenic_States / All_States.

`cal/SynDiv.cal.out.ins`
: Insertions that have no position on the reference: `#CHROM`, `POS` (the reference base where they start) and `Syntenic_Diversity`.

`SynDiv.win.out`
: `#CHROM`, `START`, `END` and `Syntenic_Diversity`, the mean of the bases START–END.

## Intermediate files

`multiinter/SynDiv.multiinter.out`
: Reference intervals with the same set of syntenic samples: chromosome, start, end, number of samples, their names, then one 0/1 column per sample.

`coor/SynDiv.coor.out`
: For each interval of `multiinter` (and each gap between them): chromosome, start and end, then sample name, start and end on that sample (`0 0`: not syntenic there).

`no_syn/<sample>.length` and `no_syn/SynDiv.no_syn.out`
: The chromosome lengths of each query genome, and the query regions outside the syntenic intervals: chromosome, reference position, then `sample:start-end;...` per sample.

`no_syn_alignment/<sample1>_<sample2>.syn.out` and `no_syn_alignment/SynDiv.no_syn_alignment.out`
: The syntenic blocks found between two samples in those regions, and the list of these files (`sample1 sample2 file`).

## Syntenic Fst

`SynDiv_c Fst` writes `#CHROM`, `POS`, the diversity of each group (one column per group file), `Population_SynDiv` (the whole group) and `Syn_Fst`.
