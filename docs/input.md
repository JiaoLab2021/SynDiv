# Input files

## Reference

`-r FILE`: FASTA, plain or compressed. Sequence names must be unique. The results follow its sequence order.

## Genomes

`-g FILE ...`: FASTA files (plain or bgzip) or list files with one FASTA path per line. Both can be mixed and `-g` can be repeated.

```shell
SynDiv cal -r ref.fa -g A.fa B.fa.gz
SynDiv cal -r ref.fa -g genomes.txt C.fa
```

- The sample name is the file name without `.gz` and `.fa`, `.fasta` or `.fna`: `B.fa.gz` is `B`. Names must be unique, without whitespace, `,` or `:`.
- Compressed genomes must use `bgzip`, not `gzip`.
- The FASTA indexes go to `00-fai/`, so genome directories can be read-only.

Chromosome names need not match the reference: each reference sequence takes the sample sequence that covers most of it in the alignments. A sample is MISSING on a reference sequence, and left out of its pairs, if nothing is matched or its syntenic alignments cover less than 10% of it. `-d` prints the matches.

## Groups

`--groups FILE`: `sample<TAB>group` per line; at least 2 groups of 2 samples. Samples not listed count only in the whole population. Lines starting with `#` are skipped.

```
An-1	g1
C24	g1
Eri	g2
Kyo	g2
```

## Regions

`--whole FILE` and `--skip FILE`: BED (0-based, 3+ columns). Whole regions, such as centromeres, are compared as whole sequences, one row each; skipped regions get no pairs. They may not overlap or touch. See [Whole and skipped regions](steps.md#whole-and-skipped-regions).
