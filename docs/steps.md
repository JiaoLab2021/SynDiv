# How SynDiv works

Steps 2 to 5 run for one reference sequence at a time. Coordinates are 0-based.

## 1. Mapping

Every genome is mapped to one minimap2 index of the reference (preset `-x`). Each reference sequence takes the sample sequence whose primary alignments cover most of it, one to one. The alignments of matched pairs go to `01-paf/`.

## 2. Synteny

The SyRI method, ported to C++:

1. Alignments are cut at insertions or deletions over 100 bp.
2. Blocks need identity above `--min_iden` and over 100 bp on both genomes.
3. The sample is reverse complemented if reverse blocks dominate.
4. The syntenic blocks are the best collinear chain; inversions are then found as in SyRI.

Reference bases in syntenic blocks are SYN. A sample whose syntenic blocks cover less than 10% of a reference sequence is MISSING there.

## 3. Junctions

A junction is a gap of at least 200 bp on the sample between two syntenic blocks, or between a sequence end and a block. Each non-SYN reference base is lifted through the other blocks:

| State | Counted as |
|---|---|
| SYN | syntenic with the reference and the other SYN samples |
| no lift | one group with the other samples without a lift |
| in a junction | grouped in step 4 |
| elsewhere | on its own |

## 4. Grouping

Junctions are processed in `-g` order. Each is aligned to the earlier representatives that share lifted bases with it, in `-g` order and with the same minimap2 options, at most `--max_pairs` of them. A base joins a representative's group if one syntenic block covers both bases; bases that join none make the junction a new representative. So a common haplotype costs one alignment, and B is never aligned to C once both joined A.

### Grouping caps

| Option | Default | Effect |
|---|---|---|
| `--max_tests` | 4 | test each base against at most 4 representatives |
| `--max_pairs` | 16 | align each junction to at most 16 representatives |
| `--win_flank` | 1000 | after the first alignment, align only 1 kb around the bases still tested |

Bases left over count on their own. `0` removes a cap. The caps matter only where many samples are not syntenic to each other, such as centromeres not given in `--whole`.

## 5. Counting

At each base the genomes fall into disjoint groups; the syntenic pairs are the sum of C(m, 2) over them, out of C(N, 2). A row is written whenever a count changes. Windows and Fst come from these counts.

## Whole and skipped regions

In tandem arrays such as centromeres a base aligns to an arbitrary repeat copy, so base-by-base synteny means little. `--whole` regions are compared as whole sequences; `--skip` regions are left out.

1. **Segments.** A sample's segment lies between its syntenic blocks flanking the region. It is left out if a block is farther than max(100 kb, region length), or the segment is over 50% N. Segments under 200 bp form one group (region absent).
2. **Groups.** Segments are mapped chain-only (no base-level alignment). Chains with identity above `--min_iden` and over 100 bp on both sides are blocks; the score is the smaller share of the two sequences in the heaviest one-to-one chain of blocks. Pairs with score ≥ `--whole_cov` are syntenic. Segments are first compared with the reference, then grouped by representatives in `-g` order. A segment is aligned to a representative only if it is among its `--max_pairs` most similar so far (shared minimizers).
3. **Junctions** touching a region are not grouped; their bases count on their own.
4. **Rows.** Each region is one row. A skipped region has no pairs.

## Insertions

With `--ins`, runs over 100 bp in a junction that no reference base lifts to are inserted bases. A second pass, with the rules of step 4, groups them; the nearest predecessors are aligned first. For each inserted base the carriers form one group and the other genomes another. This pass does not change the other results.
