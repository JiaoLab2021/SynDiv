# Output files

| File | Content |
|---|---|
| `00-fai/<sample>.fai` (`.gzi`) | FASTA index of each genome |
| `01-paf/<sample>.paf.gz` | alignments of each genome to the reference |
| `02-result/<prefix>.cal.bed.gz` | syntenic diversity of each reference segment |
| `02-result/<prefix>.ins.bed.gz` | diversity of inserted sequences (`--ins`) |
| `02-result/<prefix>.win.bed.gz` | window averages |
| `02-result/<prefix>.fst.bed.gz` | syntenic Fst between groups (`--groups`) |
| `02-result/<prefix>.html` | overview page, opens offline |

`<prefix>` is `-p` [out]. The `.bed.gz` files are bgzipped with a `.csi` index, 0-based with END excluded, and start with `##` header lines describing each column. Values have 6 significant digits.

```shell
tabix 02-result/out.cal.bed.gz Chr1:1000-2000
```

## cal

One row per reference segment; a new row starts wherever a count changes. Each whole or skipped region is one row.

```
#CHROM	START	END	Pairs	Syntenic_Pairs	Syntenic_Diversity	Grouped_Pairs	Grouped_Syntenic_Pairs	g1_Pairs	g1_Syntenic_Pairs	g2_Pairs	g2_Syntenic_Pairs	Region
Chr1	0	98	28	21	0.25	21	21	3	3	6	6	base
Chr1	98	277	28	16	0.428571	21	15	3	3	6	3	base
```

| Column | Meaning |
|---|---|
| `Pairs` | C(N, 2), N = the reference + the samples present on CHROM (placed in the region for a whole row) |
| `Syntenic_Pairs` | pairs syntenic here |
| `Syntenic_Diversity` | 1 − Syntenic_Pairs / Pairs; NA if Pairs is 0 |
| `Grouped_*` | the same among the grouped samples, without the reference (`--groups`) |
| `<g>_*` | the same within group `<g>` (`--groups`) |
| `Region` | `base`, `whole` or `skip` |

In the example 8 genomes give 28 pairs; at `Chr1:1-98` 21 are syntenic, so the diversity is 0.25.

One line per base (1-based):

```shell
zcat 02-result/out.cal.bed.gz | awk -v OFS='\t' '!/^#/ {for (p = $2; p < $3; ++p) print $1, p + 1, $6}'
```

## ins

One row per inserted sequence that represents a group of samples.

```
#CHROM	START	END	Length	Carriers	Pairs	Syntenic_Pairs	Syntenic_Diversity	Owner	Owner_Seq	Owner_Start	Owner_End	Owner_Strand
Chr1	0	98	487	1	13636	10227	0.25	Eri	Chr1	0	487	+
```

| Column | Meaning |
|---|---|
| `START`, `END` | reference gap around the insertion; an empty gap is written as the base before it |
| `Length` | inserted bases of this row |
| `Carriers` | genomes carrying them, the Owner included |
| `Pairs` | Length × C(N, 2) |
| `Syntenic_Pairs` | pairs agreeing on carrying each base, summed |
| `Syntenic_Diversity` | 1 − Syntenic_Pairs / Pairs |
| `Owner`, `Owner_Seq`, `Owner_Start`, `Owner_End`, `Owner_Strand` | where the sequence is in the Owner's FASTA |

## win

| Column | Meaning |
|---|---|
| `Syntenic_Diversity` | length-weighted mean of the rows with pairs; NA if none |

## fst

One row per cal segment.

| Column | Meaning |
|---|---|
| `Grouped_Syntenic_Diversity` | D_T, among the samples of all groups |
| `<g>_Syntenic_Diversity` | D_g, within group `<g>` |
| `Syntenic_Fst` | max(0, 1 − D_S / D_T), D_S = Σ n_g D_g / Σ n_g; NA if fewer than 2 groups have 2+ samples or D_T is 0 |

Only groups with 2 or more samples present count.
