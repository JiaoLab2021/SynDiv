# SynDiv

SynDiv computes syntenic diversity from genome assemblies: for each reference segment, the share of genome pairs (the reference and the samples) that are not syntenic. It also reports inserted sequences, window averages and the syntenic Fst between groups.

`SynDiv cal`:

1. maps each genome to the reference and matches the chromosomes;
2. finds the syntenic alignments;
3. lifts the non-syntenic bases to the sample sequences;
4. groups these sequences across samples by aligning them to representatives;
5. counts the syntenic pairs at each base.

`SynDiv window` averages a `cal` result in other windows. See [How SynDiv works](steps.md).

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
