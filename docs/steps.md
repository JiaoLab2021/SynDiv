# Running the steps

`SynDiv` runs these commands for you; run them yourself to redo one step or to use your own intermediate files. Every command takes `-h`. `-n` gives the sample names in the order of the input files; without it they come from the file names.

```shell
# 1. Reference intervals shared by each set of samples (SyRI SYNAL)
SynDiv_c multiinter -i A.syri.out B.syri.out C.syri.out -n A B C -o SynDiv.multiinter.out

# 2. Their coordinates on each query genome
SynDiv_c coor -s SynDiv.multiinter.out -i A.aligns B.aligns C.aligns -n A B C -t 10 -o SynDiv.coor.out

# 3. The query regions outside them (chromosome lengths: chr<TAB>length)
SynDiv_c no_syn --coor SynDiv.coor.out --lengths A.length B.length C.length -n A B C -o SynDiv.no_syn.out

# 4. Align those regions between samples (genomes.txt: sample<TAB>genome)
SynDiv_p -i SynDiv.no_syn.out -c genomes.txt --dir . --jobs 30

# 5. Syntenic diversity per reference base (also writes SynDiv.cal.out.ins)
SynDiv_c cal -r refgenome.fa --coor SynDiv.coor.out --no_syn SynDiv.no_syn.out \
    --syri_outs no_syn_alignment/SynDiv.no_syn_alignment.out \
    --aligns A.aligns B.aligns C.aligns -n A B C -t 10 -o SynDiv.cal.out

# 6. Window averages
SynDiv_c window -r refgenome.fa -i SynDiv.cal.out -w 5000 -s 1000 -o SynDiv.win.out
```

Without `-o`, a command writes to stdout; an output name containing `.gz` is written compressed.

## Syntenic Fst

Run SynDiv once for each group of genomes and once for all of them together (same reference), then:

```shell
SynDiv_c Fst -c group1/cal/SynDiv.cal.out group2/cal/SynDiv.cal.out all/cal/SynDiv.cal.out -o SynDiv.fst.out
```

Give the groups first and the whole group last; SynDiv_c recognises the whole group as the file with the most genomes.
