# FAQ

**How long does it take, and how much memory?**
: Mapping costs about as much as `minimap2 -x asm10` on each genome; the later steps grow about linearly with the samples. Memory comes mostly from the reference index and `-t`/`-K`, not from the number of genomes.

**Do results depend on `-t`?**
: No. Only `##Command` and the html timestamp differ.

**"is compressed with gzip"**
: Run `gunzip X.fa.gz && bgzip X.fa`.

**"unknown sample" in the groups file**
: Sample names are the `-g` file names without `.gz` and `.fa`, `.fasta` or `.fna`.

**A sample is MISSING on a chromosome**
: Nothing was matched, or its syntenic alignments cover under 10%. Run with `-d`.

**"GLIBCXX_... not found"**
: See the RPATH note in [Installation](installation.md#building-on-linux), or use conda.

**Can I give my own alignments?**
: No. SynDiv maps the genomes itself so that all alignments use the same settings.

**Centromeres and rDNA**
: Base-by-base synteny means little in tandem arrays. Give them with `--whole` or `--skip`.

**Samples without an aligned base**
: At a base, all samples without an aligned base form one group, as in earlier versions. Where many samples fail to align, the diversity is lower.

**Why do results differ from 1.2-r9?**
: Mostly in centromeres: r9 (nucmer, `delta-filter -1`) dropped most alignments there and counted the unaligned samples as one group. Outside centromeres and rDNA the 5 kb windows of 33 Arabidopsis genomes correlate at 0.94. See the [Changelog](changelog.md).
