# FAQ

**"cannot open (if the file exists, raise 'ulimit -n')"**
: Too many open files. Raise the limit before the run (`ulimit -n 50000`), or use fewer `--threads`.

**"GLIBCXX_... not found"**
: `SynDiv_c` was compiled with a GCC whose libstdc++ is not the system one. Rebuild with `-DCMAKE_INSTALL_RPATH=<that GCC>/lib64` (see [Installation](installation.md#from-source)), or use the conda package.

**A sample name with `_`, a duplicate name or the name `reference` is rejected**
: SynDiv joins sample names with `_` in its file names and uses `reference` for the reference genome. Rename the sample in the configuration file.

**samtools cannot read a `.fa.gz` genome**
: The genome is compressed with `gzip`. Use `bgzip`, or an uncompressed FASTA.

**A chromosome is missing from the results or "the reference genome does not include ..."**
: The chromosome names of the reference, the `.aligns`, the `syri.out` and the query genomes must match.

**The `.aligns` sections are in another order than the reference**
: SynDiv still works, but reads such files more than once; files made by `genome2SynDiv_config` are in reference order.
