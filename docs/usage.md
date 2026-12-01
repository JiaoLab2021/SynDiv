# Usage

## Running the pipeline

```shell
ulimit -n 50000
SynDiv -r refgenome.fa -c configuration.txt --dir out --threads 10 --jobs 30
```

SynDiv writes every step into its own directory under `--dir` (the current directory by default) and logs each step, its commands, its progress and the warnings of its `SynDiv_c` command on stderr. The results are `out/cal/SynDiv.cal.out` (per base), `out/cal/SynDiv.cal.out.ins` (insertions) and `out/SynDiv.win.out` (windows); see [Output files](output.md).

## Options

Input files
: `-r, --reference FILE`: reference FASTA.
: `-c, --config FILE`: configuration file (see [Input files](input.md)).

Alignment of the non-syntenic regions
: `--synRatio FLOAT`: share of a region (0–1) aligned to another genome above which the pair counts as syntenic without aligning further genomes against it [0.8]. Lower is faster.
: `--nosynRatio FLOAT`: share below which the pair counts as non-syntenic in the same way [0.05]. Higher is faster.

Syntenic diversity
: `--mode normal|fast`: `fast` keeps all samples' results in memory and merges chromosomes in parallel; the results are the same [normal].
: `--buffer INT`: read buffer per input file, in MB [1].

Windows
: `--window INT`: window size in bp [5000].
: `--step INT`: step between window starts in bp [1000].

Parallel
: `--threads INT`: threads of `SynDiv_c` [10].
: `--jobs INT`: region alignments (samtools and minimap2) run at the same time [30].

Other
: `--dir DIR`: working directory [current directory].
: `--prefix STR`: prefix of the output file names [SynDiv].
: `--debug`: one job and one thread, keep the temporary files and print debug messages.

Whole numbers must be at least 1 and the two ratios between 0 and 1; SynDiv checks them, and the input files, before it starts.

## Resources

- Open files: `SynDiv_c cal` keeps the `.aligns` files of all later samples open in each thread, about 2 × genomes × threads files; raise the limit with `ulimit -n` before the run.
- Memory and time grow with the number of genomes and the reference length; `--mode fast` uses more memory.
- The results do not depend on `--threads`, `--jobs` or `--mode`.

## Re-running

Each step clears its own directory before it starts, so a run in the same `--dir` replaces the previous one. Use another `--dir` (or `--prefix`) to keep both.
