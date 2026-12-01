# Installation

## With conda

```shell
conda create -n syndiv -c duzezhen -c bioconda -c conda-forge syndiv
conda activate syndiv
SynDiv --version
```

This installs SynDiv with Python, samtools and minimap2, and turns on Tab completion. `genome2SynDiv_config` also needs MUMmer4 and SyRI, which are not included (see [Input files](input.md#making-the-configuration-file-from-genomes)).

## From source

Requirements: Linux, CMake 3.15 or newer, a C++17 compiler (GCC 7.3 or newer) with zlib, Python 3.8 or newer with numpy, pandas and pysam, samtools 1.15 or newer and minimap2 2.20 or newer.

```shell
git clone https://github.com/JiaoLab2021/SynDiv.git
cd SynDiv
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/path/to/SynDiv
cmake --build build -j 4
cmake --install build
export PATH=/path/to/SynDiv/bin:$PATH
```

`bin/` then holds `SynDiv`, `SynDiv_p`, `genome2SynDiv_config` and `SynDiv_c`; keep its subdirectories next to them, the Python scripts look for them there.

If you compile with a GCC that is not the system one (for example a cluster module), add `-DCMAKE_INSTALL_RPATH=<that GCC>/lib64`: SynDiv starts `SynDiv_c` with only `PATH` set, so it cannot rely on `LD_LIBRARY_PATH`.

## Check the installation

```shell
cd test
SynDiv -r genome/refgenome.fa -c configuration.txt --dir out --threads 2 --jobs 2
```

It takes a few seconds and writes `out/SynDiv.win.out` and `out/cal/SynDiv.cal.out`.

## Tab completion

Conda turns it on automatically. From source, add to `~/.bashrc`:

```shell
source /path/to/SynDiv/bin/completion/syndiv.bash
```
