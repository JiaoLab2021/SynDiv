# Installation

## Install via conda

```shell
conda create -n syndiv -c duzezhen -c conda-forge syndiv
conda activate syndiv
```

Tab completion is loaded by `conda activate`.

## Building on Linux

Needs CMake 3.15+, GCC 8+ and zlib. minimap2 and htslib are submodules and are built with SynDiv.

```shell
git clone --recursive https://github.com/JiaoLab2021/SynDiv.git
cd SynDiv
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j 8
```

Add to `~/.bashrc`:

```shell
export PATH="/path/to/SynDiv/build:$PATH"
_syndiv_completion_file="/path/to/SynDiv/completion/syndiv.bash"
if [[ -f "$_syndiv_completion_file" ]]; then
    source "$_syndiv_completion_file"
fi
unset _syndiv_completion_file
```

- Cloned without `--recursive`: run `git submodule update --init --recursive`.
- Built with a non-system GCC (such as a cluster module): add `-DCMAKE_BUILD_RPATH=<that GCC>/lib64` to the first `cmake`.

## Test

```shell
mkdir test_run && cd test_run
SynDiv cal -r ../test/genome/refgenome.fa -g ../test/genome/{An-1,C24,Cvi,Eri,Kyo,Ler,Sha}.fa \
    --groups ../test/groups.tsv --ins -t 2
```
