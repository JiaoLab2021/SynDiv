# Installation

## With conda

```shell
conda create -n syndiv -c duzezhen -c conda-forge syndiv
conda activate syndiv
```

## From source

Needs Linux, CMake 3.15+, GCC 8+ and zlib. minimap2 and htslib are submodules and are built with SynDiv.

```shell
git clone --recursive https://github.com/JiaoLab2021/SynDiv.git
cd SynDiv
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=/path/to/SynDiv
cmake --build build -j 4 && cmake --install build
echo 'export PATH="/path/to/SynDiv/bin:$PATH"' >> ~/.bashrc
echo 'source /path/to/SynDiv/bin/completion/syndiv.bash' >> ~/.bashrc  # Tab completion
source ~/.bashrc
```

- Cloned without `--recursive`: run `git submodule update --init --recursive`.
- Built with a non-system GCC (such as a cluster module): add `-DCMAKE_INSTALL_RPATH=<that GCC>/lib64` to the first `cmake`.

## Test

```shell
mkdir test_run && cd test_run
SynDiv cal -r ../test/genome/refgenome.fa -g ../test/genome/{An-1,C24,Cvi,Eri,Kyo,Ler,Sha}.fa \
    --groups ../test/groups.tsv --ins -t 2
```
