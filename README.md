# SynDiv

<!-- [![GitHub Downloads](https://img.shields.io/github/downloads/JiaoLab2021/SynDiv/total.svg?style=social&logo=github&label=Download)](https://github.com/JiaoLab2021/SynDiv/releases) -->
<!-- [![BioConda Install](https://img.shields.io/conda/dn/bioconda/syndiv.svg?style=flag&label=BioConda%20install)](https://anaconda.org/bioconda/syndiv) -->
[![GitHub last commit](https://img.shields.io/github/last-commit/JiaoLab2021/syndiv.svg?label=Last%20commit&logo=github&style=flat)](https://github.com/JiaoLab2021/SynDiv/releases)
[![Build Status](https://github.com/JiaoLab2021/SynDiv/actions/workflows/ci.yaml/badge.svg)](https://github.com/JiaoLab2021/SynDiv/actions)

SynDiv computes syntenic diversity from genome assemblies: for each reference segment, the share of genome pairs that are not syntenic. It also reports inserted sequences, window averages and the syntenic Fst between groups.

## Installation

### Install via conda

```shell
conda create -n syndiv -c conda-forge -c bioconda syndiv
```

Tab completion is loaded by `conda activate syndiv`.

### Building on Linux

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

## Usage

```shell
# FASTA files
SynDiv cal -t 16 -r ref.fa -g a.fa b.fa.gz
# one FASTA path per line; Fst
SynDiv cal -t 16 -r ref.fa -g genomes.txt --groups groups.tsv
# compare centromeres as whole sequences
SynDiv cal -t 16 -r ref.fa -g genomes.txt --whole cen.bed
# skip centromere regions
SynDiv cal -t 16 -r ref.fa -g genomes.txt --skip cen.bed
# window averages
SynDiv window -i 02-result/out.cal.bed.gz --win_size 10000 -o out_10k.win.bed.gz
```

```shell
# test data
mkdir test_run && cd test_run
SynDiv cal -r ../test/genome/refgenome.fa \
    -g ../test/genome/{An-1,C24,Cvi,Eri,Kyo,Ler,Sha}.fa \
    --groups ../test/groups.tsv --ins -t 2
```

## Output

| File in `02-result/` | Content |
|---|---|
| `out.cal.bed.gz` | syntenic diversity of each reference segment |
| `out.ins.bed.gz` | diversity of inserted sequences (`--ins`) |
| `out.win.bed.gz` | window averages |
| `out.fst.bed.gz` | syntenic Fst between groups (`--groups`) |
| `out.html` | overview page |

See the [documentation](https://syndiv.readthedocs.io) for details.

## Citation

[SynDiv_article]: https://www.cell.com/plant-communications/fulltext/S2590-3462(24)00425-5
[SyRI_article]: https://genomebiology.biomedcentral.com/articles/10.1186/s13059-019-1911-0
[minimap2_article]: https://academic.oup.com/bioinformatics/article/34/18/3094/4994778
[htslib_article]: https://doi.org/10.1093/gigascience/giab007

*  Du, ZZ., He, JB. & Jiao, WB. [SynDiv: An efficient tool for chromosome collinearity-based population genomics analyses.][SynDiv_article] Plant Communications (2024)

*  Goel, M., Sun, H., Jiao, WB. et al. [SyRI: finding genomic rearrangements and local sequence differences from whole-genome assemblies.][SyRI_article] Genome Biol 20, 277 (2019)

*  Heng Li, [Minimap2: pairwise alignment for nucleotide sequences,][minimap2_article] Bioinformatics, Volume 34, Issue 18, September 2018, Pages 3094–3100

*  Bonfield, J. K., Marshall, J., Danecek, P. et al. [HTSlib: C library for reading/writing high-throughput sequencing data.][htslib_article] GigaScience, Volume 10, Issue 2, February 2021, giab007

## License

MIT
