# CMflash 1.0

CMflash discovers conserved RNA sequence and secondary structure motifs in
unaligned sequences. This C++ reimplementation of [CMfinder](https://doi.org/10.1093/bioinformatics/btk008)
searches for local structures with one or two hairpins, compares candidates
by tree alignment, and refines the resulting motifs with covariance models.

## Build

Use GNU Make 3.81 or later and C11 and C++11 compilers on a POSIX system.
The source distribution includes the required parts of Infernal 1.1.5,
HMMER 3.4, Easel 0.49, and ViennaRNA 2.7.2. The build works offline.

```sh
make -j4
bin/cmflash --version
```

The build enables OpenMP when the C++ compiler can compile and link with
`-fopenmp`. To select GCC explicitly, run `make -j4 CC=gcc CXX=g++`.
For a serial build, run `make -j4 OPENMP_FLAGS=`. Run `make clean` before
changing compilers or build flags. On systems with BSD Make, use `gmake`.

## Quick start

Run the following commands from the project directory with six synthetic
RNA sequences.

```sh
cat > example.fa <<'FASTA'
>seq1
AUCGAUGUGCGACCGAGCUUUCGGCUCGGUCGCACAUCGUAAG
>seq2
GGCAGUGUGCGACUGAGCUUUCGGCUCAGUCGCACACUGCUUA
>seq3
GUCGACGUGUGACCGAGCUUACGGCUCGGUCACACGUCGUCAA
>seq4
UGCAACGUGCGACUGAGCUUACGGCUCAGUCGCACGUUGCUGA
>seq5
CCUGCUGUGUGACCGAGCUUUCGGCUCGGUCACACAGCAGGUA
>seq6
UCGACUGUGCGACCGAGCUUACGGCUCGGUCGCACAGUCGUUG
FASTA
bin/cmflash -i example.fa -o motifs.sto --yao-score
cat motifs.sto
```

Each reported motif occupies one Stockholm alignment, starting with
`# STOCKHOLM 1.0` and ending with `//`. The `#=GC SS_cons` line shows the
consensus secondary structure. With `--yao-score`, the `#=GF YAO_SCORE` line
gives the motif score. This example produces one alignment.

To analyze your own FASTA file with four threads in an OpenMP build, run

```sh
bin/cmflash -i input.fa -o results.sto -t 4 --yao-score
```

## Input and output

- Give each FASTA record a nonblank name and a nonempty sequence. Use unique,
  whitespace-free names. Sequences may span multiple lines.
- CMflash accepts A, C, G, U, and T in either case. If a sequence contains
  any other character, including N or a gap, CMflash skips the entire record
  and prints a warning.
- CMflash considers initial intervals of 30–99 nucleotides in each sequence.
  Candidate generation and refinement use the Turner 1999 energy parameters.
- Choose a separate output path. **An existing output file is overwritten.**
  If no motif is reported, the output contains no Stockholm alignments.

## Options

| Option | Description |
| --- | --- |
| `-i FILE`, `--input FILE` | Input FASTA file (required). |
| `-o FILE`, `--output FILE` | Output Stockholm file (required). |
| `-t N`, `--threads N` | Use up to N threads. An OpenMP build uses `OMP_NUM_THREADS` if set and otherwise defaults to one thread. |
| `-c N`, `--max-candidates-per-sequence N` | Keep up to N candidates per sequence for each hairpin class (default 20). |
| `-n N`, `--max-initial-motifs N` | Refine up to N initial motifs per hairpin class (default 5). |
| `--yao-score` | Score and sort the final motifs by decreasing Yao score. |
| `--version` | Print the version. |
| `-h`, `--help` | Show usage. |

All values of N must be positive integers. More than one thread requires OpenMP.
By default, CMflash reports motifs in seed order. With `--yao-score`, ties
retain seed order and undefined scores follow finite scores. The ranking
formula appears in the online appendix to [Yao et al. (2007)](https://doi.org/10.1371/journal.pcbi.0030126).

## Benchmarks

The [benchmark datasets](benchmarks/README.md) contain the exact search
inputs used in the study. The [Rfam dataset](benchmarks/rfam/README.md)
includes 230 families with reference structures for evaluating accuracy.
The [cyanobacterial dataset](benchmarks/cyano/README.md) includes 14 larger
sets for measuring runtime and memory use. See the [dataset index](benchmarks/datasets.tsv)
and [data sources and terms](benchmarks/DATA_SOURCES.md).

## Citation

If you use CMflash in your research, please cite the following manuscript.

> Fukunaga, T. *CMflash: a faster reimplementation of CMfinder for RNA structural motif discovery*. Manuscript in preparation.

Citation metadata is available in [CITATION.cff](CITATION.cff).

For the original CMfinder method, see [Yao, Weinberg, and Ruzzo (2006)](https://doi.org/10.1093/bioinformatics/btk008).

## License and acknowledgments

The [BSD 3-Clause License](LICENSE) applies to CMflash's own code.
The bundled components retain their respective licenses. In particular,
the [ViennaRNA license](upstream/viennarna-2.7.2/COPYING) limits redistribution
fees to media costs. We gratefully acknowledge the [ViennaRNA authors](upstream/viennarna-2.7.2/AUTHORS)
and the Institute for Theoretical Chemistry of the University of Vienna.

See [third-party notices](THIRD_PARTY_NOTICES.md) for component licenses,
source modifications, and the origin of the RIBOSUM85–60 scores.
