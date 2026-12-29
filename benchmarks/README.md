# CMflash benchmark datasets

These are the unaligned inputs used to compare CMflash and CMfinder.
Each FASTA file is a separate search. Both tools receive the same file
with the same record order.

| Benchmark | Searches | Sequences | Sequences per search | Input length | Evaluation |
| --- | ---: | ---: | ---: | ---: | --- |
| [Rfam 15.1](rfam/README.md) | 230 | 16,117 | 20–478 | 230–347 nt | Base-pair F1, elapsed time, peak RSS |
| [Cyanobacteria](cyano/README.md) | 14 | 7,923 | 292–958 | 20–500 nt | Elapsed time, peak RSS |

The [dataset index](datasets.tsv) lists all 244 inputs, their sizes and
SHA-256 hashes. Paths are relative to this directory. The reference columns
are empty for the cyanobacterial sets because they have no benchmark
reference structures. Sequence identifiers are local to each input file.
Use the dataset ID together with the sequence ID when combining tables.

## Run a search

Run these examples from the directory containing this README. The commands
assume that CMflash has been built in the parent directory. For a standalone
copy of the data, set `cmflash` to the path of your executable instead.

```sh
cmflash=../bin/cmflash
mkdir -p ../results
"$cmflash" -i rfam/families/RF01748/input.fa -o ../results/RF01748.sto -t 1
"$cmflash" -i cyano/fasta/K00615_upstream.fna -o ../results/K00615_upstream.sto -t 1
```

Use only the FASTA files as search inputs. Keep each output separate.
The Rfam reference alignments and coordinates are for evaluation after
prediction.

## Benchmark settings

The single-thread comparison used CMflash with a limit of 20 candidates
per sequence per hairpin class and a minimum candidate length of 30 nt.
These are the defaults in CMflash 1.0. The corresponding options for
CMfinder 0.4.1.18 were `-c 20 -minspan2 30`. The Rfam scaling experiment
used 1, 2, 4, 8 and 16 threads for CMflash.

The study measured wall time and peak resident set size (RSS) for each
search with GNU time. It excluded post hoc scoring from the timed runs.
For each benchmark, total elapsed time is the sum across searches and
maximum peak RSS is the largest per-search value. The
[Rfam evaluation notes](rfam/README.md#evaluating-predictions) describe
the ranking and accuracy calculation.

## Verify the download

From this directory, run `sha256sum -c SHA256SUMS` on Linux or
`shasum -a 256 -c SHA256SUMS` on macOS. The list covers every distributed
file in this directory except the checksum list itself.

## Citation and sources

> Fukunaga, T. *CMflash: a faster reimplementation of CMfinder for RNA structural motif discovery*. Manuscript in preparation.

Please also cite the sources for the dataset you use. The
[source and license notes](DATA_SOURCES.md) identify the Rfam release,
the OCyRS archive and the genomic sequence resources.
