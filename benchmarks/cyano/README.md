# Cyanobacterial benchmark

The 14 search sets contain 7,923 intergenic sequences from 202 cyanobacterial
genomes. Each set represents one side of an orthologous gene group. There
are 12 upstream and two downstream sets from 13 groups. Both sides of
`K03798` qualify and are separate searches.

The manuscript used these sets to measure elapsed time and peak memory.
No reference base pairs are assigned to these sequences.

## Files

- [fasta/](fasta/) contains one unaligned FASTA file per search.
  For example, [K00615_upstream.fna](fasta/K00615_upstream.fna) contains
  292 records from 200 genomes.
- [sequence_sets.tsv](sequence_sets.tsv) gives the ortholog group, side,
  FASTA path relative to this directory, counts before and after filtering,
  final length statistics and SHA-256 digest of each input.
- [genomes_by_set.tsv](genomes_by_set.tsv) gives the genome identifier,
  GenBank and available RefSeq assembly accessions and number of retained
  records for each set and genome. A blank RefSeq field means no accession
  was recorded in the source table.

The first two dot-separated fields in each FASTA identifier form the
study genome ID (`taxid.BioSample`). Keep the full identifier for each
sequence. An identifier may occur in more than one set.

## Selection

1. Start with the 1,815 MUSCLE alignments in
   `OCyRS-pipeline/data/D_search-seqs-aln/` from the
   [2024 OCyRS archive](https://doi.org/10.5281/zenodo.12683511).
2. Remove alignment gaps. Discard each sequence that contains a character
   other than A, C, G, T or U. Preserve the identifiers and relative record
   order of the remaining sequences.
3. Count distinct genome IDs **after filtering** and retain each set with
   at least 200 genomes. Keep all regions from each genome, including
   multiple regions in the same set.

The 14 selected sets contain 292–958 sequences each (median 549) from
200–202 genomes per set. Their 7,964 records before filtering included 41
with ambiguous characters. The retained records range from 20 to 500 nt
and contain 2,407,026 nt in total. The 223 records shorter than 30 nt
remain in the input. The 30 nt minimum applies to motif candidates.

See [source and license notes](../DATA_SOURCES.md#cyanobacterial-sequences)
and the [original MIT notice](SOURCE_LICENSE.txt).
