# Rfam 15.1 benchmark

The benchmark contains 230 RNA families and 16,117 sequences. Each input
sequence contains an ungapped Rfam SEED sequence plus **200 nt in total**
across its 5′ and 3′ flanks. Reference annotations cover the SEED region.
The flanks provide sequence context for motif discovery.

## Files and coordinates

Each directory under [families](families/) contains four files. The links
below show the files for [RF01748](families/RF01748/).

| File | Contents |
| --- | --- |
| [input.fa](families/RF01748/input.fa) | Unaligned, flanked RNA sequences. This is the only search input. |
| [truth.sto](families/RF01748/truth.sto) | Retained SEED alignment with the consensus structure in `SS_cons` and the SEED interval of each row in `#=GS … DE`. |
| [truth_intervals.tsv](families/RF01748/truth_intervals.tsv) | SEED endpoints, outermost paired positions, flank source and number of reference pairs for each input. |
| [truth_pairs.tsv](families/RF01748/truth_pairs.tsv) | One reference pair per row, identified by sequence ID and two positions in the full input. |

Coordinates in both reference tables are **1-based and inclusive**.
For example, `s001 174 246` in [RF00027](families/RF00027/truth_pairs.tsv)
pairs residues 174 and 246 of sequence `s001` in that family's FASTA file.
These values refer to positions after adding flanks. To project a consensus
pair onto one sequence, discard it if either alignment column has a gap in
that row. Map both remaining residues to the full input. The 230 families
contain 278,443 such reference pairs.

## Selection

1. Start with the [Rfam 15.1 SEED alignments and clan assignments](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/).
   Remove gaps to obtain the input sequences, exclude ambiguous sequences
   and retain the first occurrence of each distinct ungapped sequence within a family.
2. Keep families with 20–500 sequences, all 30–150 nt before adding flanks,
   and a mean pairwise identity of 40–80%. For each pair of aligned rows,
   divide the number of identical, nongap positions by the shorter ungapped
   length. Average over all unordered sequence pairs.
3. Require a pseudoknot-free consensus structure with at least three base
   pairs and one or two hairpin loops. Each projected structure must contain
   at least one pair and span at most 99 nt, measured from the first to the
   last paired residue, inclusive.
4. Of the 245 eligible families, retain the largest eligible family in
   each clan and all eligible families without a clan. Break ties by the
   lowest Rfam accession. The final set has 154 one-hairpin and 76
   two-hairpin families.

## Flanking sequences

The 5′ and 3′ lengths were drawn from the splits that maximize the use of
verified genomic sequence adjacent to the SEED region. The genomic sequence
was oriented to match the SEED. Missing bases were supplied at the outer
ends using sampled genomic segments shuffled to preserve their
dinucleotide counts. The dataset construction used random seed `151200`.
Use the supplied FASTA files to preserve the exact splits and shuffles.

| Flank source | Meaning | Sequences |
| --- | --- | ---: |
| `genomic` | All 200 nt came directly from adjacent genomic sequence | 10,307 |
| `mixed` | Genomic sequence plus shuffled sequence | 100 |
| `shuffled` | All 200 nt came from shuffled donor segments | 5,710 |

Of the 3,223,400 added nucleotides, 2,070,272 (64.2%) came directly from
adjacent genomic sequence.

- [families.tsv](families.tsv) lists the family accession, name, group,
  clan, sequence count, mean identity, hairpin count, ungapped SEED lengths
  and reference and flank totals. The index in the parent directory gives
  lengths **after** adding flanks.
- [sequence_manifest.tsv](sequence_manifest.tsv) maps each `family` and
  `id` to the original `seed_id`, genomic coordinates where available,
  retrieval status, flank lengths and donor segments. The left and right
  fields correspond to the 5′ and 3′ sides. A failed retrieval describes
  the lookup at construction time and does not imply that no locus exists.
- [donor_pool.tsv](donor_pool.tsv) records the available donor sequences
  in DNA notation, their identifiers and their source coordinates. Look up
  `left_donor_pool_id` or `right_donor_pool_id` in the `pool_id` column.
  Donor start and end positions are 1-based and inclusive within that
  donor. The `*_sha256_dna` fields use uppercase DNA (U converted to T),
  without headers, gaps or line breaks.

The `dataset_origin` column records the two stages of dataset construction.
The expanded set retained 210 families unchanged (`reused`) and added 20
families (`new`). Both groups belong to this benchmark.

## Evaluating predictions

The manuscript ranked predicted motifs within each family using the
composite score from CMfinder 0.4.1.18 (`cmfinder04 --summarize`) after the
timed search. For a given motif, convert predicted base pairs to the
same input coordinates as the reference. Compare sets of
`(sequence ID, left position, right position)` within the family.

Pool true positives, false positives and false negatives over all sequences,
including sequences without a hit. Compute
`F1 = 2 TP / (2 TP + FP + FN)` for each motif. Report the top-ranked motif's
F1 and the highest F1 among the five top-ranked motifs, using all available
motifs if fewer than five were predicted. Average each measure over the
230 families with equal weight. The best-of-five measure uses the reference
to select the best prediction among the five.

See [data sources and terms](../DATA_SOURCES.md#rfam-and-flanking-sequences).
