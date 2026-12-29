# Data sources and reuse

The CMflash software license covers CMflash code. The sequence records,
alignments and annotations in these datasets retain their source terms.
Please preserve the attribution and accession tables when sharing the data.

## Rfam and flanking sequences

- Ontiveros-Palacios N, Cooke E, Nawrocki EP, et al. (2025).
  [Rfam 15: RNA families database in 2025](https://doi.org/10.1093/nar/gkae1023).
  *Nucleic Acids Research* 53, D258–D267.
- [Rfam](https://rfam.org/downloads) distributes its data under
  [CC0](https://creativecommons.org/publicdomain/zero/1.0/). The benchmark
  uses a filtered subset of the SEED alignments and clan assignments from
  release 15.1. The benchmark adds flanks, assigns identifiers within
  each family and projects consensus structures onto the flanked inputs.
- Genomic sequence sources include [ENA](https://www.ebi.ac.uk/ena/browser/),
  [NCBI](https://www.ncbi.nlm.nih.gov/home/about/policies/) and
  [Ensembl](https://www.ensembl.org/info/about/legal/disclaimer.html).
  [RNAcentral](https://docs.rnacentral.org/license.html) provided mapping
  information. See also the [INSDC data policy](https://www.insdc.org/nucleotide-sequence-database-policies-2002/).
  The [sequence manifest](rfam/sequence_manifest.tsv) and
  [donor table](rfam/donor_pool.tsv) retain the available record
  identifiers, coordinates and retrieval URLs. These URLs document the
  original lookups and can change over time.

The SHA-256 digests below identify the source files used for the Rfam
selection. The distributed benchmark files have separate [checksums](SHA256SUMS).

| Rfam 15.1 file | SHA-256 |
| --- | --- |
| [Rfam.seed.gz](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/Rfam.seed.gz) | `41f014f4ab5628620935f089b1bb77987ebc162fda7c72bff368a32c9cccabac` |
| [Rfam.clanin](https://ftp.ebi.ac.uk/pub/databases/Rfam/15.1/Rfam.clanin) | `8055b3aec9be36004663b7b7643ea128b906e6c9656266189afd30fc0da34a1d` |

## Cyanobacterial sequences

- Geissler AS, Carrasquer-Alvarez E, Anthon C, Frigaard NU, Gorodkin J,
  Seemann SE (2026). [Exploring the regulatory potential of RNA structures
  in 202 cyanobacterial genomes](https://doi.org/10.1093/nar/gkag081).
  *Nucleic Acids Research* 54, gkag081.
- The input sequences come from the [2024 OCyRS deposit, Zenodo 12683511](https://doi.org/10.5281/zenodo.12683511).
  The subsequent [Zenodo record 18301693](https://doi.org/10.5281/zenodo.18301693)
  accompanies the publication. Use the 2024 deposit to identify the
  source search alignments for this benchmark.
- The [OCyRS pipeline](https://github.com/seemannlab/OCyRS-pipeline)
  authors' [MIT notice](cyano/SOURCE_LICENSE.txt) is reproduced as supplied.
  The benchmark removes alignment gaps, filters ambiguous sequences and
  selects sets by genome coverage. The [assembly table](cyano/genomes_by_set.tsv)
  identifies the underlying sequence records. The notice accompanies the
  source materials and does not assign a new license to genome records.
