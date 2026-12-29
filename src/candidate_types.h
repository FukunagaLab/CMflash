#ifndef CMFLASH_CANDIDATE_TYPES_H
#define CMFLASH_CANDIDATE_TYPES_H

#include <string>
#include <vector>

struct InitialAlignmentRow{
  int seq_id;
  std::string aligned_sequence;
};

struct SeedCandidate{
  int seq_id;   // Zero-based input sequence index.
  int cand_id;  // Zero-based index within a sequence and hairpin class.
  int start;    // One-based inclusive endpoints after trimming.
  int end;
  int len;
  std::string seq;
  std::string ss; // Dot-bracket structure for seq.
  double score;   // Assigned during greedy selection.
};

namespace cmflash {
// Before selection, each group is a sequence. After selection, each group
// is the seed followed by its retained partners.
using CandidateGroups = std::vector<std::vector<SeedCandidate>>;
using CandidatesByClass = std::vector<CandidateGroups>;
using InitialAlignments = std::vector<std::vector<InitialAlignmentRow>>;
}

#endif
