#ifndef CMFLASH_EM_STATE_H
#define CMFLASH_EM_STATE_H

#include "infernal_adapter.h"
#include <vector>

struct EmInputData{
  // Declaration order keeps the alphabet alive until all dependent objects die.
  cmflash::infernal::AlphabetPtr rna_alphabet;
  cmflash::infernal::InfernalSequences sequence_database;
  int64_t total_sequence_length = 0;
};

struct MotifCandidate{
  int start_pos = 0; // 1-based
  int end_pos = 0; // 1-based
  double bit_score = 0.0;
  double responsibility = 0.0;
  cmflash::infernal::AlignmentDisplayPtr infernal_alignment;
};

struct EmState{
  EmInputData input;
  cmflash::infernal::AlignmentPtr best_motif_alignment;
  cmflash::infernal::AlignmentPtr current_alignment;
  cmflash::infernal::ModelPtr current_model;
  cmflash::infernal::FilterCalibration filter_calibration;
  std::vector<std::vector<MotifCandidate> > candidates_by_sequence;

  EmState() = default;
  EmState(const EmState&) = delete;
  EmState& operator=(const EmState&) = delete;
};

#endif
