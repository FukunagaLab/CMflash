#ifndef CMFLASH_MOTIF_REFINER_H
#define CMFLASH_MOTIF_REFINER_H

#include "CMflash_parameters.h"
#include "candidate_types.h"
#include "em_state.h"
#include <memory>
#include <string>
#include <vector>

namespace cmflash { class BasePairProbabilityCache; }

// Own the EM state for one refinement at a time. Sequential calls start afresh.
class MotifRefiner{
 public:
  explicit MotifRefiner(const CMflashParameters& parameters) : _cmflash_parameters(parameters) {}
  MotifRefiner(const MotifRefiner&) = delete;
  MotifRefiner& operator=(const MotifRefiner&) = delete;

  std::string RefineMotif(const std::vector<InitialAlignmentRow>& initial_alignment,
                          const std::vector<std::string>& sequences,
                          const std::vector<std::string>& names,
                          cmflash::BasePairProbabilityCache& probability_cache);

 private:
  CMflashParameters _cmflash_parameters;
  std::unique_ptr<EmState> _state;

  void InitEmState(const std::vector<InitialAlignmentRow>& initial_alignment,
                   const std::vector<std::string>& sequences, const std::vector<std::string>& names);
  bool RunEmIterations(cmflash::BasePairProbabilityCache& probability_cache);
  cmflash::infernal::ModelPtr Maximization(ESL_MSA* alignment, double helix_penalty,
                                          cmflash::BasePairProbabilityCache& probability_cache);
  double FindAndWeightCandidates();
  cmflash::infernal::AlignmentPtr AlignWeightedHits(bool need_training);
};

#endif
