#ifndef CMFLASH_H
#define CMFLASH_H

#include "CMflash_parameters.h"
#include "candidate_types.h"
#include <string>
#include <vector>

// Coordinate candidate generation, selection, initial alignment and refinement.
class CMflash{
 public:
  explicit CMflash(const CMflashParameters& parameters) : _cmflash_parameters(parameters) {}
  void Run();

 private:
  CMflashParameters _cmflash_parameters;

  cmflash::CandidateGroups CollectSelectedCandidates(const std::vector<std::string>& sequences);
  cmflash::InitialAlignments BuildInitialAlignments(const cmflash::CandidateGroups& selected);
  void GenerateCandidates(const std::vector<std::string>& sequences,
                          cmflash::CandidatesByClass& candidates_by_class);
  void SelectCandidates(cmflash::CandidateGroups& candidates, cmflash::CandidateGroups& selected,
                        int hairpins);
  std::vector<InitialAlignmentRow> AlignCandidates(const std::vector<SeedCandidate>& candidates);
};

#endif
