#ifndef CMFLASH_PARAMETERS_H
#define CMFLASH_PARAMETERS_H

#include <string>

class CMflashParameters{
 public:
  void SetParameters(int argc, char* argv[]);

  const std::string& GetInputFileName() const{ return _input_file_name; }
  const std::string& GetOutputFileName() const{ return _output_file_name; }
  int GetThreadCount() const{ return _thread_count; }
  bool RankByYaoScore() const{ return _rank_by_yao_score; }
  int GetMaxCandidatesPerSequence() const{ return _max_candidates_per_sequence; }
  int GetMaxInitialMotifCount() const{ return _max_initial_motif_count; }

  // Candidate generation. Both classes use the same half-open length range.
  int GetConfigSize() const{ return 2; }
  int GetMinLength() const{ return 30; }
  int GetMaxLength() const{ return 100; }
  int GetMaxCandidateEnergyThreshold() const{ return 0; }
  int GetLocalSearchRange() const{ return 3; }
  double GetMaxRelativeBoundaryDifference() const{ return 0.15; }

  // Candidate selection.
  double GetMaxLengthDiff() const{ return 0.3; }
  double GetSelectionScoreThreshold() const{ return 0.2; }

  // Motif refinement.
  double GetConvergenceThreshold() const{ return 0.02; }
  double GetHelixPenalty() const{ return 100.0; }
  double GetOccurrencePrior() const{ return 1.0 / 100000.0; }
  double GetMinimumResponsibility() const{ return 0.01; }
  double GetMaximumGapFraction() const{ return 0.6; }

 private:
  std::string _input_file_name;
  std::string _output_file_name;
  int _thread_count = 0; // Use OMP_NUM_THREADS if set, otherwise one.
  bool _rank_by_yao_score = false;
  int _max_candidates_per_sequence = 20;
  int _max_initial_motif_count = 5;
};

#endif
