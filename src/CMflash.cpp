#include "CMflash.h"
#include "MotifRefiner.h"
#include "BasePairProbabilityCache.h"
#include "ParallelFor.h"
#include "YaoMotifScore.h"
#include "fasta_io.h"
#include <fstream>
#include <stdexcept>
#include <utility>

using namespace std;
using cmflash::CandidateGroups;
using cmflash::InitialAlignments;

namespace {
vector<string> RefineAndRankAlignments(InitialAlignments& alignments,
                                       const vector<string>& sequences, const vector<string>& names,
                                       const CMflashParameters& parameters){
  cmflash::BasePairProbabilityCache probability_cache;
  vector<string> results(alignments.size());
  const int em_threads = cmflash::TeamSize(alignments.size(), parameters.GetThreadCount());

  // Each seed owns its model and search state. Results stay in seed order.
  cmflash::ParallelFor(alignments.size(), em_threads, [&](size_t i, int){
    auto alignment = move(alignments[i]);
    MotifRefiner refiner(parameters);
    results[i] = refiner.RefineMotif(alignment, sequences, names, probability_cache);
  });

  if(parameters.RankByYaoScore()){
    cmflash::RankMotifsByYaoScore(results, probability_cache);
  }
  return results;
}
} // namespace

CandidateGroups CMflash::CollectSelectedCandidates(const vector<string>& sequences){
  CandidateGroups selected;
  cmflash::CandidatesByClass candidates_by_class;
  GenerateCandidates(sequences, candidates_by_class);
  for(size_t config = 0; config < candidates_by_class.size(); ++config){
    SelectCandidates(candidates_by_class[config], selected, static_cast<int>(config) + 1);
  }
  return selected;
}

InitialAlignments CMflash::BuildInitialAlignments(const CandidateGroups& selected_candidates){
  InitialAlignments alignments;
  alignments.reserve(selected_candidates.size());
  for(const auto& candidates : selected_candidates){
    alignments.push_back(AlignCandidates(candidates));
  }
  return alignments;
}

void CMflash::Run(){
#ifndef _OPENMP
  if(_cmflash_parameters.GetThreadCount() > 1){
    throw runtime_error("--threads above 1 requires an OpenMP build");
  }
#endif
  vector<string> sequences, names;
  cmflash::ReadFasta(_cmflash_parameters.GetInputFileName(), sequences, names);
  auto alignments = BuildInitialAlignments(CollectSelectedCandidates(sequences));
  const string& output_file_name = _cmflash_parameters.GetOutputFileName();
  ofstream output(output_file_name);
  if(!output) throw runtime_error("can't open output file: " + output_file_name);
  const auto results = RefineAndRankAlignments(alignments, sequences, names, _cmflash_parameters);
  for(const string& result : results) output << result << '\n';
  output.close();
  if(!output) throw runtime_error("failed to write output file: " + output_file_name);
}
