#include "CMflash.h"
#include "ParallelFor.h"
#include "vienna_rna_adapter.h"
#include <algorithm>
#include <cctype>
#include <stdexcept>

extern "C" {
#include <ViennaRNA/params/io.h>
#include <ViennaRNA/params/constants.h>
#include <ViennaRNA/model.h>
#include <ViennaRNA/fold_compound.h>
#include <ViennaRNA/mfe/global.h>
#include <ViennaRNA/utils/higher_order_functions.h>
#include <ViennaRNA/backtrack/global.h>
#include <ViennaRNA/datastructures/dp_matrices.h>
}

using namespace std;

namespace {
string PreprocessSequence(string sequence){
  for(char& base : sequence){
    base = toupper(base);
    if(base == 'T') base = 'U';
  }
  return sequence;
}

// Keep the scan and rejection history independent of the accepted seeds.
struct CandidateInterval{
  int start, end, energy;

  int Length() const{ return end - start + 1; }
  double EnergyDensity() const{ return static_cast<double>(energy) / Length(); }
};

bool IsLocalMinimum(int start, int end, const int* offset,
                    const int* energies, int range, int sequence_length){
  const int energy = energies[offset[end] + start];
  // Allow ties with wider intervals and prefer a narrower interval on ties.
  for(int i = start; i >= start - range && i >= 1; --i){
    for(int j = end; j <= end + range && j <= sequence_length; ++j){
      if(i == start && j == end) continue;
      if(energies[offset[j] + i] < energy) return false;
    }
  }
  for(int i = start; i <= start + range && i < end; ++i){
    for(int j = end; j >= end - range && j > i; --j){
      if(i == start && j == end) continue;
      if(energies[offset[j] + i] <= energy) return false;
    }
  }
  return true;
}

vector<CandidateInterval> FindCandidateIntervals(int hairpin_count, const vrna_fold_compound_t& fold,
                                                 const CMflashParameters& parameters){
  const int sequence_length = fold.length;
  const int* offset = fold.jindx;
  const int minimum_length = parameters.GetMinLength();
  const int maximum_length = parameters.GetMaxLength();
  const int energy_cutoff = parameters.GetMaxCandidateEnergyThreshold();
  const int search_range = parameters.GetLocalSearchRange();
  const int* paired_energy = fold.matrices->c;
  const int* multiloop_energy = fold.matrices->fML;
  const bool single_hairpin = hairpin_count == 1;
  const int* class_energy = single_hairpin ? paired_energy : multiloop_energy;
  vector<CandidateInterval> intervals;

  for(int start = 1; start <= sequence_length - minimum_length + 1; ++start){
    const int first_end = start + minimum_length - 1;
    const int last_end = min(sequence_length, start + maximum_length - 2);
    for(int end = first_end; end <= last_end; ++end){
      const int index = offset[end] + start;
      if(class_energy[index] > energy_cutoff) continue;

      const bool use_paired = single_hairpin || paired_energy[index] <= multiloop_energy[index];
      const int* energies = use_paired ? paired_energy : multiloop_energy;
      if(!IsLocalMinimum(start, end, offset, energies, search_range, sequence_length)) continue;

      intervals.push_back({start, end, energies[index]});
    }
  }
  return intervals;
}

void SortByEnergyDensity(vector<CandidateInterval>& intervals){
  stable_sort(intervals.begin(), intervals.end(),
              [](const CandidateInterval& a, const CandidateInterval& b){
                return a.EnergyDensity() < b.EnergyDensity();
              });
}

bool HasNearbyEarlierInterval(const vector<CandidateInterval>& intervals, size_t index,
                              double relative_limit){
  const CandidateInterval& candidate = intervals[index];
  const int length = candidate.Length();
  // Earlier entries include rejected intervals and successfully trimmed ones.
  for(size_t earlier = 0; earlier < index; ++earlier){
    const CandidateInterval& previous = intervals[earlier];
    const int distance = max(abs(candidate.start - previous.start), abs(candidate.end - previous.end));
    if(distance <= relative_limit * min(length, previous.Length())){
      return true;
    }
  }
  return false;
}

string BacktrackCandidate(vrna_fold_compound_t& fold, const CandidateInterval& candidate,
                          vector<vrna_bp_stack_t>& base_pairs){
  const int index = fold.jindx[candidate.end] + candidate.start;
  vrna_sect_t interval{};
  interval.i = candidate.start;
  interval.j = candidate.end;
  interval.ml = candidate.energy == fold.matrices->c[index] ? VRNA_MX_FLAG_C : VRNA_MX_FLAG_M;

  base_pairs[0].i = 0;
  vrna_backtrack_from_intervals(&fold, base_pairs.data(), &interval, 1);

  string structure(candidate.Length(), '.');
  const int pair_count = base_pairs[0].i;
  for(int pair = 1; pair <= pair_count; ++pair){
    structure[base_pairs[pair].i - candidate.start] = '(';
    structure[base_pairs[pair].j - candidate.start] = ')';
  }
  return structure;
}

int CountHairpins(const string& structure){
  int hairpins = 0;
  char previous_bracket = '\0';
  for(char symbol : structure){
    if(symbol == '.') continue;
    if(symbol == ')' && previous_bracket == '(') ++hairpins;
    previous_bracket = symbol;
  }
  return hairpins;
}

void RetainCandidates(vector<CandidateInterval>& intervals, int seq_id, const string& sequence,
                      int hairpin_count, vrna_fold_compound_t& fold,
                      vector<vrna_bp_stack_t>& base_pairs, const CMflashParameters& parameters,
                      vector<SeedCandidate>& candidates){
  const double relative_limit = parameters.GetMaxRelativeBoundaryDifference();
  const size_t candidate_limit = parameters.GetMaxCandidatesPerSequence();
  for(size_t index = 0; index < intervals.size(); ++index){
    if(HasNearbyEarlierInterval(intervals, index, relative_limit)) continue;

    CandidateInterval& interval = intervals[index];
    const string structure = BacktrackCandidate(fold, interval, base_pairs);
    if(CountHairpins(structure) != hairpin_count) continue;

    // Only accepted intervals change coordinates in the scan history.
    const size_t first = structure.find_first_not_of('.');
    if(first == string::npos) continue;
    interval.start += first;
    interval.end -= structure.size() - 1 - structure.find_last_not_of('.');

    candidates.emplace_back();
    SeedCandidate& candidate = candidates.back();
    candidate.seq_id = seq_id;
    candidate.cand_id = candidates.size() - 1;
    candidate.start = interval.start;
    candidate.end = interval.end;
    candidate.len = interval.Length();
    candidate.ss = structure.substr(first, candidate.len);
    candidate.seq = sequence.substr(interval.start - 1, candidate.len);
    if(candidates.size() >= candidate_limit) break;
  }
}

} // namespace

void CMflash::GenerateCandidates(const vector<string>& sequences,
                                 cmflash::CandidatesByClass& candidates_by_class){
  const int class_count = _cmflash_parameters.GetConfigSize();
  // GetMaxLength() is exclusive. IsLocalMinimum can extend both ends.
  const unsigned int interval_limit = _cmflash_parameters.GetMaxLength() - 1
                                    + 2 * _cmflash_parameters.GetLocalSearchRange();
  candidates_by_class.assign(class_count, cmflash::CandidateGroups(sequences.size()));
  if(!vrna_params_load_RNA_Turner1999()){
    throw runtime_error("Failed to load Turner 1999 parameters");
  }

  vrna_md_t model_details;
  vrna_md_set_default(&model_details);
  model_details.noLP = 1;
  model_details.dangles = 1;

  // ViennaRNA selects this MFE kernel through a shared function pointer on
  // first use. Resolve the dispatch once before any worker enters the DP.
  const int zero = 0;
  (void)vrna_fun_zip_add_min(&zero, &zero, 1);

  // Each job owns one fold compound and its two preallocated output slots.
  // Keep the scan order within each class and reuse the same MFE matrices.
  const int threads = cmflash::TeamSize(sequences.size(), _cmflash_parameters.GetThreadCount());
  cmflash::ParallelFor(sequences.size(), threads, [&](size_t seq_id, int){
    vrna_md_t local_model = model_details;
    const string sequence = PreprocessSequence(sequences[seq_id]);
    cmflash::vienna::FoldCompoundPtr fold(vrna_fold_compound(sequence.c_str(), &local_model, VRNA_OPTION_MFE));
    if(!fold) throw runtime_error("Failed to create fold compound");
    if(!cmflash_mfe_intervals(fold.get(), interval_limit))
      vrna_mfe(fold.get(), nullptr);

    vector<vrna_bp_stack_t> base_pairs(sequence.size() / 2 + 2);
    for(int config = 0; config < class_count; ++config){
      const int hairpin_count = config + 1;
      auto intervals = FindCandidateIntervals(hairpin_count, *fold, _cmflash_parameters);
      SortByEnergyDensity(intervals);
      RetainCandidates(intervals, seq_id, sequence, hairpin_count, *fold, base_pairs,
                       _cmflash_parameters, candidates_by_class[config][seq_id]);
    }
  });
}
