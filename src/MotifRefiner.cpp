#include "MotifRefiner.h"
#include "BasePairProbabilityCache.h"
#include <cmath>

using namespace std;
using namespace cmflash::infernal;
using cmflash::BasePairProbabilityCache;

void MotifRefiner::InitEmState(const vector<InitialAlignmentRow>& initial_alignment,
                               const vector<string>& sequences, const vector<string>& names){
  EmState& state = *_state;
  InitializeInfernal();

  state.input.rna_alphabet.reset(esl_alphabet_Create(eslRNA));
  ESL_ALPHABET* alphabet = state.input.rna_alphabet.get();
  CreateInfernalSequences(state.input.sequence_database, alphabet, sequences, names);
  const auto& database = state.input.sequence_database.cache;
  state.input.total_sequence_length = database.res_count;
  state.candidates_by_sequence.resize(sequences.size());

  const int alignment_length = initial_alignment[0].aligned_sequence.size();
  state.current_alignment.reset(esl_msa_CreateDigital(alphabet, initial_alignment.size(), alignment_length));
  ESL_MSA& alignment = *state.current_alignment;
  for(size_t i = 0; i < initial_alignment.size(); ++i){
    const InitialAlignmentRow& row = initial_alignment[i];
    esl_msa_SetSeqName(&alignment, i, database.sq_list[row.seq_id].name, -1);
    esl_abc_Digitize(alphabet, row.aligned_sequence.c_str(), alignment.ax[i]);
    alignment.wgt[i] = 1.0;
    alignment.sqlen[i] = alignment_length;
  }
}

string MotifRefiner::RefineMotif(const vector<InitialAlignmentRow>& initial_alignment,
                                const vector<string>& sequences, const vector<string>& names,
                                BasePairProbabilityCache& probability_cache){
  _state.reset(new EmState);
  InitEmState(initial_alignment, sequences, names);

  const bool accepted = RunEmIterations(probability_cache);
  string result;
  if(accepted && _state->best_motif_alignment){
    result = FormatInfernalAlignment(_state->best_motif_alignment.get());
  }

  _state.reset();
  return result;
}

bool MotifRefiner::RunEmIterations(BasePairProbabilityCache& probability_cache){
  EmState& state = *_state;
  const double convergence_threshold = _cmflash_parameters.GetConvergenceThreshold();
  const double helix_penalty = _cmflash_parameters.GetHelixPenalty();
  double previous_total_score = 0.0;

  while(true){
    state.current_model = Maximization(state.current_alignment.get(), helix_penalty, probability_cache);
    if(!state.current_model) return false;

    state.current_alignment.reset();
    const double total_score = FindAndWeightCandidates();
    // No retained hits give a zero score. Never build an empty alignment.
    if(!isfinite(total_score) || total_score <= 0.0) return false;

    // Each continuing step strictly improves the score. On a tie or a
    // decrease the previous output is already the best alignment.
    if(total_score <= previous_total_score) return true;
    const double delta = (total_score - previous_total_score) / total_score;
    const bool converged = delta < convergence_threshold;
    state.current_alignment = AlignWeightedHits(!converged);
    state.current_model.reset();
    if(converged) return true;
    if(!state.current_alignment) return false;
    previous_total_score = total_score;
  }
}
