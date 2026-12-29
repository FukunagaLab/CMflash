#include "MotifRefiner.h"
#include <cmath>
#include <cstdlib>
#include <utility>

using namespace std;
using namespace cmflash::infernal;

namespace {
double HitResponsibility(double bit_score, double background_odds){
  return 1.0 / (1.0 + background_odds * std::exp2(-bit_score));
}

bool PassesHitCutoff(double responsibility, double minimum_responsibility){
  return responsibility >= minimum_responsibility;
}

MotifCandidate CandidateFromHit(CM_HIT& hit, double responsibility){
  MotifCandidate candidate = {};
  candidate.start_pos = hit.ad->sqfrom;
  candidate.end_pos = hit.ad->sqto;
  candidate.bit_score = hit.score;
  candidate.responsibility = responsibility;

  // Transfer the display from the Infernal hit to the candidate.
  candidate.infernal_alignment.reset(hit.ad);
  hit.ad = nullptr;

  return candidate;
}

void SearchAndCollectCandidates(EmState& state, const CMflashParameters& parameters){
  const double minimum_responsibility = parameters.GetMinimumResponsibility();
  const double prior = parameters.GetOccurrencePrior();
  const double background_odds = (1.0 - prior) / prior;
  auto& database = state.input.sequence_database.cache;
  auto& candidates_by_sequence = state.candidates_by_sequence;
  // Infernal's reporting threshold in bits, before the responsibility check.
  constexpr float search_score_threshold = 9.98f;

  ModelPtr search_model = CreateInfernalSearchModel(state.current_model.get());
  TopHitsPtr hits = SearchInfernalModel(search_model.get(), database,
                                      state.input.total_sequence_length, search_score_threshold);

  for(auto& candidates : candidates_by_sequence){
    candidates.clear();
  }
  for(uint64_t hit_id = 0; hit_id < hits->N; ++hit_id){
    CM_HIT& hit = *hits->hit[hit_id];
    if(hit.flags & CM_HIT_IS_REMOVED_DUPLICATE){
      continue;
    }

    const double responsibility = HitResponsibility(hit.score, background_odds);
    if(!PassesHitCutoff(responsibility, minimum_responsibility)){
      continue;
    }

    // Keep all qualifying sites, preserving Infernal order within each sequence.
    candidates_by_sequence[hit.seq_idx].push_back(CandidateFromHit(hit, responsibility));
  }
}

struct OwnedHitRow{
  SequencePtr sequence;
  ParseTreePtr trace;
};

// The row data is owned by OwnedHitRow objects and the current EmState.
struct HitAlignment{
  vector<MotifCandidate*> hits;
  vector<ESL_SQ*> sequences;
  vector<Parsetree_t*> traces;
  vector<double> weights;

  void Append(const OwnedHitRow& row, double weight){
    sequences.push_back(row.sequence.get());
    traces.push_back(row.trace.get());
    weights.push_back(weight);
  }
};

OwnedHitRow ReconstructHitRow(CM_t* model, const MotifCandidate& candidate, vector<char>& error_message){
  ESL_SQ* sequence = nullptr;
  Parsetree_t* trace = nullptr;
  char* unused_posterior = nullptr;

  cm_alidisplay_Backconvert(model, candidate.infernal_alignment.get(), error_message.data(),
                           &sequence, &trace, &unused_posterior);
  free(unused_posterior);
  return OwnedHitRow{SequencePtr(sequence), ParseTreePtr(trace)};
}

AlignmentPtr AlignRows(CM_t* model, HitAlignment& rows){
  vector<char> error_message(eslERRBUFSIZE, '\0');

  ESL_MSA* alignment = nullptr;
  Parsetrees2Alignment(model, error_message.data(), model->abc,
                       rows.sequences.data(), rows.weights.data(), rows.traces.data(),
                       nullptr, rows.sequences.size(), nullptr, nullptr, TRUE, FALSE, FALSE, &alignment);
  AlignmentPtr owner(alignment);
  if(!(alignment->flags & eslMSA_DIGITAL)){
    esl_msa_Digitize(model->abc, alignment, error_message.data());
  }

  return owner;
}

bool CanonicalPair(int left_base, int right_base){
  enum { A = 0, C = 1, G = 2, U = 3 };
  return (left_base == A && right_base == U) ||
         (left_base == U && right_base == A) ||
         (left_base == C && right_base == G) ||
         (left_base == G && right_base == C) ||
         (left_base == G && right_base == U) ||
         (left_base == U && right_base == G);
}

void AnnotateSequenceStructures(ESL_MSA* alignment, const HitAlignment& rows, CM_t* model){
  if(alignment->ss == NULL){
    alignment->ss = static_cast<char**>(std::calloc(alignment->sqalloc, sizeof(char*)));
  }

  vector<int> alignment_columns(alignment->alen + 1);
  for(int row_id = 0; row_id < alignment->nseq; row_id++){
    string structure(alignment->alen, '.');
    int sequence_position = 1;

    for(int column = 0; column < alignment->alen; column++){
      if(esl_abc_XIsGap(alignment->abc, alignment->ax[row_id][column + 1])){
        continue;
      }

      alignment_columns[sequence_position] = column;
      sequence_position++;
    }

    const Parsetree_t* trace = rows.traces[row_id];
    const ESL_SQ* sequence = rows.sequences[row_id];

    for(int node_id = 0; node_id < trace->n; node_id++){
      if(model->sttype[trace->state[node_id]] != MP_st){
        continue;
      }

      int left_position = trace->emitl[node_id];
      int right_position = trace->emitr[node_id];

      if(CanonicalPair(sequence->dsq[left_position], sequence->dsq[right_position])){
        structure[alignment_columns[left_position]] = '<';
        structure[alignment_columns[right_position]] = '>';
      }
    }

    free(alignment->ss[row_id]);
    esl_strdup(structure.c_str(), -1, &alignment->ss[row_id]);
  }
}

AlignmentPtr FinalAlignment(CM_t* model, HitAlignment& rows){
  for(ESL_SQ* sequence : rows.sequences){
    string name(sequence->name);
    name = name.substr(0, name.rfind('/'));
    esl_sq_SetName(sequence, name.c_str());
  }

  AlignmentPtr alignment = AlignRows(model, rows);
  AnnotateSequenceStructures(alignment.get(), rows, model);

  for(int row_id = 0; row_id < alignment->nseq; row_id++){
    const MotifCandidate& candidate = *rows.hits[row_id];
    esl_msa_FormatSeqDescription(alignment.get(), row_id, "%d..%d\t%lg", candidate.start_pos, candidate.end_pos, candidate.bit_score);
  }
  esl_msa_SetAuthor(alignment.get(), NULL, 0);

  return alignment;
}

} // namespace

double MotifRefiner::FindAndWeightCandidates(){
  EmState& state = *_state;
  SearchAndCollectCandidates(state, _cmflash_parameters);

  // Preserve sequence-major summation order.
  double total_score = 0.0;
  for(const auto& candidates : state.candidates_by_sequence){
    for(const MotifCandidate& candidate : candidates){
      total_score += candidate.bit_score * candidate.responsibility;
    }
  }
  return total_score;
}

AlignmentPtr MotifRefiner::AlignWeightedHits(bool need_training){
  EmState& state = *_state;

  vector<OwnedHitRow> owned_rows;
  HitAlignment all_rows, output_rows;
  vector<char> error_message(eslERRBUFSIZE, '\0');

  for(auto& candidates : state.candidates_by_sequence){
    for(size_t candidate_id = 0; candidate_id < candidates.size(); ++candidate_id){
      MotifCandidate& candidate = candidates[candidate_id];
      const bool for_output = candidate_id == 0;
      if(!need_training && !for_output) continue;
      owned_rows.push_back(ReconstructHitRow(state.current_model.get(), candidate, error_message));
      candidate.infernal_alignment.reset();
      const OwnedHitRow& row = owned_rows.back();

      // Pass all candidates with their weights to the next M-step.
      if(need_training) all_rows.Append(row, candidate.responsibility);

      // Take at most the first candidate from each sequence for output.
      if(for_output){
        output_rows.hits.push_back(&candidate);
        output_rows.Append(row, candidate.responsibility);
      }
    }
  }

  AlignmentPtr next_alignment;
  if(need_training) next_alignment = AlignRows(state.current_model.get(), all_rows);
  // The caller has established a strictly improved, positive score.
  state.best_motif_alignment = FinalAlignment(state.current_model.get(), output_rows);
  return next_alignment;
}
