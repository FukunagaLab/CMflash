#include "CMflash.h"
#include "TreeAligner.h"
#include "score_constants.h"
#include "ParallelFor.h"
#include <utility>
#include <cmath>
#include <algorithm>
#include <limits>

using namespace std;
using cmflash::CandidateGroups;
using cmflash::NEG_INF_SCORE;
using cmflash::ParallelFor;
using cmflash::TeamSize;

namespace {

// Immutable input for normalized pair scoring. Only winning scores persist.
class CandidatePairScorer{
 public:
  explicit CandidatePairScorer(const CandidateGroups& candidates)
      : _candidates(candidates){}

  int Length(int sequence, int candidate) const{ return _candidates[sequence][candidate].len; }

  // UpperBound and Get are called in canonical sequence order (seq1 < seq2).
  double UpperBound(TreeAligner& aligner, int seq1, int cand1, int seq2, int cand2) const{
    const double normalizer = Normalizer(seq1, cand1, seq2, cand2);
    if(!(normalizer > 0.0 && isfinite(normalizer))) return numeric_limits<double>::infinity();
    return aligner.PostorderUpperBound(seq1, cand1, seq2, cand2) / normalizer;
  }

  double PreorderBound(TreeAligner& aligner, int seq1, int cand1, int seq2, int cand2) const{
    const double normalizer = Normalizer(seq1, cand1, seq2, cand2);
    if(!(normalizer > 0.0 && isfinite(normalizer))) return numeric_limits<double>::infinity();
    return aligner.PreorderUpperBound(seq1, cand1, seq2, cand2) / normalizer;
  }

  double Get(TreeAligner& aligner, int seq1, int cand1, int seq2, int cand2) const{
    return aligner.AlignCached(seq1, cand1, seq2, cand2) / Normalizer(seq1, cand1, seq2, cand2);
  }

 private:
  const CandidateGroups& _candidates;

  double Normalizer(int seq1, int cand1, int seq2, int cand2) const{
    return sqrt(static_cast<double>(Length(seq1, cand1)) * Length(seq2, cand2));
  }
};

struct BoundedPair{
  double upper;
  int first, second;

  // Prefer high bounds. Traverse equal bounds in the original pair order.
  bool operator<(const BoundedPair& other) const{
    if(upper != other.upper) return upper > other.upper;
    if(first != other.first) return first < other.first;
    return second < other.second;
  }
};

struct BestMatch{
  double score = NEG_INF_SCORE;
  int candidate = -1;

  // For an exact tie the earlier partner wins, even when evaluated later.
  // An empty entry requires score > NEG_INF_SCORE (all valid indices >= 0).
  bool CanImprove(double value, int partner) const{
    return value > score || (value == score && partner < candidate);
  }

  void Consider(double value, int partner){
    if(CanImprove(value, partner)){
      score = value;
      candidate = partner;
    }
  }
};

// Each OpenMP worker reuses its alignment state and scratch vectors.
struct ScoringWorker{
  TreeAligner aligner;
  vector<BoundedPair> pending;
  vector<BestMatch> best_first, best_second;
};

// Indexed by sequence, candidate and partner sequence, in that order.
using BestMatchTable = vector<vector<vector<BestMatch>>>;

struct MotifSelectionLimits{
  int max_motif_count;
  double score_threshold;
};

// ScoreSequencePair stores only qualifying matches. The overlap penalty
// affects seed ranking only, so each stored partner enters the alignment.
void SelectSeedMatches(SeedCandidate* seed, CandidateGroups& candidates,
                       const BestMatchTable& best_match,
                       vector<SeedCandidate*>& selected){
  const int num_seqs = candidates.size();
  const auto& partners = best_match[seed->seq_id][seed->cand_id];
  selected[seed->seq_id] = seed;
  for(int i = 0; i < num_seqs; ++i){
    const auto& match = partners[i];
    if(i != seed->seq_id && match.candidate != -1){
      selected[i] = &candidates[i][match.candidate];
    }
  }
}

void PrepareCandidateTrees(const CandidateGroups& candidates, BestMatchTable& best_match,
                           vector<vector<RNAStructureTree>>& rna_structure_trees){
  const int num_seqs = candidates.size();
  for(int i = 0; i < num_seqs; i++){
    const int count = candidates[i].size();
    best_match[i].resize(count, vector<BestMatch>(num_seqs));
    rna_structure_trees[i].resize(count);

    for(int j = 0; j < count; j++){
      rna_structure_trees[i][j] = cmflash::BuildStructureTree(candidates[i][j].ss, candidates[i][j].seq);
    }
  }
}

vector<pair<int,int>> ListSequencePairs(const CandidateGroups& candidates){
  const int num_seqs = candidates.size();
  vector<pair<int,int>> sequence_pairs;
  for(int i = 0; i < num_seqs; ++i){
    for(int k = i + 1; k < num_seqs; ++k){
      if(!candidates[i].empty() && !candidates[k].empty()) sequence_pairs.emplace_back(i, k);
    }
  }
  return sequence_pairs;
}

// Each sequence pair writes distinct best-match entries in both directions.
// The worker holds the bounds and running maxima for this pair only.
void ScoreSequencePair(const pair<int,int>& sequence_pair, const CandidateGroups& candidates,
                       const CandidatePairScorer& scorer, BestMatchTable& best_match,
                       ScoringWorker& worker, double max_length_diff, double score_threshold,
                       bool use_preorder){
  const int i = sequence_pair.first, k = sequence_pair.second;
  const int n1 = candidates[i].size(), n2 = candidates[k].size();
  auto& pending = worker.pending;
  auto& best_first = worker.best_first;
  auto& best_second = worker.best_second;
  pending.clear();
  best_first.assign(n1, BestMatch{});
  best_second.assign(n2, BestMatch{});

  for(int j = 0; j < n1; j++){
    const int l1 = scorer.Length(i, j);
    for(int l = 0; l < n2; l++){
      const int l2 = scorer.Length(k, l);
      const int length_diff = abs(l1 - l2);
      if(length_diff > max_length_diff * l1 || length_diff > max_length_diff * l2) continue;
      double upper = scorer.UpperBound(worker.aligner, i, j, k, l);
      // Both partner selection and seed scoring require this cutoff.
      // The overlap weight cannot increase a positive score.
      if(upper < score_threshold) continue;
      // An unknown bound must never prune a pair or enter the sort as NaN.
      if(isnan(upper)) upper = numeric_limits<double>::infinity();
      pending.push_back({upper, j, l});
    }
  }
  sort(pending.begin(), pending.end());

  for(const auto& pair : pending){
    const int j = pair.first, l = pair.second;
    if(!best_first[j].CanImprove(pair.upper, l) && !best_second[l].CanImprove(pair.upper, j)) continue;
    // Keep postorder sorting. Only a strictly tighter second bound can
    // eliminate a survivor. Unknown bounds (NaN) never prune.
    if(use_preorder){
      const double pre = scorer.PreorderBound(worker.aligner, i, j, k, l);
      if(pre < pair.upper && (pre < score_threshold ||
         (!best_first[j].CanImprove(pre, l) && !best_second[l].CanImprove(pre, j)))){
        continue;
      }
    }
    const double score = scorer.Get(worker.aligner, i, j, k, l);
    if(score < score_threshold) continue;
    best_first[j].Consider(score, l);
    best_second[l].Consider(score, j);
  }
  for(int j = 0; j < n1; j++) best_match[i][j][k] = best_first[j];
  for(int l = 0; l < n2; l++) best_match[k][l][i] = best_second[l];
}

void UpdateSeedScores(const vector<SeedCandidate*>& all_candidates, const CandidateGroups& candidates,
                      const BestMatchTable& best_match,
                      int worker_count, const vector<vector<SeedCandidate*>>& selected_candidate_in_sequence,
                      int motif_index, const MotifSelectionLimits& limits){
  const int num_seqs = candidates.size();
  ParallelFor(all_candidates.size(), worker_count, [&](size_t candidate_index, int){
    double score = 0.0;
    auto& candidate = *all_candidates[candidate_index];
    const int seq_id = candidate.seq_id;
    const int cand_id = candidate.cand_id;

    for(int other_seq_id = 0; other_seq_id < num_seqs; other_seq_id++){
      if(seq_id == other_seq_id) continue;
      const BestMatch& match = best_match[seq_id][cand_id][other_seq_id];
      const int matched_candidate_id = match.candidate;
      if(matched_candidate_id == -1) continue;

      const SeedCandidate& matched_candidate = candidates[other_seq_id][matched_candidate_id];
      int max_overlap = 0;

      for(int i = 0; i < motif_index; i++){
        const SeedCandidate* previous_candidate = selected_candidate_in_sequence[i][other_seq_id];
        if(previous_candidate != nullptr){
          int overlap = max(0, min(matched_candidate.end, previous_candidate->end) -
                            max(matched_candidate.start, previous_candidate->start) + 1);
          max_overlap = max(max_overlap, overlap);
        }
      }

      const double overlap_weight = 1 - max_overlap / static_cast<double>(matched_candidate.len);
      const double adjusted = match.score * overlap_weight;
      if(adjusted >= limits.score_threshold) score += adjusted;
    }

    // Missing and subthreshold matches contribute zero to the full mean.
    candidate.score = score / (num_seqs - 1);
  });
}

void GreedilySelectMotifs(CandidateGroups& candidates, CandidateGroups& selected_candidates,
                          const BestMatchTable& best_match,
                          int worker_count, const MotifSelectionLimits& limits){
  const int num_seqs = candidates.size();
  vector<SeedCandidate*> all_candidates;
  for(auto& sequence : candidates){
    for(auto& candidate : sequence){
      all_candidates.push_back(&candidate);
    }
  }

  vector<vector<SeedCandidate*>> selected_candidate_in_sequence;
  for(int motif_index = 0; motif_index < limits.max_motif_count && !all_candidates.empty(); motif_index++){
    UpdateSeedScores(all_candidates, candidates, best_match, worker_count,
                     selected_candidate_in_sequence, motif_index, limits);

    sort(all_candidates.begin(), all_candidates.end(),
         [](const SeedCandidate* a, const SeedCandidate* b){return a->score > b->score;});
    if(all_candidates[0]->score < limits.score_threshold){
      break;
    }
    SeedCandidate* seed = all_candidates[0];
    selected_candidate_in_sequence.emplace_back(num_seqs, nullptr);
    SelectSeedMatches(seed, candidates, best_match,
                      selected_candidate_in_sequence[motif_index]);
    for(size_t candidate_index = 0; candidate_index < all_candidates.size(); ){
      SeedCandidate* candidate = all_candidates[candidate_index];
      int seq_id = candidate->seq_id;
      if(candidate == selected_candidate_in_sequence[motif_index][seq_id]){
        all_candidates[candidate_index] = all_candidates.back();
        all_candidates.pop_back();
      }else{
        candidate_index++;
      }
    }

    vector<SeedCandidate*> ordered_candidates = selected_candidate_in_sequence[motif_index];
    swap(ordered_candidates[0], ordered_candidates[seed->seq_id]);
    vector<SeedCandidate> motif_candidates;
    for(int i = 0; i < num_seqs; i++){
      if(ordered_candidates[i] != nullptr){
        motif_candidates.push_back(*ordered_candidates[i]);
      }
    }
    selected_candidates.push_back(move(motif_candidates));
  }
}

} // namespace

void CMflash::SelectCandidates(CandidateGroups& candidates, CandidateGroups& selected_candidates,
                               int hairpins){
  const int max_initial_motif_count = _cmflash_parameters.GetMaxInitialMotifCount();
  const int num_seqs = candidates.size();
  if(num_seqs < 2){
    return;
  }
  const double max_length_diff = _cmflash_parameters.GetMaxLengthDiff();
  const double selection_score_threshold = _cmflash_parameters.GetSelectionScoreThreshold();
  const MotifSelectionLimits limits{max_initial_motif_count, selection_score_threshold};

  BestMatchTable best_match(num_seqs);
  vector<vector<RNAStructureTree>> rna_structure_trees(num_seqs);
  PrepareCandidateTrees(candidates, best_match, rna_structure_trees);
  CandidatePairScorer scorer(candidates);
  const auto sequence_pairs = ListSequencePairs(candidates);
  const int worker_count = TeamSize(sequence_pairs.size(), _cmflash_parameters.GetThreadCount());
  vector<ScoringWorker> workers(worker_count);
  workers.front().aligner.PrepareStemCache(rna_structure_trees);
  for(int t = 1; t < worker_count; ++t){
    workers[t].aligner.ShareSubtreeIndex(workers.front().aligner);
  }

  // Only the two-hairpin search applies the additional preorder bound.
  const bool use_preorder = hairpins == 2;
  ParallelFor(sequence_pairs.size(), worker_count, [&](size_t p, int worker){
    ScoreSequencePair(sequence_pairs[p], candidates, scorer, best_match, workers[worker],
                      max_length_diff, limits.score_threshold, use_preorder);
  });
  GreedilySelectMotifs(candidates, selected_candidates, best_match, worker_count, limits);
}
