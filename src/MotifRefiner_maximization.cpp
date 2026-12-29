#include "MotifRefiner.h"
#include "BasePairProbabilityCache.h"
#include "score_constants.h"
#include <array>
#include <cmath>

using namespace std;
using namespace cmflash::infernal;
using cmflash::NEG_INF_SCORE;

namespace {
constexpr int minimum_hairpin_length = 3;
// Both the outer and inner pair are required before a helix can score.
constexpr int minimum_structured_span = minimum_hairpin_length + 4;

enum StructureTrace {
  Impossible,  // Also terminates traceback on intervals too short to pair.
  SkipLeft,
  SkipRight,
  ExtendPair,
  OpenPair,
  Split
};

struct StructureMatrices {
  vector<vector<double>> paired_score;
  vector<vector<double>> interval_score;

  vector<vector<int>> paired_traceback;
  vector<vector<int>> interval_traceback;
  vector<vector<int>> split_position;
};

void TraceStructure(string& consensus_structure, const StructureMatrices& dp,
                    int left, int right){
  bool trace_paired_state = false;

  while(left <= right){
    const int operation = trace_paired_state ? dp.paired_traceback[right][left]
                                            : dp.interval_traceback[right][left];
    switch(operation){
    case Impossible:
      return;

    case SkipLeft:
      left++;
      break;

    case SkipRight:
      right--;
      break;

    case ExtendPair:
    case OpenPair:
      consensus_structure[left - 1] = '(';
      consensus_structure[right - 1] = ')';

      left++;
      right--;
      trace_paired_state = (operation == ExtendPair);
      break;

    case Split:{
      const int split_position = dp.split_position[right][left];
      TraceStructure(consensus_structure, dp, left, split_position);
      TraceStructure(consensus_structure, dp, split_position + 1, right);
      return;
    }
    }
  }
}

void FillStructureScores(StructureMatrices& dp, int alignment_length,
                         const vector<vector<double>>& base_pair_scores,
                         const vector<bool>& is_consensus_column, double helix_penalty){
  for(int distance = minimum_hairpin_length + 1; distance < alignment_length; distance++){
    for(int left = 1; left + distance <= alignment_length; left++){
      const int right = left + distance;

      // Skip columns excluded from the consensus model.
      if(!is_consensus_column[right - 1]){
        dp.interval_score[right][left] = dp.interval_score[right - 1][left];
        dp.paired_score[right][left] = dp.paired_score[right - 1][left];
        dp.interval_traceback[right][left] = SkipRight;
        dp.paired_traceback[right][left] = SkipRight;
        continue;
      }

      if(!is_consensus_column[left - 1]){
        dp.interval_score[right][left] = dp.interval_score[right][left + 1];
        dp.paired_score[right][left] = dp.paired_score[right][left + 1];
        dp.interval_traceback[right][left] = SkipLeft;
        dp.paired_traceback[right][left] = SkipLeft;
        continue;
      }

      const double pair_score = base_pair_scores[right][left];

      // Pair the endpoints by extending a helix or opening a new one.
      if(pair_score > 0.0){
        const double extension_score = dp.paired_score[right - 1][left + 1];
        const double opening_score = dp.interval_score[right - 1][left + 1] - helix_penalty;
        dp.paired_score[right][left] = pair_score;

        if(extension_score > opening_score){
          dp.paired_score[right][left] += extension_score;
          dp.paired_traceback[right][left] = ExtendPair;
        } else {
          dp.paired_score[right][left] += opening_score;
          dp.paired_traceback[right][left] = OpenPair;
        }
      }

      // Try right endpoint, left endpoint, splits, then a helix, in tie order.
      dp.interval_score[right][left] = dp.interval_score[right - 1][left];
      dp.interval_traceback[right][left] = SkipRight;

      if(dp.interval_score[right][left + 1] > dp.interval_score[right][left]){
        dp.interval_score[right][left] = dp.interval_score[right][left + 1];
        dp.interval_traceback[right][left] = SkipLeft;
      }

      // A shorter side scores zero. The other side cannot beat the
      // endpoint skips above, which also win ties.
      for(int split_position = left + minimum_structured_span - 1;
          split_position <= right - minimum_structured_span; ++split_position){
        const double split_score =
            dp.interval_score[split_position][left] + dp.interval_score[right][split_position + 1];
        if(split_score > dp.interval_score[right][left]){
          dp.interval_score[right][left] = split_score;
          dp.interval_traceback[right][left] = Split;
          dp.split_position[right][left] = split_position;
        }
      }

      // The finite sentinel for an impossible inner pair must never form a helix.
      const double inner_score = dp.paired_score[right - 1][left + 1];
      const double helix_score = inner_score + pair_score;
      if(inner_score != NEG_INF_SCORE && pair_score > 0.0 && helix_score > dp.interval_score[right][left]){
        dp.interval_score[right][left] = helix_score;
        dp.interval_traceback[right][left] = ExtendPair;
      }
    }
  }
}

bool InferStructure(string& consensus_structure, const vector<vector<double>>& base_pair_scores,
                    const vector<bool>& is_consensus_column, double helix_penalty){
  const int alignment_length = consensus_structure.size();
  StructureMatrices dp;
  dp.paired_score.assign(alignment_length + 1, vector<double>(alignment_length + 1, NEG_INF_SCORE));
  dp.interval_score.assign(alignment_length + 1, vector<double>(alignment_length + 1, 0.0));
  dp.paired_traceback.assign(alignment_length + 1, vector<int>(alignment_length + 1, Impossible));
  dp.interval_traceback.assign(alignment_length + 1, vector<int>(alignment_length + 1, Impossible));
  dp.split_position.assign(alignment_length + 1, vector<int>(alignment_length + 1, -1));

  FillStructureScores(dp, alignment_length, base_pair_scores, is_consensus_column, helix_penalty);
  // An empty fold scores zero. Only a strictly better helix can replace it.
  if(alignment_length == 0 || !(dp.interval_score[alignment_length][1] > 0.0)) return false;
  TraceStructure(consensus_structure, dp, 1, alignment_length);
  return true;
}

double AccumulateBasePairProbabilities(const ESL_MSA* alignment,
                                      cmflash::BasePairProbabilityCache& probability_cache,
                                      vector<vector<double>>& weighted_probabilities){
  double total_weight = 0.0;
  string rna_sequence;
  rna_sequence.reserve(alignment->alen);
  vector<int> sequence_positions(alignment->alen);
  for(int row = 0; row < alignment->nseq; row++){
    rna_sequence.clear();
    for(int col = 0; col < alignment->alen; col++){
      const ESL_DSQ symbol = alignment->ax[row][col + 1];
      if(esl_abc_XIsGap(alignment->abc, symbol)){
        sequence_positions[col] = -1;
      }else{
        sequence_positions[col] = rna_sequence.size();
        rna_sequence += alignment->abc->sym[symbol];
      }
    }

    const auto cached = probability_cache.Get(rna_sequence);
    const auto& base_pair_probabilities = *cached;

    if(base_pair_probabilities.empty()) continue;

    total_weight += alignment->wgt[row];
    for(int right = 1; right < alignment->alen; right++){
      const int right_position = sequence_positions[right];
      if(right_position < 0) continue;

      for(int left = 0; left < right; left++){
        const int left_position = sequence_positions[left];
        if(left_position < 0) continue;

        const int pair_index = right_position * (right_position - 1) / 2 + left_position;
        weighted_probabilities[right + 1][left + 1] +=
            base_pair_probabilities[pair_index] * alignment->wgt[row];
      }
    }
  }
  return total_weight;
}

void AddMutualInformation(const ESL_MSA* alignment, int left, int right,
                          double score_scale, double& pair_score){
  array<double, 4> left_base_probabilities{};
  array<double, 4> right_base_probabilities{};
  array<array<double, 4>, 4> joint_base_probabilities{};
  double valid_pair_weight = 0.0;

  for(int row = 0; row < alignment->nseq; row++){
    const int left_base = alignment->ax[row][left];
    const int right_base = alignment->ax[row][right];

    if(esl_abc_XIsGap(alignment->abc, left_base) || esl_abc_XIsGap(alignment->abc, right_base)){
      continue;
    }

    const double row_weight = alignment->wgt[row];
    left_base_probabilities[left_base] += row_weight;
    right_base_probabilities[right_base] += row_weight;
    joint_base_probabilities[left_base][right_base] += row_weight;
    valid_pair_weight += row_weight;
  }

  if(valid_pair_weight == 0.0){
    pair_score = NEG_INF_SCORE;
    return;
  }

  for(int a = 0; a < 4; a++){
    left_base_probabilities[a] /= valid_pair_weight;
    right_base_probabilities[a] /= valid_pair_weight;

    for(int b = 0; b < 4; b++){
      joint_base_probabilities[a][b] /= valid_pair_weight;
    }
  }

  double mutual_information_score = 0.0;
  for(int a = 0; a < 4; a++){
    for(int b = 0; b < 4; b++){
      const double joint_probability = joint_base_probabilities[a][b];

      if(joint_probability > 0.0){
        mutual_information_score += score_scale * joint_probability *
            log(joint_probability / (left_base_probabilities[a] * right_base_probabilities[b]));
      }
    }
  }
  pair_score += mutual_information_score * valid_pair_weight / alignment->nseq;
}

vector<vector<double>> CalculateBasePairScores(const ESL_MSA* alignment,
                                              cmflash::BasePairProbabilityCache& probability_cache,
                                              const vector<bool>& is_consensus_column){
  const double score_scale = 100.0 / log(2.0);
  vector<vector<double>> base_pair_scores(alignment->alen + 1, vector<double>(alignment->alen + 1, 0.0));
  vector<double> pairing_probabilities(alignment->alen + 1, 0.0);
  const double total_weight = AccumulateBasePairProbabilities(alignment, probability_cache, base_pair_scores);

  // All partners contribute to the marginals, even nonconsensus columns.
  for(int right = 2; right <= alignment->alen; right++){
    for(int left = 1; left < right; left++){
      const double pair_probability = total_weight != 0.0 ? base_pair_scores[right][left] / total_weight : 0.0;
      base_pair_scores[right][left] = pair_probability;
      pairing_probabilities[left] += pair_probability;
      pairing_probabilities[right] += pair_probability;
    }
  }

  // Score only endpoints used by FillStructureScores, in original MSA coordinates.
  for(int right = 2; right <= alignment->alen; right++){
    for(int left = 1; left < right; left++){
      const double pair_probability = base_pair_scores[right][left];
      base_pair_scores[right][left] = 0.0;

      if(pair_probability == 0.0 || right - left <= minimum_hairpin_length ||
         !is_consensus_column[left - 1] || !is_consensus_column[right - 1]) continue;

      const double folding_score = 0.5 * score_scale *
          log(pair_probability / ((1.0 - pairing_probabilities[left]) * (1.0 - pairing_probabilities[right])));
      if(folding_score < 0.0) continue;

      base_pair_scores[right][left] = folding_score;
      AddMutualInformation(alignment, left, right, score_scale, base_pair_scores[right][left]);
    }
  }
  return base_pair_scores;
}

void AnnotateConsensusColumns(const ESL_MSA* alignment, double maximum_gap_fraction,
                              vector<bool>& is_consensus_column, string& consensus_column_annotation){
  double total_weight = 0.0;
  for(int row = 0; row < alignment->nseq; row++){
    total_weight += alignment->wgt[row];
  }

  for(int col = 0; col < alignment->alen; col++){
    double gap_weight = 0;
    for(int row = 0; row < alignment->nseq; row++){
      if(esl_abc_XIsGap(alignment->abc, alignment->ax[row][col + 1])){
        gap_weight += alignment->wgt[row];
      }
    }
    if(gap_weight / total_weight > maximum_gap_fraction){
      is_consensus_column[col] = false;
    }
    consensus_column_annotation[col] = is_consensus_column[col] ? 'x' : '.';
  }
}

} // namespace

ModelPtr MotifRefiner::Maximization(ESL_MSA* alignment, double helix_penalty,
                                   cmflash::BasePairProbabilityCache& probability_cache){
  const double maximum_gap_fraction = _cmflash_parameters.GetMaximumGapFraction();

  vector<bool> is_consensus_column(alignment->alen, true);
  string consensus_structure(alignment->alen, '.');
  string consensus_column_annotation(alignment->alen, '.');
  AnnotateConsensusColumns(alignment, maximum_gap_fraction, is_consensus_column, consensus_column_annotation);

  const auto base_pair_scores = CalculateBasePairScores(alignment, probability_cache, is_consensus_column);
  if(!InferStructure(consensus_structure, base_pair_scores, is_consensus_column, helix_penalty)){
    return ModelPtr();
  }
  SetInfernalConsensus(alignment, consensus_structure, consensus_column_annotation);
  return BuildInfernalModel(alignment, _state->filter_calibration);
}
