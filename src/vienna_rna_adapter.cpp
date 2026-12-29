#include "vienna_rna_adapter.h"
#include <cmath>
#include <cstddef>
#include <mutex>
#include <string>
#include <vector>

extern "C" {
#include <ViennaRNA/model.h>
#include <ViennaRNA/fold_compound.h>
#include <ViennaRNA/params/io.h>
#include <ViennaRNA/params/basic.h>
#include <ViennaRNA/params/constants.h>
#include <ViennaRNA/partfunc/global.h>
#include <ViennaRNA/datastructures/dp_matrices.h>
}

using namespace std;

// Return probabilities in a zero-based triangular vector:
// probability(right, left) = result[right * (right - 1) / 2 + left].
vector<double> cmflash::vienna::CalculateFoldingProbabilities(const string& rna_sequence){
  size_t sequence_length = rna_sequence.size();
  if(sequence_length == 0) return vector<double>();

  size_t pair_count = sequence_length > 1
      ? sequence_length * (sequence_length - 1) / 2 : 1;
  vector<double> base_pair_probabilities(pair_count, 0.0);
  if(sequence_length == 1) return base_pair_probabilities;

  static once_flag parameters_loaded;
  call_once(parameters_loaded, []{ vrna_params_load_RNA_Turner1999(); });

  vrna_md_t model_details;
  vrna_md_set_default(&model_details);
  model_details.temperature = 37.0;
  model_details.dangles = 2;
  model_details.noLP = 0;
  model_details.noGU = 0;
  model_details.noGUclosure = 0;
  model_details.special_hp = 1;
  model_details.gquad = 0;
  model_details.circ = 0;
  model_details.logML = 0;
  model_details.salt = 1.021;
  model_details.compute_bpp = 1;

  FoldCompoundPtr fold_compound(vrna_fold_compound(
      rna_sequence.c_str(), &model_details, VRNA_OPTION_PF));
  double ensemble_energy = vrna_pf(fold_compound.get(), NULL);

  // Preserve the original numerical rescaling for long, stable sequences.
  int maximum_rescale_attempts = 4;
  for(int attempt = 0;
      attempt < maximum_rescale_attempts &&
      (!isfinite(ensemble_energy) || ensemble_energy >= INF / 100.0);
      attempt++){
    double probability_scale = fold_compound->exp_params->pf_scale * 2.0;
    fold_compound.reset();

    fold_compound.reset(vrna_fold_compound(
        rna_sequence.c_str(), &model_details, VRNA_OPTION_PF));
    fold_compound->exp_params->pf_scale = probability_scale;
    vrna_exp_params_rescale(fold_compound.get(), NULL);
    ensemble_energy = vrna_pf(fold_compound.get(), NULL);
  }

  // An empty result is skipped by CalculateBasePairScores().
  if(!isfinite(ensemble_energy) || ensemble_energy >= INF / 100.0){
    fold_compound.reset();
    return vector<double>();
  }

  for(size_t right = 1; right < sequence_length; right++){
    for(size_t left = 0; left < right; left++){
      size_t pair_index = right * (right - 1) / 2 + left;
      int vienna_index = fold_compound->iindx[left + 1] - (right + 1);
      base_pair_probabilities[pair_index] =
          fold_compound->exp_matrices->probs[vienna_index];
    }
  }

  fold_compound.reset();
  return base_pair_probabilities;
}
