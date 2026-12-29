#include "YaoMotifScore.h"
#include "infernal_adapter.h"
#include "BasePairProbabilityCache.h"
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <utility>

extern "C" {
#include "esl_msafile.h"
#include "esl_wuss.h"
}

namespace cmflash {
namespace {

// Read the motif with the same Stockholm conventions as cmfinder04 --summarize.
infernal::AlignmentPtr ReadMotif(const std::string& stockholm, ESL_ALPHABET* alphabet){
  ESL_MSAFILE* input = nullptr;
  const int open_status = esl_msafile_OpenMem(&alphabet, stockholm.data(), stockholm.size(),
                                               eslMSAFILE_STOCKHOLM, nullptr, &input);
  infernal::ResourcePtr<ESL_MSAFILE, esl_msafile_Close> reader(input);
  if(open_status != eslOK){
    throw std::runtime_error("Yao score: cannot open the generated Stockholm record");
  }

  ESL_MSA* msa = nullptr;
  const int read_status = esl_msafile_Read(reader.get(), &msa);
  infernal::AlignmentPtr alignment(msa);
  if(read_status != eslOK || !alignment || !alignment->ss_cons){
    throw std::runtime_error("Yao score: cannot read a Stockholm record with SS_cons");
  }
  return alignment;
}

void TrimDegenerateEnds(ESL_MSA& alignment){
  const ESL_ALPHABET* alphabet = alignment.abc;
  for(int row = 0; row < alignment.nseq; ++row){
    auto trim_end = [&](int column, int step){
      for(; column >= 1 && column <= alignment.alen; column += step){
        ESL_DSQ& symbol = alignment.ax[row][column];
        if(esl_abc_XIsDegenerate(alphabet, symbol)){
          symbol = esl_abc_XGetGap(alphabet);
        }else if(!esl_abc_XIsGap(alphabet, symbol)){
          break;
        }
      }
    };
    trim_end(1, 1);
    trim_end(alignment.alen, -1);
  }
}

double AverageSequenceIdentity(const ESL_MSA& alignment){
  if(alignment.nseq == 1) return 1.0;

  constexpr int minimum_comparable_columns = 10;
  const ESL_ALPHABET* alphabet = alignment.abc;
  double weighted_identity = 0.0;
  double total_pair_weight = 0.0;
  for(int i = 1; i < alignment.nseq; ++i){
    for(int j = 0; j < i; ++j){
      int comparable = 0;
      int identical = 0;
      for(int column = 1; column <= alignment.alen; ++column){
        const ESL_DSQ a = alignment.ax[i][column];
        const ESL_DSQ b = alignment.ax[j][column];
        if((esl_abc_XIsGap(alphabet, a) && esl_abc_XIsGap(alphabet, b)) ||
           esl_abc_XIsDegenerate(alphabet, a) || esl_abc_XIsDegenerate(alphabet, b)){
          continue;
        }
        ++comparable;
        if(a == b) ++identical;
      }
      if(comparable >= minimum_comparable_columns){
        const double identity = static_cast<double>(identical) / comparable;
        weighted_identity += identity * alignment.wgt[i] * alignment.wgt[j];
        total_pair_weight += alignment.wgt[i] * alignment.wgt[j];
      }
    }
  }
  if(total_pair_weight == 0.0) return std::numeric_limits<double>::quiet_NaN();
  return weighted_identity / total_pair_weight;
}

int CountConservedPositions(const ESL_MSA& alignment){
  constexpr int minimum_block_length = 4;
  constexpr double maximum_gap_fraction = 0.6;
  constexpr double minimum_conserved_fraction = 0.7;
  constexpr double minimum_conserved_weight = 3.0;
  const ESL_ALPHABET* alphabet = alignment.abc;
  double total_weight = 0.0;
  for(int row = 0; row < alignment.nseq; ++row) total_weight += alignment.wgt[row];
  const double denominator = static_cast<float>(total_weight);
  if(denominator == 0.0) return 0;

  int conserved_positions = 0;
  int block_length = 0;
  for(int column = 1; column <= alignment.alen; ++column){
    std::array<double, 4> counts{};
    int gap_weight = 0;
    for(int row = 0; row < alignment.nseq; ++row){
      const ESL_DSQ symbol = alignment.ax[row][column];
      if(esl_abc_XIsGap(alphabet, symbol)){
        // CMfinder accumulates gap weights in an integer.
        gap_weight = static_cast<int>(gap_weight + alignment.wgt[row]);
      }else if(esl_abc_XIsCanonical(alphabet, symbol)){
        counts[symbol] += alignment.wgt[row];
      }
    }
    if(gap_weight / denominator > maximum_gap_fraction) continue;

    const double most_common_weight = *std::max_element(counts.begin(), counts.end());
    if(most_common_weight / denominator > minimum_conserved_fraction &&
       most_common_weight >= minimum_conserved_weight){
      ++block_length;
    }else{
      if(block_length >= minimum_block_length) conserved_positions += block_length;
      block_length = 0;
    }
  }
  if(block_length >= minimum_block_length) conserved_positions += block_length;
  return conserved_positions;
}

std::size_t CountSpeciesIds(const ESL_MSA& alignment){
  std::unordered_set<std::string> ids;
  for(int row = 0; row < alignment.nseq; ++row){
    std::string id(alignment.sqname[row]);
    // WGS-style accessions share a four-letter project prefix.
    if(id.size() >= 5 && std::isdigit(static_cast<unsigned char>(id[4])) &&
       std::all_of(id.begin(), id.begin() + 4, [](unsigned char c){ return std::isalpha(c); })){
      id.resize(4);
    }else{
      id = id.substr(0, id.find('/'));
    }
    ids.insert(std::move(id));
  }
  return ids.size();
}

double SumConsensusPairProbabilities(ESL_MSA& alignment, BasePairProbabilityCache& cache){
  const int columns = alignment.alen;
  std::vector<int> partners(columns + 1);
  esl_wuss_nopseudo(alignment.ss_cons, alignment.ss_cons);
  if(esl_wuss2ct(alignment.ss_cons, columns, partners.data()) != eslOK){
    throw std::runtime_error("Yao score: invalid consensus structure");
  }
  std::vector<std::pair<int, int>> consensus_pairs;
  for(int left = 1; left <= columns; ++left){
    if(partners[left] > left) consensus_pairs.emplace_back(left, partners[left]);
  }
  if(consensus_pairs.empty()) return 0.0;

  std::vector<double> weighted_probabilities(consensus_pairs.size(), 0.0);
  std::vector<int> sequence_positions(columns + 1);
  std::string sequence;
  sequence.reserve(columns);
  double total_weight = 0.0;
  for(int row = 0; row < alignment.nseq; ++row){
    sequence.clear();
    for(int column = 1; column <= columns; ++column){
      const ESL_DSQ symbol = alignment.ax[row][column];
      if(esl_abc_XIsGap(alignment.abc, symbol)){
        sequence_positions[column] = -1;
      }else{
        sequence_positions[column] = sequence.size();
        sequence.push_back(alignment.abc->sym[symbol]);
      }
    }
    if(sequence.empty()) continue;
    const double weight = alignment.wgt[row];
    // A gap contributes zero probability, while its row still contributes weight.
    total_weight += weight;
    if(sequence.size() < 2) continue;

    const auto probabilities = cache.Get(sequence);
    if(probabilities->empty()) return std::numeric_limits<double>::quiet_NaN();

    for(std::size_t i = 0; i < consensus_pairs.size(); ++i){
      const int left = sequence_positions[consensus_pairs[i].first];
      const int right = sequence_positions[consensus_pairs[i].second];
      if(left >= 0 && right >= 0){
        const std::size_t right_position = right;
        const std::size_t index = right_position * (right_position - 1) / 2 + left;
        weighted_probabilities[i] += (*probabilities)[index] * weight;
      }
    }
  }
  if(total_weight == 0.0) return 0.0;

  double sum = 0.0;
  for(double probability : weighted_probabilities) sum += probability / total_weight;
  return sum;
}

double CalculateYaoScore(ESL_MSA& alignment, BasePairProbabilityCache& cache){
  TrimDegenerateEnds(alignment);
  const double species = CountSpeciesIds(alignment);
  const double copies_per_species = alignment.nseq / species;
  const double identity = AverageSequenceIdentity(alignment);
  const double conserved_positions = CountConservedPositions(alignment);
  const double supported_pairs = SumConsensusPairProbabilities(alignment, cache);
  return std::sqrt((conserved_positions + 0.2) * supported_pairs / identity) *
      species * (1.0 + std::log(copies_per_species));
}

struct ScoredMotif{
  double score;
  std::string stockholm;
};

} // namespace

void RankMotifsByYaoScore(std::vector<std::string>& motifs, BasePairProbabilityCache& cache){
  infernal::AlphabetPtr alphabet(esl_alphabet_Create(eslRNA));
  std::vector<ScoredMotif> scored;
  scored.reserve(motifs.size());
  for(std::string& motif : motifs){
    if(motif.empty()) continue;
    const double score = CalculateYaoScore(*ReadMotif(motif, alphabet.get()), cache);
    std::ostringstream annotation;
    annotation.imbue(std::locale::classic());
    annotation << "#=GF YAO_SCORE " << std::fixed << std::setprecision(6) << score << '\n';
    motif.insert(motif.find('\n') + 1, annotation.str());
    scored.push_back({score, std::move(motif)});
  }
  std::stable_sort(scored.begin(), scored.end(), [](const ScoredMotif& a, const ScoredMotif& b){
    if(!std::isfinite(a.score)) return false;
    return !std::isfinite(b.score) || a.score > b.score;
  });

  motifs.clear();
  for(ScoredMotif& motif : scored) motifs.push_back(std::move(motif.stockholm));
}

} // namespace cmflash
