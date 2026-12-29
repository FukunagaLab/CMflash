#include "CMflash.h"
#include "TreeAligner.h"
#include <algorithm>

using namespace std;

namespace {
vector<int> InsertionWidths(const vector<SeedCandidate>& candidates,
                            const vector<vector<int>>& position_maps){
  const size_t seed_length = candidates.front().seq.size();
  // The final entry reserves columns after the last seed base.
  vector<int> insert_before(seed_length + 1, 0);
  for(size_t row = 0; row < candidates.size(); ++row){
    int previous = -1;
    for(size_t i = 0; i < seed_length; ++i){
      const int position = position_maps[row][i];
      if(position < 0) continue;
      insert_before[i] = max(insert_before[i], position - previous - 1);
      previous = position;
    }
    const int suffix_length = candidates[row].seq.size() - previous - 1;
    insert_before.back() = max(insert_before.back(), suffix_length);
  }
  return insert_before;
}

InitialAlignmentRow AlignToSeedColumns(const SeedCandidate& candidate, const vector<int>& position_map,
                                       const vector<int>& seed_columns, int suffix_column,
                                       int alignment_length){
  InitialAlignmentRow row;
  row.seq_id = candidate.seq_id;
  row.aligned_sequence.assign(alignment_length, '.');

  int previous = -1;
  for(size_t i = 0; i < seed_columns.size(); ++i){
    const int position = position_map[i];
    if(position < 0) continue;

    // Right-align extra bases before the corresponding seed position.
    int column = seed_columns[i] - (position - previous - 1);
    for(int k = previous + 1; k <= position; ++k, ++column){
      row.aligned_sequence[column] = candidate.seq[k];
    }
    previous = position;
  }
  int column = suffix_column;
  for(size_t k = previous + 1; k < candidate.seq.size(); ++k, ++column){
    row.aligned_sequence[column] = candidate.seq[k];
  }
  return row;
}

vector<InitialAlignmentRow> BuildMultipleAlignment(const vector<SeedCandidate>& candidates,
                                                   const vector<vector<int>>& position_maps){
  const auto insert_before = InsertionWidths(candidates, position_maps);
  vector<int> seed_columns(candidates.front().seq.size());
  int column = 0;
  for(size_t i = 0; i < seed_columns.size(); ++i){
    column += insert_before[i];
    seed_columns[i] = column++;
  }
  const int suffix_column = column;
  const int alignment_length = suffix_column + insert_before.back();

  vector<InitialAlignmentRow> alignment;
  alignment.reserve(candidates.size());
  for(size_t row = 0; row < candidates.size(); ++row){
    alignment.push_back(AlignToSeedColumns(candidates[row], position_maps[row],
                                         seed_columns, suffix_column, alignment_length));
  }
  return alignment;
}

} // namespace

vector<InitialAlignmentRow> CMflash::AlignCandidates(const vector<SeedCandidate>& candidates){
  const SeedCandidate& seed = candidates.front();
  const auto seed_tree = cmflash::BuildStructureTree(seed.ss, seed.seq);

  // position_maps[candidate][seed_position] = position_in_candidate.
  vector<vector<int>> position_maps(candidates.size(), vector<int>(seed.seq.size(), -1));
  for(size_t i = 0; i < seed.seq.size(); ++i){
    position_maps[0][i] = i;
  }

  TreeAligner tree_aligner;
  for(size_t j = 1; j < candidates.size(); ++j){
    const auto target_tree = cmflash::BuildStructureTree(candidates[j].ss, candidates[j].seq);

    vector<int> node_map;
    tree_aligner.Align(seed_tree, target_tree, &node_map);

    for(size_t i = 0; i < node_map.size(); ++i){
      if(node_map[i] < 0) continue;
      const PostorderNode& source = seed_tree.nodes[i];
      const PostorderNode& target = target_tree.nodes[node_map[i]];
      if(source.left_position < 0 || target.left_position < 0) continue;

      position_maps[j][source.left_position] = target.left_position;
      if(source.right_position >= 0){
        position_maps[j][source.right_position] = target.right_position;
      }
    }
  }
  return BuildMultipleAlignment(candidates, position_maps);
}
