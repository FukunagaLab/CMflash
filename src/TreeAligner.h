#ifndef CMFLASH_TREE_ALIGNER_H
#define CMFLASH_TREE_ALIGNER_H

#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

struct PostorderNode{
  int type, leftmost_leaf_index, left_position, right_position;
};

struct RNAStructureTree{
  std::vector<PostorderNode> nodes;
  std::vector<int> key_roots;
};

namespace cmflash {
RNAStructureTree BuildStructureTree(const std::string& structure, const std::string& sequence);
}

// Own the reusable DP matrices. Use a separate instance for each concurrent task.
class TreeAligner{
 public:
  TreeAligner();
  ~TreeAligner();
  // The registered trees must stay alive and unmodified through the last
  // indexed call. Preparing another bank discards the previous cache.
  // Structures outside the single- or two-hairpin model use general forest DP.
  void PrepareStemCache(const std::vector<std::vector<RNAStructureTree>>& trees);
  // Share the read-only index and allocate a private working cache.
  void ShareSubtreeIndex(const TreeAligner& prepared);
  // These indexed calls use the bank prepared or shared above.
  double PostorderUpperBound(int seq1, int cand1, int seq2, int cand2);
  double PreorderUpperBound(int seq1, int cand1, int seq2, int cand2);
  double AlignCached(int seq1, int cand1, int seq2, int cand2);
  double Align(const RNAStructureTree& tree1, const RNAStructureTree& tree2,
               std::vector<int>* node_map = nullptr);

 private:
  template<bool Mirrored>
  double TraversalUpperBound(int seq1, int cand1, int seq2, int cand2);

  struct Matrix{
    std::vector<double> data;
    std::size_t columns = 0;

    void Resize(int rows, int cols){
      const std::size_t required = static_cast<std::size_t>(rows) * cols;
      if(data.size() < required) data.resize(required);
      columns = cols;
    }

    double* operator[](int row){ return data.data() + row * columns; }
  };

  struct SubtreeCache;
  struct IndexedSubtreeScores;
  std::unique_ptr<SubtreeCache> _cache;
  Matrix _subtree_score;
  Matrix _forest_score;
  std::vector<std::int64_t> _postorder_score;

  void Traceback(const RNAStructureTree& tree1, const RNAStructureTree& tree2,
                 std::vector<int>& node_map);

  template<class ScoreMatrix>
  void ComputeSubtreeScores(const RNAStructureTree& tree1, const RNAStructureTree& tree2,
                            int root1, int root2, ScoreMatrix& subtree_score, Matrix& forest_score);
};

#endif
