#include "TreeAligner.h"
#include "score_constants.h"
#include "StemAlignment.h"
#include "PostorderSIMD.h"
#include <algorithm>
#include <utility>
#include <array>
#include <cmath>
#include <cfenv>
#include <cstdint>
#include <limits>
#include <unordered_map>

using namespace std;

namespace {
// RIBOSUM85-60 substitution scores from Klein and Eddy (2003), Figure 3.
// https://doi.org/10.1186/1471-2105-4-44
// The symmetric matrices store their lower triangles in hundredths of a bit.
constexpr int ribosum_single[4][4] = {
    {  222},
    { -186,   116},
    { -146,  -248,   103},
    { -139,  -105,  -174,   165},
};
constexpr int ribosum_pair[16][16] = {
    { -249},
    { -704,  -211},
    { -824,  -889,   -80},
    { -432,  -204,  -513,   449},
    { -884,  -937, -1041,  -556,  -513},
    {-1437,  -908, -1453,  -671, -1045,  -359},
    { -468,  -586,  -457,   167,  -357,  -571,   536},
    {-1264, -1045, -1014,  -517,  -849,  -577,  -496,  -228},
    { -686,  -973,  -861,  -533,  -798, -1243,  -600,  -771,  -105},
    { -503,  -381,  -577,   270,  -595,  -370,   211,  -584,  -488,   562},
    { -839, -1105,  -538,  -561, -1136, -1258,  -466, -1369,  -867,  -413,  -198},
    { -584,  -472,  -660,    59,  -793,  -788,   -27,  -561,  -610,   121,  -577,   347},
    { -401,  -533,  -543,   161,  -242,  -688,   275,  -472,  -585,   160,  -575,   -57,   497},
    {-1132,  -867,  -887,  -481,  -708,  -740,  -491,  -383,  -663,  -449, -1201,  -530,  -298,  -321},
    { -616,  -693,  -594,   -51,  -563,  -841,   132,  -736,  -755,    -8,  -427,  -209,   114,  -476,   336},
    { -905,  -783, -1107,  -298,  -839,  -541,  -367,  -521, -1154,  -390, -1079,  -445,  -339,  -597,  -428,    -2},
};

constexpr int score_scale = 100;
constexpr int node_type_count = cmflash::NODE_TYPE_COUNT;
constexpr double blocked_score = -10000.0;
using NodeScores = array<array<double, node_type_count>, node_type_count>;

template <size_t Size>
void AddRibosumBlock(NodeScores& scores, int first_type, const int (&substitution)[Size][Size]){
  for(size_t row = 0; row < Size; ++row){
    const size_t type = first_type + row;
    int negative_sum = 0;
    int negative_count = 0;
    for(size_t column = 0; column < Size; ++column){
      const int cents = substitution[max(row, column)][min(row, column)];
      scores[type][first_type + column] = cents / static_cast<double>(score_scale);
      if(cents < 0){
        negative_sum += cents;
        ++negative_count;
      }
    }

    // The gap score is the mean of the row's negative substitutions.
    const double gap_cents = lround(static_cast<double>(negative_sum) / negative_count);
    scores[0][type] = scores[type][0] = gap_cents / score_scale;
  }
}

// Type 0 is a gap. Types 1..4 are A,C,G,U, and 5..20 are AA,AC,...,UU.
const NodeScores node_score = []{
  NodeScores scores{};
  for(int single = 1; single <= 4; ++single){
    for(int pair = 5; pair < node_type_count; ++pair){
      scores[single][pair] = scores[pair][single] = blocked_score;
    }
  }
  AddRibosumBlock(scores, 1, ribosum_single);
  AddRibosumBlock(scores, 5, ribosum_pair);
  return scores;
}();

// Start with every node aligned to a gap. Matching two nodes replaces
// their two gap scores with one substitution. Store that gain in cents.
struct UpperBoundScores{
  cmflash::NodeGainTable gain{};
  array<int, node_type_count> gap{};
  double max_abs_score = 0.0;
  bool valid = true;

  UpperBoundScores(){
    for(int a = 0; a < node_type_count; ++a){
      // The RIBOSUM gap score depends on the node, not on its side.
      valid = valid && node_score[a][0] == node_score[0][a];
      gap[a] = static_cast<int>(llround(node_score[a][0] * score_scale));
    }
    for(int a = 0; a < node_type_count; ++a){
      for(int b = 0; b < node_type_count; ++b){
        const int cents = static_cast<int>(llround(node_score[a][b] * score_scale));
        valid = valid && cents / static_cast<double>(score_scale) == node_score[a][b];
        gain[a][b] = cents - gap[a] - gap[b];
        max_abs_score = max(max_abs_score, abs(node_score[a][b]));
      }
    }
  }

  int64_t GapSum(const RNAStructureTree& tree) const{
    int64_t sum = 0;
    for(const auto& node : tree.nodes) sum += gap[node.type];
    return sum;
  }
};

const UpperBoundScores bound_scores;

double GuardedBound(int64_t score, size_t n1, size_t n2){
  // Restore the original integer score before applying the original guard.
  // A tree-DP path sums at most m original score terms. For m*epsilon <= 1/4,
  // this covers decimal conversion and all addition orders (gamma_m bound).
  const double infinity = numeric_limits<double>::infinity();
  const double m = static_cast<double>(n1) + n2;
  const double epsilon = numeric_limits<double>::epsilon();
  if(m * epsilon > 0.25) return infinity;
  const double roundoff_guard = 4.0 * (m + 1.0) * (m + 1.0) * epsilon * bound_scores.max_abs_score;
  return nextafter(score / static_cast<double>(score_scale) + roundoff_guard, infinity);
}

double PostorderBound(const RNAStructureTree& tree1, const RNAStructureTree& tree2,
                      int64_t gap_sum, vector<int64_t>& workspace){
  const double infinity = numeric_limits<double>::infinity();
  if(!bound_scores.valid || !numeric_limits<double>::is_iec559 || fegetround() != FE_TONEAREST){
    return infinity; // Unsupported arithmetic disables pruning, not exact DP.
  }

  // Every ordered tree mapping preserves postorder. Drop the ancestor
  // constraints and maximize the gain over the all-gap alignment.
  const size_t n2 = tree2.nodes.size();
  if(workspace.size() < n2 + 1) workspace.resize(n2 + 1);
  int64_t* row = workspace.data();
  fill_n(row, n2 + 1, int64_t(0));
  for(const PostorderNode& node1 : tree1.nodes){
    const auto& gain = bound_scores.gain[node1.type];
    int64_t diagonal = 0;
    for(size_t j = 0; j < n2; ++j){
      const int64_t previous = row[j + 1];
      row[j + 1] = max(max(previous, row[j]), diagonal + gain[tree2.nodes[j].type]);
      diagonal = previous;
    }
  }

  return GuardedBound(row[n2]+gap_sum,tree1.nodes.size(),n2);
}

void BuildKeyRoots(RNAStructureTree& tree){
  const int count = tree.nodes.size();
  vector<int> last_node_for_leaf(count, -1);
  for(int i = 0; i < count; ++i){
    last_node_for_leaf[tree.nodes[i].leftmost_leaf_index] = i;
  }
  for(int i = 0; i < count; ++i){
    if(last_node_for_leaf[tree.nodes[i].leftmost_leaf_index] == i) tree.key_roots.push_back(i);
  }
}
}

RNAStructureTree cmflash::BuildStructureTree(const string& structure, const string& sequence){
  const int length = static_cast<int>(structure.size());
  const string alphabet = "ACGU";
  RNAStructureTree tree;
  tree.nodes.reserve(structure.size() + 1);

  struct OpenPair{
    int left_base_code;
    size_t first_child;
    int left_position;
  };
  vector<OpenPair> open_pairs;
  vector<int> completed_subtrees;

  // A closing pair replaces all completed children by their parent. The
  // extra iteration groups the outermost subtrees under the virtual root.
  for(int i = 0; i <= length; ++i){
    int node_type = 0;
    size_t first_child = 0;
    int left_position = -1;
    int right_position = -1;

    if(i < length){
      const int base = static_cast<int>(alphabet.find(sequence[i]));
      if(structure[i] == '('){
        open_pairs.push_back({base, completed_subtrees.size(), i});
        continue;
      }
      if(structure[i] == '.'){
        node_type = 1 + base;
        first_child = completed_subtrees.size();
        left_position = i;
      }else{
        const OpenPair pair = open_pairs.back();
        open_pairs.pop_back();
        node_type = 5 + 4 * pair.left_base_code + base;
        first_child = pair.first_child;
        left_position = pair.left_position;
        right_position = i;
      }
    }

    const int index = static_cast<int>(tree.nodes.size());
    const int leftmost = first_child == completed_subtrees.size()
        ? index : tree.nodes[completed_subtrees[first_child]].leftmost_leaf_index;
    tree.nodes.push_back({node_type, leftmost, left_position, right_position});
    completed_subtrees.resize(first_child);
    completed_subtrees.push_back(index);
  }

  BuildKeyRoots(tree);
  return tree;
}

namespace {
RNAStructureTree MirrorStructureTree(const RNAStructureTree& tree){
  const int count = tree.nodes.size();
  vector<int> preorder, pending{count - 1};
  preorder.reserve(count);
  while(!pending.empty()){
    const int root = pending.back();
    pending.pop_back();
    preorder.push_back(root);
    // Push right-to-left so the stack visits siblings left-to-right.
    for(int child = root - 1; child >= tree.nodes[root].leftmost_leaf_index;
        child = tree.nodes[child].leftmost_leaf_index - 1){
      pending.push_back(child);
    }
  }
  // Reversed preorder is the mirrored postorder. The original rightmost
  // child is now first. Leave RNA labels and position metadata intact.
  RNAStructureTree mirror;
  mirror.nodes.reserve(count);
  vector<int> leftmost(count);
  for(auto it = preorder.rbegin(); it != preorder.rend(); ++it){
    const int root = *it;
    PostorderNode node = tree.nodes[root];
    node.leftmost_leaf_index = node.leftmost_leaf_index == root
                              ? static_cast<int>(mirror.nodes.size()) : leftmost[root - 1];
    leftmost[root] = node.leftmost_leaf_index;
    mirror.nodes.push_back(node);
  }
  BuildKeyRoots(mirror);
  return mirror;
}

// Each keyroot computation publishes one subtree score for every pair of
// nodes on its two leftmost paths. A later forest DP can read any of them.
struct KeyrootBlock{
  int root, begin, end; // compact score slots: root first, then its leftmost path
  size_t subtree_id;
};
struct IndexedTree{
  vector<KeyrootBlock> blocks;
  vector<int> score_slot; // postorder node -> representative score slot
  int slot_count = 0;
  uint64_t distinct_block_work = 0;
  uint64_t leaf_blocks = 0;
};
struct CandidateTree{
  const RNAStructureTree* forward;
  int64_t gap_sum; // Shared read-only across all comparisons of this candidate.
  RNAStructureTree mirror;
  IndexedTree forward_index, mirror_index;
  cmflash::stems::Tree stems;
};

long double ForestWork(const IndexedTree& a, const IndexedTree& b){
  // Count representative block interiors. Leaf pairs use a table, not DP.
  return static_cast<long double>(a.distinct_block_work) * b.distinct_block_work
       - static_cast<long double>(a.leaf_blocks) * b.leaf_blocks;
}
struct SubtreeHash{
  size_t operator()(const vector<size_t>& signature) const{
    size_t h = 0;
    for(size_t value : signature) h = h * 1000003 + value + 1;
    return h;
  }
};
using SubtreeIds = unordered_map<vector<size_t>, size_t, SubtreeHash>;

void IndexSubtreeSignatures(const RNAStructureTree& tree, SubtreeIds& ids,
                           vector<size_t>& node_ids, vector<int>& first_child){
  vector<size_t> signature;
  for(int i = 0; i < static_cast<int>(tree.nodes.size()); ++i){
    // Full-root pairs cache a scalar. Keep their IDs distinct from proper
    // subtrees even for input trees that reuse the same node labels.
    const bool root = i + 1 == static_cast<int>(tree.nodes.size());
    signature.assign(1, tree.nodes[i].type + (root ? node_type_count : 0));
    // Jump over each child's contiguous postorder interval, right to left.
    for(int j = i - 1; j >= tree.nodes[i].leftmost_leaf_index; j = tree.nodes[j].leftmost_leaf_index - 1){
      signature.push_back(node_ids[j]);
      first_child[i] = j;
    }
    reverse(signature.begin() + 1, signature.end());
    auto existing = ids.find(signature);
    if(existing == ids.end()) existing = ids.emplace(signature, ids.size() + 1).first;
    node_ids[i] = existing->second;
  }
}

IndexedTree IndexTree(const RNAStructureTree& tree, SubtreeIds& ids){
  vector<size_t> node_ids(tree.nodes.size());
  vector<int> first_child(tree.nodes.size(), -1);
  IndexSubtreeSignatures(tree, ids, node_ids, first_child);

  IndexedTree index;
  index.score_slot.resize(tree.nodes.size());
  unordered_map<size_t, int> first_slot;
  for(int root : tree.key_roots){
    const size_t id = node_ids[root];
    auto group = first_slot.emplace(id, index.slot_count);
    const int begin = group.first->second;
    int end = begin;
    // Keyroot leftmost paths partition all nodes. Equal keyroot subtrees
    // have corresponding nodes at the same offset along these paths.
    for(int i = root; i != -1; i = first_child[i]) index.score_slot[i] = end++;
    if(group.second){
      // Keep first occurrences in postorder. Each required lower keyroot
      // occurs earlier, so its representative is also already available.
      index.blocks.push_back({root, begin, end, id});
      index.slot_count = end;
      index.distinct_block_work += root - tree.nodes[root].leftmost_leaf_index + 1;
      index.leaf_blocks += end - begin == 1;
    }
  }
  return index;
}

struct SubtreeIndex{
  vector<vector<CandidateTree>> bank;
  size_t capacity = 128;

  explicit SubtreeIndex(const vector<vector<RNAStructureTree>>& trees) : bank(trees.size()){
    SubtreeIds ids; // Equality checks the entire signature, including child order.
    for(size_t seq = 0; seq < trees.size(); ++seq){
      bank[seq].reserve(trees[seq].size());
      for(const RNAStructureTree& tree : trees[seq]){
        bank[seq].push_back({&tree, bound_scores.GapSum(tree), {}, IndexTree(tree, ids), {},
                             cmflash::stems::Tree::build(tree)});
      }
    }
    for(auto& sequence : bank){
      for(auto& tree : sequence){
        if(tree.stems.ready() && bound_scores.valid)
          tree.stems.profile.prepare(tree.stems.leaves,bound_scores.gain,tree.stems.chain.runs>0);
        auto& c=tree.stems.chain;
        if(c.runs && bound_scores.valid)
          c.paired.prepare(c.pair_type,c.end,c.leaves,bound_scores.gain);
        tree.mirror = MirrorStructureTree(*tree.forward);
        tree.mirror_index = IndexTree(tree.mirror, ids);
      }
    }
    // At most 32768 ordered keys and 262144 doubles, independent of the
    // potentially quadratic number of distinct subtree pairs.
    while(capacity < 32768 && capacity / 8 < ids.size()) capacity *= 2;
  }
};
}

struct TreeAligner::SubtreeCache{
  struct Entry{
    size_t first_id = 0, second_id = 0;
    uint64_t start = 0;
  };
  cmflash::stems::Workspace stem_workspace;
  vector<cmflash::postorder::Profile> bound_profiles, preorder_profiles;
  shared_ptr<const SubtreeIndex> index;
  vector<Entry> slots;
  vector<double> scores;
  uint64_t next = 0;
  int rounding = fegetround();
  double leaf_scores[node_type_count][node_type_count];

  explicit SubtreeCache(shared_ptr<const SubtreeIndex> shared_index)
      : index(move(shared_index)), slots(index->capacity), scores(8 * index->capacity){
    for(int a = 0; a < node_type_count; ++a){
      for(int b = 0; b < node_type_count; ++b){
        const double erase = node_score[a][0], insert = node_score[0][b];
        leaf_scores[a][b] = max(max(insert + erase, erase + insert), 0.0 + node_score[a][b]);
      }
    }
  }

  Entry& Slot(size_t first, size_t second){
    // The hash selects a slot only; a hit requires both exact IDs in order.
    const uint64_t mixed = (first * UINT64_C(0x9e3779b97f4a7c15)) ^ (second * UINT64_C(0xc2b2ae3d27d4eb4f));
    return slots[(mixed ^ (mixed >> 32)) & (slots.size() - 1)];
  }
  const double* Find(const Entry& entry, size_t first, size_t second) const{
    if(entry.first_id != first || entry.second_id != second || next - entry.start > scores.size()) return nullptr;
    return scores.data() + (entry.start & (scores.size() - 1));
  }
  double* Reserve(Entry& entry, size_t first, size_t second, size_t count){
    if(count > scores.size()) return nullptr;
    const size_t remaining = scores.size() - (next & (scores.size() - 1));
    if(count > remaining) next += remaining; // Keep each payload contiguous.
    entry.first_id = first;
    entry.second_id = second;
    entry.start = next;
    next += count;
    return scores.data() + (entry.start & (scores.size() - 1));
  }
};

TreeAligner::TreeAligner() = default;
TreeAligner::~TreeAligner() = default;

void TreeAligner::PrepareStemCache(const vector<vector<RNAStructureTree>>& trees){
  _cache.reset(new SubtreeCache(make_shared<SubtreeIndex>(trees)));
}

template<bool Mirrored>
double TreeAligner::TraversalUpperBound(int seq1, int cand1, int seq2, int cand2){
  const auto& bank = _cache->index->bank;
  const CandidateTree& a = bank[seq1][cand1];
  const CandidateTree& b = bank[seq2][cand2];
  const auto* left = Mirrored ? &a.mirror : a.forward;
  const auto* right = Mirrored ? &b.mirror : b.forward;
  const auto& kernel=cmflash::postorder::kernel();
  const size_t n=left->nodes.size(), m=right->nodes.size();
  if(kernel.compute && n && m && n<=cmflash::postorder::max_nodes &&
     m<=cmflash::postorder::max_nodes && bound_scores.valid &&
     numeric_limits<double>::is_iec559 && fegetround()==FE_TONEAREST){
    auto& profiles = Mirrored ? _cache->preorder_profiles : _cache->bound_profiles;
    if(profiles.size()<=static_cast<size_t>(cand1)) profiles.resize(cand1+1);
    auto& profile=profiles[cand1];
    if(profile.source!=left)
      profile.prepare(*left,kernel.width,bound_scores.gain);
    const auto best=kernel.compute(profile,*right);
    if(best!=cmflash::postorder::saturated)
      return GuardedBound(a.gap_sum+b.gap_sum+best,n,m);
  }
  return PostorderBound(*left, *right, a.gap_sum + b.gap_sum, _postorder_score);
}

double TreeAligner::PostorderUpperBound(int seq1, int cand1, int seq2, int cand2){
  return TraversalUpperBound<false>(seq1, cand1, seq2, cand2);
}

double TreeAligner::PreorderUpperBound(int seq1, int cand1, int seq2, int cand2){
  // Postorder of a mirrored tree is its original preorder reversed.
  // Reversing both strings preserves the alignment score and gap sum.
  return TraversalUpperBound<true>(seq1, cand1, seq2, cand2);
}

void TreeAligner::ShareSubtreeIndex(const TreeAligner& prepared){
  _cache.reset(new SubtreeCache(prepared._cache->index));
}

// During score-only alignment, ordinary postorder indices address compact
// representative rows and columns. The forest matrix retains individual nodes.
struct TreeAligner::IndexedSubtreeScores{
  struct Row{
    double* values;
    const int* slots;
    double& operator[](int node) const{ return values[slots[node]]; }
  };
  Matrix& values;
  const vector<int>& rows;
  const vector<int>& columns;
  Row operator[](int node) const{ return {values[rows[node]], columns.data()}; }
};

double TreeAligner::AlignCached(int seq1, int cand1, int seq2, int cand2){
  SubtreeCache& cache = *_cache;
  const CandidateTree& a1 = cache.index->bank[seq1][cand1];
  const CandidateTree& a2 = cache.index->bank[seq2][cand2];
  if(fegetround() != cache.rounding) return Align(*a1.forward, *a2.forward);

  const auto forward_work = ForestWork(a1.forward_index, a2.forward_index);
  const auto mirror_work = ForestWork(a1.mirror_index, a2.mirror_index);
  const bool mirror = cache.rounding == FE_TONEAREST && mirror_work < forward_work;
  const IndexedTree& left = mirror ? a1.mirror_index : a1.forward_index;
  const IndexedTree& right = mirror ? a2.mirror_index : a2.forward_index;
  const RNAStructureTree& t1 = mirror ? a1.mirror : *a1.forward;
  const RNAStructureTree& t2 = mirror ? a2.mirror : *a2.forward;

  const KeyrootBlock& root1 = left.blocks.back();
  const KeyrootBlock& root2 = right.blocks.back();
  auto& root_slot = cache.Slot(root1.subtree_id, root2.subtree_id);
  if(const double* full = cache.Find(root_slot, root1.subtree_id, root2.subtree_id)){
    return full[0];
  }

  if(a1.stems.ready() && a2.stems.ready() && bound_scores.valid && cache.rounding == FE_TONEAREST){
    const int gain = cache.stem_workspace.score(a1.stems, a2.stems, bound_scores.gain);
    const double result = (a1.gap_sum + a2.gap_sum + gain) / static_cast<double>(score_scale);
    if(double* out = cache.Reserve(root_slot, root1.subtree_id, root2.subtree_id, 1)) *out = result;
    return result;
  }
  _subtree_score.Resize(left.slot_count, right.slot_count);
  _forest_score.Resize(t1.nodes.size() + 1, t2.nodes.size() + 1);
  IndexedSubtreeScores indexed_scores{_subtree_score, left.score_slot, right.score_slot};
  for(const KeyrootBlock& a : left.blocks){
    const bool leaf1 = a.end - a.begin == 1;
    for(const KeyrootBlock& b : right.blocks){
      const bool leaf2 = b.end - b.begin == 1;
      if(leaf1 && leaf2){
        _subtree_score[a.begin][b.begin] = cache.leaf_scores[t1.nodes[a.root].type][t2.nodes[b.root].type];
        continue;
      }
      // No proper subtree can have its own tree's full-root ID. The root
      // pair missed above and cannot have been inserted by an earlier block.
      const bool full_pair = &a == &root1 && &b == &root2;
      auto& slot = full_pair ? root_slot : cache.Slot(a.subtree_id, b.subtree_id);
      const double* saved = full_pair ? nullptr : cache.Find(slot, a.subtree_id, b.subtree_id);
      const int width = b.end - b.begin;
      if(saved){
        for(int p = a.begin; p < a.end; ++p){
          copy_n(saved, width, _subtree_score[p] + b.begin);
          saved += width;
        }
      }else{
        ComputeSubtreeScores(t1, t2, a.root, b.root, indexed_scores, _forest_score);
        if(full_pair){
          // Last block: no enclosing forest can need its path scores.
          const double score = _subtree_score[a.begin][b.begin];
          if(double* out = cache.Reserve(slot, a.subtree_id, b.subtree_id, 1)) *out = score;
          return score;
        }
        const size_t count = static_cast<size_t>(a.end - a.begin) * width;
        if(double* out = cache.Reserve(slot, a.subtree_id, b.subtree_id, count)){
          for(int p = a.begin; p < a.end; ++p){
            out = copy_n(_subtree_score[p] + b.begin, width, out);
          }
        }
      }
    }
  }
  return _subtree_score[root1.begin][root2.begin];
}

double TreeAligner::Align(const RNAStructureTree& tree1, const RNAStructureTree& tree2, vector<int>* node_map){
  int n1 = tree1.nodes.size();
  int n2 = tree2.nodes.size();

  Matrix& subtree_score = _subtree_score;
  Matrix& forest_score = _forest_score;
  subtree_score.Resize(n1, n2);
  forest_score.Resize(n1 + 1, n2 + 1);

  for(int root1 : tree1.key_roots){
    for(int root2 : tree2.key_roots){
      ComputeSubtreeScores(tree1, tree2, root1, root2, subtree_score, forest_score);
    }
  }

  if(node_map != nullptr) Traceback(tree1, tree2, *node_map);
  return subtree_score[n1 - 1][n2 - 1];
}

void TreeAligner::Traceback(const RNAStructureTree& tree1, const RNAStructureTree& tree2,
                            vector<int>& node_map){
  const int n1 = tree1.nodes.size();
  const int n2 = tree2.nodes.size();
  Matrix& subtree_score = _subtree_score;
  Matrix& forest_score = _forest_score;
  node_map.assign(n1, -1);
  vector<pair<int, int> > pending_roots;
  pending_roots.push_back({n1 - 1, n2 - 1});

  while(!pending_roots.empty()){
    int root1 = pending_roots.back().first;
    int root2 = pending_roots.back().second;
    pending_roots.pop_back();

    // Align finished with the full-root pair, so its forest is still in
    // the workspace. Rebuild only for the nested pairs reached later.
    if(root1 != n1 - 1 || root2 != n2 - 1){
      ComputeSubtreeScores(tree1, tree2, root1, root2, subtree_score, forest_score);
    }

    int first1 = tree1.nodes[root1].leftmost_leaf_index;
    int first2 = tree2.nodes[root2].leftmost_leaf_index;
    int row = root1 - first1 + 1;
    int column = root2 - first2 + 1;

    while(row > 0 && column > 0){
      int node_index1 = first1 + row - 1;
      int node_index2 = first2 + column - 1;

      const PostorderNode& node1 = tree1.nodes[node_index1];
      const PostorderNode& node2 = tree2.nodes[node_index2];
      double score = forest_score[row][column];

      bool complete_trees = node1.leftmost_leaf_index == first1 && node2.leftmost_leaf_index == first2;

      if(complete_trees && score == forest_score[row - 1][column - 1] + node_score[node1.type][node2.type]){
        node_map[node_index1] = node_index2;
        row--;
        column--;
      }else if(score == forest_score[row - 1][column] + node_score[node1.type][0]){
        row--;
      }else if(score == forest_score[row][column - 1] + node_score[0][node2.type]){
        column--;
      }else{
        int preceding1 = node1.leftmost_leaf_index - first1;
        int preceding2 = node2.leftmost_leaf_index - first2;

        pending_roots.push_back({node_index1, node_index2});
        row = preceding1;
        column = preceding2;
      }
    }
  }
}

template<class ScoreMatrix>
void TreeAligner::ComputeSubtreeScores(const RNAStructureTree& tree1, const RNAStructureTree& tree2, int root1, int root2, ScoreMatrix& subtree_score, Matrix& forest_score){
  int first1 = tree1.nodes[root1].leftmost_leaf_index;
  int first2 = tree2.nodes[root2].leftmost_leaf_index;

  // A leaf has no child forest: specialize the single row or column.
  // Keep the general recurrence's addition and max order exactly, including
  // off-spine subtree references, so scores and traceback ties are unchanged.
  if(first1 == root1){
    const int leaf_type = tree1.nodes[root1].type;
    const double erase_leaf = node_score[leaf_type][0];
    double* empty = forest_score[0];
    double* row = forest_score[1];
    auto subtree_row = subtree_score[root1];
    empty[0] = 0.0;
    row[0] = erase_leaf;
    for(int j = first2; j <= root2; j++){
      const PostorderNode& node = tree2.nodes[j];
      const int q = j - first2 + 1;
      const double gap = node_score[0][node.type];
      empty[q] = empty[q - 1] + gap;
      const double best_gap = max(empty[q] + erase_leaf, row[q - 1] + gap);
      if(node.leftmost_leaf_index == first2){
        row[q] = max(best_gap, empty[q - 1] + node_score[leaf_type][node.type]);
        subtree_row[j] = row[q];
      }else{
        const int preceding = node.leftmost_leaf_index - first2;
        row[q] = max(best_gap, empty[preceding] + subtree_row[j]);
      }
    }
    return;
  }
  if(first2 == root2){
    const int leaf_type = tree2.nodes[root2].type;
    const double insert_leaf = node_score[0][leaf_type];
    forest_score[0][0] = 0.0;
    forest_score[0][1] = insert_leaf;
    for(int i = first1; i <= root1; i++){
      const PostorderNode& node = tree1.nodes[i];
      const int p = i - first1 + 1;
      const double gap = node_score[node.type][0];
      double* row = forest_score[p];
      const double* previous = forest_score[p - 1];
      row[0] = previous[0] + gap;
      const double best_gap = max(previous[1] + gap, row[0] + insert_leaf);
      if(node.leftmost_leaf_index == first1){
        row[1] = max(best_gap, previous[0] + node_score[node.type][leaf_type]);
        subtree_score[i][root2] = row[1];
      }else{
        const int preceding = node.leftmost_leaf_index - first1;
        row[1] = max(best_gap, forest_score[preceding][0] + subtree_score[i][root2]);
      }
    }
    return;
  }

  // Local row and column numbers count nodes; 0 denotes an empty forest.
  forest_score[0][0] = 0.0;
  for(int i = first1; i <= root1; i++){
    int row = i - first1 + 1;
    forest_score[row][0] = forest_score[row - 1][0] + node_score[tree1.nodes[i].type][0];
  }
  for(int j = first2; j <= root2; j++){
    int col = j - first2 + 1;
    forest_score[0][col] = forest_score[0][col - 1] + node_score[0][tree2.nodes[j].type];
  }

  for(int i = first1; i <= root1; i++){
    const PostorderNode& a = tree1.nodes[i];
    auto subtree_row = subtree_score[i];
    int p = i - first1 + 1;
    for(int j = first2; j <= root2; j++){
      const PostorderNode& b = tree2.nodes[j];
      int q = j - first2 + 1;
      double erase = forest_score[p - 1][q] + node_score[a.type][0];
      double insert = forest_score[p][q - 1] + node_score[0][b.type];
      forest_score[p][q] = max(erase, insert);

      if(a.leftmost_leaf_index == first1 && b.leftmost_leaf_index == first2){
        double match = forest_score[p - 1][q - 1] + node_score[a.type][b.type];
        forest_score[p][q] = max(forest_score[p][q], match);
        subtree_row[j] = forest_score[p][q];
      }else{
        int preceding1 = a.leftmost_leaf_index - first1;
        int preceding2 = b.leftmost_leaf_index - first2;
        forest_score[p][q] = max(forest_score[p][q], forest_score[preceding1][preceding2] + subtree_row[j]);
      }
    }
  }
}
