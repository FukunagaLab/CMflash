#ifndef CMFLASH_STEM_ALIGNMENT_H
#define CMFLASH_STEM_ALIGNMENT_H

#include "TreeAligner.h"
#include "SingleHairpin.h"
#include <algorithm>
#include <vector>

// Exact, score-only ordered tree alignment for the short candidate structures
// used by CMflash. A gap contributes to the baseline once for each node.
// Matching two nodes adds the substitution score minus both gap scores.
// This implementation uses hundredths of a bit throughout.
namespace cmflash {
namespace stems {

struct Pair {
  int type;
  int child, other; // Nearest paired descendants. Index zero means absent.
};

struct Run {
  int left, right; // Half-open interval in the ordered list of unpaired bases.
  int first, last; // Inclusive pair indices, from innermost to outermost.
  int inner;       // First contained run in postorder, or this run if none.
};

struct Tree {
  std::vector<int> leaves;
  std::vector<Pair> pairs;
  std::vector<Run> runs;
  single::Chain chain;
  exact::Profile profile;
  // For a two-tip tree, postorder visits the left arm, right arm and
  // shared trunk in that order. The trunk can be empty.
  int left_end=0, arm_end=0;
  bool ready() const { return !runs.empty(); }

  // Build once per candidate. Reject other structures so the original
  // general-purpose forest algorithm can handle them without truncation.
  static Tree build(const RNAStructureTree& source) {
    const auto& nodes = source.nodes;
    if (nodes.size() < 2 || nodes.size() > 100 || nodes.back().type != 0) return {};
    Tree t;
    int leaf_count[101] = {};
    int stack[100], pair_id[100], top = 0, tips = 0;
    t.pairs.push_back({0, 0, 0});
    for (int i = 0; i < static_cast<int>(nodes.size()) - 1; ++i) {
      const auto& node = nodes[i];
      if (node.type <= 0 || node.type > 20) return {};
      if (node.type <= 4) {
        t.leaves.push_back(node.type);
      } else {
        const int l = leaf_count[node.leftmost_leaf_index];
        const int r = static_cast<int>(t.leaves.size());
        if (l == r) return {}; // Empty loop, outside the RNA candidate model.
        int child = 0, other = 0;
        while (top && stack[top - 1] >= node.leftmost_leaf_index) {
          if (other) return {};
          other = child;
          child = pair_id[stack[--top]];
        }
        if (!child && ++tips > 2) return {};
        if (!child && tips==2) t.left_end=static_cast<int>(t.runs.size());
        if (other) t.arm_end=static_cast<int>(t.runs.size());
        const int id = static_cast<int>(t.pairs.size());
        t.pairs.push_back({node.type, child, other});
        pair_id[i] = id;
        stack[top++] = i;
        const int k = static_cast<int>(t.runs.size());
        if (k && t.runs.back().left == l && t.runs.back().right == r) {
          t.runs.back().last = id;
        } else {
          int inner = k;
          while (inner && t.runs[inner-1].left >= l) inner = t.runs[inner-1].inner;
          t.runs.push_back({l, r, id, id, inner});
        }
      }
      leaf_count[i+1] = static_cast<int>(t.leaves.size());
    }
    if (tips==2 && !t.arm_end) t.arm_end=static_cast<int>(t.runs.size());
    if (tips==1) {
      // Cache the outside-in chain once per candidate.
      single::Chain& c=t.chain;
      c.leaves=static_cast<int>(t.leaves.size());
      c.pairs=static_cast<int>(t.pairs.size())-1;
      c.runs=static_cast<int>(t.runs.size());
      c.base=t.leaves;
      c.rev.assign(t.leaves.rbegin(),t.leaves.rend());
      c.left.resize(c.runs+1);
      c.right.resize(c.runs+1);
      c.end.resize(c.runs+1);
      c.pair_type.resize(c.pairs+1);
      for (int i=1;i<=c.runs;++i) {
        const Run& u=t.runs[c.runs-i];
        c.left[i]=u.left;
        c.right[i]=c.leaves-u.right;
        c.end[i]=c.pairs-u.first+1;
      }
      for (int p=1;p<=c.pairs;++p) c.pair_type[p]=t.pairs[c.pairs-p+1].type;
    }
    return t;
  }
};

// One instance per worker. Read-only descriptors are shared across workers.
class Workspace {
  std::vector<int> descendant, jump, single_pool;
  int width;

  // Specialized for up to two terminal loops. At any run boundary, the outermost
  // paired matches form an antichain of size at most two. A two-element
  // antichain must choose one node on each arm in both input trees.
  static int segment(const Tree& a, int l, int r, const Tree& b, int u, int v,
                     const Gains& gain) {
    if (l==r || u==v) return 0;
    if (b.profile.use(r-l,v-u)) return b.profile.score(a.leaves.data()+l,r-l,u,v-u);
    int work[101];
    const int n = v-u;
    std::fill_n(work,n+1,0);
    const int *bases = b.leaves.data()+u;
    for (int i=l; i<r; ++i) {
      const auto& g = gain[a.leaves[i]];
      int prev=0, best=0;
      for (int j=0;j<n;++j) {
        const int tmp=work[j+1];
        best=std::max(std::max(best,tmp),prev+g[bases[j]]);
        work[j+1]=best;
        prev=tmp;
      }
    }
    return work[n];
  }

  int two(const Tree& a, const Tree& b, const Run& u, const Run& v,
          int stop_a, int stop_b, const Gains& gain, int ceiling) {
    using std::min;
    using std::max;
    int best=0;
    // Two outermost matches. The three gaps contain unpaired bases only
    // after deletion of unmatched pairs, even when they cross a junction.
    if (stop_a>=a.arm_end && stop_b>=b.arm_end) {
      for (int i=a.left_end-1;i>=0;--i) {
        const Run& x=a.runs[i];
        for (int j=b.left_end-1;j>=0;--j) {
          const Run& y=b.runs[j];
          const int left=jump[i*width+j]+segment(a,u.left,x.left,b,v.left,y.left,gain);
          for (int p=a.arm_end-1;p>=a.left_end;--p) {
            const Run& z=a.runs[p];
            for (int q=b.arm_end-1;q>=b.left_end;--q) {
              const Run& t=b.runs[q];
              int score=left+jump[p*width+q];
              int mid=min(z.left-x.right,t.left-y.right);
              int right=min(u.right-z.right,v.right-t.right);
              if (score+ceiling*(mid+right)<=best) continue;
              score+=segment(a,z.right,u.right,b,t.right,v.right,gain);
              if (score+ceiling*mid<=best) continue;
              best=max(best,score+segment(a,x.right,z.left,b,y.right,t.left,gain));
            }
          }
        }
      }
    }
    // One outermost match. It may itself contain a fork. Deleted
    // off-path pairs cost gaps, but all of their leaves are retained.
    for (int i=stop_a-1;i>=u.inner;--i) {
      const Run& x=a.runs[i];
      for (int j=stop_b-1;j>=v.inner;--j) {
        const Run& y=b.runs[j];
        int score=jump[i*width+j];
        const int left=min(x.left-u.left,y.left-v.left);
        const int right=min(u.right-x.right,v.right-y.right);
        if (score+ceiling*(left+right)<=best) continue;
        score+=segment(a,u.left,x.left,b,v.left,y.left,gain);
        if (score+ceiling*right<=best) continue;
        best=max(best,score+segment(a,x.right,u.right,b,y.right,v.right,gain));
      }
    }
    // No matched pairs. The entire list of unpaired bases is available.
    if (ceiling*min(u.right-u.left,v.right-v.left)>best)
      best=max(best,segment(a,u.left,u.right,b,v.left,v.right,gain));
    return best;
  }

  static void ensure(std::vector<int>& table, size_t required) {
    if (table.size() < required) table.resize(required);
  }

  int solve_two(const Tree& a, const Tree& b, const Gains& gain) {
    const int cols = static_cast<int>(b.pairs.size());
    width = static_cast<int>(b.runs.size());
    const int height = static_cast<int>(a.runs.size());
    int ceiling=0;
    for(int i=1;i<=4;++i) for(int j=1;j<=4;++j)
      ceiling=std::max(ceiling,gain[i][j]);
    ensure(descendant, a.pairs.size() * cols);
    ensure(jump, height * width);
    // The zeroth row and column stay zero for missing child lookups.
    std::fill_n(descendant.data(), cols, 0);
    for (size_t i = 1; i < a.pairs.size(); ++i) descendant[i*cols] = 0;
    int inside = 0;
    for (int r = 0; r < height; ++r) {
      const Run& u = a.runs[r];
      for (int s = 0; s < width; ++s) {
        const Run& v = b.runs[s];
        inside = two(a,b,u,v,r,s,gain,ceiling);
        int best = 0;
        for (int i = u.first; i <= u.last; ++i) {
          const Pair& x = a.pairs[i];
          const auto& g = gain[x.type];
          const int* first = descendant.data() + x.child * cols;
          const int* second = descendant.data() + x.other * cols;
          int* row = descendant.data() + i * cols;
          for (int j = v.first; j <= v.last; ++j) {
            const Pair& y = b.pairs[j];
            // If the next matched pair stays in either current run, it
            // contains all that side's leaves. There is no outside sibling
            // match. Otherwise the forest DP accounts for all inner jumps.
            const int nested = std::max(std::max(first[y.child], first[y.other]),
                                        std::max(second[y.child], second[y.other]));
            const int matched = g[y.type] + std::max(inside, nested);
            best = std::max(best, matched);
            row[j] = std::max(matched, std::max(std::max(first[j], second[j]),
                                                std::max(row[y.child], row[y.other])));
          }
        }
        jump[r*width+s] = best;
      }
    }
    const int n = static_cast<int>(a.leaves.size()), m = static_cast<int>(b.leaves.size());
    const Run& x = a.runs.back();
    const Run& y = b.runs.back();
    // If both last runs span all leaves, their interior DP is already
    // the virtual-root answer except for solutions using a spanning pair.
    if (!x.left && x.right == n && !y.left && y.right == m)
      return std::max(inside, descendant[x.last*cols+y.last]);
    return two(a,b,{0,n,0,0,0},{0,m,0,0,0},height,width,gain,ceiling);
  }
 public:
  int score(const Tree& a, const Tree& b, const Gains& gain) {
    if (a.chain.runs && b.chain.runs)
      return single::score(a.chain,b.chain,gain,single_pool,b.profile);
    return solve_two(a,b,gain);
  }
};

} // namespace stems
} // namespace cmflash
#endif
