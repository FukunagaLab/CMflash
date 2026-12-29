#ifndef CMFLASH_SINGLE_HAIRPIN_H
#define CMFLASH_SINGLE_HAIRPIN_H
#include "ExactStemSIMD.h"
#include <algorithm>
#include <vector>

namespace cmflash {
namespace stems {
using Gains = exact::Table;
namespace single {

// Runs and pair labels are indexed from the outside towards the tip.
// Index zero denotes the boundary before the first run. base is in
// sequence order, rev in reverse order. No parent pointers are stored.
struct Chain {
    int runs=0, pairs=0, leaves=0;
    exact::PairProfile paired;
    std::vector<int> pair_type, end, left, right, base, rev;
};

namespace detail {
// A row of the ordinary gap-normalized string DP.
inline void row(const int* gain_row, const int* b, int m, int* dp) {
    int diag=0, last=0;
    for(int j=0;j<m;++j) {
        int above=dp[j+1];
        last=std::max(std::max(last,above),diag+gain_row[b[j]]);
        diag=above;
        dp[j+1]=last;
    }
}

inline int finish(const int* a, int n, const int* b, int m,
                  const Gains& gain, int* dp) {
    if (!n || !m) return 0;
    std::fill_n(dp,m+1,0);
    for(int i=0;i<n;++i) row(gain[a[i]].data(),b,m,dp);
    return dp[m];
}

// For one previous synchronization and a given side, read the scores of
// all subsequent run boundaries from a single ordinary prefix alignment.
// The first pass saves the left contributions, the second merges the right.
template<bool Right>
inline void side(const Chain& a, const Chain& b, int i, int j,
                 int best, const Gains& gain, int* dp, int* tmp, int* start) {
    const int *pa=Right?a.right.data():a.left.data(), *pb=Right?b.right.data():b.left.data();
    const int *x=Right?a.rev.data():a.base.data(), *y=Right?b.rev.data():b.base.data();
    int r=pa[i], s=pb[j], m=pb[b.runs]-s;
    std::fill_n(dp,m+1,0);
    const int stride=b.runs+1;
    for(int u=i+1;u<=a.runs;++u) {
        if (m) while(r<pa[u]) {row(gain[x[r]].data(),y+s,m,dp); ++r;}
        for(int v=j+1;v<=b.runs;++v) {
            int t=u*stride+v, h=dp[pb[v]-s];
            if(Right) start[t]=std::max(start[t],tmp[t]+h);
            else tmp[t]=best+h;
        }
    }
}
}

// Returns the best increment over the all-gap score. Pair-to-base
// matches are forbidden, and gap scores are additive.
inline int score(const Chain& a, const Chain& b, const Gains& gain,
                 std::vector<int>& pool, const exact::Profile& profile) {
    using namespace detail;
    const int stride=b.runs+1, size=(a.runs+1)*stride;
    const std::size_t need=(b.pairs+1)+(b.leaves+1)+3*size;
    if (pool.size()<need) pool.resize(need);
    int *sp=pool.data(), *dp=sp+b.pairs+1;
    int *start=dp+b.leaves+1, *tmp=start+size, *last=tmp+size;
    std::fill_n(sp,b.pairs+1,0);
    std::fill_n(start,size,0);
    last[0]=0;

    const exact::Axis ax{a.base.data(),a.rev.data(),a.left.data(),a.right.data(),a.runs};
    const exact::Axis bx{b.base.data(),b.rev.data(),b.left.data(),b.right.data(),b.runs};
    exact::Word packed[32]={};
    // start[i,j] is the best gain just before synchronizing two spines
    // in runs i,j. last[i,j] is the maximum for the prefixes through
    // their run ends. If a prefix finishes early, we can skip its unused
    // residues before resuming. Only simultaneous advancement to later
    // runs on both spines can yield any additional leaf gain.
    for(int i=0;i<=a.runs;++i) {
        if(i && b.paired.compute){
            const auto& p=b.paired;
            p.compute(a.pair_type.data()+a.end[i-1]+1,a.end[i]-a.end[i-1],p.data.data(),p.stride,
                      p.data.data()+16*p.stride,start+i*stride+1,b.runs,packed);
            for(int j=1;j<=b.runs;++j) last[i*stride+j]=packed[b.end[j]-1];
        } else if(i) {
            for(int u=a.end[i-1]+1;u<=a.end[i];++u) {
                const int* g=gain[a.pair_type[u]].data();
                int diag=0,h=0;
                for(int j=1;j<=b.runs;++j) {
                    int init=start[i*stride+j];
                    for(int v=b.end[j-1]+1;v<=b.end[j];++v) {
                        int above=sp[v];
                        h=std::max(std::max(h,above),std::max(diag,init)+g[b.pair_type[v]]);
                        diag=above;
                        sp[v]=h;
                    }
                }
            }
            for(int j=1;j<=b.runs;++j) last[i*stride+j]=sp[b.end[j]];
        }
        if(i==a.runs) break;
        for(int j=(i?1:0);j<(i?b.runs:1);++j) {
            if(i==0 && a.left[1]+a.right[1]==0 && b.left[1]+b.right[1]==0
                 && (a.runs==1 || b.runs==1)) continue;
            const int val=last[i*stride+j];
            if(profile.prefix && b.left[b.runs]-b.left[j]<=16 && b.right[b.runs]-b.right[j]<=16){
                profile.prefix(ax,bx,i,j,val,profile.data.data(),profile.stride,start);
                continue;
            }
            side<false>(a,b,i,j,val,gain,dp,tmp,start);
            side<true>(a,b,i,j,val,gain,dp,tmp,start);
        }
    }
    // Below the last matched pair the two sides may cross. Their full
    // concatenation is a single sequence. A per-leaf upper bound avoids
    // an unnecessary exact alignment of most earlier suffixes.
    int highest=0;
    for(int i=1;i<=4;++i) for(int j=1;j<=4;++j)
        highest=std::max(highest,gain[i][j]);
    int answer=last[a.runs*stride+b.runs];
    for(int i=a.runs;i>=0;--i) {
        int n=a.leaves-a.left[i]-a.right[i];
        for(int j=(i?b.runs:0);j>=(i?1:0);--j) {
            int base=last[i*stride+j];
            int m=b.leaves-b.left[j]-b.right[j];
            if(base+highest*std::min(n,m)<=answer) continue;
            int value=profile.use(n,m) ? profile.score(a.base.data()+a.left[i],n,b.left[j],m)
                                        : finish(a.base.data()+a.left[i],n,b.base.data()+b.left[j],m,gain,dp);
            answer=std::max(answer,base+value);
        }
    }
    return answer;
}
} // namespace single
} // namespace stems
} // namespace cmflash
#endif
