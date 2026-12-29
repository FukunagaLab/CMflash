#ifndef CMFLASH_EXACT_STEM_SIMD_H
#define CMFLASH_EXACT_STEM_SIMD_H
#include "score_constants.h"
#include <algorithm>
#include <cstdint>
#include <vector>

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
# include <immintrin.h>
# define CMFLASH_LEAF_X86
# define CMFLASH_LEAF_TARGET __attribute__((target("sse4.1")))
#elif defined(__aarch64__) && defined(__ARM_NEON) && !defined(__AARCH64EB__)
# include <arm_neon.h>
# define CMFLASH_LEAF_ARM
# define CMFLASH_LEAF_TARGET
#endif

namespace cmflash {
namespace stems {
// Leaf intervals in both stem solvers and the single-hairpin pair spine use
// 8 unsigned 16-bit cells per vector. Scores at run boundaries, the forest
// recurrence, and restoration of gap scores keep their original widths.
namespace exact {
using Word = std::uint16_t;
using Table = NodeGainTable;
using Spine = void (*)(const int*,int,const Word*,int,const Word*,const int*,int,Word*);
struct Axis { const int *base, *rev, *left, *right; int runs; };
using Sides = void (*)(const Axis&,const Axis&,int,int,int,const Word*,int,int*);
using Compute = int (*)(const int*,int,const Word*,int,int);

#if defined(CMFLASH_LEAF_X86)
using Vec = __m128i;
CMFLASH_LEAF_TARGET inline Vec expand(Vec x,Vec mask){ return _mm_shuffle_epi8(x,mask); }
CMFLASH_LEAF_TARGET inline Vec zero(){ return _mm_setzero_si128(); }
CMFLASH_LEAF_TARGET inline Vec load(const Word* p){ return _mm_loadu_si128(reinterpret_cast<const Vec*>(p)); }
CMFLASH_LEAF_TARGET inline Vec maximum(Vec x,Vec y){ return _mm_max_epu16(x,y); }
CMFLASH_LEAF_TARGET inline Vec add(Vec x,Vec y){ return _mm_add_epi16(x,y); }
CMFLASH_LEAF_TARGET inline Vec diagonal(Vec a,Vec b){ return _mm_alignr_epi8(b,a,14); }
template<int N> CMFLASH_LEAF_TARGET inline Vec shift(Vec x){ return _mm_slli_si128(x,2*N); }
CMFLASH_LEAF_TARGET inline Vec broadcast(Vec x){ return _mm_shuffle_epi8(x,_mm_set1_epi16(0x0f0e)); }
CMFLASH_LEAF_TARGET inline void store(Word* p,Vec x){ _mm_storeu_si128(reinterpret_cast<Vec*>(p),x); }
#elif defined(CMFLASH_LEAF_ARM)
using Vec = uint16x8_t;
inline Vec expand(Vec x,Vec mask){
  return vreinterpretq_u16_u8(vqtbl1q_u8(vreinterpretq_u8_u16(x),vreinterpretq_u8_u16(mask)));
}
inline Vec zero(){ return vdupq_n_u16(0); }
inline Vec load(const Word* p){ return vld1q_u16(p); }
inline Vec maximum(Vec x,Vec y){ return vmaxq_u16(x,y); }
inline Vec add(Vec x,Vec y){ return vaddq_u16(x,y); }
inline Vec diagonal(Vec a,Vec b){ return vextq_u16(a,b,7); }
template<int N> inline Vec shift(Vec x){ return vextq_u16(zero(),x,8-N); }
inline Vec broadcast(Vec x){ return vdupq_laneq_u16(x,7); }
inline void store(Word* p,Vec x){ vst1q_u16(p,x); }
#endif

#if defined(CMFLASH_LEAF_TARGET)
// The left scalar dependency is an inclusive prefix maximum. Propagate
// within the vector at distances 1, 2, 4, then merge the preceding block.
// Short is used only when at most the first four answers are consumed.
template<bool Short=false>
CMFLASH_LEAF_TARGET inline Vec prefix(Vec x){
  x=maximum(x,shift<1>(x));
  x=maximum(x,shift<2>(x));
  return Short ? x : maximum(x,shift<4>(x));
}

// Advance a prefix DP through the next boundary, retaining both 8-column blocks.
CMFLASH_LEAF_TARGET inline void advance(const int* a,int n,const Word* p,int stride,int m,Word* dp){
  if(!m || !n) return;
  Vec first=load(dp);
  Vec second=zero();
  if(m>8) second=load(dp+8);
  for(int i=0; i<n;++i){
    const Word* g=p+(a[i]-1)*stride;
    Vec x=maximum(first,add(shift<1>(first),load(g)));
    x=prefix(x);
    if(m>8){
      Vec y=maximum(second,add(diagonal(first,second),load(g+8)));
      y=prefix(y);
      second=maximum(y,broadcast(x));
    }
    first=x;
  }
  store(dp,first);
  if(m>8) store(dp+8,second);
}

CMFLASH_LEAF_TARGET inline void sides(const Axis& a,const Axis& b,int i,int j,int best,
                                      const Word* p,int stride,int* start){
  // l[0] and r[0] are zero. Keep the two independent alignments
  // separate and combine the values only at matching run boundaries.
  Word l[17]={},r[17]={};
  const int bl=b.left[j],br=b.right[j];
  const int ml=b.left[b.runs]-bl,mr=b.right[b.runs]-br;
  int al=a.left[i],ar=a.right[i];
  for(int u=i+1;u<=a.runs;++u){
    advance(a.base+al,a.left[u]-al,p+bl,stride,ml,l+1);
    advance(a.rev+ar,a.right[u]-ar,p+4*stride+br,stride,mr,r+1);
    al=a.left[u]; ar=a.right[u];
    int* row=start+u*(b.runs+1);
    for(int v=j+1;v<=b.runs;++v)
      row[v]=std::max(row[v],best+l[b.left[v]-bl]+r[b.right[v]-br]);
  }
}

// A run of paired nodes shares the same restart values at each matching
// run boundary. Expand these values once for all rows in the current run.
template<int Blocks>
CMFLASH_LEAF_TARGET inline void paired(const int* a,int n,const Word* p,int stride,
                                      const Word* index,const int* start,int runs,Word* dp){
  Vec row[Blocks],init[Blocks];
  Word heads[8]={};
  for(int j=0;j<runs;++j) heads[j]=static_cast<Word>(start[j]);
  const Vec entries=load(heads);
  for(int k=0;k<Blocks;++k){
    row[k]=load(dp+8*k);
    init[k]=expand(entries,load(index+8*k));
  }
  for(int i=0;i<n;++i){
    const Word* g=p+(a[i]-5)*stride;
    Vec before=zero(),carry=zero();
    for(int k=0;k<Blocks;++k){
      const Vec up=row[k];
      const Vec diag=maximum(init[k],diagonal(before,up));
      before=up;
      Vec x=maximum(up,add(diag,load(g+8*k)));
      x=prefix(x);
      if(k) x=maximum(x,carry);
      row[k]=x;
      if(k+1<Blocks) carry=broadcast(x);
    }
  }
  for(int k=0;k<Blocks;++k) store(dp+8*k,row[k]);
}

// After gap normalization, a row equals the prefix maxima of
// max(above, diagonal + gain). A segment can end inside the profile.
// Extra lanes can only affect positions to their right, never the answer.
template<int Blocks, bool Short=false>
CMFLASH_LEAF_TARGET inline int run(const int* a,int n,const Word* p,int stride,int m) {
  Vec row[Blocks];
  for(int k=0;k<Blocks;++k) row[k]=zero();
  for(int i=0;i<n;++i){
    const Word* g=p+(a[i]-1)*stride;
    Vec before=zero(),carry=zero();
    for(int k=0;k<Blocks;++k){
      const Vec up=row[k];
      const Vec diag=diagonal(before,up);
      before=up;
      Vec x=maximum(up,add(diag,load(g+8*k)));
      x=prefix<Short>(x);
      if(k) x=maximum(x,carry);
      row[k]=x;
      if(k+1<Blocks) carry=broadcast(x);
    }
  }
  Word last[8];
  store(last,row[Blocks-1]);
  return last[(m-1)&7];
}

CMFLASH_LEAF_TARGET inline int align(const int* a,int n,const Word* p,int stride,int m){
  if(m<=4) return run<1,true>(a,n,p,stride,m);
  if(m<=8) return run<1>(a,n,p,stride,m);
  if(m<=16) return run<2>(a,n,p,stride,m);
  if(m<=24) return run<3>(a,n,p,stride,m);
  if(m<=32) return run<4>(a,n,p,stride,m);
  if(m<=40) return run<5>(a,n,p,stride,m);
  return run<6>(a,n,p,stride,m);
}
#endif

inline Compute detect(){
#if defined(CMFLASH_LEAF_X86)
  if(__builtin_cpu_supports("sse4.1") && __builtin_cpu_supports("ssse3")) return align;
#elif defined(CMFLASH_LEAF_ARM)
  return align;
#endif
  return nullptr;
}

struct PairProfile {
  Spine compute=nullptr;
  std::vector<Word> data;
  int stride=0;
  void prepare(const std::vector<int>& types,const std::vector<int>& end,int leaves,const Table& gain){
    compute=nullptr;
#if defined(CMFLASH_LEAF_TARGET)
    int n=static_cast<int>(types.size())-1;
    int runs=static_cast<int>(end.size())-1;
    if(n<1 || n>32 || runs<1 || runs>8 || !detect()) return;
    int max_base=0,max_pair=0;
    for(int i=1;i<=4;++i) for(int j=1;j<=4;++j)
      max_base=std::max(max_base,gain[i][j]);
    for(int i=5;i<=20;++i) for(int j=5;j<=20;++j){
      if(gain[i][j]<0) return;
      max_pair=std::max(max_pair,gain[i][j]);
    }
    // A path uses every paired or unpaired column at most once. This
    // also bounds restarts, which include scores from earlier leaf gaps.
    if(std::int64_t(max_base)*leaves+std::int64_t(max_pair)*n>65535) return;
    stride=(n+7)/8*8;
    data.assign(17*stride,0);
    for(int i=5;i<=20;++i) for(int j=0;j<n;++j)
      data[(i-5)*stride+j]=static_cast<Word>(gain[i][types[j+1]]);
    // Little-endian byte indices gather the two bytes of each 16-bit
    // restart. Unused tail lanes cannot feed back into real columns.
    for(int j=1;j<=runs;++j) for(int k=end[j-1];k<end[j];++k)
      data[16*stride+k]=Word(0x0100+(j-1)*0x0202);
    switch(stride){
      case 8: compute=paired<1>; break;
      case 16:compute=paired<2>; break;
      case 24:compute=paired<3>; break;
      case 32:compute=paired<4>; break;
    }
#else
    (void)types; (void)end; (void)leaves; (void)gain;
#endif
  }
};

struct Profile {
  std::vector<Word> data;
  Sides prefix=nullptr;
  Compute compute=nullptr;
  int stride=0;
  void prepare(const std::vector<int>& bases,const Table& gain,bool single){
    prefix=nullptr;
    compute=nullptr;
    const int len=static_cast<int>(bases.size());
    if(len<4 || len>99 || !detect()) return;
    // Each matched base uses a distinct column. At most len gains can
    // accumulate. Seven readable trailing words cover any segment offset.
    for(int i=1;i<=4;++i) for(int j=1;j<=4;++j)
      if(gain[i][j] > 65535/len) return;
    stride=len+7;
    data.assign(stride*(single?8:4),0);
    for(int i=1;i<=4;++i) for(int j=0;j<len;++j)
      data[(i-1)*stride+j]=static_cast<Word>(std::max(0,gain[i][bases[j]]));
#if defined(CMFLASH_LEAF_TARGET)
    if(single){
      for(int i=0;i<4;++i) for(int j=0;j<len;++j)
        data[(i+4)*stride+j]=data[i*stride+len-1-j];
      prefix=sides;
    }
#endif
    compute=detect();
  }
  bool use(int n,int m) const { return compute && n>=3 && m>=4 && m<=48; }
  int score(const int* a,int n,int u,int m) const { return compute(a,n,data.data()+u,stride,m); }
};
} // namespace exact
} // namespace stems
} // namespace cmflash
#undef CMFLASH_LEAF_X86
#undef CMFLASH_LEAF_ARM
#undef CMFLASH_LEAF_TARGET
#endif
