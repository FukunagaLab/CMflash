#ifndef CMFLASH_POSTORDER_SIMD_H
#define CMFLASH_POSTORDER_SIMD_H

#include "TreeAligner.h"
#include "score_constants.h"
#include <algorithm>
#include <cstdint>
#include <vector>

#if (defined(__i386__) || defined(__x86_64__)) && (defined(__GNUC__) || defined(__clang__))
# include <immintrin.h>
# define CMFLASH_X86_BOUND
#elif defined(__aarch64__) && defined(__ARM_NEON)
# include <arm_neon.h>
# define CMFLASH_NEON_BOUND
#endif

namespace cmflash {
namespace postorder {

using Word = std::uint16_t;
constexpr int max_nodes = 100;
constexpr int max_stride = ((max_nodes + 15) / 16) * 16;
constexpr int labels = NODE_TYPE_COUNT;
constexpr Word saturated = 65535;

// A worker reuses the most recent left tree at each candidate position.
// The right tree indexes one contiguous row of gains per postorder node.
// Preserve argument order even when viewing the DP matrix transposed.
struct Profile {
  const RNAStructureTree* source = nullptr;
  std::vector<Word> gains;
  int stride = 0;

  void prepare(const RNAStructureTree& tree, int width,
               const NodeGainTable& gain){
    const int n = static_cast<int>(tree.nodes.size());
    stride = ((n+width-1)/width)*width;
    gains.resize(labels*stride);
    for(int type=0; type<labels; ++type){
      Word* g = gains.data()+type*stride;
      for(int i=0;i<n;++i){
        const int delta=gain[tree.nodes[i].type][type];
        // Up and left dominate the diagonal, so negative gains act as zero.
        g[i]=static_cast<Word>(std::max(0,std::min(delta,int(saturated))));
      }
      std::fill(g+n,g+stride,Word(0));
    }
    source=&tree;
  }
};

// For each row first form max(above, diagonal + gain), then take an
// inclusive prefix maximum. Carry the last cell between adjacent vectors.
// Pad with zero gains: extra columns repeat the true last score. Saturating
// addition and maximum commute with clipping, since every gain is nonnegative.
// The caller repeats a saturated result with the original 64-bit recurrence.
using Compute = Word (*)(const Profile&, const RNAStructureTree&);
struct Kernel { Compute compute; int width; };

#if defined(CMFLASH_X86_BOUND)
__attribute__((target("ssse3,sse4.1")))
inline Word sse41(const Profile& p, const RNAStructureTree& rows){
  Word storage[2][max_stride+1];
  Word* prev=storage[0]; Word* curr=storage[1];
  const int n=p.stride;
  std::fill_n(prev,n+1,Word(0));
  curr[0]=0;
  const __m128i last=_mm_set1_epi16(0x0f0e);
  for(const auto& node: rows.nodes){
    const Word* gain=p.gains.data()+node.type*n;
    __m128i carry=_mm_setzero_si128();
    for(int j=0;j<n;j+=8){
      const __m128i d=_mm_loadu_si128(reinterpret_cast<const __m128i*>(prev+j));
      const __m128i u=_mm_loadu_si128(reinterpret_cast<const __m128i*>(prev+j+1));
      const __m128i g=_mm_loadu_si128(reinterpret_cast<const __m128i*>(gain+j));
      __m128i x=_mm_max_epu16(u,_mm_adds_epu16(d,g));
      x=_mm_max_epu16(x,_mm_slli_si128(x,2));
      x=_mm_max_epu16(x,_mm_slli_si128(x,4));
      x=_mm_max_epu16(x,_mm_slli_si128(x,8));
      x=_mm_max_epu16(x,carry);
      carry=_mm_shuffle_epi8(x,last);
      _mm_storeu_si128(reinterpret_cast<__m128i*>(curr+j+1),x);
    }
    std::swap(prev,curr);
  }
  return prev[n];
}

__attribute__((target("avx2")))
inline Word avx2(const Profile& p, const RNAStructureTree& rows){
  Word storage[2][max_stride+1];
  Word* prev=storage[0]; Word* curr=storage[1];
  const int n=p.stride;
  std::fill_n(prev,n+1,Word(0));
  curr[0]=0;
  const __m256i last=_mm256_set1_epi16(0x0f0e);
  for(const auto& node:rows.nodes){
    const Word* gain=p.gains.data()+node.type*n;
    __m256i carry=_mm256_setzero_si256();
    for(int j=0;j<n;j+=16){
      const __m256i d=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev+j));
      const __m256i u=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(prev+j+1));
      const __m256i g=_mm256_loadu_si256(reinterpret_cast<const __m256i*>(gain+j));
      __m256i x=_mm256_max_epu16(u,_mm256_adds_epu16(d,g));
      x=_mm256_max_epu16(x,_mm256_slli_si256(x,2));
      x=_mm256_max_epu16(x,_mm256_slli_si256(x,4));
      x=_mm256_max_epu16(x,_mm256_slli_si256(x,8));
      // The three shifts act on independent 128-bit halves. Propagate
      // the low half's maximum to the high half, never in reverse.
      const __m256i ends=_mm256_shuffle_epi8(x,last);
      x=_mm256_max_epu16(x,_mm256_permute2x128_si256(ends,ends,0x08));
      x=_mm256_max_epu16(x,carry);
      _mm256_storeu_si256(reinterpret_cast<__m256i*>(curr+j+1),x);
      carry=_mm256_shuffle_epi8(_mm256_permute4x64_epi64(x,0xff),last);
    }
    std::swap(prev,curr);
  }
  return prev[n];
}
#elif defined(CMFLASH_NEON_BOUND)
inline Word neon(const Profile& p,const RNAStructureTree& rows){
  Word storage[2][max_stride+1];
  Word* prev=storage[0]; Word* curr=storage[1];
  const int n=p.stride;
  std::fill_n(prev,n+1,Word(0));
  curr[0]=0;
  const uint16x8_t zero=vdupq_n_u16(0);
  for(const auto& node:rows.nodes){
    const Word* gain=p.gains.data()+node.type*n;
    uint16x8_t carry=zero;
    for(int j=0;j<n;j+=8){
      uint16x8_t x=vmaxq_u16(vld1q_u16(prev+j+1),vqaddq_u16(vld1q_u16(prev+j),vld1q_u16(gain+j)));
      x=vmaxq_u16(x,vextq_u16(zero,x,7));
      x=vmaxq_u16(x,vextq_u16(zero,x,6));
      x=vmaxq_u16(x,vextq_u16(zero,x,4));
      x=vmaxq_u16(x,carry);
      vst1q_u16(curr+j+1,x);
      carry=vdupq_laneq_u16(x,7);
    }
    std::swap(prev,curr);
  }
  return prev[n];
}
#endif

inline Kernel detect(){
#if defined(CMFLASH_X86_BOUND)
  if(__builtin_cpu_supports("avx2")) return {avx2,16};
  if(__builtin_cpu_supports("sse4.1") && __builtin_cpu_supports("ssse3"))
    return {sse41,8};
#elif defined(CMFLASH_NEON_BOUND)
  return {neon,8};
#endif
  return {nullptr,0};
}
inline const Kernel& kernel(){
  static const Kernel k=detect();
  return k;
}
} // namespace postorder
} // namespace cmflash
#undef CMFLASH_X86_BOUND
#undef CMFLASH_NEON_BOUND
#endif
