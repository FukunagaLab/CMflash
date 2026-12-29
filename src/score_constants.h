#ifndef CMFLASH_SCORE_CONSTANTS_H
#define CMFLASH_SCORE_CONSTANTS_H

#include <array>

namespace cmflash {
// Ordered labels: virtual root, A/C/G/U, then the 16 ordered base pairs.
constexpr int NODE_TYPE_COUNT = 1 + 4 + 4 * 4;
using NodeGainTable = std::array<std::array<int, NODE_TYPE_COUNT>, NODE_TYPE_COUNT>;

// Preserve the finite sentinel used by selection and refinement.
constexpr double NEG_INF_SCORE = -10000.0;
}

#endif
