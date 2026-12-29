#ifndef CMFLASH_YAO_MOTIF_SCORE_H
#define CMFLASH_YAO_MOTIF_SCORE_H

#include <string>
#include <vector>

namespace cmflash {

class BasePairProbabilityCache;

// Annotate each Stockholm record and rank the records after refinement.
void RankMotifsByYaoScore(std::vector<std::string>& motifs, BasePairProbabilityCache& cache);

}

#endif
