#ifndef CMFLASH_VIENNA_RNA_ADAPTER_H
#define CMFLASH_VIENNA_RNA_ADAPTER_H

#include <memory>
#include <string>
#include <vector>

extern "C" {
#include <ViennaRNA/fold_compound.h>
}

namespace cmflash {
namespace vienna {

struct FoldCompoundDeleter{
  void operator()(vrna_fold_compound_t* fc) const { if(fc) vrna_fold_compound_free(fc); }
};
using FoldCompoundPtr = std::unique_ptr<vrna_fold_compound_t, FoldCompoundDeleter>;

// Zero-based triangular storage: result[right * (right - 1) / 2 + left].
std::vector<double> CalculateFoldingProbabilities(const std::string& rna_sequence);

} // namespace vienna
} // namespace cmflash

#endif
