#ifndef CMFLASH_INFERNAL_ADAPTER_H
#define CMFLASH_INFERNAL_ADAPTER_H

#include <array>
#include <memory>
#include <string>
#include <vector>

extern "C" {
#include "infernal.h"
#include "esl_msafile.h"
#include "esl_vectorops.h"
}

namespace cmflash {
namespace infernal {

// Owning handles release C-library resources with the matching destructor.
// Raw pointers passed into adapter functions are borrowed unless stated otherwise.
template<typename T, void (*Destroy)(T*)>
struct ResourceDeleter{
  void operator()(T* resource) const { if(resource) Destroy(resource); }
};

template<typename T, void (*Destroy)(T*)>
using ResourcePtr = std::unique_ptr<T, ResourceDeleter<T, Destroy> >;

using AlphabetPtr = ResourcePtr<ESL_ALPHABET, esl_alphabet_Destroy>;
using AlignmentPtr = ResourcePtr<ESL_MSA, esl_msa_Destroy>;
using ModelPtr = ResourcePtr<CM_t, FreeCM>;
using AlignmentDisplayPtr = ResourcePtr<CM_ALIDISPLAY, cm_alidisplay_Destroy>;
using TopHitsPtr = ResourcePtr<CM_TOPHITS, cm_tophits_Destroy>;
using SequencePtr = ResourcePtr<ESL_SQ, esl_sq_Destroy>;
using ParseTreePtr = ResourcePtr<Parsetree_t, FreeParsetree>;

struct InfernalSequences{
  ESL_SQCACHE cache{}; // Borrowed views into the buffers below; the alphabet is borrowed.
  std::vector<ESL_SQ> records;
  std::vector<ESL_DSQ> residues;
  std::vector<char> headers;

  InfernalSequences() = default;
  // Copying or moving this aggregate would leave cache pointers ambiguous.
  InfernalSequences(const InfernalSequences&) = delete;
  InfernalSequences& operator=(const InfernalSequences&) = delete;
  InfernalSequences(InfernalSequences&&) = delete;
  InfernalSequences& operator=(InfernalSequences&&) = delete;
};

void InitializeInfernal();
void CreateInfernalSequences(InfernalSequences& database, ESL_ALPHABET* alphabet,
                             const std::vector<std::string>& sequences, const std::vector<std::string>& names);
std::string FormatInfernalAlignment(ESL_MSA* msa);
void SetInfernalConsensus(ESL_MSA* msa, const std::string& structure, const std::string& reference);

// One entry for a single motif's consecutive EM iterations. Never retain the
// CM, HMM, or pointers into their storage.
struct FilterCalibration {
  bool calibrated = false;
  std::array<float, p7_NEVPARAM> local{};
  double glocal_mu = 0.0, glocal_lambda = 0.0;
};

ModelPtr BuildInfernalModel(ESL_MSA* alignment, FilterCalibration& calibration);
ModelPtr CreateInfernalSearchModel(const CM_t* model);
TopHitsPtr SearchInfernalModel(CM_t* model, ESL_SQCACHE& database, int64_t input_size, float score_threshold);

} // namespace infernal
} // namespace cmflash

#endif
