#ifndef CMFLASH_MATCH_ENTROPY_WEIGHT_H
#define CMFLASH_MATCH_ENTROPY_WEIGHT_H

#include "infernal_adapter.h"
extern "C" {
#include "esl_rootfinder.h"
}

namespace cmflash {
namespace entropy_detail {

// Scratch for one CM or one filter objective only. The two Infernal mean
// relative entropy functions read just abc, null, clen, M, stid and e.
// Keep consensus rows in the original order, without changing the counts.
class MatchObjective {
    static const int K = 4;
    struct Row {
        const float* original;
        float probabilities[K*K];
    };
    CM_t view{};
    std::vector<Row> rows;
    std::vector<char> ids;
    std::vector<float*> emissions;
    const Prior_t* prior;
    const double target, upper;
    const bool marginalize;
    bool have_upper = false;
    double upper_value = 0.0;

public:
    MatchObjective(const CM_t* cm, const Prior_t* pri, double goal, bool for_hmm)
        : prior(pri), target(goal), upper(cm->nseq), marginalize(for_hmm) {
        rows.reserve(cm->clen);
        ids.reserve(cm->clen);
        for(int v = 0; v < cm->M; ++v) {
            const char id = cm->stid[v];
            if(id != MATP_MP && id != MATL_ML && id != MATR_MR) continue;
            ids.push_back(id);
            rows.emplace_back();
            rows.back().original = cm->e[v];
        }
        emissions.reserve(rows.size());
        for(Row& r : rows) emissions.push_back(r.probabilities);
        view.abc = cm->abc;
        view.null = cm->null;
        view.clen = cm->clen;
        view.M = static_cast<int>(rows.size());
        view.stid = ids.data();
        view.e = emissions.data();
    }

    MatchObjective(const MatchObjective&) = delete;
    MatchObjective& operator=(const MatchObjective&) = delete;

    int evaluate(double neff, double* value) {
        // Easel checks the upper bracket again at the start of bisection.
        if(neff == upper && have_upper) {
            *value = upper_value;
            return eslOK;
        }
        const float scale = static_cast<float>(neff / upper);
        double counts[K*K], probs[K*K];
        for(int v = 0; v < view.M; ++v) {
            const bool pair = ids[v] == MATP_MP;
            const int n = pair ? K*K : K;
            Row& row = rows[v];
            // Preserve the two float roundings in cm_Rescale and PriorifyCM.
            esl_vec_FCopy(row.original, n, row.probabilities);
            esl_vec_FScale(row.probabilities, n, scale);
            for(int i = 0; i < n; ++i) counts[i] = row.probabilities[i];
            const int status = esl_mixdchlet_MPParameters(pair ? prior->mbp : prior->mnt,
                                                          counts, probs);
            if(status != eslOK) return status;
            for(int i = 0; i < n; ++i) row.probabilities[i] = static_cast<float>(probs[i]);
        }
        const double entropy = marginalize ? cm_MeanMatchRelativeEntropyHMM(&view)
                                           : cm_MeanMatchRelativeEntropy(&view);
        *value = entropy - target;
        if(neff == upper) {
            upper_value = *value;
            have_upper = true;
        }
        return eslOK;
    }

    static int callback(double x, void* data, double* value) {
        return static_cast<MatchObjective*>(data)->evaluate(x, value);
    }
};
} // namespace entropy_detail

// Match cm_EntropyWeight with CMflash's bounds. The optional HMM entropy
// returned by that function is not used by the adapter.
inline int MatchEntropyWeight(CM_t* cm, const Prior_t* prior, double target,
                              int for_hmm, double* ret_effective) {
    if(cm->abc->K != 4 || (cm->flags & CM_RSEARCHEMIT) || cm->nseq < 1 ||
       !prior->mbp || !prior->mnt || prior->mbp->K != 16 || prior->mnt->K != 4) {
        double unused;
        return cm_EntropyWeight(cm, prior, target, 0.1, cm->nseq, for_hmm, &unused, ret_effective);
    }
    entropy_detail::MatchObjective obj(cm, prior, target, for_hmm != 0);
    double value;
    *ret_effective = 0.1;
    int status = obj.evaluate(*ret_effective, &value);
    if(status != eslOK || !(value < 0.0)) return status;
    *ret_effective = cm->nseq;
    status = obj.evaluate(*ret_effective, &value);
    if(status != eslOK || !(value > 0.0)) return status;

    infernal::ResourcePtr<ESL_ROOTFINDER, esl_rootfinder_Destroy> solver(
        esl_rootfinder_Create(entropy_detail::MatchObjective::callback, &obj));
    if(!solver) return eslEMEM;
    esl_rootfinder_SetAbsoluteTolerance(solver.get(), 0.01);
    // Infernal tests 0.1 first but starts the solver at exactly zero.
    return esl_root_Bisection(solver.get(), 0.0, cm->nseq, ret_effective);
}
} // namespace cmflash
#endif
