#include "infernal_adapter.h"
#include "MatchEntropyWeight.h"
#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <mutex>

using namespace std;

namespace cmflash {
namespace infernal {

void InitializeInfernal(){
  static once_flag logsum_initialized;
  call_once(logsum_initialized, []{
    init_ilogsum();
    FLogsumInit();
    p7_FLogsumInit();
  });
  // Initialize the selected SIMD implementation for the current worker.
  impl_Init();
}

static void InitializeSequenceRecord(ESL_SQ& record, ESL_ALPHABET* alphabet,
                                     char* empty_header, ESL_DSQ* residues, size_t index){
    record = ESL_SQ();
    record.abc = alphabet;
    record.acc = record.desc = empty_header;
    record.tax_id = -1;
    record.idx = index;
    record.nalloc = record.aalloc = record.dalloc = record.srcalloc = -1;
    record.salloc = -1;
    record.roff = record.hoff = record.doff = record.eoff = -1;
    record.dsq = residues;
}

void CreateInfernalSequences(InfernalSequences& database, ESL_ALPHABET* alphabet,
                             const vector<string>& sequences, const vector<string>& names){
    size_t residue_size = 2;  // terminal record
    size_t header_size = 1;   // shared empty string
    int64_t input_size = 0;
    for (size_t i = 0; i < sequences.size(); ++i) {
        residue_size += sequences[i].size() + 2;
        header_size += names[i].size() + 1;
        input_size += sequences[i].size();
    }
    database.records.resize(sequences.size() + 1);
    database.residues.resize(residue_size);
    database.headers.resize(header_size);
    database.cache = ESL_SQCACHE();
    ESL_SQCACHE& cache = database.cache;
    cache.abc = alphabet;
    cache.format = eslSQFILE_FASTA;
    cache.seq_count = sequences.size();
    cache.res_count = input_size;
    cache.res_size = residue_size;
    cache.hdr_size = header_size;
    cache.sq_list = database.records.data();
    cache.residue_mem = database.residues.data();
    cache.header_mem = database.headers.data();

    size_t residue_offset = 0, header_offset = 1;
    for (size_t i = 0; i < sequences.size(); ++i) {
        ESL_SQ& record = database.records[i];
        InitializeSequenceRecord(record, alphabet, database.headers.data(),
                                 database.residues.data() + residue_offset, i);
        record.name = database.headers.data() + header_offset;
        // Stockholm sequence identifiers cannot contain whitespace.
        transform(names[i].begin(), names[i].end(), record.name, [](unsigned char c){
            return isspace(c) ? '_' : static_cast<char>(c);
        });
        header_offset += names[i].size() + 1;
        esl_abc_Digitize(alphabet, sequences[i].c_str(), record.dsq);
        record.n = record.L = record.W = sequences[i].size();
        record.start = 1;
        record.end = record.n;
        residue_offset += sequences[i].size() + 2;
        cache.max_seq = max(cache.max_seq, static_cast<uint32_t>(record.n));
    }

    ESL_SQ& terminal = database.records.back();
    InitializeSequenceRecord(terminal, alphabet, database.headers.data(),
                             database.residues.data() + residue_offset, sequences.size());
    terminal.name = database.headers.data();
    terminal.L = -1;
    terminal.dsq[0] = terminal.dsq[1] = eslDSQ_SENTINEL;
}

string FormatInfernalAlignment(ESL_MSA* msa){
    struct MemoryStream{
        char* buffer = nullptr;
        size_t length = 0;
        FILE* output = nullptr;
        MemoryStream() : output(open_memstream(&buffer, &length)) {}
        ~MemoryStream(){
            if(output) fclose(output);
            free(buffer);
        }
        MemoryStream(const MemoryStream&) = delete;
        MemoryStream& operator=(const MemoryStream&) = delete;
    } stream;
    if(!stream.output) throw runtime_error("Failed to create alignment output stream");
    if(esl_msafile_Write(stream.output, msa, eslMSAFILE_PFAM) != eslOK)
        throw runtime_error("Failed to write alignment");
    int status = fclose(stream.output);
    stream.output = nullptr;
    if(status != 0) throw runtime_error("Failed to close alignment stream");
    return string(stream.buffer, stream.length);
}

void SetInfernalConsensus(ESL_MSA* msa, const string& structure, const string& reference){
    free(msa->ss_cons);
    free(msa->rf);
    esl_strdup(structure.c_str(), -1, &msa->ss_cons);
    esl_strdup(reference.c_str(), -1, &msa->rf);
}

namespace {
using PriorPtr = ResourcePtr<Prior_t, Prior_Destroy>;
using HmmPtr = ResourcePtr<P7_HMM, p7_hmm_Destroy>;
using BackgroundPtr = ResourcePtr<P7_BG, p7_bg_Destroy>;
using BuilderPtr = ResourcePtr<P7_BUILDER, p7_builder_Destroy>;

// Model construction follows the BSD-licensed Infernal 1.1.5 src/cmbuild.c.
void SetFilterMatchPrior(P7_PRIOR* prior){
    const vector<double> weights = {0.079226, 0.259549, 0.241578, 0.419647};
    const vector<vector<double> > counts = {
        {1.294511, 0.400028, 6.579555, 0.509916},
        {0.090031, 0.028634, 0.086396, 0.041186},
        {0.158085, 0.448297, 0.114815, 0.394151},
        {1.740028, 1.487773, 1.565443, 1.947555}
    };
    esl_mixdchlet_Destroy(prior->em);
    prior->em = esl_mixdchlet_Create(4, 4);

    for (int i = 0; i < 4; ++i) {
        prior->em->q[i] = weights[i];
        esl_vec_DCopy(counts[i].data(), 4, prior->em->alpha[i]);
    }
}

void CountAlignmentRows(CM_t* model, Parsetree_t* guide, ESL_MSA* msa, vector<char>& error){
    vector<int> used_el(msa->alen + 1, 0);
    for (int i = 0; i < msa->nseq; ++i) {
        Parsetree_t* trace = NULL;
        Transmogrify(model, error.data(), guide, msa->ax[i], used_el.data(), msa->alen, &trace);
        ParseTreePtr trace_owner(trace);
        ParsetreeCount(model, trace, msa->ax[i], msa->wgt[i]);
    }
}

ModelPtr BuildAlignmentCounts(ESL_MSA* msa, vector<char>& error){
    CM_t *raw = NULL, *cm = NULL;
    Parsetree_t *guide = NULL;
    int status = HandModelmaker(msa, error.data(), TRUE, FALSE, FALSE, 0.5, &raw, &guide);
    ModelPtr raw_owner(raw);
    ParseTreePtr guide_owner(guide);
    if (status == eslEINCOMPAT) return ModelPtr(); /* invalid consensus, reject this seed */
    vector<float> background(msa->abc->K, 1.0f / msa->abc->K);
    esl_vec_FNorm(background.data(), msa->abc->K);
    CMSetNullModel(raw, background.data());
    CMRebalance(raw, error.data(), &cm);
    ModelPtr cm_owner(cm);
    raw_owner.reset();

    CountAlignmentRows(cm, guide, msa, error);
    guide_owner.reset();
    cm->nseq = msa->nseq;
    cm->eff_nseq = msa->nseq;
    cm_zero_flanking_insert_counts(cm, error.data());
    cm_find_and_detach_dual_inserts(cm, TRUE, FALSE);
    if (!cm->emap) cm->emap = CreateEmitMap(cm);
    cm->el_selfsc = sreLOG2(0.94);
    cm->beta_W = DEFAULT_BETA_W;
    cm->qdbinfo->beta1 = DEFAULT_BETA_QDB1;
    cm->qdbinfo->beta2 = DEFAULT_BETA_QDB2;
    cm->null2_omega = DEFAULT_NULL2_OMEGA;
    cm->null3_omega = DEFAULT_NULL3_OMEGA;
    return cm_owner;
}

void ConfigureCountModel(CM_t* cm, Prior_t* prior, vector<char>& error){
    PriorifyCM(cm, prior);
    cm_find_and_detach_dual_inserts(cm, FALSE, TRUE);
    esl_vec_FNorm(cm->null, cm->abc->K);
    for (int v = 0; v < cm->M; ++v) {
        if (cm->sttype[v] == IL_st || cm->sttype[v] == IR_st) {
            esl_vec_FSet(cm->e[v], cm->abc->K * cm->abc->K, 0);
            esl_vec_FCopy(cm->null, cm->abc->K, cm->e[v]);
        }
    }
    CMRenormalize(cm);
    cm->config_opts |= CM_CONFIG_QDB;
    cm_Configure(cm, error.data(), -1);
}

void ApplyEntropyWeight(CM_t* cm, Prior_t* prior, double target, int for_hmm){
    double effective;
    if(MatchEntropyWeight(cm, prior, target, for_hmm, &effective) != eslOK)
        esl_fatal("failed to set the effective sequence count");
    cm->eff_nseq = effective;
    /* cmbuild uses the stored float for the auxiliary HMM, the double for the CM. */
    cm_Rescale(cm, for_hmm ? cm->eff_nseq / (float)cm->nseq : effective / (float)cm->nseq);
}

void SetFilterAnnotations(P7_HMM* hmm, const CM_t* cm){
    free(hmm->rf);
    hmm->rf = NULL;
    hmm->flags &= ~p7H_RF;
    if (cm->rf) {
        esl_strdup(cm->rf, -1, &hmm->rf);
        hmm->flags |= p7H_RF;
    }
    hmm->cs[0] = ' ';
    strcpy(hmm->cs+1, cm->cmcons->cstr);
}

void SetFilterEmissions(P7_HMM* hmm, const CM_t* aux){
    for (int k = 1; k <= hmm->M; ++k) {
        esl_vec_FCopy(aux->mlp7->mat[k], hmm->abc->K, hmm->mat[k]);
        esl_vec_FNorm(hmm->mat[k], hmm->abc->K);
    }
    esl_vec_FSet(hmm->mat[0], hmm->abc->K, 0);
    hmm->mat[0][0] = 1;
    for (int k = 0; k <= hmm->M; ++k) {
        esl_vec_FCopy(aux->mlp7->ins[k], hmm->abc->K, hmm->ins[k]);
        esl_vec_FNorm(hmm->ins[k], hmm->abc->K);
    }
    p7_hmm_SetComposition(hmm);
    hmm->eff_nseq = aux->eff_nseq;
}

HmmPtr BuildFilter(ESL_MSA* msa, CM_t* cm, Prior_t* prior, vector<char>& error){
    BackgroundPtr bg_owner(p7_bg_Create(msa->abc));
    P7_BG* bg = bg_owner.get();
    BuilderPtr builder_owner(p7_builder_Create(NULL, msa->abc));
    P7_BUILDER* builder = builder_owner.get();
    AlignmentPtr alignment_owner(esl_msa_Clone(msa));
    ESL_MSA* alignment = alignment_owner.get();

    SetFilterMatchPrior(builder->prior);
    builder->w_len = -1;
    builder->w_beta = p7_DEFAULT_WINDOW_BETA;
    builder->arch_strategy = p7_ARCH_HAND;
    builder->re_target = DEFAULT_ETARGET_HMMFILTER;
    memset(alignment->rf, '.', alignment->alen);
    for (int k = 1; k <= cm->clen; ++k) alignment->rf[cm->map[k]-1] = 'x';
    P7_HMM* hmm = NULL;
    // BuildInfernalModel calibrates the filter after its emissions are set.
    if (p7_BuilderUncalibrated(builder, alignment, bg, &hmm) != eslOK) {
        esl_fatal("failed to build Infernal filter HMM: %s", builder->errbuf);
    }
    HmmPtr hmm_owner(hmm);
    SetFilterAnnotations(hmm, cm);
    alignment_owner.reset();

    ModelPtr aux_owner = BuildAlignmentCounts(msa, error);
    ApplyEntropyWeight(aux_owner.get(), prior, p7_MeanMatchRelativeEntropy(hmm, bg), TRUE);
    ConfigureCountModel(aux_owner.get(), prior, error);
    SetFilterEmissions(hmm, aux_owner.get());
    aux_owner.reset();
    builder_owner.reset();
    bg_owner.reset();
    return hmm_owner;
}

void SetModelAnnotations(CM_t* cm, const ESL_MSA* msa){
    cm_SetName(cm, msa->name);
    cm_SetAccession(cm, msa->acc);
    cm_SetDescription(cm, msa->desc);
    if (msa->cutset[eslMSA_GA1]) { cm->ga = msa->cutoff[eslMSA_GA1]; cm->flags |= CMH_GA; }
    if (msa->cutset[eslMSA_TC1]) { cm->tc = msa->cutoff[eslMSA_TC1]; cm->flags |= CMH_TC; }
    if (msa->cutset[eslMSA_NC1]) { cm->nc = msa->cutoff[eslMSA_NC1]; cm->flags |= CMH_NC; }
}

void CalibrateAndAttachFilter(CM_t* cm, HmmPtr& filter_owner, vector<char>& error,
                              FilterCalibration& calibration){
    P7_HMM* filter = filter_owner.get();
    // Reuse only the first calibration for this seed. The filter itself
    // contains the updated emissions and transitions from the current M-step.
    if(calibration.calibrated){
        esl_vec_FCopy(calibration.local.data(), p7_NEVPARAM, filter->evparam);
        filter->flags |= p7H_STATS;
    }else{
        if(cm_p7_Calibrate(filter, error.data(), 200, 200, 100, ESL_MAX(100, 2*cm->clen),
                           200, 200, 200, 200, 0.055, 0.065,
                           &calibration.glocal_mu, &calibration.glocal_lambda) != eslOK)
            esl_fatal("failed to calibrate Infernal filter HMM: %s", error.data());
        esl_vec_FCopy(filter->evparam, p7_NEVPARAM, calibration.local.data());
        calibration.calibrated = true;
    }
    cm_p7_hmm_SetConsensus(filter);
    // cm_SetFilterHMM transfers filter ownership to the CM.
    cm_SetFilterHMM(cm, filter_owner.release(), calibration.glocal_mu, calibration.glocal_lambda);
}

} // namespace

ModelPtr BuildInfernalModel(ESL_MSA* msa, FilterCalibration& calibration){
    vector<char> error(eslERRBUFSIZE, 0);
    esl_msa_SetName(msa, "CMfinder-internal", -1);
    clean_cs(msa->ss_cons, msa->alen, TRUE);
    ModelPtr cm_owner = BuildAlignmentCounts(msa, error);
    CM_t* cm = cm_owner.get();
    if (!cm) return ModelPtr();
    PriorPtr prior_owner(Prior_Default(FALSE));
    Prior_t* prior = prior_owner.get();

    SetModelAnnotations(cm, msa);
    double target = (45.0 - eslCONST_LOG2R * log(2.0 / ((double)cm->clen * (cm->clen+1)))) / cm->clen;
    ApplyEntropyWeight(cm, prior, ESL_MAX(target, DEFAULT_ETARGET), FALSE);
    ConfigureCountModel(cm, prior, error);
    cm_SetConsensus(cm, cm->cmcons, NULL);

    HmmPtr filter_owner = BuildFilter(msa, cm, prior, error);
    CalibrateAndAttachFilter(cm, filter_owner, error, calibration);
    prior_owner.reset();
    return cm_owner;
}

namespace {

ESL_OPTIONS SearchOption(const char* name, int type, const char* value){
    ESL_OPTIONS option = {};
    // Easel declares option descriptors with mutable pointers.
    option.name = const_cast<char*>(name);
    option.type = type;
    option.defval = const_cast<char*>(value);
    option.help = const_cast<char*>("");
    return option;
}

vector<ESL_OPTIONS> InfernalSearchOptions(){
    vector<ESL_OPTIONS> options = {
        SearchOption("-g", eslARG_NONE, NULL),
        SearchOption("-Z", eslARG_REAL, NULL),
        SearchOption("--acc", eslARG_NONE, NULL),
        SearchOption("--noali", eslARG_NONE, NULL),
        SearchOption("--verbose", eslARG_NONE, NULL),
        SearchOption("-E", eslARG_REAL, "10.0"),
        SearchOption("-T", eslARG_REAL, NULL),
        SearchOption("--incE", eslARG_REAL, "0.01"),
        SearchOption("--incT", eslARG_REAL, NULL),
        SearchOption("--cut_ga", eslARG_NONE, NULL),
        SearchOption("--cut_nc", eslARG_NONE, NULL),
        SearchOption("--cut_tc", eslARG_NONE, NULL),
        SearchOption("--max", eslARG_NONE, NULL),
        SearchOption("--nohmm", eslARG_NONE, NULL),
        SearchOption("--mid", eslARG_NONE, NULL),
        SearchOption("--default", eslARG_NONE, "default"),
        SearchOption("--rfam", eslARG_NONE, NULL),
        SearchOption("--hmmonly", eslARG_NONE, NULL),
        SearchOption("--FZ", eslARG_REAL, NULL),
        SearchOption("--Fmid", eslARG_REAL, "0.02"),
        SearchOption("--notrunc", eslARG_NONE, NULL),
        SearchOption("--anytrunc", eslARG_NONE, NULL),
        SearchOption("--inttrunc", eslARG_NONE, NULL),
        SearchOption("--onlytrunc", eslARG_NONE, NULL),
        SearchOption("--5trunc", eslARG_NONE, NULL),
        SearchOption("--3trunc", eslARG_NONE, NULL),
        SearchOption("--onepass", eslARG_NONE, NULL),
        SearchOption("--olonepass", eslARG_NONE, NULL),
        SearchOption("--noiter", eslARG_NONE, NULL),
        SearchOption("--trmF3", eslARG_NONE, NULL),
        SearchOption("--nonull3", eslARG_NONE, NULL),
        SearchOption("--mxsize", eslARG_REAL, "128."),
        SearchOption("--cyk", eslARG_NONE, NULL),
        SearchOption("--acyk", eslARG_NONE, NULL),
        SearchOption("--wcx", eslARG_REAL, NULL),
        SearchOption("--toponly", eslARG_NONE, NULL),
        SearchOption("--bottomonly", eslARG_NONE, NULL),
        SearchOption("--glist", eslARG_INFILE, NULL),
        SearchOption("--noF1", eslARG_NONE, NULL),
        SearchOption("--noF2", eslARG_NONE, NULL),
        SearchOption("--noF3", eslARG_NONE, NULL),
        SearchOption("--noF4", eslARG_NONE, NULL),
        SearchOption("--noF6", eslARG_NONE, NULL),
        SearchOption("--doF1b", eslARG_NONE, NULL),
        SearchOption("--noF2b", eslARG_NONE, NULL),
        SearchOption("--noF3b", eslARG_NONE, NULL),
        SearchOption("--noF4b", eslARG_NONE, NULL),
        SearchOption("--doF5b", eslARG_NONE, NULL),
        SearchOption("--F1", eslARG_REAL, NULL),
        SearchOption("--F1b", eslARG_REAL, NULL),
        SearchOption("--F2", eslARG_REAL, NULL),
        SearchOption("--F2b", eslARG_REAL, NULL),
        SearchOption("--F3", eslARG_REAL, NULL),
        SearchOption("--F3b", eslARG_REAL, NULL),
        SearchOption("--F4", eslARG_REAL, NULL),
        SearchOption("--F4b", eslARG_REAL, NULL),
        SearchOption("--F5", eslARG_REAL, NULL),
        SearchOption("--F5b", eslARG_REAL, NULL),
        SearchOption("--F6", eslARG_REAL, NULL),
        SearchOption("--hmmmax", eslARG_NONE, NULL),
        SearchOption("--hmmF1", eslARG_REAL, "0.02"),
        SearchOption("--hmmF2", eslARG_REAL, "1e-3"),
        SearchOption("--hmmF3", eslARG_REAL, "1e-5"),
        SearchOption("--hmmnobias", eslARG_NONE, NULL),
        SearchOption("--hmmnonull2", eslARG_NONE, NULL),
        SearchOption("--nohmmonly", eslARG_NONE, NULL),
        SearchOption("--rt1", eslARG_REAL, "0.25"),
        SearchOption("--rt2", eslARG_REAL, "0.10"),
        SearchOption("--rt3", eslARG_REAL, "0.20"),
        SearchOption("--ns", eslARG_INT, "200"),
        SearchOption("--ftau", eslARG_REAL, "1e-4"),
        SearchOption("--fsums", eslARG_NONE, NULL),
        SearchOption("--fqdb", eslARG_NONE, NULL),
        SearchOption("--fbeta", eslARG_REAL, "1e-7"),
        SearchOption("--fnonbanded", eslARG_NONE, NULL),
        SearchOption("--nocykenv", eslARG_NONE, NULL),
        SearchOption("--cykenvx", eslARG_INT, "10"),
        SearchOption("--tau", eslARG_REAL, "5e-6"),
        SearchOption("--sums", eslARG_NONE, NULL),
        SearchOption("--qdb", eslARG_NONE, NULL),
        SearchOption("--beta", eslARG_REAL, "1e-15"),
        SearchOption("--nonbanded", eslARG_NONE, NULL),
        SearchOption("--nogreedy", eslARG_NONE, NULL),
        SearchOption("--cp9noel", eslARG_NONE, NULL),
        SearchOption("--cp9gloc", eslARG_NONE, NULL),
        SearchOption("--null2", eslARG_NONE, NULL),
        SearchOption("--maxtau", eslARG_REAL, "0.05"),
        SearchOption("--seed", eslARG_INT, "181"),
        SearchOption("--noF5", eslARG_NONE, NULL),
        ESL_OPTIONS()
    };
    return options;
}


void ConfigureSearchModel(CM_t* model, CM_PIPELINE* pipeline){
    model->config_opts = pipeline->cm_config_opts;
    model->align_opts = pipeline->cm_align_opts;
    int check_filter = (pipeline->fcyk_cm_search_opts & CM_SEARCH_QDB) != 0;
    int check_final = (pipeline->final_cm_search_opts & CM_SEARCH_QDB) != 0;
    // Recompute query-dependent bands when the requested thresholds differ.
    if (CheckCMQDBInfo(model->qdbinfo, pipeline->fcyk_beta, check_filter,
                       pipeline->final_beta, check_final) != eslOK) {
        model->config_opts |= CM_CONFIG_QDB;
        model->qdbinfo->beta1 = pipeline->fcyk_beta;
        model->qdbinfo->beta2 = pipeline->final_beta;
    }
    int window = pipeline->do_wcx ? static_cast<int>(model->clen * pipeline->wcx) : -1;
    cm_Configure(model, pipeline->errbuf, window);
}

// The pipeline borrows model. CM_SEARCH_SEQS does not replace that model.
// Profiles are owned here, including any created through cm_Pipeline's out-pointers.
struct SearchResources{
    CM_t* model;
    ESL_GETOPTS* settings = nullptr;
    CM_PIPELINE* pipeline = nullptr;
    P7_PROFILE* profile = nullptr;
    P7_OPROFILE* optimized = nullptr;
    P7_BG* background = nullptr;
    P7_SCOREDATA* score_data = nullptr;
    P7_PROFILE* right_profile = nullptr;
    P7_PROFILE* left_profile = nullptr;
    P7_PROFILE* truncated_profile = nullptr;

    explicit SearchResources(CM_t* borrowed_model) : model(borrowed_model) {}
    SearchResources(const SearchResources&) = delete;
    SearchResources& operator=(const SearchResources&) = delete;
    ~SearchResources(){
        if(pipeline) cm_pipeline_Destroy(pipeline, model);
        if(score_data) p7_hmm_ScoreDataDestroy(score_data);
        if(optimized) p7_oprofile_Destroy(optimized);
        if(profile) p7_profile_Destroy(profile);
        if(right_profile) p7_profile_Destroy(right_profile);
        if(left_profile) p7_profile_Destroy(left_profile);
        if(truncated_profile) p7_profile_Destroy(truncated_profile);
        if(background) p7_bg_Destroy(background);
        if(settings) esl_getopts_Destroy(settings);
    }
};

void CreateBitScorePipeline(SearchResources& resources, const ESL_ALPHABET* alphabet,
                            int64_t input_size, float score_threshold){
    CM_t* model = resources.model;

    // These slots become model-owned and are released by Infernal's FreeCM.
    // C allocation is required because Infernal releases this field with free().
    model->expA = static_cast<ExpInfo_t**>(calloc(EXP_NMODES, sizeof(ExpInfo_t*)));
    for (int i = 0; i < EXP_NMODES; ++i) {
        model->expA[i] = CreateExpInfo();
        SetExpInfo(model->expA[i], 1, 0, 1, 1, 1);
    }
    model->flags |= CMH_EXPTAIL_STATS;

    resources.pipeline = cm_pipeline_Create(resources.settings, const_cast<ESL_ALPHABET*>(alphabet),
                                            model->clen, 100, input_size, CM_ZSETBY_OPTION, CM_SEARCH_SEQS);
    // The CYK trace is sufficient for the M-step and the final alignment.
    resources.pipeline->cm_align_opts &= ~CM_ALIGN_POST;
    // Set numeric parameters directly, without a text conversion or rounding.
    resources.pipeline->by_E = FALSE;
    resources.pipeline->T = score_threshold;
}

void PrepareSearchFilter(SearchResources& resources, vector<float>& parameters){
    CM_t* model = resources.model;
    resources.profile = p7_profile_Create(model->fp7->M, model->abc);
    resources.optimized = p7_oprofile_Create(model->fp7->M, model->abc);
    resources.background = p7_bg_Create(model->abc);
    p7_ProfileConfig(model->fp7, resources.background, resources.profile, 100, p7_LOCAL);
    p7_oprofile_Convert(resources.profile, resources.optimized);
    p7_ProfileConfig(model->fp7, resources.background, resources.profile, 100, p7_GLOCAL);
    parameters.resize(CM_p7_NEVPARAM);
    esl_vec_FCopy(model->fp7_evparam, CM_p7_NEVPARAM, parameters.data());
    resources.score_data = p7_hmm_ScoreDataCreate(resources.optimized, nullptr);

    int pairs = CMCountNodetype(model, MATP_nd);
    if(cm_pli_NewModel(resources.pipeline, CM_NEWMODEL_CM, model, model->clen, model->W, pairs,
                       resources.optimized, resources.background, parameters.data(),
                       resources.optimized->max_length, 0, -1, nullptr) != eslOK)
        esl_fatal("failed to prepare the Infernal pipeline: %s", resources.pipeline->errbuf);
}

void SearchSequenceDatabase(SearchResources& resources, ESL_SQCACHE& database,
                            vector<float>& parameters, CM_TOPHITS* hits){
    const CM_t* model = resources.model;
    // Each worker searches one motif in input order.
    for (uint32_t i = 0; i < database.seq_count; ++i) {
        ESL_SQ* sequence = &database.sq_list[i];
        cm_pli_NewSeq(resources.pipeline, sequence, i);
        if(cm_Pipeline(resources.pipeline, model->offset, resources.optimized, resources.background,
                       parameters.data(), resources.score_data, sequence, hits, FALSE, nullptr,
                       &resources.profile, &resources.right_profile, &resources.left_profile,
                       &resources.truncated_profile, &resources.model) != eslOK)
            esl_fatal("Infernal search failed for %s: %s", sequence->name, resources.pipeline->errbuf);
        cm_pipeline_Reuse(resources.pipeline);
    }
}

void FinalizeSearchHits(CM_TOPHITS* hits){
    vector<char> message(eslERRBUFSIZE, 0);
    cm_tophits_SortForOverlapRemoval(hits);
    cm_tophits_RemoveOrMarkOverlaps(hits, FALSE, message.data());
}

void CopySearchModelMetadata(CM_t* model, const CM_t* source, vector<char>& message){
    cm_SetName(model, source->name);
    if (source->acc) cm_SetAccession(model, source->acc);
    if (source->desc) cm_SetDescription(model, source->desc);
    if (model->rf) memcpy(model->rf, source->rf, source->clen + 2);
    if (model->consensus) memcpy(model->consensus, source->consensus, source->clen + 2);
    if (model->map) esl_vec_ICopy(source->map, source->clen + 1, model->map);
    model->nseq = source->nseq;
    model->eff_nseq = source->eff_nseq;
    model->pbegin = source->pbegin;
    model->pend = source->pend;
    model->beta_W = source->beta_W;
    model->null2_omega = source->null2_omega;
    model->null3_omega = source->null3_omega;
    model->el_selfsc = source->el_selfsc;
    if (model->flags & CMH_GA) model->ga = source->ga;
    if (model->flags & CMH_TC) model->tc = source->tc;
    if (model->flags & CMH_NC) model->nc = source->nc;
    model->W = source->W;
    // This API flag also permits reusing copied bands without a CM file.
    model->W_setby = CM_W_SETBY_CMFILE;
    CopyCMQDBInfo(source->qdbinfo, model->qdbinfo, message.data());
    model->qdbinfo->setby = CM_QDBINFO_SETBY_CMFILE;
}

void CopySearchModelTopologyAndParameters(CM_t* model, const CM_t* source){
    esl_vec_ICopy(source->nodemap, source->nodes, model->nodemap);
    memcpy(model->ndtype, source->ndtype, source->nodes * sizeof(*model->ndtype));
    esl_vec_ICopy(source->ndidx, source->M, model->ndidx);
    esl_vec_ICopy(source->cfirst, source->M, model->cfirst);
    esl_vec_ICopy(source->cnum, source->M, model->cnum);
    esl_vec_ICopy(source->plast, source->M, model->plast);
    esl_vec_ICopy(source->pnum, source->M, model->pnum);
    memcpy(model->sttype, source->sttype, source->M * sizeof(*model->sttype));
    memcpy(model->stid, source->stid, source->M * sizeof(*model->stid));
    esl_vec_FCopy(source->null, source->abc->K, model->null);
    for (int state = 0; state < source->M; ++state) {
        esl_vec_FCopy(source->t[state], MAXCONNECT, model->t[state]);
        esl_vec_FCopy(source->e[state], source->abc->K * source->abc->K, model->e[state]);
    }
}

} // namespace

TopHitsPtr SearchInfernalModel(CM_t* model, ESL_SQCACHE& database, int64_t input_size, float score_threshold){
    vector<string> arguments = {"cmsearch", "--notrunc", "--noF6", "-g", "--acyk",
                                "--toponly", "--mxsize", "4000"};
    vector<char*> argv(arguments.size() + 1, NULL);
    for (size_t i = 0; i < arguments.size(); ++i) argv[i] = &arguments[i][0];
    vector<ESL_OPTIONS> options = InfernalSearchOptions();
    SearchResources resources(model);
    resources.settings = esl_getopts_Create(options.data());
    esl_opt_ProcessCmdline(resources.settings, arguments.size(), argv.data());

    CreateBitScorePipeline(resources, database.abc, input_size, score_threshold);
    TopHitsPtr hits(cm_tophits_Create());
    ConfigureSearchModel(model, resources.pipeline);

    vector<float> parameters;
    PrepareSearchFilter(resources, parameters);
    SearchSequenceDatabase(resources, database, parameters, hits.get());
    FinalizeSearchHits(hits.get());
    return hits;
}

ModelPtr CreateInfernalSearchModel(const CM_t* source){
    vector<char> message(eslERRBUFSIZE, 0);
    ModelPtr model_owner(CreateCMShell());
    CM_t* model = model_owner.get();
    model->flags = source->flags & (CMH_RF | CMH_CONS | CMH_MAP | CMH_GA | CMH_TC | CMH_NC);
    CreateCMBody(model, source->nodes, source->M, source->clen, source->abc);

    CopySearchModelMetadata(model, source, message);
    CopySearchModelTopologyAndParameters(model, source);
    if (source->flags & CMH_FP7) {
        HmmPtr filter(p7_hmm_Clone(source->fp7));
        cm_SetFilterHMM(model, filter.release(), source->fp7_evparam[CM_p7_GFMU], source->fp7_evparam[CM_p7_GFLAMBDA]);
    }
    CMRenormalize(model);
    model->emap = CreateEmitMap(model);
    return model_owner;
}

} // namespace infernal
} // namespace cmflash
