#include "CMflash_parameters.h"
#include <cerrno>
#include <climits>
#include <cstdlib>
#include <getopt.h>
#include <iostream>
#include <sys/stat.h>

using namespace std;

namespace {

void WriteUsage(ostream& out){
  const CMflashParameters defaults;
  out << "Usage: cmflash -i input.fa -o output.sto [options]\n"
      << "  -i, --input FILE                       Input FASTA file\n"
      << "  -o, --output FILE                      Output Stockholm file\n"
      << "  -t, --threads N                        Threads (OMP_NUM_THREADS, or 1)\n"
      << "  -c, --max-candidates-per-sequence N    Candidates per sequence and hairpin class ("
      << defaults.GetMaxCandidatesPerSequence() << ")\n"
      << "  -n, --max-initial-motifs N             Initial motifs per hairpin class ("
      << defaults.GetMaxInitialMotifCount() << ")\n"
      << "      --yao-score                        Score and rank output motifs by Yao's formula\n"
      << "      --version                          Show the version\n"
      << "  -h, --help                             Show this help\n";
}

int ParsePositiveInteger(const char* argument, const char* name){
  char* end = nullptr;
  errno = 0;
  const long value = strtol(argument, &end, 10);
  if(end == argument || *end != '\0' || errno == ERANGE || value < 1 || value > INT_MAX){
    cerr << "Error: " << name << " requires a positive integer" << endl;
    exit(1);
  }
  return static_cast<int>(value);
}

} // namespace

void CMflashParameters::SetParameters(int argc, char* argv[]){
  *this = CMflashParameters{};

  enum { yao_score_option = 256, version_option };
  const struct option long_options[] = {
    {"input", required_argument, nullptr, 'i'},
    {"output", required_argument, nullptr, 'o'},
    {"threads", required_argument, nullptr, 't'},
    {"max-candidates-per-sequence", required_argument, nullptr, 'c'},
    {"max-initial-motifs", required_argument, nullptr, 'n'},
    {"yao-score", no_argument, nullptr, yao_score_option},
    {"version", no_argument, nullptr, version_option},
    {"help", no_argument, nullptr, 'h'},
    {nullptr, 0, nullptr, 0}
  };

  opterr = 0;
  optind = 1;
  int option;
  while((option = getopt_long(argc, argv, ":i:o:t:c:n:h", long_options, nullptr)) != -1){
    if((option == 'i' || option == 'o') &&
       (optarg[0] == '\0' || optarg[0] == '-')){
      cerr << "Error: missing file name after -" << static_cast<char>(option) << endl;
      WriteUsage(cerr);
      exit(1);
    }

    switch(option){
    case 'i':
      _input_file_name = optarg;
      break;
    case 'o':
      _output_file_name = optarg;
      break;
    case 't':
      _thread_count = ParsePositiveInteger(optarg, "--threads");
      break;
    case 'c':
      _max_candidates_per_sequence = ParsePositiveInteger(optarg, "--max-candidates-per-sequence");
      break;
    case 'n':
      _max_initial_motif_count = ParsePositiveInteger(optarg, "--max-initial-motifs");
      break;
    case yao_score_option:
      _rank_by_yao_score = true;
      break;
    case version_option:
    case 'h':
      cout << "CMflash " << CMFLASH_VERSION << '\n';
      if(option == 'h') WriteUsage(cout);
      exit(0);
    case ':':
      cerr << "Error: missing argument for " << argv[optind - 1] << endl;
      WriteUsage(cerr);
      exit(1);
    default:
      cerr << "Error: invalid option " << argv[optind - 1] << endl;
      WriteUsage(cerr);
      exit(1);
    }
  }

  if(optind < argc){
    cerr << "Error: unexpected argument: " << argv[optind] << endl;
    WriteUsage(cerr);
    exit(1);
  }

  if(_input_file_name.empty() || _output_file_name.empty()){
    cerr << "Error: both -i and -o are required" << endl;
    WriteUsage(cerr);
    exit(1);
  }

  struct stat input_info, output_info;
  if(stat(_input_file_name.c_str(), &input_info) == 0 &&
     stat(_output_file_name.c_str(), &output_info) == 0 &&
     input_info.st_dev == output_info.st_dev &&
     input_info.st_ino == output_info.st_ino){
    cerr << "Error: input and output must be different files" << endl;
    exit(1);
  }
}
