#include "fasta_io.h"
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <utility>

namespace cmflash {

void ReadFasta(const std::string& input_file_name, std::vector<std::string>& sequences,
               std::vector<std::string>& names){
  std::ifstream input(input_file_name);
  if(!input) throw std::runtime_error("can't open input_file:" + input_file_name + ".");

  std::string line, name, sequence;
  const auto finish_record = [&](){
    if(sequence.empty()) throw std::runtime_error("empty FASTA sequence: " + name);
    if(sequence.find_first_not_of("ACGTUacgtu") != std::string::npos){
      std::cerr << "CMflash: skipping sequence with a non-ACGTU base: " << name << '\n';
    }else{
      names.push_back(std::move(name));
      sequences.push_back(std::move(sequence));
    }
    sequence.clear();
  };

  // Preserve full headers, sequence order and the original nucleotide case.
  while(std::getline(input, line)){
    if(!line.empty() && line.back() == '\r') line.pop_back();
    if(line.empty()) continue;
    if(line.front() == '>'){
      if(!name.empty()) finish_record();
      name = line.substr(1);
      if(name.find_first_not_of(" \t") == std::string::npos)
        throw std::runtime_error("missing FASTA sequence name");
    }else{
      if(name.empty()) throw std::runtime_error("expected a FASTA header starting with '>'");
      sequence += line;
    }
  }
  if(input.bad()) throw std::runtime_error("failed to read FASTA file: " + input_file_name);
  if(name.empty()) throw std::runtime_error("empty FASTA file: " + input_file_name);
  finish_record();
}

} // namespace cmflash
