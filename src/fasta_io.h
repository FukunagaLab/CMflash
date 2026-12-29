#ifndef CMFLASH_FASTA_IO_H
#define CMFLASH_FASTA_IO_H

#include <string>
#include <vector>

namespace cmflash {
void ReadFasta(const std::string& input_file_name, std::vector<std::string>& sequences,
               std::vector<std::string>& names);
}

#endif
