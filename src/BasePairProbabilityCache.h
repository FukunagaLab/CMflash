#ifndef CMFLASH_BASE_PAIR_PROBABILITY_CACHE_H
#define CMFLASH_BASE_PAIR_PROBABILITY_CACHE_H

#include <cstddef>
#include <future>
#include <list>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace cmflash {

// Share immutable, sequence-specific probabilities across one input's EM seeds and Yao scoring.
class BasePairProbabilityCache{
 public:
  using Matrix = std::shared_ptr<const std::vector<double>>;

  // A reader can hold a matrix after the cache evicts its entry.
  Matrix Get(const std::string& sequence);

 private:
  using Pending = std::shared_future<Matrix>;
  struct Entry{
    Matrix probabilities;
    std::list<std::string>::iterator recency;
    std::size_t estimated_bytes;
  };

  void Remember(const std::string& sequence, const Matrix& matrix);

  std::mutex _mutex;
  std::list<std::string> _recency;
  std::unordered_map<std::string, Entry> _entries;
  std::unordered_map<std::string, Pending> _folds_in_progress;
  std::size_t _estimated_bytes = 0;
};

}

#endif
