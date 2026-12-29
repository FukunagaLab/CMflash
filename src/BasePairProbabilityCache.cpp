#include "BasePairProbabilityCache.h"
#include "vienna_rna_adapter.h"
#include <exception>

using namespace std;

namespace cmflash {
namespace {

constexpr size_t BudgetBytes = 16 * 1024 * 1024;
constexpr size_t MaximumCachedLength = 2048;

BasePairProbabilityCache::Matrix Fold(const string& sequence){
  return make_shared<const vector<double>>(vienna::CalculateFoldingProbabilities(sequence));
}

}

void BasePairProbabilityCache::Remember(const string& sequence, const Matrix& matrix){
  const size_t bytes = 2 * (sequence.size() + 1) + sizeof(Entry) +
                            matrix->capacity() * sizeof(double);
  if(bytes > BudgetBytes) return;
  while(_estimated_bytes + bytes > BudgetBytes){
    const auto expired = _entries.find(_recency.back());
    _estimated_bytes -= expired->second.estimated_bytes;
    _entries.erase(expired);
    _recency.pop_back();
  }

  _recency.push_front(sequence);
  try{
    _entries.emplace(sequence, Entry{matrix, _recency.begin(), bytes});
  }catch(...){
    _recency.pop_front();
    throw;
  }
  _estimated_bytes += bytes;
}

BasePairProbabilityCache::Matrix BasePairProbabilityCache::Get(const string& sequence){
  if(sequence.empty() || sequence.size() > MaximumCachedLength) return Fold(sequence);

  Pending waiting;
  unique_ptr<promise<Matrix>> producer;
  {
    lock_guard<mutex> guard(_mutex);
    const auto stored = _entries.find(sequence);
    if(stored != _entries.end()){
      _recency.splice(_recency.begin(), _recency, stored->second.recency);
      return stored->second.probabilities;
    }

    const auto pending = _folds_in_progress.find(sequence);
    if(pending != _folds_in_progress.end()){
      waiting = pending->second;
    }else{
      producer.reset(new promise<Matrix>);
      _folds_in_progress.emplace(sequence, producer->get_future().share());
    }
  }

  if(!producer) return waiting.get();

  // Let other seeds fold different sequences while this matrix is computed.
  try{
    Matrix matrix = Fold(sequence);
    {
      lock_guard<mutex> guard(_mutex);
      Remember(sequence, matrix);
      producer->set_value(matrix);
      _folds_in_progress.erase(sequence);
    }
    return matrix;
  }catch(...){
    lock_guard<mutex> guard(_mutex);
    producer->set_exception(current_exception());
    _folds_in_progress.erase(sequence);
    throw;
  }
}

} // namespace cmflash
