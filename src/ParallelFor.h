#ifndef CMFLASH_PARALLEL_FOR_H
#define CMFLASH_PARALLEL_FOR_H

#include <algorithm>
#include <cstddef>
#include <cstdlib>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace cmflash {

inline int TeamSize(std::size_t jobs, int requested_threads = 0){
#ifdef _OPENMP
  if(requested_threads == 0){
    requested_threads = std::getenv("OMP_NUM_THREADS") ? omp_get_max_threads() : 1;
  }
  return std::max(1, static_cast<int>(std::min(jobs, static_cast<std::size_t>(requested_threads))));
#else
  (void)jobs;
  (void)requested_threads;
  return 1;
#endif
}

// Each job owns the locations it writes; the caller folds results in order.
template<class Function>
void ParallelFor(std::size_t count, int threads, const Function& execute){
#ifdef _OPENMP
  if(threads > 1){
    std::exception_ptr error;
#pragma omp parallel num_threads(threads)
    {
      const int worker = omp_get_thread_num();
#pragma omp for schedule(dynamic, 1)
      for(std::size_t i = 0; i < count; ++i){
        try{
          execute(i, worker);
        }catch(...){
#pragma omp critical(cmflash_parallel_error)
          {
            if(!error) error = std::current_exception();
          }
        }
      }
    }
    if(error) std::rethrow_exception(error);
    return;
  }
#endif
  (void)threads;
  for(std::size_t i = 0; i < count; ++i) execute(i, 0);
}

}

#endif
