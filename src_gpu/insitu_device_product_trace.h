#pragma once

#include <cstddef>

extern "C" void astr_insitu_device_allocation_preflight(std::size_t,const char*);

namespace astr_insitu {
extern bool device_products_initialized;
}

#ifdef ASTR_INSITU_DEVICE_RENDERING
#include "insitu_device_streamlines.h"
#include "insitu_allocation_budget.h"
#include "insitu_product_failure.h"
#include <cstdlib>
#include <limits>
#include <optional>
#include <type_traits>

namespace astr_insitu {
// Every operation is rank-local; the following agreement precedes any next
// distributed tracer call. A damaged device context is never recovered here.
struct RuntimeTraceStages {
  MPI_Comm comm;
  const char* id;
  std::int64_t step;
  template<class Operation>
  auto operator()(const char* stage,Operation operation) const -> decltype(operation()) {
    using Result=decltype(operation());
    std::optional<std::conditional_t<std::is_void_v<Result>,bool,Result>> result;
    std::string error;
    try {
      astr_insitu::LocalAllocationRecovery local_allocations;
#ifdef ASTR_BUILD_TESTING
      if(const char* fault=std::getenv("ASTR_INSITU_TEST_TRACE_ALLOCATION_REFUSAL")) {
        int rank=0;astr_insitu::trace_mpi(MPI_Comm_rank(comm,&rank));
        if(std::string(fault)==std::string(id)+":"+std::to_string(step)+":"+std::to_string(rank)+":"+stage)
          astr_insitu_device_allocation_preflight(std::numeric_limits<std::size_t>::max(),"runtime distributed trace test");
      }
#endif
      if constexpr(std::is_void_v<Result>) {operation();result.emplace(true);}
      else result.emplace(operation());
    } catch(const std::exception& caught) {error=caught.what();}
    if(astr_insitu::consensus_product_failure(comm,error)) throw astr_insitu::CollectiveTraceError(error);
    if constexpr(!std::is_void_v<Result>) return std::move(*result);
  }
};
}
#endif
