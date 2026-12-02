#pragma once

#include "insitu_device_product_trace.h"

namespace astr_insitu {

struct RuntimeLineTraceInput {
  const SampleVectorComponents& velocity;
  const SampleVectorComponents* coordinates;
  const viskores::Id3& extent;
  const viskores::Id3& offset;
  const viskores::Id3& global;
  std::uint64_t host_budget;
  const std::string& seeds;
  const std::array<Real,6>* bounds;
  const TraceConfiguration& parameters;
  bool retain_metadata;
};

// Keep the two device instantiations in separate objects for GPUFusion linking.
template<bool Physical>
DeviceStreamlines trace_runtime_line_partition(const RuntimeLineTraceInput& input,
    RuntimeTraceStages stages) {
  return trace_partition_device<Physical,SampleVectorComponents,SampleVectorComponents>(
    input.velocity,input.velocity,input.extent,input.offset,stages.comm,input.host_budget,
    false,0,false,false,input.global[0],true,input.coordinates,Real(1.),input.seeds,
    input.global,true,input.bounds,&input.parameters,input.retain_metadata,stages);
}

extern template DeviceStreamlines trace_runtime_line_partition<false>(
    const RuntimeLineTraceInput&,RuntimeTraceStages);
extern template DeviceStreamlines trace_runtime_line_partition<true>(
    const RuntimeLineTraceInput&,RuntimeTraceStages);

} // namespace astr_insitu
