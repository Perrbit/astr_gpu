#include "insitu_streamlines_probe_trace.h"

astr_insitu::DeviceStreamlines astr_insitu::trace_probe_cartesian(
    const SampleVectorComponents& vectors,const viskores::Id3& extent,
    const viskores::Id3& offset,const StreamlineProbeOptions& options) {
  return trace_probe_partition<false>(vectors,nullptr,extent,offset,options);
}
