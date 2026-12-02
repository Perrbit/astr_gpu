#ifndef ASTR_INSITU_STREAMLINES_PROBE_TRACE_H
#define ASTR_INSITU_STREAMLINES_PROBE_TRACE_H

#include "insitu_device_streamlines.h"

namespace astr_insitu {
using ProbeTraceCoordinates=viskores::cont::ArrayHandle<NativeVector>;
struct StreamlineProbeOptions {
  bool constant;
  int axis;
  bool forward_only,resident,image_only;
  const std::string& seed_layout;
  const TraceConfiguration* parameters=nullptr;
};

DeviceStreamlines trace_probe_cartesian(const SampleVectorComponents&,
    const viskores::Id3&,const viskores::Id3&,const StreamlineProbeOptions&);
DeviceStreamlines trace_probe_physical(const SampleVectorComponents&,
    const ProbeTraceCoordinates&,const viskores::Id3&,const viskores::Id3&,const StreamlineProbeOptions&);

inline DeviceStreamlines trace_probe(const SampleVectorComponents& vectors,
    const ProbeTraceCoordinates* coordinates,const viskores::Id3& extent,
    const viskores::Id3& offset,const StreamlineProbeOptions& options) {
  if(coordinates) return trace_probe_physical(vectors,*coordinates,extent,offset,options);
  return trace_probe_cartesian(vectors,extent,offset,options);
}

template<bool Physical>
DeviceStreamlines trace_probe_partition(const SampleVectorComponents& vectors,
    const ProbeTraceCoordinates* coordinates,const viskores::Id3& extent,
    const viskores::Id3& offset,const StreamlineProbeOptions& options) {
  return trace_partition_device<Physical>(vectors,vectors,extent,offset,MPI_COMM_WORLD,
    64*1024*1024,options.constant,options.axis,options.forward_only,false,32,options.resident,
    coordinates,Real(1.),options.seed_layout,viskores::Id3(32),options.image_only,nullptr,
    options.parameters);
}
}
#endif
