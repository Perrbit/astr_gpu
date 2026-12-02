#include "insitu_device_geometry.h"
#include <viskores/cont/ArrayCopy.h>
#include <viskores/cont/CellSetSingleType.h>
#include <viskores/cont/Initialize.h>
#include <mpi.h>
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef ASTR_INSITU_VTK_ORACLE
#include <vtkNew.h>
#include <vtkPolyData.h>
#include <vtkPoints.h>
#include <vtkCellArray.h>
#include <vtkCell.h>
#include <vtkDoubleArray.h>
#include <vtkPointData.h>
#include <vtkXMLPolyDataWriter.h>
#include <vtkXMLPolyDataReader.h>
#endif
#include <nvtx3/nvToolsExt.h>
#include <math_constants.h>

using Diagnostics=astr_insitu::DeviceDiagnostics;

__host__ __device__ viskores::Vec3f value(double x,double y,double z) {
  return viskores::Vec3f(sin(x)*cos(y)*cos(z),-cos(x)*sin(y)*cos(z),0.);
}
__host__ __device__ double q_value(double x,double y,double z) {
  return (sin(x)*sin(x)*sin(y)*sin(y)-cos(x)*cos(x)*cos(y)*cos(y))*cos(z)*cos(z);
}
__host__ __device__ viskores::Vec3f mapped_point(double x,double y,double z) {
  return viskores::Vec3f(x+.15*sin(x)*sin(y),y+.15*sin(y)*sin(z),z+.15*sin(z)*sin(x));
}
__global__ void generate_coordinates(viskores::Vec3f* xyz,int nx,int ny,int nz,int ox,int oy,int oz,double h) {
  const int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<nx*ny*nz) xyz[i]=mapped_point((i%nx+ox)*h,(i/nx%ny+oy)*h,(i/(nx*ny)+oz)*h);
}
__global__ void generate(viskores::Vec3f* velocity,Diagnostics* diagnostics,int nx,int ny,int nz,
                         int ox,int oy,int oz,double h) {
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=nx*ny*nz) return;
  double x=(i%nx+ox)*h,y=(i/nx%ny+oy)*h,z=(i/(nx*ny)+oz)*h;
  velocity[i]=value(x,y,z); diagnostics[i]=Diagnostics(0.);
  diagnostics[i][9]=q_value(x,y,z);
}
__global__ void verify_source(const viskores::Vec3f* velocity,const Diagnostics* diagnostics,
    int nx,int ny,int nz,int ox,int oy,int oz,double h,int* bad) {
  int i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=nx*ny*nz) return;
  double x=(i%nx+ox)*h,y=(i/nx%ny+oy)*h,z=(i/(nx*ny)+oz)*h;
  const auto v=value(x,y,z);
  for(int d=0;d<3;++d) if(velocity[i][d]!=v[d]) atomicAdd(bad,1);
  for(int d=0;d<14;++d) if(diagnostics[i][d]!=(d==9?q_value(x,y,z):0.)) atomicAdd(bad,1);
}
struct Allocations {
  viskores::Vec3f* velocity=nullptr;
  viskores::Vec3f* coordinates=nullptr;
  Diagnostics* diagnostics=nullptr;
  explicit Allocations(int n,bool curve=false) {
    if(cudaMalloc(&velocity,n*sizeof(*velocity))!=cudaSuccess ||
       cudaMalloc(&diagnostics,n*sizeof(*diagnostics))!=cudaSuccess)
      throw std::runtime_error("geometry probe allocation failed");
    if(curve && cudaMalloc(&coordinates,n*sizeof(*coordinates))!=cudaSuccess)
      throw std::runtime_error("curve geometry probe allocation failed");
  }
  ~Allocations() {if(velocity) cudaFree(velocity); if(diagnostics) cudaFree(diagnostics); if(coordinates) cudaFree(coordinates);}
};

// This independent probe oracle interpolates only final product coordinates.
__host__ __device__ viskores::Vec3f interpolated(const viskores::Vec3f& p,double h,bool q,double& scalar) {
  int base[3]; double fraction[3];
  for(int d=0;d<3;++d) {
    base[d]=std::max(0,std::min(31,int(std::floor(p[d]/h))));
    fraction[d]=p[d]/h-base[d];
  }
  viskores::Vec3f v(0.); scalar=0.;
  for(int z=0;z<2;++z) for(int y=0;y<2;++y) for(int x=0;x<2;++x) {
    double w=(x?fraction[0]:1.-fraction[0])*(y?fraction[1]:1.-fraction[1])*
      (z?fraction[2]:1.-fraction[2]);
    double px=(base[0]+x)*h,py=(base[1]+y)*h,pz=(base[2]+z)*h;
    v+=w*value(px,py,pz);
    if(q) scalar+=w*q_value(px,py,pz);
  }
  return v;
}

__host__ __device__ viskores::Vec3f interpolated_geometry(const viskores::Vec3f& p,double h) {
  int base[3];double fraction[3];
  for(int d=0;d<3;++d) {
    base[d]=std::max(0,std::min(31,int(std::floor(p[d]/h))));
    fraction[d]=p[d]/h-base[d];
  }
  viskores::Vec3f xyz(0.);
  for(int z=0;z<2;++z) for(int y=0;y<2;++y) for(int x=0;x<2;++x) {
    const double weight=(x?fraction[0]:1.-fraction[0])*(y?fraction[1]:1.-fraction[1])*
      (z?fraction[2]:1.-fraction[2]);
    xyz+=weight*mapped_point((base[0]+x)*h,(base[1]+y)*h,(base[2]+z)*h);
  }
  return xyz;
}

struct Measures { double error=0.,area=0.; long long cells=0,points=0; };
struct SurfaceAudit {double error=0.,display_error=0.;};
__global__ void corrupt_surface(viskores::Vec3f* coordinates,viskores::Id* connectivity,bool nonfinite) {
  if(nonfinite) coordinates[0][0]=CUDART_INF;
  else connectivity[0]=-1;
}
__device__ void maximum_error(double* result,double error) {
  if(!isfinite(error)) error=CUDART_INF;
  atomicMax(reinterpret_cast<unsigned long long*>(result),__double_as_longlong(error));
}
__global__ void inspect_surface(astr_insitu::DeviceGeometryView view,double h,double iso,SurfaceAudit* result,
    const viskores::Vec3f* computational) {
  const viskores::Id i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i>=view.points) return;
  double q=0.;
  const auto sample=computational?computational[i]:view.coordinates[i];
  const auto expected=interpolated(sample,h,true,q);
  const auto expected_xyz=computational?interpolated_geometry(sample,h):sample;
  double error=fmax(fabs(q-iso),fabs(view.q[i]-iso));
  double display_error=0.;
  for(int d=0;d<3;++d) {
    error=fmax(error,fabs(view.velocity[i][d]-expected[d]));
    error=fmax(error,fabs(view.coordinates[i][d]-expected_xyz[d]));
    display_error=fmax(display_error,fabs(double(view.display_coordinates[i][d])-
      double(static_cast<float>(view.coordinates[i][d]))));
  }
  error=fmax(error,fabs(view.u[i]-view.velocity[i][0]));
  const auto v=view.velocity[i];
  display_error=fmax(display_error,fabs(double(view.display_speed[i])-
    double(static_cast<float>(sqrt(viskores::Dot(v,v))))));
  maximum_error(&result->error,error);
  maximum_error(&result->display_error,display_error);
}
__global__ void inspect_display_indices(astr_insitu::DeviceGeometryView view,SurfaceAudit* result) {
  const viskores::Id i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<3*view.cells && view.display_connectivity[i]!=static_cast<viskores::UInt32>(view.connectivity[i]))
    maximum_error(&result->display_error,1.);
}
__global__ void compare_display_views(astr_insitu::DeviceGeometryView a,astr_insitu::DeviceGeometryView b,
    const astr_insitu::DisplayColor* first,const astr_insitu::DisplayColor* second,int* bad) {
  const viskores::Id i=blockIdx.x*blockDim.x+threadIdx.x;
  if(i<a.points) {
    for(int d=0;d<3;++d)
      if(__float_as_uint(a.display_coordinates[i][d])!=__float_as_uint(b.display_coordinates[i][d])) atomicAdd(bad,1);
    for(int d=0;d<4;++d) if(first[i][d]!=second[i][d]) atomicAdd(bad,1);
  }
  if(i<3*a.cells && a.display_connectivity[i]!=b.display_connectivity[i]) atomicAdd(bad,1);
}
SurfaceAudit inspect_device_view(const astr_insitu::DeviceGeometryView& view,double h,double iso,
    const viskores::Vec3f* computational=nullptr) {
  SurfaceAudit result,*device=nullptr;
  if(!view.points) return result;
  if(cudaMalloc(&device,sizeof(result))!=cudaSuccess || cudaMemset(device,0,sizeof(result))!=cudaSuccess)
    throw std::runtime_error("Device view audit allocation failed");
  inspect_surface<<<(view.points+255)/256,256>>>(view,h,iso,device,computational);
  astr_insitu::synchronize_device_stage("inspect_surface");
  inspect_display_indices<<<(3*view.cells+255)/256,256>>>(view,device);
  astr_insitu::synchronize_device_stage("inspect_display_indices");
  const auto status=cudaMemcpy(&result,device,sizeof(result),cudaMemcpyDeviceToHost);
  cudaFree(device);
  if(status!=cudaSuccess) throw std::runtime_error("Device view audit reduction readback failed");
  return result;
}
#ifdef ASTR_INSITU_VTK_ORACLE
void roundtrip(const viskores::cont::DataSet& data,bool surface,const std::string& path) {
  vtkNew<vtkPolyData> mesh;
  vtkNew<vtkPoints> points;points->SetDataTypeToDouble();
  vtkNew<vtkDoubleArray> velocity,u;
  velocity->SetName("velocity");velocity->SetNumberOfComponents(3);
  u->SetName("u");
  vtkNew<vtkCellArray> polygons;
  if(data.GetNumberOfCoordinateSystems() && data.GetCoordinateSystem().GetNumberOfPoints()) {
    viskores::cont::ArrayHandle<viskores::Vec3f> coords;
    viskores::cont::ArrayCopy(data.GetCoordinateSystem().GetData(),coords);
    const auto p=coords.ReadPortal();
    const auto v=data.GetPointField("velocity").GetData().AsArrayHandle<decltype(coords)>().ReadPortal();
    const auto color=data.GetPointField("u").GetData().AsArrayHandle<viskores::cont::ArrayHandle<double>>().ReadPortal();
    for(viskores::Id i=0;i<coords.GetNumberOfValues();++i) {
      const auto xyz=p.Get(i),vector=v.Get(i);
      const double x[3]={xyz[0],xyz[1],xyz[2]},y[3]={vector[0],vector[1],vector[2]};
      points->InsertNextPoint(x);velocity->InsertNextTuple(y);u->InsertNextValue(color.Get(i));
    }
    if(surface) {
      const auto cells=data.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
      const auto indices=cells.GetConnectivityArray(viskores::TopologyElementTagCell{},viskores::TopologyElementTagPoint{}).ReadPortal();
      for(viskores::Id i=0;i<cells.GetNumberOfCells();++i) {
        const vtkIdType ids[3]={indices.Get(3*i),indices.Get(3*i+1),indices.Get(3*i+2)};
        polygons->InsertNextCell(3,ids);
      }
      vtkNew<vtkDoubleArray> q;q->SetName("Q_rs");
      auto values=data.GetPointField("Q_rs").GetData().AsArrayHandle<viskores::cont::ArrayHandle<double>>().ReadPortal();
      for(viskores::Id i=0;i<coords.GetNumberOfValues();++i) q->InsertNextValue(values.Get(i));
      mesh->GetPointData()->AddArray(q);
    } else {
      const auto dimensions=data.GetCellSet().AsCellSet<viskores::cont::CellSetStructured<2>>().GetPointDimensions();
      for(viskores::Id j=0;j<dimensions[1]-1;++j) for(viskores::Id i=0;i<dimensions[0]-1;++i) {
        const vtkIdType a=j*dimensions[0]+i,ids[4]={a,a+1,a+dimensions[0]+1,a+dimensions[0]};
        polygons->InsertNextCell(4,ids);
      }
    }
  }
  mesh->SetPoints(points);mesh->SetPolys(polygons);
  mesh->GetPointData()->AddArray(velocity);mesh->GetPointData()->AddArray(u);
  vtkNew<vtkXMLPolyDataWriter> writer;writer->SetFileName(path.c_str());writer->SetInputData(mesh);
  if(!writer->Write() || writer->GetErrorCode()) throw std::runtime_error("Final geometry writer failed");
  vtkNew<vtkXMLPolyDataReader> reader;reader->SetFileName(path.c_str());reader->Update();
  const auto restored=reader->GetOutput();
  if(reader->GetErrorCode() || restored->GetNumberOfPoints()!=mesh->GetNumberOfPoints() ||
     restored->GetNumberOfCells()!=mesh->GetNumberOfCells()) throw std::runtime_error("VTK geometry sizes differ");
  for(vtkIdType i=0;i<mesh->GetNumberOfPoints();++i) {
    double a[3],b[3];mesh->GetPoint(i,a);restored->GetPoint(i,b);
    for(int d=0;d<3;++d) if(a[d]!=b[d]) throw std::runtime_error("VTK coordinate roundtrip differs");
    for(const char* name:{"u","velocity","Q_rs"}) {
      auto before=mesh->GetPointData()->GetArray(name);
      if(!before) continue;
      auto after=restored->GetPointData()->GetArray(name);
      if(!after || after->GetNumberOfComponents()!=before->GetNumberOfComponents()) throw std::runtime_error("VTK field missing");
      for(int d=0;d<before->GetNumberOfComponents();++d)
        if(before->GetComponent(i,d)!=after->GetComponent(i,d)) throw std::runtime_error("VTK field roundtrip differs");
    }
  }
  for(vtkIdType i=0;i<mesh->GetNumberOfCells();++i) {
    auto a=mesh->GetCell(i),b=restored->GetCell(i);
    if(a->GetNumberOfPoints()!=b->GetNumberOfPoints()) throw std::runtime_error("VTK cell arity differs");
    for(vtkIdType j=0;j<a->GetNumberOfPoints();++j)
      if(a->GetPointId(j)!=b->GetPointId(j)) throw std::runtime_error("VTK cell connectivity differs");
  }
}
#endif

Measures inspect(const viskores::cont::DataSet& data,bool surface,double iso,bool curve=false) {
  Measures m;
  if(!data.GetNumberOfCoordinateSystems()) return m;
  m.points=data.GetCoordinateSystem().GetNumberOfPoints();
  m.cells=data.GetCellSet().GetNumberOfCells();
  if(!m.points) {if(m.cells) throw std::runtime_error("empty geometry has cells"); return m;}
  viskores::cont::ArrayHandle<viskores::Vec3f> coords;
  if(surface) coords=data.GetCoordinateSystem().GetData().AsArrayHandle<decltype(coords)>();
  else viskores::cont::ArrayCopy(data.GetCoordinateSystem().GetData(),coords);
  auto vectors=data.GetPointField("velocity").GetData().AsArrayHandle<viskores::cont::ArrayHandle<viskores::Vec3f>>();
  auto u=data.GetPointField("u").GetData().AsArrayHandle<viskores::cont::ArrayHandle<double>>();
  if(surface) {astr_insitu::require_device_only(coords);}
  astr_insitu::require_device_only(vectors); astr_insitu::require_device_only(u);
  const auto p=coords.ReadPortal(); const auto v=vectors.ReadPortal(); const auto color=u.ReadPortal();
  viskores::cont::ArrayHandle<viskores::Vec3f> computational;
  if(curve) computational=data.GetPointField("_astr_computational_xyz").GetData().AsArrayHandle<decltype(computational)>();
  else computational=coords;
  const auto sample=computational.ReadPortal();
  const double h=2.*std::acos(-1.)/32.;
  for(viskores::Id i=0;i<m.points;++i) {
    double q=0.; const auto expected=interpolated(sample.Get(i),h,surface,q);
    const auto expected_xyz=curve?interpolated_geometry(sample.Get(i),h):p.Get(i);
    for(int d=0;d<3;++d) {
      if(!std::isfinite(p.Get(i)[d]) || !std::isfinite(v.Get(i)[d])) throw std::runtime_error("nonfinite product");
      m.error=std::max(m.error,std::abs(v.Get(i)[d]-expected[d]));
      m.error=std::max(m.error,std::abs(p.Get(i)[d]-expected_xyz[d]));
    }
    m.error=std::max(m.error,std::abs(color.Get(i)-v.Get(i)[0]));
    m.error=std::max(m.error,surface?std::abs(q-iso):std::abs(p.Get(i)[2]-4*h));
  }
  if(surface) {
    auto q=data.GetPointField("Q_rs").GetData().AsArrayHandle<viskores::cont::ArrayHandle<double>>().ReadPortal();
    for(viskores::Id i=0;i<m.points;++i) m.error=std::max(m.error,std::abs(q.Get(i)-iso));
    const auto cells=data.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
    auto connectivity=cells.GetConnectivityArray(viskores::TopologyElementTagCell{},viskores::TopologyElementTagPoint{}).ReadPortal();
    for(viskores::Id c=0;c<m.cells;++c) {
      if(cells.GetNumberOfPointsInCell(c)!=3) throw std::runtime_error("nontriangular contour");
      const auto a=p.Get(connectivity.Get(3*c+1))-p.Get(connectivity.Get(3*c));
      const auto b=p.Get(connectivity.Get(3*c+2))-p.Get(connectivity.Get(3*c));
      const viskores::Vec3f cross(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]);
      m.area+=.5*std::sqrt(viskores::Dot(cross,cross));
    }
  } else m.area=m.cells*h*h;
  return m;
}

int run(int argc,char** argv,int rank,int ranks) {
  if(ranks!=1 && ranks!=2) throw std::runtime_error("NP=1/2 only");
  int axis=argc>1?std::atoi(argv[1]):0;
  const std::string selected=argc>2?argv[2]:"surface";
  const bool curve=selected=="curve" || selected=="curve-empty" || selected=="curve-nodal";
  bool empty=selected=="empty" || selected=="curve-empty";
  const std::string mode=argc>3?argv[3]:"";
  const bool device_view=mode.rfind("device-view",0)==0;
  if(device_view && mode!="device-view" && mode!="device-view-nonfinite" && mode!="device-view-bad-index" &&
      mode!="device-view-image-only")
    throw std::invalid_argument("Unknown device-view probe mode");
  if(axis<0 || axis>2) throw std::runtime_error("invalid axis");
  int devices=0;
  if(cudaGetDeviceCount(&devices)!=cudaSuccess || devices<ranks || cudaSetDevice(rank)!=cudaSuccess)
    throw std::runtime_error("one GPU per rank required");
  viskores::cont::Initialize(argc,argv);
  if(selected=="surface-cleanup") {
    using Vector=astr_insitu::NativeVector;
    std::vector<std::shared_ptr<void>> storage;
    const std::vector<Vector> points={Vector(0.,0.,0.),Vector(1.,0.,0.),Vector(0.,1.,0.),Vector(0.,0.,0.)};
    const auto make=[&](const std::vector<Vector>& xyz,const std::vector<viskores::Id>& ids) {
      viskores::cont::DataSet data;
      Vector* coordinates_pointer=nullptr;viskores::Id* indices_pointer=nullptr;
      if(cudaMalloc(&coordinates_pointer,xyz.size()*sizeof(Vector))!=cudaSuccess ||
         cudaMalloc(&indices_pointer,ids.size()*sizeof(viskores::Id))!=cudaSuccess)
        throw std::runtime_error("Surface cleanup test allocation failed");
      storage.emplace_back(coordinates_pointer,[](void* p){cudaFree(p);});
      storage.emplace_back(indices_pointer,[](void* p){cudaFree(p);});
      if(cudaMemcpy(coordinates_pointer,xyz.data(),xyz.size()*sizeof(Vector),cudaMemcpyHostToDevice)!=cudaSuccess ||
         cudaMemcpy(indices_pointer,ids.data(),ids.size()*sizeof(viskores::Id),cudaMemcpyHostToDevice)!=cudaSuccess)
        throw std::runtime_error("Surface cleanup test upload failed");
      auto coordinates=astr_insitu::borrow_cuda_array(coordinates_pointer,xyz.size());
      auto indices=astr_insitu::borrow_cuda_array(indices_pointer,ids.size());
      viskores::cont::CellSetSingleType<> cells;
      cells.Fill(xyz.size(),viskores::CELL_SHAPE_TRIANGLE,3,indices);
      data.SetCellSet(cells);
      data.AddCoordinateSystem(viskores::cont::CoordinateSystem("coords",coordinates));
      return data;
    };
    auto mixed=make(points,{0,1,2,0,3,1});
    astr_insitu::remove_zero_area_surface_cells(mixed);
    if(mixed.GetCellSet().GetNumberOfCells()!=1) throw std::runtime_error("Positive-area triangle was not preserved");
    const auto cells=mixed.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
    const auto ids=cells.GetConnectivityArray(viskores::TopologyElementTagCell{},viskores::TopologyElementTagPoint{}).ReadPortal();
    for(int i=0;i<3;++i) if(ids.Get(i)!=i) throw std::runtime_error("Positive triangle winding/indices changed");
    auto empty=make(points,{0,3,1});
    astr_insitu::remove_zero_area_surface_cells(empty);
    if(empty.GetNumberOfCoordinateSystems()!=0) throw std::runtime_error("All-degenerate surface is not empty");
    auto bad_points=points;bad_points[1][0]=std::numeric_limits<double>::quiet_NaN();
    auto bad=make(bad_points,{0,1,2});bool rejected=false;
    try {astr_insitu::remove_zero_area_surface_cells(bad);} catch(const std::runtime_error& e) {
      rejected=std::string(e.what())=="Physical contour has nonfinite triangles";
    }
    if(!rejected) throw std::runtime_error("Nonfinite surface was not rejected");
    std::printf("SURFACE_CLEANUP_PASS positive=1 empty=1 nonfinite_rejected=1 tolerance=0\n");
    return 0;
  }
  viskores::Id3 dims(33,33,33),offset(0,0,0);
  dims[axis]=32/ranks+1; offset[axis]=rank*32/ranks;
  int nodes=dims[0]*dims[1]*dims[2];
  Allocations a(nodes,curve);
  // Keep the nodal-threshold case as an explicit degeneracy rejection. The
  // positive CURVE fixture uses a nonnodal threshold; runtime Q stays at 0.25.
  double h=2.*std::acos(-1.)/32.,iso=empty?10.:(curve && selected!="curve-nodal"?.251:.25);
  generate<<<(nodes+255)/256,256>>>(a.velocity,a.diagnostics,dims[0],dims[1],dims[2],offset[0],offset[1],offset[2],h);
  if(cudaDeviceSynchronize()!=cudaSuccess) throw std::runtime_error("field generation failed");
  if(curve) {
    generate_coordinates<<<(nodes+255)/256,256>>>(a.coordinates,dims[0],dims[1],dims[2],offset[0],offset[1],offset[2],h);
    astr_insitu::synchronize_device_stage("generate_coordinates");
  }
  astr_insitu::DeviceGeometryAudit audit;
  nvtxRangePushA("ASTR_IS8_DEVICE_GEOMETRY_EXTRACTION");
  auto products=astr_insitu::extract_tgv_geometry(a.velocity,a.diagnostics,dims,offset,!device_view && !curve,true,iso,&audit,32,a.coordinates);
  nvtxRangePop();
  std::printf("IS8_GEOMETRY_INPUT rank=%d q=0x%llx u=0x%llx scalar_bytes=%llu velocity=0x%llx velocity_bytes=%llu diagnostics=0x%llx diagnostics_bytes=%llu\n",
    rank,static_cast<unsigned long long>(audit.q),static_cast<unsigned long long>(audit.u),
    static_cast<unsigned long long>(audit.scalar_bytes),reinterpret_cast<unsigned long long>(a.velocity),
    static_cast<unsigned long long>(nodes)*sizeof(*a.velocity),reinterpret_cast<unsigned long long>(a.diagnostics),
    static_cast<unsigned long long>(nodes)*sizeof(*a.diagnostics));
  Measures slice,surface;
  double display_error=0.;
  if(device_view) {
    nvtxRangePushA("ASTR_IS8_DEVICE_SURFACE_VIEW");
    if(mode=="device-view-nonfinite" || mode=="device-view-bad-index") {
      auto coordinates=products.surface.GetCoordinateSystem().GetData().AsArrayHandle<
        viskores::cont::ArrayHandle<viskores::Vec3f>>();
      auto cells=products.surface.GetCellSet().AsCellSet<viskores::cont::CellSetSingleType<>>();
      auto indices=cells.GetConnectivityArray(viskores::TopologyElementTagCell{},viskores::TopologyElementTagPoint{});
      viskores::cont::Token token;
      auto p=static_cast<viskores::Vec3f*>(coordinates.GetBuffers()[0].WritePointerDevice(
        viskores::cont::DeviceAdapterTagCuda{},token));
      auto c=static_cast<viskores::Id*>(indices.GetBuffers()[0].WritePointerDevice(
        viskores::cont::DeviceAdapterTagCuda{},token));
      corrupt_surface<<<1,1>>>(p,c,mode=="device-view-nonfinite");
      astr_insitu::synchronize_device_stage("corrupt_surface");
    }
    astr_insitu::DeviceGeometryOwner owner(products.surface,12,.012);
    const auto& view=owner.get();
    viskores::cont::Token token;
    const viskores::Vec3f* computational=nullptr;
    if(curve && view.points) {
      const auto field=products.surface.GetPointField("_astr_computational_xyz").GetData().AsArrayHandle<
        viskores::cont::ArrayHandle<viskores::Vec3f>>();
      computational=static_cast<const viskores::Vec3f*>(field.GetBuffers()[0].ReadPointerDevice(
        viskores::cont::DeviceAdapterTagCuda{},token));
    }
    const auto measured=inspect_device_view(view,h,iso,computational);
    surface.error=measured.error;surface.points=view.points;surface.cells=view.cells;
    display_error=measured.display_error;
    std::printf("IS8_DEVICE_SURFACE_VIEW rank=%d device=%d step=%d time=%.17g points=%lld triangles=%lld "
      "geometry_host_bytes=0 metadata_audit_bytes=%zu bounds_bytes=%zu fp64=1 display_fp32=1\n",
      rank,view.device,view.step,view.time,static_cast<long long>(view.points),
      static_cast<long long>(view.cells),view.points?sizeof(SurfaceAudit):0,sizeof(view.bounds)+sizeof(view.speed_range));
    if(mode=="device-view-image-only") {
      auto thin=astr_insitu::extract_tgv_geometry(a.velocity,a.diagnostics,dims,offset,false,true,iso,nullptr,32,
        a.coordinates,viskores::Id3(32),14,true);
      if(thin.surface.HasPointField("u") || (curve && thin.surface.HasPointField("_astr_computational_xyz")))
        throw std::runtime_error("Image-only surface retained duplicate diagnostic fields");
      astr_insitu::DeviceGeometryOwner image_owner(thin.surface,12,.012,3,nullptr,true);
      std::vector<double> palette(4096*3);
      for(int i=0;i<4096;++i) for(int d=0;d<3;++d) palette[3*i+d]=double(i)/4095.;
      const auto first=owner.color_display(palette),second=image_owner.color_display(palette);
      if(image_owner.get().points!=view.points || image_owner.get().cells!=view.cells)
        throw std::runtime_error("Image-only surface topology changed");
      for(int d=0;d<6;++d) if(image_owner.get().bounds[d]!=view.bounds[d])
        throw std::runtime_error("Image-only surface bounds changed");
      thin={};
      image_owner.retain_display_only();
      const auto& display=image_owner.get();
      if(display.coordinates || display.velocity || display.q || display.u || display.scalar || display.connectivity ||
          display.display_speed) throw std::runtime_error("Image-only owner still retains quantitative fields");
      int* mismatch=nullptr;int errors=0;
      if(cudaMalloc(&mismatch,sizeof(int))!=cudaSuccess || cudaMemset(mismatch,0,sizeof(int))!=cudaSuccess)
        throw std::runtime_error("Image-only display comparison allocation failed");
      const auto count=std::max(view.points,3*view.cells);
      if(count) compare_display_views<<<(count+255)/256,256>>>(view,display,first,second,mismatch);
      astr_insitu::synchronize_device_stage("CompareImageOnlyDisplay");
      if(cudaMemcpy(&errors,mismatch,sizeof(int),cudaMemcpyDeviceToHost)!=cudaSuccess)
        throw std::runtime_error("Image-only comparison scalar download failed");
      cudaFree(mismatch);
      if(errors) throw std::runtime_error("Image-only display differs from full fields");
      std::printf("IM4_IMAGE_ONLY rank=%d exact=1 geometry_host_bytes=0 display_payload_bytes=%llu\n",rank,
        static_cast<unsigned long long>(view.points)*16+static_cast<unsigned long long>(view.cells)*12);
    }
    nvtxRangePop();
  } else {
    nvtxRangePushA("ASTR_IS8_COMPACT_GEOMETRY_READ");
    if(!curve) slice=inspect(products.slice,false,iso);
    surface=inspect(products.surface,true,iso,curve);
    if(argc>3) {
#ifdef ASTR_INSITU_VTK_ORACLE
      const std::string prefix=argv[3];
      if(!curve) roundtrip(products.slice,false,prefix+".rank"+std::to_string(rank)+".slice.vtp");
      roundtrip(products.surface,true,prefix+".rank"+std::to_string(rank)+".surface.vtp");
      std::printf("IS8_GEOMETRY_ROUNDTRIP rank=%d exact=1\n",rank);
#else
      throw std::invalid_argument("VTK roundtrip requires the VTK test oracle");
#endif
    }
    nvtxRangePop();
  }
  double global_display_error=0.;
  MPI_Allreduce(&display_error,&global_display_error,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
  double local[3]={std::max(slice.error,surface.error),slice.area,surface.area},global[3];
  MPI_Allreduce(local,global,1,MPI_DOUBLE,MPI_MAX,MPI_COMM_WORLD);
  MPI_Allreduce(local+1,global+1,2,MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
  long long counts[4]={slice.cells,surface.cells,slice.points,surface.points},totals[4];
  MPI_Allreduce(counts,totals,4,MPI_LONG_LONG,MPI_SUM,MPI_COMM_WORLD);
  int *bad=nullptr,source_errors=-1;
  if(cudaMalloc(&bad,sizeof(int))!=cudaSuccess || cudaMemset(bad,0,sizeof(int))!=cudaSuccess)
    throw std::runtime_error("source check allocation failed");
  verify_source<<<(nodes+255)/256,256>>>(a.velocity,a.diagnostics,dims[0],dims[1],dims[2],offset[0],offset[1],offset[2],h,bad);
  if(cudaDeviceSynchronize()!=cudaSuccess || cudaMemcpy(&source_errors,bad,sizeof(int),cudaMemcpyDeviceToHost)!=cudaSuccess)
    throw std::runtime_error("source check failed");
  cudaFree(bad);
  int source_total=0; MPI_Allreduce(&source_errors,&source_total,1,MPI_INT,MPI_SUM,MPI_COMM_WORLD);
  if(!rank) std::printf("IS8 CUDA geometry axis=%d NP=%d empty=%d curve=%d max_error=%.17g slice_area=%.17g surface_area=%.17g slice_cells=%lld surface_cells=%lld slice_points=%lld surface_points=%lld input_host_mirror=0\n",
    axis,ranks,empty,curve,global[0],global[1],global[2],totals[0],totals[1],totals[2],totals[3]);
  if(!rank) std::printf("source_errors=%d\n",source_total);
  if(device_view) {
    if(!rank) std::printf("display_error=%.17g\n",global_display_error);
    return source_total==0 && std::isfinite(global[0]) && global[0]<=2e-10 &&
      global_display_error==0. && (empty?totals[1]==0:totals[1]>0)?0:2;
  }
  if(curve) return source_total==0 && std::isfinite(global[0]) && global[0]<=2e-10 &&
    totals[0]==0 && (empty?totals[1]==0:totals[1]>0) ? 0:2;
  return source_total==0 && std::isfinite(global[0]) && global[0]<=2e-10 && totals[0]==1024 &&
    std::abs(global[1]-4*std::acos(-1.)*std::acos(-1.))<=2e-10 &&
    (empty?totals[1]==0:totals[1]>0) ? 0:2;
}
int main(int argc,char** argv) {
  MPI_Init(&argc,&argv); int rank=0,ranks=0;
  MPI_Comm_rank(MPI_COMM_WORLD,&rank); MPI_Comm_size(MPI_COMM_WORLD,&ranks);
  int status=0;
  try {status=run(argc,argv,rank,ranks);} catch(const std::exception& e) {
    std::fprintf(stderr,"rank %d geometry failure: %s\n",rank,e.what()); MPI_Abort(MPI_COMM_WORLD,3);
  }
  MPI_Finalize(); return status;
}
