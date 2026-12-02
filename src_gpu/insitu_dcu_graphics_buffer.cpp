#include "insitu_dcu_graphics_buffer.h"
#include "insitu_dcu_device_map.h"

#define GL_GLEXT_PROTOTYPES
#include <GL/gl.h>
#include <amdgpu.h>
#include <amdgpu_drm.h>
#include <cuda_runtime_api.h>
#include <hsa/hsa_ext_amd.h>
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <fcntl.h>
#include <limits>
#include <stdexcept>
#include <strings.h>
#include <unistd.h>

extern "C" cudaError_t astr_insitu_dcu_copy_to_graphics(void*,const void*,std::size_t);

namespace astr_insitu {
namespace {
void require(bool condition,const char* message)
{
  if(!condition) throw std::runtime_error(message);
}

template<class Procedure> Procedure gl_procedure(const char* name)
{
  const auto procedure=reinterpret_cast<Procedure>(eglGetProcAddress(name));
  if(!procedure) throw std::runtime_error(std::string("Missing GL procedure: ")+name);
  return procedure;
}

struct AgentMatch {
  const std::string& pci;
  hsa_agent_t agent{};
  int count=0;
};

hsa_status_t match_agent(hsa_agent_t agent,void* data)
{
  hsa_device_type_t type;
  auto result=hsa_agent_get_info(agent,HSA_AGENT_INFO_DEVICE,&type);
  if(result!=HSA_STATUS_SUCCESS || type!=HSA_DEVICE_TYPE_GPU) return result;
  std::uint32_t bdf=0,domain=0;
  result=hsa_agent_get_info(agent,static_cast<hsa_agent_info_t>(HSA_AMD_AGENT_INFO_BDFID),&bdf);
  if(result!=HSA_STATUS_SUCCESS) return result;
  result=hsa_agent_get_info(agent,static_cast<hsa_agent_info_t>(HSA_AMD_AGENT_INFO_DOMAIN),&domain);
  if(result!=HSA_STATUS_SUCCESS) return result;
  char pci[32];
  std::snprintf(pci,sizeof(pci),"%04x:%02x:%02x.%x",domain,(bdf>>8)&255,(bdf>>3)&31,bdf&7);
  auto& match=*static_cast<AgentMatch*>(data);
  if(strcasecmp(pci,match.pci.c_str())==0) {match.agent=agent;++match.count;}
  return HSA_STATUS_SUCCESS;
}
}

struct DcuGraphicsBuffer::Storage {
  EGLContext context=EGL_NO_CONTEXT;
  int device=-1,drm_fd=-1,shared_fd=-1;
  bool hsa_started=false;
  amdgpu_device_handle drm=nullptr;
  amdgpu_bo_handle bo=nullptr;
  hsa_agent_t agent{};
  void* mapped=nullptr;
  GLuint buffer=0,memory=0;
  std::size_t bytes=0;
  std::uint64_t allocation_bytes=0;
  decltype(&glGetError) gl_error=gl_procedure<decltype(gl_error)>("glGetError");
  decltype(&glFinish) gl_finish=gl_procedure<decltype(gl_finish)>("glFinish");
  decltype(&glDeleteBuffers) delete_buffers=gl_procedure<decltype(delete_buffers)>("glDeleteBuffers");
  decltype(&glDeleteMemoryObjectsEXT) delete_memory=gl_procedure<decltype(delete_memory)>("glDeleteMemoryObjectsEXT");

  ~Storage() {
    if(!dispose()) std::fputs("ASTR DCU graphics buffer release failed\n",stderr);
  }

  void validate_context() const {
    int current=-1;
    require(eglGetCurrentContext()==context && cudaGetDevice(&current)==cudaSuccess && current==device,
      "DCU graphics buffer must use its owning EGL context and device");
  }

  bool dispose() noexcept {
    bool ok=true;
    if(mapped) {
      ok &= cudaDeviceSynchronize()==cudaSuccess;
      ok &= hsa_amd_interop_unmap_buffer(mapped)==HSA_STATUS_SUCCESS;
      mapped=nullptr;
    }
    if(buffer || memory) {
      if(eglGetCurrentContext()==context) {
        gl_finish();
        if(buffer) delete_buffers(1,&buffer);
        if(memory) delete_memory(1,&memory);
        ok &= gl_error()==GL_NO_ERROR;
      } else ok=false;
      buffer=memory=0;
    }
    if(shared_fd>=0) {ok &= close(shared_fd)==0;shared_fd=-1;}
    if(bo) {ok &= amdgpu_bo_free(bo)==0;bo=nullptr;}
    if(drm) {ok &= amdgpu_device_deinitialize(drm)==0;drm=nullptr;}
    if(drm_fd>=0) {ok &= close(drm_fd)==0;drm_fd=-1;}
    if(hsa_started) {ok &= hsa_shut_down()==HSA_STATUS_SUCCESS;hsa_started=false;}
    return ok;
  }

  void attach() {
    const auto create=gl_procedure<decltype(&glCreateMemoryObjectsEXT)>("glCreateMemoryObjectsEXT");
    const auto import=gl_procedure<decltype(&glImportMemoryFdEXT)>("glImportMemoryFdEXT");
    const auto allocate=gl_procedure<decltype(&glBufferStorageMemEXT)>("glBufferStorageMemEXT");
    const auto generate=gl_procedure<decltype(&glGenBuffers)>("glGenBuffers");
    const auto bind=gl_procedure<decltype(&glBindBuffer)>("glBindBuffer");
    const int imported_fd=fcntl(shared_fd,F_DUPFD_CLOEXEC,0);
    require(imported_fd>=0,"Cannot duplicate DCU graphics DMA-BUF descriptor");
    create(1,&memory);
    import(memory,allocation_bytes,GL_HANDLE_TYPE_OPAQUE_FD_EXT,imported_fd);
    if(gl_error()!=GL_NO_ERROR) {
      close(imported_fd);
      throw std::runtime_error("Cannot import DCU graphics DMA-BUF into OpenGL");
    }
    // OpenGL owns the duplicate; HSA continues using shared_fd.
    generate(1,&buffer);
    bind(GL_ARRAY_BUFFER,buffer);
    allocate(GL_ARRAY_BUFFER,static_cast<GLsizeiptr>(bytes),memory,0);
    require(gl_error()==GL_NO_ERROR,"Cannot bind DCU graphics storage to GL buffer");
  }
};

DcuGraphicsBuffer::DcuGraphicsBuffer(std::size_t bytes): storage(new Storage)
{
  require(bytes && bytes<=static_cast<std::size_t>(std::numeric_limits<GLsizeiptr>::max()),
    "Invalid DCU graphics buffer capacity");
  const auto node=current_dcu_render_node();
  const auto pci=map_dcu_egl_device().pci;
  storage->context=eglGetCurrentContext();
  require(cudaGetDevice(&storage->device)==cudaSuccess,"Cannot determine current DCU ordinal");
  storage->bytes=bytes;
  storage->drm_fd=open(node.c_str(),O_RDWR|O_CLOEXEC);
  require(storage->drm_fd>=0,"Cannot open matching DCU render node");
  std::uint32_t major=0,minor=0;
  require(amdgpu_device_initialize(storage->drm_fd,&major,&minor,&storage->drm)==0,
    "Cannot initialize DCU graphics DRM device");
  require(hsa_init()==HSA_STATUS_SUCCESS,"Cannot initialize HSA graphics mapping");
  storage->hsa_started=true;
  AgentMatch match{pci};
  require(hsa_iterate_agents(match_agent,&match)==HSA_STATUS_SUCCESS && match.count==1,
    "Cannot identify one HSA agent on the current DCU");
  storage->agent=match.agent;
  drm_amdgpu_info_device device_info{};
  require(amdgpu_query_info(storage->drm,AMDGPU_INFO_DEV_INFO,sizeof(device_info),&device_info)==0,
    "Cannot query DCU graphics address alignment");
  const std::size_t alignment=std::max(device_info.gart_page_size,device_info.virtual_address_alignment);
  require(alignment>0,"Invalid DCU graphics address alignment");
  const std::size_t remainder=bytes%alignment;
  const std::size_t padding=remainder?alignment-remainder:0;
  require(padding<=std::numeric_limits<std::size_t>::max()-bytes,"DCU graphics backing size overflow");
  amdgpu_bo_alloc_request request{};
  // Mesa maps the imported BO extent; the logical GL span remains unrounded.
  request.alloc_size=bytes+padding;
  request.phys_alignment=alignment;
  request.preferred_heap=AMDGPU_GEM_DOMAIN_VRAM;
  require(amdgpu_bo_alloc(storage->drm,&request,&storage->bo)==0,"Cannot allocate DCU graphics VRAM");
  amdgpu_bo_info info{};
  require(amdgpu_bo_query_info(storage->bo,&info)==0 && info.alloc_size>=bytes,
    "Cannot determine DCU graphics allocation size");
  storage->allocation_bytes=info.alloc_size;
  std::uint32_t fd=0;
  require(amdgpu_bo_export(storage->bo,amdgpu_bo_handle_type_dma_buf_fd,&fd)==0,
    "Cannot export DCU graphics DMA-BUF");
  storage->shared_fd=static_cast<int>(fd);
}

DcuGraphicsBuffer::~DcuGraphicsBuffer()=default;

void* DcuGraphicsBuffer::map_write()
{
  require(storage && !storage->mapped,"DCU graphics buffer unavailable or already mapped");
  storage->validate_context();
  if(storage->buffer) storage->gl_finish();
  std::size_t mapped_bytes=0;
  require(hsa_amd_interop_map_buffer(1,&storage->agent,storage->shared_fd,0,&mapped_bytes,
    &storage->mapped,nullptr,nullptr)==HSA_STATUS_SUCCESS,"Cannot map DCU graphics storage for device writes");
  require(storage->mapped && mapped_bytes>=storage->bytes,"DCU graphics mapping is smaller than its buffer");
  return storage->mapped;
}

void DcuGraphicsBuffer::unmap_write()
{
  require(storage && storage->mapped,"DCU graphics buffer is not mapped");
  storage->validate_context();
  require(cudaDeviceSynchronize()==cudaSuccess,"DCU writes to graphics storage did not complete");
  require(hsa_amd_interop_unmap_buffer(storage->mapped)==HSA_STATUS_SUCCESS,"Cannot unmap DCU graphics storage");
  storage->mapped=nullptr;
  if(!storage->buffer) storage->attach();
}

void DcuGraphicsBuffer::upload(const void* source,std::size_t bytes)
{
  require(source && bytes && bytes<=capacity(),"Invalid DCU graphics upload extent");
  const auto status=astr_insitu_dcu_copy_to_graphics(map_write(),source,bytes);
  unmap_write();
  require(status==cudaSuccess,"Cannot launch DCU graphics copy kernel");
}

unsigned int DcuGraphicsBuffer::name() const
{
  require(storage && storage->buffer && !storage->mapped,"DCU graphics buffer is not ready for GL");
  return storage->buffer;
}

std::size_t DcuGraphicsBuffer::capacity() const {return storage?storage->bytes:0;}

void DcuGraphicsBuffer::release()
{
  if(!storage) return;
  storage->validate_context();
  const bool released=storage->dispose();
  storage.reset();
  require(released,"Cannot release DCU graphics buffer");
}
}
