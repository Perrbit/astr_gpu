#include "insitu_dcu_device_map.h"

#include <cuda_runtime_api.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits.h>
#include <stdexcept>
#include <vector>

namespace astr_insitu {
namespace {
template<class Procedure> Procedure egl_procedure(const char* name)
{
  auto procedure=reinterpret_cast<Procedure>(eglGetProcAddress(name));
  if(!procedure) throw std::runtime_error(std::string("Missing EGL procedure: ")+name);
  return procedure;
}

std::string current_dcu_pci()
{
  int device=-1;
  char pci[32]={};
  if(cudaGetDevice(&device)!=cudaSuccess || cudaDeviceGetPCIBusId(pci,sizeof(pci),device)!=cudaSuccess || !*pci)
    throw std::runtime_error("Cannot identify the current DCU by PCI address");
  return pci;
}

std::string pci_for_render_node(const char* node)
{
  if(!node) return {};
  const auto base=std::strrchr(node,'/');
  if(!base || std::strncmp(base+1,"renderD",7)!=0) return {};
  const auto path=std::string("/sys/class/drm/")+(base+1)+"/device";
  char resolved[PATH_MAX];
  if(!realpath(path.c_str(),resolved)) return {};
  return std::strrchr(resolved,'/')+1;
}
}

DcuEglDevice map_dcu_egl_device()
{
  const auto pci=current_dcu_pci();
  const auto query=egl_procedure<PFNEGLQUERYDEVICESEXTPROC>("eglQueryDevicesEXT");
  const auto describe=egl_procedure<PFNEGLQUERYDEVICESTRINGEXTPROC>("eglQueryDeviceStringEXT");
  EGLint count=0;
  if(!query(0,nullptr,&count) || count<=0) throw std::runtime_error("No enumerated EGL devices");
  std::vector<EGLDeviceEXT> devices(count);
  EGLint found=0;
  if(!query(count,devices.data(),&found)) throw std::runtime_error("Cannot enumerate EGL devices");
  EGLint selected=-1;
  for(EGLint i=0;i<found;++i) {
    const auto node=describe(devices[i],EGL_DRM_RENDER_NODE_FILE_EXT);
    if(pci_for_render_node(node)!=pci) continue;
    if(selected>=0) throw std::runtime_error("Multiple EGL devices have the current DCU PCI address");
    selected=i;
  }
  if(selected<0) throw std::runtime_error("No EGL render node matches current DCU PCI address "+pci);
  return {selected,devices[selected],pci};
}

std::string current_dcu_render_node()
{
  const auto display=eglGetCurrentDisplay();
  if(display==EGL_NO_DISPLAY || eglGetCurrentContext()==EGL_NO_CONTEXT)
    throw std::runtime_error("DCU graphics interop requires a current EGL context");
  const auto attribute=egl_procedure<PFNEGLQUERYDISPLAYATTRIBEXTPROC>("eglQueryDisplayAttribEXT");
  const auto describe=egl_procedure<PFNEGLQUERYDEVICESTRINGEXTPROC>("eglQueryDeviceStringEXT");
  EGLAttrib binding=0;
  if(!attribute(display,EGL_DEVICE_EXT,&binding) || !binding)
    throw std::runtime_error("Cannot identify the current EGL display device");
  const auto node=describe(reinterpret_cast<EGLDeviceEXT>(binding),EGL_DRM_RENDER_NODE_FILE_EXT);
  const auto pci=current_dcu_pci();
  if(pci_for_render_node(node)!=pci)
    throw std::runtime_error("Current EGL render node does not match the solver DCU PCI address "+pci);
  return node;
}
}

extern "C" int astr_insitu_dcu_validate_egl_binding(const char* pci,char* message,int size)
try {
  if(astr_insitu::current_dcu_pci()!=pci)
    throw std::runtime_error("Current solver device changed after EGL PCI selection");
  astr_insitu::current_dcu_render_node();
  return 0;
} catch(const std::exception& error) {
  std::snprintf(message,size,"%s",error.what());
  return 1;
}
