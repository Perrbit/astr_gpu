#ifndef ASTR_INSITU_DCU_DEVICE_MAP_H
#define ASTR_INSITU_DCU_DEVICE_MAP_H

#include <EGL/egl.h>
#include <EGL/eglext.h>
#include <string>

namespace astr_insitu {
struct DcuEglDevice {
  EGLint index;
  EGLDeviceEXT handle;
  std::string pci;
};

DcuEglDevice map_dcu_egl_device();
// Validate the live context before an interop buffer is attached, returning its render node.
std::string current_dcu_render_node();
}

extern "C" int astr_insitu_dcu_validate_egl_binding(const char* pci,char* message,int size);

#endif
