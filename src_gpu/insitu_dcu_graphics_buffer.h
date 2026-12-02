#ifndef ASTR_INSITU_DCU_GRAPHICS_BUFFER_H
#define ASTR_INSITU_DCU_GRAPHICS_BUFFER_H

#include <cstddef>
#include <memory>

namespace astr_insitu {

class DcuGraphicsBuffer {
public:
  explicit DcuGraphicsBuffer(std::size_t bytes);
  ~DcuGraphicsBuffer();
  DcuGraphicsBuffer(const DcuGraphicsBuffer&) = delete;
  DcuGraphicsBuffer& operator=(const DcuGraphicsBuffer&) = delete;

  void* map_write();
  void unmap_write();
  void upload(const void* source,std::size_t bytes);
  unsigned int name() const;
  std::size_t capacity() const;
  void release();

private:
  struct Storage;
  std::unique_ptr<Storage> storage;
};

}

#endif
