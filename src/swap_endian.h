#ifndef SWAP_ENDIAN
#define SWAP_ENDIAN

#include <algorithm>
#include <cstring>

// reverse the bytes of any fixed size value
template <typename T>
inline T swap_endian(T t) {
  unsigned char bytes[sizeof(T)];
  std::memcpy(bytes, &t, sizeof(T));
  std::reverse(bytes, bytes + sizeof(T));
  std::memcpy(&t, bytes, sizeof(T));
  return t;
}

#endif
