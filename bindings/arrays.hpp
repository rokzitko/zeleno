// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <nanobind/ndarray.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/vector.h>
#include <memory>

namespace nb = nanobind;

// NumPy scalars can convert to double by dropping the imaginary part with
// a warning. Inspect both components first, also for Python lists of complex.
struct Grid : std::vector<double> {};
namespace nanobind::detail {
template<> struct type_caster<Grid> : list_caster<Grid,double> {
  bool from_python(handle src, uint32_t flags, cleanup_list *cleanup) noexcept {
    make_caster<std::vector<std::complex<double>>> samples;
    if (!samples.from_python(src,flags,cleanup)) return false;
    value.clear();
    value.reserve(samples.value.size());
    for (auto v : samples.value) {
      if (v.imag() != 0.) return false;
      value.push_back(v.real());
    }
    return true;
  }
};
} // namespace nanobind::detail

// Transfer new numerical results to NumPy without a list of boxed scalars.
template<class T>
auto array_result(std::vector<T> data) {
  nb::gil_scoped_acquire acquire;
  using Storage = std::vector<T>;
  auto storage = std::make_unique<Storage>(std::move(data));
  if (storage->empty()) storage->reserve(1);
  nb::capsule owner(storage.get(), [](void *p) noexcept { delete static_cast<Storage *>(p); });
  auto *buffer = storage.release();
  return nb::ndarray<nb::numpy,T,nb::ndim<1>,nb::c_contig>(buffer->data(),{buffer->size()},owner);
}
