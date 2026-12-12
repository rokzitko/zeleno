// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <nanobind/ndarray.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/vector.h>
#include <memory>

namespace nb = nanobind;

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
