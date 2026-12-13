// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <nanobind/ndarray.h>
#include <nanobind/stl/complex.h>
#include <nanobind/stl/vector.h>
#include <memory>
#include <optional>

namespace nb = nanobind;

// NumPy scalars can convert to double by dropping the imaginary part with
// a warning. Inspect both components first, also for Python lists of complex.
struct Real {
  double value;
  operator double() const { return value; }
};
struct Grid : std::vector<double> {};
namespace nanobind::detail {
template<> struct type_caster<Real> {
  NB_TYPE_CASTER(Real, const_name("float"))
  bool from_python(handle src, uint32_t flags, cleanup_list *cleanup) noexcept {
    make_caster<std::complex<double>> number;
    if (!number.from_python(src,flags,cleanup) || number.value.imag() != 0.) return false;
    value.value = number.value.real();
    return true;
  }
};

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

// Keep the C++ APIs and the binding signatures for non-real arguments.
template<class T> struct CheckedArg { using type = T; };
template<> struct CheckedArg<double> { using type = Real; };
template<> struct CheckedArg<std::optional<double>> { using type = std::optional<Real>; };
template<> struct CheckedArg<std::optional<std::pair<double,double>>> {
  using type = std::optional<std::pair<Real,Real>>;
};

template<class R, class... Args>
auto real_args(R (*f)(Args...)) {
  return [f](typename CheckedArg<Args>::type... args) { return f(args...); };
}

template<class R, class C, class... Args>
auto real_args(R (C::*f)(Args...) const) {
  return [f](const C &self, typename CheckedArg<Args>::type... args) { return (self.*f)(args...); };
}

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
