// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "table.hpp"
#include <iomanip>
#include <map>
#include <optional>

namespace zeleno {

// Exact labels for the conventions of a calculation, not conversion rules.
// The same dictionary can be stored in a SpectrumMetadata record.
class Conventions {
  std::map<std::string,std::string> labels_;
public:
  Conventions() = default;
  explicit Conventions(std::map<std::string,std::string> labels) : labels_(std::move(labels)) {
    for (auto &[key,v] : labels_) {
      detail::require(!v.empty() && v.find_first_of("\r\n") == v.npos,"Expected nonempty one-line labels");
      if (key == "unit" || key == "basis" || key == "nambu" || key == "operators" || key == "broadening") continue;
      if (key == "mu" || key == "temperature" || key == "physical_width" || key == "artificial_width") {
        double x;
        detail::require(detail::numeric_field(v,x) && (key == "mu" || x >= 0),"Invalid energy label");
        std::ostringstream s;
        s.imbue(std::locale::classic());
        s << std::setprecision(std::numeric_limits<double>::max_digits10) << (x == 0 ? 0. : x);
        v = s.str();
      } else if (key == "spin") detail::require(v == "per_spin" || v == "summed","Invalid spin normalization");
      else if (key == "hartree") detail::require(v == "included" || v == "absorbed","Invalid Hartree convention");
      else if (key == "statistics") detail::require(v == "fermion" || v == "boson","Invalid statistics");
      else if (key == "quantity")
        detail::require(v == "complex" || v == "density" || v == "imaginary" || v == "residue" || v == "damping",
                        "Invalid tabulated quantity");
      else if (key == "frequency") detail::require(v == "angular" || v == "cyclic","Invalid frequency convention");
      else throw std::invalid_argument("Unknown convention: "+key);
    }
  }
  const auto &labels() const { return labels_; }
  void require_compatible(const Conventions &other) const {
    for (const auto &[key,v] : labels_)
      if (!other.labels_.contains(key) || other.labels_.at(key) != v)
        throw std::invalid_argument("Incompatible or missing convention: "+key);
    if (other.labels_.size() != labels_.size()) other.require_compatible(*this);
  }
};

namespace detail {
inline void check_conventions(const Conventions &c, Statistics st, std::optional<double> beta = {}) {
  const auto &m = c.labels();
  require(!m.contains("statistics") || m.at("statistics") == (st == Statistics::fermion ? "fermion" : "boson"),
          "Contradictory sample statistics");
  require(!m.contains("quantity") || m.at("quantity") == "complex","Samples must be complex values");
  require(!m.contains("frequency") || m.at("frequency") == "angular","Expected angular frequencies");
  if (beta && m.contains("temperature")) {
    double t;
    require(numeric_field(m.at("temperature"),t) &&
            std::abs(t*(*beta)-1.) <= 8*std::numeric_limits<double>::epsilon(),"Temperature and beta differ");
  }
}
} // namespace detail
} // namespace zeleno
