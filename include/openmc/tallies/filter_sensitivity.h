#ifndef OPENMC_TALLIES_FILTER_SENSITIVITY_H
#define OPENMC_TALLIES_FILTER_SENSITIVITY_H

#include <cstdint>

#include "openmc/tallies/filter.h"
#include "openmc/span.h"
#include "openmc/vector.h"

namespace openmc {

//==============================================================================
//! Weights scores by the particle's sensitivity operators.
//!
//! The bins are the energy bins of one or more perturbed cross sections (the
//! entries of model::tally_sens). A single score lands in every bin in which the
//! particle, or any of its ancestors, met the perturbed cross section, and the
//! weight in that bin is d ln(p) / d ln(sigma). The tally is therefore the
//! absolute sensitivity dR / d ln(sigma). Divide it by the same tally without
//! this filter to get the relative sensitivity.
//==============================================================================

class SensitivityFilter : public Filter {
public:
  //----------------------------------------------------------------------------
  // Constructors, destructors

  ~SensitivityFilter() = default;

  //----------------------------------------------------------------------------
  // Methods

  std::string type_str() const override { return "sensitivity"; }
  FilterType type() const override { return FilterType::SENSITIVITY; }

  void from_xml(pugi::xml_node node) override;

  void get_all_bins(const Particle& p, TallyEstimator estimator,
    FilterMatch& match) const override;

  void to_statepoint(hid_t filter_group) const override;

  std::string text_label(int bin) const override;

  //----------------------------------------------------------------------------
  // Accessors

  //! \param sens Indices in model::tally_sens
  void set_sensitivities(span<const int32_t> sens);

  bool include_collision() const { return include_collision_; }

  bool perturbs_photon_data() const;

private:
  //----------------------------------------------------------------------------
  // Data members

  vector<int32_t> sens_;   //!< Indices in model::tally_sens
  vector<int32_t> offset_; //!< First filter bin of each sensitivity

  //! Whether the collision being scored counts. Only needed for scores that
  //! depend on which interaction was sampled, i.e. photon heating.
  bool include_collision_ {false};
};

} // namespace openmc
#endif // OPENMC_TALLIES_FILTER_SENSITIVITY_H
