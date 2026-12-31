#include "openmc/tallies/filter_sensitivity.h"

#include <fmt/core.h>

#include "openmc/error.h"
#include "openmc/nuclide.h"
#include "openmc/reaction.h"
#include "openmc/tallies/sensitivity.h"
#include "openmc/xml_interface.h"

namespace openmc {

void SensitivityFilter::from_xml(pugi::xml_node node)
{
  vector<int32_t> sens;
  for (auto sens_id : get_node_array<int32_t>(node, "sensitivities")) {
    auto it = model::tally_sens_map.find(sens_id);
    if (it == model::tally_sens_map.end())
      fatal_error(fmt::format(
        "Could not find sensitivity {} specified on filter {}.", sens_id, id()));
    sens.push_back(it->second);
  }
  this->set_sensitivities(sens);

  if (check_for_node(node, "include_collision"))
    include_collision_ = get_node_value_bool(node, "include_collision");
}

void SensitivityFilter::set_sensitivities(span<const int32_t> sens)
{
  sens_.clear();
  offset_.clear();
  n_bins_ = 0;
  for (auto i : sens) {
    sens_.push_back(i);
    offset_.push_back(n_bins_);
    n_bins_ += model::tally_sens[i].n_bins_;
  }
}

bool SensitivityFilter::perturbs_photon_data() const
{
  for (auto i : sens_) {
    if (model::tally_sens[i].particle.is_photon())
      return true;
  }
  return false;
}

void SensitivityFilter::get_all_bins(
  const Particle& p, TallyEstimator estimator, FilterMatch& match) const
{
  for (int i = 0; i < sens_.size(); ++i) {
    const auto& values = p.cumulative_sensitivities(sens_[i]);
    int own = include_collision_ ? p.collision_sens_bin()[sens_[i]] : C_NONE;
    for (int j = 0; j < values.size(); ++j) {
      double weight = values[j] + (j == own ? 1.0 : 0.0);
      if (weight != 0.0) {
        match.bins_.push_back(offset_[i] + j);
        match.weights_.push_back(weight);
      }
    }
  }
}

void SensitivityFilter::to_statepoint(hid_t filter_group) const
{
  Filter::to_statepoint(filter_group);
  vector<int32_t> ids;
  for (auto i : sens_)
    ids.push_back(model::tally_sens[i].id);
  write_dataset(filter_group, "sensitivities", ids);
  write_dataset(
    filter_group, "include_collision", static_cast<int>(include_collision_));
}

std::string SensitivityFilter::text_label(int bin) const
{
  int i = sens_.size() - 1;
  while (offset_[i] > bin)
    --i;
  const auto& sens = model::tally_sens[sens_[i]];
  int j = bin - offset_[i];
  std::string label = fmt::format("Sensitivity to {}", 
    data::nuclides[sens.sens_nuclide]->name_);
  if (sens.variable != SensitivityVariable::CROSS_SECTION)
    return label + fmt::format(" parameter {}", j);
  return label + fmt::format(" {} [{}, {})", reaction_name(sens.sens_reaction),
                   sens.energy_bins_[j], sens.energy_bins_[j + 1]);
}

} // namespace openmc
