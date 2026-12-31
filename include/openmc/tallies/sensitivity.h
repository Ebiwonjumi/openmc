#ifndef OPENMC_TALLIES_SENSITIVITY_H
#define OPENMC_TALLIES_SENSITIVITY_H

#include "openmc/particle.h"
#include "openmc/tallies/filter.h"
#include "openmc/tallies/tally.h"
#include "openmc/vector.h"

#include <unordered_map>

#include "pugixml.hpp"

//==============================================================================
//! Describes a first-order sensitivity that can be applied to importance 
//  weighted tallies.
//==============================================================================

namespace openmc {

//==============================================================================
// Class Definitions
//==============================================================================

class SensitivityTally : public Tally
{
public:
  //----------------------------------------------------------------------------
  // Constructors, destructors, factory functions
  SensitivityTally(int32_t id);
  SensitivityTally(pugi::xml_node node);
  virtual ~SensitivityTally();
  //static SensitivityTally* create(int32_t id = -1);

  //----------------------------------------------------------------------------
  // Accessors

  void set_filters(span<Filter*> filters) override;

  //----------------------------------------------------------------------------
  // Other methods.
  void add_filter(Filter* filter) override { set_filters({&filter, 1}); }
  
  void init_results() override;

  void accumulate() override;

  void reset() override;

  //----------------------------------------------------------------------------
  // Major public data members.

  double denominator_ {0.0}; //!< Denominator of the sensitivity, <\phi F \psi>

  tensor::Tensor<double> previous_results_; 

  bool gpt_ {false}; //!< if true, do not use denominator.

  //int sens_ {C_NONE}; //!< Index of a Sensitivity object for sensitivity tallies.
};

// Different independent variables
enum class SensitivityVariable {
  CROSS_SECTION,
  MULTIPOLE,
  CURVE_FIT
};

struct TallySensitivity {

  SensitivityVariable variable;  //!< Independent variable (like xs)
  int id;  //!< User-defined identifier
  ParticleType particle {ParticleType::neutron()}; //!< Whose data is perturbed
  int sens_nuclide;     //!< Nuclide the sensitivity is calculated for
  int sens_reaction;    //!< Reaction (MT number or score) that is perturbed
  std::vector<double> energy_bins_; //!< Energy bins of the perturbation
  int n_bins_; //!< Number of perturbation bins

  TallySensitivity() {}
  explicit TallySensitivity(pugi::xml_node node);

  void set_bins(span<const double> bins);

  //! Energy bin of the perturbation, or C_NONE if E is outside of the grid
  int energy_bin(double E) const;

  //! Whether a sampled reaction is (part of) the perturbed reaction
  bool includes_reaction(int mt) const;

  //! Macroscopic cross section of the perturbed reaction at the particle's
  //! current energy and material
  double macro_xs(Particle& p) const;
};

//==============================================================================
// Non-method functions
//==============================================================================

//! Read tally sensitivities from a tallies.xml file
void read_tally_sensitivities(pugi::xml_node node);

//! Size a particle's sensitivity operators at the start of a history and empty
//! the bank that hands them to secondaries.
void initialize_sensitivities(Particle& p);

//! Add the transport operator term, -Sigma_x * distance, for a flight.
//
//! \param p The particle being tracked
//! \param distance The distance in [cm] traveled by the particle
void score_track_sensitivity(Particle& p, double distance);

//! Find the perturbations that the current collision contributes to. This has to
//! be called after the collision is sampled and before any tally is scored.
void find_collision_sensitivity(Particle& p);

//! Add the current collision's contribution to the sensitivity operators, and
//! pass the updated operators on to particles that emerged from the collision.
//! This has to be called after collision and analog tallies are scored.
void score_collision_sensitivity(Particle& p);

//! Save a copy of the parent's operators for a secondary particle, adding the
//! photon production term if a neutron produced a photon.
void bank_sensitivities(Particle& p, SourceSite& site);

} // namespace openmc

//==============================================================================
// Global variables
//==============================================================================

namespace openmc {

namespace model {
extern std::vector<TallySensitivity> tally_sens;
extern std::unordered_map<int, int> tally_sens_map;
} // namespace model

} // namespace openmc

#endif // OPENMC_TALLIES_SENSITIVITY_H