/*
 * (c) Copyright 2022 CORSIKA Project, corsika8@kit.edu
 *
 * This software is distributed under the terms of the 3-clause BSD license.
 * See file LICENSE for a full version of the license.
 */

#pragma once

#include <corsika/framework/core/ParticleProperties.hpp>
#include <corsika/framework/core/PhysicalUnits.hpp>
#include <corsika/framework/geometry/FourVector.hpp>
#include <corsika/modules/sibyll/HadronInteractionModel.hpp>
#include <corsika/modules/sibyll/NuclearInteractionModel.hpp>

namespace corsika::sibyll {

  template <typename Sibyll, typename Nuclib>
  inline InteractionModel<Sibyll, Nuclib>::InteractionModel(
      std::set<corsika::Code> const& nuccomp, std::set<corsika::Code> const& list)
      : hadronSibyll_{list}
      , nuclearSibyll_{hadronSibyll_, nuccomp} {}

  template <typename Sibyll, typename Nuclib>
  inline typename InteractionModel<Sibyll, Nuclib>::hadron_interaction_model_type&
  InteractionModel<Sibyll, Nuclib>::getHadronInteractionModel() {
    return hadronSibyll_;
  }

  template <typename Sibyll, typename Nuclib>
  inline typename InteractionModel<Sibyll, Nuclib>::hadron_interaction_model_type const&
  InteractionModel<Sibyll, Nuclib>::getHadronInteractionModel() const {
    return hadronSibyll_;
  }

  template <typename Sibyll, typename Nuclib>
  inline typename InteractionModel<Sibyll, Nuclib>::nuclear_model_type&
  InteractionModel<Sibyll, Nuclib>::getNuclearInteractionModel() {
    return nuclearSibyll_;
  }

  template <typename Sibyll, typename Nuclib>
  inline typename InteractionModel<Sibyll, Nuclib>::nuclear_model_type const&
  InteractionModel<Sibyll, Nuclib>::getNuclearInteractionModel() const {
    return nuclearSibyll_;
  }

  template <typename Sibyll, typename Nuclib>
  inline CrossSectionType InteractionModel<Sibyll, Nuclib>::getCrossSection(
      Code projCode, Code targetCode, FourMomentum const& proj4mom,
      FourMomentum const& target4mom) const {
    if (is_nucleus(projCode))
      return getNuclearInteractionModel().getCrossSection(projCode, targetCode, proj4mom,
                                                          target4mom);
    else
      return getHadronInteractionModel().getCrossSection(projCode, targetCode, proj4mom,
                                                         target4mom);
  }

  template <typename Sibyll, typename Nuclib>
  inline std::tuple<CrossSectionType, CrossSectionType>
  InteractionModel<Sibyll, Nuclib>::getCrossSectionInelEla(
      Code projCode, Code targetCode, FourMomentum const& proj4mom,
      FourMomentum const& target4mom) const {
    if (is_nucleus(projCode))
      return {getNuclearInteractionModel().getCrossSection(projCode, targetCode, proj4mom,
                                                           target4mom),
              CrossSectionType::zero()};
    else
      return getHadronInteractionModel().getCrossSectionInelEla(projCode, targetCode,
                                                                proj4mom, target4mom);
  }

  template <typename Sibyll, typename Nuclib>
  template <typename TSecondaries>
  inline void InteractionModel<Sibyll, Nuclib>::doInteraction(
      TSecondaries& view, Code projCode, Code targetCode, FourMomentum const& proj4mom,
      FourMomentum const& target4mom) {
    if (is_nucleus(projCode))
      return getNuclearInteractionModel().doInteraction(view, projCode, targetCode,
                                                        proj4mom, target4mom);
    else
      return getHadronInteractionModel().doInteraction(view, projCode, targetCode,
                                                       proj4mom, target4mom);
  }
} // namespace corsika::sibyll
