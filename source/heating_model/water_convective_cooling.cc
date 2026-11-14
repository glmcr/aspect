/*
  Copyright (C) 2011 - 2024 by the authors of the ASPECT code.

  This file is part of ASPECT.

  ASPECT is free software; you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation; either version 2, or (at your option)
  any later version.

  ASPECT is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with ASPECT; see the file LICENSE.  If not see
  <http://www.gnu.org/licenses/>.
*/

//#include <aspect/particle/property/lusi_composition.h>
#include <aspect/heating_model/water_convective_cooling.h>

namespace aspect
{
  namespace HeatingModel
  {

    using namespace Particle::Property;

    template <int dim>
    void
    WaterConvectiveCooling<dim>::
    evaluate (const MaterialModel::MaterialModelInputs<dim> &material_model_inputs,
              const MaterialModel::MaterialModelOutputs<dim> &material_model_outputs,
              HeatingModel::HeatingModelOutputs &heating_model_outputs) const
    {
      Assert(heating_model_outputs.heating_source_terms.size() == material_model_inputs.n_evaluation_points(),
             ExcMessage ("Heating outputs need to have the same number of entries as the material model inputs."));

      const unsigned int occrust_mrb_frac_idx = this->introspection().compositional_index_for_name("oceanicCrustMRB");
      const unsigned int occrust_ssz_frac_idx = this->introspection().compositional_index_for_name("oceanicCrustSSZ");
      
      const unsigned int olm_mrb_frac_idx = this->introspection().compositional_index_for_name("oceanicLithMantleMRB");
      const unsigned int olm_ssz_frac_idx = this->introspection().compositional_index_for_name("oceanicLithMantleSSZ");

      const unsigned int pm_mrba_frac_idx = this->introspection().compositional_index_for_name("pmeltedMrbAsth");
      const unsigned int pm_ssza_frac_idx = this->introspection().compositional_index_for_name("pmeltedSszAsth");

      for (unsigned int q=0; q<heating_model_outputs.heating_source_terms.size(); ++q)
        {
          
          heating_model_outputs.lhs_latent_heat_terms[q]=
            heating_model_outputs.heating_source_terms[q]= 0.0;
          
	  const double pressureInPascals_here= std::max(material_model_inputs.pressure[q],0.0);

          if ( (pressureInPascals_here < WATER_CONVECTIVE_COOLING_MAX_PRESSURE) && (material_model_inputs.velocity[q][dim-1] > 0.0))
            {

              const double velo_gravity_dot_prod= material_model_inputs.velocity[q][dim-1]
                                                       * this->get_gravity_model().gravity_vector(material_model_inputs.position[q])[dim-1];

              const double ridge_mat_compo_total=
                  material_model_inputs.composition[q][occrust_mrb_frac_idx] +
                    material_model_inputs.composition[q][occrust_ssz_frac_idx] +
                      material_model_inputs.composition[q][olm_mrb_frac_idx] +
                        material_model_inputs.composition[q][olm_ssz_frac_idx] +
                          material_model_inputs.composition[q][pm_mrba_frac_idx] +
                             material_model_inputs.composition[q][pm_ssza_frac_idx];

              // --- Borrowing the latent heat of fusion cooling here.
              heating_model_outputs.heating_source_terms[q] = std::min(1.0,ridge_mat_compo_total) *
                                                              material_model_outputs.densities[q] *
                                                              material_model_inputs.temperature[q] *
                                                              WATER_CONVECTIVE_COOLING_FACTOR *
                                                              material_model_outputs.thermal_expansion_coefficients[q] * velo_gravity_dot_prod;
              // TOO STRONG: 1e3 * material_model_outputs.thermal_expansion_coefficients[q] * velo_gravity_dot_prod;
            }
        }
    }
  }
}
    // explicit instantiations
namespace aspect
{
  namespace HeatingModel
  {
    ASPECT_REGISTER_HEATING_MODEL(WaterConvectiveCooling,
                                  "water convective cooling",
                                  "Implementation of an had-hoc very crude parametrization of the cooling "
                                  "of the rock materials (oceanic basalts, gabbros and part. melted asth.)"
                                  "at-or near an oceanic ridge caused by the water convective cooling. ")
  }
}
