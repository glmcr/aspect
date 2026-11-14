/*
  Copyright (C) 2011 - 2021 by the authors of the ASPECT code.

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


#ifndef _aspect_heating_model_water_convective_cooling_h
#define _aspect_heating_model_water_convective_cooling_h

#include <aspect/heating_model/interface.h>
#include <aspect/simulator_access.h>

namespace aspect
{
  namespace HeatingModel
  {
    using namespace dealii;
    
     /**
     * A class that implements an had-hoc very crude parametrization of the cooling
     * of the rock materials (oceanic basalts, gabbros and part. melted asth.)
     * at-or near an oceanic ridge caused by the water convective cooling. 
     * 
     * We use the vertical velocity component value compared to the horizontal velocity
     * value to determine if we are at or not too far from the ridge axis itself. 
     * If the ratio vertical velo/horiz. velo > 0.75 we impose a cooling
     * of all the rock materials (oceanic basalts, gabbros and part. melted asth.) 
     * that have a pressure < 0.25 Gpa (~10-11km depth).   
     *
     * @ingroup HeatingModels
     */
       
    template <int dim>
    class WaterConvectiveCooling : public Interface<dim>, public ::aspect::SimulatorAccess<dim>
    {
      public:

        static constexpr const double WATER_CONVECTIVE_COOLING_MAX_PRESSURE= 0.25*1e9;
        static constexpr const double WATER_CONVECTIVE_COOLING_FACTOR= 5.e2; // 1e3
        
        /**
         * Compute the heating model outputs for this class.
         */
        void
        evaluate (const MaterialModel::MaterialModelInputs<dim> &material_model_inputs,
                  const MaterialModel::MaterialModelOutputs<dim> &material_model_outputs,
                  HeatingModel::HeatingModelOutputs &heating_model_outputs) const override;
    };
  }
}


#endif
