/**
 * @file CheckedStateModel.h
 *
 * @brief Internal interface of state models which verify an update.
 */

/*
 * Copyright 2014-2020 von Karman Institute for Fluid Dynamics (VKI)
 *
 * This file is part of MUlticomponent Thermodynamic And Transport
 * properties for IONized gases in C++ (Mutation++) software package.
 *
 * Mutation++ is free software: you can redistribute it and/or modify
 * it under the terms of the GNU Lesser General Public License as
 * published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 *
 * Mutation++ is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU Lesser General Public License for more details.
 *
 * You should have received a copy of the GNU Lesser General Public
 * License along with Mutation++.  If not, see
 * <http://www.gnu.org/licenses/>.
 */

#ifndef THERMO_CHECKED_STATE_MODEL_H
#define THERMO_CHECKED_STATE_MODEL_H

#include "StateModel.h"

namespace Mutation {
    namespace Thermodynamics {

/**
 * State model behind Thermodynamics::setStateWithStatus(). The function is not
 * part of StateModel because that header is installed and its virtual interface
 * may be implemented outside of the library.
 */
class CheckedStateModel : public StateModel
{
public:

    using StateModel::StateModel;

    /**
     * Same update as setState() for valid input. Throws Mutation::Error and
     * keeps the previous state if the input is invalid or no temperatures match
     * the energies.
     *
     * @return true if the temperature was clipped to its lower limit
     */
    virtual bool setCheckedState(
        const double* const p_mass, const double* const p_energy,
        const int vars) = 0;

}; // class CheckedStateModel

    } // namespace Thermodynamics
} // namespace Mutation

#endif // THERMO_CHECKED_STATE_MODEL_H
