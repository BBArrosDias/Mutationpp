/**
 * @file ChemNonEqStateModel.h
 *
 * @brief Provides ChemNonEqStateModel.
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

#include <cstdio>
#include <iomanip>
#include <sstream>
#include <vector>
#include "CheckedStateModel.h"
#include "Thermodynamics.h"
#include "Transport.h"

namespace Mutation {
    namespace Thermodynamics {

/**
 * @ingroup statemodels
 *
 * Chemical Non-equilibrium StateModel.  Mixture is in thermal equilibrium but
 * chemistry source terms are finite-rate.
 */
class ChemNonEqStateModel : public CheckedStateModel
{
public:

    ChemNonEqStateModel(const Thermodynamics& thermo)
        : CheckedStateModel(thermo, 1, thermo.nSpecies()), m_trial(thermo.nSpecies())
    {
        mp_work = new double [thermo.nSpecies()];
    }

    ~ChemNonEqStateModel()
    {
        delete [] mp_work;
    }

    /**
     * Sets the current state of the mixture.  Variable sets can be the
     * following:
     *   0: conserved variables (species densities, internal energy density).
     *      Targets below the energy at 50 K give a 50 K state. The caller's
     *      energy input remains unchanged and may differ from the state energy.
     *   1: primitive set 1 (species densities, mixture temperature)
     *   2: primitive set 2 (species mass fractions, {P, T} array)
     */
    void setState(
        const double* const p_mass, const double* const p_energy,
        const int vars = 0)
    {
        const int ns = m_thermo.nSpecies();

        // A rejected update must leave X, Y, P and all
        // temperatures consistent for a retry with a smaller time step.
        double* const concentrations = m_trial.data();
        double trialT = m_T;
        bool clipped = false;
        double residual = std::numeric_limits<double>::quiet_NaN();
        auto reject = [&](const char* reason) {
            if (vars != 0)
                throw Error("ChemNonEq1T primitive state") << reason;
            std::ostringstream details;
            details << std::setprecision(17) << reason
                    << "\nT_initial [K]=" << m_T << ", T_trial [K]=" << trialT
                    << ", rhoE [J/m^3]=" << p_energy[0]
                    << ", residual [J/m^3]=" << residual << "\nrho [kg/m^3]:";
            for (int i = 0; i < ns; ++i)
                details << " " << m_thermo.speciesName(i) << "=" << p_mass[i];
            throw Error("ChemNonEq1T energy recovery") << details.str();
        };

        // Compute the species concentrations which are used throughout this
        // method regardless of variable set.  Note that in the case where
        // the p_mass vector is mass fractions, this is just dividing by the
        // molecular weights as the first step in converting to mole fractions.
        double conc = 0.0;
        for (int i = 0; i < ns; ++i) {
            if (!std::isfinite(p_mass[i]) || p_mass[i] < 0.)
                reject(vars == 2 ? "Invalid mass fraction" : "Invalid partial density");
            concentrations[i] = p_mass[i] / m_thermo.speciesMw(i);
            conc += concentrations[i];
        }

        // Compute the temperature and pressure and make sure the variable set
        // is implemented
        if (!(conc > 0.) || !std::isfinite(conc))
            reject("Empty or nonfinite composition");

        // Only the gas carries pressure.  Liquid and solid species are in the
        // volume but add nothing to it.
        double gas = conc;
        if (m_thermo.nGas() < ns) {
            gas = 0.0;
            for (int i = 0; i < m_thermo.nGas(); ++i)
                gas += concentrations[i];
        }
        double trialP;
        switch (vars) {
        case 0:
            if (!std::isfinite(p_energy[0]))
                reject("Invalid energy");
            if (!getTFromRhoE(Cp(m_thermo), H(m_thermo), p_energy[0], trialT,
                    mp_work, -gas, 1.e-12, 1.e-12, 100, concentrations, &residual)) {
                // Only clip when the solver evaluated the lower bound and
                // found a finite excess of internal energy there.
                if (trialT != 50. || !std::isfinite(residual) || residual <= 0.)
                    reject("Temperature solve failed");
                clipped = true;
                if (!m_warnedAboutFloor) {
                    std::fprintf(stderr, "Mutation++ warning: ChemNonEq1T clipped "
                        "temperature to 50 K. rhoE=%.17g J/m^3, energy excess="
                        "%.17g J/m^3. Further clips on this mixture are silent.\n",
                        p_energy[0], residual);
                    m_warnedAboutFloor = true;
                }
            }
            trialP = RU * trialT * gas;
            break;

        case 1:
            trialT = p_energy[0];
            trialP = RU * trialT * gas;
            break;

        case 2:
            // A pressure needs gas to carry it
            if (!(gas > 0.))
                reject("No gas species to carry the pressure");
            trialP = p_energy[0];
            trialT = p_energy[1];
            break;

        default:
            throw InvalidInputError("variable set", vars)
                << "This variable-set is not implemented in ChemNonEqStateModel"
                << ". Possible variable-sets are:\n"
                << "  0: (species densities, static energy density)\n"
                << "  1: (species densities, temperature)\n"
                << "  2: (species mass fractions, pressure and temperature)";
        }

        if (!(trialT > 0.) || !std::isfinite(trialT))
            reject("Invalid temperature");
        if (!(trialP > 0.) || !std::isfinite(trialP))
            reject("Invalid pressure");

        m_T = m_Tr = m_Tv = m_Tel = m_Te = trialT;
        m_P = trialP;
        m_clipped = clipped;
        for (int i = 0; i < ns; ++i)
            mp_X[i] = concentrations[i] / conc;
    }

    /// setState() already verifies its result.
    bool setCheckedState(
        const double* const p_mass, const double* const p_energy, const int vars)
    {
        setState(p_mass, p_energy, vars);
        return m_clipped;
    }

    void getTemperatures(double* const p_T) const {
        p_T[0] = m_T;
    }

    void getEnergiesMass(double* const p_e)
	{
		const int ns = m_thermo.nSpecies();
        m_thermo.speciesHOverRT(mp_work);

        // The energy is the enthalpy less pressure times volume.  A liquid or
        // solid species carries no pressure, so its energy is its enthalpy.
        const int ng = m_thermo.nGas();
        for(int i = 0; i < ns; ++i)
            p_e[i] = (mp_work[i] - (i < ng ? 1.0 : 0.0))*m_T*RU/
                m_thermo.speciesMw(i);
    }

    void getEnthalpiesMass(double* const p_h) 
    {
		const int ns = m_thermo.nSpecies();
        m_thermo.speciesHOverRT(mp_work);

        for(int i = 0; i < ns; ++i)
            p_h[i] = mp_work[i]*m_T*RU/m_thermo.speciesMw(i);
    }

    void getCpsMass(double* const p_Cp) 
    {
        const int ns = m_thermo.nSpecies();
        m_thermo.speciesCpOverR(m_T, mp_work);

        for(int i = 0; i < ns; ++i)
            p_Cp[i] = mp_work[i]*RU/m_thermo.speciesMw(i);
    }

	void getCvsMass(double* const p_Cv)
	{
        const int ns = m_thermo.nSpecies();
        m_thermo.speciesCpOverR(m_T, mp_work);

        // A liquid or solid species has one heat capacity
        const int ng = m_thermo.nGas();
        for(int i = 0; i < ns; ++i)
            p_Cv[i] = (mp_work[i] - (i < ng ? 1.0 : 0.0))*RU/
                m_thermo.speciesMw(i);
    }

private:

    /**
     * Small helper class which provides wrapper to
     * Thermodynamics::speciesCpOverR() to be used with getTFromRhoE().
     */
    class Cp {
    public:
        Cp(const Thermodynamics& t) : thermo(t) {}
        void operator () (double T, double* const cp) const {
            thermo.speciesCpOverR(T, cp);
        }
    private:
        const Thermodynamics& thermo;
    };


    /**
     * Small helper class which provides wrapper to
     * Thermodynamics::speciesHOverRT() to be used with getTFromRhoE().
     */
    class H {
    public:
        H(const Thermodynamics& t) : thermo(t) {}
        void operator () (double T, double* const h) const {
            thermo.speciesHOverRT(T, h);
        }
    private:
        const Thermodynamics& thermo;
    };

private:

    std::vector<double> m_trial;
    bool m_warnedAboutFloor = false;
    bool m_clipped = false;
    double* mp_work;

}; // class ChemNonEqStateModel

// Register the state model
Utilities::Config::ObjectProvider<
    ChemNonEqStateModel, StateModel> chem_non_eq_1T("ChemNonEq1T");

    } // namespace Thermodynamics
} // namespace Mutation
