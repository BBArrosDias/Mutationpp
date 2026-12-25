/**
 * @file ChemNonEqTTvStateModel.h
 *
 * @brief Provides ChemNonEqTTvStateModel.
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

#include "CheckedStateModel.h"
#include "AutoRegistration.h"
#include "Thermodynamics.h"
#include "Transport.h"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <sstream>
#include <vector>

using namespace Eigen;

namespace Mutation {
    namespace Thermodynamics {

using namespace Mutation::Transfer;
using namespace Mutation::Utilities::Config;

/**
 * @ingroup statemodels
 *
 * Chemical Non-equilibrium 2-T StateModel. Thermal nonequilibrium with
 * T = Tr and Tv = Tel = Te with finite rate chemistry.
 */
class ChemNonEqTTvStateModel : public CheckedStateModel
{
public:

     //Mutation::Transfer::TransferModel* p_transfer_model;

    ChemNonEqTTvStateModel(const Thermodynamics& thermo)
        : CheckedStateModel(thermo, 2, thermo.nSpecies()),
          m_modes(4*thermo.nSpecies())
    {
        mp_work1 = new double [thermo.nSpecies()];
        mp_work2 = new double [thermo.nSpecies()];
        mp_work3 = new double [thermo.nSpecies()];
        mp_work4 = new double [thermo.nSpecies()];
    }

    ~ChemNonEqTTvStateModel()
    {
        delete [] mp_work1;
        delete [] mp_work2;
        delete [] mp_work3;
        delete [] mp_work4;
    }

    /**
     * Sets the current state of the mixture.  Variable sets can be the
     * following:
     *   0: {species densities}, {total energy density, vib. energy density}
     *      Energies without matching temperatures do not throw. The resulting
     *      temperatures are then meaningless, but later updates are unaffected.
     *      Use setCheckedState() to detect such input.
     *   1: {species densities} and {T, Tv}
     *   2: {species mass fractions} and {P, T, Tv} array
     */
    void setState(
        const double* const p_mass, const double* const p_energy,
        const int vars = 0)
    {
        const int ns = m_thermo.nSpecies();

        // Compute the species concentrations which are used through out this
        // method regardless of variable set.  Note that in the case where
        // the p_mass vector is mass fractions, this is just dividing by the
        // molecular weights as the first step in converting to mole fractions.
        double conc = 0.0;
        for (int i = 0; i < ns; ++i){
            // Check that species densities are at least positive
            assert(p_mass[i] >= 0.0 && "Species is negative!");
            mp_X[i] = std::max(p_mass[i] / m_thermo.speciesMw(i), 0.0);
            conc += mp_X[i];
        }
        double elec = 0.0;
        if(m_thermo.hasElectrons())
            elec = mp_X[0];

        // Compute the temperatures and make sure the variable set is implemented
        switch (vars) {
        case 0: {

            solveTemperatures(p_mass, p_energy, true);

            break;
        }
        case 1:
            // Check that temperature is at least positive
            assert(p_energy[0] > 0.0 && "T is negative!");
            assert(p_energy[1] > 0.0 && "Tv is negative!");
            m_T = p_energy[0];
            m_Tv = p_energy[1];
            break;
        case 2:
            // Check temperature and pressure are positive
            assert(p_energy[0] > 0.0 && "P is negative!");
            assert(p_energy[1] > 0.0 && "T is negative!");
            assert(p_energy[2] > 0.0 && "Tv is negative!");
            m_P = p_energy[0];
            m_T = p_energy[1];
            m_Tv = p_energy[2];
            break;
        default:
            throw InvalidInputError("variable set", vars)
                << "This variable-set is not implemented in ChemNonEqTTv"
                << ". Possible variable-sets are:\n"
                << "  0: (species densities, static energy density)\n"
                << "  1: (species densities, T and Tv)\n"
                << "  2: (species mass fractions, P, T and Tv)";
        }

        // Set Tr, Tel, and Te
        m_Tr = m_T;
        m_Tel = m_Te = m_Tv;

        // Compute the species mole fractions
        for (int i = 0; i < ns; ++i)
            mp_X[i] /= conc;

        // Compute the pressure from T and rho_i
        if (vars != 2)
            m_P = conc * RU * (m_T + (m_Tv - m_T) * elec / conc);
    }

    /**
     * Same update as setState() for valid input. Throws and keeps the previous
     * state if an input is invalid or no temperatures match the energies.
     */
    bool setCheckedState(
        const double* const p_mass, const double* const p_energy, const int vars)
    {
        if (vars < 0 || vars > 2)
            throw InvalidInputError("variable set", vars)
                << "ChemNonEqTTv accepts the variable sets 0, 1 and 2.";

        const int ns = m_thermo.nSpecies();
        const int nvalues = (vars == 2 ? 3 : 2);
        auto reject = [&](const std::string& reason) {
            std::ostringstream details;
            details << std::setprecision(17) << reason
                    << "\nT_initial [K]=" << m_T << ", Tv_initial [K]=" << m_Tv
                    << (vars == 0 ? "\nrhoE, rhoEv [J/m^3]:" :
                        vars == 1 ? "\nT, Tv [K]:" : "\nP [Pa], T, Tv [K]:");
            for (int k = 0; k < nvalues; ++k)
                details << " " << p_energy[k];
            details << (vars == 2 ? "\nmass fractions:" : "\nrho [kg/m^3]:");
            for (int i = 0; i < ns; ++i)
                details << " " << m_thermo.speciesName(i) << "=" << p_mass[i];
            throw Error("ChemNonEqTTv state") << details.str();
        };

        double conc = 0.0;
        for (int i = 0; i < ns; ++i) {
            if (!std::isfinite(p_mass[i]) || p_mass[i] < 0.0)
                reject("Invalid amount of " + m_thermo.speciesName(i));
            conc += p_mass[i] / m_thermo.speciesMw(i);
        }
        if (!(conc > 0.0) || !std::isfinite(conc))
            reject("Empty or nonfinite composition");
        for (int k = 0; k < nvalues; ++k)
            if (!std::isfinite(p_energy[k]) || (vars != 0 && p_energy[k] <= 0.0))
                reject(vars == 0 ? "Invalid energy" : "Invalid pressure or temperature");

        if (vars == 2) {
            setState(p_mass, p_energy, vars);
            return false;
        }

        double temperatures[2] = {p_energy[0], p_energy[1]};
        if (vars == 0) {
            // The solvers use m_T and m_Tv as work variables.
            const double oldT = m_T, oldTv = m_Tv;
            const bool found = solveTemperatures(p_mass, p_energy, false);
            temperatures[0] = m_T;
            temperatures[1] = m_Tv;
            m_T = oldT;
            m_Tv = oldTv;
            if (!found)
                reject("No temperatures match the energies");
        }

        // The pressure lies between these two values.
        const double low = std::min(temperatures[0], temperatures[1])*conc*RU;
        const double high = std::max(temperatures[0], temperatures[1])*conc*RU;
        if (!(low > 0.0) || !std::isfinite(high))
            reject("Invalid pressure");
        setState(p_mass, temperatures, 1);
        return false;
    }

    /**
     *  Initialize transfer models
     */
    void initializeTransferModel(Mutation::Mixture& mix)
    {
        typedef Factory<TransferModel> Factory;

        try {
            // Heavy particle terms
            addTransferTerm(0, Factory::create("OmegaVT", mix));
            addTransferTerm(0, Factory::create("OmegaCV", mix));
            addTransferTerm(0, Factory::create("OmegaCElec", mix));

            // Terms only included when electrons are present
            if (m_thermo.hasElectrons()) {
                addTransferTerm(0, Factory::create("OmegaET", mix));
                addTransferTerm(0, Factory::create("OmegaCE", mix));
                addTransferTerm(0, Factory::create("OmegaI", mix));
            }
        } catch (Error& e) {
            e << "\nWas trying to load a energy transfer model.";
            throw;
        }
    }

    void getTemperatures(double* const p_T) const {
        p_T[0] = T();
        p_T[1] = Tv();
    }

    void getEnergiesMass(double* const p_e)
    {
        int ns = m_thermo.nSpecies();
        m_thermo.speciesHOverRT(
            m_T, m_Tv, m_T, m_Tv, m_Tv, mp_work1, mp_work2, NULL, mp_work3, mp_work4, NULL);
        int offset = (m_thermo.hasElectrons() ? 1 : 0);

        for(int i = offset; i < ns; ++i)
            p_e[i] = (mp_work1[i] - 1.0)*m_T*RU/m_thermo.speciesMw(i);

        for(int i = offset; i < ns; ++i)
            p_e[i+ns] = (mp_work3[i] + mp_work4[i])*m_T*RU/m_thermo.speciesMw(i);

        if (m_thermo.hasElectrons()) {
            p_e[0] = (mp_work1[0]*m_T-m_Tv)*RU/m_thermo.speciesMw(0);
            p_e[ns] = (mp_work2[0]*m_T-m_Tv)*RU/m_thermo.speciesMw(0);
        }
    }

    void getEnthalpiesMass(double* const p_h)
    {
        int ns = m_thermo.nSpecies();
        m_thermo.speciesHOverRT(mp_work1, mp_work2, NULL, mp_work3, mp_work4, NULL);

        for(int i = 0; i < ns; ++i)
            p_h[i] = mp_work1[i]*m_T*RU/m_thermo.speciesMw(i);
        for(int i = 0; i < ns; ++i)
            p_h[i+ns] = (mp_work3[i] + mp_work4[i])*m_T*RU/m_thermo.speciesMw(i);
        if(m_thermo.hasElectrons())
            p_h[ns] = mp_work2[0]*m_T*RU/m_thermo.speciesMw(0);
    }

    void getCpsMass(double* const p_Cp)
    {
        int ns = m_thermo.nSpecies();
        int offset = (m_thermo.hasElectrons() ? 1 : 0);
        m_thermo.speciesCpOverR(
			m_T, m_Te, m_Tr, m_Tv, m_Tel, NULL, mp_work1, mp_work2, mp_work3, mp_work4);

        for(int i = offset; i < ns; ++i)
            p_Cp[i] = (mp_work1[i]+mp_work2[i])*RU/m_thermo.speciesMw(i);
        for(int i = offset; i < ns; ++i)
            p_Cp[i+ns] = (mp_work3[i]+mp_work4[i])*RU/m_thermo.speciesMw(i);
        if(m_thermo.hasElectrons()) {
            p_Cp[0] = 0.0;
            p_Cp[ns] = mp_work1[0]*RU/m_thermo.speciesMw(0);
        }
    }

    void getCvsMass(double* const p_Cv)
    {
        int ns = m_thermo.nSpecies();
        int offset = (m_thermo.hasElectrons() ? 1 : 0);
        m_thermo.speciesCpOverR(
			m_T, m_Tv, m_T, m_Tv, m_Tv, NULL, mp_work1, mp_work2, mp_work3, mp_work4);

        for(int i = offset; i < ns; ++i)
            p_Cv[i] = (mp_work1[i]+mp_work2[i]-1.0)*RU/m_thermo.speciesMw(i);
        for(int i = offset; i < ns; ++i)
            p_Cv[i+ns] = (mp_work3[i]+mp_work4[i])*RU/m_thermo.speciesMw(i);
        if(m_thermo.hasElectrons()) {
            p_Cv[0] = 0.0;
            p_Cv[ns] = (mp_work1[0]-1.0)*RU/m_thermo.speciesMw(0);
        }
    }

    void getTagModes(int* const p_tag)
    {
     	p_tag[0] = 1; p_tag[5] = 0; // Heavy translation
     	p_tag[1] = 0; p_tag[6] = 1; // Electron translation
     	p_tag[2] = 1; p_tag[7] = 0; // Rotation excitation
     	p_tag[3] = 0; p_tag[8] = 1; // Vibration excitation
     	p_tag[4] = 0; p_tag[9] = 1; // Electronic excitation
    }
    /**
     * Finds the temperatures which match the energies. If there are none, m_T
     * and m_Tv keep the last values of the first solver.
     *
     * @param warn - print a message if the first solver reached its limit and
     *               the second one failed as well
     * @return true if usable temperatures match the energies
     */
    bool solveTemperatures(
        const double* const p_rhoi, const double* const p_rhoe, const bool warn)
    {
        double unconverged = 0.0;
        if (solveEnergies(p_rhoi, p_rhoe, unconverged))
            return true;

        const double T = m_T, Tv = m_Tv;
        if (solveSeparately(p_rhoi, p_rhoe))
            return true;

        m_T = T;
        m_Tv = Tv;
        if (warn && unconverged != 0.0) // or NaN
            std::cout << "Warning, didn't converge temperatures: f = " << unconverged << std::endl;
        return false;
    }

  /**
  * @brief Get temperatures from total energy by solving a non-linear system
  *
  * @param p_rhoi - "vector of the partial densities
  * @param p_rhoe - total and internal mass energy
  * @param unconverged - residual if the iteration limit is reached
  * @return true if usable temperatures match the energies
  */

    bool solveEnergies(
        const double* const p_rhoi, const double* const p_rhoe, double& unconverged)
    {
        // This line is required to have perfect numerical jacobians...
        //m_T = m_Tv = 500.0;

        const double atol = 1.0e-12;
        const double rtol = 1.0e-12;
        const int    imax = 100;

        Map<const VectorXd> rhoi(p_rhoi, m_thermo.nSpecies());
        const double density = rhoi.sum();

        static VectorXd yi; yi = rhoi / density;
        const Vector2d emix = Map<const Vector2d>(p_rhoe) / density;

        static Matrix<double, Dynamic, Dynamic, RowMajor> ei;
        static Matrix<double, Dynamic, Dynamic, RowMajor> ci;
        ei.resize(2, m_thermo.nSpecies());
        ci.resize(2, m_thermo.nSpecies());

        getEnergiesMass(ei.data());

        Vector2d f, e, cv;
        e = ei*yi;
        f = e - emix;

        int i;
        for (i = 0; (f.norm() > rtol*emix.norm() + atol) && (i < imax); ++i) {
            // Update temperatures
            getCvsMass(ci.data());
            cv = ci*yi;

            m_Tv = std::max(m_Tv - f[1]/cv[1], 0.1*m_Tv);
            m_T  = std::max(m_T + (f[1]-f[0])/cv[0], 0.1*m_T);

            // Update function evaluation
            getEnergiesMass(ei.data());
            e = ei*yi;
            f = e - emix;
        }

        if (i == imax)
            unconverged = f.norm();

        // False for NaN and overflow. There are no vibrational data below 10 K.
        const double tol = rtol*emix.norm() + atol;
        return std::isfinite(tol) && f.norm() <= tol && m_T > 0.0 && m_Tv >= 10.0;
    }

    /**
     * Second attempt for solveEnergies(). The energy rhoE - rhoEv depends on T
     * alone and rhoEv on Tv alone, so that each temperature can be bracketed.
     * Fixed starting points make the result independent of the previous state.
     * If rhoEv is too small to determine Tv, the result is Tv = T.
     */
    bool solveSeparately(const double* const p_rhoi, const double* const p_rhoe)
    {
        double density = 0.0;
        for (int i = 0; i < m_thermo.nSpecies(); ++i)
            density += p_rhoi[i];
        // Same tolerance as solveEnergies(), per unit volume
        const double tol = 1.0e-12*(std::hypot(p_rhoe[0], p_rhoe[1]) + density);
        if (!std::isfinite(tol))
            return false;

        m_T = m_Tv = 300.0;
        if (!solveMode(0, m_T, p_rhoi, p_rhoe[0] - p_rhoe[1], tol, 1.0))
            return false;

        // The electronic energies are tabulated from 50 K.
        m_Tv = std::max(m_T, 50.0);
        return solveMode(1, m_Tv, p_rhoi, p_rhoe[1], tol, 50.0);
    }

    /**
     * Solves for the temperature of the heavy particles (mode 0) or of the
     * vibronic energy (mode 1) between the lower bound and 10^6 K. Bisection in
     * log(T) replaces a Newton step which leaves the bracket or follows a step
     * that did not halve the residual. The latter breaks cycles in the bracket.
     *
     * @param T - m_T or m_Tv, starting point on input
     * @param target - energy density of the mode in J/m^3
     */
    bool solveMode(
        const int mode, double& T, const double* const p_rhoi, const double target,
        const double tol, double lower)
    {
        const int ns = m_thermo.nSpecies();
        double* const p_e = m_modes.data();
        double* const p_cv = p_e + 2*ns;
        double upper = 1.0e6;
        double previous = std::numeric_limits<double>::infinity();
        bool checkedLower = false;

        for (int iter = 0; iter < 200; ++iter) {
            getEnergiesMass(p_e);
            getCvsMass(p_cv);
            double f = -target, cv = 0.0, scale = 0.0;
            for (int i = 0; i < ns; ++i) {
                const double e = (mode == 0 ? p_e[i] - p_e[i+ns] : p_e[i+ns]);
                f += p_rhoi[i]*e;
                cv += p_rhoi[i]*p_cv[i+mode*ns];
                scale += p_rhoi[i]*std::abs(e);
                // Terms of this size cancel in the heavy particle energy.
                if (mode == 0)
                    scale += p_rhoi[i]*RU*T/m_thermo.speciesMw(i);
            }

            // The tolerance falls below round-off where the energy crosses zero.
            const double roundoff =
                (ns + 4)*std::numeric_limits<double>::epsilon()*scale;
            if (std::abs(f) <= std::max(tol, roundoff))
                return true;

            if (f > 0.0) {
                upper = T;
            } else {
                lower = T;
                checkedLower = true;
            }
            if (!(lower < upper))
                return false;

            double next = T - f/cv;
            if (next <= lower && !checkedLower) {
                next = lower;
                checkedLower = true;
            } else if (!(next > lower && next < upper) ||
                       std::abs(f) > 0.5*previous)
                next = std::sqrt(lower*upper);
            if (next == T)
                return false;
            T = next;
            previous = std::abs(f);
        }
        return false;
    }


private:
    double* mp_work1;
    double* mp_work2;
    double* mp_work3;
    double* mp_work4;

    std::vector<double> m_modes; // species mode energies, then heat capacities

}; // class ChemNonEqStateModel

// Register the state model
Utilities::Config::ObjectProvider<
    ChemNonEqTTvStateModel, StateModel> chem_non_eq_TTv("ChemNonEqTTv");

    } // namespace Thermodynamics
} // namespace Mutation
