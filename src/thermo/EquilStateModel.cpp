/**
 * @file EquilStateModel.h
 *
 * @brief Provides EquilStateModel class.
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

#include "StateModel.h"
#include "Thermodynamics.h"
#include "Transport.h"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <vector>

namespace Mutation {
    namespace Thermodynamics {

namespace {

/// Lowest and highest temperature of the search for a given density and energy
const double EQUIL_T_MIN = 50.0;
const double EQUIL_T_MAX = 1.0e5;

} // namespace

/**
 * @ingroup statemodels
 *
 * StateModel for thermochemical equilibrium.
 */
class EquilStateModel : public StateModel
{
public:
    /**
     * Constructor.
     */
    EquilStateModel(const Thermodynamics& thermo)
        : StateModel(thermo, 1, 1)
    {
        // Only the gas carries pressure, and the unit volume is that of the
        // gas.  A species list without gas species has neither: the density
        // and the energy per mass of its states could not be given back.
        if (m_thermo.nGas() == 0)
            throw Error("Equil state model")
                << "The species list holds no gas species.  Only the gas "
                << "carries pressure, and the volume is that of the gas, so "
                << "liquid and solid species alone have no equilibrium "
                << "state here.  Add a gas species to the list; the "
                << "composition functions also answer with ChemNonEq1T.";

        const int ns = m_thermo.nSpecies();

        // Allocate work storage
        mp_h = new double [ns*3];
        mp_work = new double [ns];
        mp_cp = mp_h + ns;
        mp_dxdt = mp_cp + ns;

        // Initial solution
        double T = 300.0;
        double P = ONEATM;
        try {
            setState(&P, &T, 1);
        } catch (...) {
            delete [] mp_h;
            delete [] mp_work;
            throw;
        }
    }

    virtual ~EquilStateModel()
    {
        delete [] mp_h; // other arrays allocated by this one
        delete [] mp_work;
    }

    /**
     * Sets the mixture state by computing the equilibrium composition at the
     * given mixture conditions based on the given variable set. Variable sets
     * can be the following:
     *   0: conserved variables (mixture density, static energy density)
     *   1: primitive set 1 (pressure, temperature)
     *   2: primitive set 2 (elemental mole fractions,  {P, T} array)
     *
     * Set 0 starts from the present state.  A density that is not positive
     * and finite, or an energy density that is not finite, is refused.  If no
     * temperature gives the density and energy, the state before the call is
     * kept.  Both cases throw an Error.
     *
     * If the species list holds liquid or solid species, set 0 takes the mass
     * and the energy of all species in a unit volume, which is the volume of
     * the gas.  A liquid or solid may then be present next to its vapour, and
     * the pressure is that of the gas.  density() returns the given density.
     * An energy inside the step that the energy makes where one liquid or
     * solid replaces another (melting) has no temperature.
     *
     * A species list without gas species has no state: the constructor
     * refuses it.
     */
    virtual void setState(
        const double* const p_mass, const double* const p_energy,
        const int vars = 0)
    {
        // Determine temperature, pressure, and mole fractions depending on
        // variable set
        switch (vars) {
            // Given density and energy density (conserved variables)
            case 0: {
                const double rho  = p_mass[0];
                const double rhoe = p_energy[0];
                if (!(rho > 0.0) || !std::isfinite(rho) || !std::isfinite(rhoe)) {
                    std::ostringstream details;
                    details << std::setprecision(17)
                            << "Equil needs a positive, finite density and a "
                            << "finite energy density.\ndensity [kg/m^3] = "
                            << rho << ", energy [J/m^3] = " << rhoe;
                    throw Error("Equil state input") << details.str();
                }
                // The energy may be negative: with the enthalpy reference at
                // 298.15 K, cold gas has a negative energy.

                // The present state is the first guess.  It is also the state
                // that remains if no temperature is found.
                const int ns = m_thermo.nSpecies();
                const double T_old = m_T;
                const double P_old = m_P;
                std::copy(mp_X, mp_X+ns, mp_work);

                // The Newton iteration and the search after it take every
                // species for gas.  A list with liquid or solid species has a
                // search of its own.
                const bool all_gas = (m_thermo.nGas() == ns);

                bool found = false;
                try {
                    if (all_gas)
                        found = newtonDensityEnergy(rho, rhoe);
                } catch (const Error&) {
                    // A step left the range of the equilibrium solver
                }

                if (!found) {
                    try {
                        found = (all_gas ?
                            bracketDensityEnergy(rho, rhoe, T_old, mp_work) :
                            searchDensityEnergyAllSpecies(rho, rhoe, T_old));
                    } catch (const Error&) {
                        // Reported below
                    }
                }

                if (!found) {
                    restoreState(T_old, P_old, mp_work);
                    std::ostringstream details;
                    details << std::setprecision(17)
                            << "No equilibrium temperature from " << EQUIL_T_MIN
                            << " K to " << EQUIL_T_MAX << " K gives this density "
                            << "and energy.  The state before the call is kept.";
                    if (!all_gas)
                        details
                            << "\nThe species list holds liquid or solid "
                            << "species: the density is the mass of all species "
                            << "per volume, and an energy inside the step at a "
                            << "change of phase has no temperature.";
                    details << "\ndensity [kg/m^3] = " << rho
                            << ", energy [J/m^3] = " << rhoe
                            << ", T_kept [K] = " << T_old
                            << ", P_kept [Pa] = " << P_old;
                    throw Error("Equil energy recovery") << details.str();
                }
            }
            break;

            // Given pressure and temperature (using default elemental fractions)
            case 1:
                assert(p_mass[0]   > 0.0);
                assert(p_energy[0] > 0.0);

                equilibrate(p_energy[0], p_mass[0]);
                break;

            // Given elemental mole fractions and temperature and pressure
            case 2:
                assert(p_energy[0] > 0.0);
                assert(p_energy[1] > 0.0);

                if (m_thermo.equilibriumComposition(
                        p_energy[1], p_energy[0], p_mass, mp_work).first < 0)
                    throw Error("Equilibrium failure") << "Could not set the equilibrium state.";
                std::copy(mp_work, mp_work+m_thermo.nSpecies(), mp_X);
                m_T = p_energy[1];
                m_P = p_energy[0];
                break;

            // Unknown variable set
            default:
                throw InvalidInputError("variable set", vars)
                    << "This variable-set is not implemented in EquilStateModel"
                    << ". Possible variable-sets are:\n"
                    << "  0: (mixture density, static energy density)\n"
                    << "  1: (pressure, temperature)\n"
                    << "  2: (element mole fractions, pressure and temperature)";
        }

        // Set the remaining temperatures
        m_Tr = m_Tv = m_Tel = m_Te = m_T;
    }

    void getTemperatures(double* const p_T) const
    {
        p_T[0] = m_T;
    }

    void getEnergiesMass(double* const p_e)
	{
		const int ns = m_thermo.nSpecies();
        m_thermo.speciesHOverRT(mp_work);

        // A liquid or solid species has no pressure times volume
        const int ng = m_thermo.nGas();
        for(int i = 0; i < ns; ++i)
            p_e[i] = (mp_work[i] - (i < ng ? 1.0 : 0.0))*
                m_T*RU/m_thermo.speciesMw(i);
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
            p_Cv[i] = (mp_work[i] - (i < ng ? 1.0 : 0.0))*
                RU/m_thermo.speciesMw(i);
    }


private:

    /**
     * True while the energy mismatch f1 and the density mismatch f2 are above
     * the tolerances of the density and energy update.
     */
    static bool mismatchTooLarge(
        const double f1, const double f2, const double rho, const double rhoe)
    {
        const double tol = 1.0e-12;
        const double tolAbs = 1.0e-10;
        return (std::max(std::abs(f1/(std::abs(rhoe)+tolAbs)),std::abs(f2/(rho+tolAbs))) > tol)
                && (std::max(std::abs(f1),std::abs(f2)) > tolAbs);
    }

    /**
     * Newton iteration on the temperature for a given density and energy
     * density, starting from the present state.  Each step uses the pressure
     * that follows from the molar mass of the step before.  A full step can
     * jump across the range in which the gas dissociates and the iteration then
     * repeats a cycle of temperatures, so it is limited to 50 steps.
     *
     * @return false if the iteration has not converged
     */
    bool newtonDensityEnergy(const double rho, const double rhoe)
    {
        const int ns = m_thermo.nSpecies();
        const int max_iters = 50;

        double mw, h, cpeq, dfdt, dmwdt, f1, f2, dT;

        // Use the previous solution as the initial guess
        //m_thermo.equilibriumComposition(m_T, m_P, mp_X);
        m_thermo.speciesHOverRT(m_T, mp_h);
        mw = m_thermo.mixtureMw();

        h = 0.0;
        for (int i = 0; i < ns; ++i)
            h += mp_h[i]*mp_X[i];
        h *= RU*m_T;
        f1 = rhoe - rho*h/mw + m_P;
        f2 = rho - m_P*mw/(RU*m_T);

        int iter = 0;
        while (mismatchTooLarge(f1, f2, rho, rhoe)) {
            if (iter++ == max_iters)
                return false;

            // Compute df1/dT which is the main term
            m_thermo.speciesCpOverR(m_T, mp_cp);

            for (int i = 0; i < ns; ++i)
                mp_dxdt[i] = -mp_h[i] / m_T;
            m_thermo.equilSolver()->dXdg(mp_dxdt, mp_dxdt);

            cpeq = 0;
            for (int i = 0; i < ns; ++i)
                cpeq += mp_h[i]*mp_dxdt[i];
            cpeq *= m_T;
            for (int i = 0; i < ns; ++i)
                cpeq += mp_cp[i]*mp_X[i];
            cpeq *= RU;

            dmwdt = 0.0;
            for (int i = 0; i < ns; ++i)
                dmwdt += m_thermo.speciesMw(i)*mp_dxdt[i];

            dfdt = rho*(cpeq*mw - h*dmwdt)/(mw*mw);

            // Update T
            dT = -f1/dfdt;
            if (!std::isfinite(dT))
                return false; // The halving below would not end
            while (dT > m_T) dT *= 0.5; // prevent negative T
            m_T -= dT;

            // Update P (lagging Mwmix)
            m_P = rho*RU*m_T/mw;

            // Update the composition
            equilibrate(m_T, m_P);

            // Recompute f (and mw, h)
            m_thermo.speciesHOverRT(m_T, mp_h);
            mw = m_thermo.mixtureMw();

            h = 0.0;
            for (int i = 0; i < ns; ++i)
                h += mp_h[i]*mp_X[i];
            h *= RU*m_T;
            f1 = rhoe - rho*h/mw + m_P;
            f2 = rho - m_P*mw/(RU*m_T);
        }

        // A mismatch that is not a number also ends the loop
        return std::isfinite(f1) && std::isfinite(f2);
    }

    /**
     * Sets the equilibrium state at temperature T that has the density rho and
     * computes its energy mismatch f1 and density mismatch f2.  The pressure
     * follows from the molar mass, which in turn depends on the pressure, so
     * the two are iterated.  mw is the first guess of the molar mass and
     * returns its value.  scale is the size of the terms that f1 is the
     * difference of.
     *
     * @return false if pressure and molar mass do not become consistent
     */
    bool energyMismatch(
        const double T, const double rho, const double rhoe, double& mw,
        double& f1, double& f2, double& scale)
    {
        const int ns = m_thermo.nSpecies();

        double P = rho*RU*T/mw;
        bool consistent = false;
        for (int i = 0; i < 100 && !consistent; ++i) {
            equilibrate(T, P);
            mw = m_thermo.mixtureMw();
            const double P_new = rho*RU*T/mw;
            consistent = (std::abs(P_new - P) <= 1.0e-13*P_new);
            if (!consistent)
                P = P_new;
        }
        if (!consistent)
            return false;

        m_thermo.speciesHOverRT(T, mp_h);
        double h = 0.0;
        double h_abs = 0.0;
        for (int i = 0; i < ns; ++i) {
            h += mp_h[i]*mp_X[i];
            h_abs += std::abs(mp_h[i]*mp_X[i]);
        }
        h *= RU*T;
        f1 = rhoe - rho*h/mw + m_P;
        f2 = rho - m_P*mw/(RU*T);
        scale = std::abs(rhoe) + rho*h_abs*RU*T/mw + m_P;

        return std::isfinite(f1) && std::isfinite(f2);
    }

    /**
     * Finds the temperature for a given density and energy density without
     * the first guess having to be close.  At a fixed density the energy rises
     * with the temperature, so the energy mismatch has one change of sign.  The
     * search walks from T_start towards it, until it has one temperature that
     * is too cold and one that is too hot, and then narrows this interval by
     * false position with the Illinois rule.
     *
     * Near zero energy the enthalpy and pressure terms of the mismatch cancel
     * and its tolerance, which is relative to the energy, can be below their
     * rounding errors.  The interval then closes to two neighbouring numbers
     * first.  No better temperature exists then, and the state is accepted if
     * its mismatch is below 1e-12 of the size of these terms.
     *
     * @return false if no temperature from EQUIL_T_MIN to EQUIL_T_MAX is found
     */
    bool bracketDensityEnergy(
        const double rho, const double rhoe, const double T_start,
        const double* const p_X_start)
    {
        const double growth = 1.5;
        const int max_iters = 200;

        double mw = m_thermo.mixtureMwMole(p_X_start);
        double f2, scale;

        // A positive mismatch means that the temperature is too low
        double Ta = std::min(std::max(T_start, EQUIL_T_MIN), EQUIL_T_MAX);
        double fa;
        if (!energyMismatch(Ta, rho, rhoe, mw, fa, f2, scale))
            return false;
        if (!mismatchTooLarge(fa, f2, rho, rhoe))
            return true;

        double Tb, fb;
        while (true) {
            if ((fa > 0.0 && Ta >= EQUIL_T_MAX) || (fa < 0.0 && Ta <= EQUIL_T_MIN))
                return false;

            Tb = (fa > 0.0 ?
                std::min(Ta*growth, EQUIL_T_MAX) : std::max(Ta/growth, EQUIL_T_MIN));
            if (!energyMismatch(Tb, rho, rhoe, mw, fb, f2, scale))
                return false;
            if (!mismatchTooLarge(fb, f2, rho, rhoe))
                return true;
            if ((fa > 0.0) != (fb > 0.0))
                break;

            Ta = Tb;
            fa = fb;
        }

        // The solution is between Ta and Tb
        for (int iter = 0; iter < max_iters; ++iter) {
            const double T_low  = std::min(Ta, Tb);
            const double T_high = std::max(Ta, Tb);

            double Tc = Tb - fb*(Tb - Ta)/(fb - fa);
            if (!(Tc > T_low && Tc < T_high))
                Tc = 0.5*(Ta + Tb);
            if (!(Tc > T_low && Tc < T_high)) {
                // Neighbouring numbers.  The mixture is at Tb.
                return std::abs(fb) <= 1.0e-12*scale;
            }

            double fc;
            if (!energyMismatch(Tc, rho, rhoe, mw, fc, f2, scale))
                return false;
            if (!mismatchTooLarge(fc, f2, rho, rhoe))
                return true;

            // Illinois rule: an end that stays gets half its mismatch
            if ((fc > 0.0) != (fb > 0.0)) {
                Ta = Tb;
                fa = fb;
            } else {
                fa *= 0.5;
            }
            Tb = Tc;
            fb = fc;
        }

        return false;
    }

    /**
     * Sets the equilibrium state that a species list with liquid or solid
     * species has at temperature T, for the mass rho of all species in a unit
     * volume, and computes its energy mismatch f1, where rhoe is the energy of
     * all species in that volume.  The state is the equilibrium at given
     * temperature and density, in which a liquid or solid may be present next
     * to its vapour.  It has the density rho by construction, and its pressure
     * is that of the gas.  scale is the size of the terms that f1 is the
     * difference of.
     *
     * @return false if there is no equilibrium at this temperature and
     * density; the state and the three results are then left as they were
     */
    bool energyMismatchAllSpecies(
        const double T, const double rho, const double rhoe, double& f1,
        double& scale)
    {
        const int ns = m_thermo.nSpecies();

        // Publish the composition only after a successful solve
        std::vector<double> trial(ns);
        double P = 0.0;
        if (m_thermo.equilibriumCompositionAtDensity(
                T, rho, m_thermo.getDefaultComposition(), trial.data(),
                P).first < 0)
            return false;

        m_thermo.speciesHOverRT(T, mp_h);
        double h = 0.0;
        double h_abs = 0.0;
        double mw = 0.0;
        for (int i = 0; i < ns; ++i) {
            h += mp_h[i]*trial[i];
            h_abs += std::abs(mp_h[i]*trial[i]);
            mw += m_thermo.speciesMw(i)*trial[i];
        }
        h *= RU*T;

        // The energy is the enthalpy less the pressure times the volume of
        // the gas, which is the unit volume
        const double f = rhoe - rho*h/mw + P;
        if (!std::isfinite(f))
            return false;

        std::copy(trial.begin(), trial.end(), mp_X);
        m_T = m_Te = m_Tr = m_Tv = m_Tel = T;
        m_P = P;
        f1 = f;
        scale = std::abs(rhoe) + rho*h_abs*RU*T/mw + P;

        return true;
    }

    /**
     * Finds the temperature for a given density and energy density of a
     * species list with liquid or solid species, where both count all
     * species.  As in bracketDensityEnergy(), the search walks from T_start
     * until it has one temperature that is too cold and one that is too hot,
     * and narrows this interval by false position with the Illinois rule.
     * Three things differ from a gas.
     *
     * There may be no equilibrium at a trial temperature, above all beyond
     * the range of the data of a liquid or solid.  The walk then shortens its
     * step, and the narrowing moves its trial towards the temperature that it
     * evaluated last.
     *
     * Where one liquid or solid replaces another, the energy makes a step.
     * The interval then closes to two neighbouring numbers on the step, and
     * an energy inside the step is refused.
     *
     * The fits of the data of one species also meet with a step, which is
     * near 1e-9 of the enthalpy and seldom above 1e-8.  Between two
     * neighbouring numbers a mismatch below 1e-8 of the size of its terms is
     * therefore accepted.
     *
     * @return false if no temperature from EQUIL_T_MIN to EQUIL_T_MAX is found
     */
    bool searchDensityEnergyAllSpecies(
        const double rho, const double rhoe, const double T_start)
    {
        const double growth_max = 1.5;
        const double growth_min = 1.0 + 1.0e-4;
        const double step_tol = 1.0e-8;
        const int max_iters = 200;

        double scale;

        // A positive mismatch means that the temperature is too low.  If
        // there is no equilibrium at the first temperature, one near it is
        // taken, on either side in turn.
        double Ta = std::min(std::max(T_start, EQUIL_T_MIN), EQUIL_T_MAX);
        double fa;
        bool started = energyMismatchAllSpecies(Ta, rho, rhoe, fa, scale);
        for (int i = 1; i <= 10 && !started; ++i) {
            const double shift = std::pow(1.02, (i+1)/2);
            Ta = std::min(std::max(
                (i % 2 ? T_start*shift : T_start/shift), EQUIL_T_MIN),
                EQUIL_T_MAX);
            started = energyMismatchAllSpecies(Ta, rho, rhoe, fa, scale);
        }
        if (!started)
            return false;
        if (!mismatchTooLarge(fa, 0.0, rho, rhoe))
            return true;

        double growth = growth_max;
        double Tb, fb;
        for (int iter = 0; ; ++iter) {
            if (iter == max_iters)
                return false;
            if ((fa > 0.0 && Ta >= EQUIL_T_MAX) || (fa < 0.0 && Ta <= EQUIL_T_MIN))
                return false;

            Tb = (fa > 0.0 ?
                std::min(Ta*growth, EQUIL_T_MAX) : std::max(Ta/growth, EQUIL_T_MIN));
            if (!energyMismatchAllSpecies(Tb, rho, rhoe, fb, scale)) {
                // No equilibrium there: a shorter step from Ta
                growth = std::sqrt(growth);
                if (growth < growth_min)
                    return false;
                continue;
            }
            if (!mismatchTooLarge(fb, 0.0, rho, rhoe))
                return true;
            if ((fa > 0.0) != (fb > 0.0))
                break;

            Ta = Tb;
            fa = fb;
            growth = std::min(growth*growth, growth_max);
        }

        // The solution, or a step, is between Ta and Tb.  The mixture is at
        // Tb, the temperature evaluated last.
        for (int iter = 0; iter < max_iters; ++iter) {
            const double T_low  = std::min(Ta, Tb);
            const double T_high = std::max(Ta, Tb);

            double Tc = Tb - fb*(Tb - Ta)/(fb - fa);
            if (!(Tc > T_low && Tc < T_high))
                Tc = 0.5*(Ta + Tb);
            if (!(Tc > T_low && Tc < T_high)) {
                // Neighbouring numbers
                return std::abs(fb) <= step_tol*scale;
            }

            double fc;
            for (int tries = 0;
                 !energyMismatchAllSpecies(Tc, rho, rhoe, fc, scale); ++tries) {
                // No equilibrium there: halfway towards Tb
                Tc = 0.5*(Tc + Tb);
                if (tries == 20 || !(Tc > T_low && Tc < T_high))
                    return false;
            }
            if (!mismatchTooLarge(fc, 0.0, rho, rhoe))
                return true;

            // Illinois rule: an end that stays gets half its mismatch
            if ((fc > 0.0) != (fb > 0.0)) {
                Ta = Tb;
                fa = fb;
            } else {
                fa *= 0.5;
            }
            Tb = Tc;
            fb = fc;
        }

        return false;
    }

    /**
     * Returns to a state that was valid before.  The equilibrium solver is set
     * back as well, because derivatives are taken from its last solution.
     */
    void restoreState(const double T, const double P, const double* const p_X)
    {
        const int ns = m_thermo.nSpecies();

        try {
            std::vector<double> elements(m_thermo.nElements());
            std::vector<double> trial(ns);
            m_thermo.convert<X_TO_XE>(p_X, elements.data());

            // A liquid or solid next to its vapour is no answer at given
            // pressure.  Such a state is solved again at the mass that all
            // its species have in the volume of its gas.
            double gas = 0.0, mass = 0.0;
            for (int i = 0; i < ns; ++i) {
                if (i < m_thermo.nGas())
                    gas += p_X[i];
                mass += m_thermo.speciesMw(i)*p_X[i];
            }

            if (m_thermo.nGas() < ns && gas > 0.0) {
                double P_trial;
                m_thermo.equilibriumCompositionAtDensity(
                    T, P*mass/(RU*T*gas), elements.data(), trial.data(),
                    P_trial);
            } else {
                m_thermo.equilSolver()->equilibrate(
                    T, P, elements.data(), trial.data());
            }
        } catch (const Error&) {
            // The state itself is restored in any case
        }

        if (p_X != mp_X)
            std::copy(p_X, p_X+ns, mp_X);
        m_T = m_Te = m_Tr = m_Tv = m_Tel = T;
        m_P = P;
    }

    double* mp_h;
    double* mp_work;
    double* mp_cp;
    double* mp_dxdt;
};

// Register the state model
Utilities::Config::ObjectProvider<
    EquilStateModel, StateModel> equil_sm("Equil");

/**
 * @ingroup statemodels
 *
 * This class is just provided for backward compatibility purposes and may be
 * removed in the future.  Use the EquilStateModel instead which is more general
 * and will continue to be maintained in the future.
 *
 * @see EquilStateModel
 */
class EquilTPStateModel : public EquilStateModel
{
public:
     EquilTPStateModel(const Thermodynamics& thermo)
         : EquilStateModel(thermo)
     { }

     /**
      * Sets the state of the equilibrium mixture given temperature and pressure.
      */
     virtual void setState(
         const double* const p_T, const double* const p_P, const int vars = 1)
     {
          //assert(vars == 1);
          EquilStateModel::setState(p_P, p_T, 1);
     }
};

// Register the state model
Utilities::Config::ObjectProvider<
    EquilTPStateModel, StateModel> equiltp_sm("EquilTP");


    } // namespace Thermodynamics
} // namespace Mutation
