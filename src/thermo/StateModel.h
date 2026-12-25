/**
 * @file StateModel.h
 *
 * @brief Definition of the StateModel class.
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

#ifndef THERMO_STATE_MODEL_H
#define THERMO_STATE_MODEL_H


#include <cmath>
#include <limits>
#include "Kinetics.h"
#include "TransferModel.h"

namespace Mutation {
    namespace Thermodynamics {

class Thermodynamics;
class Transport;

/**
 * @defgroup statemodels State Models
 * List of available State Models.
 * @{
 */

/**
 * Base class for all state models.  A mixture state is completely determined
 * when enough thermodynamic values are combined with the mixture composition
 * such that all other mixture quantities can be successfully determined.  For 
 * example, with a simple mixture modeled in thermal equilibrium, the mixture
 * temperature, pressure, and species mole fractions are enough to fully
 * determine all other mixture quantities.
 *
 * A state model describes how a particular mixture is to be modeled.  For
 * example, a mixture could be modeled using a single temperature or multiple
 * temperatures that represent the various energy modes in the mixture.  This
 * base class provides the framework for defining new state models.
 *
 * @todo making mp_X and a EigenVector
 *
 */
class StateModel
{
public:

    typedef const Thermodynamics& ARGS;
    
    /// Returns name of this type.
    static std::string typeName() { return "StateModel"; }

    /**
     * Constructor initializes state.
     *
     * @param thermo - thermodynamic object
     * @param nenergy -number of energy equations
     * @param nmass - number od mass equations
     */
    StateModel(ARGS thermo, const int nenergy, const int nmass)
        : m_thermo(thermo), m_nenergy(nenergy), m_nmass(nmass)
    {
        m_T = m_Tr = m_Tv = m_Tel = m_Te = 300.0;
        m_P = 0.0;
        m_B = 0.0;
        mp_X = new double [m_thermo.nSpecies()];
        for (int i = 0; i < thermo.nSpecies(); ++i)
            mp_X[i] = 0.0;
    }
    
    /**
     * Destructor.
     */
    virtual ~StateModel()
    {
        // Delete data pointers
        delete [] mp_X;

        // Delete transfer models
        for (int i = 0; i < m_transfer_models.size(); ++i)
            delete m_transfer_models[i].second;
    }
    
    /**
     * Returns the number of energy equations represented by this StateModel.
     */
    inline int nEnergyEqns() const { return m_nenergy; }

    /**
     * Returns the number of mass equations represented by this StateModel.
     */
    inline int nMassEqns() const { return m_nmass; }

    /**
     * Abstract method to set the state of the mixture which is dependent on the
     * type of the concrete StateModel class.
     *
     * @param p_mass - The "mass" vector (depends on concrete class)
     * @param p_energy - The "energy" vector (depends on concrete class)
     * @param vars - Index representing which variable set is given in the mass
     * and energy vectors
     */
    virtual void setState(
        const double* const p_mass, const double* const p_energy,
        const int vars = 0) = 0;
    
    /**
     * Sets the current magnitude of the magnetic field in teslas.
     */
    void setBField(const double B) {
        m_B = B;
    }

    /**
     * Gets the magnitude of the magnetic field in teslas.
     */
    double getBField() const {
        return m_B;
    }

    /**
     * Returns the mixture translational temperature.
     */
    inline double T() const {
        return m_T;
    }
    
    /**
     * Returns the mixture vibrational temperature.
     */
    inline double Tv() const {
        return m_Tv;
    }
    
    /**
     * Returns the mixture electron temperature.
     */
    inline double Te() const {
        return m_Te;
    }
    
    /**
     * Returns the mixture rotational temperature.
     */
    inline double Tr() const {
        return m_Tr;
    }
    
    /**
     * Returns the mixture electronic temperature.
     */
    inline double Tel() const {
        return m_Tel;
    }
    
    /**
     * Returns the mixture static pressure.
     */
    inline double P() const {
        return m_P;
    }
    
    /**
     * @brief Sets the mixture to an equilibrium state at the given temperature and
     * pressure. The elemental mole fractions may also be given, otherwise, the
     * default mole fractions are used.
     *
     * @param T - temperature
     * @param P - pressure
     * @param p_Xe - "vector" for the elemental mole fractions
     */
    void equilibrate(double T, double P, double* const p_Xe = NULL)
    {
        const double* elements = p_Xe ? p_Xe : m_thermo.getDefaultComposition();
        // Publish the composition only after a successful solve.
        Eigen::VectorXd trial(m_thermo.nSpecies());
        const auto status = m_thermo.equilSolver()->equilibrate(
            T, P, elements, trial.data());
        if (status.first < 0)
            throw Error("Equilibrium failure") << "T = " << T << " K, P = " << P << " Pa";
        std::copy(trial.data(), trial.data()+trial.size(), mp_X);

        // Set the temperature and pressure
        m_T = m_Te = m_Tr = m_Tv = m_Tel = T;
        m_P = P;
    }

    /**
     * Fills an array of the temperatures represented by this StateModel.
     */
    virtual void getTemperatures(double* const p_T) const {
        throw NotImplementedError("StateModel::getTemperatures()");
    }

    /**
     * Returns a vector of length n_species times n_energies with each corresponding
	 * energy per unit mass.  The first n_species values correspond to the total energy
	 * vector.  The remaining n_species vectors correspond to the additional energy modes.
     */
    virtual void getEnergiesMass(double* const p_e) {
        throw NotImplementedError("StateModel::getEnergiesMass()");
    }
    
    /**
     * Returns a vector of length n_species times n_energies with each corresponding
	 * enthalpy per unit mass.  The first n_species values correspond to the total enthalpy
	 * vector.  The remaining n_species vectors correspond to the additional energy modes.
     */
    virtual void getEnthalpiesMass(double* const p_h) {
        throw NotImplementedError("StateModel::getEnthalpiesMass()");
    }
    
    /**
     * Returns a vector of length n_species times n_energies with each corresponding
	 * cp per unit mass.  Each n_species vector corresponds to a temperature in the state
     * model. The first one is associated with the heavy particle translational temperature. 
     */
    
    virtual void getCpsMass(double* const p_Cp){
        throw NotImplementedError("StateModel::getCpsMass()");
    }

    /**
     * Returns a vector of length n_species times n_energies with each corresponding
	 * cp per unit mass.  Each n_species vector corresponds to a temperature in the state
     * model. The first one is associated with the heavy particle translational temperature. 
     */
    
    virtual void getCvsMass(double* const p_Cp){
        throw NotImplementedError("StateModel::getCvsMass()");
    }

	/**
	 * Assigns a unique temperature to each energy mode.
     */
    virtual void getTagModes(int* const p_tag) {
        throw NotImplementedError("StateModel::getTagModes()");
    }

    /**
     * Returns the species mole fractions.
     */
    inline const double* const X() const {
        return mp_X;
    }
    
    /**
     * Initializes the energy transfer terms that will be used by each State Model.
     */
    virtual void initializeTransferModel(Mutation::Mixture& mix) {}
    
    /**
     * This function provides the total energy transfer source terms
     *
     * @todo loop over all energy equations making the source term
     * for the total energy equal to zero
     */
    virtual void energyTransferSource(double* const p_omega)
    {
        for (int i = 0; i < m_nenergy-1; ++i)
            p_omega[i] = 0.0;

        for (int i = 0; i < m_transfer_models.size(); ++i)
            p_omega[m_transfer_models[i].first] +=
                m_transfer_models[i].second->source();
    }
    
protected:
    /**
    * @todo add a removeTransferTerm for the case wehen the
    * source term is negative, e.g, solving Vibrational
    * and Electronic energy equations
    */
    void addTransferTerm(int i, Mutation::Transfer::TransferModel* p_term)
    {
        assert(i >= 0);
        assert(i < m_nenergy-1);
        m_transfer_models.push_back(std::make_pair(i, p_term));
    }

    /**
     * Solves the general form of an energy equation
     * \f[ f(T) = T \left[\sum_i \tilde{\rho}_i \left(\frac{H_i(T)}{R_uT}\right)
     *            + \alpha\right] - \frac{\rho e}{R_u} = 0 \f]
     * for the temperature given the \f$C_{p,i}/R_u\f$ and \f$H_i/R_uT\f$
     * function providers using a Newton-Rhapson iterative procedure.  This
     * function assumes that the mp_X array is filled with the species molar
     * densities (concentrations) prior to being called. The convergence
     * criteria for the Newton iterations is taken to be
     * \f[ |f(T)| < \epsilon_r\left|\frac{\rho e}{R_u}\right| + \epsilon_a \f]
     * where \f$\epsilon_a\f$ and \f$\epsilon_r\f$ are absolute and relative
     * tolerances respectively.  Note that if the total energy equation is
     * being solved, \f$\alpha\f$ should be set to the negative mixture
     * concentration, \f$-\sum \tilde{\rho}_i\f$. For internal energy equations,
     * \f$\alpha = 0\f$.
     *
     * @param cp        class providing species specific heats
     * @param h         class providing species enthalpies
     * @param rhoe      value of \f$\rho e\f$
     * @param T         initial guess on input, output is the solution
     * @param p_work    work array, at least number of species long
     * @param alpha     arbitrary temperature coefficient in energy equation
     * @param atol      absolute tolerance, \f$\epsilon_a\f$, on \f$f\f$
     * @param rtol      relative tolerance, \f$\epsilon_r\f$, on \f$f\f$
     * @param max_iters maximum number of iterations (warns user if exceeded)
     *
     * @param concentrations optional trial molar densities in place of mp_X
     * @param residual optional final energy mismatch in J/m³
     * @return true only on convergence at or above 50 K
     */
    template <typename CpProvider, typename HProvider>
    bool getTFromRhoE(
        const CpProvider& cp,
        const HProvider& h,
        const double rhoe,
        double& T,
        double* const p_work,
        const double alpha = 0.0,
        const double atol = 1.0e-12,
        const double rtol = 1.0e-12,
        const int max_iters = 100,
        const double* concentrations = nullptr,
        double* residual = nullptr)
    {
        const int ns = m_thermo.nSpecies();
        const double* c = concentrations ? concentrations : mp_X;
        const double target = rhoe/RU;
        const double tol = rtol*std::abs(target) + atol;
        const double floor = 50.;
        double lower = floor, upper = std::numeric_limits<double>::infinity();
        double previous = std::numeric_limits<double>::infinity();
        bool floorChecked = false;
        if (!std::isfinite(target)) return false;
        if (!std::isfinite(T) || T < floor) T = floor;

        // At fixed composition positive heat capacity makes energy increasing.
        // Retain a bracket as soon as the residual changes sign.
        for (int iter = 0; iter <= max_iters; ++iter) {
            h(T, p_work);
            double f = alpha;
            double magnitude = std::abs(alpha);
            for (int i = 0; i < ns; ++i) {
                const double term = c[i]*p_work[i];
                magnitude += std::abs(term);
                f += term;
            }
            f = T*f - target;
            if (residual) *residual = f*RU;
            if (!std::isfinite(f)) return false;
            // Near zero internal energy the enthalpy and pressure terms
            // cancel. Bound summation roundoff using their unsigned scale.
            const double roundoff = (ns+4)*std::numeric_limits<double>::epsilon()
                                  * magnitude*T;
            if (!std::isfinite(roundoff)) return false;
            if (std::abs(f) <= std::max(tol, roundoff)) return true;
            if (iter == max_iters || (T == floor && f > 0.)) return false;

            if (T == floor) floorChecked = true;
            if (f > 0.) upper = T;
            else lower = T;
            cp(T, p_work);
            double fp = alpha;
            for (int i = 0; i < ns; ++i)
                fp += c[i]*p_work[i];

            // Around a peak of the heat capacity Newton can alternate between
            // two points inside the interval. Solves of up to 20 iterations
            // are not affected by this test.
            const bool stalled = iter >= 20 && std::abs(f) > .5*previous;
            previous = std::abs(f);

            // Probe the lower bound directly on undershoot. Once bracketed,
            // bisect if Newton would leave the interval or cannot progress.
            double next = T;
            if (fp > 0. && std::isfinite(fp)) next = T - f/fp;
            if (next <= floor && lower == floor && !floorChecked)
                next = floor;
            else if (stalled || !std::isfinite(next) || next <= lower || next >= upper)
                next = std::isfinite(upper) ? lower + .5*(upper-lower) : 2.*T;
            if (!std::isfinite(next) || next == T) return false;
            T = next;
        }
        return false;
    }

protected:

    const Thermodynamics& m_thermo;
    const int m_nenergy;
    const int m_nmass;
    
    double m_T;
    double m_Tv;
    double m_Tr;
    double m_Tel;
    double m_Te;
    double m_P;
    double m_B;
    
    double* mp_X;
    

    std::vector< std::pair<int, Mutation::Transfer::TransferModel*> >
        m_transfer_models;
private:


}; // class StateModel

/// @}

    } // namespace Thermodynamics
} // namespace Mutation

#endif // THERMO_STATE_MODEL_H

