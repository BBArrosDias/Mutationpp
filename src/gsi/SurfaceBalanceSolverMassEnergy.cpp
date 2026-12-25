/**
 * @file SurfaceBalanceSolverMassEnergy.cpp
 *
 * @brief Class which solves the mass balance and total energy
 * for an interface.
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


#include "Errors.h"
#include "NewtonSolver.h"
#include "Thermodynamics.h"
#include "Transport.h"
#include "Utilities.h"

#include "DiffusionVelocityCalculator.h"
#include "GasFourierHeatFluxCalculator.h"
#include "MassBlowingRate.h"
#include "SolidProperties.h"
#include "Surface.h"
#include "SurfaceChemistry.h"
#include "SurfaceNewtonStep.h"
#include "SurfaceRadiation.h"
#include "SurfaceState.h"

#include <algorithm>
#include <limits>

using namespace Mutation::Utilities::Config;

namespace Mutation {
    namespace GasSurfaceInteraction {

class SurfaceBalanceSolverMassEnergy :
    public Surface,
    public Mutation::Numerics::NewtonSolver<
        Eigen::VectorXd, SurfaceBalanceSolverMassEnergy>
{
public:
    SurfaceBalanceSolverMassEnergy(ARGS args)
        : m_thermo(args.s_thermo),
          m_surf_state(args.s_surf_state),
          mp_surf_chem(NULL),
          mp_surf_rad(NULL),
          mp_diff_vel_calc(NULL),
          mp_mass_blowing_rate(NULL),
          m_ns(m_thermo.nSpecies()),
          m_nT(m_thermo.nEnergyEqns()),
          m_nE(1),
          m_neqns(m_ns+m_nE),
          m_ns_T(m_ns+m_nT),
          mv_wdot(m_ns),
          mv_rhoi(m_ns),
          mv_hi(m_ns*m_nT),
          mv_Vdiff(m_ns),
          mv_J(m_ns),
          mv_X(m_ns_T),
          mv_dX(m_ns_T),
          mv_f(m_neqns),
          mv_f_unpert(m_neqns),
          m_jac(m_neqns, m_neqns),
          m_tol(1.e-12),
          m_pert_m(1.e-2),
          m_pert_T(1.e0),
          pos_E(m_ns),
          pos_T_trans(0),
          m_phi(m_surf_state.solidProps().getPhiRatio()),
          m_h_v(m_surf_state.solidProps().getEnthalpyVirginMaterial()),
          set_state_with_rhoi_T(1),
          mv_surf_reac_rates(m_ns),
          is_surf_in_thermal_eq(true),
          is_gas_rad_on(false),
          m_has_electrons(m_thermo.hasElectrons()),
          mv_charge(Eigen::VectorXd::Zero(m_ns)),
          m_net_charge(0.),
          m_excess(0.),
          m_heat(0.)
    {
        // Initializing surface chemistry
        mp_surf_chem = new SurfaceChemistry(
            m_thermo,
            args.s_transport,
            args.s_gsi_mechanism,
            args.xml_surf_chem,
            m_surf_state);

        // DiffusionVelocityCalculator
        mp_diff_vel_calc = new DiffusionVelocityCalculator(
            m_thermo, args.s_transport);
        // GasFourierHeatFluxCalculator
        mp_gas_heat_flux_calc = new GasFourierHeatFluxCalculator(
            m_thermo, args.s_transport);

        // Impose thermal equilibrium on the surface
        args.xml_feats.getAttribute(
            "surface_in_thermal_equil", is_surf_in_thermal_eq, false);

        // MassBlowingRate
        DataMassBlowingRate data_mass_blowing_rate = {m_thermo, *mp_surf_chem};
        const std::string s_mass_blowing = "isOn";
        mp_mass_blowing_rate = Factory<MassBlowingRate>::create(
            s_mass_blowing, data_mass_blowing_rate);

        // Surface Radiation
        if (args.xml_surf_rad.tag() == "surface_radiation"){
            args.xml_feats.getAttribute(
                "gas_radiation", is_gas_rad_on, false);
            mp_surf_rad = new SurfaceRadiation(
                m_thermo, args.xml_surf_rad, m_surf_state, is_gas_rad_on);
        }

        // Species 0 is the electron if there is one
        if (m_has_electrons)
            for (int i = 0; i < m_ns; ++i)
                mv_charge(i) = m_thermo.speciesCharge(i)/QE;

        // Setup NewtonSolver
        setMaxIterations(5);
        setWriteConvergenceHistory(false);
        setEpsilon(m_tol);
    }

//=============================================================================

    ~SurfaceBalanceSolverMassEnergy()
    {
        if (mp_surf_chem != NULL) { delete mp_surf_chem; }
        if (mp_surf_rad != NULL) { delete mp_surf_rad; }
        if (mp_diff_vel_calc != NULL) { delete mp_diff_vel_calc; }
        if (mp_gas_heat_flux_calc != NULL) { delete mp_gas_heat_flux_calc; }
        if (mp_mass_blowing_rate != NULL) { delete mp_mass_blowing_rate; }
    }

//=============================================================================

    void computeSurfaceReactionRates(Eigen::VectorXd& v_surf_reac_rates)
    {
        errorSurfaceStateNotSet();

        v_surf_reac_rates.setZero();
        if (mp_surf_chem != NULL)
            mp_surf_chem->surfaceReactionRates(v_surf_reac_rates);
    }

//=============================================================================

    Eigen::VectorXd computeSurfaceReactionRatesPerReaction()
    {
        const int nr = nSurfaceReactions();
        Eigen::VectorXd v_wrk(nr);

        if (mp_surf_chem != NULL && nr > 0){
            mp_surf_chem->surfaceReactionRatesPerReaction(v_wrk);
        }
        return v_wrk;
    }

//=============================================================================

    int nSurfaceReactions()
    {
        if (mp_surf_chem != NULL)
            return mp_surf_chem->nSurfaceReactions();

        return 0;
    }

//=============================================================================

    void setDiffusionModel(
        const Eigen::VectorXd& v_x_edge, const double& dx)
    {
        mp_diff_vel_calc->setDiffusionModel(v_x_edge, dx);
    }

//=============================================================================

    void setGasFourierHeatFluxModel(
        const Eigen::VectorXd& v_T_edge, const double& dx){
        mp_gas_heat_flux_calc->setGasFourierHeatFluxModel(v_T_edge, dx);
    }

//=============================================================================

    void setGasRadHeatFlux(const double& gas_rad_heat_flux)
    {
        if (mp_surf_rad != NULL)
            mp_surf_rad->gasRadiativeHeatFlux(gas_rad_heat_flux);
    }

//=============================================================================

    bool solveSurfaceBalance()
    {
        // errorUninitializedDiffusionModel
        errorSurfaceStateNotSet();

    	// Getting the state
        mv_rhoi = m_surf_state.getSurfaceRhoi();
        mv_X.tail(m_nT) = m_surf_state.getSurfaceT();

        // Impose equilibrium
        if (is_surf_in_thermal_eq)
            mv_X.tail(m_nT-1).setConstant(mv_X(pos_E));

        saveUnperturbedPressure(mv_rhoi, mv_X.tail(m_nT));

        // Changing to the solution variables
        computeMoleFracfromPartialDens(mv_rhoi, mv_X.tail(m_nT), mv_X);
        applyTolerance(mv_X);

        // Solving
        const bool converged = solve(mv_X) && isBalanced();

        applyTolerance(mv_X);
        computePartialDensfromMoleFrac(
            mv_X.head(m_ns), mv_X.tail(m_nT), mv_rhoi);

        // Setting the state again
        m_surf_state.setSurfaceState(
            mv_rhoi.data(), mv_X.tail(m_nT).data(), set_state_with_rhoi_T);

        // A refused step leaves the gas at the last state of the derivatives
        if (!converged)
            m_thermo.setState(
                mv_rhoi.data(), mv_X.tail(m_nT).data(), set_state_with_rhoi_T);

        return converged;
    }

//==============================================================================

    void setIterationsSurfaceBalance(const int& iter){ setMaxIterations(iter); }

//==============================================================================

    void setWriteConvergenceSurfaceBalance(const bool flag)
    {
        setWriteConvergenceHistory(flag);
    }

//==============================================================================

    void setConvergenceToleranceSurfaceBalance(const double& tol)
    {
        setEpsilon(tol);
    }

//==============================================================================

    double massBlowingRate()
    {
        if (mp_surf_chem != NULL)
            return mp_mass_blowing_rate->computeBlowingFlux();
        return 0.;
    }

//==============================================================================

    double radiativeHeatFlux()
    {
        if (mp_surf_rad != NULL)
            return mp_surf_rad->surfaceNetRadiativeHeatFlux();
        return 0.;
    }

//==============================================================================

    double surfaceEmissivity()
    {
        if (mp_surf_rad != NULL)
            return mp_surf_rad->surfaceEmissivity();
        return 0.;
    }

//==============================================================================

    void updateFunction(Eigen::VectorXd& v_X)
    {
        applyTolerance(v_X);
        setNeutral(v_X.head(m_ns));
        // Comment: (+) If flux enters the volume.
        // Assuming the normal vector of the surface to be pointing from the
        // solid to the gas phase.
        mv_f.setZero();

    	// Setting Initial Gas and Surface State;
         computePartialDensfromMoleFrac(
            v_X.head(m_ns), v_X.tail(m_nT), mv_rhoi);

        m_thermo.setState(
            mv_rhoi.data(), v_X.tail(m_nT).data(), set_state_with_rhoi_T);
        m_surf_state.setSurfaceState(
            mv_rhoi.data(), v_X.tail(m_nT).data(), set_state_with_rhoi_T);

        // Diffusion Fluxes
        if (mp_diff_vel_calc->hasDirectFluxes())
            mp_diff_vel_calc->computeDiffusionFluxes(v_X.head(m_ns), mv_J);
        else {
            mp_diff_vel_calc->computeDiffusionVelocities(
                v_X.head(m_ns), mv_Vdiff);
            applyTolerance(mv_Vdiff);
            mv_J = mv_rhoi.cwiseProduct(mv_Vdiff);
        }
        mv_f.head(m_ns) += mv_J;

        // Chemical Production Rates
        computeSurfaceReactionRates(mv_surf_reac_rates);
        mv_f.head(m_ns) -= mv_surf_reac_rates;

        // Blowing flux
        double mass_blow = mp_mass_blowing_rate->computeBlowingFlux(
            mv_surf_reac_rates);
        mv_f.head(m_ns) += mv_rhoi*mass_blow/mv_rhoi.sum();

        // Energy
        m_thermo.getEnthalpiesMass(mv_hi.data());
        double hmix = m_thermo.mixtureHMass();

        const double conduction =
            mp_gas_heat_flux_calc->computeGasFourierHeatFlux(v_X.tail(m_nT));
        mv_f(pos_E) += mv_hi.head(m_ns).dot(mv_J);
        mv_f(pos_E) += conduction;
        mv_f(pos_E) += hmix*mass_blow;
        m_heat = mv_hi.head(m_ns).cwiseAbs().dot(mv_J.cwiseAbs()) +
            std::abs(conduction) + std::abs(hmix*mass_blow);

        // Radiation
        if (mp_surf_rad != NULL) {
            const double radiation = mp_surf_rad->surfaceNetRadiativeHeatFlux();
            mv_f(pos_E) -= radiation;
            m_heat += std::abs(radiation);
        }
    }

//==============================================================================

    // The size of the last step does not prove that the balances hold. Where the
    // heat conductivity diverges, the derivatives are so large that the step can
    // vanish away from the solution. Uses the fluxes of the last evaluation.
    bool isBalanced() const
    {
        const double tol = 1.e-6;      // relative to the fluxes
        const double min_mass = 1.e-8; // negligible mass flux in kg/m^2-s
        const double min_heat = 1.e-2; // negligible heat flux in W/m^2

        const double mass = mv_J.lpNorm<Eigen::Infinity>() +
            mv_surf_reac_rates.lpNorm<Eigen::Infinity>();
        return mv_f.head(m_ns).lpNorm<Eigen::Infinity>() <= tol*mass + min_mass &&
            std::abs(mv_f(pos_E)) <= tol*m_heat + min_heat;
    }

//==============================================================================

    void updateJacobian(Eigen::VectorXd& v_X)
    {
        // Perturbing Mass
        mv_f_unpert = mv_f;
        m_net_charge = mv_charge.dot(v_X.head(m_ns));
        m_excess = v_X.head(m_ns).sum() - 1.;

        const int first = m_has_electrons ? 1 : 0;
        m_jac.leftCols(first).setZero();
        for (int i_ns = first; i_ns < m_ns; i_ns++){
            double X_unpert = v_X(i_ns);
            double pert = perturbation(X_unpert, m_pert_m);
            v_X(i_ns) += pert;

            updateFunction(v_X);

            // Update Jacobian column
            m_jac.col(i_ns) = (mv_f-mv_f_unpert) / pert;

            // Unperturb mole fractions
            v_X(i_ns) = X_unpert;
        }
        setNeutral(v_X.head(m_ns));

        // Perturbing Energy
        double T_pert = m_pert_T;
        double X_unpert = v_X(pos_E);
        v_X(pos_E) += T_pert;
        if (is_surf_in_thermal_eq)
            v_X.tail(m_nT-1).setConstant(v_X(pos_E));

        updateFunction(v_X);
        m_jac.col(pos_E) = (mv_f-mv_f_unpert) / T_pert;

        v_X(pos_E) = X_unpert;
        if (is_surf_in_thermal_eq)
            v_X.tail(m_nT-1).setConstant(v_X(pos_E));
    }

//==============================================================================

    Eigen::VectorXd& systemSolution()
    {
        // Factorizing a system with NaN can give a zero step, which would count
        // as converged.
        if (!mv_f_unpert.allFinite() || !m_jac.allFinite()) {
            mv_dX.setConstant(std::numeric_limits<double>::quiet_NaN());
            return mv_dX;
        }

        // Two-temperature gases without ions keep the original treatment
        const bool is_balanced =
            m_has_electrons || mp_diff_vel_calc->hasDirectFluxes();
        double a = m_jac.topLeftCorner(m_ns, m_ns).diagonal().maxCoeff();
        if (is_balanced) {
            // The step also returns the sum of the mole fractions to one, which
            // keeps the pressure
            a = m_jac.topLeftCorner(m_ns, m_ns).diagonal().cwiseAbs().maxCoeff();
            mv_f_unpert.head(m_ns).array() += a*m_excess;
        }
        m_jac.topLeftCorner(m_ns, m_ns) += a*Eigen::MatrixXd::Ones(m_ns,m_ns);
        if (m_has_electrons) {
            // Neutrality replaces the redundant electron balance
            mv_f_unpert(0) = a*m_net_charge;
            m_jac.row(0).setZero();
            m_jac.row(0).head(m_ns) = a*mv_charge.transpose();
        }
        if (is_balanced) {
            // The energy balance (W/m^2) can exceed the mass balances (kg/m^2-s),
            // above all those of trace ions, by more than the precision. The
            // factorization would then regard one of them as zero and the step
            // could vanish away from the solution.
            for (int i = 0; i < m_neqns; ++i) {
                const double size = m_jac.row(i).lpNorm<Eigen::Infinity>();
                if (size > 0.) {
                    m_jac.row(i) /= size;
                    mv_f_unpert(i) /= size;
                }
            }
        }
        const Eigen::FullPivLU<Eigen::MatrixXd> lu(m_jac);
        mv_dX.head(m_neqns) = lu.solve(mv_f_unpert);
        keepWarming(lu);

        if(!is_surf_in_thermal_eq)
            mv_dX.tail(m_nT-1).setConstant(0.);
        else
            mv_dX.tail(m_nT-1).setConstant(mv_dX(pos_E));

        // The steps balance each other. Without the small ones that of the major
        // species stays above the tolerance and repeats for ever.
        if (!is_balanced)
            applyTolerance(mv_dX);

        return mv_dX;
    }
//==============================================================================

    // Far below its solution a wall receives more heat the warmer it gets,
    // because the conductivity of the gas grows. Newton's method then cools a
    // wall which receives more heat than it gives off. It ends at the lowest
    // temperature or at a false solution where the conductivity vanishes. Such a
    // step is replaced by an equal one upward, at most doubling the temperature.
    // The step of the mole fractions still solves the linearized mass balances.
    void keepWarming(const Eigen::FullPivLU<Eigen::MatrixXd>& lu)
    {
        const double cooling = mv_dX(pos_E);
        if (!(cooling > 0.))
            return;

        // Response to a unit of net heat. Its temperature is positive if the net
        // heat grows with the temperature of the wall.
        const Eigen::VectorXd unit =
            lu.solve(Eigen::VectorXd::Unit(m_neqns, pos_E));
        if (!(unit(pos_E) > 0.))
            return;

        const double warming = std::min(cooling, mv_X(pos_E));
        mv_dX.head(m_neqns) -= (cooling + warming)/unit(pos_E)*unit;
    }

//==============================================================================

    bool applyStep(Eigen::VectorXd& v_X, const Eigen::VectorXd& v_dX)
    {
        return applySurfaceNewtonStep(v_X, v_dX, m_ns, m_tol);
    }

//==============================================================================

    double norm() {
        return mv_dX.lpNorm<Eigen::Infinity>();
        // return mv_f.lpNorm<Eigen::Infinity>();
    }

//==============================================================================
private:
    void saveUnperturbedPressure(
        const Eigen::VectorXd& v_rhoi, const Eigen::VectorXd& v_T)
    {
        m_thermo.setState(
            v_rhoi.data(), v_T.data(), set_state_with_rhoi_T);
        m_Psurf = m_thermo.P();
    }
//==============================================================================

    void computeMoleFracfromPartialDens(
        const Eigen::VectorXd& v_rhoi, const Eigen::VectorXd& v_T,
        Eigen::VectorXd& v_xi)
    {
        m_thermo.setState(
            v_rhoi.data(), v_T.data(), set_state_with_rhoi_T);
        v_xi.head(m_ns) = Eigen::Map<const Eigen::VectorXd>(
            m_thermo.X(), m_ns);
    }
//==============================================================================

    void computePartialDensfromMoleFrac(
        const Eigen::VectorXd& v_xi, const Eigen::VectorXd& v_T,
        Eigen::VectorXd& v_rhoi)
    {
        // The last temperature is that of the free electrons
        double T = v_T(pos_T_trans);
        if (m_has_electrons)
            T += v_xi(0)*(v_T(m_nT-1) - T);
    	v_rhoi = v_xi.cwiseProduct(m_thermo.speciesMw().matrix()) *
    			  m_Psurf / (T * RU);
    }
//==============================================================================

    void errorSurfaceStateNotSet() const
    {
        if (!m_surf_state.isSurfaceStateSet()) {
            throw LogicError()
            << "The surface state must have been set!";
        }
    }
//==============================================================================

    inline void applyTolerance(Eigen::VectorXd& v_x) const {
        for (int i = 0; i < m_ns; i++)
            if (std::abs(v_x(i)) < m_tol) v_x(i) = 0.;
    }
//==============================================================================
    // The electron mole fraction follows from the ions, because the wall balances
    // do not determine the net charge. The diffusion fluxes carry no current and
    // the surface reactions conserve charge, so the electron balance is the charge
    // weighted sum of the others.
    template <typename Vector>
    void setNeutral(Vector&& v_x) const {
        if (!m_has_electrons)
            return;
        // The mass flux of an absent species evaluates to zero whatever its
        // gradient. A floor removes the false solution with a vanished ion.
        v_x.tail(m_ns-1) = v_x.tail(m_ns-1).cwiseMax(1.e-16);
        v_x(0) = std::max(0., mv_charge.tail(m_ns-1).dot(v_x.tail(m_ns-1)));
    }

    // Ions are often traces. The step must be small compared to them.
    double perturbation(const double x, const double fixed) const {
        return m_has_electrons ? std::max(1.e-4*x, 1.e-9) : fixed;
    }
//==============================================================================
private:
    Mutation::Thermodynamics::Thermodynamics& m_thermo;

    SurfaceState& m_surf_state;

    SurfaceChemistry* mp_surf_chem;
    SurfaceRadiation* mp_surf_rad;
    DiffusionVelocityCalculator* mp_diff_vel_calc;
    GasFourierHeatFluxCalculator* mp_gas_heat_flux_calc;

    MassBlowingRate* mp_mass_blowing_rate;

    bool is_surf_in_thermal_eq;
    bool is_gas_rad_on;

    const size_t m_ns;
    const size_t m_nT;
    const size_t m_nE;
    const size_t m_neqns;
    const size_t m_ns_T;

    Eigen::VectorXd mv_Tsurf;
    double m_Psurf;

    Eigen::VectorXd mv_wdot;
    Eigen::VectorXd mv_Vdiff;
    Eigen::VectorXd mv_J; // diffusion mass fluxes
    Eigen::VectorXd mv_hi;

    Eigen::VectorXd mv_rhoi;
    Eigen::VectorXd mv_X;
    Eigen::VectorXd mv_dX;
    Eigen::VectorXd mv_f;
    Eigen::MatrixXd m_jac;
    Eigen::VectorXd mv_f_unpert;
    Eigen::VectorXd mv_surf_reac_rates;
    double m_pert_m;
    double m_pert_T;
    double m_tol;

    const bool m_has_electrons;
    Eigen::VectorXd mv_charge; // elementary charges per particle
    double m_net_charge;       // elementary charges per gas particle
    double m_excess;           // sum of the mole fractions minus one
    double m_heat;             // sum of the absolute heat fluxes in W/m^2

    const double m_phi;
    const double m_h_v;

    const size_t pos_E;
    const size_t pos_T_trans;
    const size_t set_state_with_rhoi_T;
};

ObjectProvider<
    SurfaceBalanceSolverMassEnergy, Surface>
    surface_balance_solver_phenomenological_mass_energy("phenomenological_mass_energy");

    } // namespace GasSurfaceInteraction
} // namespace Mutation
