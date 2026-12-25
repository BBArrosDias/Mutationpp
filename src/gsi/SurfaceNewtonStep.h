/**
 * @file SurfaceNewtonStep.h
 *
 * @brief Keeps the trial states of the surface balance solvers admissible.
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

#ifndef SURFACE_NEWTON_STEP_H
#define SURFACE_NEWTON_STEP_H

#include <Eigen/Dense>

namespace Mutation {
    namespace GasSurfaceInteraction {

/**
 * Computes x -= dx for a surface state x with ns mole fractions followed by any
 * number of temperatures. The full step is taken whenever it is admissible. If a
 * mole fraction would turn negative, none falls below a fixed fraction of its
 * current value and their sum is that of the full step. If a temperature would
 * leave the range from 50 to 50,000 K, its relative change is bounded as well.
 *
 * The step dx is not modified, so a solver which tests its size for convergence
 * cannot mistake a limited step for a small one.
 *
 * @param tol  mole fractions smaller than this are zero for the caller
 * @return false, with x unchanged, if there is no admissible step along dx
 */
inline bool applySurfaceNewtonStep(
    Eigen::VectorXd& x, const Eigen::VectorXd& dx, const int ns, const double tol)
{
    const double keep_X = 0.1; // least fraction of a mole fraction to retain
    const double keep_T = 0.8; // least fraction of a temperature to retain
    const double min_T = 50.;  // lowest temperature in K, as in energy recovery
    const double max_T = 50000.; // highest temperature in K

    if (!dx.allFinite())
        return false;

    Eigen::VectorXd trial = x - dx;
    const int nt = x.size() - ns;

    if (trial.head(ns).minCoeff() <= -tol) {
        const double sum = trial.head(ns).sum();
        trial.head(ns) = trial.head(ns).cwiseMax(keep_X*x.head(ns).cwiseMax(0.));
        const double limited = trial.head(ns).sum();
        if (!(sum > 0. && limited > 0.))
            return false;
        trial.head(ns) *= sum/limited;
    }

    if (nt > 0 && trial.tail(nt).minCoeff() <= min_T) {
        // Going on from the lowest temperature would repeat the step or
        // converge toward a spurious root at 0 K.
        if (x.tail(nt).minCoeff() <= min_T)
            return false;
        trial.tail(nt) = trial.tail(nt).cwiseMax(keep_T*x.tail(nt)).cwiseMax(min_T);
    }
    if (nt > 0 && trial.tail(nt).maxCoeff() >= max_T) {
        if (x.tail(nt).maxCoeff() >= max_T)
            return false;
        trial.tail(nt) = trial.tail(nt).cwiseMin(x.tail(nt)/keep_T).cwiseMin(max_T);
    }

    x = trial;
    return true;
}

    } // namespace GasSurfaceInteraction
} // namespace Mutation

#endif // SURFACE_NEWTON_STEP_H
