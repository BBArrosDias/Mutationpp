/**
 * @file ThirdBodyManager.h
 *
 * @brief Definition of the ThirdBodyManager class.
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

#ifndef KINETICS_THIRDBODYMANAGER_H
#define KINETICS_THIRDBODYMANAGER_H

#include <numeric>
#include <vector>
#include <utility>

#include <iostream>

namespace Mutation {
    namespace Kinetics {

/**
 * Small helper class for class ThirdbodyManager which a thirdbody update on a
 * single reaction.
 */
class PartialThirdbodyEffs
{
public:

    PartialThirdbodyEffs(
        const size_t rxn, const std::vector<std::pair<int, double> >& effs)
        : m_rxn(rxn), m_effs(effs)
    { }
    
    inline void multiplyEfficiencies(
        double sum, const double* const p_s, double* const p_r) const
    {
        std::vector<std::pair<int, double> >::const_iterator iter;
        for (iter = m_effs.begin(); iter != m_effs.end(); ++iter)
            sum += p_s[iter->first] * iter->second;
        p_r[m_rxn] *= sum;
    }
    
private:
    
    size_t m_rxn;
    std::vector<std::pair<int, double> > m_effs;
    
}; // class PartialThirdbodyEffs


/**
 * Manages the efficient application of thirdbody terms to reaction rates of 
 * progress.
 */
class ThirdbodyManager
{
public:

    /**
     * Constructor
     */
    ThirdbodyManager(const size_t ns, const bool electrons)
        : m_ns(ns), m_offset(electrons ? 1 : 0)
    { }
    
    /**
     * Adds a new thirdbody reaction to be managed by this manager.
     */
    void addReaction(
        const size_t rxn, const std::vector<std::pair<int, double> > effs)
    {
        addReaction(rxn, effs, m_ns);
    }

    /**
     * Adds a new thirdbody reaction for a species list in which the first ng
     * species are gas.  Liquid and solid species are not collision partners:
     * they count only with an efficiency given by the reaction.  Use
     * multiplyThirdbodies() with the same ng.
     */
    void addReaction(
        const size_t rxn, const std::vector<std::pair<int, double> > effs,
        const size_t ng)
    {
        std::vector<std::pair<int, double> > partial_effs;
        std::vector<std::pair<int, double> >::const_iterator iter;
        
        for (iter = effs.begin(); iter != effs.end(); ++iter) {
            // The sum over the gas species counts each of them once
            const double counted =
                (static_cast<size_t>(iter->first) < ng ? 1.0 : 0.0);
            if (iter->second != counted)
                partial_effs.push_back(
                    std::make_pair(iter->first, iter->second - counted));
        }
        
        m_effs.push_back(PartialThirdbodyEffs(rxn, partial_effs));
    }

    /**
     * Multiplies the thirdbody reaction rates of progress by their 
     * corresponding thirdbody efficiency sums given the species molar 
     * concentrations vector.
     */
    void multiplyThirdbodies(const double* const p_s, double* const p_r) const
    {
        multiplyThirdbodies(p_s, p_r, m_ns);
    }

    /**
     * The same with the sum taken over the first ng species, the gas.
     */
    void multiplyThirdbodies(
        const double* const p_s, double* const p_r, const size_t ng) const
    {
        double sum = std::accumulate(p_s+m_offset, p_s+ng, 0.0);
        
        std::vector<PartialThirdbodyEffs>::const_iterator iter = m_effs.begin();
        for ( ; iter != m_effs.end(); ++iter)
            iter->multiplyEfficiencies(sum, p_s, p_r);
    }

private:

    const size_t m_ns;
    const size_t m_offset;
    std::vector<PartialThirdbodyEffs> m_effs;
    
}; // class ThirdbodyManager


    } // namespace Kinetics
} // namespace Mutation


#endif // KINETICS_THIRDBODYMANAGER_H
