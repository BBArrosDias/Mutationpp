// Standalone paired benchmark. See M2.4 and M2.6 in docs/oxidation-dev/status.md.
#include "mutation++.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace Mutation;
using Clock = std::chrono::steady_clock;
constexpr int states = 64, repeats = 100;

struct Profile {
    Mixture mix;
    std::vector<double> rho, e, cv;
    std::array<double, states> temperature, energy, capacity;
    double worst = 0.;

    Profile(const MixtureOptions& options, double low, double high)
        : mix(options), rho(mix.nSpecies()), e(rho.size()), cv(rho.size())
    {
        auto add = [&](const char* name, double molPerM3) {
            const int i = mix.speciesIndex(name);
            rho.at(i) = molPerM3*mix.speciesMw(i);
        };
        add("e-", .01);
        add("NO+", .01);
        add("N", .20);
        add("O", .10);
        add("N2", .53);
        add("O2", .15);
        for (int i = 0; i < states; ++i) {
            temperature[i] = low + (high-low)*((i*23)%states)/(states-1);
            forward(i);
            energy[i] = capacity[i] = 0.;
            for (int k = 0; k < mix.nSpecies(); ++k) {
                energy[i] += rho[k]*e[k];
                capacity[i] += rho[k]*cv[k];
            }
            if (!std::isfinite(energy[i]) || !std::isfinite(capacity[i]))
                throw std::runtime_error("Invalid forward result");
        }
        for (int i = 0; i < states; ++i) {
            const double error = std::abs(inverse(i)-temperature[i]);
            if (!std::isfinite(error))
                throw std::runtime_error("Invalid recovery");
            worst = std::max(worst, error);
        }
    }

    double forward(int i) {
        mix.setState(rho.data(), &temperature[i], 1);
        mix.getEnergiesMass(e.data());
        mix.getCvsMass(cv.data());
        return e.back()+cv.back();
    }

    double inverse(int i) {
        mix.setState(rho.data(), &energy[i], 0);
        return mix.T();
    }

    double time(bool recover) {
        double sum = 0.;
        const auto start = Clock::now();
        for (int r = 0; r < repeats; ++r)
            for (int i = 0; i < states; ++i)
                sum += recover ? inverse(i) : forward(i);
        const auto elapsed = Clock::now()-start;
        std::cerr << "checksum " << sum << '\n';
        return std::chrono::duration<double, std::nano>(elapsed).count()/(states*repeats);
    }
};

void compare(const char* label, double low, double high)
{
    const std::array<const char*, 3> names = {{"RRHO", "RRHO-Direct", "RRHO-Hermite"}};
    std::vector<Profile> profiles;
    profiles.reserve(names.size());
    MixtureOptions opts("air_11");
    opts.setStateModel("ChemNonEq1T");
    for (const char* name : names) {
        opts.setThermodynamicDatabase(name);
        profiles.emplace_back(opts, low, high);
    }
    const Profile& direct = profiles[1];
    std::cout << label << ' ' << low << " to " << high << " K\n";
    for (int k = 0; k < 3; ++k) {
        double de = 0., dc = 0.;
        for (int i = 0; i < states; ++i) {
            de = std::max(de, std::abs(profiles[k].energy[i]-direct.energy[i]));
            dc = std::max(dc, std::abs(profiles[k].capacity[i]-direct.capacity[i]));
        }
        std::cout << "  " << names[k] << " max difference from direct " << de
                  << " J/m3, " << dc << " J/m3/K, round trip " << profiles[k].worst << " K\n";
    }
    for (bool recover : {false, true}) {
        std::array<std::vector<double>, 3> ns;
        // Rotate the order. Discard the first round as warm-up.
        for (int round = 0; round <= 18; ++round) {
            std::array<double, 3> sample;
            for (int j = 0; j < 3; ++j)
                sample[(round+j)%3] = profiles[(round+j)%3].time(recover);
            for (int k = 0; round && k < 3; ++k)
                ns[k].push_back(sample[k]);
        }
        auto quartiles = [](std::vector<double> v) {
            std::sort(v.begin(), v.end());
            const std::size_t n = v.size();
            return std::array<double, 3>{{v[n/4], .5*(v[(n-1)/2]+v[n/2]), v[n-1-n/4]}};
        };
        for (int k = 0; k < 3; ++k) {
            std::vector<double> ratio;
            for (std::size_t i = 0; i < ns[k].size(); ++i)
                ratio.push_back(ns[k][i]/ns[0][i]);
            const auto t = quartiles(ns[k]), r = quartiles(ratio);
            std::cout << "  " << (recover ? "recovery " : "forward ") << names[k]
                      << " ns " << t[1] << " (" << t[0] << ", " << t[2] << ")  ratio to RRHO "
                      << r[1] << " (" << r[0] << ", " << r[2] << ")\n";
        }
    }
}

int main()
{
    compare("hot", 5000., 16000.);
    compare("cold", 200., 1500.);
}
