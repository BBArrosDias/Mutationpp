// Standalone C++14 Release benchmark. See docs/oxidation-dev/reference-profile.md.
#include "mutation++.h"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace Mutation;

namespace {
using Values = std::vector<double>;
constexpr int calls = 500;
constexpr int samples = 15;
enum Task { state, heavy, conductivity, diffusion, forward, reverse, combined, count };
const char* tasks[] = {"state", "heavy", "lambda", "SM", "lambda_SM", "SM_lambda", "combined"};

void run(const std::string& name, bool two, bool trajectory)
{
    MixtureOptions options(name);
    options.setStateModel(two ? "ChemNonEqTTv" : "ChemNonEq1T");
    Mixture mix(options);
    const int ns = mix.nSpecies();
    Values rho(ns), grad(ns), v(ns), lambda(mix.nEnergyEqns());
    mix.equilibrate(6000., 101325.);
    mix.densities(rho.data());
    grad[ns-1] = 1.;
    grad[ns-2] = -1.;
    auto set = [&](int i) {
        double T[] = {5000.+100.*(i%10), 4000.+50.*((i+1)%10)};
        mix.setState(rho.data(), T, 1);
    };
    set(0);
    double maxFlux = 0.;
    auto sm = [&]() {
        double field = 0.;
        mix.stefanMaxwell(grad.data(), v.data(), field);
        double flux = 0., norm = 0., value = field;
        for (int j = 0; j < ns; ++j) {
            flux += mix.Y()[j]*v[j];
            norm += mix.Y()[j]*std::abs(v[j]);
            value += (j+1)*v[j];
        }
        const double ratio = std::abs(flux)/std::max(norm,1.e-30);
        if (!std::isfinite(ratio) || ratio > 1.e-10)
            throw std::runtime_error("Mass flux constraint failed");
        maxFlux = std::max(maxFlux,ratio);
        return value;
    };
    auto thermal = [&]() {
        mix.frozenThermalConductivityVector(lambda.data());
        return lambda[0]+(two ? 2.*lambda[1] : 0.);
    };
    auto evaluate = [&](int task, int i) {
        if (trajectory) set(i);
        switch (task) {
        case state: return mix.P();
        case heavy: return mix.heavyThermalConductivity();
        case conductivity: return thermal();
        case diffusion: return sm();
        case forward: { const double k = thermal(); return k+sm(); }
        case reverse: { const double d = sm(); return thermal()+d; }
        default: {
            const double mu = mix.viscosity();
            const double k = thermal();
            return mu+k+sm();
        }
        }
    };

    using Clock = std::chrono::steady_clock;
    Values times[count], ref[count], out(calls);
    double worst[count] = {};
    for (int batch = -2; batch < samples; ++batch) {
        for (int t = 0; t < count; ++t) {
            const int task = batch%2 ? count-1-t : t;
            const auto start = Clock::now();
            for (int i = 0; i < calls; ++i) out[i] = evaluate(task,i);
            const auto elapsed = Clock::now()-start;
            if (batch == -2) ref[task] = out;
            for (int i = 0; i < calls; ++i) {
                if (!std::isfinite(out[i])) throw std::runtime_error(tasks[task]);
                worst[task] = std::max(worst[task],std::abs(out[i]-ref[task][i]));
            }
            if (batch >= 0)
                times[task].push_back(std::chrono::duration<double,std::nano>(elapsed).count()/calls);
        }
    }
    if (ref[forward] != ref[reverse]) throw std::runtime_error("Order-dependent result");
    for (int t = 0; t < count; ++t) {
        auto& a = times[t];
        std::sort(a.begin(), a.end());
        std::cout << name << ' ' << (two ? "2T" : "1T") << ' '
                  << (trajectory ? "cycle" : "fixed") << ' ' << tasks[t] << ' '
                  << a[7] << ' ' << a[11]-a[3] << ' ' << worst[t] << ' '
                  << ref[t][0] << ' ' << maxFlux << '\n';
    }
}
} // namespace

int main()
{
    std::cout << std::setprecision(14)
              << "mixture modes path task ns_per_call iqr_ns max_abs_drift first_value path_max_flux_ratio\n";
    for (bool cycle : {false,true}) {
        run("air_5",false,cycle);
        run("air_11",false,cycle);
        run("air_11",true,cycle);
        run("Mars_19",true,cycle);
    }
}
