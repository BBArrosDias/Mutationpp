#!/usr/bin/env python

import numpy as np
import mutationpp as mpp
import pytest

#Equilibrium Mixture
mixture = mpp.Mixture("air_11")
mixture.equilibrate(300., 1000.)

# MultiTemperature Mixture
myMixtureOptions = mpp.MixtureOptions("air_5")
myMixtureOptions.setStateModel("ChemNonEqTTv")
mixtureNonEq = mpp.Mixture(myMixtureOptions)
rhoi = [1.0]*5
T = [10000., 300.]
mixtureNonEq.setState(rhoi, T, 1)

# def test_averageDiffusionCoeffs():
# Todo: write proper test

def test_averageHeavyCollisionFreq():
    assert mixture.averageHeavyCollisionFreq() == pytest.approx(4.0906953e7)


#
# def test_averageHeavyThermalSpeed():
# Todo: write proper test

# def test_backwardRateCoefficients():
# Todo: write proper test

def test_density():
    assert mixture.density() == pytest.approx(0.0115663, abs=1e-7)


def test_dRhodP():
    assert mixture.dRhodP() == pytest.approx(1.15663e-05, abs=1e-7)


# def test_diffusionMatrix():
# Todo: write proper test

# def test_dXidT():
# Todo: write proper test
#   a = np.array([1.])
#   mixture.dXidT(a)

def test_electronHeavyCollisionFreq():
    assert mixture.electronHeavyCollisionFreq() == pytest.approx(0.)


# def test_electronMeanFreePath():
# Todo: write proper test

def test_electronThermalConductivity():
    assert mixture.electronThermalConductivity() == pytest.approx(0.)


# def test_electronThermalSpeed():
# Todo: write proper test

# def test_elementPotentialsWrapper():
# Todo: write proper test

# def test_equilDiffFluxFacsP():
# Todo: write proper test

def test_equilibriumSoundSpeed():
    assert mixture.equilibriumSoundSpeed() == pytest.approx(347.765, abs=1e-3)


def test_equilibriumThermalConductivity():
    assert mixture.equilibriumThermalConductivity() == pytest.approx(0.0284695, abs=1e-7)


# def test_forwardRateCoefficients():
# Todo: write proper test

def test_frozenSoundSpeed():
    assert mixture.frozenSoundSpeed() == pytest.approx(347.765, abs=1e-3)


def test_getBField():
    mixture.setBField(1.)
    assert mixture.getBField() == 1.


def test_hasElectrons():
    assert mixture.hasElectrons()


def test_heavyThermalConductivity():
    assert mixture.heavyThermalConductivity() == pytest.approx(0.0209103, abs=1e-7)


def test_internalThermalConductivity():
    assert mixture.internalThermalConductivity(mixture.T()) == pytest.approx(0.00755904, abs=1e-7)


def test_mixtureEnergyMass():
    assert mixture.mixtureEnergyMass() == pytest.approx(-84588.1, abs=1e-3)


def test_mixtureEnergyMole():
    assert mixture.mixtureEnergyMole() == pytest.approx(-2440.39, abs=1e-2)


def test_mixtureEquilibriumCvMass():
    assert mixture.mixtureEquilibriumCvMass() == pytest.approx(722.589, abs=1e-3)


def test_mixtureEquilibriumCpMass():
    assert mixture.mixtureEquilibriumCpMass() == pytest.approx(1010.78, abs=1e-2)


def test_mixtureEquilibriumCpMole():
    assert mixture.mixtureEquilibriumCpMole() == pytest.approx(29.1614, abs=1e-4)


def test_mixtureEquilibriumGamma():
    assert mixture.mixtureEquilibriumGamma() == pytest.approx(1.39883, abs=1e-5)


def test_mixtureEquilibriumGamma_differs_from_frozen():
    # In cold air the two ratios are equal. In dissociating air the
    # equilibrium one is the lower.
    hot = mpp.Mixture("air_11")
    hot.equilibrate(3000., 101325.)
    assert hot.mixtureFrozenGamma() == pytest.approx(1.29778, abs=1e-5)
    assert hot.mixtureEquilibriumGamma() == pytest.approx(1.18748, abs=1e-5)


def test_mixtureFrozenCpMass():
    assert mixture.mixtureFrozenCpMass() == pytest.approx(1010.78, abs=1e-2)


def test_mixtureFrozenCpMole():
    assert mixture.mixtureFrozenCpMole() == pytest.approx(29.1614, abs=1e-4)


def test_mixtureFrozenCvMole():
    assert mixture.mixtureFrozenCvMole() == pytest.approx(20.8469, abs=1e-4)


def test_mixtureFrozenCvMass():
    assert mixture.mixtureFrozenCvMass() == pytest.approx(722.589, abs=1e-3)


def test_mixtureFrozenGamma():
    assert mixture.mixtureFrozenGamma() == pytest.approx(1.39883, abs=1e-5)


def test_mixtureHMass():
    assert mixture.mixtureHMass() == pytest.approx(1869.87, abs=1e-2)


def test_mixtureHMole():
    assert mixture.mixtureHMole() == pytest.approx(53.9465, abs=1e-4)


def test_mixtureMw():
    assert mixture.mixtureMw() == pytest.approx(0.0288503, abs=1e-7)

def test_mixtureSMass():
    assert mixture.mixtureSMass() == pytest.approx(8218.83, abs=1e-2)


def test_meanFreePath():
    assert mixture.meanFreePath() == pytest.approx(1.1470317911509538e-05)

def test_nAtoms():
    assert mixture.nAtoms() == 4


def test_nCondensed():
    assert mixture.nCondensed() == 0


def test_nElements():
    assert mixture.nElements() == 3


def test_nEnergyEqns():
    assert mixture.nEnergyEqns() == 1


# def test_nEquilibriumSteps():
# Todo: write proper test

# def test_nEquilibriumNewtons():
# Todo: write proper test

def test_nGas():
    assert mixture.nGas() == 11


def test_nHeavy():
    assert mixture.nHeavy() == 10


def test_nMassEqns():
    assert mixture.nMassEqns() == 11


def test_nMolecules():
    assert mixture.nMolecules() == 6


def test_nPhases():
    assert mixture.nPhases() == 1


def test_nSpecies():
    assert mixture.nSpecies() == 11


def test_numberDensity():
    assert mixture.numberDensity() == pytest.approx(2.414321232055165e+23)


# def test_omega11ii():
# Todo: write proper test

# def test_omega22ii():
# Todo: write proper test

# def test_phaseMoles():
# Todo: write proper test

def test_P():
    assert mixture.P() == 1000.


def test_reactiveThermalConductivity():
    assert mixture.reactiveThermalConductivity() == pytest.approx(-5.74754e-08)


def test_soretThermalConductivity():
    assert mixture.soretThermalConductivity() == pytest.approx(3.01407e-07)


# def test_stefanMaxwell():
# Todo: write proper test

# def test_speciesCpOverR():
# Todo: write proper test

# def test_speciesHOverRT():
# Todo: write proper test

# def test_speciesMw():
# Todo: write proper test

# def test_speciesSOverR():
# Todo: write proper test

# def test_speciesGOverRT():
# Todo: write proper test

def test_T():
    assert mixture.T() == 300.
    assert mixtureNonEq.T() == 10000.

def test_Tr():
    assert mixtureNonEq.Tr() == 10000.

def test_Tv():
    assert mixtureNonEq.Tv() == 300.

def test_Te():
    assert mixtureNonEq.Te() == 300.

# def test_thermalDiffusionRatios():
# Todo: write proper test

def test_viscosity():
    assert mixture.viscosity() == pytest.approx(1.9426e-5, abs=1e-8)


def test_X():
    # Todo: write proper test
    assert sum(mixture.X()) == 1.


def test_Y():
    # Todo: write proper test
    assert sum(mixture.Y()) == 1.
    
def test_convert_xe_to_ye():
    np.testing.assert_array_equal(
        mixture.convert_xe_to_ye([0, 0, 1]), np.array([0, 0, 1])
    )

def test_convert_ye_to_xe():
    np.testing.assert_array_equal(
        mixture.convert_ye_to_xe([0, 0, 1]), np.array([0, 0, 1])
    )   
    
def test_speciesHOverRT():
    expected = [
        1.54166667e-02,
        7.54484667e02,
        6.28975420e02,
        3.97181733e02,
        6.05194961e02,
        4.69649788e02,
        1.89420120e02,
        9.99331729e01,
        3.65398913e01,
        2.15923313e-02,
        2.17600146e-02,
    ]
    assert np.allclose(mixture.speciesHOverRT(), expected)


def test_speciesHOverRT():
    expected = [
        2.36710963e-02,
        7.51986575e02,
        6.26894106e02,
        3.95873824e02,
        6.03195982e02,
        4.68101138e02,
        1.88799123e02,
        9.96094746e01,
        3.64301530e01,
        3.31535710e-02,
        3.34133823e-02,
    ]
    assert np.allclose(mixture.speciesHOverRT(301), expected)    
    
def test_getEnergiesMass():
    
    expected = mixture.getEnthalpiesMass() -  mixture.T()*mixture.RU()/mixture.speciesMw()
    
    assert mixture.getEnergiesMass() == pytest.approx(expected)    
    
    
def test_getEnthalpiesMass():
    
    expected = [
        7.0098139454e+07,
        1.3436541662e+08,
        9.8062005405e+07,
        3.3017452040e+07,
        5.3888226083e+07,
        3.6610342011e+07,
        3.3732317707e+07,
        1.5579800144e+07,
        3.0374812162e+06,
        1.9226029990e+03,
        1.6962169231e+03
    ]
    
    assert mixture.getEnthalpiesMass() == pytest.approx(expected)  
     
def test_getCpsMass():
    
    expected = [
        3.7890886192e+07,
        1.5192147894e+03,
        1.2992294338e+03,
        9.7019017139e+02,
        1.0395135823e+03,
        9.1103684272e+02,
        1.4840168399e+03,
        1.2991848864e+03,
        9.7219901895e+02,
        1.0392575435e+03,
        9.1700386827e+02
    ]
    
    assert mixture.getCpsMass() == pytest.approx(expected)  
    
    
def test_getGibbsMass():
    
    expected = [
        -3.2412103851e+10,
        1.3011972425e+08,
        9.4435909312e+07,
        3.0651845001e+07,
        5.1361201327e+07,
        3.4318319525e+07,
        2.9626009866e+07,
        1.1827394569e+07,
        5.4328552314e+05,
        -2.4612058750e+06,
        -2.2814767433e+06
    ]
    
    assert mixture.getGibbsMass() == pytest.approx(expected)      
        
def test_getCvsMass():
    
    expected = mixture.getCpsMass()- mixture.RU()/mixture.speciesMw()
    assert mixture.getCvsMass() == pytest.approx(expected)              

def test_mixtureSMass():
    assert mixture.mixtureSMass() == pytest.approx(8218.83)  
    
def test_NA():
    assert mixture.NA() == pytest.approx(6.0221415E23)       
    
def test_KB():
    assert mixture.KB() == pytest.approx(1.3806503E-23)  
    
def test_RU():
    assert mixture.RU() == pytest.approx(mixture.KB()* mixture.NA()) 
    
def test_HP():
    assert mixture.HP() == pytest.approx(6.626068E-34)      
    
def test_C0():
    assert mixture.C0() == pytest.approx(299792458.0)     
    
def test_ONEATM():
    assert mixture.ONEATM() == pytest.approx(101325.0)


#
# Arrays given to the module and arrays that it returns
#

def make_mixture(mixture, state_model):
    """A mixture of the data directory, or the species named after 'only '."""
    if mixture.startswith("only "):
        options = mpp.MixtureOptions()
        options.setSpeciesDescriptor(mixture[5:])
    else:
        options = mpp.MixtureOptions(mixture)
    options.setStateModel(state_model)
    return mpp.Mixture(options)


def state_arrays(mix, state_model, variables):
    """The two arrays that setState() reads for this state model and choice
    of variables, taken from the state the mixture is in."""
    rho = mix.density()
    rho_i = list(mix.densities())
    if state_model == "Equil":
        return [
            ([rho], [rho * mix.mixtureEnergyMass()]),
            ([mix.P()], [mix.T()]),
            (list(mix.convert_x_to_xe(mix.X())), [mix.P(), mix.T()])
        ][variables]
    if state_model == "ChemNonEq1T":
        return [
            (rho_i, [rho * mix.mixtureEnergyMass()]),
            (rho_i, [mix.T()]),
            (list(mix.Y()), [mix.P(), mix.T()])
        ][variables]
    # ChemNonEqTTv: the energies of the species, then their internal parts
    internal = mix.getEnergiesMass()[mix.nSpecies():]
    return [
        (rho_i, [rho * mix.mixtureEnergyMass(), float(np.dot(rho_i, internal))]),
        (rho_i, [mix.T(), mix.Tv()]),
        (list(mix.Y()), [mix.P(), mix.T(), mix.Tv()])
    ][variables]


# Mixture, state model, and for the variable choices 0, 1 and 2 how many
# values setState() reads from its first and its second array
STATE_SIZES = [
    ("air_5", "Equil", [(1, 1), (1, 1), (2, 2)]),
    ("air_5", "ChemNonEq1T", [(5, 1), (5, 1), (5, 2)]),
    ("air_5", "ChemNonEqTTv", [(5, 2), (5, 2), (5, 3)]),
    # One species made of two elements
    ("only CO2", "Equil", [(1, 1), (1, 1), (2, 2)]),
    ("only CO2", "ChemNonEq1T", [(1, 1), (1, 1), (1, 2)]),
    ("only CO2", "ChemNonEqTTv", [(1, 2), (1, 2), (1, 3)])
]


@pytest.mark.parametrize("mixture_name, state_model, sizes", STATE_SIZES)
@pytest.mark.parametrize("variables", [0, 1, 2])
def test_setState_reads_what_the_state_model_reads(
        mixture_name, state_model, sizes, variables):
    mix = make_mixture(mixture_name, state_model)
    mix.equilibrate(3000., 20000.)
    mass, energy = state_arrays(mix, state_model, variables)
    assert (len(mass), len(energy)) == sizes[variables]

    # The arrays of that length bring the same state back
    mix.equilibrate(1000., 5000.)
    mix.setState(mass, energy, variables)
    assert mix.T() == pytest.approx(3000., rel=1e-6)
    assert mix.P() == pytest.approx(20000., rel=1e-6)

    # One value too few in either array is refused and the state stays
    mix.equilibrate(1000., 5000.)
    with pytest.raises(ValueError, match="first array needs"):
        mix.setState(mass[:-1], energy, variables)
    with pytest.raises(ValueError, match="second array needs"):
        mix.setState(mass, energy[:-1], variables)
    with pytest.raises(ValueError, match="first array needs"):
        mix.setState(tuple(mass[:-1]), tuple(energy), variables)
    with pytest.raises(ValueError, match="second array needs"):
        mix.setState(tuple(mass), tuple(energy[:-1]), variables)
    if len(mass) > 2:
        with pytest.raises(ValueError, match="first array needs"):
            mix.setState(np.array(mass[:-1]), energy, variables)
    assert mix.T() == 1000.
    assert mix.P() == pytest.approx(5000.)


@pytest.mark.parametrize("mixture_name, state_model, sizes", STATE_SIZES)
@pytest.mark.parametrize("variables", [0, 1, 2])
def test_setState_takes_numbers_only_where_one_value_is_read(
        mixture_name, state_model, sizes, variables):
    mix = make_mixture(mixture_name, state_model)
    mix.equilibrate(3000., 20000.)
    mass, energy = state_arrays(mix, state_model, variables)
    mix.equilibrate(1000., 5000.)

    if sizes[variables][1] == 1:
        mix.setState(mass, energy[0], variables)
        assert mix.T() == pytest.approx(3000., rel=1e-6)
    else:
        with pytest.raises(ValueError, match="setState"):
            mix.setState(mass, energy[0], variables)
        assert mix.T() == 1000.

    mix.equilibrate(1000., 5000.)
    if sizes[variables] == (1, 1):
        mix.setState(mass[0], energy[0], variables)
        assert mix.T() == pytest.approx(3000., rel=1e-6)
    else:
        with pytest.raises(ValueError, match="setState"):
            mix.setState(mass[0], energy[0], variables)
        assert mix.T() == 1000.


@pytest.mark.parametrize("name", ["air_5", "air_11", "Mars_19"])
def test_species_arrays_of_two_temperatures_hold_both_energies(name):
    mix = make_mixture(name, "ChemNonEqTTv")
    ns = mix.nSpecies()
    assert mix.nEnergyEqns() == 2
    mix.equilibrate(6000., 10000.)
    mix.setState(mix.densities(), [6000., 4000.], 1)

    for function in (mix.getEnergiesMass, mix.getEnthalpiesMass,
                     mix.getCpsMass, mix.getCvsMass):
        values = function()
        assert values.shape == (2 * ns,)
        assert np.all(np.isfinite(values))
        # The same again: the call wrote inside its array
        assert np.array_equal(function(), values)

    # The first half is the energy of each species, and the mixture's energy
    # is their sum weighted with the mass fractions
    y = mix.Y()
    energies = mix.getEnergiesMass()
    assert np.dot(y, energies[:ns]) == pytest.approx(
        mix.mixtureEnergyMass(), rel=1e-12)
    enthalpies = mix.getEnthalpiesMass()
    assert np.dot(y, enthalpies[:ns]) == pytest.approx(
        mix.mixtureHMass(), rel=1e-12)

    # One temperature: one value for each species
    one = make_mixture(name, "ChemNonEq1T")
    one.equilibrate(6000., 10000.)
    assert one.getEnergiesMass().shape == (ns,)
    assert one.getCpsMass().shape == (ns,)


def test_array_arguments_shorter_than_read_are_refused():
    mix = make_mixture("air_5", "ChemNonEq1T")
    mix.equilibrate(3000., 20000.)
    ns, ne = mix.nSpecies(), mix.nElements()
    x = list(mix.X())
    xe = list(mix.convert_x_to_xe(x))
    assert (ns, ne) == (5, 2)

    species_calls = [
        mix.mixtureMwMass, mix.mixtureMwMole,
        lambda a: mix.pressure(3000., 0.1, a),
        lambda a: mix.density(3000., 20000., a),
        mix.convert_rho_to_y, mix.convert_rho_to_x, mix.convert_y_to_x,
        mix.convert_x_to_y, mix.convert_x_to_xe, mix.convert_y_to_ye,
        mix.stefanMaxwell
    ]
    for call in species_calls:
        call(x)
        for short in (x[:-1], tuple(x[:-1]), np.array(x[:-1]), [], x[:1]):
            with pytest.raises(ValueError, match="needs 5 values"):
                call(short)

    element_calls = [
        mix.convert_xe_to_ye, mix.convert_ye_to_xe,
        lambda a: mix.equilibriumComposition(3000., 20000., a)
    ]
    for call in element_calls:
        call(xe)
        for short in (xe[:-1], np.array(xe[:-1]), []):
            with pytest.raises(ValueError, match="needs 2 values"):
                call(short)


def test_equilibriumComposition_reports_a_failed_solution():
    mix = make_mixture("air_11", "Equil")
    xe = [0., 0.79, 0.21]

    for x in (mix.equilibriumComposition(3000., 101325.),
              mix.equilibriumComposition(3000., 101325., xe)):
        assert x.shape == (11,)
        assert np.sum(x) == pytest.approx(1.)
        assert np.all(x >= 0.)

    # No equilibrium at a temperature or pressure that is not positive, nor
    # for an element fraction that is not a number
    with pytest.raises(RuntimeError, match="no equilibrium"):
        mix.equilibriumComposition(-5., 101325.)
    with pytest.raises(RuntimeError, match="no equilibrium"):
        mix.equilibriumComposition(3000., 0.)
    with pytest.raises(RuntimeError, match="no equilibrium"):
        mix.equilibriumComposition(3000., 101325., [0., float("nan"), 0.21])

    # The solver serves the next call
    assert np.sum(mix.equilibriumComposition(3000., 101325.)) == pytest.approx(1.)


def test_one_species_of_two_elements():
    for state_model in ("Equil", "ChemNonEq1T"):
        mix = make_mixture("only CO2", state_model)
        assert (mix.nSpecies(), mix.nElements()) == (1, 2)
        assert list(mix.equilibriumComposition(1000., 101325.)) == [1.]
        assert list(mix.equilibriumComposition(
            1000., 101325., [1. / 3., 2. / 3.])) == [1.]
        with pytest.raises(ValueError, match="needs 2 values"):
            mix.equilibriumComposition(1000., 101325., [1.])
        assert list(mix.convert_x_to_xe([1.])) == pytest.approx(
            [1. / 3., 2. / 3.])
        mix.equilibrate(1000., 101325.)
        assert mix.density() == pytest.approx(
            101325. * mix.speciesMw(0) / (mix.RU() * 1000.))


class OwnArray(np.ndarray):
    """A class derived from numpy's array."""


class Doubling(np.ndarray):
    """A class derived from numpy's array whose items are twice the numbers
    in its memory."""

    def __getitem__(self, index):
        return 2. * np.asarray(self)[index]


def as_unaligned(values):
    """The same doubles at an address that is not a multiple of eight."""
    raw = bytearray(1) + bytearray(np.asarray(values, dtype=np.float64).tobytes())
    return np.frombuffer(raw, dtype=np.float64, offset=1)


def test_array_arguments_of_every_kind_give_the_same_values():
    import array
    mix = make_mixture("air_5", "ChemNonEq1T")
    # Densities in kg/m^3 that a single-precision number holds exactly
    rho = [0.25, 0.5, 0.125, 2., 1.]
    doubled = np.repeat(np.array(rho), 2)
    kinds = {
        "list": rho,
        "tuple": tuple(rho),
        "numpy": np.array(rho),
        "single precision": np.array(rho, dtype=np.float32),
        "other byte order": np.array(rho).astype(">f8"),
        "every second value": doubled[::2],
        "reversed twice": np.array(rho[::-1])[::-1],
        "not aligned": as_unaligned(rho),
        "array module": array.array("d", rho),
        "numpy numbers in a list": list(np.array(rho)),
        "memory view": memoryview(np.array(rho)),
        "derived class": np.array(rho).view(OwnArray),
        "masked array with nothing masked": np.ma.array(rho),
        "not writable": np.frombuffer(np.array(rho).tobytes())
    }
    assert not kinds["every second value"].flags["C_CONTIGUOUS"]
    assert not kinds["not aligned"].flags["ALIGNED"]
    assert not kinds["not writable"].flags["WRITEABLE"]

    expected_y = mix.convert_rho_to_y(rho)
    expected_mw = mix.mixtureMwMole(rho)
    mix.setState(rho, 4000., 1)
    expected_p = mix.P()
    expected_rates = mix.netProductionRates()
    assert np.sum(expected_y) == pytest.approx(1.)
    assert np.any(expected_rates != 0.)

    for kind, values in kinds.items():
        assert np.array_equal(mix.convert_rho_to_y(values), expected_y), kind
        assert mix.mixtureMwMole(values) == expected_mw, kind
        mix.setState([1.] * 5, 300., 1)
        mix.setState(values, 4000., 1)
        assert mix.P() == expected_p, kind
        assert np.array_equal(mix.netProductionRates(), expected_rates), kind
        mix.setState([1.] * 5, 300., 1)
        mix.setState(values, [4000.], 1)
        assert mix.P() == expected_p, kind

    # Whole numbers count as numbers
    assert mix.mixtureMwMole([1, 2, 3, 4, 5]) == mix.mixtureMwMole(
        [1., 2., 3., 4., 5.])
    assert mix.mixtureMwMole(np.arange(1, 6)) == mix.mixtureMwMole(
        [1., 2., 3., 4., 5.])
    assert mix.mixtureMwMole(range(1, 6)) == mix.mixtureMwMole(
        [1., 2., 3., 4., 5.])

    # An array of a derived class is taken item by item, as the class gives
    # them, not from its memory
    doubling = np.array(rho).view(Doubling)
    assert list(doubling) == [2. * value for value in rho]
    assert mix.mixtureMwMole(doubling) == 2. * expected_mw


def test_array_arguments_that_are_not_rows_of_numbers_are_refused():
    mix = make_mixture("air_5", "ChemNonEq1T")
    for wrong in (np.ones((2, 5)), "12345", b"12345", ["a"] * 5, [None] * 5,
                  None, {1., 2., 3., 4., 5.}, (v for v in [1.] * 5)):
        with pytest.raises(TypeError):
            mix.convert_x_to_y(wrong)
        with pytest.raises(TypeError):
            mix.setState(wrong, 300., 1)
    with pytest.raises(TypeError):
        mix.convert_x_to_y(5)


def test_array_results_are_new_arrays_of_doubles():
    mix = make_mixture("air_11", "ChemNonEq1T")
    mix.equilibrate(6000., 10000.)
    results = [
        mix.X(), mix.Y(), mix.densities(), mix.speciesCpOverR(),
        mix.speciesHOverRT(), mix.speciesHOverRT(3000.),
        mix.netProductionRates(), mix.forwardRateCoefficients(),
        mix.netRatesOfProgress(), mix.getTemperatures(), mix.getEnergiesMass(),
        mix.getGibbsMass(), mix.getGibbsMass(3000., 1000.),
        mix.getSTGibbsMass(3000.), mix.heavyThermalDiffusionRatios(),
        mix.averageDiffusionCoeffs(), mix.frozenThermalConductivityVector(),
        mix.convert_x_to_y(mix.X()), mix.convert_x_to_xe(mix.X()),
        mix.equilibriumComposition(6000., 10000.), mix.dXidT(), mix.dXidP(),
        mix.getComposition_mole("air"),
        mix.stefanMaxwell([0.] * 11)[0]
    ]
    for values in results:
        assert isinstance(values, np.ndarray)
        assert values.dtype == np.float64
        assert values.ndim == 1
        assert values.flags["WRITEABLE"]
        assert np.all(np.isfinite(values))

    assert mix.forwardRateCoefficients().shape == (mix.nReactions(),)
    assert mix.getTemperatures().shape == (1,)
    assert mix.getComposition_mole("air").shape == (mix.nElements(),)

    # A result belongs to the caller: writing to it leaves the mixture alone
    x = mix.X()
    kept = x.copy()
    x[:] = -1.
    assert np.array_equal(mix.X(), kept)
    assert mix.X() is not mix.X()

    # The Gibbs energies per mass are those per mole over the molar masses
    g = mix.getGibbsMass(3000., 1000.)
    mix.setState(mix.densities(), 3000., 1)
    assert mix.getSTGibbsMass(3000.) == pytest.approx(
        mix.getGibbsMass(3000., mix.standardStateP()), rel=1e-12)
    assert g.shape == (11,)


def test_list_that_changes_while_it_is_read_is_refused():
    mix = make_mixture("air_5", "ChemNonEq1T")
    values = []

    class Shrinking:
        def __float__(self):
            del values[1:]
            return 1.

    values.extend([Shrinking(), 1., 1., 1., 1.])
    with pytest.raises(TypeError, match="must be numbers"):
        mix.convert_x_to_y(values)
    assert len(values) == 1

    class Number:
        def __float__(self):
            return 0.2

    assert np.array_equal(mix.convert_x_to_y([Number()] * 5),
                          mix.convert_x_to_y([0.2] * 5))


def test_butlerBrokawThermalConductivity():
    """The name returned the reactive conductivity.  The values are those of
    the C++ function for air in equilibrium at one atmosphere (commit
    6d710f9); the two conductivities are close but not the same."""
    mix = make_mixture("air_5", "Equil")
    for T, butler_brokaw, reactive in ((3000., 3.0225419518e-01,
                                        3.0482523075e-01),
                                       (6000., 1.7290903393e+00,
                                        1.6494087097e+00)):
        mix.equilibrate(T, 101325.)
        assert mix.butlerBrokawThermalConductivity() == pytest.approx(
            butler_brokaw, rel=1e-8)
        assert mix.reactiveThermalConductivity() == pytest.approx(
            reactive, rel=1e-8)
        assert abs(butler_brokaw - reactive) < 0.06 * reactive


def test_butlerBrokawThermalConductivity_needs_the_elements_as_gas_species():
    """The formula forms every species from the elements.  The C++ function
    does not check that they are gas species of the list and writes outside
    its arrays without them."""
    for species in ("NO N2 O2", "N O NO N2 O2 C(gr)"):
        options = mpp.MixtureOptions()
        options.setSpeciesDescriptor(species)
        options.setThermodynamicDatabase("NASA-9")
        options.setStateModel("Equil")
        mix = mpp.Mixture(options)
        mix.equilibrate(3000., 101325.)
        with pytest.raises(ValueError, match="every element"):
            mix.butlerBrokawThermalConductivity()
        assert mix.reactiveThermalConductivity() > 0.

    options = mpp.MixtureOptions()
    options.setSpeciesDescriptor("N O NO N2 O2")
    options.setThermodynamicDatabase("NASA-9")
    options.setStateModel("Equil")
    mix = mpp.Mixture(options)
    mix.equilibrate(3000., 101325.)
    assert mix.butlerBrokawThermalConductivity() == pytest.approx(
        4.840247e-01, rel=1e-6)
