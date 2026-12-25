"""Offline electronic partition interpolation study. Run from the checkout root.

Pass --certify to test every multi-level RRHO species for certain positivity and
relative accuracy, and to report where RRHO-Hermite falls back to direct sums.
"""
import sys
from math import comb, exp, fsum, isfinite, log, log1p
from pathlib import Path
import xml.etree.ElementTree as ET


def levels():
    source = Path("data/thermo/species.xml")
    root = ET.parse(source)
    for name in "N+ O+ NO+ N2+ O2+ N O NO N2 O2".split():
        node = root.find(f".//species[@name='{name}']/thermodynamics[@type='RRHO']/electronic_levels")
        # Match the conversion in ParticleRRHO.cpp.
        assert node.get("units") == "1/cm"
        terms = [(float(x.get("degeneracy")), 1.4387*float(x.get("energy"))) for x in node]
        assert terms[0][1] == 0.
        yield name, terms


def reference(terms, t):
    # Subtract the constant log ground degeneracy for accuracy at low T.
    w = [(g*exp(-theta/t), theta/t) for g, theta in terms[1:]]
    excited = fsum(a for a, _ in w)
    z = terms[0][0]+excited
    mean = fsum(a*x for a, x in w)/z
    cv = fsum(a*x*x for a, x in w)/z-mean*mean
    return log1p(excited/terms[0][0]), mean, cv


def polynomial(left, right, h):
    # f = log Z, x = log T. f' = E/(RT), f'' = Cv/R - f'.
    # Match f and its first two derivatives at both ends in u = (x-x0)/h.
    f, p, q = left
    g, r, s = right
    b, c = h*p, h*h*(q-p)/2
    d, e, k = g-f-b-c, h*r-b-2*c, h*h*(s-r)-2*c
    return f, b, c, 10*d-4*e+k/2, -15*d+7*e-k, 6*d-3*e+k/2


def evaluate(coeff, h, u):
    a, b, c, d, e, f = coeff
    z = a+u*(b+u*(c+u*(d+u*(e+u*f))))
    p = (b+u*(2*c+u*(3*d+u*(4*e+u*5*f))))/h
    q = (2*c+u*(6*d+u*(12*e+u*20*f)))/(h*h)
    return z, p, p+q


def sweep(count):
    h = log(50000/50)/count
    errors = [0.]*4
    minimum = float("inf")
    for name, terms in levels():
        left = reference(terms, 50.)
        for i in range(count):
            right = reference(terms, 50*exp((i+1)*h))
            coeff = polynomial(left, right, h)
            for u in (0., .125, .25, .5, .75, .875, 1.):
                t = 50*exp((i+u)*h)
                approx = evaluate(coeff, h, u)
                exact = reference(terms, t)
                diff = [abs(a-b) for a, b in zip(approx, exact)]
                if 0 < u < 1:
                    # Independent centered slope of E/R in kelvin.
                    for step in (1.e-5, 1.e-6):
                        def energy_ratio(delta):
                            return (1+delta)*evaluate(coeff, h, u+log1p(delta)/h)[1]
                        slope = (energy_ratio(step)-energy_ratio(-step))/(2*step)
                        diff.append(abs(slope-approx[2]))
                if not all(map(isfinite, diff)):
                    raise ValueError((name, t))
                minimum = min(minimum, approx[2])
                for j, error in enumerate(diff):
                    errors[min(j, 3)] = max(errors[min(j, 3)], error)
            left = right
    print(count, *("%.5g" % val for val in errors+[minimum]))


def multilevel():
    for species in ET.parse("data/thermo/species.xml").getroot().findall("species"):
        node = species.find("thermodynamics[@type='RRHO']/electronic_levels")
        if node is None or len(node) < 2:
            continue
        terms = [(float(x.get("degeneracy")), 1.4387*float(x.get("energy"))) for x in node]
        yield species.get("name"), sorted(terms, key=lambda term: term[1])


def bernstein(coeff):
    # The smallest Bernstein coefficient bounds the polynomial on [0, 1].
    n = len(coeff)-1
    return [sum(comb(j, i)/comb(n, i)*coeff[i] for i in range(j+1)) for j in range(n+1)]


def certify(count, tolerance=1.e-6):
    h = log(50000/50)/count
    print(count, "intervals: species, uncertified intervals, direct below T [K],",
          "Cv/R there, max abs and relative Cv/R error above")
    for name, terms in multilevel():
        result = []
        left = reference(terms, 50.)
        for i in range(count):
            right = reference(terms, 50*exp((i+1)*h))
            coeff = polynomial(left, right, h)
            _, b, c, d, e, f = coeff
            energy = [b/h, 2*c/h, 3*d/h, 4*e/h, 5*f/h]
            second = [2*c, 6*d, 12*e, 20*f, 0.]
            capacity = [p+q/(h*h) for p, q in zip(energy, second)]
            positive = min(bernstein(energy)) > 0 and min(bernstein(capacity)) > 0
            absolute = relative = 0.
            for u in (.25, .5, .75):
                _, p, cv = evaluate(coeff, h, u)
                _, p0, cv0 = reference(terms, 50*exp((i+u)*h))
                absolute = max(absolute, abs(cv-cv0))
                error = max(abs(cv/cv0-1), abs(p/p0-1)) if cv0 > 0 else float("inf")
                relative = max(relative, error)
            result.append((positive, relative, absolute))
            left = right
        first = max((i+1 for i, r in enumerate(result) if not r[0] or r[1] > tolerance), default=0)
        used = result[first:]
        t = 50*exp(first*h)
        print(f"{name:5s} {sum(not r[0] for r in result):4d} {t:8.1f} {reference(terms, t)[2]:9.2e}"
              f" {max(r[2] for r in used):8.1e} {max(r[1] for r in used):8.1e}")


if __name__ == "__main__":
    if sys.argv[1:] == ["--certify"]:
        certify(1024)
        raise SystemExit
    print("intervals max_abs_logZ E/RT Cv/R slope_error/R min_Cv/R")
    for n in (128, 256, 512, 1024):
        sweep(n)
