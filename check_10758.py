"""Finite algebra checks and a numerical test of the tube estimate in PC-010758."""

from cmath import exp, sqrt
from fractions import Fraction
from math import pi


def check_scales():
    h_power = Fraction(1)
    tube_power = Fraction(3, 2)
    # Terms in the normalized error after integration against a 1D Gaussian.
    normal_error = min(8 * h_power, 4 * tube_power) - 4 * h_power
    taylor_error = min(2 * h_power, tube_power + h_power)
    assert min(normal_error, taylor_error) == 2 > tube_power
    assert 2 * tube_power - 2 * h_power < tube_power
    # Reduce the contraction and covering inequalities to rational bounds.
    slope = Fraction(1, 2)
    translation = 1
    tolerance = Fraction(1, 16)
    derivative_tolerance = Fraction(1, 8)
    net = Fraction(1, 8)
    assert 3 * slope + translation + tolerance < 3
    assert slope + derivative_tolerance < 1
    assert (net + tolerance) / slope < 1
    assert derivative_tolerance / slope < 1
    for support in range(1, 15):
        for degree in range(2, 13):
            real_internal = Fraction((degree - 1) * support, 1 + support**2)
            real_external = Fraction(-support, 1 + support**2)
            assert real_external < 0 < real_internal


def gaussian_errors(h, num_intervals, normal):
    """Simpson quadrature on a curved complex polynomial image of a real arc."""
    curvature = 0.25 + 0.1j
    slope = 0.1 + 0.02j
    bend = 0.1 - 0.1j
    df = -0.2 + 0.1j
    d2f = 0.9 + 0.5j
    normal_coefficient = 0.2 + 0.1j
    z = (0.3 + 0.4j) * h**1.5
    w = normal * h**1.5
    f1 = z + curvature*z*z + 0.2j*w
    f2 = slope*z + bend*z*z + (1 - 0.1j)*w
    predicted = 1 + df*z + normal_coefficient*w
    corrected = plain = 0j
    for i in range(num_intervals + 1):
        s = h * (20 * i / num_intervals - 10)
        u = s + curvature*s*s - f1
        v = slope*s + bend*s*s - f2
        a = 1 + 2*curvature*s
        b = slope + 2*bend*s
        theta = sqrt(a*a + b*b)
        length = (u*a + v*b)/theta
        derivative = (theta + 2*(curvature*u + bend*v)/theta
                      - 2*length*(curvature*a + bend*b)/theta**2)
        squared_distance = u*u + v*v
        transverse = squared_distance - length*length
        value = 1 + df*s + d2f*s*s
        jet = value + (df + 2*d2f*s)*(z-s) + (normal_coefficient - 0.6j*s)*w
        weight = 1 if i in (0, num_intervals) else (4 if i % 2 else 2)
        integrand = weight * exp(-squared_distance/h**2) * derivative * jet
        plain += integrand
        corrected += integrand * (1 + transverse/h**2)
    scale = 20 / (3 * num_intervals * pi**0.5)
    return abs(plain * scale - predicted), abs(corrected * scale - predicted)


if __name__ == "__main__":
    check_scales()
    for normal in (1.0, 1j, 0.7-0.4j):
        print("normal", normal)
        print("h      plain/h    corrected/h^2    corrected/h^1.5")
        for k in (5, 7, 9, 11, 13, 15):
            h = 2**(-k)
            plain, corrected = gaussian_errors(h, 1000, normal)
            finer_plain, finer_corrected = gaussian_errors(h, 2000, normal)
            assert max(abs(plain-finer_plain), abs(corrected-finer_corrected)) < 2e-14
            assert corrected < 3*h**2
            assert plain > h/4
            print(f"2^-{k:<3} {plain/h:8.5f} {corrected/h**2:14.5f} {corrected/h**1.5:16.5f}")
