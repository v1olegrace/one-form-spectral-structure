"""Fail closed on weighted terms. Accumulate returned integers exactly."""
from fractions import Fraction as Q
from flint import arb

BITS=52
UNIT=1<<BITS


def quantize(value):
    if not value.is_finite():
        raise ArithmeticError("Nonfinite component")
    # Candidate selection cannot cause acceptance. Both endpoints are checked.
    trial=int((value.mid()*UNIT+arb(1)/2).floor().unique_fmpz())
    if not (abs(value*UNIT-trial).upper()<=1):
        raise ArithmeticError("Increase working precision and recompute from inputs")
    return trial


def complex_term(value):
    return quantize(value.real),quantize(value.imag)


def arithmetic_charges(outer_count,dalitz_order):
    # Two real coordinates, one weighted term per outer sample. One real
    # density term per Dalitz point and even polarization after exact sums.
    return Q(2*outer_count,UNIT),Q(12*dalitz_order**2,UNIT)
