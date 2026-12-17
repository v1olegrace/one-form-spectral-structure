"""Translate the rational 1PI coefficient into a dressed value and a budget.

The reference P7 window, the exact P8 polynomial and the conditional
remainder estimate are distinct. Keep the reference file immutable.
"""
from fractions import Fraction as Q
from math import factorial
import json

from flint import arb, ctx
import mpmath as mp

from exact_c8_parts import ROOT, s7
from audit_threshold_remainder import ALPHA, ball, gamma_weight, low_energy_multiplier

DATA = ROOT/"output/data"
BOX = (Q(17, 11664000), Q(67, 97977600), Q(128941, 576108288000),
       Q(14929, 234710784000))


def dressing(p):
    def pi1(n):
        # 2/n times the beta integral of [z(1-z)]^(n+1).
        return Q(2*factorial(n+1)**2, n*factorial(2*n+3))
    assert 5 <= p <= 8
    return -2*sum(pi1(j)*BOX[p-4-j] for j in range(1, p-3))


def shift(c8, u, cut):
    return (ball(ALPHA)/arb.pi())**5*ball(c8)*(
        2*gamma_weight(19, u, cut)-4*gamma_weight(18, u, cut))


def calculate():
    ref = json.loads((DATA/"e4_budget_window.json").read_bytes())
    exact = json.loads((DATA/"o4_c8_exact.json").read_bytes())
    c8 = Q(exact["C8"])
    assert sum(map(Q, exact["parts"].values())) == c8
    assert s7.C7_1PI+dressing(7) == s7.C7_DRESSED
    dressed = c8+dressing(8)
    result = dict(C8_1PI=str(c8), C8_dressed=str(dressed), reducible=str(dressing(8)),
                  reference="P7, same u and margin", ends={})
    for key, end in ref["ends"].items():
        u = arb(end["u"])
        delta = shift(c8, u, arb(2))
        low = shift(c8, u, arb(7)/4)
        with mp.workdps(60):
            check = s7.radiative_shift(c8, 8, mp.mpf(end["u"]))
            assert abs(delta-arb(str(check))) < arb("1e-80")
        # Keep the previous allocation even when counting C8 against it.
        allowance = arb(ref["thesis"]["margin"])/2-abs(low)
        multiplier = low_energy_multiplier(u, ball(ALPHA), arb("3.6"), arb(7)/4,
                                           count=160, order=9)
        sufficient = allowance/multiplier
        assert allowance > 0 and multiplier > 0
        result["ends"][key] = dict(u=end["u"], shift_full=delta.str(16),
            shift_low=low.str(16), new_multiplier=multiplier.str(12),
            sufficient_circle_limit=sufficient.str(11),
            partial_low=(arb(end["low"])+delta).str(13),
            partial_high=(arb(end["high"])+delta).str(13))
    return result


if __name__ == "__main__":
    ctx.prec = 1024
    result = calculate()
    print(json.dumps(result, indent=2))
    (DATA/"o4_budget_c8.json").write_text(json.dumps(result, indent=2))
