"""Conditional layer charges for the reflected analytic-moment implementation."""
import json
from flint import ctx,arb
from ball_engine import HERE,UNIT


def density_error(a1,a2,e1,e2,dalitz,final):
    """a1, a2 are weighted absolute *computed* amplitudes divided by 2304."""
    entries=(a1,a2,e1,e2,dalitz,final)
    if any(not isinstance(x,arb) or not x.is_finite() or not x>=0 for x in entries):
        raise ValueError("Expected finite nonnegative enclosures")
    return a1*e2+a2*e1+e1*e2/384+dalitz+final


def plan(layer,info):
    if layer["x"]!=info["x"] or info["all_dalitz"]!=info["orbits"]*layer["dalitz_order"]**2:
        raise ValueError("Incompatible inputs")
    arithmetic=arb(info["orbits"])/UNIT
    one,two=map(arb,layer["outer"]["total"])
    first=one+arithmetic
    second=two+arb(layer["vertex"])+arb(layer["triangle"])+arithmetic
    final=arb(12*layer["dalitz_order"]**2)/UNIT
    dalitz=arb(layer["density_dalitz_error"])
    goal=arb(layer["density_design_target"])
    fixed=density_error(arb(0),arb(0),first,second,dalitz,final)
    room=goal-fixed
    if not (room>0 and first<arb(layer["amplitude_totals"][0]) and second<arb(layer["amplitude_totals"][1])):
        raise ArithmeticError("Unresolved margin or regression")
    return dict(x=layer["x"],status="CONDITIONAL",series_truncation="included in each analytic ball",
                amplitude_gate=arithmetic.str(19),outer=layer["outer"]["total"],vertex=layer["vertex"],
                triangle=layer["triangle"],e1=first.str(17),e2=second.str(17),dalitz=dalitz.str(17),
                final_gate=final.str(17),fixed=fixed.str(17),design_target=goal.str(17),
                variable_allowance=room.str(17),A1_axis_intercept=(room/second).str(17),
                A2_axis_intercept=(room/first).str(17),measured_A1=None,measured_A2=None,
                physical_endpoint_test="PENDING")


if __name__=="__main__":
    ctx.prec=224
    layers=json.loads((HERE.parent/"P1inner/layers.json").read_bytes())
    counts=json.loads((HERE/"reflection.json").read_bytes())["design_counts_only"]
    result=[plan(a,b) for a,b in zip(layers,counts,strict=True)]
    for r in result:
        print(*(r[k] for k in ("x","e1","e2","variable_allowance","A1_axis_intercept","A2_axis_intercept")))
    (HERE/"budget.json").write_text(json.dumps(result,indent=1))
