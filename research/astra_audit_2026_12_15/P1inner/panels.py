"""Sufficient orders on each unit log panel, including conditional arithmetic gates."""
import csv
from fractions import Fraction as Q
import json
from pathlib import Path
import sys
from flint import arb,ctx

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
sys.path[:0]=[str(BASE/"P1d"),str(BASE.parent/"astra_audit_2026_12_14")]
from grid import choices,best,trial,real,ROUTES,ROOT
from inner_bounds import series_charge,dalitz_tail
from rounding import arithmetic_charges

def display(x):
    return x.upper().str(15)


def node(i):
    row=ROUTES[i]
    outer=json.loads((BASE/"P0b/outer_charges.json").read_bytes())[i]
    reviewed=json.loads((BASE/"P1d/review.json").read_bytes())[i]
    step=reviewed["best"]["step"]
    x=Q(row["x"])
    lo,hi=row["log_limits"]
    length=hi-lo
    assert length==row["panels"]
    eps1,eps2=map(arb,row["epsilon"])
    data=[]
    errors=[arb(0),arb(0)]
    for j in range(lo,hi):
        old=trial(row,step,j+1,length,"legacy")
        fixed=trial(row,step,j+1,length,"centered")
        opt=best(choices(row,j+1,length,"centered"))
        assert opt["cost"]<=fixed["cost"]
        ev=arb(opt["vertex_error"])/length
        et=arb(opt["triangle_error"])/length
        errors[0]+=ev
        errors[1]+=et
        data.append(dict(node=i+1,lower=j,upper=j+1,legacy_step=step,
           legacy_vertex=old["vertex"],legacy_triangle=old["triangle"],
           fixed_vertex=fixed["vertex"],fixed_triangle=fixed["triangle"],
           step=opt["step"],vertex=opt["vertex"],triangle=opt["triangle"],
           vertex_error=display(ev),triangle_error=display(et),
           arithmetic_per_amplitude=display(real(arithmetic_charges(row["product_nodes"]//length,1)[0]))))
    assert all(v<eps2/8 for v in errors)
    charge=series_charge(real(x/2),length,13)
    assert charge<eps2/8
    # A gate on the entire weighted sum including nodes, parameters, and additions.
    dalitz_order=[10,13][i]
    amplitude_error,density_error=arithmetic_charges(row["product_nodes"],dalitz_order)
    arithmetic=[real(amplitude_error)]*2
    assert all(v<limit/8 for v,limit in zip(arithmetic,(eps1,eps2)))
    total1=arb(outer["total"][0])+arithmetic[0]
    total2=arb(outer["total"][1])+sum(errors)+charge+arithmetic[1]
    assert total1<eps1 and total2<eps2
    centers=json.loads((ROOT/"output/data/o4_four_medium.json").read_bytes(),parse_float=Q)["nodes"]
    proxy=json.loads((ROOT/"research/o4_handoff_2026-12-11/opus/amplitude_scale.json").read_bytes(),parse_float=Q)
    target=Q(centers[row["x"]]["F5"])*[Q(1,5),3][i]
    dalitz=dalitz_tail(x,dalitz_order)
    assert dalitz<target/50
    center_arithmetic=real(density_error)
    assert center_arithmetic<real(target)/200
    scale=proxy[row["x"]]
    indicative=real(scale["A1"])*total2+real(scale["A2"])*total1+total1*total2/384
    fraction=(indicative+real(dalitz)+center_arithmetic)/real(target)
    assert fraction<1
    costs={prefix or "selected":sum(r[prefix+"vertex"]+r[prefix+"triangle"]**2 for r in data)
           for prefix in ("legacy_","fixed_","")}
    return dict(x=row["x"],log_limits=[lo,hi],per_panel=data,outer=outer,
        absolute_amplitude_targets=row["epsilon"],vertex=display(errors[0]),triangle=display(errors[1]),
        scalar_series=display(charge),arithmetic_caps=list(map(display,arithmetic)),
        amplitude_totals=list(map(display,[total1,total2])),dalitz_order=dalitz_order,
        density_dalitz_error=display(real(dalitz)),density_arithmetic_cap=display(center_arithmetic),
        density_design_target=display(real(target)),proxy_fraction_only=display(fraction),
        panel_cost_keys=costs)


if __name__=="__main__":
    ctx.prec=224
    results=[node(i) for i in range(2)]
    for item in results:
        print(item["x"],item["panel_cost_keys"],item["amplitude_totals"],item["proxy_fraction_only"])
        print([(row["vertex"],row["triangle"],row["step"]) for row in item["per_panel"]])
    with (HERE/"orders.csv").open("w",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(results[0]["per_panel"][0]))
        writer.writeheader()
        for item in results:
            writer.writerows(item["per_panel"])
    (HERE/"layers.json").write_text(json.dumps(results,indent=2))
