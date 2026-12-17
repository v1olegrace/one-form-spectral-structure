"""Remove the fixed scalar truncation on every original six-point validation geometry."""
import json
from flint import ctx
from ball_engine import HERE, geometry, weighted, discretize, PHYSICAL
from finite_rule import analytic
from validate_terms import floating, engine


def check(record):
    ctx.prec=192
    args=geometry(record["node"]-1,record["panel"]+4)
    exact=weighted(*args[:-1],include_ward=True,moment_rule=analytic)
    encoded=discretize(exact)
    stable=floating(engine,args)
    changes=0
    worst=[0.,0.]
    for entry in record["entries"]:
        key=tuple(entry["polarization"])
        for i in (0,1):
            if list(encoded[key][i])!=entry["integers"][i]:
                changes+=1
            dist=abs(exact[key][i]-complex(stable[i][key]))
            if not dist<2.**-52:
                raise ArithmeticError("Discrepancy exceeds one quantum")
            worst[i]=max(worst[i],float(dist.upper()))
    return dict(node=record["node"],panel=record["panel"],precision=ctx.prec,
                changed_complex_integers=changes,terms=2*len(exact),physical=2*len(PHYSICAL),
                largest_errors=worst)


if __name__=="__main__":
    rows=[check(record) for record in json.loads((HERE/"terms.json").read_bytes())]
    print([r["changed_complex_integers"] for r in rows])
    (HERE/"series_check.json").write_text(json.dumps(rows,indent=1))
