"""Independent convergence check of the one-loop Feynman parameter reference."""
import json
from stable_engine import HERE, gates, np


def compare():
    p,pols=gates.dalitz_config([.21,.33,.46])
    boxes=[gates.box_tensor(p,pols,.8,n) for n in (8,12,16)]
    grids=json.loads((HERE/"integrated_ward.json").read_bytes())
    changes=[float(np.max(abs(a-b))) for a,b in zip(boxes,boxes[1:])]
    discrepancies=[float(np.max(abs(boxes[-1].ravel()-r["physical_one"]))) for r in grids]
    print(changes,discrepancies)
    return dict(orders=[8,12,16],successive_maxima=changes,outer_differences=discrepancies,
                reference=boxes[-1].real.ravel().tolist(),
                imaginary_max=float(np.max(abs(boxes[-1].imag))))


if __name__=="__main__":
    (HERE/"box_check.json").write_text(json.dumps(compare(),indent=1))
