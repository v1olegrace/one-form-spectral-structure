"""Isolate one ordering in a private process. The engine on disk stays unchanged."""
import sys
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "reproducibility"))
import o4_gates as gates
import o4_two_loop_numeric as engine


def sample(config, momenta, xi, nu, nt):
    original, all_orders = engine._diagram_set, engine.ORIENTATIONS
    records = []
    def capture(*args):
        one, two = original(*args)
        records.append(np.stack(two))
        return one, two
    try:
        engine.ORIENTATIONS = [(1, 2, 3)]
        engine._diagram_set = capture
        one, by, margin = engine._chunk_values(config, momenta, xi, nu, nt, False)
        base, _, _ = engine._chunk_values(config, momenta, 0, nu, nt, True)
    finally:
        engine.ORIENTATIONS, engine._diagram_set = all_orders, original
    assert len(records) == 2 and records[0].shape[0] == 10 and margin > 0
    diagrams = (records[0]-records[1])/4
    result = dict(one=one-base, self_energy=diagrams[0], vertex=diagrams[4],
                  triangle=diagrams[8], on_shell=diagrams.sum(0)+5*by["xi_d_one"]/8)
    return result


def measure(nu, nt):
    points, _ = gates.fund_rule(3)
    config = engine.Config(*gates.dalitz_config(points[4]))
    directions, _ = engine.sphere3_rule(4, 4, 8)
    # The first half lies on a single hemisphere.
    half = len(directions)//2
    directions = np.concatenate([directions[:half], -directions[:half]])
    report = dict(vertex_order=nu, triangle_order=nt, directions=len(directions),
                  dalitz=points[4].tolist(), xi=0.721008272056845, rows=[])
    previous = {}
    for radius in (20, 40, 80, 160, 320):
        momenta = engine.wick(radius*directions)
        arrays = sample(config, momenta, report["xi"], nu, nt)
        opposite = sample(config, momenta[:half], -report["xi"], nu, nt)
        values = {}
        for name, array in arrays.items():
            forward, backward = np.split(array, 2)
            scale = np.max(np.abs(array))
            pair = np.max(np.abs((forward+backward)/2))
            error = np.max(np.abs(backward-opposite[name]))/scale
            assert error < 1e-8
            record = dict(raw=float(scale), paired=float(pair), inversion_relative=float(error))
            if previous:
                for key in ("raw","paired"):
                    record[key+"_exponent"] = float(np.log2(previous[name][key]/record[key]))
            values[name] = record
        report["rows"].append(dict(radius=radius, values=values))
        previous = values
    return report


if __name__ == "__main__":
    runs = [measure(16,10), measure(24,16)]
    for run in runs:
        for name, data in run["rows"][-1]["values"].items():
            print(name, data)
    (HERE/"ordering_probe.json").write_text(json.dumps(runs, indent=2))
