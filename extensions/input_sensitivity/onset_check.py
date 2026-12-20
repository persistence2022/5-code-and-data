import numpy as np

from full_record import first_tie, frontier, probabilities, response
from study_inputs import arguments, inputs, ranges, read, write


def main():
    root, out = arguments('Compare four onset laws against full-record damage frontiers at finite amplitudes.')
    curves, _, weights, (u, v, n, idx) = inputs(root)
    mass = weights["Mean"][idx] * n
    funcs = {key: response(ranges(c, u, v), mass) for key, c in curves.items()}
    source = read(root / "results/coupling_limits/onset_coefficients.csv")
    assert len(source) == 30
    rows = []
    intervals = 2 ** 14
    for p in source:
        weld = p["hotspot"]
        high, low = [funcs[weld, float(p["beta_" + state])] for state in ("high", "low")]
        tie = first_tie(high, low)
        assert abs(tie - float(p["first_tie"])) < 1e-12
        for j in range(3, 9):
            lam = 2. ** (-j)
            amplitude = tie / (1 - lam)
            x, vtail = frontier(high, low, amplitude, intervals)
            for law in ("uniform", "triangular"):
                tri = law == "triangular"
                fine = probabilities(x, vtail, tri)
                coarse = probabilities(x[::2], vtail[::2], tri)
                for k, mode in enumerate(("independent", "maximum")):
                    power = (2 if k == 0 else 1) * (2 if tri else 1)
                    coefficient = float(p["leading_" + law + "_" + mode])
                    asymptote = coefficient * lam ** power
                    rows.append(dict(pair_id=int(p["pair_id"]), hotspot=weld, law=law,
                                     dependence=mode, first_tie=tie, epsilon=amplitude,
                                     normalized_excess=lam, exponent=power,
                                     coefficient=coefficient, leading_term=asymptote,
                                     intervals=intervals, probability=fine[k],
                                     relative_error=abs(fine[k] / asymptote - 1),
                                     normalized_grid_change=abs(fine[k] - coarse[k]) / asymptote,
                                     grid_allowance=fine[k + 2]))
    write(out / "onset_convergence.csv", rows)
    summary = []
    for j in range(3, 9):
        for law in ("uniform", "triangular"):
            for mode in ("independent", "maximum"):
                selected = [r for r in rows if r["law"] == law and r["dependence"] == mode
                            and r["normalized_excess"] == 2. ** (-j)]
                assert len(selected) == 30
                summary.append(dict(normalized_excess=2. ** (-j), law=law, dependence=mode,
                                    max_relative_error=max(z["relative_error"] for z in selected),
                                    median_relative_error=np.median([z["relative_error"] for z in selected]),
                                    max_normalized_grid_change=max(z["normalized_grid_change"] for z in selected)))
    write(out / "onset_summary.csv", summary)


if __name__ == "__main__":
    main()

