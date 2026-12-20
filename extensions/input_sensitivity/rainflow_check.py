import numpy as np

from study_inputs import arguments, damage, inputs, write


def count(samples):
    seq = samples[np.r_[True, np.diff(samples) != 0]]
    diff = np.diff(seq)
    peaks = seq[np.r_[True, (diff[:-1] * diff[1:]) < 0, True]]
    stack, result = [], []
    for point in peaks.tolist():
        stack.append(point)
        while len(stack) >= 3:
            a, b, c = stack[-3:]
            if abs(c - b) < abs(b - a):
                break
            if len(stack) == 3:
                result.append((a, b, 0.5))
                stack.pop(0)
            else:
                result.append((a, b, 1.0))
                del stack[-3:-1]
    result.extend((a, b, 0.5) for a, b in zip(stack, stack[1:]))
    x, y, n = np.asarray(result).T
    return np.minimum(x, y), np.maximum(x, y), n


def compare(observed, reference, tol, *, stress=False):



    def order(triplet):
        a, b, n = triplet
        keys = np.lexsort((b, np.round(a, 7), n))
        return a[keys], b[keys], n[keys]
    lo, hi, n = order(observed)
    a, b, m = order(reference)
    assert len(n) == len(m) and np.array_equal(n, m)
    err = max(np.max(abs(lo - a)), np.max(abs(hi - b)))
    assert err <= tol, err
    if stress:
        return err, np.sum(n * damage(hi - lo)), np.sum(m * damage(b - a))
    return err


def main():
    root, out = arguments('Count cycles on every transformed time series and compare with mapped load cycles.')
    curves, history, weights, (u, v, n, idx) = inputs(root)
    rows = []
    for k, case in enumerate(history):
        path = root / "data/source_originals" / case["path"].replace(chr(92), "/")

        samples = 0.001 * np.loadtxt(path, skiprows=4, usecols=8, encoding="utf-8-sig")
        assert samples.size == int(case["n_rows"]) and np.isfinite(samples).all()
        mask = (idx == k)
        lo, hi, repeats = u[mask], v[mask], n[mask]
        moment_err = compare(count(samples), (lo, hi, repeats), 1e-7)
        for (weld, beta), (x, y, factor) in curves.items():
            assert x[0] <= samples.min() <= samples.max() <= x[-1]

            direct = count(np.interp(samples, x, y) * factor)
            mapped = np.interp(hi, x, y) * factor, np.interp(lo, x, y) * factor, repeats
            err, a, b = compare(direct, mapped, 1e-9, stress=True)
            assert b > 0
            rel = abs(a - b) / b
            assert rel <= 1e-10
            rows.append(dict(case_id=k+1, hotspot=weld, beta=beta, time_rows=len(samples),
                             cycle_rows=len(repeats), half_rows=int(sum(repeats == 0.5)),
                             max_moment_endpoint_error_kNm=moment_err,
                             max_stress_endpoint_error_MPa=err, direct_damage=a,
                             mapped_damage=b, relative_error=rel,
                             history_weight=weights["Mean"][k]))
    summary = []
    for weld, beta in curves:
        r = [row for row in rows if row["hotspot"] == weld and row["beta"] == beta]
        assert len(r) == 342 and sum(z["cycle_rows"] for z in r) == len(u)
        direct, mapped = (sum(z["history_weight"] * z[col] for z in r)
                          for col in ("direct_damage", "mapped_damage"))
        summary.append(dict(hotspot=weld, beta=beta, histories=len(r), cycle_rows=len(u),
                            half_rows=sum(z["half_rows"] for z in r),
                            max_stress_endpoint_error_MPa=max(z["max_stress_endpoint_error_MPa"] for z in r),
                            max_history_relative_error=max(z["relative_error"] for z in r),
                            direct_damage=direct, mapped_damage=mapped,
                            relative_error=abs(direct - mapped) / mapped))
    write(out / "rainflow_histories.csv", rows)
    write(out / "rainflow_summary.csv", summary)
    for key in ("max_moment_endpoint_error_kNm", "max_stress_endpoint_error_MPa", "relative_error"):
        print(key, max(z[key] for z in rows))
    print("Max relative error after weighting:", max(z["relative_error"] for z in summary))


if __name__ == "__main__":
    main()

