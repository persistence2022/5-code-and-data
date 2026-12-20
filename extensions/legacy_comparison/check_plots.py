import numpy as np
import pymupdf


def points(lines):
    seq = lines["items"]
    assert all(segment[0] == "l" for segment in seq)
    return np.asarray([seq[0][1]] + [segment[2] for segment in seq])


def axis(grid, labels):
    assert len(grid) == len(labels), "Check the PDF edition and page geometry."
    tick = np.sort(grid)
    scale = np.poly1d(np.polyfit(tick, labels, 1))
    np.testing.assert_allclose(scale(tick), labels, atol=1e-4 * abs(labels[1]-labels[0]))
    return scale


def inspect(pdf, fx, stress, old):

    with pymupdf.open(pdf) as doc:
        paths = doc[118].get_drawings()
        totals = doc[119].get_drawings()

    grid = [p["rect"] for p in totals if len(p["items"]) == 1 and 200 < p["rect"].y0 < 300]
    beta = axis([r.x0 for r in grid if 85 < r.height < 86], np.arange(50, 101, 10))
    damage = axis([r.y0 for r in grid if 163 < r.width < 164], np.arange(5, 0, -1) * 0.2)
    series = [points(p) for p in totals if len(p["items"]) == 5 and p["rect"].width > 135]
    assert len(series) == 2
    series.sort(key=lambda a: a[0,1])
    output = []
    for i, name in enumerate(("TC1-18", "TC2-18")):
        levels = beta(series[i][:,0])
        np.testing.assert_allclose(levels, np.arange(100, 49, -10), atol=0.001)
        discrepancy = abs(damage(series[i][:,1]) - old[i])
        assert discrepancy.max() < 0.00005

        pane = [p for p in paths if (p["rect"].x0 > 250) == i]
        grid = [p["rect"] for p in pane if len(p["items"]) <= 2]
        moment = axis([r.x0 for r in grid if 79.5 < r.height < 79.6
                       and r.y0 > 480 and r.width < 0.01], np.arange(-2, 4) * 1e5)
        sigma = axis([r.y0 for r in grid if 100 < r.width < 152.1
                      and 482 < r.y0 < 558], np.arange(600, -401, -200))
        family = [points(p) for p in pane if len(p["items"]) == 30 and p["rect"].width > 100]
        assert len(family) == 6

        family.sort(key=lambda a: a[0,1], reverse=True)
        xy = np.asarray(family)
        assert xy.shape == (6, 31, 2) and np.all(np.diff(xy[:,:,0]) > 0)
        mx, sy = moment(xy[:,:,0]), sigma(xy[:,:,1])
        arm = np.sum(mx * fx) / (len(family)*np.sum(fx**2))
        output.append([name, mx.size, f"{arm:.6f}", f"{abs(mx-92.5*fx).max():.6f}",
                       f"{abs(sy-stress[i]).max():.6f}", len(levels),
                       f"{discrepancy.max():.8f}", int((discrepancy < 0.00005).sum())])
    return output

