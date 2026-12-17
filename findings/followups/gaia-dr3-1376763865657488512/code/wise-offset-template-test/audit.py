"""Reproduce the J154900.14+385924.1 optical and AllWISE checks.

Example: python audit.py --out j1549-run
Dependencies: numpy, scipy, astropy, matplotlib, pillow, requests.
All offsets are in arcsec, positive east and north. No random sampling.
"""
import argparse
import csv
from pathlib import Path
import warnings

import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
from scipy.ndimage import gaussian_filter, map_coordinates, maximum_filter
from scipy.optimize import least_squares

from fetch import RA, DEC, fetch

PIX = 1.375  # Atlas pixel scale in arcsec
Y, X = np.mgrid[-13:14, -13:14]
R = np.hypot(X, Y) * PIX
warnings.simplefilter("ignore", FITSFixedWarning)


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fit(image, east, north, radius, sigma, slope=False):
    """Circular Gaussian core plus sky. Only use this for locating the source."""
    keep = (np.hypot(east, north) < radius) & np.isfinite(image)
    f, x, y = image[keep], east[keep], north[keep]
    bg = np.percentile(f, 20)

    def residual(q):
        a, b, logs, peak, sky = q[:5]
        model = peak*np.exp(-0.5*((x-a)**2+(y-b)**2)/np.exp(2*logs)) + sky
        if slope:
            model += q[5]*x + q[6]*y
        return model - f

    init = [0, 0, np.log(sigma), f.max()-bg, bg] + ([0, 0] if slope else [])
    return least_squares(residual, init, max_nfev=150).x


def optical(data, out):
    """Use Legacy residuals, but do our own half-turn subtraction for PS1."""
    peaks, panels, rows = {}, {}, []
    for label in ["Legacy g", "Legacy r", "PS1 g", "PS1 r", "PS1 i"]:
        legacy = label.startswith("Legacy")
        band = label[-1]
        path = "legacy.fits" if legacy else f"ps1-{band}.fits"
        im, h = fits.getdata(data / path, header=True)
        im = (im["gr".index(band)] if legacy else im).astype(float)
        w = WCS(h).celestial
        x, y = w.all_world2pix([[RA, DEC]], 0)[0]
        iy, ix = np.indices(im.shape, dtype=float)
        matrix = w.pixel_scale_matrix * 3600
        e, n = np.einsum("ij,jkl->ikl", matrix, np.array([ix-x, iy-y]))
        if legacy:
            radius = np.hypot(e, n)
            d = im - np.median(im[radius > 9])
            annulus = d[(radius > 1.6) & (radius < 7)].sum()
        else:
            a, b = fit(im, e, n, 1.5, 0.5)[:2]
            dx, dy = np.linalg.solve(matrix, [a, b])
            e, n = e-a, n-b
            mirrored = [2*(y+dy)-iy, 2*(x+dx)-ix]
            good = map_coordinates(np.isfinite(im).astype(float), mirrored, order=1)
            d = im - map_coordinates(np.nan_to_num(im), mirrored, order=3)
            d[good < .999] = np.nan
            annulus = ""
        r = np.hypot(e, n)
        sector = (e > 0) & (n > 0) & (r > 2) & (r < 5)
        smooth = gaussian_filter(np.nan_to_num(d), 1.4 if legacy else 1.25)
        j = np.unravel_index(np.argmax(np.where(sector, smooth, -np.inf)), r.shape)
        peaks[label] = (e[j], n[j])
        panels[label] = (d, e, n)
        rows.append(dict(band=label, east=e[j], north=n[j], separation=r[j],
                         annulus_nanomaggies=annulus))
    save(out / "optical.csv", rows)
    return peaks, panels


def find_sources(data, out):
    """Extract aligned W3 stamps with no selection on measured W3-W1 shift."""
    d1, h1 = fits.getdata(data / "w1.fits", header=True)
    d3, h3 = fits.getdata(data / "w3.fits", header=True)
    d1, d3 = d1.astype(float), d3.astype(float)
    ref = WCS(h1).celestial
    cx, cy = ref.all_world2pix([[RA, DEC]], 0)[0]
    assert d1.shape == d3.shape
    assert np.allclose(ref.pixel_scale_matrix*3600, np.diag([-PIX, PIX]), atol=.001)
    assert np.max(abs(WCS(h3).celestial.all_world2pix([[RA, DEC]], 0)-[cx, cy])) < .01
    bg = np.nanmedian(d3)
    sig = 1.4826*np.nanmedian(abs(d3-bg))
    my, mx = np.where((maximum_filter(d3, 13) == d3) & (d3 > bg + 8*sig))
    rows, stamps, centers = [], {}, {}
    y, x = np.mgrid[-17:18, -17:18]
    radius = np.hypot(y, x)
    target = None
    for j, (i, k) in enumerate(zip(mx, my)):
        if min(i, k, d3.shape[0]-k, d3.shape[1]-i) < 19:
            continue
        s = np.s_[k-17:k+18, i-17:i+18]
        a, b = d1[s], d3[s]
        if not np.isfinite([a, b]).all():
            continue
        d = a - np.median(a[radius > 11])
        peak = d[radius < 3.6].max()
        if peak < 2:
            continue
        nearby = d[(radius > 8) & (radius < 13)].max()/peak
        q1, q3 = [fit(v, -PIX*x, PIX*y, 9.5, 2.6) for v in (a, b)]
        if not all(1.7 < np.exp(q[2]) < 5 for q in (q1, q3)):
            continue
        if np.hypot(*q1[:2]) >= 5 or np.hypot(*q3[:2]) >= 3:
            continue
        is_target = np.hypot(i-cx, k-cy) < 4
        if is_target:
            assert target is None
            target = j
        use = is_target or (peak > 50 and nearby < .1)
        loc = ref.all_pix2world([[i-q1[0]/PIX, k+q1[1]/PIX]], 0)[0]
        east, north = q3[:2] - q1[:2]
        rows.append(dict(index=j, ra=loc[0], dec=loc[1], target=bool(is_target),
                         used=bool(use), W1_peak=peak, isolation=nearby,
                         east=east, north=north))
        if use:
            centers[j] = np.array([east, north])
            stamps[j] = map_coordinates(b, [Y+17+q1[1]/PIX, X+17-q1[0]/PIX], order=3)
    save(out / "field.csv", rows)
    if target is None or len(stamps) < 5:
        raise ValueError("Check the sky position, tile and comparison sample")
    return stamps, centers, target


def norm(image):
    z = image - np.median(image[(R >= 14) & (R < 17)])
    return z/z[R <= 11].sum()


def shift(template, east, north):
    return map_coordinates(template, [Y+13-north/PIX, X+13+east/PIX], order=3)


def solve(image, profiles, radius, slope):
    mask = R <= radius
    sky = [np.ones_like(X)] + ([X, Y] if slope else [])
    design = np.stack(profiles + sky, axis=-1)[mask]
    coeff = np.linalg.lstsq(design, image[mask], rcond=None)[0]
    return coeff, image[mask] - design @ coeff


def rms(z):
    return np.sqrt(np.mean(z**2))


def pair(image, template, offset, radius=12, slope=True):
    """Keep both amplitudes signed so the controls can return negative fractions."""
    coeff, resid = solve(image, [template, shift(template, *offset)], radius, slope)
    return coeff[1]/coeff[:2].sum(), rms(resid)


def moving(image, template, radius, slope, broaden=False):
    """Fit one freely centered component, optionally with extra circular blur."""
    def residual(q):
        model = gaussian_filter(template, q[2]/PIX) if broaden else template
        return solve(image, [shift(model, *q[:2])], radius, slope)[1]
    if broaden:
        result = least_squares(residual, [0, 0, 1], bounds=([-3, -3, 0], [3, 3, 4]))
    else:
        result = least_squares(residual, [0, 0], bounds=(-3, 3))
    return result.x, rms(result.fun)


def elongated(image, template, radius, slope, fixed=False):
    """Allow a single emitter to elongate in any direction.

    Pad before convolution. The two widths are additional Gaussian sigmas
    in arcseconds, not fitted intrinsic sizes of an identified object.
    """
    padded = np.pad(template, 14)
    ft = np.fft.fft2(padded)
    fx = np.fft.fftfreq(padded.shape[0], d=PIX)
    u, v = np.meshgrid(fx, fx)

    def residual(q):
        de, dn, first, second, theta = np.r_[0., 0., q] if fixed else q
        a, b = np.cos(theta), np.sin(theta)
        power = (first*(a*u+b*v))**2 + (second*(-b*u+a*v))**2
        smooth = np.fft.ifft2(ft*np.exp(-2*np.pi**2*power)).real[14:-14, 14:-14]
        return solve(image, [shift(smooth, de, dn)], radius, slope)[1]

    start = 2 if fixed else 0
    bounds = ([-3, -3, 0, 0, -6.3][start:], [3, 3, 4, 4, 6.3][start:])
    fits = [least_squares(residual, [1, 1, 2, 1, angle][start:], bounds=bounds)
            for angle in (-.8, .8)]
    best = min(fits, key=lambda fit: fit.cost)
    return best.x, rms(best.fun)


def analyze(stamps, centers, target, peaks, out):
    controls = [i for i in stamps if i != target]
    field = np.array([centers[j] for j in controls])
    zero = np.median(field, axis=0)
    vec = centers[target] - zero
    print("Comparison sources", len(controls), "field offset", zero)
    print("Registered displacement E, N", vec, "length", np.hypot(*vec),
          "PA", np.degrees(np.arctan2(*vec)) % 360)
    anchor = peaks["Legacy g"]

    def stack(omit):
        return np.median([norm(stamps[i]) for i in controls if i != omit], axis=0)

    checks, trials, directions, leaveout = [], [], [], []
    for j, im in stamps.items():
        template = stack(j)
        frac, two = pair(im, template, anchor)
        checks.append(dict(index=j, target=j == target, fraction=frac, rms_pair=two))
        if j != target:
            f, err = pair(stamps[target], template, anchor)
            leaveout.append(dict(omitted=j, fraction=f, rms_pair=err))
    save(out / "controls.csv", checks)
    save(out / "leaveout.csv", leaveout)
    template, im = stack(target), stamps[target]
    for radius in (9, 12, 14):
        for plane in (False, True):
            fixed = rms(solve(im, [template], radius, plane)[1])
            q, free = moving(im, template, radius, plane)
            ext, wide = moving(im, template, radius, plane, True)
            pos, ellipse = elongated(im, template, radius, plane)
            _, centered = elongated(im, template, radius, plane, True)
            for label in ("Legacy g", "Legacy r", "PS1 g"):
                f, two = pair(im, template, peaks[label], radius, plane)
                trials.append(dict(radius=radius, plane=plane, anchor=label,
                                   fraction=f, rms_pair=two, rms_fixed=fixed,
                                   rms_free=free, rms_wide=wide, rms_ellipse=ellipse,
                                   rms_centered_ellipse=centered,
                                   ellipse_east=pos[0], ellipse_north=pos[1],
                                   blur_sigma=ext[2],
                                   free_east=q[0], free_north=q[1]))
    save(out / "fits.csv", trials)
    for angle in range(0, 360, 5):
        phase = np.deg2rad(angle)
        pos = np.hypot(*anchor)*np.array([np.sin(phase), np.cos(phase)])
        f, err = pair(im, template, pos)
        directions.append(dict(pa=angle, fraction=f, rms_pair=err))
    save(out / "directions.csv", directions)
    print("Best direction with two positive amplitudes",
          min((d for d in directions if 0 < d["fraction"] < 1), key=lambda d: d["rms_pair"]))
    print("Reference", next(d for d in trials if d["radius"] == 12 and d["plane"]
                            and d["anchor"] == "Legacy g"))
    return field-zero, vec


def figure(panels, anchor, controls, vec, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle
    from matplotlib.colors import AsinhNorm

    fig = plt.figure(figsize=(12, 6), facecolor="#f6f7fa")
    fig.text(.05, .91, "The infrared shift points toward the optical patch",
             weight="bold", size=20, color="#142b44")
    fig.text(.05, .845, "Gaia DR3 1376763865657488512   /   J154900.14+385924.1"
             "     •     Tim Lehmann     •     17 December 2026", color="#455d73", size=11)
    for i, (name, title, caption, scale) in enumerate([
        ("Legacy g", "Legacy Surveys   ·   g", "Catalog model subtracted", .262),
        ("PS1 g", "Pan-STARRS1   ·   g", "Opposite side subtracted", .25)
    ]):
        ax = fig.add_axes([.05+i*.30, .255, .27, .495])
        d, e, n = panels[name]
        r = np.hypot(e, n)
        sig = np.nanstd(d[(r >= 7) & (r < 9)])
        high = np.nanpercentile(d[(r > 2) & (r < 6)], 99.7)
        bounds = [e[0, 0]+scale/2, e[0, -1]-scale/2, n[0, 0]-scale/2, n[-1, 0]+scale/2]
        ax.imshow(d, extent=bounds, origin="lower", cmap="magma", interpolation="nearest",
                  norm=AsinhNorm(linear_width=max(sig*3, high/12), vmin=-.12*high, vmax=high))
        ax.add_patch(Circle(anchor, 1.18, fc="none", ec="#65f9ea", lw=1.6))
        ax.scatter([0], [0], marker="+", s=100, color="white", linewidth=1.5)
        ax.plot([-3.8, -5.8], [-5.65, -5.65], color="white", lw=2)
        ax.text(-4.8, -5.35, "2″", color="white", ha="center")
        ax.text(6.1, 5.25, "N ↑    E ←", color="white", size=9)
        ax.set(xlim=(6.8, -6.8), ylim=(-6.8, 6.8), xticks=[], yticks=[])
        ax.set_title(title, loc="left", size=12, color="#142b44", pad=8)
        ax.set_xlabel(caption, color="#4e6278", labelpad=8)
    ax = fig.add_axes([.685, .31, .264, .421], facecolor="#f6f7fa")
    ax.spines[["top", "right"]].set_visible(False)
    ax.axhline(0, color="#cbd5e1", lw=1)
    ax.axvline(0, color="#cbd5e1", lw=1)
    ax.plot([0, anchor[0]], [0, anchor[1]], "--", color="#589387", lw=1)
    ax.scatter(*controls.T, s=22, c="#8593a6", lw=0)
    ax.scatter(*vec, s=76, c="#cb441e", zorder=4)
    ax.scatter(*anchor, s=100, facecolor="none", edgecolors="#008375", lw=2)
    for pos, label, color in [(anchor, "Optical patch", "#00746b"), (vec, "WISE shift", "#b23915")]:
        ax.annotate(label, pos, xytext=(9, 0), textcoords="offset points", color=color, va="center")
    ax.set(xlim=(3.25, -1.05), ylim=(-1, 2.65), xlabel="East offset (arcsec)", ylabel="North offset (arcsec)")
    ax.set_aspect("equal", adjustable="box")
    ax.set_title("12 μm relative to 3.4 μm", loc="left", size=12, color="#142b44", pad=12)
    fig.text(.05, .118, "Crosses mark the star. Circles mark the optical patch. Gray points show the "
             f"{len(controls)} field references after registration.", size=11, color="#142b44")
    fig.text(.05, .062, "Optical panels use different stretches. The dark mirror image in the middle panel "
             "is a subtraction artifact. WISE blends the two positions.", size=10, color="#455d73")
    fig.savefig(out / "offset.webp", dpi=155, pil_kwargs={"quality": 89})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("j1549-run"))
    out = parser.parse_args().out
    data = out / "data"
    fetch(data)
    peaks, panels = optical(data, out)
    stamps, centers, target = find_sources(data, out)
    controls, vec = analyze(stamps, centers, target, peaks, out)
    figure(panels, peaks["Legacy g"], controls, vec, out)


if __name__ == "__main__":
    main()
