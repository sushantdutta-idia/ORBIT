#!/usr/bin/env python3
"""Put the peeled sources back into a target's final images.

Peeling takes each bright off-axis source out of the data with the gains
the antennas had towards it, and the target's final images are made from
what is left: the sources peeled are not in them. This puts each one back
as it was taken out, its own model restored at the final image's beam:
- the model is its peel recipe's final one (``wsclean_robust_0_I-MFS-model.fits``
  of ``peel/recipe_<source>``), made from its data calibrated towards it;
  only the source's own emission is taken from it: the islands of the
  recipe's image above 5 times its noise that reach a tenth of the
  source's peak, grown by a beam. The recipe's clean also modelled the
  artefacts beside the source, as small components of either sign; put
  back, those would be counted as sources, so they are left out, and the
  record says how much;
- each model pixel goes to where it lies on the sky, on the final image's
  grid (both are SIN projections; the recipe's is centred on the source);
- convolved with the final image's restoring beam, it is added to that
  image, as WSClean restores its own model;
- divided by the same primary beam as the image, it is added to the
  corrected image.

For each final image ``<name>-MFS-image.fits`` this writes
``<name>-MFS-image-restored.fits`` and, where the image was corrected for
the primary beam, ``<name>-MFS-image-restored.pbcor.fits``, and a record ``<name>-restored.json``: each source's flux as the telescope saw it, where it lies, the beam there, and whether it lies in the corrected area. The images themselves are left as they are.

Run from the folder the chain was run from: the peel's records name their files from there.

Example::

    python3 restore_peeled.py --workdir target_directory --target target_name
"""

# Author: Sushant Dutta

import os
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# This folder holds the pipeline's own inspect.py; see diagnose_noise_floor.
if sys.path and os.path.abspath(sys.path[0]) == SCRIPT_DIR:
    sys.path.pop(0)

import argparse
import importlib.util
import json
import math
import time
from pathlib import Path


def load_sibling(filename, name):
    spec = importlib.util.spec_from_file_location(
        name, Path(SCRIPT_DIR) / filename
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


BEAM = load_sibling("correct_primary_beam.py", "restore_peeled_beam")

RESTORED = "-MFS-image-restored.fits"
RESTORED_CORRECTED = "-MFS-image-restored.pbcor.fits"


def now():
    return time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())


def read_json(path):
    try:
        with open(path) as handle:
            return json.load(handle)
    except (OSError, ValueError):
        return None


# ---------------------------------------------------------------------------
# Where a pixel lies on the sky (SIN projection, as WSClean writes)
# ---------------------------------------------------------------------------

def grid(cards):
    """The projection of an image: centre (rad), reference pixel, cell (rad)."""

    for key in ("CTYPE1", "CTYPE2"):
        kind = str(cards.get(key, "")).upper()
        if kind and not kind.endswith("SIN"):
            raise SystemExit(f"{key} is {kind}: only SIN images are handled.")
    return {
        "ra": math.radians(float(cards["CRVAL1"])),
        "dec": math.radians(float(cards["CRVAL2"])),
        "x0": float(cards["CRPIX1"]) - 1.0,  # counting from zero
        "y0": float(cards["CRPIX2"]) - 1.0,
        "dx": math.radians(float(cards["CDELT1"])),
        "dy": math.radians(float(cards["CDELT2"])),
    }


def to_sky(projection, x, y):
    """(RA, Dec) in radians of pixels (x, y), counting from zero."""

    import numpy as np

    l = (np.asarray(x, float) - projection["x0"]) * projection["dx"]
    m = (np.asarray(y, float) - projection["y0"]) * projection["dy"]
    n = np.sqrt(np.clip(1.0 - l * l - m * m, 0.0, None))
    dec0, ra0 = projection["dec"], projection["ra"]
    dec = np.arcsin(m * np.cos(dec0) + n * np.sin(dec0))
    ra = ra0 + np.arctan2(l, n * np.cos(dec0) - m * np.sin(dec0))
    return ra, dec


def to_pixel(projection, ra, dec):
    """Pixels (x, y), counting from zero, of sky positions in radians."""

    import numpy as np

    dec0, ra0 = projection["dec"], projection["ra"]
    delta = np.asarray(ra, float) - ra0
    l = np.cos(dec) * np.sin(delta)
    m = np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(delta)
    return (projection["x0"] + l / projection["dx"],
            projection["y0"] + m / projection["dy"])


# ---------------------------------------------------------------------------
# The beam and the restoring
# ---------------------------------------------------------------------------

def restoring_beam(cards):
    """BMAJ, BMIN (arcsec) and BPA (deg) of an image, or a SystemExit."""

    try:
        return (float(cards["BMAJ"]) * 3600.0, float(cards["BMIN"]) * 3600.0,
                float(cards.get("BPA", 0.0)))
    except KeyError:
        raise SystemExit("The final image records no restoring beam (BMAJ, "
                         "BMIN): it cannot be restored onto.")


def beam_kernel(major, minor, angle, cell_x, cell_y):
    """The restoring beam on the pixel grid, peak 1, out to 3 FWHM.

    ``major``, ``minor`` are FWHM in arcsec, ``angle`` the position angle
    in degrees east of north; ``cell_x`` is CDELT1 in arcsec (negative
    where RA grows to the left, as east does), ``cell_y`` CDELT2.
    """

    import numpy as np

    half = int(math.ceil(1.5 * major / min(abs(cell_x), abs(cell_y)))) + 1
    offsets = np.arange(-half, half + 1, dtype=float)
    yy, xx = np.meshgrid(offsets, offsets, indexing="ij")
    east, north = xx * cell_x, yy * cell_y      # arcsec, as l and m run
    theta = math.radians(angle)
    along = east * math.sin(theta) + north * math.cos(theta)
    across = east * math.cos(theta) - north * math.sin(theta)
    return np.exp(-4.0 * math.log(2.0) * ((along / major) ** 2
                                          + (across / minor) ** 2))


def deposit(shape, xs, ys, fluxes):
    """Fluxes at fractional pixels, shared out among the four nearest.

    Returns the plane and how much of the flux fell outside it.
    """

    import numpy as np

    plane = np.zeros(shape)
    ny, nx = shape
    x0 = np.floor(xs).astype(int)
    y0 = np.floor(ys).astype(int)
    fx, fy = xs - x0, ys - y0
    outside = 0.0
    for ddx, ddy, weight in ((0, 0, (1 - fx) * (1 - fy)),
                             (1, 0, fx * (1 - fy)),
                             (0, 1, (1 - fx) * fy),
                             (1, 1, fx * fy)):
        px, py = x0 + ddx, y0 + ddy
        inside = (px >= 0) & (px < nx) & (py >= 0) & (py < ny)
        np.add.at(plane, (py[inside], px[inside]),
                  (fluxes * weight)[inside])
        outside += float((fluxes * weight)[~inside].sum())
    return plane, outside


def convolve(plane, kernel):
    """``plane`` convolved with ``kernel`` (odd-sized, centred), by FFT."""

    import numpy as np

    ny, nx = plane.shape
    ky, kx = kernel.shape
    size = (1 << int(math.ceil(math.log2(ny + ky))),
            1 << int(math.ceil(math.log2(nx + kx))))
    result = np.fft.irfft2(
        np.fft.rfft2(plane, size) * np.fft.rfft2(kernel, size), size)
    oy, ox = ky // 2, kx // 2
    return result[oy:oy + ny, ox:ox + nx]


# What of a peel recipe's model is the source itself. Its clean, down to
# the noise inside its mask, also modelled the artefacts beside the source
# as small components of either sign (COSMOSB401's second source: 15 of
# the 17 catalogue entries within 1' of it sat on such components once they
# were put back). The source is what lies in the islands above
# ISLAND_SIGMA times its image's noise that reach SEED_FRACTION of its
# peak, grown by a beam.
ISLAND_SIGMA = 5.0
SEED_FRACTION = 0.1


def robust_sigma(plane):
    """The noise of an image: 1.4826 times its median absolute deviation."""

    import numpy as np

    finite = plane[np.isfinite(plane)]
    if not finite.size:
        return float("nan")
    return float(1.4826 * np.median(np.abs(finite - np.median(finite))))


def flood(allowed, seeds):
    """The parts of ``allowed`` connected (8 ways) to any of ``seeds``."""

    import numpy as np

    found = np.zeros(allowed.shape, bool)
    stack = list(zip(*np.nonzero(seeds & allowed)))
    ny, nx = allowed.shape
    while stack:
        y, x = stack.pop()
        if found[y, x]:
            continue
        found[y, x] = True
        for dy in (-1, 0, 1):
            for dx in (-1, 0, 1):
                yy, xx = y + dy, x + dx
                if (0 <= yy < ny and 0 <= xx < nx and allowed[yy, xx]
                        and not found[yy, xx]):
                    stack.append((yy, xx))
    return found


def grow(mask, radius):
    """``mask`` grown by ``radius`` pixels."""

    import numpy as np

    radius = max(1, int(math.ceil(radius)))
    offsets = np.arange(-radius, radius + 1)
    yy, xx = np.meshgrid(offsets, offsets, indexing="ij")
    disc = (xx ** 2 + yy ** 2 <= radius ** 2).astype(float)
    return convolve(mask.astype(float), disc) > 0.5


def own_emission(image, residual, cards, radius=None):
    """Where a source's own emission lies in its recipe's image.

    The source sits at the image's reference pixel. Returns the mask and
    what it rests on: the noise, the peak, the islands' threshold.
    """

    import numpy as np

    projection = grid(cards)
    yy, xx = np.indices(image.shape)
    near = np.ones(image.shape, bool)
    if radius:
        near = ((xx - projection["x0"]) ** 2 + (yy - projection["y0"]) ** 2
                <= float(radius) ** 2)
    plane = np.nan_to_num(image, nan=-np.inf)
    sigma = robust_sigma(residual if residual is not None else image)
    peak = float(np.max(np.where(near, plane, -np.inf)))
    above = near & (plane > ISLAND_SIGMA * sigma)
    seeds = above & (plane >= SEED_FRACTION * peak)
    mask = flood(above, seeds)
    try:
        beam = float(cards["BMAJ"]) / abs(float(cards["CDELT2"]))
    except (KeyError, ValueError, ZeroDivisionError):
        beam = 5.0
    return grow(mask, beam) & near, {
        "noise_Jy_beam": sigma, "peak_Jy_beam": peak,
        "island_threshold_Jy_beam": ISLAND_SIGMA * sigma,
    }


def components(model_path, image_path=None, residual_path=None,
               radius=None):
    """(projection, x, y, flux, record) of a source's model components.

    With the recipe's image (and residual), only those in the source's own
    emission (``own_emission``); else every non-zero pixel within
    ``radius`` of its centre, or all of them.
    """

    import numpy as np

    _, cards, plane, _ = BEAM.read_fits(model_path)
    plane = np.nan_to_num(plane, nan=0.0)
    projection = grid(cards)
    record = {"selection": "whole model"}
    keep = plane != 0
    if image_path is not None and Path(image_path).is_file():
        _, image_cards, image, _ = BEAM.read_fits(image_path)
        residual = (BEAM.read_fits(residual_path)[2]
                    if residual_path is not None
                    and Path(residual_path).is_file() else None)
        mask, record = own_emission(image, residual, image_cards, radius)
        record["selection"] = "the source's own islands"
        keep &= mask
    elif radius:
        yy, xx = np.indices(plane.shape)
        keep &= ((xx - projection["x0"]) ** 2 + (yy - projection["y0"]) ** 2
                 <= float(radius) ** 2)
        record["selection"] = f"within {radius} pixels"
    # WSClean's multi-scale models hold rounding-level values (below a
    # millionth of the brightest) in nearly every pixel; they are counted
    # in the fluxes but are not components.
    real = np.abs(plane) > 1e-6 * float(np.abs(plane).max() or 1.0)
    record.update({
        "left_out_positive_Jy": float(plane[(plane > 0) & ~keep].sum()),
        "left_out_negative_Jy": float(plane[(plane < 0) & ~keep].sum()),
        "left_out_components": int((real & ~keep).sum()),
    })
    ys, xs = np.nonzero(keep)
    return projection, xs.astype(float), ys.astype(float), plane[ys, xs], \
        record


def restore(name, models, write=True):
    """Restore the peeled sources' models onto the images of ``name``.

    ``models`` is a list of ``{"source", "model"}``. Returns the record.
    """

    import numpy as np

    name = Path(name)
    image_path = Path(str(name) + "-MFS-image.fits")
    header, cards, image, tail = BEAM.read_fits(image_path)
    projection = grid(cards)
    major, minor, angle = restoring_beam(cards)
    kernel = beam_kernel(major, minor, angle,
                         math.degrees(projection["dx"]) * 3600.0,
                         math.degrees(projection["dy"]) * 3600.0)
    beam_path = Path(str(name) + "-MFS-pb.fits")
    primary = None
    if beam_path.is_file():
        primary = BEAM.read_fits(beam_path)[2]

    added = np.zeros(image.shape)
    record = {"image": str(image_path), "beam_arcsec": [major, minor],
              "beam_pa_deg": angle, "sources": [], "made": now()}
    ky, kx = kernel.shape
    for item in models:
        source_grid, xs, ys, fluxes, chosen = components(
            item["model"], item.get("image"), item.get("residual"),
            item.get("radius"))
        ra, dec = to_sky(source_grid, xs, ys)
        fx, fy = to_pixel(projection, ra, dec)
        total = float(fluxes.sum())
        entry = {"source": item["source"], "model": str(item["model"]),
                 "model_flux_Jy": total, "components": int(fluxes.size),
                 **chosen}
        if fluxes.size:
            # Work in a box around the components, wide enough for the beam.
            left = max(int(math.floor(fx.min())) - kx, 0)
            right = min(int(math.ceil(fx.max())) + kx + 1, image.shape[1])
            low = max(int(math.floor(fy.min())) - ky, 0)
            high = min(int(math.ceil(fy.max())) + ky + 1, image.shape[0])
            if right > left and high > low:
                plane, outside = deposit((high - low, right - left),
                                         fx - left, fy - low, fluxes)
                added[low:high, left:right] += convolve(plane, kernel)
            else:
                outside = total
            centre_ra, centre_dec = to_sky(
                source_grid, source_grid["x0"], source_grid["y0"])
            cx, cy = to_pixel(projection, centre_ra, centre_dec)
            ix, iy = int(round(float(cx))), int(round(float(cy)))
            within = (0 <= ix < image.shape[1] and 0 <= iy < image.shape[0])
            beam_there = (float(primary[iy, ix]) if within and primary is not
                          None and np.isfinite(primary[iy, ix]) else None)
            entry.update({
                "ra_deg": math.degrees(float(centre_ra)) % 360.0,
                "dec_deg": math.degrees(float(centre_dec)),
                "pixel": [float(cx), float(cy)],
                "flux_outside_image_Jy": outside,
                "primary_beam": beam_there,
                "in_corrected_area": beam_there is not None,
                "corrected_flux_Jy": (total / beam_there if beam_there
                                      else None),
            })
        record["sources"].append(entry)

    restored = image + added
    record["restored"] = str(Path(str(name) + RESTORED))
    if write:
        BEAM.write_fits(record["restored"], header, restored, tail)
    if primary is not None:
        holds = np.isfinite(primary) & (primary > 0)
        corrected = np.full(image.shape, np.nan)
        corrected[holds] = restored[holds] / primary[holds]
        record["restored_corrected"] = str(Path(str(name) + RESTORED_CORRECTED))
        if write:
            BEAM.write_fits(record["restored_corrected"], header, corrected,
                            tail)
    else:
        record["restored_corrected"] = None
    if write:
        with open(Path(str(name) + "-restored.json"), "w") as handle:
            json.dump(record, handle, indent=2)
    return record


# ---------------------------------------------------------------------------
# A target's peeled sources and final images
# ---------------------------------------------------------------------------

def peeled_models(folder):
    """The model each peeled source was taken out with, in peeling order."""

    folder = Path(folder)
    peel = read_json(folder / "peel" / "peel_report.json") or {}
    found = []
    for source in peel.get("sources") or {}:
        record = read_json(folder / "peel" / source / "peel.json") or {}
        prefix = record.get("source_model")
        if not prefix:
            raise SystemExit(
                f"{folder / 'peel' / source / 'peel.json'} records no source "
                "model: the source was not taken out, or not by this chain."
            )
        model = Path(str(prefix) + "-MFS-model.fits")
        if not model.is_file():
            raise SystemExit(
                f"No model at {model}: run from the folder the chain was run "
                "from, where the peel's records name their files."
            )
        found.append({
            "source": source,
            "model": str(model),
            "image": str(prefix) + "-MFS-image.fits",
            "residual": str(prefix) + "-MFS-residual.fits",
            "radius": record.get("radius_pixels"),
        })
    return found


def image_names(entry):
    """The WSClean names of a target's final images, robust 0 first."""

    names = []
    result = entry.get("result") or {}
    if result.get("name"):
        names.append(result["name"])
    for extra in (entry.get("extra_images") or {}).values():
        image = extra.get("image") or ""
        if image.endswith("-MFS-image.fits"):
            names.append(image[:-len("-MFS-image.fits")])
    return names


def run(args):
    folder = Path(args.workdir) / args.target
    entry = read_json(folder / "target_report.json")
    if not isinstance(entry, dict):
        raise SystemExit(f"No record of {args.target} in {args.workdir}.")
    names = args.name or image_names(entry)
    if not names:
        raise SystemExit(f"{args.target} has no final image yet.")
    models = peeled_models(folder)
    if not models:
        print(f"{args.target}: no source was peeled; nothing to put back.")
        return 0
    for name in names:
        record = restore(name, models)
        print(f"\n{record['restored']}")
        for source in record["sources"]:
            print(
                f"  {source['source']}: {1e3 * source['model_flux_Jy']:.2f} "
                f"mJy as seen ({source['selection']}; left out "
                f"{1e3 * source['left_out_positive_Jy']:+.2f} and "
                f"{1e3 * source['left_out_negative_Jy']:+.2f} mJy in "
                f"{source['left_out_components']} components)"
                + (f", {1e3 * source['corrected_flux_Jy']:.2f} mJy corrected "
                   f"(primary beam {source['primary_beam']:.2f})"
                   if source.get("corrected_flux_Jy") else
                   ", outside the corrected area")
            )
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--workdir", required=True,
                        help="run_targets.py's work folder")
    parser.add_argument("--target", required=True)
    parser.add_argument("--name", nargs="+",
                        help="the final images' WSClean names (default: the "
                        "chain's record of them)")
    args = parser.parse_args(argv)
    return run(args)


if __name__ == "__main__":
    raise SystemExit(main())
