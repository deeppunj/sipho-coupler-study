"""
Taper study: which edge coupler shape loses the least light AND can be made?

THE QUESTION
    Session 1 used a tip of 0.25 um and a taper of 300 um. Nobody had
    checked the light lost ALONG the taper, or the foundry's length rule.

THE FOUNDRY RULE (CORNERSTONE SiN design guidelines, layer 203)
    - No strip may be narrower than 0.25 um.
    - Strips narrower than 0.35 um may be at most 20 um long, because the
      thin line of resist that protects them can become unstable.
    The 300 um taper stays below 0.35 um for 31.6 um, so it breaks the rule.

THE NEW SHAPE: two sections instead of one

    fiber  tip ---====########################  1.2 um, chip
               |20 um|      second length      |
                    0.35 um wide here

THE METHOD: cut the taper into thin slices
    1. In each slice, find the patterns ("modes") in which light can travel.
    2. From slice to slice, check how much light stays in the main mode.
    3. Light that leaves the main mode is lost for the chip.
    The professional name is eigenmode expansion (EME).

LIMITS
    Scalar model (no polarization), smooth walls, no reflections, and thick
    glass on all sides. The real chip has only 2 um of glass on top, so the
    real loss can be higher. Numbers are good to about 0.02 dB in this model.

All lengths are in micrometers (um).
"""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

# modesolver.py is in the main folder of the repo, one level above this file.
# We add that folder to Python's search list, so that the import works.
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
from modesolver import rect_index  # noqa: E402

# --- Physics: the same values as in coupler_study.py -----------------------
WAVELENGTH = 1.55     # um
N_SIN = 1.98          # refractive index of silicon nitride
N_GLASS = 1.444       # refractive index of the glass around it
THICKNESS = 0.30      # um, thickness of the silicon nitride

# --- Foundry rule ----------------------------------------------------------
STABLE_WIDTH = 0.35   # um, from this width on there is no length limit
MAX_NARROW = 20       # um, longest allowed strip below that width

# --- Calculation settings --------------------------------------------------
WIDE = 1.2            # um, width of the chip waveguide
BOX_X, BOX_Y = 8, 6   # um, size of the calculated area (one quarter)
STEP = 0.05           # um, size of one grid cell
N_MODES = 40          # number of light patterns followed in each slice

K0 = 2 * np.pi / WAVELENGTH


def second_derivative(n):
    """Matrix that computes a second derivative on n grid points."""
    middle = -2 * np.ones(n)

    # The shape is symmetric, so we calculate only one quarter of it.
    # This changed first value acts like a mirror at the center line.
    middle[0] = -1
    side = np.ones(n - 1)
    return sp.diags([side, middle, side], [-1, 0, 1]) / STEP**2


def modes_of_slice(width):
    """Return the propagation constants and patterns for one strip width."""
    x = np.arange(STEP / 2, BOX_X, STEP)
    y = np.arange(STEP / 2, BOX_Y, STEP)

    # Map of the refractive index: nitride in the middle, glass around it.
    index = rect_index(x, y, width, THICKNESS, N_SIN, N_GLASS)

    # The scalar wave equation written as one large, mostly empty matrix.
    matrix = (
        sp.kron(second_derivative(len(x)), sp.eye(len(y)))
        + sp.kron(sp.eye(len(x)), second_derivative(len(y)))
        + sp.diags((K0 * index).ravel() ** 2)
    ).tocsc()

    # Its eigenvectors are the modes. "sigma" tells the solver where to look.
    guess = (K0 * (N_SIN if width > 0.6 else 1.6)) ** 2
    values, patterns = spla.eigsh(matrix, k=N_MODES, sigma=guess, which="LM")

    # Sort them, so that mode number 0 is the main one.
    order = np.argsort(values)[::-1]
    return np.sqrt(values[order]), patterns[:, order]


def taper_loss(betas, handovers, slice_lengths):
    """Loss in dB of the main mode, from the tip to the wide end."""

    # Start with all the light in the main mode (number 0).
    light = np.zeros(N_MODES, dtype=complex)
    light[0] = 1

    for beta, handover, dz in zip(betas, handovers, slice_lengths):
        # Travel through the slice: every mode turns its own phase.
        light = light * np.exp(1j * beta * dz)

        # Enter the next slice: the light spreads over the new modes.
        light = handover @ light

    # What is left in the main mode reaches the chip.
    return -10 * np.log10(abs(light[0]) ** 2)


if __name__ == "__main__":

    # Widths at which we cut the taper. The narrow part gets finer steps,
    # because the light spot changes fastest there.
    widths = np.round(np.concatenate([
        np.arange(0.25, 0.3499, 0.005), np.arange(0.35, 1.2001, 0.025)]), 4)

    print("Calculating", len(widths), "slices, about one minute ...")
    solved = [modes_of_slice(w) for w in widths]
    betas = [beta for beta, _ in solved]

    # How the modes of one slice fit onto the modes of the next slice.
    handovers = [b[1].T @ a[1] for a, b in zip(solved[:-1], solved[1:])]

    # Loss from the fiber to each tip, from the earlier tip sweep.
    with open(ROOT / "results" / "tip_sweep.csv") as file:
        fiber_loss = {round(float(row["tip_w_um"]), 2): float(row["UHNA7 (MFD 3.2 um)"])
                      for row in csv.DictReader(file)}

    # --- The old shape: one straight taper, 300 um ------------------------
    steps = np.diff(widths)
    old = fiber_loss[0.25] + taper_loss(betas, handovers, 300 * steps / (WIDE - 0.25))
    narrow = 300 * (STABLE_WIDTH - 0.25) / (WIDE - 0.25)
    print(f"Old shape: total loss {old:.2f} dB, but {narrow:.1f} um is narrower "
          f"than 0.35 um (limit {MAX_NARROW} um)")

    # --- New shapes that obey the rule ------------------------------------
    second_lengths = [20, 30, 50, 80, 100, 130, 170]
    fig, ax = plt.subplots(figsize=(8, 4))
    results = []

    for tip in (0.25, 0.28, 0.32):
        first = int(np.argmin(abs(widths - tip)))   # slice where this tip starts
        w = widths[first:]
        step = np.diff(w)
        narrow_part = w[:-1] < STABLE_WIDTH - 1e-9

        totals = []
        for second in second_lengths:
            # Share the 20 um and the second length over the slices.
            lengths = np.where(narrow_part,
                               MAX_NARROW * step / (STABLE_WIDTH - tip),
                               second * step / (WIDE - STABLE_WIDTH))
            total = fiber_loss[tip] + taper_loss(betas[first:], handovers[first:], lengths)
            totals.append(total)
            results.append((total, tip, second))

        print(f"Tip {tip:.2f} um:", ", ".join(
            f"{MAX_NARROW + s} um = {t:.2f} dB" for s, t in zip(second_lengths, totals)))
        ax.plot([MAX_NARROW + s for s in second_lengths], totals, "o-", label=f"tip {tip:.2f} um")

    # Choose the shortest shape that is within 0.02 dB of the best one.
    # Smaller differences are below the accuracy of this calculation.
    best = min(results)[0]
    good = [r for r in results if r[0] <= best + 0.02]
    total, tip, second = min(good, key=lambda r: r[2])
    print(f"Choice: tip {tip} um, {MAX_NARROW} + {second} um, total loss {total:.2f} dB")

    ax.axhline(old, color="gray", linestyle="--", label="old shape, breaks the rule")
    ax.set_xlabel("Total length of the coupler (um)")
    ax.set_ylabel("Fiber loss + taper loss (dB)")
    ax.set_title("Edge couplers that obey the foundry rule")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / "taper_study.png", dpi=150)
    print("Saved figures/taper_study.png")