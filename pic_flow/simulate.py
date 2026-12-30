"""
Simulation: how much light comes out of the circuit at each wavelength?

WHAT THIS FILE DOES
    1. Takes the circuit from circuit.py.
    2. Gives every part a small formula (a "model") that says how much
       light passes through it.
    3. Lets SAX combine the models into one answer for the whole chip.
    4. Plots the result and checks it against a formula.

THE IDEA
    We do not simulate every light wave inside the chip. That would take
    very long. We only ask each part: "light goes in here, how much comes
    out there?" SAX then follows the connections from part to part.

    part models  +  list of connections  ->  output of the whole circuit

UNITS
    Wavelengths and lengths are in micrometers (um), so 1.55 means 1550 nm.
    Loss is in decibels (dB): 0 dB = nothing lost, -3 dB = about half left.
"""

# numpy: arrays of numbers and basic math.
import numpy as np

# matplotlib: draws the plot.
import matplotlib.pyplot as plt

# sax: the circuit simulator. It combines the models of all parts.
import sax

# The circuit from session 2, and the foundry's design kit.
from pic_flow.circuit import circuit, kit

# Loss of one edge coupler at the fiber, in dB.

#################### VERSION 1 starts ###########################
# This number comes from the tip sweep in coupler_study.py
# (0.25 um tip, UHNA7 fiber).

#COUPLER_LOSS_DB = 0.43  # this COUPTER_LOSS_DB is for version 1
###################### VERSION 1 ENDS ##############################

################## VERSION 2 Starts ############################
# the number comes from taper.py (0.28 um tip, UHNA7 fiber, taper included)
COUPLER_LOSS_DB = 0.52 # this is for version 2
##################### VERSION 2 Ends ##############################

# How much longer one arm of the interferometer is, in um.
DELTA_LENGTH = 100

# Group index of the kit's 1.2 um wide waveguide at 1550 nm.
# It says how strongly the phase changes with wavelength.
# The value is the one used in the kit's own waveguide model.
GROUP_INDEX = 1.968

##################### VERSION 1 STARTS ############################
#def edge_coupler_model(*, wl=1.55, tip=0.25, wide=1.2, length=300):
#    """
#    The model of my edge coupler: it only loses a fixed part of the light.

#    SAX works with the amplitude of the light, not with its power.
#    Power is amplitude squared, so the dB formula uses 20 instead of 10:

#        amplitude = 10 ** (-loss_in_dB / 20)

#    LIMITS OF THIS MODEL
#        The loss is the same at every wavelength, and the loss along the
#        300 um taper is left out. tip, wide and length are accepted because
#        SAX passes them along, but they do not change the result.
#    """
#    amplitude = 10 ** (-COUPLER_LOSS_DB / 20)
#
#    # One amplitude for every wavelength in the list.
#    through = amplitude * np.ones_like(np.asarray(wl))

#    # "reciprocal" means the light behaves the same in both directions.
#    return sax.reciprocal({("o1", "o2"): through})
###################### VERSION 1 ENDS #################################

######################### VERSION 2 STARTS #############################
def edge_coupler_model(*, wl=1.55, **shape):
    """
    The model of my edge coupler: it only loses a fixed part of the light.

    The 0.52 dB contains the loss at the fiber AND along the taper.
    Both numbers come from taper.py.

    SAX works with amplitude, and power is amplitude squared.
    That is why the dB formula uses 20 instead of 10.

    "**shape" collects the sizes that SAX passes along (tip, first, ...).
    They do not change the result, because the loss is a fixed number.
    """
    amplitude = 10 ** (-COUPLER_LOSS_DB / 20)

    # One amplitude for every wavelength in the list.
    through = amplitude * np.ones_like(np.asarray(wl))

    # "reciprocal" means the light behaves the same in both directions.
    return sax.reciprocal({("o1", "o2"): through})
############################# VERSION 2 ENDS ##################################

def simulate(wavelengths):
    """Return the power that reaches the output fiber (1 = all the light)."""

    # The netlist is the list of parts and connections in the drawing.
    # gdsfactory reads it from the ports we connected in session 2.
    netlist = circuit(delta_length=DELTA_LENGTH).get_netlist(recursive=True)

    # The kit has models for its own parts (waveguides, bends, MMIs).
    # We add one model for the part that is not in the kit: my coupler.
    models = {**kit.PDK.models, "edge_coupler": edge_coupler_model}

    # Build the simulator for this circuit. SAX returns two things.
    # We only need the first one, so the second goes into "_".
    simulator, _ = sax.circuit(netlist, models=models)

    # Run it. The result holds the amplitude between every pair of ports.
    result = simulator(wl=wavelengths)

    # Take the path from o1 (fiber in) to o2 (fiber out).
    # abs(...) ** 2 turns the amplitude into power.
    return np.abs(np.asarray(result["o1", "o2"])) ** 2


def find_peaks(wavelengths, power):
    """Return the wavelengths where the output is brighter than both neighbors."""
    is_peak = (power[1:-1] > power[:-2]) & (power[1:-1] > power[2:])
    return wavelengths[1:-1][is_peak]


# The lines below run only when this file is started directly.
if __name__ == "__main__":

    # 4001 wavelengths from 1530 to 1570 nm, one every 0.01 nm.
    wl = np.linspace(1.53, 1.57, 4001)
    power = simulate(wl)

    # Turn power into dB, the usual unit for loss.
    power_db = 10 * np.log10(power)

    # Measure the distance between neighboring peaks, in nm.
    peaks = find_peaks(wl, power)
    spacing = np.diff(peaks) * 1000

    # Check against the free spectral range (FSR) formula:
    #     FSR = wavelength ** 2 / (group index * extra length)
    fsr = 1.55**2 / (GROUP_INDEX * DELTA_LENGTH) * 1000

    print("Best transmission:", round(power_db.max(), 2), "dB")
    print("Loss from the two couplers:", round(2 * COUPLER_LOSS_DB, 2), "dB")
    print("Peaks at:", np.round(peaks * 1000, 1), "nm")
    print("Peak spacing, simulated:", np.round(spacing, 2), "nm")
    print("Peak spacing, formula:", round(fsr, 2), "nm")

    # Draw the plot. The x values are multiplied by 1000 to show nm.
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.plot(wl * 1000, power_db)
    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Fiber to fiber transmission (dB)")
    ax.set_title("Simulated output of the circuit")

    # The dark points go very deep. We cut the axis at -30 dB,
    # so that the bright peaks stay easy to read.
    ax.set_ylim(-30, 0)
    ax.grid(True, alpha=0.3)
    fig.tight_layout()

    # Save the picture. figures/ is part of the repo, so it goes to GitHub.
    fig.savefig("figures/circuit_spectrum.png", dpi=150)
    print("Saved figures/circuit_spectrum.png")