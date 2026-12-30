"""
Circuit: light goes from a fiber, through an interferometer, to a fiber.

WHAT THIS FILE DOES
    It joins three parts into one chip drawing:

    fiber -> [edge coupler] -> [interferometer] -> [edge coupler] -> fiber
               my own part      from the kit        my own part

    "My own part" is the edge coupler I designed in session 1. Its code
    is in edge_coupler.py, and it is used twice here.
    "From the kit" means a ready-made part from the foundry.

THE IDEA
    Parts are never placed by hand with x and y numbers.
    Each part has ports, and we say "connect this port to that port".
    gdsfactory then moves and turns the part until the two ports touch,
    like building bricks that click together.

THE INTERFEROMETER (Mach-Zehnder, short name MZI)
    It splits the light into two arms and joins them again.
    One arm is 100 um longer, so the output depends on the wavelength.

All lengths in this file are in micrometers (um).
"""

# gdsfactory is the Python library that draws chips from code.
import gdsfactory as gf

# Reuse the part from session 1 instead of writing it again.
# "kit" is the foundry's design kit. edge_coupler.py already opened and
# activated it, so we import it from there together with the coupler.
from pic_flow.edge_coupler import edge_coupler, kit


# "@gf.cell" makes the whole circuit one reusable part, just like the coupler.
@gf.cell
def circuit(delta_length=100):
    """
    Draw the full circuit and return it.

    delta_length : how much longer the long arm is than the short arm.
                   100 um should give bright peaks about 12 nm apart.
                   Session 3 checks this with a simulation.
    """

    # Start with an empty drawing.
    c = gf.Component()

    # "c << part" places a copy of a part in the drawing.
    # The name on the left lets us talk about that copy later.

    # Place the interferometer first. It is a ready-made part of the kit.
    # Its ports: o1 = input on the left, o2 and o3 = outputs on the right.
    mzi = c << kit.PDK.cells["mzi"](delta_length=delta_length)

    # Place two copies of the edge coupler.
    # They have the same shape, so gdsfactory stores the drawing only once.
    coupler_in = c << edge_coupler()
    coupler_out = c << edge_coupler()

    # Connect the wide end (o2) of the first coupler to the MZI input.
    # Both are 1.2 um wide here, so the light passes without a step.
    coupler_in.connect("o2", mzi.ports["o1"])

    # Connect the wide end (o2) of the second coupler to one MZI output.
    # gdsfactory turns this copy around by itself, because two ports
    # must face each other. Its narrow tip then points to the right.
    coupler_out.connect("o2", mzi.ports["o2"])

    # The circuit needs its own ports, so that a simulation (or a bigger
    # chip) knows where light goes in and out: the two narrow tips.
    c.add_port("o1", port=coupler_in.ports["o1"])
    c.add_port("o2", port=coupler_out.ports["o1"])

    # The other MZI output (o3) is left open in this first version.
    # A real chip would end it in a way that avoids stray reflections.

    # Give the finished circuit back to whoever called the function.
    return c


# The lines below run only when this file is started directly.
if __name__ == "__main__":

    # Build the circuit with the default arm difference of 100 um.
    chip = circuit()

    # Save the drawing. Press * in KLayout to see inside the parts.
    chip.write_gds("build/circuit.gds")

    # Check the size. The interferometer alone is 616.8 um long and each

    ########### VERSION 1 #################################
    # coupler adds 300 um, so we expect 616.8 + 2 * 300 = 1216.8 um.

    ############## VERSION 2 #############################
    # coupler adds 100 um, so we expect 616.8 + 2 * 100 = 816.8 um.


    print("Circuit length:", round(chip.xsize, 1), "um")

    # Check the ports. We expect o1 on the left and o2 on the right.
    for port in chip.ports:
        x, y = port.center
        print("Port", port.name, "at x =", round(x, 1), "um, facing", port.orientation, "degrees")