"""
Edge coupler: brings light from an optical fiber onto a photonic chip.

THE PROBLEM
    The light spot in a UHNA7 fiber is about 3.2 um wide.
    In a wide chip waveguide it is only about 1.3 um wide.
    If the two are joined directly, most of the light is lost.

THE IDEA
    A very narrow strip holds light weakly, so the light spreads out
    around it. Start with a narrow tip (big spot, matches the fiber),
    then widen the strip slowly (small spot, matches the chip).

All lengths in this file are in micrometers (um).
"""

# gdsfactory is a Python library that draws chips from code.
import gdsfactory as gf

# cspdk is the design kit (PDK) of the CORNERSTONE foundry.
# A PDK holds the foundry's ready-made parts, layers and settings.
# "sin300" means silicon nitride (SiN) that is 300 nm thick.
import cspdk.sin300 as kit

# Tell gdsfactory to use this foundry's layers and settings.
# Without this line it would not know which kit we are drawing for.
kit.PDK.activate()

# A chip drawing is made of numbered layers, like sheets of tracing paper.
# In this kit, layer 203/0 is the silicon nitride that guides the light.
# The name is in capitals because the value never changes.
SIN_LAYER = (203, 0)


# "@gf.cell" turns the function below into a reusable chip part (a "cell").
# gdsfactory names it, remembers it, and does not draw the same part twice.
@gf.cell
def edge_coupler(tip=0.25, wide=1.2, length=300):
    """
    Draw one edge coupler and return it.

    tip    : width at the fiber side. 0.25 um gave the lowest loss to
             UHNA7 fiber in coupler_study.py (0.43 dB).
    wide   : width at the chip side. 1.2 um is the standard waveguide
             width of this kit at a wavelength of 1550 nm.
    length : distance over which the strip widens. It has to be long,
             so that the light can follow the change without escaping.
             300 um is a starting value. It has not been optimized yet.
    """

    # Start with an empty drawing. "c" is short for component.
    c = gf.Component()

    # The shape has four corners, each written as (x, y).
    # x runs along the direction of the light, y runs across it.
    # The strip is centered on y = 0, so half the width lies above the
    # center line and half below it. That is why we divide by 2.
    corners = [
        (0, -tip / 2),         # fiber side, lower corner
        (0, tip / 2),          # fiber side, upper corner
        (length, wide / 2),    # chip side, upper corner
        (length, -wide / 2),   # chip side, lower corner
    ]

    # Join the corners into one filled shape on the silicon nitride layer.
    # The order matters: go around the edge, never across the middle.
    c.add_polygon(corners, layer=SIN_LAYER)

    # A port marks a place where light enters or leaves a part.
    # Ports are not made in the factory. They only tell gdsfactory where
    # and in which direction the next part must be connected.
    # Orientation is an angle in degrees and points OUT of the part:
    #     0 = right,  90 = up,  180 = left,  270 = down

    # Port o1: the fiber side. It faces left, so the angle is 180.
    c.add_port("o1", center=(0, 0), width=tip, orientation=180, layer=SIN_LAYER)

    # Port o2: the chip side. It faces right, so the angle is 0.
    # Its width must equal the width of the waveguide it connects to.
    c.add_port("o2", center=(length, 0), width=wide, orientation=0, layer=SIN_LAYER)

    # Give the finished part back to whoever called the function.
    return c


# The lines below run only when this file is started directly.
# When another file imports edge_coupler, Python skips them.
if __name__ == "__main__":

    # Make one coupler with the default sizes from the function above.
    part = edge_coupler()

    # Save it as a GDS file, the standard file type for chip drawings.
    # It holds only shapes on layers. There is no simulation in it.
    part.write_gds("build/edge_coupler.gds")

    # Print the total size as a quick check.
    # Expected: 300 um long (length) and 1.2 um at the widest point (wide).
    print("Length:", part.xsize, "um, widest:", part.ysize, "um")