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

TOP VIEW (not to scale)
####################### VERSION 1 starts #########################
    fiber  o1 >------=======########  o2  rest of the chip
            0.25 um                1.2 um
            |<------- 300 um ------>|
###################### VERSION 1 STOPS #####################

####################### VERSION 2 starts #############################
fiber  o1 >---=======########  o2  rest of the chip
        0.28 um            1.2 um
            |<- 100 um --->|
            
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

######################## VERSION 1 STARTS #############################
#@gf.cell
#def edge_coupler(tip=0.25, wide=1.2, length=300):
#    """
#    Draw one edge coupler and return it.
#
#    tip    : width at the fiber side. 0.25 um gave the lowest loss to
#             UHNA7 fiber in coupler_study.py (0.43 dB).
#    wide   : width at the chip side. 1.2 um is the standard waveguide
#             width of this kit at a wavelength of 1550 nm.
#    length : distance over which the strip widens. It has to be long,
#             so that the light can follow the change without escaping.
#             300 um is a starting value. It has not been optimized yet.
#    """
#
#    # Start with an empty drawing. "c" is short for component.
#    c = gf.Component()

    # The shape has four corners, each written as (x, y).
    # x runs along the direction of the light, y runs across it.
    # The strip is centered on y = 0, so half the width lies above the
    # center line and half below it. That is why we divide by 2.
#    corners = [
#        (0, -tip / 2),         # fiber side, lower corner
#        (0, tip / 2),          # fiber side, upper corner
#        (length, wide / 2),    # chip side, upper corner
#        (length, -wide / 2),   # chip side, lower corner
#    ]
############################## VERSION 1 ENDS ###############################

######################## VERSION 2 Starts ####################################
@gf.cell
def edge_coupler(tip=0.28, middle=0.35, wide=1.2, first=20, second=80):
    """
    Draw one edge coupler with two sections and return it.

    WHY TWO SECTIONS
        The foundry allows strips narrower than 0.35 um only up to 20 um
        long. So the tip widens to 0.35 um within 20 um, then to 1.2 um.
        taper.py compares the shapes and explains the choice.

    tip    : width at the fiber side. 0.28 um gave the lowest total loss
             (fiber loss plus taper loss) in taper.py, about 0.52 dB.
    middle : width where the first section ends. From 0.35 um on, the
             foundry has no length limit.
    wide   : width at the chip side. 1.2 um is the standard waveguide
             width of this kit at a wavelength of 1550 nm.
    first  : length of the narrow section, at the foundry's 20 um limit.
    second : length of the second section. Longer than 80 um makes the
             loss only about 0.01 dB smaller in taper.py.
    """

    # The whole length of the coupler, from the tip to the wide end.
    length = first + second

    # Start with an empty drawing. "c" is short for component.
    c = gf.Component()

    # The shape has six corners, each written as (x, y).
    # The strip is centered on y = 0, so we divide every width by 2.
    corners = [
        (0, -tip / 2),         # fiber side, lower corner
        (0, tip / 2),          # fiber side, upper corner
        (first, middle / 2),   # end of the narrow section, upper corner
        (length, wide / 2),    # chip side, upper corner
        (length, -wide / 2),   # chip side, lower corner
        (first, -middle / 2),  # end of the narrow section, lower corner
    ]
############################## VERSION 2 ENDS ################################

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

    '''
    For version 1:
    # Expected: 300 um long (length) and 1.2 um at the widest point (wide).
    '''

    '''
    For version 2:
    # Expected: 100 um long (length) and 1.2 um at the widest point (wide).
    '''
    
    print("Length:", part.xsize, "um, widest:", part.ysize, "um")