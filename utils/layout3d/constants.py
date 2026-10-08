"""Drawing scale and spacing rules shared by the layout stages.

Distances are in drawing units: one unit is one backbone step between
consecutive nucleotides.
"""

RISE = 2.8  # A-form rise, angstrom per base pair
UNIT_PER_A = 1.0 / RISE  # drawing units per angstrom: a helix keeps its length
PAIR_WIDTH = 1.9  # drawn distance between paired nucleotides

# Hard rules, checked at the end: no two nucleotide centres closer than D_MIN,
# and no backbone step between free nucleotides longer than D_MIN.
D_MIN = 1.0
STRETCH = 2.0  # anchors further apart than STRETCH * (steps) make a run a connector
SPACING_FLOOR = 0.93  # min spacing accepted as overlap-free, in units of D_MIN

# Clearances on top of D_MIN, for legibility rather than correctness.
SEP_STRANDS = 1.5  # two different single-stranded runs
SEP_LADDER = 1.2  # a single strand and a ladder
SEP_BODIES = 1.5  # two ladders
