"""3D-anchored ("helix-first") 2D layouts of RNA 3D structures.

Tree layouts keep the backbone continuous and give up on the helices:
pseudoknots and intermolecular pairs become long lines, and coaxial stacks
bend at every junction.  Hand-drawn architecture diagrams do the opposite:
every helix -- nested, pseudoknotted or intermolecular -- is a straight ladder
placed where it sits in 3D, coaxial stacks are collinear, and the backbone is
threaded between them afterwards (as an arrow where it has to travel).

Pipeline (one module per stage):

1. ``structure``  nucleotides, base pairs, stacking (FR3D or RNApolis)
2. ``helices``    stems, coaxial stacks, the rigid ladder of each stack
3. ``symmetry``   Cn/Dn assemblies of identical chains
4. ``placement``  the view, then each ladder at its projected position
5. ``routing``, ``relax``, ``repair``  single strands, under hard spacing rules
6. ``render``, ``export``, ``metrics``  diagram, JSON, thumbnail, scores

``pipeline.compute_layout`` runs everything; ``cli`` is ``r2dt.py layout3d``.
Nothing is imported here, so that loading the command line stays cheap.
See ``docs/layout3d.md`` for the method and the drawing rules.
"""
