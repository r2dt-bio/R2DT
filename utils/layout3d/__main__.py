"""``python -m utils.layout3d``: ``r2dt.py layout3d`` without loading the rest of R2DT."""

from utils.layout3d.cli import layout3d

if __name__ == "__main__":
    layout3d()  # pylint: disable=no-value-for-parameter
