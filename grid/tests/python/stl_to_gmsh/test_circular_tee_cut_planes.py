"""Regression tests for circular T-junction Generic Planar Cut placement."""
from __future__ import annotations

import unittest

from grid.stl_to_gmsh.pipe_tee_square_occ import OPERATING_MODES
from grid.stl_to_gmsh_circular_tee_cut_planes import build_circular_tee_cut_planes
