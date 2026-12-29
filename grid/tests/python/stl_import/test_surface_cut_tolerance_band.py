"""Regression tests for clipping vertices inside the plane tolerance band."""
from __future__ import annotations

import struct
import unittest

from grid.stl_import.surface_cut import _clip_polygon


class ClipToleranceBandTest(unittest.TestCase):
    def test_float32_source_vertex_is_reused_instead_of_creating_a_sliver(self):
        plane_x = 0.19375
        # Binary STL stores coordinates as float32. This is the actual value
        # read back for an intended x=0.19375 station-ring vertex.
        source_x = struct.unpack("<f", struct.pack("<f", plane_x))[0]
        self.assertNotEqual(source_x, plane_x)
        self.assertLess(abs(source_x - plane_x), 1.0e-8)

        source_vertex = (source_x, -0.04, -0.02)
        cases = (
            # Retain the negative half-space; the other vertices are beyond
            # the cut plane on the rejected side.
            (False, [
                source_vertex,
                (0.20, -0.04, 0.02),
                (0.20, 0.04, -0.02),
            ]),
            # The same tolerance-band endpoint must be stable when retaining
            # the positive half-space.
            (True, [
                source_vertex,
                (0.1875, -0.04, 0.02),
                (0.1875, 0.04, -0.02),
            ]),
        )

        for keep_positive, polygon in cases:
            with self.subTest(keep_positive=keep_positive):
                clipped = _clip_polygon(
                    polygon,
                    origin=(plane_x, 0.0, 0.0),
                    normal=(1.0, 0.0, 0.0),
                    keep_positive=keep_positive,
                    tolerance=1.0e-8,
                    source_vertices={source_vertex},
                )
                # The triangle only touches the retained half-space at this
                # source vertex. It must not become a tiny artificial polygon.
                self.assertEqual(clipped, [source_vertex])


if __name__ == "__main__":
    unittest.main()
