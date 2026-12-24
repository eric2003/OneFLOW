"""Canonical paths for checked-in 3-D STL-to-Gmsh regression fixtures.

Historical fixture assets live under grid/stl_to_gmsh/3d/fixtures. Tests
should resolve them through this shared root instead of reconstructing legacy
pre-migration paths independently.
"""

from pathlib import Path

REPOSITORY_ROOT = Path(__file__).resolve().parents[4]
THREE_D_FIXTURE_ROOT = (
    REPOSITORY_ROOT / "grid" / "stl_to_gmsh" / "3d" / "fixtures"
)
