"""Convert STL triangle surfaces into Gmsh geometry and inspect MSH output."""
from __future__ import annotations
import argparse, json, math, re, struct, subprocess
from collections import Counter, defaultdict
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from grid.stl_import.reader import Point, Triangle, StlReadError, read_stl as _read_stl
from grid.stl_import.surface import StlGeometryError, _weld_vertices, extract_boundary

Stl2DError = StlGeometryError


class MeshGeometryValidationError(Stl2DError):
    """A generated volume mesh violates its independent geometric contract."""


def _t_junction_sample_membership(
    sample: Point, main_radius: float, branch_radius: float,
    main_inlet: float, main_outlet: float, branch_length: float,
    tolerance: float,
) -> dict:
    """Classify one sample against each finite cylindrical bore and expose margins."""
    x, y, z = sample
    main_axial_excess = max(-main_inlet - tolerance - x, 0.0,
                            x - (main_outlet + tolerance))
    main_radial_excess = max(
        0.0, math.hypot(y, z) - (main_radius + tolerance)
    )
    branch_axial_excess = max(-tolerance - z, 0.0,
                              z - (branch_length + tolerance))
    branch_radial_excess = max(
        0.0, math.hypot(x, y) - (branch_radius + tolerance)
    )
    in_main = main_axial_excess == 0.0 and main_radial_excess == 0.0
    in_branch = branch_axial_excess == 0.0 and branch_radial_excess == 0.0
    return {
        "inside_union": in_main or in_branch,
        "inside_main_bore": in_main,
        "inside_branch_bore": in_branch,
        "main_axial_excess": main_axial_excess,
        "main_radial_excess": main_radial_excess,
        "branch_axial_excess": branch_axial_excess,
        "branch_radial_excess": branch_radial_excess,
    }


def _geometry_coordinate_tolerance(
    coordinates: list[Point], coordinate_scale: float
) -> float:
    """Return a scale-aware tolerance that includes binary-STL float32 rounding.

    Binary STL stores vertex coordinates as IEEE-754 float32. Its rounding
    error can exceed a double-precision, extent-only tolerance even when the
    generated mesh follows the exported surface exactly.
    """
    magnitude = max((abs(value) for point in coordinates for value in point), default=0.0)
    if magnitude > 0.0:
        exponent = math.frexp(magnitude)[1]
        float32_ulp = math.ldexp(1.0, exponent - 24)
        quantization_tolerance = 0.5 * float32_ulp
    else:
        quantization_tolerance = 0.0
    return max(1.0e-9, coordinate_scale * 1.0e-8, quantization_tolerance)


def _planar_patch_selector(
    triangles: list[Triangle], tolerance: float, label: str,
) -> tuple[tuple[float, ...], Point, float]:
    """Return an axis-aligned selector box for a planar patch of any orientation.

    The selector box is only an entity lookup aid. Planarity is established
    independently from the patch's fitted triangle plane, so oblique port
    caps are accepted without pretending that they are axis-aligned.
    """
    points = [point for triangle in triangles for point in triangle]
    if len(points) < 3:
        raise Stl2DError(f"{label} planar port patch contains too few vertices")
    lower = tuple(min(point[axis] for point in points) for axis in range(3))
    upper = tuple(max(point[axis] for point in points) for axis in range(3))
    patch_diagonal = math.sqrt(sum(
        (upper[axis] - lower[axis]) ** 2 for axis in range(3)
    ))
    # Imported STL port patches may retain small source-tessellation/float32
    # deviations from their nominal analytic plane. Accept a bounded,
    # scale-aware deviation without moving any source vertices. Keep the
    # entity-selection box tolerance separate and tight.
    planarity_tolerance = max(
        tolerance, min(1.0e-3 * patch_diagonal, 1.0e-4)
    )
    origin = points[0]
    normal = None
    for triangle in triangles:
        a, b, c = triangle
        ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        ac = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        length = math.sqrt(sum(value * value for value in cross))
        if length > tolerance * tolerance:
            normal = tuple(value / length for value in cross)
            origin = a
            break
    if normal is None:
        raise Stl2DError(f"{label} planar port patch contains only degenerate triangles")
    maximum_deviation = max(
        abs(sum((point[axis] - origin[axis]) * normal[axis] for axis in range(3)))
        for point in points
    )
    if maximum_deviation > planarity_tolerance:
        raise Stl2DError(
            f"{label} port patch is not planar "
            f"(maximum deviation={maximum_deviation:.9g} coordinate units, "
            f"tolerance={planarity_tolerance:.9g} coordinate units)"
        )
    bbox = (
        lower[0] - tolerance, lower[1] - tolerance, lower[2] - tolerance,
        upper[0] + tolerance, upper[1] + tolerance, upper[2] + tolerance,
    )
    return bbox, normal, maximum_deviation


def _classification_angles(config: dict) -> tuple[float, float, float, float]:
    """Return validated surface/curve classification angles in degrees and radians."""
    surface_degrees = float(config.get("surface_angle_degrees", 40.0))
    curve_degrees = float(config.get("curve_angle_degrees", 180.0))
    if (
        not math.isfinite(surface_degrees)
        or not 0.0 < surface_degrees <= 180.0
        or not math.isfinite(curve_degrees)
        or not 0.0 < curve_degrees <= 180.0
    ):
        raise Stl2DError("surface and curve classification angles must be in (0, 180] degrees")
    return (
        surface_degrees, curve_degrees,
        math.radians(surface_degrees), math.radians(curve_degrees),
    )


def read_stl(path: Path) -> list[Triangle]:
    """Preserve the converter's historical exception type for STL read errors."""
    try:
        return _read_stl(path)
    except StlReadError as exc:
        raise Stl2DError(str(exc)) from exc

def _read_sidecar(path: Path, loop: list[Point], tol: float) -> tuple[dict, dict[tuple[int,int],str]]:
    config = json.loads(path.read_text(encoding="utf-8"))
    if "domain" in config:
        domain = config["domain"]
        if not isinstance(domain, dict):
            raise Stl2DError("domain must be an object with xmin, xmax, ymin and ymax")
        try:
            bounds = {key: float(domain[key]) for key in ("xmin", "xmax", "ymin", "ymax")}
        except (KeyError, TypeError, ValueError) as exc:
            raise Stl2DError("domain requires numeric xmin, xmax, ymin and ymax") from exc
        if not all(math.isfinite(value) for value in bounds.values()):
            raise Stl2DError("domain bounds must be finite")
        if bounds["xmin"] >= bounds["xmax"] or bounds["ymin"] >= bounds["ymax"]:
            raise Stl2DError("domain bounds must have positive width and height")
        if not (
            min(p[0] for p in loop) > bounds["xmin"] + tol
            and max(p[0] for p in loop) < bounds["xmax"] - tol
            and min(p[1] for p in loop) > bounds["ymin"] + tol
            and max(p[1] for p in loop) < bounds["ymax"] - tol
        ):
            raise Stl2DError("outer domain must strictly enclose the STL body with the requested tolerance")
        outer = domain.get("boundaries", {})
        required = {"left", "right", "bottom", "top"}
        if not isinstance(outer, dict) or set(outer) != required:
            raise Stl2DError("domain.boundaries must define left, right, bottom and top")
        names = [str(outer[side]).strip() for side in ("left", "right", "bottom", "top")]
        if any(not name for name in names):
            raise Stl2DError("the four outer domain boundaries require non-empty names")
        body_name = str(config.get("body_boundary_name", "Wall")).strip()
        if not body_name or body_name in names:
            raise Stl2DError("body_boundary_name must be non-empty and distinct from outer boundary names")
        config["_weld_tolerance"] = tol
        config["_domain_bounds"] = bounds
        config["_outer_boundaries"] = {side: str(outer[side]).strip() for side in required}
        config["_body_boundary_name"] = body_name
        return config, {}
    entries = config.get("boundaries")
    if not isinstance(entries, list) or not entries:
        raise Stl2DError("sidecar requires boundaries or a domain configuration")
    n, assignments = len(loop), {}
    for entry in entries:
        name, ends = str(entry.get("name", "")).strip(), entry.get("endpoints")
        if not name or not isinstance(ends, list) or len(ends) != 2:
            raise Stl2DError("each boundary requires a name and two [x, y] endpoints")
        indices = []
        for xy in ends:
            if not isinstance(xy, list) or len(xy) != 2:
                raise Stl2DError(f"{name}: endpoints must be [x, y]")
            matches = [i for i,p in enumerate(loop) if math.hypot(p[0]-float(xy[0]),p[1]-float(xy[1])) <= tol]
            if len(matches) != 1:
                raise Stl2DError(f"{name}: endpoint does not uniquely match an STL boundary vertex")
            indices.append(matches[0])
        a,b = indices
        if (a-b) % n not in (1,n-1):
            raise Stl2DError(f"{name}: endpoints must identify one consecutive edge")
        edge = tuple(sorted((a,b)))
        if edge in assignments:
            raise Stl2DError(f"boundary edge assigned more than once: {name}")
        assignments[edge] = name
    expected = {tuple(sorted((i,(i+1)%n))) for i in range(n)}
    if set(assignments) != expected:
        raise Stl2DError(f"assign every outer edge exactly once (missing={len(expected-set(assignments))})")
    config["_weld_tolerance"] = tol
    return config, assignments

def _transfinite_cell_layout(loop: list[Point], config: dict) -> dict | None:
    raw = config.get("transfinite_cells")
    if raw is None and not config.get("one_quad_cell", False):
        return None
    if "_domain_bounds" in config:
        raise Stl2DError("transfinite cell layout is currently supported for a single STL boundary only")
    if raw is None:
        nx, ny = 1, 1
    else:
        if not isinstance(raw, dict):
            raise Stl2DError("transfinite_cells must define integer x and y cell counts")
        nx, ny = raw.get("x"), raw.get("y")
        if any(isinstance(value, bool) or not isinstance(value, int) or value < 1 for value in (nx, ny)):
            raise Stl2DError("transfinite_cells.x and .y must be positive integers")
    if len(loop) != 4:
        raise Stl2DError("transfinite quadrilateral layout requires exactly four STL boundary vertices")
    tolerance = max(float(config.get("_weld_tolerance", 1e-9)), 1e-12)
    horizontal, vertical = [], []
    for index, point in enumerate(loop):
        following = loop[(index + 1) % len(loop)]
        dx, dy = abs(following[0] - point[0]), abs(following[1] - point[1])
        curve = index + 1
        if dy <= tolerance and dx > tolerance:
            horizontal.append(curve)
        elif dx <= tolerance and dy > tolerance:
            vertical.append(curve)
        else:
            raise Stl2DError("transfinite quadrilateral layout requires axis-aligned horizontal and vertical edges")
    if len(horizontal) != 2 or len(vertical) != 2:
        raise Stl2DError("transfinite quadrilateral requires two horizontal and two vertical edges")
    return {"x": nx, "y": ny, "horizontal_curves": horizontal, "vertical_curves": vertical}

def build_geo(loop: list[Point], assignments: dict[tuple[int,int],str], config: dict) -> str:
    size = float(config.get("mesh_size", 1.0))
    if not math.isfinite(size) or size <= 0:
        raise Stl2DError("mesh_size must be positive and finite")
    outer_size = float(config.get("outer_mesh_size", size))
    if "_domain_bounds" in config and (
        not math.isfinite(outer_size) or outer_size <= 0
    ):
        raise Stl2DError("outer_mesh_size must be positive and finite")
    cell_layout = _transfinite_cell_layout(loop, config)
    if cell_layout is None and "_domain_bounds" not in config:
        recombine_surface = config.get("recombine_surface", False)
        if not isinstance(recombine_surface, bool):
            raise Stl2DError("recombine_surface must be a boolean")
        if recombine_surface:
            raise Stl2DError(
                "Automatic triangle meshing does not support recombine_surface"
            )
    lines = ['// Generated from planar STL by OneFLOW.', 'SetFactory("Built-in");', f"lc = {size:.17g};"]
    if cell_layout is None and "_domain_bounds" not in config:
        lines.extend([
            f"Mesh.MeshSizeMin = {size:.17g};",
            f"Mesh.MeshSizeMax = {size:.17g};",
            "Mesh.MeshSizeFromPoints = 1;",
            "Mesh.MeshSizeExtendFromBoundary = 1;",
        ])
    if "_domain_bounds" in config:
        lines.extend([
            f"lc_outer = {outer_size:.17g};",
            f"Mesh.MeshSizeMin = {min(size, outer_size):.17g};",
            f"Mesh.MeshSizeMax = {max(size, outer_size):.17g};",
        ])
        n = len(loop)
        bounds = config["_domain_bounds"]
        body_lines = list(range(1, n + 1))
        for i,(x,y,_z) in enumerate(loop,1):
            lines.append(f"Point({i}) = {{{x:.17g}, {y:.17g}, 0, lc}};")
        # Orient the internal wall curves clockwise, matching the fluid-side
        # boundary orientation; the outer rectangle remains counter-clockwise.
        reverse_loop = [1, *range(n, 1, -1), 1]
        for i in range(n):
            lines.append(f"Line({i+1}) = {{{reverse_loop[i]}, {reverse_loop[i+1]}}};")
        outer_points = [
            (bounds["xmin"], bounds["ymin"]),
            (bounds["xmax"], bounds["ymin"]),
            (bounds["xmax"], bounds["ymax"]),
            (bounds["xmin"], bounds["ymax"]),
        ]
        first_outer_point = n + 1
        for offset,(x,y) in enumerate(outer_points):
            lines.append(f"Point({first_outer_point+offset}) = {{{x:.17g}, {y:.17g}, 0, lc_outer}};")
        first_outer_line = n + 1
        outer_line_ids = {
            "bottom": first_outer_line,
            "right": first_outer_line + 1,
            "top": first_outer_line + 2,
            "left": first_outer_line + 3,
        }
        for offset in range(4):
            a = first_outer_point + offset
            b = first_outer_point + (offset + 1) % 4
            lines.append(f"Line({first_outer_line+offset}) = {{{a}, {b}}};")
        lines.append(f"Curve Loop(1) = {{{', '.join(str(i) for i in outer_line_ids.values())}}};")
        lines.append(f"Curve Loop(2) = {{{', '.join(map(str, body_lines))}}};")
        lines.append("Plane Surface(1) = {1, 2};")
        body_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", config["_body_boundary_name"])
        lines.append(f'Physical Curve("{body_name}") = {{{", ".join(map(str, body_lines))}}};')
        outer_groups = defaultdict(list)
        for side in ("left", "right", "bottom", "top"):
            name = re.sub(r"[^A-Za-z0-9_.-]+", "_", config["_outer_boundaries"][side])
            outer_groups[name].append(outer_line_ids[side])
        for name, curves in sorted(outer_groups.items()):
            lines.append(f'Physical Curve("{name}") = {{{", ".join(map(str, curves))}}};')
    else:
        for i,(x,y,_z) in enumerate(loop,1):
            lines.append(f"Point({i}) = {{{x:.17g}, {y:.17g}, 0, lc}};")
        groups = defaultdict(list)
        for i in range(len(loop)):
            curve = i+1
            lines.append(f"Line({curve}) = {{{i+1}, {(i+1)%len(loop)+1}}};")
            groups[assignments[tuple(sorted((i,(i+1)%len(loop))))]].append(curve)
        lines.extend([f"Curve Loop(1) = {{{', '.join(str(i) for i in range(1,len(loop)+1))}}};", "Plane Surface(1) = {1};"])
        for name,curves in sorted(groups.items()):
            safe = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)
            lines.append(f'Physical Curve("{safe}") = {{{", ".join(map(str,curves))}}};')
        if cell_layout:
            horizontal = ", ".join(map(str, cell_layout["horizontal_curves"]))
            vertical = ", ".join(map(str, cell_layout["vertical_curves"]))
            lines.append(f"Transfinite Curve {{{horizontal}}} = {cell_layout['x'] + 1};")
            lines.append(f"Transfinite Curve {{{vertical}}} = {cell_layout['y'] + 1};")
            lines.append("Transfinite Surface {1};")
            recombine_surface = config.get("recombine_surface", True)
            if not isinstance(recombine_surface, bool):
                raise Stl2DError("recombine_surface must be a boolean")
            if recombine_surface:
                lines.append("Recombine Surface {1};")
    surface = re.sub(r"[^A-Za-z0-9_.-]+", "_", str(config.get("surface_name","Fluid")))
    lines.append(f'Physical Surface("{surface}") = {{1}};')
    lines.extend(["Mesh 2;", ""])
    return "\n".join(lines)

def _cube_volume_geo(
    triangles: list[Triangle],
    tolerance: float,
    boundary_groups: dict[str, str],
    volume_mesh: str,
    mesh_size: float = 0.5,
) -> tuple[str, dict]:
    surface_by_side = {
        "xmin": 3, "xmax": 4, "ymin": 5,
        "ymax": 6, "zmin": 1, "zmax": 2,
    }
    if not isinstance(boundary_groups, dict) or set(boundary_groups) != set(surface_by_side):
        raise Stl2DError(
            "cube volume boundary_groups must define xmin, xmax, ymin, ymax, zmin and zmax"
        )
    physical_groups: dict[str, int] = {}
    for side, surface_id in surface_by_side.items():
        semantic = boundary_groups[side]
        if not isinstance(semantic, str) or semantic.lower() not in {
            "inflow", "outflow", "wall", "farfield", "symmetry"
        }:
            raise Stl2DError(f"cube volume has an unsupported boundary semantic for {side}")
        physical_name = f"{side}_{semantic.lower()}"
        if not re.fullmatch(r"[A-Za-z0-9_.-]{1,32}", physical_name):
            raise Stl2DError(f"cube volume has an invalid Physical Group name: {physical_name}")
        if physical_name in physical_groups:
            raise Stl2DError(f"cube volume Physical Group names must be unique: {physical_name}")
        physical_groups[physical_name] = surface_id

    if len(triangles) != 12:
        raise Stl2DError("cube volume requires exactly 12 STL surface triangles")
    points = [point for triangle in triangles for point in triangle]
    lower = tuple(min(point[axis] for point in points) for axis in range(3))
    upper = tuple(max(point[axis] for point in points) for axis in range(3))
    if any(not math.isfinite(lower[a]) or upper[a] - lower[a] <= tolerance for a in range(3)):
        raise Stl2DError("cube STL must have finite positive extent on all three axes")
    extents = tuple(upper[a] - lower[a] for a in range(3))
    if max(extents) - min(extents) > tolerance:
        raise Stl2DError("cube volume requires equal axis-aligned edge lengths")

    corners: tuple[Point, ...] = (
        (lower[0],lower[1],lower[2]), (upper[0],lower[1],lower[2]),
        (upper[0],upper[1],lower[2]), (lower[0],upper[1],lower[2]),
        (lower[0],lower[1],upper[2]), (upper[0],lower[1],upper[2]),
        (upper[0],upper[1],upper[2]), (lower[0],upper[1],upper[2]))
    def corner_id(point: Point) -> int:
        matches = [i for i, corner in enumerate(corners)
                   if all(abs(point[a] - corner[a]) <= tolerance for a in range(3))]
        if len(matches) != 1:
            raise Stl2DError("STL vertex is not a unique axis-aligned cube corner")
        return matches[0]
    face_counts = [0] * 6
    edge_counts: Counter[tuple[int, int]] = Counter()
    for triangle in triangles:
        ids = [corner_id(point) for point in triangle]
        face = None
        for axis in range(3):
            value = triangle[0][axis]
            if all(abs(point[axis] - value) <= tolerance for point in triangle):
                if abs(value - lower[axis]) <= tolerance: face = 2 * axis
                elif abs(value - upper[axis]) <= tolerance: face = 2 * axis + 1
        if face is None:
            raise Stl2DError("each STL triangle must lie on one cube bounding-box face")
        face_counts[face] += 1
        for a, b in ((ids[0],ids[1]),(ids[1],ids[2]),(ids[2],ids[0])):
            edge_counts[tuple(sorted((a,b)))] += 1
    if face_counts != [2] * 6:
        raise Stl2DError("each cube face must contain exactly two STL triangles")
    if len(edge_counts) != 18 or any(count != 2 for count in edge_counts.values()):
        raise Stl2DError("cube STL must form a closed two-manifold surface")
    lines = ['SetFactory("Built-in");', "Mesh.MshFileVersion = 4.1;",
             "Mesh.Binary = 0;", "Mesh.ElementOrder = 1;"]
    for i, point in enumerate(corners, 1):
        lines.append(f"Point({i}) = {{{point[0]:.17g}, {point[1]:.17g}, {point[2]:.17g}, 1}};")
    edges = ((1,2),(2,3),(3,4),(4,1),(5,6),(6,7),(7,8),(8,5),(1,5),(2,6),(3,7),(4,8))
    for i, (a,b) in enumerate(edges, 1):
        lines.append(f"Line({i}) = {{{a}, {b}}};")
    loops = ("{1, 2, 3, 4}", "{5, 6, 7, 8}", "{4, 9, -8, -12}",
             "{2, 11, -6, -10}", "{1, 10, -5, -9}", "{3, 12, -7, -11}")
    for i, loop in enumerate(loops, 1):
        lines.extend((f"Curve Loop({i}) = {loop};", f"Plane Surface({i}) = {{{i}}};"))
    lines.extend(("Surface Loop(1) = {-1, 2, 3, 4, 5, 6};", "Volume(1) = {1};"))
    if volume_mesh == "axis_aligned_cube_single_hex":
        lines.extend(("Transfinite Curve {1:12} = 2;", "Transfinite Surface {1:6};",
                      "Recombine Surface {1:6};", "Transfinite Volume {1};",
                      "Recombine Volume {1};"))
    elif volume_mesh == "axis_aligned_cube_six_tetrahedra":
        lines.extend((
            "Transfinite Curve {1:12} = 2;",
            "Transfinite Surface {1} = {1, 2, 3, 4};",
            "Transfinite Surface {2} = {5, 6, 7, 8};",
            "Transfinite Surface {3} = {4, 1, 5, 8} Right;",
            "Transfinite Surface {4} = {2, 3, 7, 6};",
            "Transfinite Surface {5} = {1, 2, 6, 5};",
            "Transfinite Surface {6} = {3, 4, 8, 7} Right;",
            "Transfinite Volume {1} = {1, 2, 3, 4, 5, 6, 7, 8};",
        ))
    elif volume_mesh == "axis_aligned_cube_automatic_tetrahedra":
        if not math.isfinite(mesh_size) or mesh_size <= 0:
            raise Stl2DError("mesh_size must be positive and finite")
        lines.extend((f"Mesh.MeshSizeMin = {mesh_size:.17g};",
                      f"Mesh.MeshSizeMax = {mesh_size:.17g};",
                      "Mesh.MeshSizeFromPoints = 1;",
                      "Mesh.MeshSizeExtendFromBoundary = 1;"))
    else:
        raise Stl2DError(f"unsupported cube volume mesh strategy: {volume_mesh}")
    for name, surface_id in physical_groups.items():
        lines.append(f'Physical Surface("{name}") = {{{surface_id}}};')
    lines.append('Physical Volume("fluid_domain") = {1};')
    return "\n".join(lines) + "\n", {
        "triangles": 12, "unique_cube_corners": 8,
        "boundary_faces": 6, "volume_cells": 1,
        "physical_groups": sorted([*physical_groups, "fluid_domain"]),
    }



def validate_closed_genus_zero_surface(
    triangles: list[Triangle], tolerance: float = 1e-10
) -> dict:
    """Validate one outward-oriented, closed, genus-zero STL surface."""
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise Stl2DError("tolerance must be positive and finite")
    raw = [point for triangle in triangles for point in triangle]
    points, triangle_ids = _weld_vertices(raw, tolerance)
    edge_uses: dict[tuple[int, int], list[int]] = defaultdict(list)
    adjacency: dict[int, set[int]] = defaultdict(set)
    unique_faces: set[tuple[int, int, int]] = set()
    signed_volume = 0.0

    for triangle, ids in zip(triangles, triangle_ids):
        if len(set(ids)) != 3:
            raise Stl2DError("STL contains a degenerate triangle after vertex welding")
        a, b, c = triangle
        ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        ac = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
        cross = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        area2 = math.sqrt(sum(value * value for value in cross))
        if not math.isfinite(area2) or area2 <= tolerance * tolerance:
            raise Stl2DError("STL contains a zero-area triangle")
        face = tuple(sorted(ids))
        if face in unique_faces:
            raise Stl2DError("STL contains a duplicate triangle")
        unique_faces.add(face)
        for index in range(3):
            start, end = ids[index], ids[(index + 1) % 3]
            edge = tuple(sorted((start, end)))
            edge_uses[edge].append(1 if start < end else -1)
            adjacency[start].add(end)
            adjacency[end].add(start)
        signed_volume += (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        ) / 6.0

    if any(len(uses) != 2 or sum(uses) != 0 for uses in edge_uses.values()):
        raise Stl2DError(
            "STL surface must be closed, two-manifold and consistently oriented"
        )
    if not points or not edge_uses:
        raise Stl2DError("STL surface has no usable topology")
    pending = [0]
    visited: set[int] = set()
    while pending:
        current = pending.pop()
        if current in visited:
            continue
        visited.add(current)
        pending.extend(adjacency[current] - visited)
    if len(visited) != len(points):
        raise Stl2DError("STL surface must contain exactly one connected component")
    euler = len(points) - len(edge_uses) + len(triangles)
    if euler != 2:
        raise Stl2DError("STL surface must have genus-zero closed-surface topology")
    if not math.isfinite(signed_volume) or signed_volume <= tolerance ** 3:
        raise Stl2DError("STL triangle winding must point outward and enclose positive volume")
    return {
        "vertices": len(points),
        "edges": len(edge_uses),
        "triangles": len(triangles),
        "euler_characteristic": euler,
        "signed_volume": signed_volume,
    }


def _triangle_geometry_key(triangle: Triangle, tolerance: float) -> tuple:
    """Return an orientation-independent, tolerance-quantized triangle key."""
    quantum = max(tolerance, 1.0e-12)
    return tuple(sorted(
        tuple(int(round(float(value) / quantum)) for value in point)
        for point in triangle
    ))


def _write_binary_stl(path: Path, triangles: list[Triangle]) -> None:
    """Write a binary STL patch without changing triangle coordinates or order."""
    with path.open("wb") as stream:
        stream.write(b"OneFLOW unified-shell region patch".ljust(80, b"\0")[:80])
        stream.write(struct.pack("<I", len(triangles)))
        for a, b, c in triangles:
            ab = tuple(b[i] - a[i] for i in range(3))
            ac = tuple(c[i] - a[i] for i in range(3))
            normal = (ab[1]*ac[2]-ab[2]*ac[1], ab[2]*ac[0]-ab[0]*ac[2], ab[0]*ac[1]-ab[1]*ac[0])
            length = math.sqrt(sum(value*value for value in normal))
            if length:
                normal = tuple(value/length for value in normal)
            stream.write(struct.pack("<12fH", *normal, *a, *b, *c, 0))



def _group_smooth_connected_triangles(
    triangles: list[Triangle], tolerance: float, max_dihedral_angle_degrees: float,
) -> list[list[int]]:
    """Partition a region into edge-connected smooth patches at sharp feature edges.

    Region labels are preserved by the caller. This geometric partition only
    prevents a CAD surface reconstruction from bridging sharp creases or
    disconnected components into one artificial parametrization.
    """
    if not triangles:
        return []
    if (
        not math.isfinite(tolerance) or tolerance <= 0.0
        or not math.isfinite(max_dihedral_angle_degrees)
        or not 0.0 < max_dihedral_angle_degrees < 180.0
    ):
        raise Stl2DError("smooth-patch tolerance and dihedral angle must be positive and finite")

    def vertex_key(point: Point) -> tuple[int, int, int]:
        return tuple(int(round(float(value) / tolerance)) for value in point)

    normals: list[Point] = []
    edge_owners: dict[tuple, list[int]] = defaultdict(list)
    for index, (a, b, c) in enumerate(triangles):
        ab = tuple(b[axis] - a[axis] for axis in range(3))
        ac = tuple(c[axis] - a[axis] for axis in range(3))
        normal = (
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        )
        magnitude = math.sqrt(sum(value * value for value in normal))
        if magnitude <= tolerance * tolerance:
            raise Stl2DError(f"region triangle {index} is degenerate")
        normals.append(tuple(value / magnitude for value in normal))
        for start, end in ((a, b), (b, c), (c, a)):
            edge = tuple(sorted((vertex_key(start), vertex_key(end))))
            edge_owners.setdefault(edge, []).append(index)

    adjacency: dict[int, set[int]] = {index: set() for index in range(len(triangles))}
    for owners in edge_owners.values():
        if len(owners) > 2:
            raise Stl2DError("region patch contains a non-manifold edge")
        if len(owners) != 2:
            continue
        first, second = owners
        dot = max(-1.0, min(1.0, sum(
            normals[first][axis] * normals[second][axis] for axis in range(3)
        )))
        angle = math.degrees(math.acos(dot))
        if angle <= max_dihedral_angle_degrees:
            adjacency[first].add(second)
            adjacency[second].add(first)

    remaining = set(range(len(triangles)))
    components: list[list[int]] = []
    while remaining:
        root = min(remaining)
        remaining.remove(root)
        pending = [root]
        component: list[int] = []
        while pending:
            current = pending.pop()
            component.append(current)
            for neighbor in sorted(adjacency[current] & remaining):
                remaining.remove(neighbor)
                pending.append(neighbor)
        components.append(sorted(component))
    return components


def _region_aware_closed_surface_volume_geo(
    stl: Path, triangles: list[Triangle], config: dict, tolerance: float,
    artifact_directory: Path | None = None,
) -> tuple[str, dict]:
    """Build a volume mesh from partitioned patches or indexed unified-shell labels."""
    topology = validate_closed_genus_zero_surface(triangles, tolerance)
    manifest_path = Path(str(config.get("region_manifest", ""))).expanduser().resolve()
    if not manifest_path.is_file():
        raise Stl2DError(f"region manifest does not exist: {manifest_path}")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise Stl2DError(f"cannot read region manifest: {exc}") from exc
    if manifest.get("schema") != "oneflow.stl-surface-regions" or manifest.get("version") != 1:
        raise Stl2DError("unsupported STL surface-region manifest")
    regions = manifest.get("regions")
    if not isinstance(regions, dict) or set(regions) != {"wall", "inflow", "outflow"}:
        raise Stl2DError("region manifest must define wall, inflow and outflow")
    import hashlib
    import re

    def read_patch(name: str, record: dict) -> tuple[Path, Counter[tuple], int]:
        if not isinstance(record, dict):
            raise Stl2DError(f"invalid {name} region record")
        relative = Path(str(record.get("file", "")))
        if relative.is_absolute() or ".." in relative.parts or len(relative.parts) != 1:
            raise Stl2DError(f"{name} region file must be a manifest-relative filename")
        path = (manifest_path.parent / relative).resolve()
        if not path.is_file():
            raise Stl2DError(f"{name} region STL does not exist: {path}")
        if hashlib.sha256(path.read_bytes()).hexdigest() != record.get("sha256"):
            raise Stl2DError(f"{name} region STL checksum does not match its manifest")
        patch_triangles = read_stl(path)
        if not patch_triangles or len(patch_triangles) != record.get("triangle_count"):
            raise Stl2DError(f"{name} region triangle count does not match its manifest")
        keys = Counter(_triangle_geometry_key(triangle, tolerance) for triangle in patch_triangles)
        return path, keys, len(patch_triangles)

    organization = manifest.get("organization", "partitioned")
    requested_organization = config.get("surface_organization", organization)
    if organization not in {"partitioned", "unified"} or requested_organization != organization:
        raise Stl2DError(f"surface organization mismatch: requested {requested_organization!r}, manifest declares {organization!r}")
    region_paths: dict[str, Path] = {}
    region_keys: dict[str, Counter[tuple]] = {}
    region_counts: dict[str, int] = {}
    if organization == "unified":
        if hashlib.sha256(stl.read_bytes()).hexdigest() != manifest.get("closed_surface_sha256"):
            raise Stl2DError("unified STL checksum does not match its region manifest")
        if artifact_directory is None:
            raise Stl2DError("unified surface conversion requires an artifact directory")
        artifact_directory.mkdir(parents=True, exist_ok=True)
        assigned: list[int] = []
        for name in ("wall", "inflow", "outflow"):
            record = regions[name]
            if not isinstance(record, dict):
                raise Stl2DError(f"invalid {name} unified-region record")
            indices = record.get("triangle_indices")
            if not isinstance(indices, list) or not indices:
                raise Stl2DError(f"{name} triangle_indices must be a non-empty list")
            if any(isinstance(index, bool) or not isinstance(index, int) for index in indices):
                raise Stl2DError(f"{name} triangle_indices must contain integers")
            if len(set(indices)) != len(indices):
                raise Stl2DError(f"{name} triangle_indices contains duplicates")
            if any(index < 0 or index >= len(triangles) for index in indices):
                raise Stl2DError(f"{name} triangle_indices contains an out-of-range index")
            assigned.extend(indices)
            patch_triangles = [triangles[index] for index in indices]
            region_counts[name] = len(patch_triangles)
            region_keys[name] = Counter(_triangle_geometry_key(triangle, tolerance) for triangle in patch_triangles)
            path = artifact_directory / f"{name}.stl"
            _write_binary_stl(path, patch_triangles)
            region_paths[name] = path
        if len(assigned) != len(triangles) or sorted(assigned) != list(range(len(triangles))):
            raise Stl2DError("unified region triangle indices must partition the closed STL exactly once")
    else:
        for name in ("wall", "inflow", "outflow"):
            region_paths[name], region_keys[name], region_counts[name] = read_patch(name, regions[name])

    subregions = manifest.get("subregions", {})
    if not isinstance(subregions, dict):
        raise Stl2DError("region manifest subregions must be an object")
    generated_subregions: dict[str, tuple[str, Path, Counter[tuple], int]] = {}
    explicit_subregion_parents = {
        record.get("parent_region")
        for record in subregions.values()
        if isinstance(record, dict)
    }
    # Split each semantic region that does not already have explicit manifest
    # subregions. An explicit inlet/outlet port must not suppress automatic wall
    # feature decomposition in the same manifest.
    feature_angle = float(config.get("surface_angle_degrees", 40.0))
    for parent in ("wall", "inflow", "outflow"):
        if parent in explicit_subregion_parents:
            continue
        if organization == "unified":
            indices = regions[parent]["triangle_indices"]
            parent_triangles = [triangles[index] for index in indices]
        else:
            parent_triangles = read_stl(region_paths[parent])
        components = _group_smooth_connected_triangles(
            parent_triangles, tolerance, feature_angle
        )
        if len(components) <= 1:
            continue
        if artifact_directory is None:
            raise Stl2DError("automatic region decomposition requires an artifact directory")
        artifact_directory.mkdir(parents=True, exist_ok=True)
        for patch_index, local_indices in enumerate(components, start=1):
            patch_name = f"{parent}_patch_{patch_index:03d}"
            patch_path = artifact_directory / f"{patch_name}.stl"
            patch_triangles = [parent_triangles[index] for index in local_indices]
            _write_binary_stl(patch_path, patch_triangles)
            patch_keys = Counter(
                _triangle_geometry_key(triangle, tolerance)
                for triangle in patch_triangles
            )
            generated_subregions[patch_name] = (
                parent, patch_path, patch_keys, len(patch_triangles)
            )

    subregion_paths: dict[str, list[tuple[str, Path]]] = {name: [] for name in regions}
    subregion_keys: dict[str, Counter[tuple]] = {name: Counter() for name in regions}
    for name, record in subregions.items():
        if not re.fullmatch(r"[A-Za-z0-9_]+", name):
            raise Stl2DError(f"invalid STL subregion name: {name!r}")
        if not isinstance(record, dict):
            raise Stl2DError(f"invalid {name} subregion record")
        parent = record.get("parent_region")
        if parent not in regions:
            raise Stl2DError(f"{name} subregion must name a valid parent_region")
        path, keys, count = read_patch(name, record)
        subregion_paths[parent].append((name, path))
        subregion_keys[parent].update(keys)
        region_counts[f"{parent}/{name}"] = count

    for name, (parent, path, keys, count) in generated_subregions.items():
        subregion_paths[parent].append((name, path))
        subregion_keys[parent].update(keys)
        region_counts[f"{parent}/{name}"] = count

    requested_physical_subregions = config.get("physical_subregions", [])
    if (not isinstance(requested_physical_subregions, list)
            or any(not isinstance(name, str) for name in requested_physical_subregions)
            or len(set(requested_physical_subregions)) != len(requested_physical_subregions)):
        raise Stl2DError("physical_subregions must be a list of unique subregion names")
    manifest_subregion_names = set(subregions)
    unknown_physical_subregions = set(requested_physical_subregions) - manifest_subregion_names
    if unknown_physical_subregions:
        raise Stl2DError(
            f"requested Physical Surface subregions are missing from the manifest: {sorted(unknown_physical_subregions)}"
        )
    selected_by_parent: dict[str, set[str]] = {name: set() for name in regions}
    for name in requested_physical_subregions:
        parent = subregions[name]["parent_region"]
        selected_by_parent[parent].add(name)
    for parent, selected in selected_by_parent.items():
        if selected and selected != {name for name, _path in subregion_paths[parent]}:
            raise Stl2DError(
                f"Physical Surface subregions for {parent} must cover every child patch exactly"
            )

    for parent, patches in subregion_paths.items():
        if patches and subregion_keys[parent] != region_keys[parent]:
            raise Stl2DError(
                f"{parent} subregion patches must form an exact triangle partition of their parent region"
            )

    closed_triangle_keys = Counter(
        _triangle_geometry_key(triangle, tolerance) for triangle in triangles
    )
    combined_region_keys: Counter[tuple] = Counter()
    for keys in region_keys.values():
        combined_region_keys.update(keys)
    if combined_region_keys != closed_triangle_keys:
        raise Stl2DError(
            "wall, inflow and outflow patch STLs must form an exact triangle partition of the closed STL"
        )
    if organization == "partitioned" and hashlib.sha256(stl.read_bytes()).hexdigest() != manifest.get("closed_surface_sha256"):
        raise Stl2DError("closed STL checksum does not match its region manifest")

    mesh_size_min = float(config.get("mesh_size_min", config.get("mesh_size", 0.2)))
    mesh_size_max = float(config.get("mesh_size_max", config.get("mesh_size", 0.2)))
    if (not math.isfinite(mesh_size_min) or mesh_size_min <= 0
            or not math.isfinite(mesh_size_max) or mesh_size_max <= 0
            or mesh_size_min > mesh_size_max):
        raise Stl2DError("mesh size bounds must be positive, finite and ordered")

    topology_strategy = config.get("region_surface_topology", "reparametrize")
    if topology_strategy == "classify_reparametrize":
        # Reconstruct one complete closed shell, as in Gmsh's STL-to-volume
        # workflow. Recover semantic port groups from the manifest's planar
        # cap patches after classification, instead of carrying stale entity
        # tags through ClassifySurfaces/CreateGeometry.
        cap_tolerance = max(10.0 * tolerance, 1.0e-6)
        cap_selectors: dict[str, list[tuple[str, tuple[float, ...]]]] = {
            "inflow": [], "outflow": []
        }
        for parent in ("inflow", "outflow"):
            if not subregion_paths[parent]:
                raise Stl2DError(
                    f"classified whole-shell reconstruction requires named planar {parent} subregions"
                )
            for patch_name, patch_path in subregion_paths[parent]:
                patch_triangles = read_stl(patch_path)
                # Validate the cap plane in its own orientation. The resulting
                # axis-aligned box is used only to find the corresponding
                # classified Gmsh surface entity; it is not a plane test.
                bbox, _plane_normal, _maximum_deviation = _planar_patch_selector(
                    patch_triangles, cap_tolerance, patch_name,
                )
                cap_selectors[parent].append((patch_name, bbox))

        named_subregions = [
            str(name) for name in (config.get("physical_subregions") or [])
        ]
        available_subregions = {
            patch_name
            for patches in cap_selectors.values()
            for patch_name, _bbox in patches
        }
        if named_subregions and (
            len(named_subregions) != len(set(named_subregions))
            or set(named_subregions) != available_subregions
        ):
            raise Stl2DError(
                "classified whole-shell named port groups must exactly match "
                f"the manifest subregions (requested={sorted(named_subregions)}, "
                f"available={sorted(available_subregions)})"
            )

        source_path = stl.as_posix()
        if '"' in source_path:
            raise Stl2DError("closed STL source path must not contain a quote character")
        mesh_size_min = float(config.get("mesh_size_min", config.get("mesh_size", 0.2)))
        mesh_size_max = float(config.get("mesh_size_max", config.get("mesh_size", 0.2)))
        (
            surface_angle_degrees, curve_angle_degrees,
            surface_angle_radians, curve_angle_radians,
        ) = _classification_angles(config)
        lines = [
            "// Whole-shell STL classification and reparametrization.",
            'SetFactory("Built-in");',
            "Mesh.MshFileVersion = 4.1;",
            "Mesh.Binary = 0;",
            "Mesh.ElementOrder = 1;",
            f'Merge "{source_path}";',
            "CreateTopology;",
            f"ClassifySurfaces{{{surface_angle_degrees:.17g} * Pi / 180, 1, 1, {curve_angle_degrees:.17g} * Pi / 180}};",
            "CreateGeometry;",
            "surfaceEntities[] = Surface{:};",
            "inflow[] = {};",
            "outflow[] = {};",
        ]
        for parent in ("inflow", "outflow"):
            for index, (patch_name, bbox) in enumerate(cap_selectors[parent]):
                variable = f"{parent}Cap{index}"
                values = ", ".join(f"{value:.17g}" for value in bbox)
                lines.extend((
                    f"{variable}[] = Surface In BoundingBox{{{values}}};",
                    f"{parent}[] += {variable}[];",
                ))
                if named_subregions:
                    if '"' in patch_name:
                        raise Stl2DError(
                            f"physical subregion name contains a quote character: {patch_name}"
                        )
                    lines.append(
                        f'Physical Surface("{patch_name}") = {{{variable}[]}};'
                    )
        lines.extend((
            "wall[] = surfaceEntities[];",
            "wall[] -= inflow[];",
            "wall[] -= outflow[];",
            "Surface Loop(1) = {surfaceEntities[]};",
            "Volume(1) = {1};",
            f"Mesh.MeshSizeMin = {mesh_size_min:.17g};",
            f"Mesh.MeshSizeMax = {mesh_size_max:.17g};",
            # Match the standalone circular-tee remeshing reference: the
            # target size controls the new surface mesh. Do not inherit
            # curvature-driven refinement or boundary-size extension, which
            # can recreate a dense/radial fan on irregular source facets.
            "Mesh.MeshSizeFromCurvature = 0;",
            "Mesh.MeshSizeExtendFromBoundary = 0;",
            "Mesh.MeshSizeFromPoints = 0;",
            "Mesh.Algorithm = 6;",
            "Mesh.Algorithm3D = 10;",
            "Mesh.Optimize = 1;",
            "Mesh.OptimizeNetgen = 1;",
            'Physical Surface("wall") = {wall[]};',
            *([] if named_subregions else [
                'Physical Surface("inflow") = {inflow[]};',
                'Physical Surface("outflow") = {outflow[]};',
            ]),
            'Physical Volume("fluid_domain") = {1};',
            "",
        ))
        return "\n".join(lines), {
            **topology,
            "geometry": "region_aware_classified_whole_shell",
            "surface_organization": organization,
            "region_triangle_counts": region_counts,
            "physical_groups": ["wall", "inflow", "outflow", "fluid_domain"],
            "mesh_size_min": mesh_size_min,
            "mesh_size_max": mesh_size_max,
            "region_manifest": str(manifest_path),
            "region_subregion_counts": {
                parent: len(patches) for parent, patches in subregion_paths.items() if patches
            },
            "classification": {
                "surface_angle_degrees": surface_angle_degrees,
                "curve_angle_degrees": curve_angle_degrees,
                "surface_angle_radians": surface_angle_radians,
                "curve_angle_radians": curve_angle_radians,
                "source_shell": str(stl),
                "cap_selector_tolerance_m": cap_tolerance,
                "cap_selectors": {
                    parent: [
                        {"name": name, "bounding_box_m": list(bbox)}
                        for name, bbox in selectors
                    ]
                    for parent, selectors in cap_selectors.items()
                },
            },
        }
    if topology_strategy not in {"reparametrize", "reparametrize_uniform", "preserve"}:
        raise Stl2DError(
            "region_surface_topology must be 'reparametrize', 'reparametrize_uniform', 'preserve', or 'classify_reparametrize'"
        )

    # Import each connected subregion independently. A combined inlet STL can
    # contain multiple disconnected caps; CreateTopology/CreateGeometry may
    # split such a discrete surface and invalidate its pre-conversion tag array.
    raw_patch_inputs: list[tuple[str, str, Path]] = []
    for region in ("wall", "inflow", "outflow"):
        children = subregion_paths[region]
        if children:
            raw_patch_inputs.extend((region, name, path) for name, path in children)
        else:
            raw_patch_inputs.append((region, region, region_paths[region]))

    # Gmsh's Coherence Mesh merges exact duplicate coordinates, not points
    # within OneFLOW's geometric tolerance. The input region files may be a mix
    # of ASCII double-precision STL and binary float32 STL (for example,
    # automatically decomposed wall patches versus cut inlet/outlet caps).
    # Weld every imported patch together once, then write every patch using the
    # same binary representation so shared boundary nodes remain identical.
    if artifact_directory is None:
        artifact_directory = stl.parent / f"{stl.stem}_regions"
    artifact_directory.mkdir(parents=True, exist_ok=True)
    patch_triangles = [
        (region, name, path, read_stl(path))
        for region, name, path in raw_patch_inputs
    ]
    raw_vertices = [
        point
        for _region, _name, _path, patch in patch_triangles
        for triangle in patch
        for point in triangle
    ]
    canonical_points, canonical_triangle_ids = _weld_vertices(
        raw_vertices, tolerance
    )
    patch_inputs: list[tuple[str, str, Path]] = []
    triangle_cursor = 0
    for patch_index, (region, patch_name, _source_path, patch) in enumerate(
        patch_triangles, start=1
    ):
        normalized_triangles = []
        patch_ids = canonical_triangle_ids[
            triangle_cursor:triangle_cursor + len(patch)
        ]
        triangle_cursor += len(patch)
        for ids in patch_ids:
            if len(set(ids)) != 3:
                raise Stl2DError(
                    f"{region}/{patch_name} contains a degenerate triangle after shared-node welding"
                )
            normalized_triangles.append(
                tuple(canonical_points[index] for index in ids)
            )
        normalized_path = artifact_directory / (
            f"gmsh_patch_{patch_index:03d}_{region}_{patch_name}.stl"
        )
        _write_binary_stl(normalized_path, normalized_triangles)
        patch_inputs.append((region, patch_name, normalized_path))

    lines = [
        "// Region-preserving generic STL cutting volume mesh.",
        'SetFactory("Built-in");',
        "Mesh.MshFileVersion = 4.1;",
        "Mesh.Binary = 0;",
        "Mesh.ElementOrder = 1;",
    ]
    gmsh_mesh_only_empty = config.get("gmsh_mesh_only_empty", False)
    if not isinstance(gmsh_mesh_only_empty, bool):
        raise Stl2DError("gmsh_mesh_only_empty must be a boolean")
    if gmsh_mesh_only_empty:
        # Explicit opt-in only: skip entities that already contain mesh elements.
        lines.append("Mesh.MeshOnlyEmpty = 1;")
    region_patch_variables: dict[str, list[str]] = {name: [] for name in regions}
    named_patch_variables: dict[str, str] = {}
    for index, (region, patch_name, path) in enumerate(patch_inputs):
        path_text = path.as_posix()
        if '"' in path_text:
            raise Stl2DError(f"{patch_name} region STL path must not contain a quote character")
        variable = f"regionPatch{index}"
        lines.extend((
            f'Merge "{path_text}";',
            "allImportedSurfaces[] = Surface{:};",
            f"{variable}[] = allImportedSurfaces[];",
        ))
        if index == 0:
            lines.append(f"importedSurfaces[] = {variable}[];")
        else:
            lines.extend((
                f"{variable}[] -= importedSurfaces[];",
                f"importedSurfaces[] += {variable}[];",
            ))
        region_patch_variables[region].append(variable)
        named_patch_variables[patch_name] = variable

    for region in ("wall", "inflow", "outflow"):
        variables = region_patch_variables[region]
        if not variables:
            raise Stl2DError(f"no STL patches were provided for {region}")
        lines.append(f"{region}[] = {variables[0]}[];")
        for variable in variables[1:]:
            lines.append(f"{region}[] += {variable}[];")

    lines.append("Coherence Mesh;")
    if topology_strategy == "preserve":
        # Keep the imported region patches as discrete surfaces. The default
        # CreateTopology behavior makes surfaces simply connected, which can
        # split an annular S-bend wall and invalidate the original region tags.
        # Avoid CreateGeometry here: a single parametrization of a curved
        # annular wall can produce invalid/intersecting remeshed facets.
        lines.append("CreateTopology{0,1};")
    elif topology_strategy in {"reparametrize", "reparametrize_uniform"}:
        lines.extend(("CreateTopology;", "CreateGeometry;"))
    else:
        raise Stl2DError(
            "region_surface_topology must be 'reparametrize', 'reparametrize_uniform', 'preserve', or 'classify_reparametrize'"
        )

    lines.extend((
        "Surface Loop(1) = {wall[], inflow[], outflow[]};",
        "Volume(1) = {1};",
        f"Mesh.MeshSizeMin = {mesh_size_min:.17g};",
        f"Mesh.MeshSizeMax = {mesh_size_max:.17g};",
        "Mesh.MeshSizeFromPoints = 0;" if topology_strategy == "reparametrize_uniform" else "Mesh.MeshSizeFromPoints = 1;",
        "Mesh.MeshSizeExtendFromBoundary = 0;" if topology_strategy == "reparametrize_uniform" else "Mesh.MeshSizeExtendFromBoundary = 1;",
        'Physical Surface("wall") = {wall[]};',
    ))
    if topology_strategy == "reparametrize_uniform":
        # Rebuild each named patch as a geometric surface and remesh it from
        # the requested target size, not from irregular STL vertices.
        # Unlike whole-shell cap classification, this supports oblique ports.
        lines.extend((
            "Mesh.MeshSizeFromCurvature = 0;",
            "Mesh.Algorithm = 6;",
            "Mesh.Algorithm3D = 10;",
            "Mesh.Optimize = 1;",
            "Mesh.OptimizeNetgen = 1;",
        ))
    physical_group_names = ["wall"]
    for parent in ("inflow", "outflow"):
        selected = selected_by_parent[parent]
        if selected:
            for name in sorted(selected):
                variable = named_patch_variables.get(name)
                if variable is None:
                    raise Stl2DError(f"missing imported Gmsh surface variable for subregion {name}")
                lines.append(f'Physical Surface("{name}") = {{{variable}[]}};')
                physical_group_names.append(name)
        else:
            lines.append(f'Physical Surface("{parent}") = {{{parent}[]}};')
            physical_group_names.append(parent)
    lines.extend((
        'Physical Volume("fluid_domain") = {1};',
        "",
    ))
    return "\n".join(lines), {
        **topology,
        "geometry": "region_aware_generic_stl",
        "surface_organization": organization,
        "region_triangle_counts": region_counts,
        "physical_groups": [*physical_group_names, "fluid_domain"],
        "physical_subregions": sorted(requested_physical_subregions),
        "mesh_size_min": mesh_size_min,
        "mesh_size_max": mesh_size_max,
        "region_manifest": str(manifest_path),
        "region_subregion_counts": {
            parent: len(patches) for parent, patches in subregion_paths.items() if patches
        },
        "gmsh_import_patch_count": len(patch_inputs),
        "gmsh_import_stl_encoding": "binary_float32_shared_node_canonicalized",
    }

def _closed_surface_volume_geo(
    stl: Path, triangles: list[Triangle], config: dict, tolerance: float
) -> tuple[str, dict]:
    topology = validate_closed_genus_zero_surface(triangles, tolerance)
    legacy_mesh_size = float(config.get("mesh_size", 0.25))
    mesh_size_min = float(config.get("mesh_size_min", legacy_mesh_size))
    mesh_size_max = float(config.get("mesh_size_max", legacy_mesh_size))
    surface_angle = float(config.get("surface_angle_degrees", 40.0))
    curve_angle = float(config.get("curve_angle_degrees", 180.0))
    if (
        not math.isfinite(mesh_size_min) or mesh_size_min <= 0
        or not math.isfinite(mesh_size_max) or mesh_size_max <= 0
    ):
        raise Stl2DError("mesh_size_min and mesh_size_max must be positive and finite")
    if mesh_size_min > mesh_size_max:
        raise Stl2DError("mesh_size_min must not exceed mesh_size_max")
    if not math.isfinite(surface_angle) or not 0 < surface_angle < 180:
        raise Stl2DError("surface_angle_degrees must be between 0 and 180")
    if not math.isfinite(curve_angle) or not 0 < curve_angle <= 180:
        raise Stl2DError("curve_angle_degrees must be in (0, 180]")
    boundary_name = str(config.get("boundary_name", "wall")).strip()
    volume_name = str(config.get("surface_name", "fluid_domain")).strip()
    valid_name = re.compile(r"[A-Za-z0-9_.-]{1,32}\Z")
    if (
        not valid_name.fullmatch(boundary_name)
        or not valid_name.fullmatch(volume_name)
        or boundary_name == volume_name
    ):
        raise Stl2DError("3D STL Physical Group names must be distinct valid names of at most 32 characters")
    source_path = stl.resolve().as_posix()
    if '"' in source_path:
        raise Stl2DError("STL source path must not contain a quote character")
    geo = "\n".join([
        '// Generated from a closed triangulated STL surface by OneFLOW.',
        'SetFactory("Built-in");',
        'Mesh.MshFileVersion = 4.1;',
        'Mesh.Binary = 0;',
        'Mesh.ElementOrder = 1;',
        f'Merge "{source_path}";',
        f'ClassifySurfaces{{{surface_angle:.17g} * Pi / 180, 1, 1, {curve_angle:.17g} * Pi / 180}};',
        'CreateGeometry;',
        'surfaceEntities[] = Surface{:};',
        'Surface Loop(1) = {surfaceEntities[]};',
        'Volume(1) = {1};',
        f'Mesh.MeshSizeMin = {mesh_size_min!r};',
        f'Mesh.MeshSizeMax = {mesh_size_max!r};',
        'Mesh.MeshSizeFromPoints = 1;',
        'Mesh.MeshSizeExtendFromBoundary = 1;',
        f'Physical Surface("{boundary_name}") = {{surfaceEntities[]}};',
        f'Physical Volume("{volume_name}") = {{1}};',
        '',
    ])
    return geo, {
        **topology,
        "surface_name": boundary_name,
        "volume_name": volume_name,
        "mesh_size_min": mesh_size_min,
        "mesh_size_max": mesh_size_max,
        "surface_angle_degrees": surface_angle,
        "curve_angle_degrees": curve_angle,
    }



def _cylinder_internal_flow_geo(
    stl: Path, triangles: list[Triangle], config: dict, tolerance: float
) -> tuple[str, dict]:
    """Build a region-aware CAD cylinder using a checksum-bound geometry manifest.

    The STL remains the authoritative generated input and is validated against
    its manifest. Gmsh's OCC cylinder preserves the exact analytic cylinder
    represented by that tessellation while giving inlet, outlet and wall
    independent CAD surfaces and Physical Groups.
    """
    manifest_path = stl.with_suffix(".geometry.json")
    if not manifest_path.is_file():
        raise Stl2DError(
            "cylinder_internal_flow requires its companion .geometry.json manifest"
        )
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise Stl2DError(f"cannot read cylinder geometry manifest: {exc}") from exc
    if (
        manifest.get("schema") != "oneflow.stl-geometry-manifest"
        or manifest.get("version") != 1
        or manifest.get("geometry") != "cylinder_internal_flow"
    ):
        raise Stl2DError("unsupported cylinder STL geometry manifest")
    import hashlib
    digest = hashlib.sha256(stl.read_bytes()).hexdigest()
    if digest != manifest.get("stl_sha256"):
        raise Stl2DError("cylinder STL checksum does not match its geometry manifest")

    topology = validate_closed_genus_zero_surface(triangles, tolerance)
    parameters = manifest.get("parameters")
    patches = manifest.get("patch_triangle_indices")
    if not isinstance(parameters, dict) or not isinstance(patches, dict):
        raise Stl2DError("cylinder manifest requires parameters and patch_triangle_indices")
    try:
        radius = float(parameters["radius"])
        length = float(parameters["length"])
        circumferential = int(parameters["circumferential_divisions"])
        axial = int(parameters["axial_divisions"])
    except (KeyError, TypeError, ValueError) as exc:
        raise Stl2DError("cylinder manifest has invalid geometric parameters") from exc
    if (
        not math.isfinite(radius) or radius <= 0
        or not math.isfinite(length) or length <= 0
        or circumferential < 8 or axial < 1
    ):
        raise Stl2DError("cylinder manifest has invalid radius, length or divisions")

    if set(patches) != {"wall", "inflow", "outflow"}:
        raise Stl2DError("cylinder manifest must define wall, inflow and outflow patches")
    assigned: list[int] = []
    for name in ("wall", "inflow", "outflow"):
        indices = patches[name]
        if not isinstance(indices, list) or not indices:
            raise Stl2DError(f"cylinder manifest patch {name!r} must contain triangle indices")
        if any(isinstance(i, bool) or not isinstance(i, int) for i in indices):
            raise Stl2DError(f"cylinder manifest patch {name!r} contains invalid indices")
        assigned.extend(indices)
    if sorted(assigned) != list(range(len(triangles))):
        raise Stl2DError("cylinder patch indices must cover every STL triangle exactly once")
    expected_patch_counts = {
        "wall": 2 * circumferential * axial,
        "inflow": circumferential,
        "outflow": circumferential,
    }
    if {
        name: len(patches[name]) for name in expected_patch_counts
    } != expected_patch_counts:
        raise Stl2DError(
            "cylinder patch triangle counts do not match the declared divisions"
        )

    # Confirm the labels really describe the two end planes and cylindrical
    # side, rather than blindly trusting a stale or hand-edited manifest.
    x_min, x_max = -0.5 * length, 0.5 * length
    plane_tol = max(tolerance * 100.0, max(radius, length) * 1.0e-6)
    for name, x_value in (("inflow", x_min), ("outflow", x_max)):
        for index in patches[name]:
            triangle = triangles[index]
            if any(abs(point[0] - x_value) > plane_tol for point in triangle):
                raise Stl2DError(
                    f"cylinder {name} patch contains a triangle outside its end plane"
                )
    for index in patches["wall"]:
        triangle = triangles[index]
        if all(
            abs(point[0] - x_min) <= plane_tol
            or abs(point[0] - x_max) <= plane_tol
            for point in triangle
        ):
            raise Stl2DError("cylinder wall patch contains an end-cap triangle")
        for point in triangle:
            radial_distance = math.hypot(point[1], point[2])
            if abs(radial_distance - radius) > plane_tol:
                raise Stl2DError(
                    "cylinder wall STL radius does not match its geometry manifest"
                )
    all_points = [point for triangle in triangles for point in triangle]
    if any(
        point[0] < x_min - plane_tol or point[0] > x_max + plane_tol
        for point in all_points
    ):
        raise Stl2DError("cylinder STL axial bounds do not match its geometry manifest")

    mesh_size_min = float(config.get("mesh_size_min", config.get("mesh_size", 0.2)))
    mesh_size_max = float(config.get("mesh_size_max", config.get("mesh_size", 0.2)))
    if (
        not math.isfinite(mesh_size_min) or mesh_size_min <= 0
        or not math.isfinite(mesh_size_max) or mesh_size_max <= 0
        or mesh_size_min > mesh_size_max
    ):
        raise Stl2DError("cylinder mesh size bounds must be positive and ordered")
    if '"' in stl.resolve().as_posix():
        raise Stl2DError("STL source path must not contain a quote character")

    epsilon = max(radius, length) * 1.0e-7
    geo = "\n".join([
        "// Region-aware internal-flow cylinder generated by OneFLOW.",
        'SetFactory("OpenCASCADE");',
        "Mesh.MshFileVersion = 4.1;",
        "Mesh.Binary = 0;",
        "Mesh.ElementOrder = 1;",
        f"xmin = {-0.5 * length:.17g};",
        f"xmax = {0.5 * length:.17g};",
        f"radius = {radius:.17g};",
        f"length = {length:.17g};",
        f"eps = {epsilon:.17g};",
        "Cylinder(1) = {xmin, 0, 0, length, 0, 0, radius};",
        "allSurfaces[] = Surface{:};",
        "inflow[] = Surface In BoundingBox {xmin-eps, -radius-eps, -radius-eps, xmin+eps, radius+eps, radius+eps};",
        "outflow[] = Surface In BoundingBox {xmax-eps, -radius-eps, -radius-eps, xmax+eps, radius+eps, radius+eps};",
        "wall[] = allSurfaces[];",
        "wall[] -= inflow[];",
        "wall[] -= outflow[];",
        f"Mesh.MeshSizeMin = {mesh_size_min:.17g};",
        f"Mesh.MeshSizeMax = {mesh_size_max:.17g};",
        "Mesh.MeshSizeFromPoints = 1;",
        "Mesh.MeshSizeExtendFromBoundary = 1;",
        'Physical Surface("wall") = {wall[]};',
        'Physical Surface("inflow") = {inflow[]};',
        'Physical Surface("outflow") = {outflow[]};',
        'Physical Volume("fluid_domain") = {1};',
        "",
    ])
    return geo, {
        **topology,
        "geometry": "cylinder_internal_flow",
        "radius": radius,
        "length": length,
        "circumferential_divisions": circumferential,
        "axial_divisions": axial,
        "patch_triangle_counts": {name: len(patches[name]) for name in ("wall", "inflow", "outflow")},
        "physical_groups": ["wall", "inflow", "outflow", "fluid_domain"],
        "mesh_size_min": mesh_size_min,
        "mesh_size_max": mesh_size_max,
        "meshing_geometry": "analytic_open_cascade_cylinder_from_manifest",
    }


def convert(stl: Path, sidecar: Path, geo: Path, tolerance: float = 1e-9) -> dict:
    sidecar_data = json.loads(sidecar.read_text(encoding="utf-8"))
    volume_mesh = sidecar_data.get("volume_mesh")
    if sidecar_data.get("mesh_dimension") == 3 and volume_mesh == "cylinder_internal_flow":
        # Check provenance before parsing the STL. A modified file should
        # report a manifest/checksum error even if the modification also
        # makes the STL byte stream malformed.
        manifest_path = stl.with_suffix(".geometry.json")
        if not manifest_path.is_file():
            raise Stl2DError(
                "cylinder_internal_flow requires its companion .geometry.json manifest"
            )
        try:
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            raise Stl2DError(f"cannot read cylinder geometry manifest: {exc}") from exc
        import hashlib
        if hashlib.sha256(stl.read_bytes()).hexdigest() != manifest.get("stl_sha256"):
            raise Stl2DError("cylinder STL checksum does not match its geometry manifest")
    triangles = read_stl(stl)
    if sidecar_data.get("mesh_dimension") == 3 and volume_mesh == "region_aware_closed_surface_automatic_tetrahedra":
        geometry, report = _region_aware_closed_surface_volume_geo(
            stl, triangles, sidecar_data, tolerance,
            artifact_directory=geo.parent / f"{geo.stem}_regions",
        )
        geo.parent.mkdir(parents=True, exist_ok=True)
        geo.write_text(geometry, encoding="utf-8", newline="\n")
        report["geo"] = str(geo)
        return report
    if sidecar_data.get("mesh_dimension") == 3 and volume_mesh == "cylinder_internal_flow":
        geometry, report = _cylinder_internal_flow_geo(
            stl, triangles, sidecar_data, tolerance
        )
        geo.parent.mkdir(parents=True, exist_ok=True)
        geo.write_text(geometry, encoding="utf-8", newline="\n")
        report["geo"] = str(geo)
        return report
    if sidecar_data.get("mesh_dimension") == 3 and volume_mesh == "closed_surface_automatic_tetrahedra":
        geometry, report = _closed_surface_volume_geo(
            stl, triangles, sidecar_data, tolerance
        )
        geo.parent.mkdir(parents=True, exist_ok=True)
        geo.write_text(geometry, encoding="utf-8", newline="\n")
        report["geo"] = str(geo)
        return report
    supported_volume_meshes = {
        "axis_aligned_cube_single_hex",
        "axis_aligned_cube_six_tetrahedra",
        "axis_aligned_cube_automatic_tetrahedra",
    }
    if sidecar_data.get("mesh_dimension") == 3 and volume_mesh not in supported_volume_meshes:
        raise Stl2DError(f"unsupported 3D volume mesh strategy: {volume_mesh}")
    if volume_mesh in {
        "axis_aligned_cube_single_hex",
        "axis_aligned_cube_six_tetrahedra",
        "axis_aligned_cube_automatic_tetrahedra",
    }:
        geometry, report = _cube_volume_geo(
            triangles, tolerance, sidecar_data.get("boundary_groups"),
            volume_mesh, float(sidecar_data.get("mesh_size", 0.5)))
        geo.parent.mkdir(parents=True, exist_ok=True)
        geo.write_text(geometry, encoding="utf-8", newline="\n")
        report["geo"] = str(geo)
        return report
    loop = extract_boundary(triangles, tolerance)
    config, assignments = _read_sidecar(sidecar, loop, tolerance)
    layout = _transfinite_cell_layout(loop, config)
    geo.parent.mkdir(parents=True, exist_ok=True)
    geo.write_text(build_geo(loop, assignments, config), encoding="utf-8", newline="\n")
    report = {
        "triangles": len(triangles),
        "boundary_vertices": len(loop),
        "boundary_edges": len(assignments),
        "body_boundary_edges": len(loop) if "_domain_bounds" in config else 0,
        "geo": str(geo),
    }
    if layout:
        report["structured_cells"] = {
            "x": layout["x"],
            "y": layout["y"],
            "total": layout["x"] * layout["y"],
        }
    return report


def _validate_tetrahedral_boundary(elements: list[tuple[int, int, tuple[int, ...]]]) -> dict:
    """Check TRI_3 facets against the faces of an arbitrary linear tetrahedral mesh."""
    face_incidence: Counter[tuple[int, int, int]] = Counter()
    surface_faces: set[tuple[int, int, int]] = set()
    tetrahedron_count = 0
    for entity_dimension, element_type, node_ids in elements:
        if entity_dimension == 3:
            if element_type != 4 or len(node_ids) != 4:
                raise Stl2DError(
                    "tetrahedral topology validation requires first-order TETRA_4 volume cells"
                )
            if len(set(node_ids)) != 4:
                raise Stl2DError("TETRA_4 element contains repeated node tags")
            tetrahedron_count += 1
            for omitted in range(4):
                face = tuple(sorted(node_ids[:omitted] + node_ids[omitted + 1:]))
                face_incidence[face] += 1
                if face_incidence[face] > 2:
                    raise Stl2DError(
                        f"non-manifold tetrahedral face is shared by more than two cells: {face}"
                    )
        elif entity_dimension == 2:
            if element_type != 2 or len(node_ids) != 3:
                raise Stl2DError(
                    "tetrahedral boundary validation requires first-order TRI_3 surface elements"
                )
            face = tuple(sorted(node_ids))
            if face in surface_faces:
                raise Stl2DError(f"duplicate TRI_3 boundary element: {face}")
            surface_faces.add(face)

    if tetrahedron_count == 0:
        raise Stl2DError("tetrahedral topology validation found no TETRA_4 volume cells")
    for face in surface_faces:
        if face not in face_incidence:
            raise Stl2DError(
                f"TRI_3 surface element does not match any TETRA_4 face: {face}"
            )
    boundary_faces = {face for face, count in face_incidence.items() if count == 1}
    missing = boundary_faces - surface_faces
    if missing:
        face = min(missing)
        raise Stl2DError(
            f"TETRA_4 exterior face has no matching TRI_3 boundary element: {face}"
        )
    return {
        "tetrahedron_cells": tetrahedron_count,
        "exterior_faces": len(boundary_faces),
        "internal_faces": sum(count == 2 for count in face_incidence.values()),
        "surface_triangles": len(surface_faces),
    }


def inspect_msh4(path: Path, geometry_contract: dict | None = None) -> dict:
    """Inspect MSH 4.1 topology, coordinates and first-order triangle quality."""
    lines = path.read_text(encoding="utf-8").splitlines()

    def section(name: str) -> list[str]:
        try:
            first = lines.index("$" + name)
            last = lines.index("$End" + name, first + 1)
        except ValueError as exc:
            raise Stl2DError(f"MSH file is missing the {name} section") from exc
        return lines[first + 1:last]

    mesh_format = section("MeshFormat")
    if not mesh_format:
        raise Stl2DError("MSH MeshFormat section is empty")
    format_values = mesh_format[0].split()
    if len(format_values) < 3 or format_values[0] != "4.1" or format_values[1] != "0":
        raise Stl2DError("generated mesh must be MSH 4.1 ASCII")

    node_tokens = " ".join(section("Nodes")).split()
    if len(node_tokens) < 4:
        raise Stl2DError("MSH Nodes section is empty or truncated")
    block_count, node_count = int(node_tokens[0]), int(node_tokens[1])
    cursor = 4
    nodes: dict[int, Point] = {}
    for _ in range(block_count):
        if cursor + 4 > len(node_tokens):
            raise Stl2DError("truncated MSH 4.1 node block header")
        entity_dim, _entity_tag, parametric, count = map(int, node_tokens[cursor:cursor + 4])
        cursor += 4
        if entity_dim not in (0, 1, 2, 3) or parametric not in (0, 1) or count < 0:
            raise Stl2DError("invalid MSH 4.1 node block header")
        tags = list(map(int, node_tokens[cursor:cursor + count]))
        if len(tags) != count:
            raise Stl2DError("truncated MSH 4.1 node tags")
        cursor += count
        for tag in tags:
            coordinate_count = 3 + (entity_dim if parametric else 0)
            if cursor + coordinate_count > len(node_tokens):
                raise Stl2DError("truncated MSH 4.1 node coordinates")
            xyz = tuple(float(value) for value in node_tokens[cursor:cursor + 3])
            cursor += coordinate_count
            if not all(math.isfinite(value) for value in xyz) or tag in nodes:
                raise Stl2DError("non-finite coordinates or duplicate MSH node tag")
            nodes[tag] = xyz
    if len(nodes) != node_count:
        raise Stl2DError("MSH node block counts do not match the file header")

    coordinate_values = list(nodes.values())
    coordinate_scale = max(
        max(point[axis] for point in coordinate_values)
        - min(point[axis] for point in coordinate_values)
        for axis in range(3)
    )
    area_tolerance = 64.0 * math.ulp(1.0) * coordinate_scale * coordinate_scale
    volume_tolerance = 64.0 * math.ulp(1.0) * coordinate_scale ** 3

    try:
        entity_tokens = " ".join(section("Entities")).split()
    except Stl2DError:
        # Older synthetic regression fixtures omitted Entities; their physical
        # element counts are unknown and must not be treated as validated.
        entity_tokens = []
    entity_physical_tags: dict[tuple[int, int], list[int]] = {}
    if entity_tokens:
        if len(entity_tokens) < 4:
            raise Stl2DError("MSH Entities section is empty or truncated")
        entity_counts = list(map(int, entity_tokens[:4]))
        entity_cursor = 4
        for dimension, entity_count in enumerate(entity_counts):
            for _ in range(entity_count):
                if entity_cursor >= len(entity_tokens):
                    raise Stl2DError("truncated MSH 4.1 entity record")
                entity_tag = int(entity_tokens[entity_cursor])
                entity_cursor += 1
                entity_cursor += 3 if dimension == 0 else 6
                if entity_cursor >= len(entity_tokens):
                    raise Stl2DError("truncated MSH 4.1 entity physical-tag count")
                physical_count = int(entity_tokens[entity_cursor])
                entity_cursor += 1
                if entity_cursor + physical_count > len(entity_tokens):
                    raise Stl2DError("truncated MSH 4.1 entity physical tags")
                physical_tags = list(map(int, entity_tokens[entity_cursor:entity_cursor + physical_count]))
                entity_cursor += physical_count
                entity_physical_tags[(dimension, entity_tag)] = physical_tags
                if dimension > 0:
                    if entity_cursor >= len(entity_tokens):
                        raise Stl2DError("truncated MSH 4.1 entity boundary count")
                    boundary_count = int(entity_tokens[entity_cursor])
                    entity_cursor += 1 + boundary_count
        if entity_cursor != len(entity_tokens):
            raise Stl2DError("MSH 4.1 Entities section has unexpected trailing values")

    element_tokens = " ".join(section("Elements")).split()
    if len(element_tokens) < 4:
        raise Stl2DError("MSH Elements section is empty or truncated")
    element_block_count, element_count = int(element_tokens[0]), int(element_tokens[1])
    cursor = 4
    element_types: Counter[int] = Counter()
    element_records: list[tuple[int, int, tuple[int, ...]]] = []
    physical_group_element_counts: Counter[tuple[int, int]] = Counter()
    triangle_areas: list[float] = []
    triangle_qualities: list[float] = []
    triangle_min_angles: list[float] = []
    tetrahedron_volumes: list[float] = []
    tetrahedron_qualities: list[float] = []
    tetrahedron_quality_records: list[dict] = []
    geometry_checked_tetrahedra = 0
    geometry_checked_samples = 0
    degenerate_tetrahedron_count = 0
    positive_xy = negative_xy = 0
    for _ in range(element_block_count):
        if cursor + 4 > len(element_tokens):
            raise Stl2DError("truncated MSH 4.1 element block header")
        entity_dim, entity_tag, element_type, count = map(
            int, element_tokens[cursor:cursor + 4]
        )
        cursor += 4
        arity = {1: 2, 2: 3, 3: 4, 4: 4, 5: 8}.get(element_type)
        if arity is None:
            raise Stl2DError(f"unsupported element type {element_type} in reference mesh")
        element_types[element_type] += count
        for physical_tag in entity_physical_tags.get((entity_dim, entity_tag), []):
            physical_group_element_counts[(entity_dim, physical_tag)] += count
        for _element in range(count):
            if cursor + 1 + arity > len(element_tokens):
                raise Stl2DError("truncated MSH 4.1 element connectivity")
            _tag = int(element_tokens[cursor])
            node_ids = list(map(int, element_tokens[cursor + 1:cursor + 1 + arity]))
            cursor += 1 + arity
            if any(node_id not in nodes for node_id in node_ids):
                raise Stl2DError("MSH element references an unknown node")
            element_records.append((entity_dim, element_type, tuple(node_ids)))
            if element_type == 2:
                p0, p1, p2 = (nodes[node_id] for node_id in node_ids)
                u = tuple(p1[i] - p0[i] for i in range(3))
                v = tuple(p2[i] - p0[i] for i in range(3))
                cross = (
                    u[1] * v[2] - u[2] * v[1],
                    u[2] * v[0] - u[0] * v[2],
                    u[0] * v[1] - u[1] * v[0],
                )
                area = 0.5 * math.sqrt(sum(value * value for value in cross))
                signed_xy = 0.5 * (u[0] * v[1] - u[1] * v[0])
                lengths = (
                    math.dist(p0, p1), math.dist(p1, p2), math.dist(p2, p0)
                )
                if area <= area_tolerance or min(lengths) <= 0.0:
                    raise Stl2DError(
                        "generated mesh contains a degenerate TRI_3 element: "
                        f"element_tag={_tag}, entity=({entity_dim}, {entity_tag}), "
                        f"nodes={node_ids}, points={p0!r}, {p1!r}, {p2!r}, "
                        f"area={area:.17g}, area_tolerance={area_tolerance:.17g}, "
                        f"edge_lengths={lengths!r}"
                    )
                angles = []
                for opposite, adjacent_a, adjacent_b in (
                    (lengths[1], lengths[0], lengths[2]),
                    (lengths[2], lengths[0], lengths[1]),
                    (lengths[0], lengths[1], lengths[2]),
                ):
                    cosine = (adjacent_a**2 + adjacent_b**2 - opposite**2) / (
                        2.0 * adjacent_a * adjacent_b
                    )
                    angles.append(math.degrees(math.acos(max(-1.0, min(1.0, cosine)))))
                triangle_areas.append(area)
                triangle_qualities.append(
                    4.0 * math.sqrt(3.0) * area / sum(length * length for length in lengths)
                )
                triangle_min_angles.append(min(angles))
                if signed_xy > 0.0:
                    positive_xy += 1
                elif signed_xy < 0.0:
                    negative_xy += 1
            elif entity_dim == 3 and element_type == 4:
                p0, p1, p2, p3 = (nodes[node_id] for node_id in node_ids)
                if geometry_contract is not None:
                    try:
                        main_radius = float(geometry_contract["main_diameter"]) / 2.0
                        branch_radius = float(geometry_contract["branch_diameter"]) / 2.0
                        main_inlet = float(geometry_contract["main_inlet_length"])
                        main_outlet = float(geometry_contract["main_outlet_length"])
                        branch_length = float(geometry_contract["branch_inlet_length"])
                    except (KeyError, TypeError, ValueError) as exc:
                        raise Stl2DError("invalid T-junction volume geometry contract") from exc
                    if not all(math.isfinite(value) and value > 0.0 for value in (
                        main_radius, branch_radius, main_inlet, main_outlet, branch_length
                    )):
                        raise Stl2DError("T-junction volume geometry parameters must be positive and finite")
                    tetra_points = (p0, p1, p2, p3)
                    samples = list(tetra_points)
                    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
                        samples.append(tuple(
                            (tetra_points[i][axis] + tetra_points[j][axis]) * 0.5
                            for axis in range(3)
                        ))
                    samples.append(tuple(
                        sum(point[axis] for point in tetra_points) / 4.0
                        for axis in range(3)
                    ))
                    geometry_tolerance = float(
                        geometry_contract.get(
                            "containment_tolerance_m",
                            _geometry_coordinate_tolerance(
                                coordinate_values, coordinate_scale
                            ),
                        )
                    )
                    if not math.isfinite(geometry_tolerance) or geometry_tolerance <= 0.0:
                        raise Stl2DError(
                            "T-junction containment_tolerance_m must be positive and finite"
                        )
                    sample_labels = (
                        "vertex_0", "vertex_1", "vertex_2", "vertex_3",
                        "edge_01", "edge_02", "edge_03", "edge_12", "edge_13", "edge_23",
                        "centroid",
                    )
                    for sample_index, sample in enumerate(samples):
                        membership = _t_junction_sample_membership(
                            sample, main_radius, branch_radius, main_inlet,
                            main_outlet, branch_length, geometry_tolerance,
                        )
                        if not membership["inside_union"]:
                            margins = {
                                key: round(value, 12)
                                for key, value in membership.items()
                                if key.endswith("_excess")
                            }
                            raise MeshGeometryValidationError(
                                f"Tetrahedron {_tag} sample {sample_labels[sample_index]} "
                                f"at ({sample[0]:.12g}, {sample[1]:.12g}, {sample[2]:.12g}) "
                                "is outside the Boolean-union fluid domain; "
                                f"outside-distance diagnostics (m): {margins}; "
                                f"geometry_tolerance={geometry_tolerance:.12g} m."
                            )
                    geometry_checked_samples += len(samples)
                    geometry_checked_tetrahedra += 1
                a = tuple(p1[i] - p0[i] for i in range(3))
                b = tuple(p2[i] - p0[i] for i in range(3))
                c = tuple(p3[i] - p0[i] for i in range(3))
                cross_bc = (
                    b[1] * c[2] - b[2] * c[1],
                    b[2] * c[0] - b[0] * c[2],
                    b[0] * c[1] - b[1] * c[0],
                )
                determinant = sum(a[i] * cross_bc[i] for i in range(3))
                volume = abs(determinant) / 6.0
                if volume <= volume_tolerance:
                    degenerate_tetrahedron_count += 1
                edge_squared_sum = sum(
                    math.dist(nodes[node_ids[i]], nodes[node_ids[j]]) ** 2
                    for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
                )
                # Mean-ratio quality is scale-independent and equals one
                # for an equilateral tetrahedron. Degenerate cells are kept
                # in the report with quality zero; diagnostics do not gate
                # conversion or the solver smoke-test workflow.
                quality = (
                    12.0 * (3.0 * volume) ** (2.0 / 3.0) / edge_squared_sum
                    if volume > volume_tolerance and edge_squared_sum > 0.0
                    else 0.0
                )
                quality = min(1.0, quality)
                tetrahedron_volumes.append(volume)
                tetrahedron_qualities.append(quality)
                tetrahedron_quality_records.append({
                    "element_tag": _tag,
                    "node_tags": node_ids,
                    "quality": quality,
                    "volume": volume,
                    "centroid": [
                        sum(nodes[node_id][axis] for node_id in node_ids) / 4.0
                        for axis in range(3)
                    ],
                })
                if len(tetrahedron_quality_records) > 10:
                    tetrahedron_quality_records.sort(
                        key=lambda item: (item["quality"], item["element_tag"])
                    )
                    del tetrahedron_quality_records[10:]

    if sum(element_types.values()) != element_count:
        raise Stl2DError("MSH 4.1 element block counts do not match the file header")

    tetrahedral_topology = None
    if element_types.get(4, 0):
        volume_types = {
            element_type for dimension, element_type, _nodes in element_records
            if dimension == 3
        }
        if volume_types != {4}:
            raise Stl2DError(
                "automatic tetrahedral boundary validation does not accept mixed volume cell families"
            )
        tetrahedral_topology = _validate_tetrahedral_boundary(element_records)

    physical_groups = []
    physical_section = section("PhysicalNames")
    if physical_section:
        expected_groups = int(physical_section[0])
        for row in physical_section[1:]:
            values = row.split(maxsplit=2)
            if len(values) != 3:
                raise Stl2DError("invalid MSH PhysicalNames record")
            physical_groups.append({
                "dimension": int(values[0]),
                "tag": int(values[1]),
                "name": values[2].strip().strip('"'),
                "element_count": physical_group_element_counts.get(
                    (int(values[0]), int(values[1])), 0
                ),
            })
        if len(physical_groups) != expected_groups:
            raise Stl2DError("MSH PhysicalNames count does not match its header")

    coordinates = list(nodes.values())
    bounds = {
        "minimum": [min(point[axis] for point in coordinates) for axis in range(3)],
        "maximum": [max(point[axis] for point in coordinates) for axis in range(3)],
    }

    ordered_qualities = sorted(tetrahedron_qualities)

    def percentile(fraction: float) -> float:
        if not ordered_qualities:
            return 0.0
        position = (len(ordered_qualities) - 1) * fraction
        lower = math.floor(position)
        upper = math.ceil(position)
        if lower == upper:
            return ordered_qualities[lower]
        return ordered_qualities[lower] + (
            ordered_qualities[upper] - ordered_qualities[lower]
        ) * (position - lower)

    quality_thresholds = (0.1, 0.2, 0.3)
    tetrahedron_quality_records.sort(key=lambda item: (item["quality"], item["element_tag"]))
    tetrahedron_quality_summary = {
        "metric": "mean_ratio",
        "degenerate_count": degenerate_tetrahedron_count,
        "minimum_quality": min(tetrahedron_qualities) if tetrahedron_qualities else 0.0,
        "mean_quality": (sum(tetrahedron_qualities) / len(tetrahedron_qualities)) if tetrahedron_qualities else 0.0,
        "quality_percentiles": {
            f"p{int(fraction * 100):02d}": percentile(fraction)
            for fraction in (0.05, 0.50, 0.95)
        },
        "quality_below_threshold_counts": {
            f"{threshold:.1f}": sum(value < threshold for value in tetrahedron_qualities)
            for threshold in quality_thresholds
        },
        "worst_elements": tetrahedron_quality_records[:10],
        "minimum_volume": min(tetrahedron_volumes) if tetrahedron_volumes else 0.0,
        "total_volume": sum(tetrahedron_volumes),
    }
    return {
        "format": format_values[0],
        "binary": False,
        "nodes": node_count,
        "elements": element_count,
        "element_types": {str(key): value for key, value in sorted(element_types.items())},
        "line_elements": element_types.get(1, 0),
        "triangle_elements": element_types.get(2, 0),
        "quadrilateral_elements": element_types.get(3, 0),
        "tetrahedron_elements": element_types.get(4, 0),
        "hexahedron_elements": element_types.get(5, 0),
        "tetrahedral_topology": tetrahedral_topology,
        "geometry_validation": ({
            "status": "PASS",
            "geometry": "orthogonal_pipe_tee_boolean_union",
            "checked_tetrahedra": geometry_checked_tetrahedra,
            "checked_vertices_edge_midpoints_and_centroids": geometry_checked_samples,
            "outside_samples": 0,
        } if geometry_contract is not None else None),
        "physical_groups": physical_groups,
        "coordinate_bounds": bounds,
        "tetrahedron_quality": tetrahedron_quality_summary,
        "triangle_quality": {
            "degenerate_count": 0,
            "positive_xy_orientation_count": positive_xy,
            "negative_xy_orientation_count": negative_xy,
            "minimum_area": min(triangle_areas) if triangle_areas else 0.0,
            "maximum_area": max(triangle_areas) if triangle_areas else 0.0,
            "minimum_quality": min(triangle_qualities) if triangle_qualities else 0.0,
            "minimum_angle_degrees": min(triangle_min_angles) if triangle_min_angles else 0.0,
        },
    }

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stl", type=Path)
    parser.add_argument("--boundaries", type=Path, required=True)
    parser.add_argument("--geo", type=Path, required=True)
    parser.add_argument("--tolerance", type=float, default=1e-9)
    parser.add_argument("--gmsh", help="optional Gmsh executable")
    parser.add_argument("--msh", type=Path, help="output MSH path; required with --gmsh")
    args = parser.parse_args()
    try:
        report = convert(args.stl,args.boundaries,args.geo,args.tolerance)
        print(json.dumps(report,indent=2))
        if args.gmsh:
            if not args.msh: parser.error("--msh is required with --gmsh")
            args.msh.parent.mkdir(parents=True, exist_ok=True)
            subprocess.run(
                [args.gmsh, str(args.geo), "-2", "-format", "msh4", "-o", str(args.msh)],
                check=True,
            )
    except (OSError,json.JSONDecodeError,Stl2DError,subprocess.CalledProcessError) as exc:
        parser.exit(2,f"stl_to_gmsh: {exc}\n")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
