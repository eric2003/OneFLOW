"""C-bend-specific adapter that defines inputs for the generic planar cutter."""
from __future__ import annotations
import math
from collections.abc import Mapping

def build_c_bend_cut_planes(parameters: Mapping) -> dict:
    """Place transverse cutting planes one sample inside each terminal section.

    The generic cutter receives only point, normal and retained half-space;
    it does not inspect the C-bend formula, profile or geometry manifest.
    """
    radius=float(parameters["centerline_radius"])
    angles=tuple(float(value) for value in parameters["arc_angles_degrees"])
    divisions=parameters["arc_divisions_per_segment"]
    if not math.isfinite(radius) or radius<=0:
        raise ValueError("centerline_radius must be finite and positive")
    if not angles or any(not math.isfinite(value) or value<=0 for value in angles):
        raise ValueError("arc_angles_degrees must contain positive finite angles")
    if isinstance(divisions,bool) or not isinstance(divisions,int) or divisions<2:
        raise ValueError("arc_divisions_per_segment must be an integer >= 2")
    from generate_c_bend import centreline_frame
    inlet_theta=math.radians(angles[0])/divisions
    outlet_theta=math.radians(sum(angles))-math.radians(angles[-1])/divisions
    inlet_point,inlet_tangent,_,_=centreline_frame(radius,inlet_theta)
    outlet_point,outlet_tangent,_,_=centreline_frame(radius,outlet_theta)
    return {
        "inlet":{"point":list(inlet_point),"normal":list(inlet_tangent),"keep_positive":True},
        "outlet":{"point":list(outlet_point),"normal":list(outlet_tangent),"keep_positive":False},
    }
