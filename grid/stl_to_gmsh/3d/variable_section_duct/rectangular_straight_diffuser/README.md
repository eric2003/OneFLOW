# Rectangular straight diffuser

This case models a straight duct with a rectangular cross-section that expands
along X. Width and height are independent parameters and either may remain
constant while the other changes.

## Generic geometry

The inlet and outlet extensions have constant sections. Between them, the
width and height vary linearly and independently:

\[
w(\xi)=w_i+\xi(w_o-w_i),\qquad
h(\xi)=h_i+\xi(h_o-h_i),\quad 0\leq\xi\leq1.
\]

The generator integrates the resulting quadratic area profile analytically
and checks the triangulated shell volume against that result.

## Six boundary patches

The shell retains six named patches: wall_bottom, wall_right, wall_top,
wall_left, inflow and outflow. The four wall patches remain separate in
surface_patch_manifest.json, while the standard Gmsh boundary contract groups
them into one Physical Surface named wall. The end caps remain separate
inflow and outflow regions.

## Reuse and scope

The case reuses grid/stl_to_gmsh/swept_surface.py for polygonal shell
construction, cap triangulation, topology inspection and STL output. It does
not duplicate the sweep kernel used by the constant rectangular duct or the
straight circular diffuser.

The current generic profile is linear. Piecewise-linear, cosine and spline
profiles are future extensions, not implemented options. Curved centrelines
and mixed cross-section segments are outside the current scope.

## Standalone generation

From the repository root:

~~~bash
python grid/stl_to_gmsh/3d/variable_section_duct/rectangular_straight_diffuser/geometry/python/generate_diffuser.py --output "$HOME/.oneflow/mesh-generation/rectangular_straight_diffuser/generic/rectangular_diffuser.stl"
~~~

Generated files are written beside the requested STL, outside the source tree.
The geometry sidecar records the parameter definition, generator hash,
surface metrics and region/patch manifest references.

## Experimental configurations

An experiment-matched variant will use a separately named configuration
directory once its source and geometric data are identified. The generic case
does not invent experimental dimensions, transition laws or test-section
lengths.
