"""Shared execution pipeline for the four rectangular C-bend routes."""
from __future__ import annotations
import contextlib, importlib.util, io, json, math, shutil, subprocess, sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[7]
if str(ROOT) not in sys.path: sys.path.insert(0,str(ROOT))
import grid  # noqa: F401 -- package initialization applies the shared runtime bootstrap
from grid.stl_to_gmsh.converter import inspect_msh4
from grid.stl_to_gmsh.generate_volume_mesh import generate as generate_volume_mesh
from grid.stl_to_gmsh.native_cpp_stl_volume_mesh import run_native_cpp_stl_volume_mesh
from tools.verification.implementation_events import (
    ImplementationStageEvent, prepare_implementation_event_directory,
    refresh_implementation_event_directory,
)
from generate_c_bend import build_occ_geo, generate as generate_manual_surface

CONTRACT_PATH = ROOT / "tools/mesh_contracts/examples/pipe_c_bend_rectangular_diffuser.json"

EXPECTED_GROUPS={(2,"wall"),(2,"inflow"),(2,"outflow"),(3,"fluid_domain")}
DIFFUSER_GEOMETRY=ROOT/"grid/stl_to_gmsh/3d/variable_section_duct/straight_circular_diffuser/geometry/python/occ_to_stl.py"

def _implementation_stage(events_directory, implementation_id, stage_id, language, module):
    return ImplementationStageEvent(
        events_directory / f"{stage_id}.events.jsonl",
        stage_id,
        language=language,
        implementation_id=implementation_id,
        module=module,
    )


def _run(command, label, cwd):
    try:
        result=subprocess.run(command,check=True,capture_output=True,text=True,cwd=cwd,timeout=600)
    except (subprocess.CalledProcessError,subprocess.TimeoutExpired) as error:
        detail=(getattr(error,"stderr",None) or getattr(error,"stdout",None) or str(error))
        raise RuntimeError(f"{label} failed: {str(detail)[-8000:]}") from error
    return {"stdout_tail":result.stdout[-4000:],"stderr_tail":result.stderr[-4000:]}

def _validate_mesh(path):
    summary=inspect_msh4(path)
    groups={(item["dimension"],item["name"]) for item in summary["physical_groups"]}
    if groups!=EXPECTED_GROUPS: raise RuntimeError(f"Physical Groups {sorted(groups)} != {sorted(EXPECTED_GROUPS)}")
    counts={(item["dimension"],item["name"]):item.get("element_count",0) for item in summary["physical_groups"]}
    empty=sorted(f"{d}:{n}" for d,n in EXPECTED_GROUPS if counts.get((d,n),0)<=0)
    if empty: raise RuntimeError(f"Empty Physical Groups: {empty}")
    if summary["tetrahedron_elements"]<=0 or summary["triangle_elements"]<=0:
        raise RuntimeError("Mesh must contain tetrahedra and boundary triangles")
    return summary

def _export_occ_surface(surface_msh, stl):
    spec=importlib.util.spec_from_file_location("oneflow_c_bend_occ_surface_export",DIFFUSER_GEOMETRY)
    if spec is None or spec.loader is None: raise RuntimeError("Cannot load shared OCC region exporter")
    module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module)
    return module.export_msh4_surface(surface_msh,stl)

def _cut_manual_surface(source, output_dir, planes):
    from grid.stl_import.cut_surface_cli import main as cut_main
    inlet=planes["inlet"]; outlet=planes["outlet"]
    args=["--input",str(source),"--output-directory",str(output_dir),
        "--inlet-point",*(str(v) for v in inlet["point"]),"--inlet-normal",*(str(v) for v in inlet["normal"]),
        "--outlet-point",*(str(v) for v in outlet["point"]),"--outlet-normal",*(str(v) for v in outlet["normal"]),
        "--inlet-keep","positive" if inlet["keep_positive"] else "negative",
        "--outlet-keep","positive" if outlet["keep_positive"] else "negative"]
    with contextlib.redirect_stdout(io.StringIO()):
        status=cut_main(args)
    if status!=0: raise RuntimeError(f"Generic Planar Cut returned {status}")


def _validate_cut_surface(output_dir):
    report_path=output_dir/"cut_report.json"
    if not report_path.is_file(): raise RuntimeError("Generic Planar Cut did not write cut_report.json")
    report=json.loads(report_path.read_text(encoding="utf-8"))
    if report.get("analytic_geometry_metadata_read") is not False:
        raise RuntimeError("Generic Planar Cut must operate as a blind-input surface operation")
    regions=json.loads((output_dir/"region_manifest.json").read_text(encoding="utf-8"))
    if set(regions.get("regions",{}))!={"wall","inflow","outflow"}:
        raise RuntimeError("Generic Planar Cut did not produce the required named regions")
    return report

def run_route(
    route, case_directory, gmsh, mesh_size=0.02, geometry_executable=None,
    native_cpp_volume_mesh=False,
):
    if route not in {"occ_native","occ_to_stl","manual_stl","generic_planar_cut"}:
        raise ValueError(f"Unsupported C-bend route: {route}")
    if not math.isfinite(mesh_size) or mesh_size<=0: raise ValueError("mesh_size must be finite and positive")
    if native_cpp_volume_mesh and (route != "manual_stl" or geometry_executable is None):
        raise ValueError("Native C++ volume meshing requires the Manual STL route and Geometry CLI.")
    executable=shutil.which(gmsh) or gmsh
    root=Path(case_directory).expanduser().resolve()
    inputs,results=root/"input",root/"results"
    inputs.mkdir(parents=True,exist_ok=True); results.mkdir(parents=True,exist_ok=True)
    events_directory=root/"events"
    if native_cpp_volume_mesh:
        refresh_implementation_event_directory(events_directory)
    else:
        prepare_implementation_event_directory(events_directory)
    implementation_id=f"stl_to_gmsh.variable_section_duct.rectangular_c_bend_diffuser.{route}"
    mesh=results/"rectangular_c_bend_diffuser.msh"
    route_report=results/"rectangular_c_bend_diffuser.route-report.json"
    mesh.unlink(missing_ok=True); route_report.unlink(missing_ok=True)
    p=None; geometry_report=None; surface_export=None; cut_report=None; gmsh_report={}
    surface_file=None; geometry_file=None; source_surface=None; cutting_planes=None
    native_volume_report=None; native_volume_summary=None

    if route=="occ_native":
        geometry_file=inputs/"rectangular_c_bend_occ_native.geo"
        with _implementation_stage(events_directory,implementation_id,"source_geometry_generation","cpp" if geometry_executable is not None else "python","OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_routes.build_occ_geo"):
            if geometry_executable is None:
                geometry_file.write_text(build_occ_geo(mesh_size,msh_version=4.1),encoding="utf-8")
            else:
                _run([str(geometry_executable),"rectangular-c-bend-diffuser-occ-geo","--config",str(CONTRACT_PATH),"--output",str(geometry_file),"--mesh-size",str(mesh_size),"--msh-version","4.1"],"Native C++ OCC GEO generation",ROOT)
        gmsh_report=_run([executable,str(geometry_file),"-3","-format","msh4","-o",str(mesh)],"OCC Native volume meshing",root)
    elif route=="occ_to_stl":
        geometry_file=inputs/"rectangular_c_bend_occ_to_stl.geo"
        with _implementation_stage(events_directory,implementation_id,"source_geometry_generation","cpp" if geometry_executable is not None else "python","OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_routes.build_occ_geo"):
            if geometry_executable is None:
                geometry_file.write_text(build_occ_geo(mesh_size,msh_version=4.1),encoding="utf-8")
            else:
                _run([str(geometry_executable),"rectangular-c-bend-diffuser-occ-geo","--config",str(CONTRACT_PATH),"--output",str(geometry_file),"--mesh-size",str(mesh_size),"--msh-version","4.1"],"Native C++ OCC GEO generation",ROOT)
        surface_msh=inputs/"rectangular_c_bend_occ_surface.msh"
        surface_file=inputs/"rectangular_c_bend_occ.stl"
        surface_msh.unlink(missing_ok=True); surface_file.unlink(missing_ok=True)
        gmsh_report=_run([executable,str(geometry_file),"-2","-format","msh4","-o",str(surface_msh)],"OCC surface meshing",root)
        with _implementation_stage(events_directory,implementation_id,"surface_stl_export","python","run_routes._export_occ_surface"):
            surface_export=_export_occ_surface(surface_msh,surface_file)
        with _implementation_stage(events_directory,implementation_id,"volume_mesh_generation","python","grid.stl_to_gmsh.generate_volume_mesh"):
            volume=generate_volume_mesh(surface_file,mesh,executable,mesh_size,mesh_size,region_surface_topology="reparametrize",gmsh_timeout_seconds=600)
        if volume.get("validated") is not True: raise RuntimeError("OCC-to-STL volume meshing failed the shared mesh contract")
    elif route=="manual_stl":
        surface_file=inputs/"rectangular_c_bend_manual.stl"
        with _implementation_stage(events_directory,implementation_id,"source_stl_generation","cpp" if geometry_executable is not None else "python","OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_routes.generate_manual_surface"):
            if geometry_executable is None:
                geometry_report=generate_manual_surface(surface_file)
            else:
                _run([str(geometry_executable),"rectangular-c-bend-diffuser","--config",str(CONTRACT_PATH),"--output",str(surface_file)],"Native C++ Manual STL generation",ROOT)
                sidecar=surface_file.with_suffix(".geometry.json")
                region_manifest=inputs/"region_manifest.json"
                if not surface_file.is_file() or not sidecar.is_file() or not region_manifest.is_file():
                    raise RuntimeError("Native C++ C-bend producer did not create STL and region manifests")
                geometry_report=json.loads(sidecar.read_text(encoding="utf-8"))
                regions=json.loads(region_manifest.read_text(encoding="utf-8"))
                if geometry_report.get("surface",{}).get("watertight") is not True:
                    raise RuntimeError("Native C++ C-bend producer did not validate a watertight shell")
                if set(regions.get("regions",{}))!={"wall","inflow","outflow"}:
                    raise RuntimeError("Native C++ C-bend producer omitted named boundary regions")
        if native_cpp_volume_mesh:
            native_volume_report,native_volume_summary=run_native_cpp_stl_volume_mesh(
                geometry_executable,surface_file,inputs/"region_manifest.json",mesh,
                executable,mesh_size,events_directory=events_directory,
                implementation_id=implementation_id,working_directory=root,
                timeout_seconds=600.0,
            )
            native_volume_summary["triangle_elements"]=native_volume_report[
                "mesh_metrics"
            ]["tri_3_geometry"]["count"]
        else:
            with _implementation_stage(events_directory,implementation_id,"volume_mesh_generation","python","grid.stl_to_gmsh.generate_volume_mesh"):
                volume=generate_volume_mesh(surface_file,mesh,executable,mesh_size,mesh_size,region_surface_topology="reparametrize",gmsh_timeout_seconds=600)
            if volume.get("validated") is not True: raise RuntimeError("Manual STL volume meshing failed the shared mesh contract")
    elif route=="generic_planar_cut":
        # A peer route: create its own blind-input source shell and never
        # consume the Manual STL route's generated files.
        source_surface=inputs/"generic_planar_cut_source.stl"
        with _implementation_stage(events_directory,implementation_id,"source_stl_generation","cpp" if geometry_executable is not None else "python","OneFLOW_Geometry_CLI" if geometry_executable is not None else "run_routes.generate_manual_surface"):
            if geometry_executable is None:
                geometry_report=generate_manual_surface(source_surface)
            else:
                _run([str(geometry_executable),"rectangular-c-bend-diffuser","--config",str(CONTRACT_PATH),"--output",str(source_surface)],"Native C++ Generic Planar Cut source generation",ROOT)
                sidecar=source_surface.with_suffix(".geometry.json")
                if not source_surface.is_file() or not sidecar.is_file():
                    raise RuntimeError("Native C++ Generic Planar Cut source STL or manifest is missing")
                geometry_report=json.loads(sidecar.read_text(encoding="utf-8"))
        cut_dir=inputs/"generic_planar_cut"
        if cut_dir.exists(): shutil.rmtree(cut_dir)
        from cut_planes import build_c_bend_cut_planes
        cutting_planes=build_c_bend_cut_planes(geometry_report["parameters"])
        with _implementation_stage(events_directory,implementation_id,"surface_cut","python","run_routes._cut_manual_surface"):
            _cut_manual_surface(source_surface,cut_dir,cutting_planes)
        with _implementation_stage(events_directory,implementation_id,"surface_validation","python","run_routes._validate_cut_surface"):
            cut_report=_validate_cut_surface(cut_dir)
        surface_file=cut_dir/"closed_surface.stl"
        # Use the same standard STL-to-volume pipeline as Manual STL.
        # A cut route must not impose its own tetrahedralization algorithm.
        with _implementation_stage(events_directory,implementation_id,"volume_mesh_generation","python","grid.stl_to_gmsh.generate_volume_mesh"):
            volume=generate_volume_mesh(
                surface_file,mesh,executable,mesh_size,mesh_size,
                region_surface_topology="reparametrize",
                gmsh_timeout_seconds=600,
            )
        if volume.get("validated") is not True: raise RuntimeError("Generic Planar Cut volume meshing failed the shared mesh contract")

    if native_cpp_volume_mesh:
        summary=native_volume_summary
    else:
        with _implementation_stage(events_directory,implementation_id,"mesh_validation","python","run_routes._validate_mesh"):
            summary=_validate_mesh(mesh)
    report={
        "schema":"oneflow.rectangular-c-bend.route-validation","version":1,"route":route,
        "geometry_file":str(geometry_file) if geometry_file else None,
        "surface_file":str(surface_file) if surface_file else None,
        "surface_export":surface_export,"geometry_metrics":geometry_report.get("surface") if geometry_report else None,
        "geometry_source":"blind-input generic planar-cut route" if route=="generic_planar_cut" else route,
        "source_surface_file":str(source_surface) if source_surface else None,
        "cut_report":cut_report,"cutting_planes":cutting_planes,
        "gmsh_volume_options":None,
        "mesh_file":str(mesh),"mesh_summary":summary,
        "surface_remeshing":{
            "applies":route!="occ_native",
            "method":"Gmsh Coherence Mesh + CreateTopology + CreateGeometry (shared region-aware STL remesher)" if route!="occ_native" else "OCC native surface discretization",
            "target_mesh_size":mesh_size if route!="occ_native" else None,
            "region_surface_topology":"reparametrize" if route!="occ_native" else "native",
        },
        "gmsh_diagnostics":gmsh_report,"validated":True,
        "native_volume_mesh_report":native_volume_report,
    }
    route_report.write_text(json.dumps(report,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(f"PASS: rectangular C-bend {route} mesh validated: {mesh}",flush=True)
    return mesh
