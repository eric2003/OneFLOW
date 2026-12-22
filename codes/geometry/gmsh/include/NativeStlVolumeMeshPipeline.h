#pragma once

#include "NativeVolumeMeshPipeline.h"

#include <map>

#include <string>

namespace ONEFLOW {

struct NativeStlVolumeMeshOptions
{
    std::string stlFile;
    std::string regionManifestFile;
    double meshSizeMin{0.06};
    double meshSizeMax{0.06};
    double surfaceAngleDegrees{40.0};
    double curveAngleDegrees{180.0};
    double topologyTolerance{1.0e-9};
    // Promote named inflow/outflow subregions to individual Physical Surfaces.
    // Disabled by default to preserve the OECD/NEA physical-group contract.
    bool preservePortSubregions{false};
    // Map classified surface entities to semantic regions by triangle
    // provenance instead of axis-aligned port bounding boxes.
    bool useTriangleProvenance{false};
    // Optional application-region to CFD-boundary aliases (e.g. supply -> inflow).
    std::map<std::string, std::string> cfdBoundaryNameMapping;
    NativeVolumeMeshOptions volumeMesh;
};

// Reconstructs a classified whole-shell STL geometry using the same
// CreateTopology/ClassifySurfaces/CreateGeometry sequence as the Python
// classify_reparametrize reference, then delegates meshing and MSH validation
// to the existing native volume-mesh pipeline.
NativeVolumeMeshResult GenerateAndValidateNativeStlVolumeMesh(
    const NativeStlVolumeMeshOptions& options);

} // namespace ONEFLOW
