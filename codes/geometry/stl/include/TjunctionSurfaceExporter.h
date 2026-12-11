#pragma once

#include <string>

namespace ONEFLOW {

// Read a version-1 oneflow.tjunction-surface-export-request JSON document,
// write all Binary STL region artifacts and the version-1 manifest, then
// write the oneflow.tjunction-surface-export-result JSON document.
void ExportTjunctionSurfaceRequest(
    const std::string& requestFile,
    const std::string& resultFile);

} // namespace ONEFLOW
