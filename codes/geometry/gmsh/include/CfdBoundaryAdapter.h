#pragma once

#include <map>
#include <string>

namespace ONEFLOW {

// Maps application-specific manifest region names to the three CFD boundary
// semantics understood by the native STL volume-mesh pipeline. Unlisted names
// are preserved, so the default adapter is backward compatible.
class CfdBoundaryAdapter
{
public:
    explicit CfdBoundaryAdapter(
        std::map<std::string, std::string> applicationToCfd = {});

    std::string ToCfdBoundary(const std::string& applicationRegion) const;

private:
    std::map<std::string, std::string> applicationToCfd_;
};

} // namespace ONEFLOW
