#include "CfdBoundaryAdapter.h"

#include <stdexcept>
#include <utility>

namespace ONEFLOW {

CfdBoundaryAdapter::CfdBoundaryAdapter(
    std::map<std::string, std::string> applicationToCfd)
    : applicationToCfd_(std::move(applicationToCfd))
{
    for (const auto& [application, cfd] : applicationToCfd_) {
        if (application.empty())
            throw std::invalid_argument("CFD boundary mapping contains an empty application region");
        if (cfd != "wall" && cfd != "inflow" && cfd != "outflow")
            throw std::invalid_argument(
                "CFD boundary mapping target must be wall, inflow, or outflow: " + cfd);
    }
}

std::string CfdBoundaryAdapter::ToCfdBoundary(
    const std::string& applicationRegion) const
{
    const auto mapping = applicationToCfd_.find(applicationRegion);
    return mapping == applicationToCfd_.end() ? applicationRegion : mapping->second;
}

} // namespace ONEFLOW
