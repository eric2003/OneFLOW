/*---------------------------------------------------------------------------*\\
    OneFLOW - LargeScale Multiphysics Scientific Simulation Environment
    Copyright (C) 2017-2026 He Xin and the OneFLOW contributors.
-------------------------------------------------------------------------------
License
    This file is part of OneFLOW.

    OneFLOW is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OneFLOW is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OneFLOW.  If not, see <http://www.gnu.org/licenses/>.

\\*---------------------------------------------------------------------------*/

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <map>
#include <stdexcept>
#include <vector>

namespace ONEFLOW {

// Deterministic, tolerance-based point welding for STL surface algorithms.
// Matching is against stored representatives (not transitive clustering).
// The earliest matching representative wins, preserving stable vertex IDs.
class StlVertexWelder
{
public:
    using Point = std::array<double, 3>;

    explicit StlVertexWelder(double tolerance)
        : tolerance_(tolerance),
          toleranceSquared_(static_cast<long double>(tolerance) * tolerance)
    {
        if (!std::isfinite(tolerance_) || tolerance_ <= 0.0 ||
            !std::isfinite(toleranceSquared_) || toleranceSquared_ <= 0.0L)
            throw std::invalid_argument(
                "STL vertex-welding tolerance must be positive and finite");
    }

    std::size_t Insert(const Point& point)
    {
        for (double value : point)
            if (!std::isfinite(value))
                throw std::invalid_argument(
                    "STL vertex welding received a non-finite coordinate");

        const Cell cell = MakeCell(point);
        std::size_t match = points_.size();
        for (long long dx = -1; dx <= 1; ++dx)
        for (long long dy = -1; dy <= 1; ++dy)
        for (long long dz = -1; dz <= 1; ++dz)
        {
            const Cell neighbor{cell[0] + dx, cell[1] + dy, cell[2] + dz};
            const auto found = buckets_.find(neighbor);
            if (found == buckets_.end()) continue;
            for (std::size_t candidate : found->second)
            {
                const Point& other = points_[candidate];
                const long double x = static_cast<long double>(point[0]) - other[0];
                const long double y = static_cast<long double>(point[1]) - other[1];
                const long double z = static_cast<long double>(point[2]) - other[2];
                if (x*x + y*y + z*z < toleranceSquared_)
                    match = std::min(match, candidate);
            }
        }

        if (match == points_.size())
        {
            match = points_.size();
            points_.push_back(point);
            buckets_[cell].push_back(match);
        }
        return match;
    }

    const std::vector<Point>& Points() const noexcept { return points_; }
    std::size_t Size() const noexcept { return points_.size(); }

private:
    using Cell = std::array<long long, 3>;

    Cell MakeCell(const Point& point) const
    {
        Cell cell{};
        for (std::size_t axis = 0; axis < 3; ++axis)
        {
            const long double scaled = std::floor(
                static_cast<long double>(point[axis]) /
                static_cast<long double>(tolerance_));
            // Leave headroom for the neighboring-cell search.
            if (!std::isfinite(scaled) || scaled < -9.0e18L || scaled > 9.0e18L)
                throw std::invalid_argument(
                    "STL coordinate is outside the vertex-welding range");
            cell[axis] = static_cast<long long>(scaled);
        }
        return cell;
    }

    double tolerance_;
    long double toleranceSquared_;
    std::map<Cell, std::vector<std::size_t>> buckets_;
    std::vector<Point> points_;
};

} // namespace ONEFLOW
