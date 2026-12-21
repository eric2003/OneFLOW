#pragma once

#include <string>

namespace ONEFLOW {

// Return the lowercase hexadecimal SHA-256 digest of an in-memory byte string.
std::string ComputeSha256(const std::string& bytes);

} // namespace ONEFLOW
