#pragma once

#include <string>

int RunRectangularDiffuserCommand(int argc, char** argv);
int RunRectangularDiffuserOccGeoCommand(int argc, char** argv);
void ValidateRectangularDiffuserConfiguration(const std::string& configPath, double meshSize);
