#ifndef HardCodedGeometryFactory_h
#define HardCodedGeometryFactory_h 1

#include "G4String.hh"
#include "HardCodedGeometry.hh"

#include <memory>

// Create a C++ geometry implementation by its registered name.
std::unique_ptr<HardCodedGeometry> CreateHardCodedGeometry(
    const G4String& geometryName);

#endif
