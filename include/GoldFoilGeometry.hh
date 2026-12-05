#ifndef GoldFoilGeometry_h
#define GoldFoilGeometry_h 1

#include "HardCodedGeometry.hh"

// Thin gold foil (disk, axis along Z) at the origin, surrounded by a thin
// spherical shell ("LV_GammaShell") that acts as an ideal 4pi gamma scorer.
// All dimensions come from HardCodedGeometryConfig::goldFoil.
class GoldFoilGeometry final : public HardCodedGeometry
{
public:
    G4VPhysicalVolume* Construct(
        const HardCodedGeometryConfig& config) override;
};

#endif
