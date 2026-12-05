#ifndef HardCodedGeometry_h
#define HardCodedGeometry_h 1

#include "G4Material.hh"
#include "globals.hh"
#include "G4VPhysicalVolume.hh"
#include "G4SystemOfUnits.hh"

#include <vector>

// One entry for each absorber slab. The vector is indexed from zero,
// unlike the original DetectorConstruction arrays, which were 1-indexed.
struct AbsorberLayerConfig
{
    G4double thickness = 0.0;
    G4Material* material = nullptr;
};

struct GoldFoilConfig
{
    G4Material* material = nullptr;
    G4double radius         = 6.35 * mm;
    G4double thickness      = 0.1 * mm;
    G4double shellRadius    = 50.0 * mm;   // inner radius of 4pi scoring shell
    G4double shellThickness = 1.0 * mm;
};

// All information a hard-coded geometry needs is passed explicitly.
// This keeps geometry builders independent of DetectorConstruction's members.
struct HardCodedGeometryConfig
{
    G4Material* worldMaterial = nullptr;
    G4Material* siliconMaterial = nullptr;
    G4Material* aluminiumMaterial = nullptr;
    G4Material* gasMaterial = nullptr;

    G4double worldSizeX = 1.0;
    G4double worldSizeY = 1.0;
    G4double worldSizeZ = 1.0;

    G4double absorberSizeX = 0.0;
    G4double absorberSizeY = 0.0;
    G4double absorberSizeZ = 0.0;

    G4bool createSiliconSlabs = false;
    std::vector<AbsorberLayerConfig> absorberLayers;
    GoldFoilConfig goldFoil;
};

// Base interface for every geometry built directly in C++.
class HardCodedGeometry
{
public:
    virtual ~HardCodedGeometry() = default;

    // Must return the top-level physical volume (normally the world).
    virtual G4VPhysicalVolume* Construct(
        const HardCodedGeometryConfig& config) = 0;
};

#endif
