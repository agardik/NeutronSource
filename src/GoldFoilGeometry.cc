#include "GoldFoilGeometry.hh"

#include "G4Box.hh"
#include "G4Exception.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4Sphere.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Tubs.hh"
#include "G4VisAttributes.hh"

#include <algorithm>
#include <cmath>

G4VPhysicalVolume* GoldFoilGeometry::Construct(
    const HardCodedGeometryConfig& config)
{
    const auto& gf = config.goldFoil;

    // ---------------------------------------------------------------------
    // Sanity checks
    // ---------------------------------------------------------------------
    if (!config.worldMaterial)
    {
        G4Exception("GoldFoilGeometry::Construct", "GFGeom001",
                    FatalException, "The world material was not provided.");
        return nullptr;
    }
    if (!gf.material)
    {
        G4Exception("GoldFoilGeometry::Construct", "GFGeom002",
                    FatalException, "The gold foil material was not provided.");
        return nullptr;
    }
    if (gf.radius <= 0.0 || gf.thickness <= 0.0)
    {
        G4Exception("GoldFoilGeometry::Construct", "GFGeom003",
                    FatalException, "Foil radius and thickness must be > 0.");
        return nullptr;
    }
    if (gf.shellThickness <= 0.0)
    {
        G4Exception("GoldFoilGeometry::Construct", "GFGeom004",
                    FatalException, "Shell thickness must be > 0.");
        return nullptr;
    }

    // The shell must fully enclose the foil.
    const G4double foilHalfDiagonal =
        std::hypot(gf.radius, 0.5 * gf.thickness);
    if (gf.shellRadius <= foilHalfDiagonal)
    {
        G4ExceptionDescription d;
        d << "Shell inner radius (" << gf.shellRadius / mm
          << " mm) must be larger than the foil half-diagonal ("
          << foilHalfDiagonal / mm << " mm).";
        G4Exception("GoldFoilGeometry::Construct", "GFGeom005",
                    FatalException, d);
        return nullptr;
    }

    // The world must enclose the shell.
    const G4double shellOuter = gf.shellRadius + gf.shellThickness;
    const G4double worldHalfMin =
        0.5 * std::min({config.worldSizeX, config.worldSizeY,
                        config.worldSizeZ});
    if (worldHalfMin <= shellOuter)
    {
        G4ExceptionDescription d;
        d << "World (half-size " << worldHalfMin / mm
          << " mm) is not larger than the shell outer radius ("
          << shellOuter / mm << " mm).";
        G4Exception("GoldFoilGeometry::Construct", "GFGeom006",
                    FatalException, d);
        return nullptr;
    }

    // ---------------------------------------------------------------------
    // World
    // ---------------------------------------------------------------------
    auto* solidWorld = new G4Box("World", 0.5 * config.worldSizeX,
                                 0.5 * config.worldSizeY,
                                 0.5 * config.worldSizeZ);
    auto* logicWorld =
        new G4LogicalVolume(solidWorld, config.worldMaterial, "World");
    auto* physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld,
                                        "World", nullptr, false, 0);
    logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

    // ---------------------------------------------------------------------
    // Gold foil: disk, axis along Z, centred at the origin.
    // ---------------------------------------------------------------------
    auto* solidFoil = new G4Tubs("GoldFoil", 0.0, gf.radius,
                                 0.5 * gf.thickness, 0.0, twopi);
    auto* logicFoil = new G4LogicalVolume(solidFoil, gf.material,
                                          "LV_GoldFoil");
    new G4PVPlacement(nullptr, G4ThreeVector(), logicFoil, "PV_LV_GoldFoil",
                      logicWorld, false, 0, true);
    logicFoil->SetVisAttributes(new G4VisAttributes(G4Color(1.0, 0.84, 0.0)));

    // ---------------------------------------------------------------------
    // 4pi gamma-scoring shell (same material as the world, so it does not
    // perturb the transport; it only marks a surface for the scorer).
    // ---------------------------------------------------------------------
    auto* solidShell = new G4Sphere("GammaShell", gf.shellRadius, shellOuter,
                                    0.0, twopi, 0.0, pi);
    auto* logicShell = new G4LogicalVolume(solidShell, config.worldMaterial,
                                           "LV_GammaShell");
    new G4PVPlacement(nullptr, G4ThreeVector(), logicShell,
                      "PV_LV_GammaShell", logicWorld, false, 0, true);
    auto* shellVis = new G4VisAttributes(G4Color(0.0, 0.6, 1.0, 0.15));
    shellVis->SetForceSolid(true);
    logicShell->SetVisAttributes(shellVis);

    return physWorld;
}
