#include "NeutronMonitorGeometry.hh"

#include "G4Box.hh"
#include "G4Exception.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"

#include <cstddef>
#include <vector>

// The original neutron-monitor geometry has a few fixed inter-layer gaps.
// Keeping these here makes them properties of this geometry, rather than of
// DetectorConstruction. A different geometry can define completely different
// spacing rules.
G4double NeutronMonitorGeometry::GapBeforeLayer(G4int layerIndex)
{
    switch (layerIndex)
    {
        case 2: return 1.0 * mm;
        case 4: return (1.7 / 3.0) * mm;
        case 5: return 0.1 * mm;
        case 6: return 1.0 * mm;
        default: return 0.0;
    }
}

G4VPhysicalVolume* NeutronMonitorGeometry::Construct(
    const HardCodedGeometryConfig& config)
{
    if (!config.worldMaterial)
    {
        G4Exception("NeutronMonitorGeometry::Construct", "NMGeom001",
                    FatalException, "The world material was not provided.");
        return nullptr;
    }

    if (config.absorberLayers.empty())
    {
        G4Exception("NeutronMonitorGeometry::Construct", "NMGeom002",
                    FatalException, "No absorber layers were provided.");
        return nullptr;
    }

    for (std::size_t i = 0; i < config.absorberLayers.size(); ++i)
    {
        if (!config.absorberLayers[i].material)
        {
            G4ExceptionDescription description;
            description << "No material was provided for absorber layer "
                        << (i + 1) << ".";
            G4Exception("NeutronMonitorGeometry::Construct", "NMGeom003",
                        FatalException, description);
            return nullptr;
        }
        if (config.absorberLayers[i].thickness <= 0.0)
        {
            G4ExceptionDescription description;
            description << "Invalid thickness for absorber layer " << (i + 1)
                        << ": " << config.absorberLayers[i].thickness;
            G4Exception("NeutronMonitorGeometry::Construct", "NMGeom004",
                        FatalException, description);
            return nullptr;
        }
    }

    if (!config.aluminiumMaterial || !config.gasMaterial)
    {
        G4Exception("NeutronMonitorGeometry::Construct", "NMGeom005",
                    FatalException,
                    "The aluminium and gas materials must be provided.");
        return nullptr;
    }

    const G4int numberOfLayers =
        static_cast<G4int>(config.absorberLayers.size());

    // ---------------------------------------------------------------------
    // World
    // ---------------------------------------------------------------------
    auto* solidWorld = new G4Box("World", 0.5 * config.worldSizeX,
                                 0.5 * config.worldSizeY,
                                 0.5 * config.worldSizeZ);
    auto* logicWorld = new G4LogicalVolume(solidWorld, config.worldMaterial,
                                          "World");
    auto* physWorld = new G4PVPlacement(nullptr, G4ThreeVector(), logicWorld,
                                        "World", nullptr, false, 0);
    logicWorld->SetVisAttributes(G4VisAttributes::GetInvisible());

    // ---------------------------------------------------------------------
    // Optional silicon dose-monitoring slabs around the world.
    // ---------------------------------------------------------------------
    if (config.createSiliconSlabs)
    {
        if (!config.siliconMaterial)
        {
            G4Exception("NeutronMonitorGeometry::Construct", "NMGeom006",
                        FatalException,
                        "Silicon slabs were requested, but no silicon material was provided.");
            return nullptr;
        }

        const G4double slabHalfThickness = 2.0 * mm;
        const G4double halfWorldY = 0.5 * config.worldSizeY * 0.99;
        const G4double halfWorldZ = 0.5 * config.worldSizeZ * 0.99;
        const G4double offset = 0.5 * config.worldSizeX * 0.99 + 1.6 * mm;

        // The dimensions and positions below intentionally retain the axis
        // conventions of the original DetectorConstruction implementation.
        auto placeSiliconSlab = [&](const G4String& solidName,
                                    const G4String& logicalName,
                                    const G4String& physicalName,
                                    const G4ThreeVector& halfLengths,
                                    const G4ThreeVector& position)
        {
            auto* solid = new G4Box(solidName, halfLengths.x(),
                                    halfLengths.y(), halfLengths.z());
            auto* logical = new G4LogicalVolume(
                solid, config.siliconMaterial, logicalName);
            new G4PVPlacement(nullptr, position, logical, physicalName,
                              logicWorld, false, 0);
        };

        // Slab on the -X side.
        placeSiliconSlab("SolidSiBox_1", "logsiSlab_AlongX",
                         "physiSlab_AlongX",
                         {slabHalfThickness, halfWorldY, halfWorldZ},
                         {-offset, 0.0, 0.0});

        // Slabs on the +/-Z sides.
        placeSiliconSlab("SolidSiBox_2_1", "logsiSlab_AlongZ_1",
                         "physiSlab_AlongZ_1",
                         {halfWorldZ, halfWorldY, slabHalfThickness},
                         {0.0, 0.0, -offset});
        placeSiliconSlab("SolidSiBox_2_2", "logsiSlab_AlongZ_2",
                         "physiSlab_AlongZ_2",
                         {halfWorldZ, halfWorldY, slabHalfThickness},
                         {0.0, 0.0, offset});

        // Slabs on the +/-Y sides.
        placeSiliconSlab("SolidSiBox_3_1", "logsiSlab_AlongY_1",
                         "physiSlab_AlongY_1",
                         {halfWorldZ, slabHalfThickness, halfWorldY},
                         {0.0, -offset, 0.0});
        placeSiliconSlab("SolidSiBox_3_2", "logsiSlab_AlongY_2",
                         "physiSlab_AlongY_2",
                         {halfWorldZ, slabHalfThickness, halfWorldY},
                         {0.0, offset, 0.0});
    }

    // ---------------------------------------------------------------------
    // Absorber / detector layers.
    // ---------------------------------------------------------------------
    // xFront is zero-indexed here. The original implementation used arrays
    // indexed from 1 and initialized fXfront[0] to -absorberSizeX/2.
    std::vector<G4double> xFront(numberOfLayers + 1, 0.0);
    xFront[0] = -0.5 * config.absorberSizeX;

    for (G4int layer = 1; layer <= numberOfLayers; ++layer)
    {
        if (layer == 1)
        {
            xFront[layer] = xFront[layer - 1];
        }
        else
        {
            const G4double previousThickness =
                config.absorberLayers[layer - 2].thickness;
            xFront[layer] = xFront[layer - 1] + previousThickness
                            + GapBeforeLayer(layer);
        }

        const auto& layerConfig = config.absorberLayers[layer - 1];
        const G4String materialName = layerConfig.material->GetName();

        auto* solidAbsorber = new G4Box(
            materialName, 0.5 * layerConfig.thickness,
            0.5 * config.absorberSizeY, 0.5 * config.absorberSizeZ);
        auto* logicAbsorber = new G4LogicalVolume(
            solidAbsorber, layerConfig.material, materialName);

        if (materialName == "B4C_enriched")
        {
            logicAbsorber->SetUserLimits(new G4UserLimits(0.001 * um));
        }

        const G4double xCenter =
            xFront[layer] + 0.5 * layerConfig.thickness;
        new G4PVPlacement(nullptr, G4ThreeVector(xCenter, 0.0, 0.0),
                          logicAbsorber, materialName, logicWorld, false,
                          layer);

        if (materialName == "AlMg3")
        {
            logicAbsorber->SetVisAttributes(
                new G4VisAttributes(G4Color(0.5, 0.5, 0.5)));
        }
        else if (materialName == "B4C_enriched")
        {
            logicAbsorber->SetVisAttributes(
                new G4VisAttributes(G4Color(0.0, 0.0, 0.0, 0.4)));
        }
        else if (materialName == "SSteel")
        {
            logicAbsorber->SetVisAttributes(
                new G4VisAttributes(G4Color(0.5, 0.5, 0.6)));
        }
    }

    // ---------------------------------------------------------------------
    // Aluminium frame around the monitor.
    // ---------------------------------------------------------------------
    const G4double alBoxHalfX = 1.0 * mm;
    const G4double alBoxHalfY = 0.5 * config.absorberSizeY;
    const G4double alBoxHalfZ =
        0.5 * (xFront[numberOfLayers]
               + config.absorberLayers[numberOfLayers - 1].thickness);

    auto* solidAlBoxZ = new G4Box("SolidAlBox_1", alBoxHalfZ,
                                  alBoxHalfY, alBoxHalfX);
    auto* logicAlBoxZ1 = new G4LogicalVolume(
        solidAlBoxZ, config.aluminiumMaterial, "logalSlab_AlongZ_1");
    new G4PVPlacement(nullptr,
                      {alBoxHalfZ, 0.0,
                       config.absorberSizeZ / 2.0 + alBoxHalfX},
                      logicAlBoxZ1, "phyalSlab_AlongZ_1", logicWorld,
                      false, 0);

    auto* logicAlBoxZ2 = new G4LogicalVolume(
        solidAlBoxZ, config.aluminiumMaterial, "logalSlab_AlongZ_2");
    new G4PVPlacement(nullptr,
                      {alBoxHalfZ, 0.0,
                       -(config.absorberSizeZ / 2.0 + alBoxHalfX)},
                      logicAlBoxZ2, "phyalSlab_AlongZ_2", logicWorld,
                      false, 0);

    auto* solidAlBoxY = new G4Box("SolidAlBox_2", alBoxHalfZ,
                                  alBoxHalfX, 0.5 * config.absorberSizeZ);
    auto* logicAlBoxY1 = new G4LogicalVolume(
        solidAlBoxY, config.aluminiumMaterial, "logalSlab_AlongY_1");
    new G4PVPlacement(nullptr,
                      {alBoxHalfZ,
                       config.absorberSizeY / 2.0 + alBoxHalfX, 0.0},
                      logicAlBoxY1, "phyalSlab_AlongY_1", logicWorld,
                      false, 0);

    auto* logicAlBoxY2 = new G4LogicalVolume(
        solidAlBoxY, config.aluminiumMaterial, "logalSlab_AlongY_2");
    new G4PVPlacement(nullptr,
                      {alBoxHalfZ,
                       -(config.absorberSizeY / 2.0 + alBoxHalfX), 0.0},
                      logicAlBoxY2, "phyalSlab_AlongY_2", logicWorld,
                      false, 0);

    // ---------------------------------------------------------------------
    // He/CO2 gas volumes between the relevant absorber layers.
    // ---------------------------------------------------------------------
    for (G4int layer = 1; layer <= numberOfLayers - 1; ++layer)
    {
        // This exclusion is part of the original monitor layout.
        if (layer == 2)
        {
            continue;
        }

        const G4double gasHalfX = 0.5 * (
            xFront[layer + 1]
            - (xFront[layer]
               + config.absorberLayers[layer - 1].thickness));
        const G4double gasCenterX =
            xFront[layer]
            + config.absorberLayers[layer - 1].thickness + gasHalfX;

        if (gasHalfX <= 0.0)
        {
            G4ExceptionDescription description;
            description << "Calculated non-positive gas half-width for gap "
                        << layer << ": " << gasHalfX;
            G4Exception("NeutronMonitorGeometry::Construct", "NMGeom007",
                        FatalException, description);
            return nullptr;
        }

        auto* solidGas = new G4Box(
            "SolidgasBox", gasHalfX,
            0.5 * config.absorberSizeY, 0.5 * config.absorberSizeZ);
        auto* logicGas = new G4LogicalVolume(
            solidGas, config.gasMaterial,
            "loggasBox");
        logicGas->SetUserLimits(new G4UserLimits(0.01 * mm));

        new G4PVPlacement(nullptr, {gasCenterX, 0.0, 0.0}, logicGas,
                          "phygasBox", logicWorld,
                          false, layer, true);
        logicGas->SetVisAttributes(
            new G4VisAttributes(G4Color(0.0, 1.0, 0.0)));
    }

    return physWorld;
}
