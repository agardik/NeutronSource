//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software  is  copyright of the Copyright Holders  of *
// * the Geant4 Collaboration.  It is provided  under  the terms  and *
// * conditions of the Geant4 Software License,  included in the file *
// * LICENSE and available at  http://cern.ch/geant4/license .  These *
// * include a list of copyright holders.                             *
// *                                                                  *
// * Neither the authors of this software system, nor their employing *
// * institutes,nor the agencies providing financial support for this *
// * work  make  any representation or  warranty, express or implied, *
// * regarding  this  software system or assume any liability for its *
// * use.  Please see the license in the file  LICENSE  and URL above *
// * for the full disclaimer and the limitation of liability.         *
// *                                                                  *
// * This  code  implementation is the result of  the  scientific and *
// * technical work of the GEANT4 collaboration.                      *
// * By using,  copying,  modifying or  distributing the software (or *
// * any work based  on the software)  you  agree  to acknowledge its *
// * use  in  resulting  scientific  publications,  and indicate your *
// * acceptance of all terms of the Geant4 Software license.          *
// ********************************************************************
//
/// \file DetectorConstruction.cc
/// \brief Implementation of the DetectorConstruction class
//
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "DetectorConstruction.hh"
#include "HardCodedGeometryFactory.hh"

#include "DetectorMessenger.hh"

#include "G4Box.hh"
#include "G4GeometryManager.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RunManager.hh"
#include "G4SolidStore.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4UnitsTable.hh"
#include "G4VisAttributes.hh"
#include "G4UserLimits.hh"
#include "G4GDMLParser.hh"
#include "SensitiveDetector.hh"
#include "G4SDManager.hh"

#include "GoldFoilMessenger.hh"
#include "GammaShellSD.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

DetectorConstruction::DetectorConstruction() {
  fNbOfAbsor = 1;
  fAbsorThickness[0] = 0 * mm; // dummy, for initialization
  fAbsorThickness[1] = 1 * mm;
  fAbsorSizeYZ = 1 * mm;
  fAbsorSizeY = 1 * mm;
  fAbsorSizeZ = 1 * mm;

  fAbsorRadius = 15 * mm;
  fAbsorLength = 60 * mm;
  fContainThickness = 2.4 * mm;
  G4double maxStep = 1 * mm;
  myStepLimit = new G4UserLimits(maxStep);
  DefineMaterials();
  SetAbsorMaterial("BeO");
  SetContainMaterial("Stainless-Steel");
  fReadFile = "test.gdml";
  fWriteFile = "wtest.gdml";
  fStepFile = "mbb";
  fWritingChoice = 1;
  fDetectorMessenger = new DetectorMessenger(this);

  // Gold foil geometry: default material and its messenger.
  // The messenger must be created after DetectorMessenger, which defines
  // the /testhadr/det/ directory.
  fGoldFoil.material = G4NistManager::Instance()->FindOrBuildMaterial("G4_Au");
  fGoldFoilMessenger = new GoldFoilMessenger(this);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

DetectorConstruction::~DetectorConstruction() {
  delete fGoldFoilMessenger;
  delete fDetectorMessenger;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume *DetectorConstruction::Construct() {
    if (fWritingChoice == 0) {
    // **** LOOK HERE*** FOR READING GDML FILES
    //

    // ACTIVATING OVERLAP CHECK when read volumes are placed.
    // Can take long time in case of complex geometries
    //
    fParser.SetOverlapCheck(true);

    fParser.Read(fReadFile);

    // Optional step limits. Looked up in the volume store with
    // verbose=false, because fParser.GetVolume() is fatal if a volume is
    // missing (e.g. in the gold foil GDML, which has neither of these).
    G4LogicalVolumeStore *lvStoreGDML = G4LogicalVolumeStore::GetInstance();
    if (G4LogicalVolume *LVgas = lvStoreGDML->GetVolume("LV_GasVol_Box", false)) {
      // Set small step limit for gas volume
      LVgas->SetUserLimits(new G4UserLimits(0.1*mm));
    }
    if (G4LogicalVolume *LVB4C = lvStoreGDML->GetVolume("LV_B4C", false)) {
      // Set small step limit for B4C volume
      LVB4C->SetUserLimits(new G4UserLimits(1*um));
    }

    // READING GDML FILES OPTION: 2nd Boolean argument "Validate".
    // Flag to "false" disables check with the Schema when reading GDML file.
    // See the GDML Documentation for more information.
    //
    // fParser.Read(fReadFile,false);

    // Prints the material information
    //
    G4cout << *(G4Material::GetMaterialTable()) << G4endl;

    // DEBUG: List ALL volumes with their materials
    G4LogicalVolumeStore* store = G4LogicalVolumeStore::GetInstance();

    G4cout << "=== ALL VOLUMES ===" << G4endl;

    for (auto lv : *store) {
        G4Material* material = lv->GetMaterial();

        G4cout << "  Volume: " << lv->GetName();

        if (material) {
            G4cout << "  |  Material: " << material->GetName();
        } else {
            G4cout << "  |  Material: NONE";
        }

        G4cout << G4endl;
    }
    //######################################################################//

    // Giving World Physical Volume from GDML Parser
    //
    fPWorld = fParser.GetWorldVolume();
    return fPWorld;
  } else {
    // **** LOOK HERE*** FOR CONSTRUCTING GEOMETRY WITH C++ CODE
    //
    return ConstructVolumes();
  }
}

void DetectorConstruction::ConstructSDandField()
{
    G4LogicalVolumeStore* lvStore = G4LogicalVolumeStore::GetInstance();
 
    // Helper lambda to avoid repeating the registration boilerplate
    auto registerSD = [&](const G4String& lvName,
                          const G4String& sdName,
                          const G4String& collectionName,
                          G4bool excludeNeutrons)
    {
        G4LogicalVolume* lv = lvStore->GetVolume(lvName, false);
 
        if (lv)
        {
            auto* sd = new SensitiveDetector(sdName, collectionName, excludeNeutrons);
            G4SDManager::GetSDMpointer()->AddNewDetector(sd);
            lv->SetSensitiveDetector(sd);
            G4cout << "[SD] " << sdName << " registered on: " << lvName << G4endl;
        }
        else
        {
            G4cerr << "[SD] WARNING: " << lvName << " not found in LVStore. "
                   << "SD not registered. Check your GDML volume name." << G4endl;
        }
    };
 
    // ------------------------------------------------------------------
    // GAS VOLUME
    // excludeNeutrons=true mirrors NeutronFlag=1 in old ProcessVolume()
    // Collection name must match EventAction: GetCollectionID("GasHitsCollection")
    // ------------------------------------------------------------------
    //registerSD("LV_GasVol_Box", "GasSD", "GasHitsCollection", true);
 
    // ------------------------------------------------------------------
    // ELECTRONICS VOLUME
    // excludeNeutrons=false — all charged particles recorded
    // Collection name must match EventAction: GetCollectionID("ElectronicsHitsCollection")
    // ------------------------------------------------------------------
    registerSD("LV_Electronics", "ElectronicsSD", "ElectronicsHitsCollection", false);
 
    // ------------------------------------------------------------------
    // SPHERE VOLUME
    // excludeNeutrons=false — all charged particles recorded
    // Collection name must match EventAction: GetCollectionID("SphereHitsCollection")
    // ------------------------------------------------------------------
    //registerSD("LV_Sphere", "SphereSD", "SphereHitsCollection", false);

    // ------------------------------------------------------------------
    // GOLD FOIL 4pi GAMMA SHELL
    // Only exists when the GoldFoil geometry is selected. Gammas crossing
    // the shell outward are written to ntuple 10 ("GammaShell").
    // ------------------------------------------------------------------
    if (G4LogicalVolume* lvShell = lvStore->GetVolume("LV_GammaShell", false))
    {
        auto* sd = new GammaShellSD("GammaShellSD");
        G4SDManager::GetSDMpointer()->AddNewDetector(sd);
        lvShell->SetSensitiveDetector(sd);
        G4cout << "[SD] GammaShellSD registered on: LV_GammaShell" << G4endl;
    }
}
 
// ===========================================================================
// IMPORTANT: The volume names above ("LV_Electronics", "LV_Sphere") are the
// LOGICAL volume names from your GDML file — NOT the physical volume names.


//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//
// SetReadFile
//
void DetectorConstruction::SetReadFile(const G4String& File)
{
  fReadFile = File;
  fWritingChoice = 0;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//
// SetWriteFile
//
void DetectorConstruction::SetWriteFile(const G4String& File)
{
  fWriteFile = File;
  fWritingChoice = 1;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//
// SetStepFile
//
void DetectorConstruction::SetStepFile(const G4String& File)
{
  fStepFile = File;
  fWritingChoice = 3;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::DefineMaterials() {
  G4int ncomponents, natoms;

  G4Element *Be = new G4Element("Beryllium", "Be", 4., 9.01 * g / mole);
  G4Element *N = new G4Element("Nitrogen", "N", 7., 14.01 * g / mole);
  G4Element *O = new G4Element("Oxygen", "O", 8., 16.00 * g / mole);
  G4Element *Cr = new G4Element("Chromium", "Cr", 24., 51.99 * g / mole);
  G4Element *Fe = new G4Element("Iron", "Fe", 26., 55.84 * g / mole);
  G4Element *Ni = new G4Element("Nickel", "Ni", 28., 58.69 * g / mole);

  G4Material *BeO = new G4Material("BeO", 3.05 * g / cm3, ncomponents = 2);
  BeO->AddElement(Be, natoms = 1);
  BeO->AddElement(O, natoms = 1);

  G4Material *inox =
      new G4Material("Stainless-Steel", 8 * g / cm3, ncomponents = 3);
  inox->AddElement(Fe, 74 * perCent);
  inox->AddElement(Cr, 18 * perCent);
  inox->AddElement(Ni, 8 * perCent);

  G4Material *Air = new G4Material("Air", 1.290 * mg / cm3, ncomponents = 2);
  Air->AddElement(N, 70. * perCent);
  Air->AddElement(O, 30. * perCent);

  fWorldMaterial = Air;
  

  /********************************************************************************/
  // Added by Altingun
  //********************************************************************************/
  G4NistManager *nistManager = G4NistManager::Instance();

  G4double A;            // atomic mass
  G4double Z;            // atomic number
  G4double d;            // density
  G4double fractionmass; // mass fraction

  // Create the AlMg3 material
  // The composition is roughly 3% Magnesium by weight
  // Average density of aluminum alloys is around 2.7 g/cm³
  A = 26.98 * g / mole;
  G4Element *Al = new G4Element("TS_Aluminium_Metal", "Al", Z = 13., A);
  // G4Element *Al = new G4Element("Aluminum", "Al", Z = 13., A);
  A = 24.305 * g / mole;
  G4Element *Mg = new G4Element("Magnesium", "Mg", Z = 12., A);

  d = 2.67 * g / cm3; // g/cm^3
  G4Material *AlMg3 = new G4Material("AlMg3", d, 2);
  AlMg3->AddElement(Al, fractionmass = 0.97); // 97% Aluminum
  AlMg3->AddElement(Mg, fractionmass = 0.03); // 3% Magnesium

  A = 54.94 * g / mole;
  G4Element *Mn = new G4Element("Manganese", "Mn", Z = 25., A);
  A = 28.09 * g / mole;
  G4Element *Si = new G4Element("Silicon", "Si", Z = 14., A);
  // A = 52.00 * g / mole;
  // G4Element *Cr = new G4Element("Chromium", "Cr", Z = 24., A);
  // A = 58.70 * g / mole;
  // G4Element *Ni = new G4Element("Nickel", "Ni", Z = 28., A);
  A = 55.84 * g / mole;
  G4Element *TS_Fe = new G4Element("TS_Iron_Metal", "Fe", Z = 26., A);

  // Aluminum as material

  // Then, build the material with a given density
  d = 2.70 * g / cm3; // Density of Aluminium in g/cm^3
  G4Material *Alu = new G4Material("Alu", d, 1); // 1 component
  Alu->AddElement(Al, 1.0); // Add the Aluminium element with mass fraction 1.0
  
  fmatAlu = Alu;
  // Stainless steel (Medical Physics, Vol 25, No 10, Oct 1998)
  d = 8.02 * g / cm3;
  G4Material *SSteel = new G4Material("SSteel", d, 5);
  SSteel->AddElement(Mn, fractionmass = 0.02);
  SSteel->AddElement(Si, fractionmass = 0.01);
  SSteel->AddElement(Cr, fractionmass = 0.19);
  SSteel->AddElement(Ni, fractionmass = 0.10);
  SSteel->AddElement(TS_Fe, fractionmass = 0.68);

  // silicon as materials

  matSilicon = nistManager->FindOrBuildMaterial("G4_Si");

  G4int iz, n; // iz=nb of protons  in an isotope;
  // n=nb of nucleons in an isotope;

  G4String name, symbol;
  G4double abundance;

  // Create new isotopes
  G4Isotope *iso_B10 =
      new G4Isotope("Boron-10", iz = 5, n = 10, A = 10.01 * g / mole);
  G4Isotope *iso_B11 =
      new G4Isotope("Boron-11", iz = 5, n = 11, A = 11.009 * g / mole);

  // Create the Boron element with specified enrichment
  G4Element *B = new G4Element("enriched Boron", symbol = "B", natoms = 2);

  // Adjust the enrichment to your needs. For 50% enriched:
  B->AddIsotope(iso_B10, 0.5);
  B->AddIsotope(iso_B11, 0.5);

  // Create the Carbon element (natural abundance)
  G4Isotope *iso_C12 =
      new G4Isotope("C12", iz = 6, n = 12, A = 12.011 * g / mole);
  G4Element *C = new G4Element("Carbon", symbol = "C", natoms = 1);
  C->AddIsotope(iso_C12, 1.0);

  // Create the B4C material
  G4Material *B4C_enriched =
      new G4Material("B4C_enriched", 2.52 * g / cm3, 2); // Bulk density of B4C
  B4C_enriched->AddElement(B, 4);
  B4C_enriched->AddElement(C, 1);

  //********************************************************************************/
  //HeCO2 gas 25C 
  // Get materials from NIST
  G4Material* He  = nistManager->FindOrBuildMaterial("G4_He");
  G4Material* CO2 = nistManager->FindOrBuildMaterial("G4_CARBON_DIOXIDE");
  G4double Hedensity = 0.1607 * mg/cm3;
  G4double Hefraction = 0.7;
  G4double CO2density = 1.784 * mg/cm3;
  G4double CO2fraction = 1-Hefraction;
  // Set the density of the mixture (example value)
  G4double density = Hedensity*Hefraction+CO2density*CO2fraction;  // adjust for your pressure/temperature

  // Create material with 2 components
  G4Material* HeCO2 = new G4Material("HeCO2", density, 2,kStateGas);

  // Fractions by mass OR by volume (commonly volume fractions)
  HeCO2->AddMaterial(He,  Hefraction);   // 70% Helium
  HeCO2->AddMaterial(CO2, CO2fraction);   // 30% CO₂

  fHeCO2Material=HeCO2;
  //********************************************************************************/

  /// G4cout << *(G4Material::GetMaterialTable()) << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4Material *DetectorConstruction::MaterialWithSingleIsotope(G4String name,
                                                            G4String symbol,
                                                            G4double density,
                                                            G4int Z, G4int A) {
  // define a material from an isotope
  //
  G4int ncomponents;
  G4double abundance, massfraction;

  G4Isotope *isotope = new G4Isotope(symbol, Z, A);

  G4Element *element = new G4Element(name, symbol, ncomponents = 1);
  element->AddIsotope(isotope, abundance = 100. * perCent);

  G4Material *material = new G4Material(name, density, ncomponents = 1);
  material->AddElement(element, massfraction = 100. * perCent);

  return material;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

G4VPhysicalVolume *DetectorConstruction::ConstructVolumes() {
  // Clean up the previous geometry before constructing a new one.
  // This remains in DetectorConstruction because it is common to all
  // hard-coded geometry implementations.
  G4GeometryManager::GetInstance()->OpenGeometry();
  G4PhysicalVolumeStore::GetInstance()->Clean();
  G4LogicalVolumeStore::GetInstance()->Clean();
  G4SolidStore::GetInstance()->Clean();

  // Select the hard-coded geometry. It is chosen from a macro with
  //   /testhadr/det/setGeometry NeutronMonitor|GoldFoil
  // and must match a name registered in HardCodedGeometryFactory.cc.
  const G4String geometryName = fGeometryName;
  auto geometry = CreateHardCodedGeometry(geometryName);

  // Pass only the information the geometry needs. The geometry class does
  // not access DetectorConstruction's internal members directly.
  HardCodedGeometryConfig config;
  config.worldMaterial = fWorldMaterial;
  config.siliconMaterial = matSilicon;
  config.aluminiumMaterial = fmatAlu;
  config.gasMaterial = fHeCO2Material;

  config.worldSizeX = 1.0 * m;
  config.worldSizeY = 1.0 * m;
  config.worldSizeZ = 1.0 * m;

  // Gold foil parameters (only used by the GoldFoil geometry)
  config.goldFoil = fGoldFoil;

  // Neutron monitor parameters (only used by the NeutronMonitor geometry).
  // fAbsorMaterial_Slab[] is uninitialised unless set from a macro, so only
  // copy the layers when that geometry is selected.
  if (geometryName == "NeutronMonitor") {
    config.absorberSizeX = fAbsorSizeX;
    config.absorberSizeY = fAbsorSizeY;
    config.absorberSizeZ = fAbsorSizeZ;
    config.createSiliconSlabs = CreateSiliconSlabs;

    config.absorberLayers.reserve(fNbOfAbsor);
    for (G4int layer = 1; layer <= fNbOfAbsor; ++layer) {
      AbsorberLayerConfig layerConfig;
      layerConfig.thickness = fAbsorThickness[layer];
      layerConfig.material = fAbsorMaterial_Slab[layer];
      config.absorberLayers.push_back(layerConfig);
    }
  }

  fPWorld = geometry->Construct(config);
  return fPWorld;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

// void DetectorConstruction::PrintParameters() {
//   G4cout << "\n The Absorber  is a cylinder of " << fAbsorMaterial->GetName()
//          << "  radius = " << G4BestUnit(fAbsorRadius, "Length")
//          << "  length = " << G4BestUnit(fAbsorLength, "Length") << G4endl;
//   G4cout << " The Container is a cylinder of " << fContainMaterial->GetName()
//          << "  thickness = " << G4BestUnit(fContainThickness, "Length")
//          << G4endl;

//   G4cout << "\n" << fAbsorMaterial << G4endl;
//   G4cout << "\n" << fContainMaterial << G4endl;
// }

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetAbsorMaterial(G4String materialChoice) {
  // search the material by its name
  G4Material *pttoMaterial =
      G4NistManager::Instance()->FindOrBuildMaterial(materialChoice);

  if (pttoMaterial) {
    fAbsorMaterial = pttoMaterial;
    if (fLAbsor) {
      fLAbsor->SetMaterial(fAbsorMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  } else {
    G4cout << "\n--> warning from DetectorConstruction::SetAbsorMaterial : "
           << materialChoice << " not found" << G4endl;
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetContainMaterial(G4String materialChoice) {
  // search the material by its name
  G4Material *pttoMaterial =
      G4NistManager::Instance()->FindOrBuildMaterial(materialChoice);

  if (pttoMaterial) {
    fContainMaterial = pttoMaterial;
    if (fLContain) {
      fLContain->SetMaterial(fContainMaterial);
    }
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  } else {
    G4cout << "\n--> warning from DetectorConstruction::SetContainMaterial : "
           << materialChoice << " not found" << G4endl;
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetAbsorRadius(G4double value) {
  fAbsorRadius = value;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetAbsorLength(G4double value) {
  fAbsorLength = value;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetContainThickness(G4double value) {
  fContainThickness = value;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetNbOfAbsor_Slab(G4int ival) {
  // set the number of Absorbers
  //
  if (ival < 1 || ival > (kMaxAbsor - 1)) {
    G4cout << "\n ---> warning from SetfNbOfAbsor: " << ival
           << " must be at least 1 and and most " << kMaxAbsor - 1
           << ". Command refused" << G4endl;
    return;
  }
  fNbOfAbsor = ival;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetAbsorMaterial_Slab(G4int iabs,
                                                 const G4String &material) {
  // search the material by its name
  //
  if (iabs > fNbOfAbsor || iabs <= 0) {
    G4cout << "\n --->warning from SetfAbsorMaterial: absor number " << iabs
           << " out of range. Command refused" << G4endl;
    return;
  }

  G4Material *pttoMaterial =
      G4NistManager::Instance()->FindOrBuildMaterial(material);
  if (pttoMaterial) {
    fAbsorMaterial_Slab[iabs] = pttoMaterial;
    G4RunManager::GetRunManager()->PhysicsHasBeenModified();
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetAbsorThickness_Slab(G4int iabs, G4double val) {
  // change Absorber thickness
  //
  if (iabs > fNbOfAbsor || iabs <= 0) {
    G4cout << "\n --->warning from SetfAbsorThickness: absor number " << iabs
           << " out of range. Command refused" << G4endl;
    return;
  }
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetfAbsorThickness: thickness " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fAbsorThickness[iabs] = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

//*********************************************************************************//
// Added by Altingun -> setSizeY and setSizeZ
//*********************************************************************************//
void DetectorConstruction::SetAbsorSizeY_Slab(G4double val) {
  // change the transverse size
  //
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetfAbsorSizeY: thickness " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fAbsorSizeY = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetAbsorSizeZ_Slab(G4double val) {
  // change the transverse size
  //
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetfAbsorSizeZ: thickness " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fAbsorSizeZ = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetSiliconSlabs(G4int val) {
  // change the transverse size
  //
  if (val < 0) {
    G4cout << "\n --->warning from Silicon Slab Volumes: Value can not be "
              "negative: "
           << val << ". Command refused" << G4endl;
    return;
  }
  CreateSiliconSlabs = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}
//*********************************************************************************//
//*********************************************************************************//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
// Geometry selection and gold foil setters
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void DetectorConstruction::SetGeometryName(const G4String& name) {
  fGeometryName = name;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetGoldFoilMaterial(const G4String& name) {
  G4Material* mat = G4NistManager::Instance()->FindOrBuildMaterial(name);
  if (!mat) {
    G4cout << "\n--> warning from DetectorConstruction::SetGoldFoilMaterial : "
           << name << " not found. Command refused" << G4endl;
    return;
  }
  fGoldFoil.material = mat;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetGoldFoilRadius(G4double val) {
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetGoldFoilRadius: value " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fGoldFoil.radius = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetGoldFoilThickness(G4double val) {
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetGoldFoilThickness: value " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fGoldFoil.thickness = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetGoldFoilShellRadius(G4double val) {
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetGoldFoilShellRadius: value " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fGoldFoil.shellRadius = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

void DetectorConstruction::SetGoldFoilShellThickness(G4double val) {
  if (val <= DBL_MIN) {
    G4cout << "\n --->warning from SetGoldFoilShellThickness: value " << val
           << " out of range. Command refused" << G4endl;
    return;
  }
  fGoldFoil.shellThickness = val;
  G4RunManager::GetRunManager()->ReinitializeGeometry();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......