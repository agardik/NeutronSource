#include "GoldFoilMessenger.hh"

#include "DetectorConstruction.hh"

#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIdirectory.hh"

GoldFoilMessenger::GoldFoilMessenger(DetectorConstruction* det)
    : fDetector(det)
{
    // NOTE: DetectorMessenger must be created first (it makes /testhadr/det/).
    fDir = new G4UIdirectory("/testhadr/det/goldFoil/", false);
    fDir->SetGuidance("Gold foil geometry commands");

    fGeometryCmd = new G4UIcmdWithAString("/testhadr/det/setGeometry", this);
    fGeometryCmd->SetGuidance(
        "Select the hard-coded geometry: NeutronMonitor (default) or GoldFoil");
    fGeometryCmd->SetParameterName("geometry", false);
    fGeometryCmd->SetCandidates("NeutronMonitor GoldFoil");
    fGeometryCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
    fGeometryCmd->SetToBeBroadcasted(false);

    fMaterialCmd =
        new G4UIcmdWithAString("/testhadr/det/goldFoil/setMaterial", this);
    fMaterialCmd->SetGuidance("Foil material (NIST name), default G4_Au");
    fMaterialCmd->SetParameterName("material", false);
    fMaterialCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
    fMaterialCmd->SetToBeBroadcasted(false);

    fRadiusCmd =
        new G4UIcmdWithADoubleAndUnit("/testhadr/det/goldFoil/setRadius", this);
    fRadiusCmd->SetGuidance("Foil radius");
    fRadiusCmd->SetParameterName("Radius", false);
    fRadiusCmd->SetRange("Radius>0.");
    fRadiusCmd->SetDefaultUnit("mm");
    fRadiusCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
    fRadiusCmd->SetToBeBroadcasted(false);

    fThicknessCmd = new G4UIcmdWithADoubleAndUnit(
        "/testhadr/det/goldFoil/setThickness", this);
    fThicknessCmd->SetGuidance("Foil thickness");
    fThicknessCmd->SetParameterName("Thickness", false);
    fThicknessCmd->SetRange("Thickness>0.");
    fThicknessCmd->SetDefaultUnit("mm");
    fThicknessCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
    fThicknessCmd->SetToBeBroadcasted(false);

    fShellRadiusCmd = new G4UIcmdWithADoubleAndUnit(
        "/testhadr/det/goldFoil/setShellRadius", this);
    fShellRadiusCmd->SetGuidance("Inner radius of the 4pi gamma-scoring shell");
    fShellRadiusCmd->SetParameterName("ShellRadius", false);
    fShellRadiusCmd->SetRange("ShellRadius>0.");
    fShellRadiusCmd->SetDefaultUnit("mm");
    fShellRadiusCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
    fShellRadiusCmd->SetToBeBroadcasted(false);

    fShellThicknessCmd = new G4UIcmdWithADoubleAndUnit(
        "/testhadr/det/goldFoil/setShellThickness", this);
    fShellThicknessCmd->SetGuidance("Thickness of the gamma-scoring shell");
    fShellThicknessCmd->SetParameterName("ShellThickness", false);
    fShellThicknessCmd->SetRange("ShellThickness>0.");
    fShellThicknessCmd->SetDefaultUnit("mm");
    fShellThicknessCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
    fShellThicknessCmd->SetToBeBroadcasted(false);
}

GoldFoilMessenger::~GoldFoilMessenger()
{
    delete fGeometryCmd;
    delete fMaterialCmd;
    delete fRadiusCmd;
    delete fThicknessCmd;
    delete fShellRadiusCmd;
    delete fShellThicknessCmd;
    delete fDir;
}

void GoldFoilMessenger::SetNewValue(G4UIcommand* command, G4String newValue)
{
    if (command == fGeometryCmd)
        fDetector->SetGeometryName(newValue);
    else if (command == fMaterialCmd)
        fDetector->SetGoldFoilMaterial(newValue);
    else if (command == fRadiusCmd)
        fDetector->SetGoldFoilRadius(fRadiusCmd->GetNewDoubleValue(newValue));
    else if (command == fThicknessCmd)
        fDetector->SetGoldFoilThickness(
            fThicknessCmd->GetNewDoubleValue(newValue));
    else if (command == fShellRadiusCmd)
        fDetector->SetGoldFoilShellRadius(
            fShellRadiusCmd->GetNewDoubleValue(newValue));
    else if (command == fShellThicknessCmd)
        fDetector->SetGoldFoilShellThickness(
            fShellThicknessCmd->GetNewDoubleValue(newValue));
}
