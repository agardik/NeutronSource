#ifndef GoldFoilMessenger_h
#define GoldFoilMessenger_h 1

#include "G4UImessenger.hh"
#include "globals.hh"

class DetectorConstruction;
class G4UIdirectory;
class G4UIcmdWithAString;
class G4UIcmdWithADoubleAndUnit;

class GoldFoilMessenger : public G4UImessenger
{
public:
    explicit GoldFoilMessenger(DetectorConstruction* det);
    ~GoldFoilMessenger() override;

    void SetNewValue(G4UIcommand* command, G4String newValue) override;

private:
    DetectorConstruction* fDetector = nullptr;

    G4UIdirectory* fDir = nullptr;
    G4UIcmdWithAString* fGeometryCmd = nullptr;
    G4UIcmdWithAString* fMaterialCmd = nullptr;
    G4UIcmdWithADoubleAndUnit* fRadiusCmd = nullptr;
    G4UIcmdWithADoubleAndUnit* fThicknessCmd = nullptr;
    G4UIcmdWithADoubleAndUnit* fShellRadiusCmd = nullptr;
    G4UIcmdWithADoubleAndUnit* fShellThicknessCmd = nullptr;
};

#endif
