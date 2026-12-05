#ifndef GammaShellSD_hh
#define GammaShellSD_hh

#include "G4VSensitiveDetector.hh"
#include "SensitiveDetector.hh"

class G4Step;
class G4TouchableHistory;
class G4HCofThisEvent;

class GammaShellSD : public G4VSensitiveDetector
{
public:
    explicit GammaShellSD(const G4String& name);
    ~GammaShellSD() override = default;

    void Initialize(G4HCofThisEvent* hce) override;

    G4bool ProcessHits(
        G4Step* step,
        G4TouchableHistory* history
    ) override;

private:
    MyHitsCollection* fHitsCollection = nullptr;
    G4int fHCID = -1;
};

#endif
