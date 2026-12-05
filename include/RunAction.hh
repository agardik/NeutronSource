//
// ********************************************************************
// * License and Disclaimer                                           *
// *                                                                  *
// * The  Geant4 software is  copyright of the Copyright Holders of   *
// * the Geant4 Collaboration. It is provided under the terms and     *
// * conditions of the Geant4 Software License.                       *
// ********************************************************************
//
/// \file RunAction.hh
/// \brief Definition of the RunAction class

#ifndef RunAction_h
#define RunAction_h 1

#include "G4UserRunAction.hh"
#include "globals.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo..............

class DetectorConstruction;
class Run;
class PrimaryGeneratorAction;
class HistoManager;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo..............

class RunAction : public G4UserRunAction
{
  public:

    RunAction(DetectorConstruction*, PrimaryGeneratorAction*);
    ~RunAction() override;

    G4Run* GenerateRun() override;

    void BeginOfRunAction(const G4Run*) override;
    void EndOfRunAction(const G4Run*) override;

    // Return the GammaShell ntuple ID
    G4int GetGammaShellNtupleID() const
    {
        return fGammaShellNtupleID;
    }

  private:

    DetectorConstruction* fDetector = nullptr;
    PrimaryGeneratorAction* fPrimary = nullptr;
    Run* fRun = nullptr;
    HistoManager* fHistoManager = nullptr;

    // GammaShell ntuple ID returned by CreateNtuple()
    G4int fGammaShellNtupleID = -1;
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo..............

#endif
