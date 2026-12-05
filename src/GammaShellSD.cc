#include "GammaShellSD.hh"

#include "G4SDManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4Track.hh"
#include "G4RunManager.hh"
#include "G4Gamma.hh"
#include "G4VProcess.hh"
#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4Event.hh"

// ============================================================
// Constructor
// ============================================================

GammaShellSD::GammaShellSD(const G4String& name)
    : G4VSensitiveDetector(name)
{
    collectionName.insert("GammaShellHitsCollection");
}

// ============================================================
// Initialize: called once per event
// ============================================================

void GammaShellSD::Initialize(G4HCofThisEvent* hce)
{
    fHitsCollection = new MyHitsCollection(
        SensitiveDetectorName,
        collectionName[0]
    );

    if (fHCID < 0)
    {
        fHCID = G4SDManager::GetSDMpointer()->GetCollectionID(
            fHitsCollection
        );
    }

    hce->AddHitsCollection(fHCID, fHitsCollection);
}

// ============================================================
// ProcessHits
// ============================================================

G4bool GammaShellSD::ProcessHits(
    G4Step* step,
    G4TouchableHistory*)
{
    auto* track = step->GetTrack();

    // --------------------------------------------------------
    // Only gamma particles
    // --------------------------------------------------------

    if (track->GetDefinition() != G4Gamma::GammaDefinition())
        return false;

    auto* pre = step->GetPreStepPoint();

    // --------------------------------------------------------
    // Only count entry into the shell
    // --------------------------------------------------------

    if (pre->GetStepStatus() != fGeomBoundary)
        return false;

    // --------------------------------------------------------
    // Only outward-going gammas
    // --------------------------------------------------------

    const G4ThreeVector pos = pre->GetPosition();

    if (pre->GetMomentumDirection().dot(pos) <= 0.)
        return false;

    // --------------------------------------------------------
    // Event ID
    // --------------------------------------------------------

    auto* event =
        G4RunManager::GetRunManager()->GetCurrentEvent();

    if (!event)
        return false;

    const G4int evt = event->GetEventID();

    // --------------------------------------------------------
    // Creator process
    // --------------------------------------------------------

    G4String creator = "NoCreator";

    if (track->GetCreatorProcess())
        creator = track->GetCreatorProcess()->GetProcessName();

    // --------------------------------------------------------
    // Create hit
    // --------------------------------------------------------

    MyHit* hit = new MyHit();

    hit->SetEventID(evt);
    hit->SetParticleName("gamma");

    hit->SetParentID(track->GetParentID());
    hit->SetTrackID(track->GetTrackID());
    hit->SetStepNumber(track->GetCurrentStepNumber());

    // Position in mm.
    hit->SetPrePosition(pos / mm);
    hit->SetPostPosition(pos / mm);

    // Time in ns.
    const G4double time = pre->GetGlobalTime() / ns;

    hit->SetPreTime(time);
    hit->SetPostTime(time);

    // Gamma crossing information.
    hit->SetEdep(0.0);

    // Store kinetic energy in MeV, following your existing MyHit convention.
    hit->SetKineticEnergy(
        pre->GetKineticEnergy() / MeV
    );

    hit->SetInteractionType("GammaShellCrossing");
    hit->SetTargetIsotope("None");

    hit->SetCreatorProcess(creator);

    const G4LogicalVolume* vertexVolume =
        track->GetLogicalVolumeAtVertex();

    hit->SetVertexVolume(
        vertexVolume ? vertexVolume->GetName() : "None"
    );

    // These quantities are not relevant to a gamma crossing.
    hit->SetStopTable(0.0);
    hit->SetStopFull(0.0);
    hit->SetMeanDEDX(0.0);
    hit->SetStopPower(0.0);

    hit->SetVolumeName("LV_GammaShell");
    hit->SetSDName(SensitiveDetectorName);

    // --------------------------------------------------------
    // Store hit in collection
    // --------------------------------------------------------

    fHitsCollection->insert(hit);

    return true;
}