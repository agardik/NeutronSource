#ifndef NeutronMonitorGeometry_h
#define NeutronMonitorGeometry_h 1

#include "HardCodedGeometry.hh"

class NeutronMonitorGeometry final : public HardCodedGeometry
{
public:
    G4VPhysicalVolume* Construct(
        const HardCodedGeometryConfig& config) override;

private:
    static G4double GapBeforeLayer(G4int layerIndex);
};

#endif
