#include "HardCodedGeometryFactory.hh"
#include "GoldFoilGeometry.hh"
#include "G4Exception.hh"
#include "NeutronMonitorGeometry.hh"

std::unique_ptr<HardCodedGeometry> CreateHardCodedGeometry(
    const G4String& geometryName)
{
    if (geometryName == "NeutronMonitor")
    {
        return std::unique_ptr<HardCodedGeometry>(
            new NeutronMonitorGeometry());
    }

    if (geometryName == "GoldFoil")
    {
        return std::unique_ptr<HardCodedGeometry>(new GoldFoilGeometry());
    }

    G4ExceptionDescription description;
    description << "Unknown hard-coded geometry '" << geometryName << "'.\n"
                << "Add it to CreateHardCodedGeometry() in "
                   "HardCodedGeometryFactory.cc.";
    G4Exception("CreateHardCodedGeometry", "GeomFactory001",
                FatalException, description);
    return nullptr;
}
