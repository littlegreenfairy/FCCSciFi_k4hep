#include "DD4hep/Version.h"
#include "DD4hep/Printout.h"
#include "DDG4/Geant4SensDetAction.inl"
#include "G4OpticalPhoton.hh"
#include "G4MaterialPropertiesTable.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"

namespace dd4hep {

namespace sim {

  /*
   Sensitive detector action for the SciFi SiPM readout.
   Only processes optical photons at geometry boundary entry.
   Kills the photon on entry.

   Stores the GLOBAL hit position in the momentum field (repurposed),
   so the digitizer can map the photon to the nearest fiber.
   The global-to-local conversion is done in the digitizer, which has
   access to the full detector geometry description.
  */
  struct SciFiOpticalTracker {};

  template <> void Geant4SensitiveAction<SciFiOpticalTracker>::defineCollections() {
    m_collectionID = declareReadoutFilteredCollection<Geant4Tracker::Hit>();
  }

  template <> bool
  Geant4SensitiveAction<SciFiOpticalTracker>::process(const G4Step* step,
                                                       G4TouchableHistory* /* hist */) {
    Geant4StepHandler h(step);
    bool is_optical = (h.trackDef() == G4OpticalPhoton::OpticalPhotonDefinition());
    if (!is_optical) return true;

    bool is_entry = (step->GetPreStepPoint()->GetStepStatus() == fGeomBoundary) &&
                    (step->GetStepLength() != 0.0);
    if (!is_entry) return true;

    step->GetTrack()->SetTrackStatus(fStopAndKill);

    G4Material*                mat = step->GetPreStepPoint()->GetMaterial();
    G4MaterialPropertiesTable* mpt = mat ? mat->GetMaterialPropertiesTable() : nullptr;

    typedef Geant4Tracker::Hit Hit;
    auto      contrib = Hit::extractContribution(step);
    double    hit_deposit  = contrib.deposit;

    // Store global position in momentum field for the digitizer
    G4ThreeVector globalPos = step->GetPreStepPoint()->GetPosition();
    Direction hit_mom(globalPos.x(), globalPos.y(), globalPos.z());

    Hit* hit = new Hit(contrib, hit_mom, hit_deposit);

    hit->cellID = cellID(step);
    if ( 0 == hit->cellID )  {
      hit->cellID = volumeID( step ) ;
      except("Invalid CELL ID for hit!");
    }
    collection(m_collectionID)->add(hit);
    mark(h.track);
    print("Hit deposit:%f  Global:%f %f %f  ID=%016X",
          hit->energyDeposit, globalPos.x(), globalPos.y(),
          globalPos.z(), (void*)hit->cellID);
    Geant4TouchableHandler handler(step);
    print("    Geant4 path:%s", handler.path().c_str());
    return true;
  }

  typedef Geant4SensitiveAction<SciFiOpticalTracker> Geant4SciFiOpticalTrackerAction;

} // namespace sim
} // namespace dd4hep

#include "DDG4/Factories.h"
DECLARE_GEANT4SENSITIVE(Geant4SciFiOpticalTrackerAction)
