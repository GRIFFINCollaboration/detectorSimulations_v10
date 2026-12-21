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
/// \file analysis/shared/include/PrimaryGeneratorAction.hh
/// \brief Definition of the PrimaryGeneratorAction class
//
//
// $Id: PrimaryGeneratorAction.hh 68015 2013-03-13 13:27:27Z gcosmo $
//
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#ifndef PRIMARYGENERATORACTION_HH
#define PRIMARYGENERATORACTION_HH

#include <fstream>
#include <array>

#include "G4VUserPrimaryGeneratorAction.hh"
#include "globals.hh"
#include "G4ThreeVector.hh"

#include "PrimaryGeneratorMessenger.hh"
#include "DetectorConstruction.hh"
#include "HistoManager.hh"
#include "BeamDistribution.hh"
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"
#include "Kentucky.hh"
#include "G4SystemOfUnits.hh"
#pragma GCC diagnostic pop

class G4ParticleGun;
class G4Event;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

class PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction {
public:
   explicit PrimaryGeneratorAction(HistoManager*);
   virtual ~PrimaryGeneratorAction();
   void         GeneratePrimaries(G4Event*) override;
   virtual void GenerateKentuckyPrimaries(G4Event*);
   virtual void GenerateAngularCorrelation(G4Event*);

   void SetNumberOfDecayingLaBrDetectors(G4int num) { fNumberOfDecayingLaBrDetectors = num; }
   void SetEfficiencyEnergy(G4double num)
   {
      fEffEnergy = num;
      fHistoManager->BeamEnergy(num);
   }
   void SetEfficiencyDirection(const G4ThreeVector& dir)
   {
      fEffDirection     = dir;
      fEffDirectionBool = true;
   }

   void PassEfficiencyPosition(const G4ThreeVector& num);
   void SetEfficiencyPosition(const G4ThreeVector& pos)
   {
      fEffPosition     = pos;
      fEffPositionBool = true;
      PassEfficiencyPosition(fEffPosition);
   }

   void SetEfficiencyParticle(G4String val)
   {
      fEffParticle     = std::move(val);
      fEffParticleBool = true;
   }
   void SetEfficiencyPolarization(const G4ThreeVector& pol)
   {
      fEffPolarizationVector = pol;
      fEffPolarization       = true;
   }
   void SetConeMaxAngle(G4double num1)
   {
      fAngleInit        = num1;
      fConeAngleBool    = true;
      fEffDirectionBool = true;
   }
   void SetConeMinAngle(G4double num) { fAngleMinInit = num; }
   void SetBeamSpotSigma(G4double num) { fBeamSpotSigma = num; }
   void BeamSpotRadius(G4double val) { fBeamSpotRadius = val; }
   void PassTarget(G4double);
   void PrepareBeamFile(const G4String&);
   void SetLayeredTargetBeamDistro(G4int layer);

   void SetAngularCorrelation(const G4ThreeVector& num)
   {
      fAngularCorrelation = static_cast<AcType>(num.x());
      fEnergyDraining     = num.y() * keV;
      fEnergyFeeding      = num.z() * keV;
   }

   void SetKentuckyEnergy(G4double val);
   void SetKentuckyReaction(G4String reaction);
   void SetMinimumPhi(G4double val);
   void SetMaximumPhi(G4double val);
   void SetMinimumTheta(G4double val);
   void SetMaximumTheta(G4double val);

   void SetVerbosityLevel(G4int val) { fVerbosityLevel = val; }

   void DebugFile(const std::string& file);

private:
   G4ParticleGun*             fParticleGun{nullptr};        //pointer a to G4 class
   DetectorConstruction*      fDetector{nullptr};           //pointer to the geometry
   HistoManager*              fHistoManager{nullptr};       //pointer to the histo manager
   PrimaryGeneratorMessenger* fGunMessenger{nullptr};       //messenger of this class
   BeamDistribution*          fBeamDistribution{nullptr};   //pointer to the BeamDistribution class

   //variables
   G4int fVerbosityLevel{0};

   G4int                                  fNumberOfDecayingLaBrDetectors;
   G4double                               fEffEnergy;
   G4ThreeVector                          fEffDirection;
   G4ThreeVector                          fEffPosition;
   G4bool                                 fEffDirectionBool;
   G4bool                                 fEffPositionBool;
   G4String                               fEffParticle;
   G4bool                                 fEffParticleBool;
   std::array<std::array<G4double, 5>, 8> fDetectorAnglesLaBr3;
   G4bool                                 fEffPolarization;
   G4ThreeVector                          fEffPolarizationVector;

   G4double fAngleInit;
   G4bool   fConeAngleBool;
   G4double fAngleMinInit;
   G4double fBeamSpotSigma;
   G4double fBeamSpotRadius;

   G4bool   fTargetDistro;
   G4double fLayerStart;
   G4double fLayerLength;
   G4bool   fNeedFileDistro;

   G4double fMinimumPhi;
   G4double fMaximumPhi;
   G4double fMinimumTheta;
   G4double fMaximumTheta;

   Kentucky* fKentucky{nullptr};

   // angular correlation settings
   enum class AcType : std::uint8_t { Z0                   = 0,
                                      Z2                   = 2,
                                      Z4                   = 4,
                                      NoAngularCorrelation = 10 };
   AcType   fAngularCorrelation{AcType::NoAngularCorrelation};
   G4double fEnergyFeeding{0.};
   G4double fEnergyDraining{0.};

   std::ofstream fDebugFile;

   //functions
   void LaBrinit();
};

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#endif
