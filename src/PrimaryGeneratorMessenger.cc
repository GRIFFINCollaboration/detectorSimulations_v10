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
//
// $Id: PrimaryGeneratorMessenger.cc,v 1.1 2010-10-18 15:56:17 maire Exp $
// GEANT4 tag $Name: geant4-09-04-patch-02 $
//
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include "PrimaryGeneratorMessenger.hh"

#include "PrimaryGeneratorAction.hh"
#include "DetectorConstruction.hh"   //for SPICE target pedestal tunnelling

#include "G4UIdirectory.hh"
#include "G4UIcmdWithADouble.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"
#include "G4UIcmdWith3Vector.hh"
#include "G4UIcmdWith3VectorAndUnit.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcommand.hh"
#include "G4UIparameter.hh"
#include "G4UIcmdWithAnInteger.hh"
#include "G4UIcmdWithABool.hh"
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorMessenger::PrimaryGeneratorMessenger(PrimaryGeneratorAction* Gun)
   : fAction(Gun),
     fNumberOfDecayingLaBrDetectorsCmd(new G4UIcmdWithAnInteger("/DetSys/gun/numberOfDecayingLaBrDetectors", this)),
     fEfficiencyEnergyCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/efficiencyEnergy", this)),
     fEfficiencyDirectionCmd(new G4UIcmdWith3Vector("/DetSys/gun/direction", this)),
     fEfficiencyPositionCmd(new G4UIcmdWith3VectorAndUnit("/DetSys/gun/position", this)),
     fEfficiencyParticleCmd(new G4UIcmdWithAString("/DetSys/gun/particle", this)),
     fEfficiencyPolarizationCmd(new G4UIcmdWith3Vector("/DetSys/gun/polarization", this)),
     fConeAngleCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/coneMaxAngle", this)),          //SPICE cone angle value
     fConeMinAngleCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/coneMinAngle", this)),       //SPICE cone angle value
     fBeamSpotSigmaCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/BeamSpot", this)),          //Beam spot sigma
     fBeamSpotRadiusCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/BeamSpotRadius", this)),   //Beam spot sigma
     fBeamDistroCmd(new G4UIcmdWithAnInteger("/DetSys/gun/TargetLayer", this)),               //with target, can apply a distribution
     fBeamFileCmd(new G4UIcmdWithAString("/DetSys/gun/FileDistro", this)),                    //with target, can apply a distribution
     fAngularCorrelationCmd(new G4UIcmdWith3Vector("/DetSys/gun/AngularCorrelation", this)),
     fKentuckyEnergyCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/KentuckyEnergy", this)),
     fKentuckyReactionCmd(new G4UIcmdWithAString("/DetSys/gun/KentuckyReaction", this)),
     fMinimumPhiCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/MinimumPhi", this)),
     fMaximumPhiCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/MaximumPhi", this)),
     fMinimumThetaCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/MinimumTheta", this)),
     fMaximumThetaCmd(new G4UIcmdWithADoubleAndUnit("/DetSys/gun/MaximumTheta", this)),
     fVerbosityCmd(new G4UIcmdWithAnInteger("/DetSys/gun/verbose", this)),
     fDebugFileCmd(new G4UIcmdWithAString("/DetSys/gun/DebugFile", this))
{
   fNumberOfDecayingLaBrDetectorsCmd->SetGuidance("Set the number of radioactive LaBr detectors");
   fNumberOfDecayingLaBrDetectorsCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fEfficiencyEnergyCmd->SetGuidance("Set gamma efficiency energy");
   fEfficiencyEnergyCmd->SetUnitCategory("Energy");
   fEfficiencyEnergyCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fEfficiencyDirectionCmd->SetGuidance("Set momentum direction.");
   fEfficiencyDirectionCmd->SetGuidance("Direction needs not to be a unit vector.");
   fEfficiencyDirectionCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fEfficiencyPositionCmd->SetGuidance("Set position.");
   fEfficiencyPositionCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fEfficiencyParticleCmd->SetGuidance("Set particle.");
   fEfficiencyParticleCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fEfficiencyPolarizationCmd->SetGuidance("Set gamma polarization direction.");
   fEfficiencyPolarizationCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fConeAngleCmd->SetGuidance("Set cone value for outer theta - use deg (0-90)");
   fConeAngleCmd->SetUnitCategory("Angle");
   fConeAngleCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fConeMinAngleCmd->SetGuidance("Set cone value for inner theta - use deg (0-90) - default is 0 if none specified");
   fConeMinAngleCmd->SetUnitCategory("Angle");
   fConeMinAngleCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fBeamSpotSigmaCmd->SetGuidance("Set sigma for a realistic beamspot");
   fBeamSpotSigmaCmd->SetUnitCategory("Length");
   fBeamSpotSigmaCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fBeamSpotRadiusCmd->SetGuidance("Set radius for a uniform disc-like distribution of origins in angular correlations mode.");
   fBeamSpotRadiusCmd->SetUnitCategory("Length");
   fBeamSpotRadiusCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fBeamDistroCmd->SetGuidance("Set beam distribution within a target layer, zero indexed");
   fBeamDistroCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fBeamFileCmd->SetGuidance("Set beam distribution within a target using definitions in a data file");
   fBeamFileCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fAngularCorrelationCmd->SetGuidance("Set angular correlation as <z, low Energy, high Energy>, where z is the angular distribution to be used (0 = Z_0, 2 = Z_2, 4 = Z_4), and low/high Energy are the energies of the two gamma rays (in keV).");
   fAngularCorrelationCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fKentuckyEnergyCmd->SetGuidance("Set neutron energy at zero-degree for Kentucky experiment.");
   fKentuckyEnergyCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fKentuckyReactionCmd->SetGuidance("Set reaction for Kentucky experiment (can be 'p,t','d,t', or 'd,d').");
   fKentuckyReactionCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fMinimumPhiCmd->SetGuidance("Set minimum phi for primary particle (has to be used before first call to KentuckyEnergy/KentuckyReaction!!!)");
   fMinimumPhiCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fMaximumPhiCmd->SetGuidance("Set maximum phi for primary particle (has to be used before first call to KentuckyEnergy/KentuckyReaction!!!)");
   fMaximumPhiCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fMinimumThetaCmd->SetGuidance("Set minimum theta for primary particle (has to be used before first call to KentuckyEnergy/KentuckyReaction!!!)");
   fMinimumThetaCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fMaximumThetaCmd->SetGuidance("Set maximum theta for primary particle (has to be used before first call to KentuckyEnergy/KentuckyReaction!!!)");
   fMaximumThetaCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fVerbosityCmd->SetGuidance("Set verbosity of PrimaryGeneratorAction. Call before setting Kentucky properties if this should be applied to that class as well.");
   fVerbosityCmd->AvailableForStates(G4State_PreInit, G4State_Idle);

   fDebugFileCmd->SetGuidance("Provide file name for debug file for angular correlations. Writes energies, theta, and phi for the feeding and draining transitions to file.");
   fDebugFileCmd->AvailableForStates(G4State_PreInit, G4State_Idle);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorMessenger::~PrimaryGeneratorMessenger()
{
   delete fNumberOfDecayingLaBrDetectorsCmd;
   delete fEfficiencyEnergyCmd;
   delete fEfficiencyDirectionCmd;
   delete fEfficiencyPolarizationCmd;
   delete fConeAngleCmd;
   delete fConeMinAngleCmd;
   delete fBeamSpotSigmaCmd;
   delete fBeamSpotRadiusCmd;
   delete fBeamDistroCmd;
   delete fBeamFileCmd;
   delete fAngularCorrelationCmd;
   delete fKentuckyEnergyCmd;
   delete fKentuckyReactionCmd;
   delete fMinimumPhiCmd;
   delete fMaximumPhiCmd;
   delete fMinimumThetaCmd;
   delete fMaximumThetaCmd;
   delete fVerbosityCmd;
   delete fDebugFileCmd;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorMessenger::SetNewValue(G4UIcommand* command, G4String newValue)
{
   if(command == fNumberOfDecayingLaBrDetectorsCmd) {
      fAction->SetNumberOfDecayingLaBrDetectors(G4UIcmdWithAnInteger::GetNewIntValue(newValue));
      return;
   }
   if(command == fEfficiencyEnergyCmd) {
      fAction->SetEfficiencyEnergy(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fEfficiencyDirectionCmd) {
      fAction->SetEfficiencyDirection(G4UIcmdWith3Vector::GetNew3VectorValue(newValue));
      return;
   }
   if(command == fEfficiencyPositionCmd) {
      fAction->SetEfficiencyPosition(G4UIcmdWith3VectorAndUnit::GetNew3VectorValue(newValue));
      return;
   }
   if(command == fEfficiencyParticleCmd) {
      fAction->SetEfficiencyParticle(newValue);
      return;
   }
   if(command == fEfficiencyPolarizationCmd) {
      fAction->SetEfficiencyPolarization(G4UIcmdWith3Vector::GetNew3VectorValue(newValue));
      return;
   }
   if(command == fConeAngleCmd) {
      fAction->SetConeMaxAngle(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      G4cout << "Cone Beam via Angle selected" << G4endl;
      return;
   }
   if(command == fConeMinAngleCmd) {
      fAction->SetConeMinAngle(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      G4cout << "Cone Beam minimum angle supplied" << G4endl;
      return;
   }
   if(command == fBeamSpotSigmaCmd) {
      fAction->SetBeamSpotSigma(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      G4cout << "Beam spot sigma supplied" << G4endl;
      return;
   }
   if(command == fBeamSpotRadiusCmd) {
      fAction->BeamSpotRadius(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fBeamDistroCmd) {
      fAction->SetLayeredTargetBeamDistro(G4UIcmdWithAnInteger::GetNewIntValue(newValue));
      return;
   }
   if(command == fBeamFileCmd) {
      G4cout << "Beam Distribution from file " << newValue << " selected " << G4endl;
      fAction->PrepareBeamFile(newValue);
      return;
   }
   if(command == fAngularCorrelationCmd) {
      fAction->SetAngularCorrelation(fAngularCorrelationCmd->GetNew3VectorValue(newValue));
      return;
   }
   if(command == fKentuckyEnergyCmd) {
      fAction->SetKentuckyEnergy(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fKentuckyReactionCmd) {
      fAction->SetKentuckyReaction(newValue);
      return;
   }
   if(command == fMinimumPhiCmd) {
      fAction->SetMinimumPhi(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fMaximumPhiCmd) {
      fAction->SetMaximumPhi(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fMinimumThetaCmd) {
      fAction->SetMinimumTheta(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fMaximumThetaCmd) {
      fAction->SetMaximumTheta(G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(newValue));
      return;
   }
   if(command == fVerbosityCmd) {
      fAction->SetVerbosityLevel(G4UIcmdWithAnInteger::GetNewIntValue(newValue));
      return;
   }
   if(command == fDebugFileCmd) {
      fAction->DebugFile(newValue);
      return;
   }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
