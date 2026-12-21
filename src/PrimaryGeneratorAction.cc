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
/// \file analysis/shared/src/PrimaryGeneratorAction.cc
/// \brief Implementation of the PrimaryGeneratorAction class
//
//
// $Id: PrimaryGeneratorAction.cc 68015 2013-03-13 13:27:27Z gcosmo $
//
//
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#include <cmath>

#include "PrimaryGeneratorAction.hh"
#include "PrimaryGeneratorMessenger.hh"   // for command-based data input

#include "Global.hh"
#include "globals.hh"
#include "G4ThreeVector.hh"

#include "G4Event.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4ParticleDefinition.hh"
#include "G4SystemOfUnits.hh"
#include "G4Geantino.hh"
#include "Randomize.hh"

#include "DetectorConstruction.hh"   //for detector based information
#include "BeamDistribution.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::PrimaryGeneratorAction(HistoManager* histoManager)
   : fParticleGun(new G4ParticleGun(1)),
     fDetector(histoManager->GetDetectorConstruction()),
     fHistoManager(histoManager),
     //create a messenger for this class
     fGunMessenger(new PrimaryGeneratorMessenger(this)),
     //defaults for gun properties
     fNumberOfDecayingLaBrDetectors(0), fEffEnergy(0.0), fEffDirection{0.0 * mm, 0.0 * mm, 0.0 * mm},
     fEffDirectionBool(false), fEffPositionBool(false), fEffParticleBool(false), fEffPolarization(false),
     fBeamSpotSigma(0. * mm), fBeamSpotRadius(0. * mm), fTargetDistro(false), fNeedFileDistro(false), fMinimumPhi(0. * deg),
     fMaximumPhi(360. * deg), fMinimumTheta(0. * deg), fMaximumTheta(180. * deg)
{
   //these 3 lines initialise the Gun, basic values
   fParticleGun->SetParticleEnergy(0 * eV);
   fParticleGun->SetParticlePosition(G4ThreeVector(0., 0., 0.));
   fParticleGun->SetParticleMomentumDirection(G4ThreeVector(0., 0., 1.));

   LaBrinit();   //sets up default variables - messy having them all declared here
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

PrimaryGeneratorAction::~PrimaryGeneratorAction()
{
   if(fDebugFile.is_open()) {
      fDebugFile.close();
   }

   delete fParticleGun;
   delete fGunMessenger;
   delete fBeamDistribution;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

void PrimaryGeneratorAction::DebugFile(const std::string& file)
{
   fDebugFile.open(file);
   fDebugFile << "feedingE/D:feedingTheta/D:feedingPhi/D:drainingE/D:drainingTheta/D:drainingPhi/D:angle/D:theta/D:phi/D" << std::endl;
}

void PrimaryGeneratorAction::GeneratePrimaries(G4Event* anEvent)
{
   if(fAngularCorrelation != AcType::NoAngularCorrelation) {
      GenerateAngularCorrelation(anEvent);
      return;
   }

   if(fKentucky != nullptr) {
      GenerateKentuckyPrimaries(anEvent);
      return;
   }

   //G4cout<<G4endl<<fParticleGun->GetParticleDefinition()->GetParticleName()<<G4endl;
   if(fNumberOfDecayingLaBrDetectors != 0) {
      G4double crystalRadius = 2.54 * cm;
      G4double crystalLength = 5.08 * cm;
      // The detector material material is LaBr3:Ce. 95% is LaBr3 and 5% is Ce.
      // Of the 95% that is LaBr3, there is one atom of La for every 3 of Br.
      // La has a molar mass of 138.9055*g/mole,
      // Br has a molar mass of 79.904*g/mole,
      // Ce has a molar mass of 140.116*g/mole.

      // We need to figure out how atoms of La are in our simulation.
      // Of the total number of La atoms, 0.08881(71)% are 139La and are radioative.
      // Calculated activity = 146.82908820569 Bq
      G4int    detnumber = 0;

      // Choose random detector
      // this is done in a weird way, why not just use numberOfDecayingLaBrDetectors*G4UniformRand() and cast it to a integer?
      G4double prob      = 1.0 / fNumberOfDecayingLaBrDetectors;
      G4double sumProb   = 0.0;
      G4double randomDet = G4UniformRand();
      for(G4int j = 0; j < fNumberOfDecayingLaBrDetectors; j++) {   // get the number of particles in decay and loop over them
         sumProb = sumProb + prob;
         if(randomDet <= sumProb) {
            detnumber = j;
            break;
         }
      }

      // Choose energy
      // 33.6% Beta Decay 788.742 keV Gamma-ray and 66.4% EC Decay 1435.795 keV Gamma-Ray
      prob    = 0.336;
      sumProb = 0;
      G4double thisEnergy   = 0.;
      G4double randomEnergy = G4UniformRand();

      if(randomEnergy <= prob) {
         thisEnergy = 788.742 * keV;
      } else {
         thisEnergy = 1435.795 * keV;
      }

      G4double detTheta     = fDetectorAnglesLaBr3[detnumber][0];
      G4double detPhi       = fDetectorAnglesLaBr3[detnumber][1];
      G4double detRadialPos = 12.82385 * cm;

      G4double randomZ   = crystalLength * G4UniformRand() + detRadialPos;
      G4double randomPhi = 2.0 * (360. * deg) * G4UniformRand();
      G4double randomR   = crystalRadius * pow(G4UniformRand(), 0.5);

      G4double x2 = randomR * sin(randomPhi);
      G4double y2 = randomR * cos(randomPhi);
      G4double z2 = randomZ;

      G4ThreeVector pos2 = G4ThreeVector(x2, y2, z2);
      pos2.rotateY(M_PI);
      pos2.rotateY(M_PI + fDetectorAnglesLaBr3[detnumber][3]);
      pos2.rotateZ(fDetectorAnglesLaBr3[detnumber][4]);

      //cart
      G4double x = pos2.x();
      G4double y = pos2.y();
      G4double z = pos2.z();

      G4ThreeVector thisPosition(TransX(x, y, z, detTheta, detPhi), TransY(x, y, z, detTheta, detPhi), TransZ(x, y, z, detTheta));

      G4ParticleDefinition* agamma = G4ParticleTable::GetParticleTable()->FindParticle("gamma");

      // random direction
      G4double      randcostheta  = 2. * G4UniformRand() - 1.0;
      G4double      randsintheta  = sqrt(1. - randcostheta * randcostheta);
      G4double      randphi       = (360. * deg) * G4UniformRand();
      G4ThreeVector thisDirection = G4ThreeVector(randsintheta * cos(randphi), randsintheta * sin(randphi), randcostheta);

      fParticleGun->SetParticleDefinition(agamma);
      fParticleGun->SetParticlePosition(thisPosition);
      fParticleGun->SetParticleMomentumDirection(thisDirection);
      fParticleGun->SetParticleEnergy(thisEnergy);
   } else {
      // Changed so that most grsi "/DetSys/gun/" commands still effect gun when using
      // Underlying geant4 commands such as '/gun/particle ion" & "/gun/ion"
      if(fEffParticleBool) {
         G4ParticleDefinition* effPart = nullptr;
         if(fEffParticle == "electron" || fEffParticle == "e-") {
            effPart = G4ParticleTable::GetParticleTable()->FindParticle("e-");
         } else if(fEffParticle == "positron" || fEffParticle == "e+") {
            effPart = G4ParticleTable::GetParticleTable()->FindParticle("e+");
         } else if(fEffParticle == "neutron") {
            effPart = G4ParticleTable::GetParticleTable()->FindParticle("neutron");
         } else {
            effPart = G4ParticleTable::GetParticleTable()->FindParticle("gamma");
         }
         fParticleGun->SetParticleDefinition(effPart);
      }

      //////////
      //ORIGIN CONTROLS
      //////////

      G4double x = 0. * mm;
      G4double y = 0. * mm;
      G4double z = 0. * mm;
      if(fEffPositionBool) {
         x = fEffPosition.x();
         y = fEffPosition.y();
         z = fEffPosition.z();
      }

      // If we want to simulate a realistic beam spot, instead of perfect pencil beam.
      // This is not a beam spot with a radial gauss distribution but rather with a gaussian distribution in both x and y
      // not sure if this was intended or if this is a mistake?
      // Also, this risks having particles generated way outside the target (in very rare cases).
      if(fBeamSpotSigma > 0) {
         x = G4RandGauss::shoot(x, fBeamSpotSigma) * mm;
         y = G4RandGauss::shoot(y, fBeamSpotSigma) * mm;
      }

      if(fTargetDistro) {
         z = fLayerStart + G4UniformRand() * fLayerLength;
      } else if(fNeedFileDistro) {
         z += fBeamDistribution->GetRandom();
      }

      G4ThreeVector thisEffPosition = G4ThreeVector(x, y, z);   //in constructor

      //////////
      //DIRECTION CONTROLS (directly forced, beam, or cone)
      //////////
      G4double      effRandCosTheta = 0.;
      G4double      effRandSinTheta = 0.;
      G4double      effRandPhi      = 0.;
      G4ThreeVector effdirection;
      if(fEffDirectionBool) {
         effdirection = fEffDirection;

         if(fConeAngleBool) {
            //min max input order doesnt actually matter
            G4double cmin     = cos(fAngleMinInit);
            G4double cmax     = cos(fAngleInit);
            G4double CosTheta = G4UniformRand() * abs(cmax - cmin);
            if(cmin < cmax) {
               CosTheta += cmin;
            } else {
               CosTheta += cmax;
            }

            // 	      G4cout<<asin(SinTheta)<<G4endl;
            G4double SinTheta = sqrt(1. - std::pow(CosTheta, 2.0));
            G4double Phi      = (2.0 * CLHEP::pi) * G4UniformRand();

            effdirection = G4ThreeVector(SinTheta * std::cos(Phi), SinTheta * std::sin(Phi), CosTheta);
            // G4cout<<effdirection<<G4endl;
         }
      } else {
         //G4cout<<"Random "<< G4endl; //may offer the solution, an altered 2pi rando. Using 4pi for efficiency
         // random direction if no preference provided
         effRandCosTheta = 2. * G4UniformRand() - 1.0;                     //cos(theta) = 2cos^2(0.5theta)-1 ??
         effRandSinTheta = sqrt(1. - effRandCosTheta * effRandCosTheta);   //from sin^2(theta)+cos^2(theta)=1
         effRandPhi      = (360. * deg) * G4UniformRand();
         effdirection    = G4ThreeVector(effRandSinTheta * std::cos(effRandPhi), effRandSinTheta * std::sin(effRandPhi), effRandCosTheta);
         //converts from Spherical polar(physics def.) to cartesian via (rsin(theta)cos(phi),rsin(theta)cos(phi),rcos(theta)) r=1,unit length
      }

      //after running through if-statements above we now have particle type definition, position, mom. direction, and the energy (or their initialised values)
      fParticleGun->SetParticlePosition(thisEffPosition);
      fParticleGun->SetParticleMomentumDirection(effdirection);
      fParticleGun->SetParticleEnergy(fEffEnergy);

      if(fHistoManager->RecordGun()) {
         fHistoManager->BeamEnergy(fEffEnergy);
         fHistoManager->BeamTheta(effdirection.theta());
         fHistoManager->BeamPhi(effdirection.phi());
         fHistoManager->BeamPos(thisEffPosition);
      }
   }

   // Set Optional Polarization
   if(fEffPolarization) {
      fParticleGun->SetParticlePolarization(fEffPolarizationVector);
   }

   //create vertex
   //
   fParticleGun->GeneratePrimaryVertex(anEvent);
}

void PrimaryGeneratorAction::PassEfficiencyPosition(const G4ThreeVector& num)
{
   fDetector->PassEfficiencyPosition(num);
}

void PrimaryGeneratorAction::PrepareBeamFile(const G4String& filename)
{
   fBeamDistribution = new BeamDistribution(filename);
   if(fBeamDistribution->Good()) { fNeedFileDistro = true; }
}

void PrimaryGeneratorAction::SetLayeredTargetBeamDistro(G4int layer)
{
   fTargetDistro = true;
   fLayerStart   = fDetector->LayeredTargetLayerStart(layer);
   fLayerLength  = fDetector->LayeredTargetLayerStart(layer + 1);
   fLayerLength -= fLayerStart;
}

void PrimaryGeneratorAction::LaBrinit()
{
   //default LaBr properties
   G4double triangleThetaAngle = 54.735610317245360 * deg;
   // theta
   fDetectorAnglesLaBr3[0][0] = triangleThetaAngle;
   fDetectorAnglesLaBr3[1][0] = triangleThetaAngle;
   fDetectorAnglesLaBr3[2][0] = triangleThetaAngle;
   fDetectorAnglesLaBr3[3][0] = triangleThetaAngle;
   fDetectorAnglesLaBr3[4][0] = 180.0 * deg - triangleThetaAngle;
   fDetectorAnglesLaBr3[5][0] = 180.0 * deg - triangleThetaAngle;
   fDetectorAnglesLaBr3[6][0] = 180.0 * deg - triangleThetaAngle;
   fDetectorAnglesLaBr3[7][0] = 180.0 * deg - triangleThetaAngle;
   // phi
   fDetectorAnglesLaBr3[0][1] = 22.5 * deg;
   fDetectorAnglesLaBr3[1][1] = 112.5 * deg;
   fDetectorAnglesLaBr3[2][1] = 202.5 * deg;
   fDetectorAnglesLaBr3[3][1] = 292.5 * deg;
   fDetectorAnglesLaBr3[4][1] = 22.5 * deg;
   fDetectorAnglesLaBr3[5][1] = 112.5 * deg;
   fDetectorAnglesLaBr3[6][1] = 202.5 * deg;
   fDetectorAnglesLaBr3[7][1] = 292.5 * deg;
   // yaw (alpha)
   fDetectorAnglesLaBr3[0][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[1][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[2][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[3][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[4][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[5][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[6][2] = 0.0 * deg;
   fDetectorAnglesLaBr3[7][2] = 0.0 * deg;
   // pitch (beta)
   fDetectorAnglesLaBr3[0][3] = triangleThetaAngle;
   fDetectorAnglesLaBr3[1][3] = triangleThetaAngle;
   fDetectorAnglesLaBr3[2][3] = triangleThetaAngle;
   fDetectorAnglesLaBr3[3][3] = triangleThetaAngle;
   fDetectorAnglesLaBr3[4][3] = 180.0 * deg - triangleThetaAngle;
   fDetectorAnglesLaBr3[5][3] = 180.0 * deg - triangleThetaAngle;
   fDetectorAnglesLaBr3[6][3] = 180.0 * deg - triangleThetaAngle;
   fDetectorAnglesLaBr3[7][3] = 180.0 * deg - triangleThetaAngle;
   // roll (gamma)
   fDetectorAnglesLaBr3[0][4] = 22.5 * deg;
   fDetectorAnglesLaBr3[1][4] = 112.5 * deg;
   fDetectorAnglesLaBr3[2][4] = 202.5 * deg;
   fDetectorAnglesLaBr3[3][4] = 292.5 * deg;
   fDetectorAnglesLaBr3[4][4] = 22.5 * deg;
   fDetectorAnglesLaBr3[5][4] = 112.5 * deg;
   fDetectorAnglesLaBr3[6][4] = 202.5 * deg;
   fDetectorAnglesLaBr3[7][4] = 292.5 * deg;
}

void PrimaryGeneratorAction::SetKentuckyEnergy(G4double val)
{
   if(fVerbosityLevel > 0) {
      G4cout << __PRETTY_FUNCTION__ << ": fKentucky " << fKentucky << G4endl;   // NOLINT(cppcoreguidelines-pro-bounds-array-to-pointer-decay)
   }
   if(fKentucky == nullptr) {
      fKentucky = new Kentucky(fMinimumPhi, fMaximumPhi, fMinimumTheta, fMaximumTheta);
   }
   fKentucky->Energy(val);
   fKentucky->VerbosityLevel(fVerbosityLevel);
   if(fVerbosityLevel > 0) {
      G4cout << __PRETTY_FUNCTION__ << ": set energy to " << val << ", verbosity to " << fVerbosityLevel << ", fKentucky is now " << fKentucky << G4endl;   // NOLINT(cppcoreguidelines-pro-bounds-array-to-pointer-decay)
   }
}

void PrimaryGeneratorAction::SetKentuckyReaction(G4String reaction)
{
   if(fVerbosityLevel > 0) {
      G4cout << __PRETTY_FUNCTION__ << ": fKentucky " << fKentucky << G4endl;   // NOLINT(cppcoreguidelines-pro-bounds-array-to-pointer-decay)
   }
   if(fKentucky == nullptr) {
      fKentucky = new Kentucky(fMinimumPhi, fMaximumPhi, fMinimumTheta, fMaximumTheta);
   }
   fKentucky->Reaction(std::move(reaction));
   fKentucky->VerbosityLevel(fVerbosityLevel);
}

void PrimaryGeneratorAction::SetMinimumPhi(G4double val)
{
   if(val > fMaximumPhi) {
      G4cerr << "Minimum phi (" << val / deg << " degree) can't be larger than maximum phi (" << fMaximumPhi / deg << " degree), leaving minimum phi at " << fMinimumPhi / deg << " degree)" << G4endl;
      return;
   }
   fMinimumPhi = val;
}

void PrimaryGeneratorAction::SetMaximumPhi(G4double val)
{
   if(val < fMinimumPhi) {
      G4cerr << "Maximum phi (" << val / deg << " degree) can't be smaller than minimum phi (" << fMinimumPhi / deg << " degree), leaving maximum phi at " << fMaximumPhi / deg << " degree)" << G4endl;
      return;
   }
   fMaximumPhi = val;
}

void PrimaryGeneratorAction::SetMinimumTheta(G4double val)
{
   if(val > fMaximumTheta) {
      G4cerr << "Minimum theta (" << val / deg << " degree) can't be larger than maximum theta (" << fMaximumTheta / deg << " degree), leaving minimum theta at " << fMinimumTheta / deg << " degree)" << G4endl;
      return;
   }
   fMinimumTheta = val;
}

void PrimaryGeneratorAction::SetMaximumTheta(G4double val)
{
   if(val < fMinimumTheta) {
      G4cerr << "Maximum theta (" << val / deg << " degree) can't be smaller than minimum theta (" << fMinimumTheta / deg << " degree), leaving maximum theta at " << fMaximumTheta / deg << " degree)" << G4endl;
      return;
   }
   fMaximumTheta = val;
}

void PrimaryGeneratorAction::GenerateKentuckyPrimaries(G4Event* anEvent)
{
   if(fVerbosityLevel > 1) {
      G4cout << __PRETTY_FUNCTION__ << ": fKentucky " << fKentucky << G4endl;   // NOLINT(cppcoreguidelines-pro-bounds-array-to-pointer-decay)
   }
   // we always use neutrons
   fParticleGun->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle("neutron"));

   // calculate the position in the gas cell (depending on the size of the gas cell)
   // pencil beam shape
   G4double rho   = sqrt(G4UniformRand()) * 5. * mm;
   G4double theta = G4UniformRand() * 2. * M_PI * radian;
   G4double x     = rho * std::cos(theta);
   G4double y     = rho * std::sin(theta);
   // uniform distribution over length of gas cell
   G4double z = -31. * mm / 2. + G4UniformRand() * 31. * mm;

   G4ThreeVector position = G4ThreeVector(x, y, z);   //in constructor

   fParticleGun->SetParticlePosition(position);

   // Get the direction and energy of the neutron from the Kentucky class
   fKentucky->DirectionAndEnergy(fParticleGun);

   if(fHistoManager->RecordGun()) {
      if(fVerbosityLevel > 0) {
         G4cout << __PRETTY_FUNCTION__ << ": setting beam parameters " << fParticleGun->GetParticleEnergy() << ", " << fParticleGun->GetParticleMomentumDirection().theta() << ", " << fParticleGun->GetParticleMomentumDirection().phi() << ", " << position.x() << ", " << position.y() << ", " << position.z() << ", from " << rho << ", " << theta << G4endl;   // NOLINT(cppcoreguidelines-pro-bounds-array-to-pointer-decay)
      }
      fHistoManager->BeamEnergy(fParticleGun->GetParticleEnergy());
      fHistoManager->BeamTheta(fParticleGun->GetParticleMomentumDirection().theta());
      fHistoManager->BeamPhi(fParticleGun->GetParticleMomentumDirection().phi());
      fHistoManager->BeamPos(position);
   }

   // fire gun
   fParticleGun->GeneratePrimaryVertex(anEvent);
}

void PrimaryGeneratorAction::GenerateAngularCorrelation(G4Event* anEvent)
{
   // first ("feeding") gamma ray is always isotropical
   // second ones direction depends on the fAngularCorrelation selected and the direction of the first gamma ray
   // position is always the origin

   fParticleGun->SetParticleDefinition(G4ParticleTable::GetParticleTable()->FindParticle("gamma"));

   // uniform disc shape distribution
   G4double rho   = sqrt(G4UniformRand()) * fBeamSpotRadius;
   G4double theta = G4UniformRand() * 2. * M_PI * radian;
   G4ThreeVector origin(rho * std::cos(theta), rho * std::sin(theta), 0.);
   fParticleGun->SetParticlePosition(origin);
   fParticleGun->SetParticleEnergy(fEnergyFeeding);

   theta          = std::acos(2. * G4UniformRand() - 1.) * radian;
   G4double phi   = G4UniformRand() * 2. * M_PI * radian;

   G4ThreeVector direction1(0., 0., 1.);
   direction1.setTheta(theta);
   direction1.setPhi(phi);

   fParticleGun->SetParticleMomentumDirection(direction1);
   fParticleGun->GeneratePrimaryVertex(anEvent);
   if(fVerbosityLevel > 0) {
      G4cout << __PRETTY_FUNCTION__ << ": created first gamma with energy " << fEnergyFeeding / keV << " keV, theta " << theta << ", and phi " << phi << G4endl;
   }

   // second gamma
   fParticleGun->SetParticleEnergy(fEnergyDraining);
   // quick and dirty method to get the distribution, i.e. select random theta, random y, check if y <= f(x)
   // all our functions are in the y-range of 0-2
   G4double newTheta = std::numeric_limits<G4double>::quiet_NaN();
   G4double tmpY = std::numeric_limits<G4double>::quiet_NaN();
   G4double wTheta = std::numeric_limits<G4double>::quiet_NaN();
   G4double newPhi = G4UniformRand() * 2. * M_PI * radian;
   // this will always evaluate at least once, since NaN > NaN returns false
   while(tmpY > wTheta) {
      newTheta = G4UniformRand() * M_PI * radian;
      tmpY     = G4UniformRand() * 2.;
      wTheta   = 0.;
      switch(fAngularCorrelation) {
      case AcType::Z0:
         // angle between the gammas should follow Z_0 = 1
         wTheta = 2.;   // we accept any random theta for Z_0
         break;
      case AcType::Z2:
         // angle between the gammas should follow Z_2 = 1 + P_2(cos(theta))
         // P_2(cos(theta)) = 1./2.*(3.*std::pow(cos(theta), 2) - 1.);
         wTheta = 1. + 1. / 2. * (3. * std::pow(std::cos(newTheta), 2) - 1.);
         break;
      case AcType::Z4:
         // angle between the gammas should follow Z_4 = 1 + P_4(cos(theta))
         // P_4(cos(theta)) = 1./8.*(35.*std::pow(cos(theta), 4) - 30.*std::pow(cos(theta), 2) + 3.);
         wTheta = 1. + 1. / 8. * (35. * std::pow(std::cos(newTheta), 4) - 30. * std::pow(std::cos(newTheta), 2) + 3.);
         break;
      default:
         std::cout << "Unknown angular correlation type " << static_cast<std::underlying_type_t<AcType>>(fAngularCorrelation) << ", only possible ones are " << static_cast<std::underlying_type_t<AcType>>(AcType::Z0) << ", " << static_cast<std::underlying_type_t<AcType>>(AcType::Z2) << ", and " << static_cast<std::underlying_type_t<AcType>>(AcType::Z4) << std::endl;
         exit(1);
      }
      wTheta *= std::sin(newTheta);
   }
   // we use that theta to define a new direction, then we rotate it with the old theta and phi
   G4ThreeVector direction2(std::sin(newTheta) * std::cos(newPhi), std::sin(newTheta) * std::sin(newPhi), std::cos(newTheta));
   direction2.rotateY(direction1.theta());
   direction2.rotateZ(direction1.phi());

   if(fHistoManager->RecordGun()) {
      fHistoManager->BeamEnergy(fEnergyFeeding);
      fHistoManager->BeamTheta(theta);
      fHistoManager->BeamPhi(phi);
      fHistoManager->BeamPos(direction2);
   }

   fParticleGun->SetParticleMomentumDirection(direction2);
   fParticleGun->GeneratePrimaryVertex(anEvent);
   if(fVerbosityLevel > 0) {
      G4cout << __PRETTY_FUNCTION__ << ": created second gamma with energy " << fEnergyDraining / keV << " keV, theta " << direction2.theta() << ", and phi " << direction2.phi() << G4endl;
      G4cout << __PRETTY_FUNCTION__ << ": gamma 1 theta " << direction1.theta() / deg << " (" << theta / deg << "), phi " << direction1.phi() / deg << " (" << phi / deg << "), gamma 2 theta " << direction2.theta() / deg << ", phi " << direction2.phi() / deg << ", angle " << direction1.angle(direction2) / deg << " (newTheta " << newTheta / deg << ", newPhi " << newPhi / deg << ")" << G4endl;
   }
   if(fDebugFile.is_open()) {
      fDebugFile << std::setw(12) << fEnergyFeeding / keV << " " << std::setw(12) << direction1.theta() / deg << " " << std::setw(12) << direction1.phi() / deg << " "
                 << std::setw(12) << fEnergyDraining / keV << " " << std::setw(12) << direction2.theta() / deg << " " << std::setw(12) << direction2.phi() / deg << " "
                 << std::setw(12) << direction1.angle(direction2) / deg << " " << std::setw(12) << newTheta / deg << " " << std::setw(12) << newPhi / deg << std::endl;
   }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
