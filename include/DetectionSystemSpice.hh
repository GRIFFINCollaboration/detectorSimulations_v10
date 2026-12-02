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
// $Id: DetectorConstruction.hh,v 1.1 2010-10-18 15:56:17 maire Exp $
// GEANT4 tag $Name: geant4-09-04-patch-02 $
//
//

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......
//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo......

#ifndef DETECTIONSYSTEMSPICE_HH
#define DETECTIONSYSTEMSPICE_HH

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

#ifndef AL_COL
#define AL_COL 0.5, 0.5, 0.5
#endif
#define PEEK_COL 0.5, 0.5, 0.0

class DetectionSystemSpice {
public:
   DetectionSystemSpice();
   ~DetectionSystemSpice();

   //------------------------------------------------//
   // logical and physical volumes
   //------------------------------------------------//
   G4int BuildPlace(G4LogicalVolume* ExpHallLog);

private:
   G4LogicalVolume*              fDetectorMountLog{nullptr};
   G4LogicalVolume*              fAnnularClampLog{nullptr};
   std::vector<G4LogicalVolume*> fSiliLog;

   G4VPhysicalVolume* fDetectorMountPhys{nullptr};
   G4VPhysicalVolume* fAnnularClampPhys{nullptr};

   //--------------------------------------------------------//
   // SPICE physical properties
   // OBS: crystal properties are public, others are private
   //--------------------------------------------------------//
   G4String fWaferMaterial;
   G4String fDetectorMountMaterial;
   G4String fAnnularClampMaterial;

   // ----------------------------
   // Dimensions of Detector Mount
   // ----------------------------
   G4double fDetectorMountLength;
   G4double fDetectorMountWidth;
   G4double fDetectorMountThickness;
   G4double fDetectorMountInnerRadius;
   G4double fDetectorMountLipRadius;
   G4double fDetectorMountLipThickness;
   G4double fDetectorMountAngularOffset;
   G4double fDetectorToTargetDistance;
   G4double fDetectorThickness;

   // ---------------------------
   // Dimensions of Annular Clamp
   // ---------------------------
   G4double fAnnularClampThickness;
   G4double fAnnularClampLength;
   G4double fAnnularClampWidth;
   G4double fAnnularClampPlaneOffset;

   //-----------------------------
   // copy numbers
   //-----------------------------
   G4int fDetectorMountCopyNumber;
   G4int fAnnularClampCopyNumber;

   //-----------------------------//
   // parameters for the annular  //
   // planar detector crystal     //
   //-----------------------------//
   G4double fSiDetCrystalOuterDiameter;
   G4double fSiDetCrystalInnerDiameter;
   G4double fSiDetCrystalActiveInnerDiameter;
   G4double fSiDetCrystalActiveOuterDiameter;
   G4double fSiDetRingRadii;
   G4double fSiDetCrystalThickness;
   G4int    fSiDetRadialSegments;
   G4int    fSiDetPhiSegments;

   //-------------------------------//
   // parameters for the guard ring //
   //-------------------------------//
   G4double fSiDetGuardRingOuterDiameter;
   G4double fSiDetGuardRingInnerDiameter;

   //------------------------------------------------//
   // internal methods in Build()
   //------------------------------------------------//
   G4int BuildPlaceSiliconWafer(G4LogicalVolume* ExpHallLog);
   void  BuildDetectorMount();
   void  BuildAnnularClamps();
   void  PlaceDetectorMount(G4LogicalVolume* ExpHallLog);
   void  PlaceAnnularClamps(G4LogicalVolume* ExpHallLog);
};

#endif
