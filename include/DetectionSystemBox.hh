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

#ifndef DETECTIONSYSTEMBOX_HH
#define DETECTIONSYSTEMBOX_HH

#include "G4ThreeVector.hh"
#include "G4Box.hh"
#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4AssemblyVolume;

class DetectionSystemBox {
public:
   DetectionSystemBox(G4double xLengthIn, G4double yLengthIn, G4double zLengthIn, G4double thicknessIn, G4String boxMat, G4ThreeVector boxColour);
   ~DetectionSystemBox();

   //    G4int Build(G4SDManager* mySDman);
   G4int Build();
   G4int PlaceDetector(G4LogicalVolume* expHallLog);

private:
   // Logical volumes
   G4LogicalVolume* fCellLog{nullptr};
   G4LogicalVolume* fSideNormXLog{nullptr};
   G4LogicalVolume* fSideNormYLog{nullptr};
   G4LogicalVolume* fSideNormZLog{nullptr};

   // Assembly volumes
   G4AssemblyVolume* fAssembly{nullptr};

   G4int fCopyNumber;

   G4double fXLength;
   G4double fYLength;
   G4double fZLength;
   G4double fThickness;

   G4String fCellMaterial;

   G4ThreeVector fCellColour;

   // private functions
   G4Box* BuildXNormalSide() const;
   G4Box* BuildYNormalSide() const;
   G4Box* BuildZNormalSide() const;

   G4int BuildXNormalVolumes();
   G4int BuildYNormalVolumes();
   G4int BuildZNormalVolumes();
};

#endif
