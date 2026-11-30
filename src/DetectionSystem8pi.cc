#include "DetectorMessenger.hh"

#include "G4Material.hh"

#include "G4Tubs.hh"
#include "G4Cons.hh"
#include "G4Polyhedra.hh"
#include "G4Box.hh"
#include "G4Sphere.hh"
#include "G4LogicalVolume.hh"
#include "G4PVPlacement.hh"

#include "G4GeometryManager.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4SolidStore.hh"
#include "G4AssemblyVolume.hh"
#include "G4SubtractionSolid.hh"

#include "G4VisAttributes.hh"
#include "G4Colour.hh"

#include "DetectionSystem8pi.hh"

#include "G4SystemOfUnits.hh"   // new version geant4.10 requires units

//constructor suppressed

DetectionSystem8pi::~DetectionSystem8pi()
{
   delete fGermaniumBlockLog;
   delete fGermaniumDeadLayerLog;
   delete fGermaniumVacuumCoreLog;
   delete fLowerElectrodeMatElectrodeLog;
   delete fUpperElectrodeMatElectrodeLog;
   delete fInnerCage1Log;
   delete fInnerCage2Log;
   delete fInnerCage3Log;
   delete fInnerCage4Log;
   delete fInnerCageBottomLog;
   delete fInnerCageLidLog;
   delete fStructureMatCoolingRodLog;
   delete fElectrodeMatCoolingRodLog;
   delete fCoolingRodCoverLog;
   delete fCoolingRodCoverLidLog;
   delete fOuterCanSideLog;
   delete fOuterCanLidLog;
   delete fOuterCanBottomLog;
   delete fBerylliumWindowLog;
   delete fInnerBGOAnnulusLog;
   delete fStructureMatSheathLog;
   delete fOuterLowerBGOAnnulusLog;
   delete fOuterUpperBGOAnnulusLog;
   delete fLiquidN2Log;
   delete fLiquidN2SideLog;
   delete fLiquidN2LidLog;
   delete fLiquidN2BottomLog;
   delete fHevimetalLog;
   delete fAuxMatPlugLog;
   delete fAuxMatLayerLog;
}

G4int DetectionSystem8pi::Build()
{

   // Build assembly volumes
   fAssembly              = new G4AssemblyVolume();
   fAssemblyGe            = new G4AssemblyVolume();
   fAssemblyInnerBGO      = new G4AssemblyVolume();
   fAssemblyOuterLowerBGO = new G4AssemblyVolume();
   fAssemblyOuterUpperBGO = new G4AssemblyVolume();

   AddGermanium();

   AddGermaniumDeadLayer();

   AddGermaniumCore();
   //Add electrodeMat electrode inside germanium core

   AddElectrodeMatElectrode();
   //Add the inner structureMat cage around Ge crystal

   AddStructureMatCage();
   //Add inner structureMat can lids

   AddInnerStructureMatLids();
   //Add beryllium window

   AddStructureMatCoolingRod();
   //Add electrodeMat cooling rod section

   AddElectrodeMatCoolingRod();
   //Add the outer can

   AddBerylliumWindow();
   //Add structureMat cooling rod section

   AddOuterStructureMatCan();
   //add structureMat cover around cooling rod

   AddCoolingRodCover();
   //add structureMat sheath around inner BGO annulus

   AddStructureMatBGOSheath();
   //add inner BGO annulus around cooling rod

   AddInnerBGOAnnulus();
   //add outer BGO annulus

   AddOuterBGOAnnulus();
   //add liquid N2 cooling container

   AddLiquidN2Container();
   //add hevimetal collimator & core

   AddHevimetalCollimator();
   //Add AuxMat plug in Hevimetal collimator

   AddAuxMatPlug();
   //Add thin auxMat layer

   AddThinAuxMatLayer();
   //Add hevimetal and auxMat plug

   return 1;
}   //end ::Build

G4int DetectionSystem8pi::PlaceDetector(G4LogicalVolume* expHallLog, G4ThreeVector move, G4RotationMatrix* rotate, G4int detectorNumber) const
{
   //G4int detectorCopyID = 0;

   //G4int copyNumber = detectorCopyID + detectorNumber;

   fAssemblyGe->MakeImprint(expHallLog, move, rotate, detectorNumber);
   fAssemblyInnerBGO->MakeImprint(expHallLog, move, rotate, detectorNumber + (20 * 1));
   fAssemblyOuterLowerBGO->MakeImprint(expHallLog, move, rotate, detectorNumber + (20 * 2));
   fAssemblyOuterUpperBGO->MakeImprint(expHallLog, move, rotate, detectorNumber + (20 * 3));
   fAssembly->MakeImprint(expHallLog, move, rotate, detectorNumber + (20 * 4));

   return 1;
}

//Calculate a direction vector from spherical theta & phi components
G4ThreeVector DetectionSystem8pi::GetDirectionXYZ(G4double theta, G4double phi)
{
   G4double      x         = sin(theta) * cos(phi);
   G4double      y         = sin(theta) * sin(phi);
   G4double      z         = cos(theta);
   G4ThreeVector direction = G4ThreeVector(x, y, z);
   return direction;
}   //end ::end GetDirectionXYZ

//Add the germanium crystal
G4int DetectionSystem8pi::AddGermanium()
{
   //material
   G4Material* material = G4Material::GetMaterial("Germanium");
   if(material == nullptr) {
      G4cout << " ----> Material Germanium not found, cannot build the 8pi germanium! " << G4endl;
      return 0;
   }

   //vis attributes
   auto* germaniumBlockVisAtt = new G4VisAttributes(G4Colour(0.0, 0.5, 0.0));
   germaniumBlockVisAtt->SetVisibility(true);

   // germanium detector measurements
   G4double innerRadius = 0.0 * cm;
   G4double outerRadius = fCrystalOuterRadius;
   G4double halfLengthZ = fCrystalLength / 2.0;

   //primtive volume
   auto* germaniumBlock = new G4Tubs("germaniumBlock", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   // Cut Out Dead Layer! ///////////////////////////////
   //measurements
   G4double cutInnerRadius = 0.0 * cm;
   G4double cutOuterRadius = fCrystalInnerRadius + fDeadLayerThickness + fCutClearance;
   G4double cutHalfLengthZ = fCrystalLength / 2.0 - fHoleStartingDepth / 2.0 + fDeadLayerThickness / 2.0 + fCutClearance / 2.0;
   //primitive volume
   auto* cutGermaniumDeadLayer = new G4Tubs("cutGermaniumDeadLayer", cutInnerRadius, cutOuterRadius, cutHalfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //positioning
   G4double      cutZPosition = fHoleStartingDepth / 2.0 - fDeadLayerThickness / 2.0;
   G4ThreeVector moveCut      = G4ThreeVector(0, 0, cutZPosition);

   auto* germaniumBlockWithCavity = new G4SubtractionSolid("germaniumBlockWithCavity", germaniumBlock, cutGermaniumDeadLayer, nullptr, moveCut);
   ////////////////////////////////////////////////////////

   //positioning
   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fGermaniumBlockLog == nullptr) {
      fGermaniumBlockLog = new G4LogicalVolume(germaniumBlockWithCavity, material, "8piGermaniumBlockLog", nullptr, nullptr, nullptr);
      fGermaniumBlockLog->SetVisAttributes(germaniumBlockVisAtt);
   }

   //physical volume
   //  germaniumBlockPhys = new G4PVPlacement(rotate, move,
   //       "germaniumBlockPhys", germaniumBlockLog, expHallPhys,
   //       false, detectorNumber);

   fAssemblyGe->AddPlacedVolume(fGermaniumBlockLog, move, rotate);

   return 1;
}   //end ::end AddGermanium

//Add the germanium crystal dead layer
G4int DetectionSystem8pi::AddGermaniumDeadLayer()
{
   //material
   G4Material* material = G4Material::GetMaterial("Germanium");
   if(material == nullptr) {
      G4cout << " ----> Material Germanium not found, cannot build the germanium dead layer! " << G4endl;
      return 0;
   }

   //vis attributes
   auto* visAtt = new G4VisAttributes(G4Colour(0.0, 0.5, 0.0));
   visAtt->SetVisibility(true);

   //measurements
   G4double innerRadius = 0.0 * cm;
   G4double outerRadius = fCrystalInnerRadius + fDeadLayerThickness;
   G4double halfLengthZ = fCrystalLength / 2.0 - fHoleStartingDepth / 2.0 + fDeadLayerThickness / 2.0;
   //primitive volume
   auto* germaniumDeadLayer = new G4Tubs("germaniumDeadLayer", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   // Cut Out Vacuum Layer! ///////////////////////////////
   //measurements
   G4double cutInnerRadius = 0.0 * cm;
   G4double cutOuterRadius = fCrystalInnerRadius + fCutClearance;
   G4double cutHalfLengthZ = ((fCrystalLength - fHoleStartingDepth) + fCutClearance) / 2.0;

   //primitive volume
   auto* cutGermaniumVacuumCore = new G4Tubs("cutGermaniumVacuumCore", cutInnerRadius, cutOuterRadius, cutHalfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //positioning
   G4double      cutZPosition = fDeadLayerThickness / 2.0;
   G4ThreeVector moveCut      = G4ThreeVector(0, 0, cutZPosition);

   auto* germaniumDeadLayerWithCavity = new G4SubtractionSolid("germaniumDeadLayerWithCavity", germaniumDeadLayer, cutGermaniumVacuumCore, nullptr, moveCut);
   ////////////////////////////////////////////////////////

   //positioning
   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalLength / 2.0 - halfLengthZ + fCrystalDistFromOrigin;   // adjust for placement
   G4ThreeVector     move      = G4ThreeVector(0, 0, zPosition);

   //logical volume
   if(fGermaniumDeadLayerLog == nullptr) {
      fGermaniumDeadLayerLog = new G4LogicalVolume(germaniumDeadLayerWithCavity, material, "germaniumDeadLayerLog", nullptr, nullptr, nullptr);
      fGermaniumDeadLayerLog->SetVisAttributes(visAtt);
   }

   //physical volume
   //  germaniumDeadLayerPhys = new G4PVPlacement(0, move,
   //       germaniumDeadLayerLog, "germaniumDeadLayerPhys",  germaniumBlockLog,
   //       false, detectorNumber);

   fAssembly->AddPlacedVolume(fGermaniumDeadLayerLog, move, rotate);

   return 1;
}   //end ::end AddGermaniumDeadLayer

//Add the logical germanium crystal vacuum core
G4int DetectionSystem8pi::AddGermaniumCore()
{
   //material
   G4Material* material = G4Material::GetMaterial("Vacuum");
   if(material == nullptr) {
      G4cout << " ----> Material Vacuum not found, cannot build the germanium core! " << G4endl;
      return 0;
   }

   //vis attributes
   auto* visAtt = new G4VisAttributes(G4Colour(1.0, 1.0, 1.0));
   visAtt->SetVisibility(true);

   //measurements
   G4double innerRadius = 0.0 * cm;
   G4double outerRadius = fCrystalInnerRadius;
   G4double halfLengthZ = (fCrystalLength - fHoleStartingDepth) / 2.0;

   //primitive volume
   auto* germaniumVacuumCore = new G4Tubs("germaniumVacuumCore", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   // Cut Out ElectrodeMat Electrode! ///////////////////////////////
   //measurements
   G4double cutInnerRadius = 0.0 * cm;
   G4double cutOuterRadius = fElectrodeRadius + fCutClearance / 2.0;
   G4double cutHalfLengthZ = fCrystalLength / 2.0 - fHoleStartingDepth / 2.0 + fCutClearance / 2.0;
   //primitive volume
   auto* cutGermaniumVacuumCore = new G4Tubs("cutGermaniumVacuumCore", cutInnerRadius, cutOuterRadius, cutHalfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //positioning
   G4double      cutZPosition = 0.0;
   G4ThreeVector moveCut      = G4ThreeVector(0, 0, cutZPosition);

   auto* germaniumVacuumCoreWithCavity = new G4SubtractionSolid("germaniumVacuumCoreWithCavity", germaniumVacuumCore, cutGermaniumVacuumCore, nullptr, moveCut);
   ////////////////////////////////////////////////////////

   //positioning
   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   //G4double zPosition = fDeadLayerThickness/2.0 + fCrystalLength/2.0 - halfLengthZ + fCrystalDistFromOrigin; // adjust for placement
   G4double      zPosition = fCrystalLength / 2.0 - halfLengthZ + fCrystalDistFromOrigin;   // adjust for placement
   G4ThreeVector move      = G4ThreeVector(0, 0, zPosition);

   //logical volume
   if(fGermaniumVacuumCoreLog == nullptr) {
      fGermaniumVacuumCoreLog = new G4LogicalVolume(germaniumVacuumCoreWithCavity, material, "germaniumVacuumCoreLog", nullptr, nullptr, nullptr);
      fGermaniumVacuumCoreLog->SetVisAttributes(visAtt);
   }

   //physical volume
   //  germaniumVacuumCorePhys = new G4PVPlacement(0, move,
   //       germaniumVacuumCoreLog, "germaniumVacuumCorePhys", germaniumDeadLayerLog,
   //       false, detectorNumber);

   fAssembly->AddPlacedVolume(fGermaniumVacuumCoreLog, move, rotate);

   return 1;
}   //end ::end AddGermaniumCore

//Add the electrodeMat electrode inside the germanium crystal core
G4int DetectionSystem8pi::AddElectrodeMatElectrode()
{
   //material
   G4Material* material = G4Material::GetMaterial(fElectrodeMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fElectrodeMat << " not found, cannot build the electrode! " << G4endl;
      return 0;
   }

   //vis attributes
   auto* visAtt = new G4VisAttributes(G4Colour(0.75, 0.45, 0.2));
   visAtt->SetVisibility(true);

   //lower portion of electrodeMat electrode
   //measurements
   G4double innerRadius = 0.0 * cm;
   G4double outerRadius = fElectrodeRadius;
   G4double halfLengthZ = fCrystalLength / 2.0 - fHoleStartingDepth / 2.0;
   //primitive volume
   auto* lowerElectrodeMatCylinder = new G4Tubs("lowerElectrodeMatCylinder", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //positioning
   G4double lowerZPosition = fCrystalDistFromOrigin + fHoleStartingDepth / 2.0;   // check this! // adjust position

   //logical volume
   if(fLowerElectrodeMatElectrodeLog == nullptr) {
      fLowerElectrodeMatElectrodeLog = new G4LogicalVolume(lowerElectrodeMatCylinder, material, "lowerElectrodeMatElectrodeLog", nullptr, nullptr, nullptr);
      fLowerElectrodeMatElectrodeLog->SetVisAttributes(visAtt);
   }

   //upper portion of electrodeMat electrode
   //measurements
   halfLengthZ = fInnerCanExtendsPastCrystal / 2.0;

   //primitive volume
   auto* upperElectrodeMatCylinder = new G4Tubs("upperElectrodeMatCylinder", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //positioning
   G4double zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + halfLengthZ;

   //logical volume
   if(fUpperElectrodeMatElectrodeLog == nullptr) {
      fUpperElectrodeMatElectrodeLog = new G4LogicalVolume(upperElectrodeMatCylinder, material, "upperElectrodeMatElectrodeLog", nullptr, nullptr, nullptr);
      fUpperElectrodeMatElectrodeLog->SetVisAttributes(visAtt);
   }

   //position vector
   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4ThreeVector     moveLower = lowerZPosition * direction;
   G4ThreeVector     moveUpper = zPosition * direction;
   G4ThreeVector     moveNull  = G4ThreeVector(0, 0, 0);

   //physical volumes
   fAssembly->AddPlacedVolume(fLowerElectrodeMatElectrodeLog, moveLower, rotate);
   fAssembly->AddPlacedVolume(fUpperElectrodeMatElectrodeLog, moveUpper, rotate);

   return 1;
}   //end ::end AddElectrodeMatElectrode

//Add the cage directly around the germanium crystal
G4int DetectionSystem8pi::AddStructureMatCage()
{
   //material
   G4Material* material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fStructureMat << " not found, cannot build the structure cage! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   // innerCage measurements
   G4double innerRadius = fCrystalOuterRadius + fExtraClearance;   //clearance
   G4double outerRadius = innerRadius + fInnerCanThickness;
   G4double halfLengthZ = (fCrystalLength + fInnerCanExtendsPastCrystal) / 2.0;

   auto* innerCage1 = new G4Tubs("innerCage1", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, /*fDetailViewEndAngle*/ 15.0 * deg);
   auto* innerCage2 = new G4Tubs("innerCage2", innerRadius, outerRadius, halfLengthZ, 90.0 * deg, /*fDetailViewEndAngle*/ 15.0 * deg);
   auto* innerCage3 = new G4Tubs("innerCage3", innerRadius, outerRadius, halfLengthZ, 180.0 * deg, /*fDetailViewEndAngle*/ 15.0 * deg);
   auto* innerCage4 = new G4Tubs("innerCage4", innerRadius, outerRadius, halfLengthZ, 270.0 * deg, /*fDetailViewEndAngle*/ 15.0 * deg);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + fInnerCanExtendsPastCrystal / 2.0;
   G4ThreeVector     move      = zPosition * direction;

   //4 logical sides (quadrants)
   if(fInnerCage1Log == nullptr && fInnerCage2Log == nullptr && fInnerCage3Log == nullptr && fInnerCage4Log == nullptr) {
      fInnerCage1Log = new G4LogicalVolume(innerCage1, material, "innerCage1Log", nullptr, nullptr, nullptr);
      fInnerCage1Log->SetVisAttributes(visAtt);
      fInnerCage2Log = new G4LogicalVolume(innerCage2, material, "innerCage2Log", nullptr, nullptr, nullptr);
      fInnerCage2Log->SetVisAttributes(visAtt);
      fInnerCage3Log = new G4LogicalVolume(innerCage3, material, "innerCage3Log", nullptr, nullptr, nullptr);
      fInnerCage3Log->SetVisAttributes(visAtt);
      fInnerCage4Log = new G4LogicalVolume(innerCage4, material, "innerCage4Log", nullptr, nullptr, nullptr);
      fInnerCage4Log->SetVisAttributes(visAtt);
   }

   //4 physical sides
   fAssembly->AddPlacedVolume(fInnerCage1Log, move, rotate);
   fAssembly->AddPlacedVolume(fInnerCage2Log, move, rotate);
   fAssembly->AddPlacedVolume(fInnerCage3Log, move, rotate);
   fAssembly->AddPlacedVolume(fInnerCage4Log, move, rotate);

   //add bottom to innerCan
   innerRadius = /*0.0*mm*/ outerRadius - 2.0 * mm;   //2.0mm 'lip'
   halfLengthZ = fInnerCanThickness / 2.0;

   auto* innerCageBottom = new G4Tubs("innerCageBottom", innerRadius,
                                        outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   zPosition = fCrystalDistFromOrigin - fCrystalLength / 2.0 - halfLengthZ;
   move      = zPosition * direction;

   //logical volume
   if(fInnerCageBottomLog == nullptr) {
      fInnerCageBottomLog = new G4LogicalVolume(innerCageBottom, material, "innerCageBottomLog", nullptr, nullptr, nullptr);
      fInnerCageBottomLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fInnerCageBottomLog, move, rotate);

   return 1;
}   //end ::end AddInnerStructureMatCage

G4int DetectionSystem8pi::AddInnerStructureMatLids()
{
   //material
   G4Material* material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material StructureMat not found, cannot build the structure lids! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   //ring measurements
   G4double innerRadius = fStructureMatCoolingRodRadius;
   G4double outerRadius = fCrystalOuterRadius + fInnerCanThickness + fExtraClearance;   //extra clearance
   G4double halfLengthZ = fInnerCanLidThickness / 2.0;

   auto* lid = new G4Tubs("lid", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fInnerCanExtendsPastCrystal + halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fInnerCageLidLog == nullptr) {
      fInnerCageLidLog = new G4LogicalVolume(lid, material, "innerCageLidLog", nullptr, nullptr, nullptr);
      fInnerCageLidLog->SetVisAttributes(visAtt);
   }

   //place 1st lid
   fAssembly->AddPlacedVolume(fInnerCageLidLog, move, rotate);

   //separate 2 lids
   zPosition = zPosition + fInnerCanLidSeparation + fInnerCanLidThickness;
   move      = zPosition * direction;

   //place 2nd lid
   fAssembly->AddPlacedVolume(fInnerCageLidLog, move, rotate);

   return 1;
}   //end ::end AddInnerStructureMatLids

G4int DetectionSystem8pi::AddStructureMatCoolingRod()
{
   //material
   G4Material* material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fStructureMat << " not found, cannot build the cooling rod! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   //ring measurements
   G4double innerRadius = 0.0 * mm;
   G4double outerRadius = fStructureMatCoolingRodRadius;
   G4double halfLengthZ = (fOuterCanExtendsPastCrystal - fInnerCanExtendsPastCrystal) / 2.0;

   auto* coolingRod = new G4Tubs("coolingRod", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4double zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fInnerCanExtendsPastCrystal + halfLengthZ;

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fStructureMatCoolingRodLog == nullptr) {
      fStructureMatCoolingRodLog = new G4LogicalVolume(coolingRod, material, "structureMatCoolingRodLog", nullptr, nullptr, nullptr);
      fStructureMatCoolingRodLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fStructureMatCoolingRodLog, move, rotate);

   return 1;
}   //end ::end AddStructureMatCoolingRod

G4int DetectionSystem8pi::AddElectrodeMatCoolingRod()
{
   //material
   G4Material* material = G4Material::GetMaterial(fElectrodeMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fElectrodeMat << " not found, cannot build the cooling rod! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.75, 0.45, 0.2));
   visAtt->SetVisibility(true);

   //upper cooling rod measurements
   G4double innerRadius = 0.0 * mm;
   G4double outerRadius = fElectrodeMatCoolingRodRadius;
   G4double halfLengthZ = fElectrodeMatCoolingRodLength / 2.0;

   auto* coolingRod = new G4Tubs("coolingRod", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4double zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + halfLengthZ;

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fElectrodeMatCoolingRodLog == nullptr) {
      fElectrodeMatCoolingRodLog = new G4LogicalVolume(coolingRod, material, "electrodeMatCoolingRodLog", nullptr, nullptr, nullptr);
      fElectrodeMatCoolingRodLog->SetVisAttributes(visAtt);
   }

   //still need to add 'ring' section where structureMat rod penetrates electrodeMat rod

   fAssembly->AddPlacedVolume(fElectrodeMatCoolingRodLog, move, rotate);

   return 1;
}   //end ::end AddElectrodeMatCoolingRod

//Add the beryllium window in front of the crystal
G4int DetectionSystem8pi::AddBerylliumWindow()
{
   //material
   G4Material* material = G4Material::GetMaterial("Beryllium");
   if(material == nullptr) {
      G4cout << " ----> Material Beryllium not found, cannot build the beryllium window! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.0, 0.0));
   visAtt->SetVisibility(true);

   // beryllium window measurements
   G4double innerRadius = 0.0 * cm;
   G4double outerRadius = fOuterCanInnerRadius; /*crystalOuterRadius + fInnerCanThickness + fOuterCanDistFromInnerCan;*/
   G4double halfLengthZ = fBerylliumThickness / 2.0;

   auto* berylliumWindow = new G4Tubs("berylliumWindow", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin - (fCrystalLength / 2.0 + fBerylliumDistFromCrystal + halfLengthZ);
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fBerylliumWindowLog == nullptr) {
      fBerylliumWindowLog = new G4LogicalVolume(berylliumWindow, material, "berylliumWindowLog", nullptr, nullptr, nullptr);
      fBerylliumWindowLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fBerylliumWindowLog, move, rotate);

   return 1;
}   //end ::end AddBerylliumWindow

//Add the outer structureMat can around the germanium crystal
G4int DetectionSystem8pi::AddOuterStructureMatCan()
{
   //material
   G4Material* material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fStructureMat << " not found, cannot build the outer structure! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   // measurements
   G4double innerRadius = fInnerBGOOuterRadius + fInnerBGOClearance - fOuterCanThickness;
   G4double outerRadius = innerRadius + fOuterCanThickness;
   G4double halfLengthZ = fOuterCanLength / 2.0;

   auto* outerCanSide = new G4Tubs("outerCanSide", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + halfLengthZ - fCrystalLength / 2.0 - fBerylliumDistFromCrystal - fBerylliumThickness;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fOuterCanSideLog == nullptr) {
      fOuterCanSideLog = new G4LogicalVolume(outerCanSide, material, "outerCanSideLog", nullptr, nullptr, nullptr);
      fOuterCanSideLog->SetVisAttributes(visAtt);
   }

   //add physical outerCanSide
   fAssembly->AddPlacedVolume(fOuterCanSideLog, move, rotate);

   //add outer can lid
   innerRadius = fInnerBGOInnerRadius - fInnerBGOClearance - fOuterCanThickness;
   outerRadius = fOuterCanInnerRadius;
   halfLengthZ = fOuterCanThickness / 2.0;

   auto* outerCanLid = new G4Tubs("outerCanLid", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //logical volume
   if(fOuterCanLidLog == nullptr) {
      fOuterCanLidLog = new G4LogicalVolume(outerCanLid, material, "outerCanLidLog", nullptr, nullptr, nullptr);
      fOuterCanLidLog->SetVisAttributes(visAtt);
   }

   //place outerCanLid
   zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal - fOuterCanThickness + halfLengthZ;
   move      = zPosition * direction;

   fAssembly->AddPlacedVolume(fOuterCanLidLog, move, rotate);

   return 1;
}   //end ::end AddOuterStructureMatCan

G4int DetectionSystem8pi::AddCoolingRodCover()
{
   //material
   G4Material* material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material StructureMat not found, cannot build the cooling rod cover! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   //cooling rod cover measurements
   G4double innerRadius = fInnerBGOInnerRadius - fInnerBGOClearance - fOuterCanThickness;
   G4double outerRadius = innerRadius + fOuterCanThickness;
   G4double halfLengthZ = fElectrodeMatCoolingRodLength / 2.0;

   auto* coolingRodCover = new G4Tubs("coolingRodCover", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fCoolingRodCoverLog == nullptr) {
      fCoolingRodCoverLog = new G4LogicalVolume(coolingRodCover, material, "coolingRodCoverLog", nullptr, nullptr, nullptr);
      fCoolingRodCoverLog->SetVisAttributes(visAtt);
   }

   //place physical coolingRodCover
   fAssembly->AddPlacedVolume(fCoolingRodCoverLog, move, rotate);

   //cooling rod lid measurements
   innerRadius = innerRadius + fOuterCanThickness;
   outerRadius = fInnerBGOOuterRadius + fInnerBGOClearance;
   /*crystalOuterRadius + fInnerCanThickness + outerCanDistFromInnerCan;*/

   halfLengthZ = fOuterCanThickness / 2.0;

   auto* coolingRodCoverLid = new G4Tubs("coolingRodLid", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   //logical volume
   if(fCoolingRodCoverLidLog == nullptr) {
      fCoolingRodCoverLidLog = new G4LogicalVolume(coolingRodCoverLid, material, "coolingRodCoverLidLog", nullptr, nullptr, nullptr);
      fCoolingRodCoverLidLog->SetVisAttributes(visAtt);
   }

   //place upper physical coolingRodCoverLid
   zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + fElectrodeMatCoolingRodLength - halfLengthZ;
   move      = zPosition * direction;

   fAssembly->AddPlacedVolume(fCoolingRodCoverLidLog, move, rotate);

   return 1;
}   //end ::end AddCoolingRodCover

//Add the inner BGO annulus around the cooling rod
G4int DetectionSystem8pi::AddInnerBGOAnnulus()
{
   //material
   G4Material* material = G4Material::GetMaterial("BGO");
   if(material == nullptr) {
      G4cout << " ----> Material BGO not found, cannot build the inner BGO annulus! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.0, 0.0, 0.5));
   visAtt->SetVisibility(true);

   // measurements
   G4double innerRadius = fInnerBGOInnerRadius;
   G4double outerRadius = fInnerBGOOuterRadius;

   G4double halfLengthZ = fInnerBGOAnnulusLength / 2.0;

   auto* innerBGOAnnulus = new G4Tubs("innerBGOAnnulus", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + fInnerBGOClearance + halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fInnerBGOAnnulusLog == nullptr) {
      fInnerBGOAnnulusLog = new G4LogicalVolume(innerBGOAnnulus, material, "8piInnerBGOAnnulus", nullptr, nullptr, nullptr);
      fInnerBGOAnnulusLog->SetVisAttributes(visAtt);
   }

   fAssemblyInnerBGO->AddPlacedVolume(fInnerBGOAnnulusLog, move, rotate);

   return 1;
}   //end ::end AddInnerBGOAnnulus

//Add the outer structureMat sheath around the inner BGO annulus
G4int DetectionSystem8pi::AddStructureMatBGOSheath()
{
   //material
   G4Material* material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fStructureMat << " not found, cannot build the BGO sheath! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   // measurements
   G4double innerRadius = fInnerBGOOuterRadius + fInnerBGOClearance;
   G4double outerRadius = innerRadius + fOuterCanThickness;      //structureMatSheathThickness?
   G4double halfLengthZ = fElectrodeMatCoolingRodLength / 2.0;   //- fOuterCanThickness;

   auto* structureMatSheath = new G4Tubs("structureMatSheath", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fStructureMatSheathLog == nullptr) {
      fStructureMatSheathLog = new G4LogicalVolume(structureMatSheath, material, "structureMatSheathLog", nullptr, nullptr, nullptr);
      fStructureMatSheathLog->SetVisAttributes(visAtt);
   }

   //add physical outerCanSide
   fAssembly->AddPlacedVolume(fStructureMatSheathLog, move, rotate);

   return 1;
}   //end ::end AddStructureMatBGOSheath

//Add the outer BGO annulus around the detector
G4int DetectionSystem8pi::AddOuterBGOAnnulus()
{
   //material
   G4Material* material = G4Material::GetMaterial("BGO");
   if(material == nullptr) {
      G4cout << " ----> Material BGO not found, cannot build the BGO annulus! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.0, 0.0, 0.5));
   visAtt->SetVisibility(true);

   //BOTTOM (cone) portion of outer BGO
   // measurements
   G4double innerRadius      = fInnerBGOOuterRadius + fInnerBGOClearance + fOuterCanThickness + fOuterBGOClearance;
   G4double lowerOuterRadius = innerRadius + fOuterBGOBottomThickness;
   G4double upperOuterRadius = fOuterBGOTopOuterRadius;
   G4double halfLengthZ      = fOuterBGOTaperHeight / 2.0;

   auto* outerLowerBGOAnnulus = new G4Cons("outerLowerBGOAnnulus", innerRadius, lowerOuterRadius, innerRadius, upperOuterRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + halfLengthZ - fCrystalLength / 2.0 - fBerylliumDistFromCrystal - fBerylliumThickness - fOuterBGODisplacement;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fOuterLowerBGOAnnulusLog == nullptr) {
      fOuterLowerBGOAnnulusLog = new G4LogicalVolume(outerLowerBGOAnnulus, material, "8piOuterLowerBGOAnnulus", nullptr, nullptr, nullptr);
      fOuterLowerBGOAnnulusLog->SetVisAttributes(visAtt);
   }

   fAssemblyOuterLowerBGO->AddPlacedVolume(fOuterLowerBGOAnnulusLog, move, rotate);

   //UPPER (annulus) portion of outer BGO
   halfLengthZ = (fOuterBGOTotalLength - fOuterBGOTaperHeight) / 2.0;

   auto* outerUpperBGOAnnulus = new G4Tubs("outerUpperBGOAnnulus", innerRadius, upperOuterRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   zPosition = fCrystalDistFromOrigin + halfLengthZ + fOuterBGOTaperHeight - fCrystalLength / 2.0 - fBerylliumDistFromCrystal - fBerylliumThickness - fOuterBGODisplacement;
   move      = zPosition * direction;

   //logical volume
   if(fOuterUpperBGOAnnulusLog == nullptr) {
      fOuterUpperBGOAnnulusLog = new G4LogicalVolume(outerUpperBGOAnnulus, material, "8piOuterUpperBGOAnnulus", nullptr, nullptr, nullptr);
      fOuterUpperBGOAnnulusLog->SetVisAttributes(visAtt);
   }

   fAssemblyOuterUpperBGO->AddPlacedVolume(fOuterUpperBGOAnnulusLog, move, rotate);

   return 1;
}   //end ::end AddOuterBGOAnnulus

//Add the liquid N2 container at top of detector
G4int DetectionSystem8pi::AddLiquidN2Container()
{
   //material
   G4Material* material = G4Material::GetMaterial("LiquidN2");
   if(material == nullptr) {
      G4cout << " ----> Material LiquidN2 not found, cannot build the LN2 container! " << G4endl;
      return 0;
   }

   auto* N2VisAtt = new G4VisAttributes(G4Colour(0.0, 0.5, 0.5));
   N2VisAtt->SetVisibility(true);
   auto* visAtt = new G4VisAttributes(G4Colour(0.5, 0.5, 0.5));
   visAtt->SetVisibility(true);

   // measurements
   G4double innerRadius = 0;
   G4double outerRadius = fLiquidN2Radius - fOuterCanThickness;
   G4double halfLengthZ = (fLiquidN2Length - fOuterCanThickness * 2.0) / 2.0;

   auto* liquidN2 = new G4Tubs("liquidN2", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + fElectrodeMatCoolingRodLength + halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fLiquidN2Log == nullptr) {
      fLiquidN2Log = new G4LogicalVolume(liquidN2, material, "liquidN2Log", nullptr, nullptr, nullptr);
      fLiquidN2Log->SetVisAttributes(N2VisAtt);
   }

   //add physical liquid N2
   fAssembly->AddPlacedVolume(fLiquidN2Log, move, rotate);

   //material
   material = G4Material::GetMaterial(fStructureMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fStructureMat << " not found, cannot build the 8pi structure! " << G4endl;
      return 0;
   }

   //place structureMat container surrounding N2
   //bottom section
   innerRadius = fInnerBGOOuterRadius + fInnerBGOClearance + fOuterCanThickness;
   outerRadius = fLiquidN2Radius - fOuterCanThickness;
   halfLengthZ = fOuterCanThickness / 2.0;

   auto* liquidN2Bottom = new G4Tubs("liquidN2Bottom", innerRadius, outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + fElectrodeMatCoolingRodLength + halfLengthZ - fOuterCanThickness;

   move = zPosition * direction;

   //logical volume
   if(fLiquidN2BottomLog == nullptr) {
      fLiquidN2BottomLog = new G4LogicalVolume(liquidN2Bottom, material, "liquidN2BottomLog", nullptr, nullptr, nullptr);
      fLiquidN2BottomLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fLiquidN2BottomLog, move, rotate);

   //side section
   innerRadius = fLiquidN2Radius - fOuterCanThickness;
   outerRadius = fLiquidN2Radius;
   halfLengthZ = fLiquidN2Length / 2.0;

   auto* liquidN2Side = new G4Tubs("liquidN2Side", innerRadius,
                                     outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + fElectrodeMatCoolingRodLength + halfLengthZ - fOuterCanThickness;
   move      = zPosition * direction;

   //logical volume
   if(fLiquidN2SideLog == nullptr) {
      fLiquidN2SideLog = new G4LogicalVolume(liquidN2Side, material, "liquidN2SideLog", nullptr, nullptr, nullptr);
      fLiquidN2SideLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fLiquidN2SideLog, move, rotate);

   //top (lid) section
   innerRadius = 0;
   outerRadius = fLiquidN2Radius - fOuterCanThickness;
   halfLengthZ = fOuterCanThickness / 2.0;

   auto* liquidN2Lid = new G4Tubs("liquidN2Lid", innerRadius,
                                    outerRadius, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   zPosition = fCrystalDistFromOrigin + fCrystalLength / 2.0 + fOuterCanExtendsPastCrystal + fElectrodeMatCoolingRodLength + fLiquidN2Length + halfLengthZ - fOuterCanThickness * 2.0;

   move = zPosition * direction;

   //logical volume
   if(fLiquidN2LidLog == nullptr) {
      fLiquidN2LidLog = new G4LogicalVolume(liquidN2Lid, material, "liquidN2LidLog", nullptr, nullptr, nullptr);
      fLiquidN2LidLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fLiquidN2LidLog, move, rotate);

   return 1;
}   //end ::end AddLiquidN2Container

G4int DetectionSystem8pi::AddHevimetalCollimator()
{
   //material
   G4Material* material = G4Material::GetMaterial("Hevimetal");
   if(material == nullptr) {
      G4cout << " ----> Material Hevimetal not found, cannot build the hevimet collimator! " << G4endl;
      return 0;
   }

   auto* hevimetalVisAtt = new G4VisAttributes(G4Colour(0.25, 0.25, 0.25));
   hevimetalVisAtt->SetVisibility(true);

   // hevimetal measurements
   G4double frontTangentDist = fHevimetalFrontSideLength * tan(60.0 * deg) / 2.0;   //tangent distance to inner surface
   G4double rearTangentDist  = fHevimetalRearSideLength * tan(60.0 * deg) / 2.0;
   G4double halfLengthZ      = fHevimetalThickness / 2.0;

   G4double phiStart = 0.0 * deg;   //start angle
   G4double phiEnd     = fDetailViewEndAngle;
   G4int    numSide    = 6;                                     //number of sides => 6: normal hexagon
   G4int    numZPlanes = 2;                                     //number of Z planes
   std::array<G4double, 2> zPlane     = {{-halfLengthZ, halfLengthZ}};           //distance between Z planes
   std::array<G4double, 2> rInner     = {{0.0, 0.0}};                            //solid inside
   std::array<G4double, 2> rOuter     = {{frontTangentDist, rearTangentDist}};   //front face and rear face tangent distances

   auto* hevimetal = new G4Polyhedra("hevimetal", phiStart, phiEnd, numSide, numZPlanes, zPlane.data(), rInner.data(), rOuter.data());

   // Cut Out AuxMat Plug! ///////////////////////////////
   //Place a conical slice of auxMat in the hevimetal
   G4double innerRadiusNeg = 0.0 * cm;
   G4double outerRadiusNeg = fAuxMatPlugNegRadius + fCutClearance;   // 0.1*mm cut clearance
   G4double innerRadiusPos = 0.0 * cm;
   G4double outerRadiusPos = fAuxMatPlugPosRadius + fCutClearance;   // 0.1*mm cut clearance

   G4double newHalfLengthZ = (fHevimetalThickness + fCutClearance) / 2.0;   // 0.1*mm cut clearance

   auto* auxMatPlug = new G4Cons("auxMatPlug", innerRadiusNeg, outerRadiusNeg, innerRadiusPos, outerRadiusPos, newHalfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector moveCut(0, 0, 0);

   auto* hevimetalWithCavity = new G4SubtractionSolid("hevimetalWithCavity", hevimetal, auxMatPlug, nullptr, moveCut);
   ////////////////////////////////////////////////////////

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin - fCrystalLength / 2.0 - fBerylliumDistFromCrystal - fBerylliumThickness - fOuterBGODisplacement - halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fHevimetalLog == nullptr) {
      fHevimetalLog = new G4LogicalVolume(hevimetalWithCavity, material, "hevimetalLog", nullptr, nullptr, nullptr);
      fHevimetalLog->SetVisAttributes(hevimetalVisAtt);
   }

   fAssembly->AddPlacedVolume(fHevimetalLog, move, rotate);

   return 1;
}   //end ::end AddHevimetalCollimator

G4int DetectionSystem8pi::AddAuxMatPlug()
{
   //material
   G4Material* material = G4Material::GetMaterial(fAuxMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fAuxMat << " not found, cannot build the aux plug! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.75, 0.75, 0.75));
   visAtt->SetVisibility(true);

   //Place a conical slice of auxMat in the hevimetal
   G4double innerRadiusNeg = 0.0 * cm;
   G4double outerRadiusNeg = fAuxMatPlugNegRadius;
   G4double innerRadiusPos = 0.0 * cm;
   G4double outerRadiusPos = fAuxMatPlugPosRadius;

   G4double halfLengthZ = fHevimetalThickness / 2.0;

   auto* auxMatPlug = new G4Cons("auxMatPlug", innerRadiusNeg, outerRadiusNeg, innerRadiusPos, outerRadiusPos, halfLengthZ, 0.0 * deg, fDetailViewEndAngle);

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin - fCrystalLength / 2.0 - fBerylliumDistFromCrystal - fBerylliumThickness - fOuterBGODisplacement - halfLengthZ;

   //Nest the auxMat plug in the hevimetal
   G4ThreeVector move = zPosition * direction;   // check this!

   //logical volume
   if(fAuxMatPlugLog == nullptr) {
      fAuxMatPlugLog = new G4LogicalVolume(auxMatPlug, material, "auxMatPlugLog", nullptr, nullptr, nullptr);
      fAuxMatPlugLog->SetVisAttributes(visAtt);
   }

   G4ThreeVector moveNull = G4ThreeVector(0, 0, 0);

   fAssembly->AddPlacedVolume(fAuxMatPlugLog, move, rotate);

   return 1;
}   //end ::end AddAuxMatPlug

G4int DetectionSystem8pi::AddThinAuxMatLayer()
{
   //material
   G4Material* material = G4Material::GetMaterial(fAuxMat);
   if(material == nullptr) {
      G4cout << " ----> Material " << fAuxMat << " not found, cannot build the thin aux layer! " << G4endl;
      return 0;
   }

   auto* visAtt = new G4VisAttributes(G4Colour(0.75, 0.75, 0.75));
   visAtt->SetVisibility(true);

   // auxMat layer measurements
   G4double frontTangentDist = fAuxMatLayerFrontSideLength * tan(60.0 * deg) / 2.0;   //front tangent distance to edge
   G4double rearTangentDist  = fHevimetalFrontSideLength * tan(60.0 * deg) / 2.0;     //rear tangent distance to edge
   G4double halfLengthZ      = fAuxMatLayerThickness / 2.0;

   G4double phiStart = 0.0 * deg;   //start angle
   //G4double phiEnd = 360.0*deg;		//end angle
   G4double phiEnd     = fDetailViewEndAngle;
   G4int    numSide    = 6;                                     //number of sides => 6: normal hexagon
   G4int    numZPlanes = 2;                                     //number of Z planes
   std::array<G4double, 2> zPlane     = {{-halfLengthZ, halfLengthZ}};           //distance between Z planes
   std::array<G4double, 2> rInner     = {{0.0, 0.0}};                            //solid inside
   std::array<G4double, 2> rOuter     = {{frontTangentDist, rearTangentDist}};   //front face and rear face tangent distances

   auto* auxMatLayer = new G4Polyhedra("auxMatLayer", phiStart, phiEnd, numSide, numZPlanes, zPlane.data(), rInner.data(), rOuter.data());

   G4ThreeVector     direction = G4ThreeVector(0, 0, 1);
   auto*         rotate    = new G4RotationMatrix;
   G4double          zPosition = fCrystalDistFromOrigin - fCrystalLength / 2.0 - fBerylliumDistFromCrystal - fBerylliumThickness - fOuterBGODisplacement - fHevimetalThickness - halfLengthZ;
   G4ThreeVector     move      = zPosition * direction;

   //logical volume
   if(fAuxMatLayerLog == nullptr) {
      fAuxMatLayerLog = new G4LogicalVolume(auxMatLayer, material, "auxMatLayerLog", nullptr, nullptr, nullptr);
      fAuxMatLayerLog->SetVisAttributes(visAtt);
   }

   fAssembly->AddPlacedVolume(fAuxMatLayerLog, move, rotate);

   return 1;
}   //end ::end AddThinAuxMatLayer
