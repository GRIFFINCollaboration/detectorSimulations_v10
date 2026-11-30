#!/bin/bash

energypoints=(481.6935 553.8372 565.8473 975.651 1047.795 1059.805 1682.224 1754.367)
relint=(21709 6243 1568 100000 25989 6215 336 48)


Multiplier=1
## Change Multiplier to any integer to increase statistics based on time/precision 1-1000

rm -rf SourceTmp_*.root
# 
for ((i=0;i<${#energypoints[@]};++i));
do
	### Look at helpfile and spice.mac for full details

	### Dont change ###
   {
      echo "/run/initialize"
      echo "/process/em/fluo false"
      echo "/process/em/auger false"
      echo "/process/em/pixe false"
      echo "/DetSys/world/material Vacuum"
      echo "/DetSys/gun/particle e-"
      echo "/DetSys/gun/efficiencyEnergy ${energypoints[i]} keV"
      echo "/DetSys/gun/BeamSpot 0.5 mm"
      ### Dont change ###

      ### Select the desired options and the corresponding field file field
      echo "/DetSys/app/addSpiceTargetChamber MedEff"
      echo "/DetSys/world/TabMagneticField MagneticField3D.MED.TABLE -1 -45"
      #echo "/DetSys/world/TabMagneticField MagneticField3D.LOW.TABLE -1 -45"
      echo "/DetSys/det/addSpiceDetector"

      ### Standard disk source, thickness in mg/cm2
      echo "/DetSys/gun/position 0.0 0.0 -8.2 mm "

      counts=$((relint[i]*Multiplier))
      echo "/run/beamOn $counts"
   } > spiceauto.mac 

   #running the sim with macro created here
   ./Griffinv10 spiceauto.mac 

   mv g4out.root SourceTmp_"$i".root

done

rm -rf SPICESource.root
hadd SPICESource.root SourceTmp_*.root
cp SPICESource.root g4out.root
root  -b -l -q SpiceMiniSort.C
rm spiceauto.mac
rm g4out.root

