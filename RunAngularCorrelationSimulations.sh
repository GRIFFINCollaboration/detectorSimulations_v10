#!/bin/bash

MaxThreads=10

usage() {\
   cat << EOF
Options for $0:
-f <E> or --feeding <E>:              feeding energy <E> in keV                     (required!)
-d <E> or --draining <E>:             draining energy <E> in keV                    (required!)
-n <#> or --number-of-events <#>:     number of events to simulate per distribution (default 1M)
-o <dir> or --output-directory <dir>: write results to directory <dir>              (default "AngularCorrelationSimulation")
-t <threads> or --threads <threads>:  number of threads to use,                     (default 1 per 1M events, up to ${MaxThreads})
-m <macro> or --macro <macro>:        run macro to use (minus the angular correlations and run beam command!) instead of the hard-coded one in this script

Note: Feeding and draining do not necessarily have to be the same order as in the nucleus, for the simulation there is no difference.
EOF
}

if [ $# -lt 4 ] ; then
   usage
   exit 1
fi

# More safety, by turning some bugs into errors.
set -o errexit -o pipefail -o noclobber -o nounset

# ignore errexit with `&& true`
getopt --test > /dev/null && true
if [[ $? -ne 4 ]]; then
   echo "I’m sorry, \"getopt --test\" failed in this environment."
   usage
   exit 1
fi

# option --output/-o requires 1 argument
LONGOPTS=feeding:,draining:,number-of-events:,output-directory:,threads:,macro:
OPTIONS=f:d:n:o:t:m:

# -temporarily store output to be able to check for errors
# -activate quoting/enhanced mode (e.g. by writing out “--options”)
# -pass arguments only via   -- "$@"   to separate them correctly
# -if getopt fails, it complains itself to stderr
PARSED=$(getopt --options=$OPTIONS --longoptions=$LONGOPTS --name "$0" -- "$@") || exit 2
# read getopt’s output this way to handle the quoting right:
eval set -- "$PARSED"

FeedingEnergy=0
DrainingEnergy=0
NofEvents=1000000
OutputDirectory="AngularCorrelationSimulation"
Threads=0
Macro=""

# now enjoy the options in order and nicely split until we see --
while true; do
    case "$1" in
        -f|--feeding)
            FeedingEnergy="$2"
            shift 2
            ;;
        -d|--draining)
            DrainingEnergy="$2"
            shift 2
            ;;
        -n|--number-of-events)
            NofEvents="$2"
            shift 2
            ;;
        -o|--output-directory)
            OutputDirectory="$2"
            shift 2
            ;;
         -t|--threads)
            Threads="$2"
            shift 2
            ;;
         -m|--macro)
            Macro="$2"
            shift 2
            ;;
        --)
            shift
            break
            ;;
        *)
            echo "Programming error for $1"
            exit 3
            ;;
    esac
done

if [ "${FeedingEnergy}" -eq 0 ] || [ "${DrainingEnergy}" -eq 0 ] ; then
   echo "Need at least a feeding and a draining energy"
   usage
   exit 1
fi

# if number of threads have not been set via command line, calculate them now
# 1 for 1M events or less, 2 for 1M to 10M events, otherwise 10
if [ "${Threads}" -le 0 ] ; then
   Threads=$((NofEvents / 1000000))
   if [ ${Threads} -le 0 ] ; then
      Threads=1
   fi
   if [ ${Threads} -gt ${MaxThreads} ] ; then
      Threads=${MaxThreads}
   fi
fi

# if Macro is not an absolute path, prepend the current working directory
if [ ! -z "${Macro}" ] ; then
   Macro="$(realpath "${Macro}")"
fi

# check if the output directory exists
if [ -e "${OutputDirectory}" ] ; then
   echo "${OutputDirectory} already exists, not overwriting it."
   exit 1
fi

# if we reach here, the output directory does not exist
mkdir -p "${OutputDirectory}"

# if OutputDirectory is not an absolute path, prepend the current working directory
OutputDirectory="$(realpath "${OutputDirectory}")"

echo "Writing to ${OutputDirectory} using ${Threads} threads"
echo "Feeding gamma-ray energy  = ${FeedingEnergy}"
echo "Draining gamma-ray energy = ${DrainingEnergy}"
echo "Number of events          = ${NofEvents}"

progName=$(basename "$0")
tmpDir=$(mktemp -d "${TMPDIR:-/tmp/}${progName}.XXXXXXXXXXXX")

cd "${tmpDir}"

# loop over the three distributions
for z in 0 2 4 ; do
   name="AC_${z}_${FeedingEnergy}keV_${DrainingEnergy}keV_${NofEvents}"
   if [ -z "${Macro}" ] ; then
   cat > "${name}.mac" << EOF
# ALWAYS SET THE PHYSICS LIST FIRST!
###################### PHYSICS LIST OPTIONS #############################################
/DetSys/phys/SelectPhysics emlivermore
/run/numberOfThreads ${Threads}
/run/initialize
/process/em/fluo true
/process/em/auger true
/process/em/pixe true

###################### GRIFFIN DETECTOR PROPERTIES ######################################
#SetCustomShieldsPresent 1 (include suppressors)
#SetCustomShieldsPresent 0 (do NOT include suppressors)
#SetCustomShieldsPresent -1 (only include side and back suppressors, ie. no extension)
#SetCustomRadialDistance 11 cm (leave this at 11 cm, even in back mode)
#SetCustomExtensionSuppressorLocation 0 (forward mode)
#SetCustomExtensionSuppressorLocation 1 (back mode)
#includeGriffinHevimet 0 (no)
#includeGriffinHevimet 1 (yes)
#########################################################################################
/DetSys/det/SetCustomShieldsPresent 1
/DetSys/det/SetCustomRadialDistance 11 cm
/DetSys/det/SetCustomExtensionSuppressorLocation 1
/DetSys/det/includeGriffinHevimet 1

/DetSys/det/SetCustomPosition 1 1 0
/DetSys/det/addGriffinCustomDetector 1
/DetSys/det/SetCustomPosition 2 2 0
/DetSys/det/addGriffinCustomDetector 2
/DetSys/det/SetCustomPosition 3 3 0
/DetSys/det/addGriffinCustomDetector 3
/DetSys/det/SetCustomPosition 4 4 0
/DetSys/det/addGriffinCustomDetector 4
/DetSys/det/SetCustomPosition 5 5 0
/DetSys/det/addGriffinCustomDetector 5
/DetSys/det/SetCustomPosition 6 6 0
/DetSys/det/addGriffinCustomDetector 6
/DetSys/det/SetCustomPosition 7 7 0
/DetSys/det/addGriffinCustomDetector 7
/DetSys/det/SetCustomPosition 8 8 0
/DetSys/det/addGriffinCustomDetector 8
/DetSys/det/SetCustomPosition 9 9 0
/DetSys/det/addGriffinCustomDetector 9
/DetSys/det/SetCustomPosition 10 10 0
/DetSys/det/addGriffinCustomDetector 10
/DetSys/det/SetCustomPosition 11 11 0
/DetSys/det/addGriffinCustomDetector 11
/DetSys/det/SetCustomPosition 12 12 0
/DetSys/det/addGriffinCustomDetector 12
/DetSys/det/SetCustomPosition 13 13 0
/DetSys/det/addGriffinCustomDetector 13
/DetSys/det/SetCustomPosition 14 14 0
/DetSys/det/addGriffinCustomDetector 14
/DetSys/det/SetCustomPosition 15 15 0
/DetSys/det/addGriffinCustomDetector 15
/DetSys/det/SetCustomPosition 16 16 0
/DetSys/det/addGriffinCustomDetector 16

/DetSys/app/add8piVacuumChamber
/DetSys/app/add8piVacuumChamberAuxMatShell 20 mm

/DetSys/app/addGriffinStructure 0

###################### VERBOSE LEVELS ###################################################
/control/verbose 1
/run/verbose 1
/event/verbose 0
/tracking/verbose 0

/DetSys/gun/BeamSpotRadius 5 mm
/Histo/FileName ${OutputDirectory}/${name}

###################### ANGULAR CORRELATION SETTINGS #####################################
/DetSys/gun/AngularCorrelation ${z} ${FeedingEnergy} ${DrainingEnergy}

###################### BEAM ON ##########################################################

/run/beamOn ${NofEvents}
EOF
   else
      cp "${Macro}" "${name}.mac"
      cat >> "${name}.mac" << EOF
/Histo/FileName ${OutputDirectory}/${name}

###################### ANGULAR CORRELATION SETTINGS #####################################
/DetSys/gun/AngularCorrelation ${z} ${FeedingEnergy} ${DrainingEnergy}

###################### BEAM ON ##########################################################

/run/beamOn ${NofEvents}
EOF
   fi
   # run simulation
   { time Griffinv10 "${name}.mac" ; } 2>&1 | tee "${name}.out"
done

# move the macros and log-files to the output directory
mv "${tmpDir}/"*.mac "${OutputDirectory}/" || true
mv "${tmpDir}/"*.out "${OutputDirectory}/" || true

echo "Results moved to ${OutputDirectory}"
