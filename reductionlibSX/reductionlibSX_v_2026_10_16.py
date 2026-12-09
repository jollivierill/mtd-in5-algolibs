"""

Reduction for IN5 single crystal data.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Updated version with Empty or equivalent subtraction

"""
from __future__ import absolute_import, division, print_function

import sys
sys.path.append("/nethome/tofhr/ollivier/Gits/mantid-scripts/IN5/Utils/")

import collections
from mantid.kernel import *
from mantid.simpleapi import *
import numpy as np
import os
import time
from scipy import constants

# __version__ = "2019.10.24"
# __version__ = "2021.10.24"
__version__ = "2026.10.16"
__path__ = "/home/tofhr/ollivier/Gits/mantid-scripts/IN5/algorithms/dev/singlextals/"


def reduceSX(
    Vanadium=None,
    ELPReferenceRun=None,
    OutputPrefix="sqw_",
    sampleRuns=None,
    emptyRuns=None,
    sampleTransmission=0.0,
    Offset=None,
    eBins=None,
    min2Theta=None,
    MaskThreshold=None,
    MaskedTubes=None,
    MaskWithVana=None,
    MaskFile=None,
    GroupBy=None,
    CheckEvery=None,
    FreeMemory=True,
    LogLevel=3
):


    """
    Reduce IN5 single crystal datasets.

    Parameters:
    ELPReferenceRun     - a calibration run (usually vanadium) as a string
    OutputLabels        - a strings prefixing the output file runs
    sampleRuns          - a list of sample runs as list format
    emptyRuns           - a single empty run or a list of empty runs corresponding to each sample run
    sampleTransmission  - a float [0-1] empty tramsission (default: 0) - use with emptyRuns
    saveNexus           - Removed: always save in nxsoe format
    eBins               - Enegry rebinning: eBins = 0.1, eBins = [-40, 0.1, 5.2], eBins = [Emin, de1, E1, de2, E2, ..., Emax], ...
    min2Theta           - Remove spectra below min2Theta (in |Phi| mode !)
    max2Theta           - Remove spectra above max2Theta ( --" -- the other mode is crap)
                          Better to apply a maskself.
    MaskThreshold       - If Value (single number), create a Mask with Value threshlod from the ELPReferenceRun to 
                          remove empty/background pixels (e.g., with the magnet(s)).
    MaskedTubes         - If other masked, e.g.,  noisy tubes, set the list of  tube number(s) here
    MaskWithVana        - default None, if Any value, apply the mask taken from DirectILLDiagnostic for the vanadium
    MaskFile            - if not None, Load a Mask file and apply it (file to be defined externally)
    GroupBy             - group pixels granularize) by NxN to reduce the reduction time and files sizes 
    CheckEvery          - period of waiting time before checking if a new file appeared (for automatic treatment)
    FreeMemory          - Erase sample workspaces for memory management (default: True)


    Example:

    samples = [str(i) for i in range(200270, 200330 + 1, 1)]
    # Empty scan 140 K
    emptys = ['200769-200775']


    rd.reduceSX(Vanadium=Vana, 
                ELPReferenceRun=ELPrefFiles, 
                OutputPrefix='sqw_', 
                sampleRuns=samples, 
                emptyRuns=emptys,
                sampleTransmission=0.75,
                Offset=Offset,
                eBins=binning, 
                FreeMemory=True)



    """
    # Set the logs on "Warning"
    ConfigService.setLogLevel(LogLevel) # aliased to `config`

    print("\nIN5 reduction version " + __version__ +
          "\n ---------------------------------------------")

    if Offset is None:
        print("\nWARNING: Offset not defined --> set to 0.0!\n")
        Offset = 0.0
    else:
        Offset = Offset - 180.0  # to comply with the Horace definition

    if eBins is None:
        print("\nERROR: eBins must be defined!\n")
        return

    # All fiels should appear as string lists, except ELP refence (str)
    ELPReferenceRun = _ensure_is_not_list(ELPReferenceRun)
    Vanadium = _ensure_is_not_list(Vanadium)
    sampleRuns = _ensure_is_list(sampleRuns)
    emptyRuns = _ensure_is_list(emptyRuns)
    sampleTransmission = _ensure_is_list(sampleTransmission)
    OutputPrefix = _ensure_is_not_list(OutputPrefix)

    # Check inputs are corrects and same length (if EC ==> sampleTransmission)
    if emptyRuns is not None: _validate_inputs(sampleRuns, emptyRuns, sampleTransmission)

    NormalisationType = "Normalisation Monitor"

    # Load vanadium
    print("Loading vanadium, files: {} ...".format(Vanadium))
    DirectILLCollectData(Run=Vanadium,
                         OutputWorkspace="Vanadium",
                         FlatBkgScaling=0,
                         EPPCreationMethod="EPP Method AUTO",
                         ElasticChannel="Elastic Channel AUTO",
                         OutputEPPWorkspace="Vanadium-epps",
                         OutputIncidentEnergyWorkspace="Vanadium-Ei",
                         )

    # Need mask for the backgrounds
    DirectILLDiagnostics(InputWorkspace="Vanadium",
                         ElasticPeakDiagnostics="Peak Diagnostics ON",
                         OutputWorkspace="mask",
                         EPPWorkspace="Vanadium-epps",
                         OutputReportWorkspace="diagnostics_report",
                         )

    # Get the elastic integral for vana normalisation
    DirectILLIntegrateVanadium(InputWorkspace="vanadium",
                               OutputWorkspace="Vanadium-integral",
                               EPPWorkspace="Vanadium-epps",)

    # Take a series of good set of files for the ELP reference
    # -----------------------------------------------------------
    print("Load files {} for reference ELP ...".format(ELPReferenceRun))
    DirectILLCollectData(Run=ELPReferenceRun,
                         OutputWorkspace="ELP_Ref_raw",
                         EPPCreationMethod="Fit EPP",
                         ElasticChannel="Fit Elastic Channel",
                         OutputElasticChannelWorkspace="ELP_Ref",
                         )

    # Create a Mask to apply on all data (MaskToApply)
    # -----------------------------------------------
    # Mask detector if:
    # Mask from the integral over ToF
    if MaskThreshold is not None:
        MaskToApply = Integration(mtd["ELP_Ref_raw"])
        MaskDetectorsIf(MaskToApply,
                        Operator="Less",
                        Value=MaskThreshold,
                        OutputWorkspace=MaskToApply,
                        )
        print("Will apply a Mask with threshold: {} ...".format(MaskThreshold))

    # Detector numbers start from  larges angles:
    # e.g., Noisy tube = 5th pannel from the large angles = 4*32 + 21 = 149
    # detector ID = 149*256 to 150*256 (38145-38400)
    # Pass a string of detectors IDs to MaskInstrument
    if MaskedTubes is not None:
        MaskToApply = Integration(mtd["ELP_Ref_raw"])
        MaskedTubes = _ensure_is_list(MaskedTubes)
        detID = ""
        for idx in MaskedTubes:
            detID += str(idx * 256) + "-" + str((idx + 1) * 256) + ", "
        detID = detID[:-2]
        # Create a Mask workspace to be used later (this could be made easier using maskdetector only)
        MaskInstrument(MaskToApply, DetectorIDs=detID, OutputWorkspace=MaskToApply)

    # use a fix Mask file obtained, e.g., from a vanadium 
    # Input: Name of instr. , Mask file
    if MaskFile is not None:
        MaskToApply = LoadMask("IN5", MaskFile)

    # --------------------------------------------------------------------------------------------------------------
    # Check if binning step is constant or variable
    # --------------------------------------------------------------------------------------------------------------
    NaturalBinning = False
    if len(eBins) == 1:
        if eBins == 0.0:  # [dE]
            NaturalBinning = True
    if len(eBins) == 3:  # [Emin, dE, Emax]
        if eBins[1] == 0.0:
            NaturalBinning = True

    # --------------------------------------------------------------------------------------------------------------
    # Get the list of steps for the rebining, if not constant,  all the same for the data.
    # --------------------------------------------------------------------------------------------------------------
    if NaturalBinning:
        # Convert to energy to get the enegy vector(s):
        ConvertUnits(InputWorkspace="ELP_Ref_raw",
                     outputWorkspace="ELP_Ref_raw-En",
                     EFixed=mtd["ELP_Ref_raw"].run().getProperty("Ei").value,
                     Target="DeltaE",
                     EMode="Direct",
                     AlignBins=False,
                     )

        # Take a energy vector (does almost not matter where)
        E = mtd["ELP_Ref_raw-En"].dataX(10000)
        if len(eBins) == 3:
            E = E[np.where((E >= eBins[0]) & (E <= eBins[2]))]

        if len(eBins) == 3:
            print("Energy binning in energy in range [{}, {}] in natural energy steps ...".format(eBins[0], eBins[2]))
        if len(eBins) == 1:
            print("Energy binning in energy in range [{}, {}] in natural energy steps ...".format(min(E), max(E)))

        # Create the enegy steps
        dE = np.gradient(E)
        eBins = [[x, y] for x, y in zip(E, dE)]
        eBins = [item for sublist in eBins for item in sublist]
        eBins = eBins[:-1]

    else:
        if len(eBins) == 3:
            print("Energy binning in energy in range [{}, {}] by step of {} meV ...".format(eBins[0], eBins[2], eBins[1]))
        if len(eBins) == 1:
            print("Energy binning in energy full range by step of {} meV ...".format(eBins))

    # Group pixels NxN to speed up the reduction, declare the grouping once
    # WARNING: Thios version is linear only , not the NxN
    if GroupBy is not None:
        if GroupBy % 2 == 0: 
            grouping_pattern = _grouping_indices(block_size=8)
        else:
            print(f"Pixels grouping: {GroupBy},  wrong grouping size, should be % 2.")
            GroupBy = None
        


    # ------------------------------------------
    # Main loop for reduction
    #
    # Process individually all files
    # ------------------------------------------
    if CheckEvery is not None:
        before = sorted([f for f in os.listdir(_path_to_watch())])

    for idx, (sam, trans) in enumerate(zip(sampleRuns, sampleTransmission)):

        if CheckEvery is not None:
            while True:
                after = sorted([f for f in os.listdir(_path_to_watch())])
                added = [f for f in after if not f in before]
                if added:
                    print("File(s) {}  has(ve) been added.".format(
                        ", ".join(added)))
                    sam = after[-2].split(".")[0]
                    print("Start processing file {} ...".format(sam))
                    break
                else:
                    lastFile = after[-1].split(".")[0]
                    print(f"Last file was {lastFile}, no new file, back to sleep for {CheckEvery} s ...")
                    time.sleep(CheckEvery)

        # Load sample
        # -----------------------
        print(f"\nLoad sample file(s) {sam} ...")
        DirectILLCollectData(Run=sam,
                             OutputWorkspace=sam + "-raw",
                             ElasticChannelWorkspace="ELP_Ref")  # Uses a reference ELP different from the sample

        # Empty cell (with ref. ELP)
        if all(x is not None for x in emptyRuns): 
            # When all the same `empty`, load only once to spare time
            if (all(x == emptyRuns[0] for x in emptyRuns)) and idx == 0:
                print(f"Load empty run(s) {emptyRuns[idx]} for all sample files ...")
                DirectILLCollectData(Run=emptyRuns[idx],
                                     OutputWorkspace="EC",
                                     Normalisation=NormalisationType,
                                     FlatBkgScaling=0,
                                     ElasticChannelWorkspace="ELP_Ref")
            elif not all(x is not None for x in emptyRuns):
                print(f"Load empty file: {emptyRuns[idx]} for sample file {sam} ...")
                DirectILLCollectData(Run=emptyRuns[idx],
                                     OutputWorkspace="EC",
                                     Normalisation=NormalisationType,
                                     FlatBkgScaling=0,
                                     ElasticChannelWorkspace="ELP_Ref")
                
            print(f"Subtract an Empty or equiv. with transmission (files: {emptyRuns[idx]}) T = {trans} ...")

            DirectILLApplySelfShielding(InputWorkspace=sam + "-raw",
                                        OutputWorkspace=sam + "-raw",
                                        EmptyContainerWorkspace="EC",
                                        EmptyContainerScaling=trans)


            # Wed Mar 23 17:07:25 CET 2022: Mtd ver. 6.3.20220322.955
            # 'DirectILLApplySelfShielding' leaves an uncleaned WS named: 
            # (see below)

        # Apply Mask if defined
        if (MaskThreshold is not None) or (MaskedTubes is not None) or (MaskFile is not None):
            MaskDetectors(sam + "-raw", MaskedWorkspace=MaskToApply)
        elif MaskWithVana is not None:
            print("\n Mask with vanadium mask from DirectILLDiagnostic ...\n")
            # Mask defined with the vana from `Diagnostic`
            MaskDetectors(sam + "-raw", MaskedWorkspace="mask")

        if min2Theta is not None:
            MaskAngle(Workspace=sam + "-raw", MinAngle=0, MaxAngle=min2Theta)

        # if MaskThreshold is not None:
        #     MaskDetectors(sam + "-raw", MaskedWorkspace=MaskToApply)
        # elif MaskedTubes is not None:
        #     MaskDetectors(sam + "-raw", MaskedWorkspace=MaskToApply)
        # elif MaskWithVana is not None:
        #     print("\n Mask with vanadium mask from DirectILLDiagnostic ...\n")
        #     # Mask defined with the vana
        #     MaskDetectors(sam + "-raw", MaskedWorkspace="mask")
        # elif MasFile is not None:
        #     MaskDetectors(sam + "-raw", MaskedWorkspace=MaskToApply)



        # Normalise to vanadium integral
        Divide(LHSWorkspace=sam + "-raw",
               RHSWorkspace="Vanadium-integral",
               OutputWorkspace=sam + "-vnormed",
               )

        Omega = mtd[sam + "-raw"].run().getProperty("SRot.value").value
        Psi = Offset - Omega

        print("Processing {} at Psi = {:.2f} (Om = {:.2f}) ...".format(sam, Psi, Omega))

        # Convert to energy
        ConvertUnits(InputWorkspace=sam + "-vnormed",
                     outputWorkspace=sam + "-En",
                     EFixed=mtd[sam + "-raw"].run().getProperty("Ei").value,
                     Target="DeltaE",
                     EMode="Direct",
                     AlignBins=False,
                     )

        # Rebin in energy (SaveNXSPE require a single vector of energies for all pixels)
        Rebin(sam + "-En", outputWorkspace=sam + "-rebin", Params=eBins)

        # Are missing here (see DirectILLReduction):
        # CorrectKiKf <-- necessary ? Don't see difference with Lamp treated data
        # DetectorEfficiencyCorUser
        #  ConvertToDistribution (???)
        #

        # Group NxN at the end of the process
        if GroupBy is not None:
            print(f"Grouping detector pixels by {GroupBy}x{GroupBy} ...")
            GroupDetectors(
                    InputWorkspace=sam + "-rebin",
                    OutputWorkspace=sam + "-rebin",
                    Behaviour='Average',
                    GroupingPattern=grouping_pattern)

        # Save in nxspe format (if file exist delete before writting)
        try:
            print(f"Save in: spe/{OutputPrefix}{sam}.nxspe")
            os.remove("spe/" + OutputPrefix + sam + ".nxspe")
        except OSError:
            pass

        SaveNXSPE(sam + "-rebin", OutputPrefix + sam + ".nxspe", Psi=Psi)

        # Delete selected workspaces for memory space?
        if FreeMemory:
            DeleteWorkspace(sam + "-raw")
            DeleteWorkspace(sam + "-vnormed")
            DeleteWorkspace(sam + "-En")
            DeleteWorkspace(sam + "-rebin")

            # 'DirectILLApplySelfShielding' leaves an uncleanned internal WS (Mtd nightbuild, ver. 6.3.20220322.955)
            try:
                DeleteWorkspace('__' + sam + "-raw" + '_rebinned_EC_')
            except:
                pass


    # --------------------------------------------------------------

def _ensure_is_list(o):
    """
    If o is not a string but still an iterable, return it as is, otherwise put it in a list.
    This is a private function, not meant to be used outside this module.

    Parameters:
    o - an object to convert to a list

    """
    # WARNING: `Iterable` has moved to collections.abc in  py 3.10 !
    if sys.version_info.minor >= 10:
        if isinstance(o, str) or not isinstance(o, collections.abc.Iterable):  o = [o]
    else:
        if isinstance(o, str) or not isinstance(o, collections.Iterable):  o = [o]

    return o


def _ensure_is_not_list(o):
    """
    If o is a string but still an iterable, return it as is, otherwise unlist it.

    Parameters:
    o - an object to convert to a list

    """
    if isinstance(o, list):
        print("WARNNING: Reference ELP is a list, taking first element.")
        o = o[0]
    return o


def _path_to_watch():
    this_path = os.getcwd()
    exp_path = "/".join(this_path.split("/")[:-1])
    return exp_path + "/rawdata/"


def _validate_inputs(sampleRuns, emptyRuns, sampleTransmission):
    """
    (private) Validate inputs for the reduce() function.

    Parameters:
    sampleRuns  - a list of sample runs
    emptyRuns   - an empty run or a list of runs corresponding to the sample runs
    sampleTrans - a list of sample transmission (to use with `emptyRuns`)

    -
    """
    if emptyRuns is not None:
        # WARNING: `Iterable` has moved to collections.abc in  py 3.10 !
        if sys.version_info.minor >= 10:
            if (isinstance(emptyRuns, collections.abc.Iterable) and len(emptyRuns) > 1 and len(sampleRuns) != len(emptyRuns)):
                raise RuntimeError("The number of sample runs and empty runs does not match.")
        else:
            if (isinstance(emptyRuns, collections.Iterable) and len(emptyRuns) > 1 and len(sampleRuns) != len(emptyRuns)):
                raise RuntimeError("The number of sample runs and empty runs does not match.")

    if len(emptyRuns) == 1: emptyRuns *= len(sampleRuns)
    sampleTransmission = _ensure_is_list(sampleTransmission)
    if len(sampleTransmission) == 1: sampleTransmission *= len(sampleRuns)
    if (len(sampleTransmission) > 1 and  len(sampleTransmission) != len(sampleRuns)):
        raise RuntimeError("Nb **sample transmission** values and nb sample+EC runs does not match.")


def _print_message(message, color):
    """ 
    Print the message according to color on the terminal

    Available colors are:
    'header'
    'blue'
    'cyan'
    'green'
    'yellow'
    'warning'
    'red'
    'error
    'fail'
    'bold'
    'underline'

    Example:

    _print_message(f"This {rot:.3f} ...", "green")


    WARNING: This works nicelly in terminal but not in the `mtd` message box ...

    -
    """

    cols = {'header': '\033[95m', 'blue': '\033[94m', 'cyan': '\033[96m',
            'green': '\033[92m', 'yellow': '\033[93m', 'warning': '\033[93m',
            'red': '\033[91m', 'error': '\033[91m', 'fail': '\033[91m',
            'bold': '\033[1m', 'underline': '\033[4m'}

    print('\n' + f"{cols[color]}" + message + '\033[0m' + '\n')


def _grouping_indices(block_size=2):
    """ Produce the indices for grouping a NxM matrix by n x n if n divide N and M """
    Nrow,Ncol = 384,256
    index_matrix = np.arange((Nrow * Ncol)).reshape(Nrow,Ncol)
    groups = (
        index_matrix
        .reshape(Nrow // block_size, block_size, Ncol // block_size, block_size)
        .transpose(0, 2, 1, 3)
        .reshape(Nrow // block_size, Ncol// block_size, block_size**2)
    )
    return ','.join(['+'.join(([str(z) for z in y])) for x in groups for y in x])
