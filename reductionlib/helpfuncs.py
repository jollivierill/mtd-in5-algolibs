"""Helper functions for `reduce`.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

WARNING: Don't cal it "helperfunctions" since it already exsist in Mtd.

WARNING: Local lib for `reduce` alogorithms only
"""
from mantid.simpleapi import Integration, SumSpectra
# from mantid.api import NumericAxis
import numpy as np


def getTwoThetaEquatorial(ws):
    """
    getTwoThetaEquatorial(WS)

    Return the equatorial TwoTheta (in degrees) from 
    a Mtd workspace containing the instrument by averaging over the middle banks.

    This info migth be somewhere but can't find it ...

    -
    """
    if "PANTHER" in ws.run()['instrument.name'].value:
        idx = int(ws.run()['Detector.pixel_equatorial'].value)
        ang = []
        for ix in range(288):
            # dum = ws.detectorSignedTwoTheta(ws.getDetector(idx+ix*256)) * 180.0 / np.pi
            dum = np.rad2deg(ws.detectorSignedTwoTheta(ws.getDetector(idx+ix*256)))
            ang.append(dum)
    else:

        # On the full equatorial plane
        tube_first = 0
        tube_last = 256 * 32 * 12
        nrows = 32 * 12

        # Middle of detector 128 +/- 4 px = [124 - 132]
        ang = []
        for idx in range(tube_first, tube_last, 256):
            ang_dum = 0.0
            for ix in range(124, 132 + 1, 1):
                # ang_dum += ws.getDetector(idx + ix).getPhi() <-- is it usefull ?
                # ang_dum += (ws.detectorSignedTwoTheta(ws.getDetector(idx + ix)) * 180.0 / np.pi)
                ang_dum += np.rad2deg(ws.detectorSignedTwoTheta(ws.getDetector(idx + ix)))
            ang.append(ang_dum / 9.0)

    return np.array(ang)


def getDetectorHeightCm(ws):
    """
    getdetectorHeightCm(ws)

    get the detector bins heights in [cm] from the data.
    This assume the 256 bins effectively used vertically.

    -
    """

    NbBinHeight = 256
    dum = []
    for idx in range(NbBinHeight):
        dum.append(ws.detectorInfo().position(idx)[1])

    dum = np.array([x * 100.0 for x in dum])  # heights in [cm]

    return dum



def getRegionOfInterest(ws, ROIPhi=None, ROIHeight=None, Elastic=None):
    """
    getRegionOfInterest(ws, ROIPhi=None, ROIHeight=None)

    Cut a region of interst from the detector image.

    ROIPhi    = pix numbers (list min/max) in horizontal (idx now, angle later) []
    ROIHeight = pix number (list min/max) in vertical (idx now, height (cm) later ...) 
    Elastic: None if inelastic scans, Others if elastic wanted (default: None)

    Output: a Workspace 2D of 1 spectrum or a scalar if no ToF.

    """
    # # Or directly using the det, ID list. (Id list is the reverse of MaskDetector fct)
    x = getTwoThetaEquatorial(ws)
    y = getDetectorHeightCm(ws)
    idx = np.where((x >= ROIPhi[0]) & (x <= ROIPhi[1]))[0]
    idy = np.where((y >= ROIHeight[0]) & (y <= ROIHeight[1]))[0]

    DetectorIDs = np.zeros((384, 256))

    # Set the valid histograms (pix in the ROI)
    DetectorIDs[idx[0] : idx[-1], idy[0] : idy[-1]] = 1

    # Get the number of histograms in the ROI
    NbSpectraSummed = sum(DetectorIDs.flatten())

    # rename with detector idx
    if Elastic is not None:
        if ws.blocksize() > 1: ws=Integration(ws, OutputWorkspace=ws.name())

    DetectorIDs = ", ".join(np.argwhere(DetectorIDs.flatten())[:, 0].astype(str))
    wout = SumSpectra(ws, ListOfWorkspaceIndices=DetectorIDs)

    return wout, NbSpectraSummed

