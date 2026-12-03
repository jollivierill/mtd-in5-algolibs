from mantid.simpleapi import config
import sys
sys.path.insert(0,"/home/ollivier/tmp/sandbox/algolibs/")
from reductionlib import reduce

scriptDir = os.path.dirname(os.path.abspath(__file__))
config.appendDataSearchDir("/net/serdon/i/263/in5/exp_7-03-283/rawdata/") # data
config.appendDataSearchDir("/net/serdon/i/262/in5/internalUse/rawdata/")  # vanadium
config["defaultsave.directory"] = os.path.join(scriptDir, "data/exampleA/")

reduce(
    sampleRuns="317129-317136",
    OutputLabels="Sample_noEC",
    Vanadium="307530-307532",
    eBin="-5.0, 0.025, 2.75",
    SaveNexusSQW=True,
    SaveNXSpe=True,
)
