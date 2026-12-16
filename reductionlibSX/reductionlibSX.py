"""Reduction workflow for IN5 single-crystal (rotation scan) data.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Each sample run of a rotation scan is reduced on its own and saved as one
NXSPE file, ready for Horace or MSlice. The sample rotation angle ``Psi`` of
each file is taken from the ``SRot`` motor log and the user ``Offset``.

The :func:`reduceSX` function preserves the historical entry point used by
existing reduction scripts. The implementation lives in :class:`IN5SXReducer`,
which separates input validation, the shared reference measurements
(vanadium, elastic-peak reference, detector mask, energy grid), the
per-sample processing and the output. Mantid is imported only when a
reduction starts, so the module, its input validation and its documentation
remain usable outside a Mantid session.

Processing of one sample run ``M``::

    load M on the elastic channel of the ELP reference
    M <- M - T * EC                         (only with emptyRuns)
    mask detectors                          (threshold, tubes, file, vanadium, 2theta)
    M <- M / vanadium integral
    convert TOF -> energy transfer, rebin on the common energy grid
    group pixels N x N                      (only with GroupBy)
    save <OutputPrefix><run>.nxspe with Psi = (Offset - 180) - SRot
"""

from dataclasses import dataclass
import ctypes
import importlib
import math
import numbers
import os
import re
import sys
import threading
import time
from typing import Any, Callable, List, Optional, Sequence, Tuple

import numpy as np


__version__ = "2026.12.16"

__all__ = [
    "SXReductionOptions",
    "IN5SXReducer",
    "EnergyBinning",
    "RawDataWatcher",
    "reduceSX",
    "pixel_grouping_pattern",
    "tube_detector_ids",
    "release_unused_memory",
]


# IN5 detector: 384 tubes of 256 pixels. Workspace index i holds detector ID
# i + 1, tube after tube, starting from the largest scattering angles.
IN5_TUBES = 384
IN5_PIXELS_PER_TUBE = 256
IN5_PIXELS = IN5_TUBES * IN5_PIXELS_PER_TUBE

# Horace measures Psi from the opposite direction of the IN5 rotation table.
HORACE_OFFSET_SHIFT = 180.0

# Spectrum whose energy bins define the "natural" energy grid. All spectra
# have nearly the same bins; this one is in the middle of the detector.
NATURAL_BINNING_SPECTRUM = 10000

NORMALISATION = "Normalisation Monitor"


@dataclass
class SXReductionOptions:
    """Options for one IN5 single-crystal reduction batch.

    Field names intentionally match the legacy :func:`reduceSX` argument
    names, so existing scripts keep working while the configuration is
    collected in one object. See :func:`reduceSX` for the meaning of each
    option.
    """

    Vanadium: Any = None
    ELPReferenceRun: Any = None
    OutputPrefix: str = "sqw_"
    sampleRuns: Any = None
    emptyRuns: Any = None
    sampleTransmission: Any = None
    Offset: Optional[float] = None
    eBins: Any = None
    min2Theta: Optional[float] = None
    MaskThreshold: Optional[float] = None
    MaskedTubes: Any = None
    MaskWithVana: Any = None
    MaskFile: Optional[str] = None
    GroupBy: Optional[int] = None
    CheckEvery: Optional[float] = None
    FreeMemory: bool = True
    LogLevel: int = 3
    max2Theta: Optional[float] = None
    WatchDirectory: Optional[str] = None


@dataclass(frozen=True)
class SampleJob:
    """One sample run to reduce, with its (optional) empty container."""

    run: Optional[str]  # None: next new file of the watched directory
    empty: Optional[str]
    transmission: Optional[float]


class EnergyBinning:
    """Energy-transfer grid of the output files (meV).

    Accepted forms of ``eBins`` (a number, a sequence or a comma-separated
    string, as for Mantid's ``Rebin``):

    * ``dE``: constant step over the full range of the data;
    * ``[Emin, dE, Emax]``, or more generally
      ``[E0, dE1, E1, dE2, E2, ..., En]``: steps between boundaries;
    * ``0`` or ``[Emin, 0, Emax]``: "natural" binning, i.e. the energy bins
      that the TOF channels of the ELP reference give, over the full range
      or within ``[Emin, Emax]``.

    Every sample is rebinned on the same grid, as ``SaveNXSPE`` stores a
    single energy axis for all detectors.
    """

    def __init__(self, value: Any):
        self.params = self._parse(value)

    @staticmethod
    def _parse(value: Any) -> Tuple[float, ...]:
        if value is None:
            raise ValueError(
                "eBins must be defined: a step dE, [Emin, dE, Emax], or "
                "[Emin, 0, Emax] for the natural binning."
            )
        if isinstance(value, str):
            items = [item for item in re.split(r"[,\s]+", value.strip()) if item]
        elif isinstance(value, numbers.Real):
            items = [value]
        else:
            items = list(value)
        try:
            params = tuple(float(item) for item in items)
        except (TypeError, ValueError):
            raise ValueError(f"eBins must contain numbers only, got {value!r}.") from None

        if len(params) == 0 or len(params) % 2 == 0:
            raise ValueError(
                f"eBins must have 1 or an odd number of values "
                f"([E0, dE1, E1, ..., En]), got {len(params)}."
            )
        if not all(math.isfinite(param) for param in params):
            raise ValueError(f"eBins values must be finite, got {params}.")

        boundaries, steps = params[0::2], params[1::2]
        if len(params) > 1 and any(b >= a for a, b in zip(boundaries[1:], boundaries)):
            raise ValueError(f"eBins boundaries must increase, got {boundaries}.")
        is_natural = (len(params) == 1 and params[0] == 0.0) or (
            len(params) == 3 and params[1] == 0.0
        )
        if not is_natural and 0.0 in (steps if len(params) > 1 else params):
            raise ValueError(
                "A zero eBins step is only allowed for the natural binning: "
                "eBins=0 or eBins=[Emin, 0, Emax]."
            )
        return params

    @property
    def is_natural(self) -> bool:
        """True when the bins follow the TOF channels of the ELP reference."""
        return (len(self.params) == 1 and self.params[0] == 0.0) or (
            len(self.params) == 3 and self.params[1] == 0.0
        )

    def describe(self) -> str:
        """One-line description for the reduction log."""
        params = self.params
        if self.is_natural:
            where = "full range" if len(params) == 1 else f"range [{params[0]:g}, {params[2]:g}] meV"
            return f"natural energy steps of the ELP reference, {where}"
        if len(params) == 1:
            return f"full range by steps of {params[0]:g} meV"
        if len(params) == 3:
            return f"range [{params[0]:g}, {params[2]:g}] meV by steps of {params[1]:g} meV"
        return f"variable steps {list(params)}"

    def natural_params(self, edges: Sequence[float]) -> List[float]:
        """Return ``Rebin`` parameters reproducing the given bin edges.

        ``edges`` are the energy bin edges of one reference spectrum. With
        ``[Emin, 0, Emax]`` only the edges inside that range are kept. Each
        step is the exact distance between two edges, so ``Rebin`` gives one
        output bin per kept channel, with exactly these edges.
        """
        edges = np.asarray(edges, dtype=float)
        edges = edges[np.isfinite(edges)]
        if len(self.params) == 3:
            low, high = self.params[0], self.params[2]
            edges = edges[(edges >= low) & (edges <= high)]
        if edges.size < 2:
            raise ValueError(
                f"Natural binning: fewer than 2 energy bin edges in {self.describe()}."
            )
        steps = np.diff(edges)
        if np.any(steps <= 0.0):
            raise ValueError("Natural binning: the reference energy edges do not increase.")
        params = np.empty(2 * edges.size - 1)
        params[0::2] = edges
        params[1::2] = steps
        return params.tolist()


class RawDataWatcher:
    """Wait for new raw data files, for the reduction during a measurement.

    A raw file is written while it is being measured, so the newest file of
    the directory is never processed: a run is ready once a newer one exists.
    The runs complete when the watcher is created are considered already
    processed; the run being measured at that time is the first one
    returned, once it completes. Ready runs are returned in run-number order,
    each exactly once.
    """

    FILE_PATTERN = re.compile(r"^(\d+)\.nxs$")

    def __init__(
        self,
        directory: str,
        period: float,
        sleep: Callable[[float], None] = time.sleep,
    ):
        if not os.path.isdir(directory):
            raise ValueError(f"Raw data directory to watch not found: {directory}")
        self.directory = directory
        self.period = period
        self._sleep = sleep
        self._processed = set(self._list_runs()[:-1])

    def _list_runs(self) -> List[str]:
        """Return the run numbers of the directory, oldest first."""
        runs = [
            match.group(1)
            for match in map(self.FILE_PATTERN.match, os.listdir(self.directory))
            if match
        ]
        return sorted(runs, key=int)

    def path(self, run: str) -> str:
        """Return the full path of a run file of the watched directory."""
        return os.path.join(self.directory, f"{run}.nxs")

    def next_run(self) -> str:
        """Block until a new run is complete, then return its run number."""
        while True:
            runs = self._list_runs()
            ready = [run for run in runs[:-1] if run not in self._processed]
            if ready:
                run = ready[0]
                self._processed.add(run)
                print(f"New complete file: {run}.nxs, start processing ...")
                return run
            last = runs[-1] if runs else "none"
            print(
                f"Last file is {last} (being measured); no new complete file, "
                f"next check in {self.period:g} s ..."
            )
            self._sleep(self.period)


class IN5SXReducer:
    """Reduce IN5 single-crystal runs with Mantid's DirectILL algorithms."""

    VANADIUM_WORKSPACE = "Vanadium"
    VANADIUM_EPP_WORKSPACE = "Vanadium-epps"
    VANADIUM_EI_WORKSPACE = "Vanadium-Ei"
    VANADIUM_INTEGRAL_WORKSPACE = "Vanadium-integral"
    DIAGNOSTICS_WORKSPACE = "mask"
    DIAGNOSTICS_REPORT_WORKSPACE = "diagnostics_report"
    ELP_RAW_WORKSPACE = "ELP_Ref_raw"
    ELP_WORKSPACE = "ELP_Ref"
    ELP_ENERGY_WORKSPACE = "ELP_Ref_raw-En"
    EMPTY_WORKSPACE = "EC"
    MASK_WORKSPACE = "MaskToApply"
    MASK_FILE_WORKSPACE = "MaskFromFile"
    # Shared by all samples of a batch; deleted at the end with FreeMemory.
    BATCH_WORKSPACES = (
        VANADIUM_WORKSPACE, VANADIUM_EPP_WORKSPACE, VANADIUM_EI_WORKSPACE,
        VANADIUM_INTEGRAL_WORKSPACE, DIAGNOSTICS_WORKSPACE,
        DIAGNOSTICS_REPORT_WORKSPACE, ELP_RAW_WORKSPACE, ELP_WORKSPACE,
        ELP_ENERGY_WORKSPACE, EMPTY_WORKSPACE, MASK_WORKSPACE,
        MASK_FILE_WORKSPACE,
    )

    def __init__(self, options: SXReductionOptions, mantid_api: Any = None):
        self.options = options
        self.api = mantid_api
        self.config_service = (
            getattr(mantid_api, "ConfigService", None) if mantid_api is not None else None
        )
        self.vanadium: Optional[str] = None
        self.elp_reference: Optional[str] = None
        self.jobs: List[SampleJob] = []
        self.binning: Optional[EnergyBinning] = None
        self.rebin_params: Optional[List[float]] = None
        self.psi_offset = -HORACE_OFFSET_SHIFT
        self.masked_tubes: List[int] = []
        self.has_mask = False
        self.grouping_pattern: Optional[str] = None
        self.watcher: Optional[RawDataWatcher] = None
        self.loaded_empty: Optional[str] = None
        self.saved_files: List[str] = []
        self.memory = _MemoryMonitor()

    # ------------------------------------------------------------------
    # Batch
    # ------------------------------------------------------------------
    def run(self) -> List[str]:
        """Validate the options, prepare the references, reduce every sample.

        Returns the paths of the saved NXSPE files.
        """
        self._load_mantid()
        self.config_service.setLogLevel(self.options.LogLevel)
        print(f"\nIN5 single-crystal reduction version {__version__}\n" + "-" * 45)

        # Every input is checked before the first (slow) file is loaded.
        self._prepare_inputs()

        self._load_mask_file()
        self._load_vanadium()
        self._load_elp_reference()
        self._build_detector_mask()
        self.rebin_params = self._energy_rebin_params()
        if self.options.CheckEvery is not None:
            self.watcher = RawDataWatcher(self._watch_directory(), self.options.CheckEvery)

        for job in self.jobs:
            if self.watcher is None:
                self._reduce_sample(job.run, job.run, job.empty, job.transmission)
            else:
                run = self.watcher.next_run()
                self._reduce_sample(run, self.watcher.path(run), job.empty, job.transmission)

        self._free_batch_memory()
        return self.saved_files

    def _load_mantid(self) -> None:
        if self.api is not None:
            if self.config_service is None:
                raise AttributeError("An injected Mantid API must provide ConfigService.")
            return
        self.api = importlib.import_module("mantid.simpleapi")
        self.config_service = importlib.import_module("mantid.kernel").ConfigService

    # ------------------------------------------------------------------
    # Input validation
    # ------------------------------------------------------------------
    def _prepare_inputs(self) -> None:
        options = self.options
        self.vanadium = _required_run(options.Vanadium, "Vanadium")
        self.elp_reference = _required_run(options.ELPReferenceRun, "ELPReferenceRun")
        self.binning = EnergyBinning(options.eBins)
        print(f"Energy binning: {self.binning.describe()}.")

        if options.Offset is None:
            print("WARNING: Offset not defined, 0 used: Psi = -180 - SRot.")
            offset = 0.0
        else:
            offset = _as_float(options.Offset, "Offset")
        self.psi_offset = offset - HORACE_OFFSET_SHIFT

        self.jobs = self._prepare_jobs()
        self._validate_masking()
        self.grouping_pattern = self._prepare_grouping()

        if options.CheckEvery is not None:
            if _as_float(options.CheckEvery, "CheckEvery") <= 0.0:
                raise ValueError("CheckEvery must be a positive time in seconds.")
            print(
                f"Watch mode: {len(self.jobs)} new run(s) of {self._watch_directory()} "
                f"will be reduced as they complete; the sampleRuns names are not used."
            )

    def _prepare_jobs(self) -> List[SampleJob]:
        """Pair every sample run with its empty container and transmission."""
        options = self.options
        if options.sampleRuns is None or not _as_list(options.sampleRuns):
            raise ValueError("sampleRuns must give at least one sample run.")
        samples = [_run_name(run, "sampleRuns") for run in _as_list(options.sampleRuns)]
        count = len(samples)

        if options.emptyRuns is None:
            if options.sampleTransmission is not None:
                print("WARNING: sampleTransmission is ignored without emptyRuns.")
            empties: List[Optional[str]] = [None] * count
            transmissions: List[Optional[float]] = [None] * count
        else:
            empties = [
                None if run is None else _run_name(run, "emptyRuns")
                for run in _broadcast(_as_list(options.emptyRuns), count, "emptyRuns")
            ]
            if options.sampleTransmission is None:
                raise ValueError(
                    "emptyRuns requires sampleTransmission: give the sample "
                    "transmission T (0 to 1), one value or one per sample. "
                    "The empty container is subtracted as T * EC."
                )
            transmissions = [
                _transmission(value)
                for value in _broadcast(
                    _as_list(options.sampleTransmission), count, "sampleTransmission"
                )
            ]

        if options.CheckEvery is not None:
            samples = [None] * count  # the run names come from the watched directory
        return [
            SampleJob(run, empty, transmission)
            for run, empty, transmission in zip(samples, empties, transmissions)
        ]

    def _validate_masking(self) -> None:
        options = self.options
        if options.MaskThreshold is not None:
            _as_float(options.MaskThreshold, "MaskThreshold")
        if options.MaskedTubes is not None:
            self.masked_tubes = [_tube_index(tube) for tube in _as_list(options.MaskedTubes)]
        self.has_mask = bool(
            options.MaskThreshold is not None
            or self.masked_tubes
            or options.MaskFile is not None
            or options.MaskWithVana
        )
        for name in ("min2Theta", "max2Theta"):
            value = getattr(options, name)
            if value is not None and not 0.0 <= _as_float(value, name) <= 180.0:
                raise ValueError(f"{name} must be between 0 and 180 degrees, got {value}.")
        if (
            options.min2Theta is not None
            and options.max2Theta is not None
            and options.min2Theta >= options.max2Theta
        ):
            raise ValueError("min2Theta must be smaller than max2Theta.")

    def _prepare_grouping(self) -> Optional[str]:
        group = self.options.GroupBy
        if group is None:
            return None
        if isinstance(group, bool) or not isinstance(group, numbers.Integral):
            raise ValueError(f"GroupBy must be an integer, got {group!r}.")
        if group < 1 or IN5_TUBES % group or IN5_PIXELS_PER_TUBE % group:
            raise ValueError(
                f"GroupBy={group}: N x N pixel groups need N to divide both "
                f"{IN5_TUBES} tubes and {IN5_PIXELS_PER_TUBE} pixels "
                f"(1, 2, 4, 8, 16, 32, 64 or 128)."
            )
        if group == 1:
            return None
        print(f"Detector pixels grouped by {group} x {group}.")
        return pixel_grouping_pattern(group)

    def _watch_directory(self) -> str:
        """Directory of the new raw files: ``../rawdata/`` unless given."""
        if self.options.WatchDirectory is not None:
            return self.options.WatchDirectory
        return os.path.join(os.path.dirname(os.getcwd()), "rawdata")

    # ------------------------------------------------------------------
    # Shared references
    # ------------------------------------------------------------------
    def _load_mask_file(self) -> None:
        """Load the mask file first: a wrong path then fails immediately."""
        if self.options.MaskFile is None:
            return
        print(f"Load the mask file {self.options.MaskFile} ...")
        self.api.LoadMask(
            Instrument="IN5",
            InputFile=self.options.MaskFile,
            OutputWorkspace=self.MASK_FILE_WORKSPACE,
        )

    def _load_vanadium(self) -> None:
        """Load the vanadium, its diagnostics mask and its elastic integral."""
        print(f"Load the vanadium run(s) {self.vanadium} ...")
        self.api.DirectILLCollectData(
            Run=self.vanadium,
            OutputWorkspace=self.VANADIUM_WORKSPACE,
            FlatBkgScaling=0,
            Normalisation=NORMALISATION,
            EPPCreationMethod="EPP Method AUTO",
            ElasticChannel="Elastic Channel AUTO",
            OutputEPPWorkspace=self.VANADIUM_EPP_WORKSPACE,
            OutputIncidentEnergyWorkspace=self.VANADIUM_EI_WORKSPACE,
        )
        self.api.DirectILLDiagnostics(
            InputWorkspace=self.VANADIUM_WORKSPACE,
            ElasticPeakDiagnostics="Peak Diagnostics ON",
            OutputWorkspace=self.DIAGNOSTICS_WORKSPACE,
            EPPWorkspace=self.VANADIUM_EPP_WORKSPACE,
            OutputReportWorkspace=self.DIAGNOSTICS_REPORT_WORKSPACE,
        )
        self.api.DirectILLIntegrateVanadium(
            InputWorkspace=self.VANADIUM_WORKSPACE,
            OutputWorkspace=self.VANADIUM_INTEGRAL_WORKSPACE,
            EPPWorkspace=self.VANADIUM_EPP_WORKSPACE,
        )

    def _load_elp_reference(self) -> None:
        """Fit the elastic channel shared by all samples and empty containers."""
        print(f"Load the run(s) {self.elp_reference} as elastic-peak (ELP) reference ...")
        self.api.DirectILLCollectData(
            Run=self.elp_reference,
            OutputWorkspace=self.ELP_RAW_WORKSPACE,
            Normalisation=NORMALISATION,
            EPPCreationMethod="Fit EPP",
            ElasticChannel="Fit Elastic Channel",
            OutputElasticChannelWorkspace=self.ELP_WORKSPACE,
        )

    def _build_detector_mask(self) -> None:
        """Combine every requested mask into one workspace, built once.

        The union of: detectors whose ELP-reference counts are below
        ``MaskThreshold``, the ``MaskedTubes``, the ``MaskFile`` and, with
        ``MaskWithVana``, the vanadium diagnostics mask.
        """
        if not self.has_mask:
            return
        options = self.options
        self.api.Integration(
            InputWorkspace=self.ELP_RAW_WORKSPACE, OutputWorkspace=self.MASK_WORKSPACE
        )
        if options.MaskThreshold is not None:
            print(f"Mask the detectors with ELP-reference counts below {options.MaskThreshold} ...")
            self.api.MaskDetectorsIf(
                InputWorkspace=self.MASK_WORKSPACE,
                Operator="Less",
                Value=options.MaskThreshold,
                OutputWorkspace=self.MASK_WORKSPACE,
            )
        if self.masked_tubes:
            print(f"Mask the tube(s) {self.masked_tubes} ...")
            self.api.MaskDetectors(
                Workspace=self.MASK_WORKSPACE,
                DetectorList=tube_detector_ids(self.masked_tubes),
            )
        if options.MaskFile is not None:
            print(f"Mask the detectors of the file {options.MaskFile} ...")
            self.api.MaskDetectors(
                Workspace=self.MASK_WORKSPACE, MaskedWorkspace=self.MASK_FILE_WORKSPACE
            )
            self._delete(self.MASK_FILE_WORKSPACE)
        if options.MaskWithVana:
            print("Mask the detectors rejected by the vanadium diagnostics ...")
            self.api.MaskDetectors(
                Workspace=self.MASK_WORKSPACE, MaskedWorkspace=self.DIAGNOSTICS_WORKSPACE
            )
        masked = self._workspace(self.MASK_WORKSPACE).spectrumInfo()
        count = sum(masked.isMasked(index) for index in range(len(masked)))
        print(f"{count} detectors masked ({100.0 * count / len(masked):.2f}%).")

    def _energy_rebin_params(self) -> List[float]:
        """Return the ``Rebin`` parameters of the common energy grid."""
        if not self.binning.is_natural:
            return list(self.binning.params)
        reference = self._workspace(self.ELP_RAW_WORKSPACE)
        self.api.ConvertUnits(
            InputWorkspace=self.ELP_RAW_WORKSPACE,
            OutputWorkspace=self.ELP_ENERGY_WORKSPACE,
            Target="DeltaE",
            EMode="Direct",
            EFixed=_log_value(reference, "Ei"),
            AlignBins=False,
        )
        edges = np.array(self._workspace(self.ELP_ENERGY_WORKSPACE).readX(NATURAL_BINNING_SPECTRUM))
        self._delete(self.ELP_ENERGY_WORKSPACE)
        params = self.binning.natural_params(edges)
        print(
            f"Natural energy grid: {(len(params) - 1) // 2} bins "
            f"from {params[0]:.4f} to {params[-1]:.4f} meV."
        )
        return params

    # ------------------------------------------------------------------
    # One sample
    # ------------------------------------------------------------------
    def _reduce_sample(
        self, run: str, source: str, empty: Optional[str], transmission: Optional[float]
    ) -> None:
        """Reduce the run(s) ``source`` (run numbers or a file path) labelled ``run``."""
        raw = f"{run}-raw"
        normalised = f"{run}-vnormed"
        energy = f"{run}-En"
        rebinned = f"{run}-rebin"

        print(f"\nLoad the sample run(s) {source} ...")
        self.api.DirectILLCollectData(
            Run=source,
            OutputWorkspace=raw,
            Normalisation=NORMALISATION,
            ElasticChannelWorkspace=self.ELP_WORKSPACE,
        )
        omega = _log_value(self._workspace(raw), "SRot.value")
        incident_energy = _log_value(self._workspace(raw), "Ei")
        psi = self.psi_offset - omega
        print(f"Processing {run} at Psi = {psi:.2f} deg (SRot = {omega:.2f} deg) ...")

        if empty is not None:
            self._subtract_empty_container(raw, empty, transmission)
        self._mask_sample(raw)

        self.api.Divide(
            LHSWorkspace=raw,
            RHSWorkspace=self.VANADIUM_INTEGRAL_WORKSPACE,
            OutputWorkspace=normalised,
        )
        self._drop(raw)
        self.api.ConvertUnits(
            InputWorkspace=normalised,
            OutputWorkspace=energy,
            Target="DeltaE",
            EMode="Direct",
            EFixed=incident_energy,
            AlignBins=False,
        )
        self._drop(normalised)
        # SaveNXSPE stores a single energy axis for all detectors.
        self.api.Rebin(InputWorkspace=energy, OutputWorkspace=rebinned, Params=self.rebin_params)
        self._drop(energy)
        # Not applied, as in the original workflow: CorrectKiKf and
        # DetectorEfficiencyCorUser (see DirectILLReduction).

        if self.grouping_pattern is not None:
            self._group_pixels(rebinned)
        self._save_nxspe(rebinned, run, psi)
        self._drop(rebinned)
        if self.options.FreeMemory:
            self._delete_hidden_leftovers(raw)
            self.memory.sample_done()

    def _subtract_empty_container(self, raw: str, empty: str, transmission: float) -> None:
        """Subtract ``T * EC``; each different container run is loaded once."""
        if empty != self.loaded_empty:
            print(f"Load the empty container run(s) {empty} ...")
            self.api.DirectILLCollectData(
                Run=empty,
                OutputWorkspace=self.EMPTY_WORKSPACE,
                Normalisation=NORMALISATION,
                FlatBkgScaling=0,
                ElasticChannelWorkspace=self.ELP_WORKSPACE,
            )
            self.loaded_empty = empty
        print(f"Subtract the empty container {empty}: S = M - {transmission:g} * EC ...")
        self.api.DirectILLApplySelfShielding(
            InputWorkspace=raw,
            OutputWorkspace=raw,
            EmptyContainerWorkspace=self.EMPTY_WORKSPACE,
            EmptyContainerScaling=transmission,
        )

    def _mask_sample(self, workspace: str) -> None:
        options = self.options
        if self.has_mask:
            self.api.MaskDetectors(Workspace=workspace, MaskedWorkspace=self.MASK_WORKSPACE)
        if options.min2Theta is not None:
            self.api.MaskAngle(Workspace=workspace, MinAngle=0.0, MaxAngle=options.min2Theta)
        if options.max2Theta is not None:
            self.api.MaskAngle(Workspace=workspace, MinAngle=options.max2Theta, MaxAngle=180.0)

    def _group_pixels(self, workspace: str) -> None:
        histograms = self._workspace(workspace).getNumberHistograms()
        if histograms != IN5_PIXELS:
            raise RuntimeError(
                f"GroupBy needs the {IN5_PIXELS} IN5 pixels, {workspace} has {histograms} spectra."
            )
        group = self.options.GroupBy
        print(f"Group the detector pixels by {group} x {group} ...")
        self.api.GroupDetectors(
            InputWorkspace=workspace,
            OutputWorkspace=workspace,
            Behaviour="Average",
            GroupingPattern=self.grouping_pattern,
        )

    def _save_nxspe(self, workspace: str, run: str, psi: float) -> None:
        filename = self._output_path(f"{self.options.OutputPrefix}{run}.nxspe")
        print(f"Save in {filename}")
        _remove_existing_file(filename)
        self.api.SaveNXSPE(InputWorkspace=workspace, Filename=filename, Psi=psi)
        self.saved_files.append(filename)

    def _output_path(self, filename: str) -> str:
        """Place the file in Mantid's default save directory, as Mantid would."""
        directory = self.config_service.Instance()["defaultsave.directory"]
        return os.path.join(directory or os.getcwd(), filename)

    # ------------------------------------------------------------------
    # Memory
    # ------------------------------------------------------------------
    def _drop(self, workspace: str) -> None:
        """With FreeMemory, delete an intermediate workspace once used."""
        if self.options.FreeMemory:
            self._delete(workspace)

    def _delete(self, workspace: str) -> None:
        if self.api.mtd.doesExist(workspace):
            self.api.DeleteWorkspace(workspace)
            # Otherwise its memory may still be in use during the next step.
            _forget_deleted_workspaces()

    def _delete_hidden_leftovers(self, raw: str) -> None:
        """Delete the hidden workspaces some algorithms leave behind.

        ``DirectILLApplySelfShielding`` leaves e.g. ``__<run>-raw_rebinned_EC_``.
        """
        for name in _all_workspace_names(self.api.mtd, self.config_service.Instance()):
            if name.startswith("__") and raw in name:
                self._delete(name)

    def _free_batch_memory(self) -> None:
        """With FreeMemory, delete the shared references once all samples are done."""
        if not self.options.FreeMemory:
            return
        for workspace in self.BATCH_WORKSPACES:
            self._delete(workspace)
        self.loaded_empty = None
        self.memory.batch_done()

    def _workspace(self, name: str) -> Any:
        return self.api.mtd[name]


def reduceSX(
    Vanadium=None,
    ELPReferenceRun=None,
    OutputPrefix="sqw_",
    sampleRuns=None,
    emptyRuns=None,
    sampleTransmission=None,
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
    LogLevel=3,
    max2Theta=None,
    WatchDirectory=None,
):
    """Reduce IN5 single-crystal runs to NXSPE files (one per run).

    Parameters
    ----------
    Vanadium : str
        Vanadium run(s), e.g. ``"307530-307532"``, for the detector
        normalisation. Required.
    ELPReferenceRun : str
        Run(s) whose fitted elastic peak position (ELP) is used for every
        sample and empty container. Required.
    OutputPrefix : str
        Prefix of the output files ``<OutputPrefix><run>.nxspe``, written in
        Mantid's ``defaultsave.directory`` (an existing file is replaced).
    sampleRuns : str or list
        Sample run(s); each entry is reduced to its own file. An entry may
        sum several runs with Mantid's syntax (``"318612+318613"``).
    emptyRuns : str or list, optional
        Empty container (or equivalent background) run(s): one for all
        samples, or one per sample (``None`` entries: no subtraction for that
        sample). Each different container is loaded once.
    sampleTransmission : float or list
        Sample transmission ``T`` (0 to 1), one value or one per sample;
        required with ``emptyRuns``: ``S = M - T * EC``.
    Offset : float, optional
        Rotation-table offset (deg). ``Psi = (Offset - 180) - SRot`` (the
        Horace convention); a missing offset counts as 0, with a warning.
    eBins : float, str or list
        Energy grid (meV), common to every file: ``dE``,
        ``[Emin, dE, Emax]``, ``[E0, dE1, E1, dE2, E2, ...]``, or ``0`` /
        ``[Emin, 0, Emax]`` for the natural steps of the TOF channels.
        Required.
    min2Theta, max2Theta : float, optional
        Mask the detectors below ``min2Theta`` / above ``max2Theta`` (deg).
    MaskThreshold : float, optional
        Mask the detectors whose integrated ELP-reference counts are below
        this value (e.g. pixels hidden by a magnet).
    MaskedTubes : int or list, optional
        Tube number(s) to mask, 0 to 383 counted from the large angles
        (e.g. 5th panel, tube 21: ``4 * 32 + 21 = 149``).
    MaskWithVana : bool, optional
        If true, also mask the detectors rejected by the vanadium
        diagnostics (``DirectILLDiagnostics``).
    MaskFile : str, optional
        Mantid mask file (XML) to apply.
    GroupBy : int, optional
        Average the pixels by blocks of ``N`` tubes x ``N`` pixels to reduce
        the file size; ``N`` must divide 128 (2, 4, 8, ...).
    CheckEvery : float, optional
        Watch mode for the reduction during the measurement: wait for new
        raw files in ``WatchDirectory``, checking every ``CheckEvery``
        seconds, and reduce ``len(sampleRuns)`` of them, each once it is
        complete. ``sampleRuns`` then only sets how many.
    FreeMemory : bool
        Delete each intermediate workspace as soon as it is used, and the
        shared references at the end (default ``True``).
    LogLevel : int
        Mantid log level (3: errors).
    WatchDirectory : str, optional
        Raw-data directory watched with ``CheckEvery``; default ``../rawdata/``
        relative to the working directory.

    All the masks requested are combined. The inputs are checked before the
    first file is loaded; a wrong input raises ``ValueError``.

    Returns the list of the saved NXSPE file paths.

    Example::

        samples = [str(run) for run in range(318612, 318650)]
        reduceSX(Vanadium="307530-307532", ELPReferenceRun="318435-318437",
                 sampleRuns=samples, Offset=368.3, eBins=[-1.0, 0.0125, 2.46])
    """
    options = SXReductionOptions(
        Vanadium=Vanadium,
        ELPReferenceRun=ELPReferenceRun,
        OutputPrefix=OutputPrefix,
        sampleRuns=sampleRuns,
        emptyRuns=emptyRuns,
        sampleTransmission=sampleTransmission,
        Offset=Offset,
        eBins=eBins,
        min2Theta=min2Theta,
        MaskThreshold=MaskThreshold,
        MaskedTubes=MaskedTubes,
        MaskWithVana=MaskWithVana,
        MaskFile=MaskFile,
        GroupBy=GroupBy,
        CheckEvery=CheckEvery,
        FreeMemory=FreeMemory,
        LogLevel=LogLevel,
        max2Theta=max2Theta,
        WatchDirectory=WatchDirectory,
    )
    return IN5SXReducer(options).run()


# ----------------------------------------------------------------------
# Helpers
# ----------------------------------------------------------------------
def pixel_grouping_pattern(block: int) -> str:
    """Return the ``GroupDetectors`` pattern averaging ``block`` x ``block`` pixels.

    Groups are made of ``block`` neighbouring pixels of ``block`` neighbouring
    tubes, given by workspace index (index = tube * 256 + pixel).
    """
    indices = np.arange(IN5_PIXELS).reshape(
        IN5_TUBES // block, block, IN5_PIXELS_PER_TUBE // block, block
    )
    groups = indices.transpose(0, 2, 1, 3).reshape(-1, block * block)
    return ",".join("+".join(map(str, group)) for group in groups.tolist())


def tube_detector_ids(tubes: Sequence[int]) -> List[int]:
    """Return the detector IDs of IN5 tubes (tube t: IDs 256 t + 1 to 256 (t + 1))."""
    return [
        detector_id
        for tube in tubes
        for detector_id in range(
            tube * IN5_PIXELS_PER_TUBE + 1, (tube + 1) * IN5_PIXELS_PER_TUBE + 1
        )
    ]


def _as_list(value: Any) -> list:
    """Return a scalar as a one-item list without splitting strings."""
    if value is None or isinstance(value, (str, bytes)) or not hasattr(value, "__iter__"):
        return [value]
    return list(value)


def _broadcast(values: list, count: int, description: str) -> list:
    """Repeat a single value ``count`` times, or check there are ``count`` values."""
    if len(values) == 1:
        return values * count
    if len(values) != count:
        raise ValueError(
            f"The number of {description} ({len(values)}) and sample runs "
            f"({count}) does not match: give one value, or one per sample."
        )
    return values


def _run_name(value: Any, description: str) -> str:
    """Return a run specification as a non-empty string (ints accepted)."""
    if isinstance(value, bool) or not isinstance(value, (str, numbers.Integral)):
        raise ValueError(f"{description}: invalid run {value!r}.")
    name = str(value).strip()
    if not name:
        raise ValueError(f"{description}: empty run name.")
    return name


def _required_run(value: Any, description: str) -> str:
    """Return a single run specification; a list gives its first item."""
    if isinstance(value, (list, tuple)):
        if value:
            print(f"WARNING: {description} should not be a list; using its first item.")
        value = value[0] if value else None
    if value is None:
        raise ValueError(f"{description} must be defined.")
    return _run_name(value, description)


def _as_float(value: Any, description: str) -> float:
    if isinstance(value, bool) or not isinstance(value, numbers.Real) or not math.isfinite(value):
        raise ValueError(f"{description} must be a finite number, got {value!r}.")
    return float(value)


def _transmission(value: Any) -> float:
    transmission = _as_float(value, "sampleTransmission")
    if not 0.0 <= transmission <= 1.0:
        raise ValueError(f"sampleTransmission must be between 0 and 1, got {value}.")
    return transmission


def _tube_index(value: Any) -> int:
    if isinstance(value, bool) or not isinstance(value, numbers.Integral):
        raise ValueError(f"MaskedTubes must contain tube numbers, got {value!r}.")
    if not 0 <= value < IN5_TUBES:
        raise ValueError(f"MaskedTubes: tube {value} is not in 0-{IN5_TUBES - 1}.")
    return int(value)


def _log_value(workspace: Any, name: str) -> float:
    """Return a sample log as one number (the mean of a time series)."""
    return float(workspace.run().getPropertyAsSingleValue(name))


def _remove_existing_file(filename: str) -> None:
    """Remove a prior output file so Mantid writes the new result."""
    try:
        os.remove(filename)
    except FileNotFoundError:
        pass


def _all_workspace_names(mtd: Any, config: Any) -> List[str]:
    """Names of all the workspaces, including the hidden ones (``__...``).

    Mantid lists the hidden workspaces only with the user setting "Show
    invisible workspaces", off by default: it is switched on for the listing.
    """
    setting = "MantidOptions.InvisibleWorkspaces"
    user_choice = config[setting]
    config[setting] = "1"
    try:
        return list(mtd.getObjectNames())
    finally:
        config[setting] = user_choice


def release_unused_memory() -> bool:
    """Give the memory of deleted workspaces back to the system.

    Deleting a workspace is not enough, for three reasons:

    * in Mantid Workbench, each "workspace added/deleted" message waiting for
      the window (GUI) holds the workspace, so a busy or slow window keeps
      deleted workspaces alive: this function waits for the window first;
    * Mantid keeps its last finished algorithms, with their output workspaces
      (``Load`` in particular): they are removed from its list;
    * the memory allocator keeps the freed memory for later use. It is asked to
      return it: oneTBB (Workbench of Mantid 6.16 on Linux), jemalloc (Workbench
      of older versions) or the standard C library (plain Python).

    Returns ``True`` when the window answered and an allocator was asked to
    release memory. On Linux, a warning is printed the first time this fails.
    """
    window_answered = _forget_deleted_workspaces(_workbench_link["timeout"])
    _workbench_link["timeout"] = (
        WORKBENCH_TIMEOUT if window_answered else WORKBENCH_STEP_TIMEOUT
    )
    if not window_answered:
        _warn_memory_once(
            "the Mantid Workbench window does not answer, and keeps the deleted "
            "workspaces in memory until it does.",
        )
    released = _release_allocator_memory()
    if not released and sys.platform.startswith("linux"):
        _warn_memory_once(
            "the memory allocator of this Python cannot be asked to return the "
            "memory of deleted workspaces to the system.",
        )
    return window_answered and released


# Longest wait for the Workbench window (s) once a sample is done. The wait is
# shorter between two steps, and after the window did not answer, so that a slow
# window does not delay the reduction.
WORKBENCH_TIMEOUT = 30.0
WORKBENCH_STEP_TIMEOUT = 2.0
# Growth of the process memory (GB) reported as not recovered.
MEMORY_GROWTH_LIMIT = 2.0

_memory_warning = {"shown": False}
_workbench_link = {"notifier": None, "timeout": WORKBENCH_TIMEOUT}


def _warn_memory_once(message: str) -> None:
    """Print a warning the first time the memory is not recovered."""
    if _memory_warning["shown"]:
        return
    _memory_warning["shown"] = True
    print(
        f"WARNING: {message}\n"
        "         The results are not affected, but the memory in use can grow with the\n"
        "         number of runs. If it becomes a problem, restart Mantid Workbench, or\n"
        "         run the script with 'python script.py' in a terminal.\n"
        "         This warning is shown only once."
    )


def _forget_deleted_workspaces(timeout: float = WORKBENCH_STEP_TIMEOUT) -> bool:
    """Make Mantid and Workbench let go of the workspaces already deleted.

    Returns ``False`` when the Workbench window does not answer in time.
    """
    _forget_finished_algorithms()
    return _wait_for_workbench(timeout)


def _forget_finished_algorithms() -> None:
    """Empty Mantid's list of algorithms, which keep their output workspaces.

    Nothing is done while any algorithm is running, for example one started
    from the Workbench toolbox: Mantid may hold the only reference to it.
    """
    mantid_api = sys.modules.get("mantid.api")
    if mantid_api is None:
        return
    manager = mantid_api.AlgorithmManager
    names = mantid_api.AlgorithmFactory.getRegisteredAlgorithms(True)
    if not any(manager.runningInstancesOf(name) for name in names):
        manager.clear()


def _wait_for_workbench(timeout: float) -> bool:
    """Let the Workbench window process its messages, which hold workspaces.

    Scripts run in a second thread of Workbench. A message is queued behind
    those already waiting for the window; when it is answered, the window has
    released the workspaces deleted before. Returns ``False`` when the window
    does not answer in time, ``True`` at once outside Workbench.
    """
    if "workbench" not in sys.modules:
        return True
    try:
        from qtpy.QtCore import QCoreApplication, QObject, Qt, Signal
    except ImportError:
        return True
    application = QCoreApplication.instance()
    if application is None:
        return True
    if threading.current_thread() is threading.main_thread():
        QCoreApplication.sendPostedEvents()  # this thread is the window's
        return True

    if _workbench_link["notifier"] is None:

        class Notifier(QObject):
            request = Signal(object)

            def __init__(self):
                super().__init__()
                self.moveToThread(application.thread())
                self.request.connect(self.answer, Qt.QueuedConnection)

            def answer(self, answered):
                answered.set()

        _workbench_link["notifier"] = Notifier()

    answered = threading.Event()
    _workbench_link["notifier"].request.emit(answered)
    deadline = time.monotonic() + timeout
    while not answered.wait(0.1):  # short waits: Workbench can still abort
        if time.monotonic() > deadline:
            return False
    return True


def _release_allocator_memory() -> bool:
    """Ask the memory allocator of the process to return its unused memory."""
    try:
        process = ctypes.CDLL(None)
    except (OSError, TypeError):  # e.g. Windows
        return False
    if hasattr(process, "__TBB_malloc_proxy"):
        return _release_tbb_memory()
    mallctl = getattr(process, "mallctl", None)
    if mallctl is not None:
        # "arena.<MALLCTL_ARENAS_ALL>.purge" purges every jemalloc arena.
        return mallctl(b"arena.4096.purge", None, None, None, ctypes.c_size_t(0)) == 0
    malloc_trim = getattr(process, "malloc_trim", None)
    if malloc_trim is not None:
        malloc_trim(0)
        return True
    return False


def _release_tbb_memory() -> bool:
    """Return the unused memory of the oneTBB allocator to the system.

    oneTBB recycles a small block (up to 8 kB: one spectrum of rebinned data)
    only from the thread that allocated it. Mantid fills its workspaces in
    OpenMP threads, so each of them must clean its own blocks before the
    emptied memory can be returned.
    """
    clean_all_buffers, clean_thread_buffers = 0, 1
    try:
        # RTLD_NOLOAD: only the libraries already used by Mantid are wanted.
        command = ctypes.CDLL(
            "libtbbmalloc.so.2", mode=os.RTLD_NOLOAD | os.RTLD_NOW
        ).scalable_allocation_command
    except (OSError, AttributeError):
        return False
    command.argtypes = [ctypes.c_int, ctypes.c_void_p]
    command.restype = ctypes.c_int

    complete = True
    try:
        parallel = ctypes.CDLL(
            "libgomp.so.1", mode=os.RTLD_NOLOAD | os.RTLD_NOW
        ).GOMP_parallel
    except (OSError, AttributeError):
        command(clean_thread_buffers, None)
        complete = False
    else:
        task_type = ctypes.CFUNCTYPE(None, ctypes.c_void_p)
        task = task_type(lambda _: command(clean_thread_buffers, None) and None)
        parallel.argtypes = [task_type, ctypes.c_void_p, ctypes.c_uint, ctypes.c_uint]
        parallel.restype = None
        parallel(task, None, 0, 0)  # 0: the default number of threads
    command(clean_all_buffers, None)
    return complete


def _process_memory_gb() -> Optional[float]:
    """Memory of this process in the system monitor (RSS); ``None`` if unknown."""
    try:
        with open("/proc/self/status") as status:
            for line in status:
                if line.startswith("VmRSS"):
                    return int(line.split()[1]) / 1024**2
    except OSError:  # not Linux
        pass
    return None


class _MemoryMonitor:
    """Release the memory during a batch and check that it is recovered."""

    def __init__(self):
        self.start = _process_memory_gb()
        self.first_sample: Optional[float] = None

    def sample_done(self) -> None:
        """Release the memory of a sample whose workspaces were deleted.

        What remains is compared with the memory used by the first sample:
        oneTBB keeps a part of it for the next samples, but never more.
        """
        used = _process_memory_gb()
        release_unused_memory()
        if self.first_sample is None:
            self.first_sample = used
        else:
            self._check(self.first_sample, "more than the first sample used")

    def batch_done(self) -> None:
        """Release the memory of the references, at the end of the batch."""
        release_unused_memory()
        self._check(self.start, "more than before the reduction")

    @staticmethod
    def _check(reference: Optional[float], comparison: str) -> None:
        memory = _process_memory_gb()
        if memory is None or reference is None:
            return
        if memory - reference > MEMORY_GROWTH_LIMIT:
            _warn_memory_once(
                f"{memory:.1f} GB of memory are still in use after deleting the "
                f"workspaces, {memory - reference:.1f} GB {comparison}."
            )
