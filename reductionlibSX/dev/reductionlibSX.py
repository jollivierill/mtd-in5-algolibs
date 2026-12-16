"""Reduction workflow for IN5 single-crystal (rotation scan) data.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Development version: adds the automatic reduction during the measurement
(``automaticReduction=True``), see :class:`AutomaticReduction`.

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

Automatic reduction: once the reduction is set up, ``automaticReduction=True``
keeps watching the raw-data directory in the background. Each time a new run
appears, the previous one (now complete) is reduced, provided it was measured
in the same conditions (wavelength, acquisition mode, temperature, magnetic
field and pressure setpoints); otherwise the automatic reduction stops with a
message.
"""

from dataclasses import dataclass, fields
import ctypes
import importlib
import math
import numbers
import os
import re
import sys
import threading
import time
from typing import Any, Callable, ClassVar, Dict, List, Optional, Sequence, Tuple

import numpy as np


__version__ = "2026.12.16-dev"

__all__ = [
    "SXReductionOptions",
    "IN5SXReducer",
    "EnergyBinning",
    "RawDataWatcher",
    "MeasurementConditions",
    "AutomaticReduction",
    "reduceSX",
    "stopAutomaticReduction",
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

# Automatic reduction: period of the raw-data directory scan without
# CheckEvery (s), and prefix of its workspaces, which then never clash with
# those of a reduction run meanwhile in the same Mantid session.
DEFAULT_CHECK_PERIOD = 30.0
AUTOMATIC_WORKSPACE_PREFIX = "auto_"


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
    automaticReduction: bool = False


@dataclass(frozen=True)
class SampleJob:
    """One sample run to reduce, with its (optional) empty container."""

    run: Optional[str]  # None: a run of the watched directory
    empty: Optional[str]
    transmission: Optional[float]


@dataclass(frozen=True)
class WorkspaceNames:
    """Names of the workspaces shared by all the samples of a batch."""

    vanadium: str = "Vanadium"
    vanadium_epp: str = "Vanadium-epps"
    vanadium_ei: str = "Vanadium-Ei"
    vanadium_integral: str = "Vanadium-integral"
    diagnostics: str = "mask"
    diagnostics_report: str = "diagnostics_report"
    elp_raw: str = "ELP_Ref_raw"
    elp: str = "ELP_Ref"
    elp_energy: str = "ELP_Ref_raw-En"
    empty: str = "EC"
    mask: str = "MaskToApply"
    mask_file: str = "MaskFromFile"

    def prefixed(self, prefix: str) -> "WorkspaceNames":
        return WorkspaceNames(**{field.name: prefix + getattr(self, field.name) for field in fields(self)})

    def all(self) -> Tuple[str, ...]:
        return tuple(getattr(self, field.name) for field in fields(self))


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


@dataclass(frozen=True)
class MeasurementConditions:
    """Conditions of one run that must not change within a reduction.

    They are read from the NeXus file, without loading the data. A value
    missing from the file (e.g. no magnet) is ``None``; it must stay missing.
    """

    wavelength: Optional[float] = None
    acquisition_mode: Optional[int] = None
    temperature: Optional[float] = None
    magnetic_field: Optional[float] = None
    pressure: Optional[float] = None

    # attribute, path in the NeXus entry, label, unit
    NEXUS_FIELDS: ClassVar[Tuple[Tuple[str, str, str, str], ...]] = (
        ("wavelength", "wavelength", "wavelength", "A"),
        ("acquisition_mode", "acquisition_mode", "acquisition mode", ""),
        ("temperature", "sample/setpoint_temperature", "temperature setpoint", "K"),
        (
            "magnetic_field",
            "sample/additional_environment/MagneticField/setpoint_field",
            "magnetic field setpoint",
            "T",
        ),
        (
            "pressure",
            "sample/additional_environment/SampleSettings/setpoint_pressure",
            "pressure setpoint",
            "",
        ),
    )
    # Setpoints are stored in single precision: equal within this tolerance.
    RELATIVE_TOLERANCE: ClassVar[float] = 1e-5
    ABSOLUTE_TOLERANCE: ClassVar[float] = 1e-6

    @classmethod
    def from_nexus(cls, path: str) -> "MeasurementConditions":
        """Read the conditions of an ILL NeXus raw file."""
        h5py = _import_h5py()
        try:
            nexus = h5py.File(path, "r", locking=False)
        except TypeError:  # h5py < 3.5 has no locking argument
            nexus = h5py.File(path, "r")
        with nexus:
            entries = sorted(name for name in nexus if name.startswith("entry"))
            if not entries:
                raise ValueError(f"{path}: no NeXus entry found.")
            entry = nexus[entries[0]]
            values = {
                attribute: _nexus_number(entry, nexus_path)
                for attribute, nexus_path, _, _ in cls.NEXUS_FIELDS
            }
        if values["acquisition_mode"] is not None:
            values["acquisition_mode"] = int(values["acquisition_mode"])
        return cls(**values)

    def changes(self, other: "MeasurementConditions") -> List[str]:
        """Describe each condition of ``other`` that differs from these ones."""
        differences = []
        for attribute, _, label, unit in self.NEXUS_FIELDS:
            mine, theirs = getattr(self, attribute), getattr(other, attribute)
            if not self._same(mine, theirs):
                differences.append(
                    f"{label} {_format_value(theirs, unit)} instead of {_format_value(mine, unit)}"
                )
        return differences

    def describe(self) -> str:
        """One-line description of the recorded conditions."""
        return ", ".join(
            f"{label} {_format_value(getattr(self, attribute), unit)}"
            for attribute, _, label, unit in self.NEXUS_FIELDS
            if getattr(self, attribute) is not None
        )

    @classmethod
    def _same(cls, first: Optional[float], second: Optional[float]) -> bool:
        if first is None or second is None:
            return first is None and second is None
        return math.isclose(
            first, second, rel_tol=cls.RELATIVE_TOLERANCE, abs_tol=cls.ABSOLUTE_TOLERANCE
        )


class RawDataWatcher:
    """Follow the new raw data files of a directory during a measurement.

    A raw file is written while it is being measured, so the newest file of
    the directory is never processed: a run is complete once a newer one
    exists. Complete runs are returned in run-number order, each once.

    ``start_after`` is the last run already processed; by default, every run
    complete when the watcher is created, so the first run returned is the
    one being measured at that time, once it completes.
    """

    FILE_PATTERN = re.compile(r"^(\d+)\.nxs$")

    def __init__(
        self,
        directory: str,
        period: float = DEFAULT_CHECK_PERIOD,
        sleep: Callable[[float], None] = time.sleep,
        start_after: Optional[int] = None,
    ):
        if not os.path.isdir(directory):
            raise ValueError(f"Raw data directory to watch not found: {directory}")
        self.directory = directory
        self.period = period
        self._sleep = sleep
        self._files: Dict[int, str] = {}
        if start_after is None:
            complete = self._list_runs()[:-1]
            start_after = complete[-1] if complete else -1
        self.last_done = int(start_after)

    def _list_runs(self) -> List[int]:
        """Return the run numbers of the directory, oldest first."""
        files = {}
        for name in os.listdir(self.directory):
            match = self.FILE_PATTERN.match(name)
            if match:
                files[int(match.group(1))] = name
        self._files = files
        return sorted(files)

    def path(self, run: int) -> str:
        """Return the full path of a run file of the watched directory."""
        return os.path.join(self.directory, self._files.get(int(run), f"{int(run)}.nxs"))

    def contains(self, run: int) -> bool:
        """True when the file of the run is in the directory."""
        return int(run) in self._list_runs()

    def ready_runs(self) -> List[int]:
        """Return the complete runs not processed yet, oldest first."""
        return [run for run in self._list_runs()[:-1] if run > self.last_done]

    def newest_run(self) -> Optional[int]:
        """Return the newest run of the directory (being measured), if any."""
        runs = self._list_runs()
        return runs[-1] if runs else None

    def mark_done(self, run: int) -> None:
        self.last_done = max(self.last_done, int(run))

    def next_run(self) -> int:
        """Block until a new run is complete, mark it processed and return it."""
        while True:
            ready = self.ready_runs()
            if ready:
                run = ready[0]
                self.mark_done(run)
                print(f"New complete file: {run}.nxs, start processing ...")
                return run
            newest = self.newest_run()
            print(
                f"Last file is {newest if newest is not None else 'none'} (being measured); "
                f"no new complete file, next check in {self.period:g} s ..."
            )
            self._sleep(self.period)


# Automatic reductions running in this Python process (at most one).
_ACTIVE_LOCK = threading.Lock()
_ACTIVE_REDUCTIONS: List["AutomaticReduction"] = []


class AutomaticReduction:
    """Reduce the new runs of a raw-data directory as they complete.

    Each time a new run appears, the runs before it are complete and are
    reduced, in order, with the references of the ``reducer`` (vanadium,
    ELP reference, masks, energy grid) and the empty container of ``job``.

    Before reducing a run, its :class:`MeasurementConditions` are compared
    with those of the reference run (the last sample run of the set-up when
    its file is in the directory, otherwise the first run reduced here), and
    its wavelength with the one of the ELP reference. Any change stops the
    automatic reduction with a message, as the run belongs to other
    conditions that need their own reduction set-up.

    :meth:`start` runs in a background thread and returns at once;
    :meth:`run` blocks until :meth:`stop`, Ctrl+C, a change of conditions or
    an error. A run being reduced is always finished before stopping.
    """

    def __init__(
        self,
        reducer: "IN5SXReducer",
        watcher: RawDataWatcher,
        job: SampleJob,
        period: float = DEFAULT_CHECK_PERIOD,
        reference: Optional[MeasurementConditions] = None,
        reference_run: Optional[int] = None,
        expected_wavelength: Optional[float] = None,
        wait: Optional[Callable[[float], Any]] = None,
    ):
        self.reducer = reducer
        self.watcher = watcher
        self.job = job
        self.period = period
        self.reference = reference
        self.reference_run = reference_run
        self.expected_wavelength = expected_wavelength
        self.reduced_runs: List[int] = []
        self.status = "not started"
        self.error: Optional[BaseException] = None
        self._stop_event = threading.Event()
        self._wait = wait if wait is not None else self._stop_event.wait
        self._thread: Optional[threading.Thread] = None
        self._active = False
        self._announced_newest: Optional[int] = None

    # ------------------------------------------------------------------
    # Control
    # ------------------------------------------------------------------
    @property
    def running(self) -> bool:
        return self._active

    @property
    def saved_files(self) -> List[str]:
        return self.reducer.saved_files

    def start(self) -> "AutomaticReduction":
        """Start in a background thread; return at once."""
        self._claim()
        self._thread = threading.Thread(
            target=self._loop, args=(False,), name="IN5SX-automatic-reduction", daemon=True
        )
        self._thread.start()
        print(
            "Automatic reduction running in the background: stop it with "
            "stopAutomaticReduction() (the run being reduced is finished first)."
        )
        return self

    def run(self) -> "AutomaticReduction":
        """Reduce in the calling thread until stopped (Ctrl+C in a terminal)."""
        self._claim()
        print("Automatic reduction running: stop it with Ctrl+C.")
        self._loop(True)
        return self

    def stop(self, wait: bool = True, timeout: Optional[float] = None) -> None:
        """Ask to stop after the run being reduced; optionally wait for it."""
        if self._active and not self._stop_event.is_set():
            print("Stopping the automatic reduction ...")
        self._stop_event.set()
        if wait:
            self.wait(timeout)

    def wait(self, timeout: Optional[float] = None) -> bool:
        """Wait for the background thread to end; True once it has ended."""
        thread = self._thread
        if thread is not None and thread is not threading.current_thread():
            thread.join(timeout)
        return not self._active

    def __repr__(self) -> str:
        last = self.reduced_runs[-1] if self.reduced_runs else "none"
        return (
            f"<AutomaticReduction of {self.watcher.directory}: {self.status}, "
            f"{len(self.reduced_runs)} run(s) reduced, last {last}>"
        )

    # ------------------------------------------------------------------
    # Loop
    # ------------------------------------------------------------------
    def _claim(self) -> None:
        with _ACTIVE_LOCK:
            if self._active or self.status != "not started":
                raise RuntimeError("This automatic reduction has already been started.")
            if _ACTIVE_REDUCTIONS:
                raise RuntimeError(_ALREADY_RUNNING)
            _ACTIVE_REDUCTIONS.append(self)
            self._active = True
            self.status = "running"

    def _loop(self, raise_errors: bool) -> None:
        try:
            while not self._stop_event.is_set():
                ready = self.watcher.ready_runs()
                if not ready:
                    self._announce_waiting()
                    self._wait(self.period)
                    continue
                for run in ready:
                    if self._stop_event.is_set():
                        break
                    if not self._reduce(run):
                        return
            self.status = "stopped by the user"
        except KeyboardInterrupt:
            self.status = "stopped by the user (Ctrl+C)"
        except Exception as error:  # reported, as the thread has no caller
            self.error = error
            self.status = f"stopped by an error: {error}"
            notify(
                f"Automatic reduction stopped by an error: {type(error).__name__}: {error}\n"
                f"{self._summary()}"
            )
            if raise_errors:
                raise
        finally:
            self._finish()

    def _reduce(self, run: int) -> bool:
        """Reduce one complete run; False when its conditions have changed."""
        path = self.watcher.path(run)
        conditions = MeasurementConditions.from_nexus(path)
        changes = self._changes(conditions)
        if changes:
            self.status = f"stopped: conditions changed at run {run}"
            reference = f"run {self.reference_run}" if self.reference_run is not None else "the ELP reference"
            notify(
                f"Automatic reduction stopped: run {run} was not measured in the "
                f"conditions of {reference}:\n    " + "\n    ".join(changes) + "\n"
                f"{self._summary()} Set up a new reduction for the new conditions."
            )
            return False
        if self.reference is None:
            self.reference, self.reference_run = conditions, run
            print(f"Reference conditions (run {run}): {conditions.describe()}.")
        self.reducer.reduce_run(str(run), path, self.job.empty, self.job.transmission)
        self.watcher.mark_done(run)
        self.reduced_runs.append(run)
        return True

    def _changes(self, conditions: MeasurementConditions) -> List[str]:
        changes = []
        if self.expected_wavelength is not None and not MeasurementConditions._same(
            self.expected_wavelength, conditions.wavelength
        ):
            changes.append(
                f"wavelength {_format_value(conditions.wavelength, 'A')} instead of "
                f"{_format_value(self.expected_wavelength, 'A')} (ELP reference)"
            )
        if self.reference is not None:
            changes.extend(
                change for change in self.reference.changes(conditions)
                if not (changes and change.startswith("wavelength"))
            )
        return changes

    def _announce_waiting(self) -> None:
        """Say once per run being measured that it is awaited."""
        newest = self.watcher.newest_run()
        if newest != self._announced_newest:
            self._announced_newest = newest
            print(
                f"Waiting for run {newest if newest is not None else '(none yet)'} to complete "
                f"(checked every {self.period:g} s) ..."
            )

    def _summary(self) -> str:
        if not self.reduced_runs:
            return "No run reduced automatically."
        return (
            f"{len(self.reduced_runs)} run(s) reduced automatically "
            f"({self.reduced_runs[0]} to {self.reduced_runs[-1]})."
        )

    def _finish(self) -> None:
        try:
            self.reducer.finish()
        finally:
            with _ACTIVE_LOCK:
                if self in _ACTIVE_REDUCTIONS:
                    _ACTIVE_REDUCTIONS.remove(self)
            self._active = False
            print(f"Automatic reduction ended ({self.status}). {self._summary()}")


_ALREADY_RUNNING = (
    "An automatic reduction is already running in this session: stop it first "
    "with stopAutomaticReduction()."
)


def stopAutomaticReduction(wait: bool = True) -> int:
    """Stop the automatic reduction running in this session, if any.

    The run being reduced is finished first. Returns the number of automatic
    reductions stopped (0 or 1).
    """
    with _ACTIVE_LOCK:
        active = list(_ACTIVE_REDUCTIONS)
    if not active:
        print("No automatic reduction is running.")
    for reduction in active:
        reduction.stop(wait=wait)
    return len(active)


class IN5SXReducer:
    """Reduce IN5 single-crystal runs with Mantid's DirectILL algorithms."""

    def __init__(self, options: SXReductionOptions, mantid_api: Any = None):
        self.options = options
        self.api = mantid_api
        self.config_service = (
            getattr(mantid_api, "ConfigService", None) if mantid_api is not None else None
        )
        self.automatic = bool(options.automaticReduction)
        # The automatic reduction keeps its own workspaces, so another
        # reduction can run meanwhile in the same Mantid session.
        self.prefix = AUTOMATIC_WORKSPACE_PREFIX if self.automatic else ""
        self.ws = WorkspaceNames().prefixed(self.prefix)
        self.vanadium: Optional[str] = None
        self.elp_reference: Optional[str] = None
        self.jobs: List[SampleJob] = []
        self.automatic_job: Optional[SampleJob] = None
        self.binning: Optional[EnergyBinning] = None
        self.rebin_params: Optional[List[float]] = None
        self.psi_offset = -HORACE_OFFSET_SHIFT
        self.check_period = DEFAULT_CHECK_PERIOD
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
    def run(self) -> Any:
        """Validate the options, prepare the references, reduce every sample.

        Returns the paths of the saved NXSPE files, or with
        ``automaticReduction`` the :class:`AutomaticReduction` started.
        """
        if self.automatic and _ACTIVE_REDUCTIONS:
            raise RuntimeError(_ALREADY_RUNNING)
        self._load_mantid()
        self.config_service.setLogLevel(self.options.LogLevel)
        print(f"\nIN5 single-crystal reduction version {__version__}\n" + "-" * 45)

        # Every input is checked before the first (slow) file is loaded.
        self._prepare_inputs()
        self._prepare_references()

        if self.automatic:
            return self._start_automatic_reduction()
        if self.watcher is not None:
            self._reduce_watched_runs()
        else:
            for job in self.jobs:
                self.reduce_run(job.run, job.run, job.empty, job.transmission)
        self.finish()
        return self.saved_files

    def finish(self) -> None:
        """With FreeMemory, delete the shared references once all samples are done."""
        if not self.options.FreeMemory:
            return
        for workspace in self.ws.all():
            self._delete(workspace)
        self.loaded_empty = None
        self.memory.batch_done()

    def _load_mantid(self) -> None:
        if self.api is not None:
            if self.config_service is None:
                raise AttributeError("An injected Mantid API must provide ConfigService.")
            return
        self.api = importlib.import_module("mantid.simpleapi")
        self.config_service = importlib.import_module("mantid.kernel").ConfigService

    def _prepare_references(self) -> None:
        self._load_mask_file()
        self._load_vanadium()
        self._load_elp_reference()
        self._build_detector_mask()
        self.rebin_params = self._energy_rebin_params()

    def _reduce_watched_runs(self) -> None:
        """Former watch mode: reduce ``len(sampleRuns)`` new runs, then return."""
        for job in self.jobs:
            run = self.watcher.next_run()
            self.reduce_run(str(run), self.watcher.path(run), job.empty, job.transmission)

    def _start_automatic_reduction(self) -> "AutomaticReduction":
        """Reduce the given samples, then follow the new runs."""
        for job in self.jobs:
            self.reduce_run(job.run, job.run, job.empty, job.transmission)

        reference, reference_run = None, None
        if self.jobs:
            last = _last_run_number(self.jobs[-1].run)
            if last is not None and self.watcher.contains(last):
                reference, reference_run = MeasurementConditions.from_nexus(self.watcher.path(last)), last
                print(f"Reference conditions (run {last}): {reference.describe()}.")
        automatic = AutomaticReduction(
            self,
            self.watcher,
            self.automatic_job,
            period=self.check_period,
            reference=reference,
            reference_run=reference_run,
            expected_wavelength=self._elp_wavelength(),
        )
        if _runs_in_background():
            return automatic.start()
        return automatic.run()

    def _elp_wavelength(self) -> Optional[float]:
        try:
            return _log_value(self._workspace(self.ws.elp_raw), "wavelength")
        except Exception:  # log missing: only the run-to-run check is done
            return None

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

        if options.CheckEvery is not None:
            self.check_period = _as_float(options.CheckEvery, "CheckEvery")
            if self.check_period <= 0.0:
                raise ValueError("CheckEvery must be a positive time in seconds.")

        self._prepare_jobs()
        self._validate_masking()
        self.grouping_pattern = self._prepare_grouping()

        if self.automatic:
            self.watcher = RawDataWatcher(
                self._watch_directory(), self.check_period, start_after=self._automatic_start()
            )
            first = "the run being measured"
            if self.watcher.last_done >= 0 and self.watcher.ready_runs():
                first = f"the runs after {self.watcher.last_done}"
            print(
                f"Automatic reduction of the new runs of {self.watcher.directory}, "
                f"from {first}, checked every {self.check_period:g} s."
            )
        elif options.CheckEvery is not None:
            self.watcher = RawDataWatcher(self._watch_directory(), self.check_period)
            print(
                f"Watch mode: {len(self.jobs)} new run(s) of {self._watch_directory()} "
                f"will be reduced as they complete; the sampleRuns names are not used. "
                f"automaticReduction=True follows all the new runs without a loop."
            )

    def _automatic_start(self) -> Optional[int]:
        """Last run already reduced, after which the automatic reduction starts.

        After the last sample run when its file is in the watched directory
        (the runs measured since the set-up are then reduced too); otherwise
        from the run being measured.
        """
        if not self.jobs:
            return None
        last = _last_run_number(self.jobs[-1].run)
        directory = self._watch_directory()
        if last is None or not os.path.isfile(os.path.join(directory, f"{last}.nxs")):
            print(
                f"WARNING: the last sample run is not in {directory}: the automatic "
                f"reduction starts from the run being measured."
            )
            return None
        return last

    def _prepare_jobs(self) -> None:
        """Pair every sample run with its empty container and transmission."""
        options = self.options
        samples = [] if options.sampleRuns is None else _as_list(options.sampleRuns)
        if not samples and not self.automatic:
            raise ValueError("sampleRuns must give at least one sample run.")
        samples = [_run_name(run, "sampleRuns") for run in samples]
        count = max(len(samples), 1)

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

        if self.automatic:
            # The new runs use the container of the last sample.
            self.automatic_job = SampleJob(None, empties[-1], transmissions[-1])
        elif options.CheckEvery is not None:
            samples = [None] * count  # the run names come from the watched directory
        self.jobs = [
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
            OutputWorkspace=self.ws.mask_file,
        )

    def _load_vanadium(self) -> None:
        """Load the vanadium, its diagnostics mask and its elastic integral."""
        print(f"Load the vanadium run(s) {self.vanadium} ...")
        self.api.DirectILLCollectData(
            Run=self.vanadium,
            OutputWorkspace=self.ws.vanadium,
            FlatBkgScaling=0,
            Normalisation=NORMALISATION,
            EPPCreationMethod="EPP Method AUTO",
            ElasticChannel="Elastic Channel AUTO",
            OutputEPPWorkspace=self.ws.vanadium_epp,
            OutputIncidentEnergyWorkspace=self.ws.vanadium_ei,
        )
        self.api.DirectILLDiagnostics(
            InputWorkspace=self.ws.vanadium,
            ElasticPeakDiagnostics="Peak Diagnostics ON",
            OutputWorkspace=self.ws.diagnostics,
            EPPWorkspace=self.ws.vanadium_epp,
            OutputReportWorkspace=self.ws.diagnostics_report,
        )
        self.api.DirectILLIntegrateVanadium(
            InputWorkspace=self.ws.vanadium,
            OutputWorkspace=self.ws.vanadium_integral,
            EPPWorkspace=self.ws.vanadium_epp,
        )

    def _load_elp_reference(self) -> None:
        """Fit the elastic channel shared by all samples and empty containers."""
        print(f"Load the run(s) {self.elp_reference} as elastic-peak (ELP) reference ...")
        self.api.DirectILLCollectData(
            Run=self.elp_reference,
            OutputWorkspace=self.ws.elp_raw,
            Normalisation=NORMALISATION,
            EPPCreationMethod="Fit EPP",
            ElasticChannel="Fit Elastic Channel",
            OutputElasticChannelWorkspace=self.ws.elp,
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
        self.api.Integration(InputWorkspace=self.ws.elp_raw, OutputWorkspace=self.ws.mask)
        if options.MaskThreshold is not None:
            print(f"Mask the detectors with ELP-reference counts below {options.MaskThreshold} ...")
            self.api.MaskDetectorsIf(
                InputWorkspace=self.ws.mask,
                Operator="Less",
                Value=options.MaskThreshold,
                OutputWorkspace=self.ws.mask,
            )
        if self.masked_tubes:
            print(f"Mask the tube(s) {self.masked_tubes} ...")
            self.api.MaskDetectors(
                Workspace=self.ws.mask, DetectorList=tube_detector_ids(self.masked_tubes)
            )
        if options.MaskFile is not None:
            print(f"Mask the detectors of the file {options.MaskFile} ...")
            self.api.MaskDetectors(Workspace=self.ws.mask, MaskedWorkspace=self.ws.mask_file)
            self._delete(self.ws.mask_file)
        if options.MaskWithVana:
            print("Mask the detectors rejected by the vanadium diagnostics ...")
            self.api.MaskDetectors(Workspace=self.ws.mask, MaskedWorkspace=self.ws.diagnostics)
        masked = self._workspace(self.ws.mask).spectrumInfo()
        count = sum(masked.isMasked(index) for index in range(len(masked)))
        print(f"{count} detectors masked ({100.0 * count / len(masked):.2f}%).")

    def _energy_rebin_params(self) -> List[float]:
        """Return the ``Rebin`` parameters of the common energy grid."""
        if not self.binning.is_natural:
            return list(self.binning.params)
        reference = self._workspace(self.ws.elp_raw)
        self.api.ConvertUnits(
            InputWorkspace=self.ws.elp_raw,
            OutputWorkspace=self.ws.elp_energy,
            Target="DeltaE",
            EMode="Direct",
            EFixed=_log_value(reference, "Ei"),
            AlignBins=False,
        )
        edges = np.array(self._workspace(self.ws.elp_energy).readX(NATURAL_BINNING_SPECTRUM))
        self._delete(self.ws.elp_energy)
        params = self.binning.natural_params(edges)
        print(
            f"Natural energy grid: {(len(params) - 1) // 2} bins "
            f"from {params[0]:.4f} to {params[-1]:.4f} meV."
        )
        return params

    # ------------------------------------------------------------------
    # One sample
    # ------------------------------------------------------------------
    def reduce_run(
        self, run: str, source: str, empty: Optional[str], transmission: Optional[float]
    ) -> str:
        """Reduce the run(s) ``source`` (run numbers or a file path) labelled ``run``.

        Returns the path of the saved NXSPE file.
        """
        base = f"{self.prefix}{run}"
        raw = f"{base}-raw"
        normalised = f"{base}-vnormed"
        energy = f"{base}-En"
        rebinned = f"{base}-rebin"

        print(f"\nLoad the sample run(s) {source} ...")
        self.api.DirectILLCollectData(
            Run=source,
            OutputWorkspace=raw,
            Normalisation=NORMALISATION,
            ElasticChannelWorkspace=self.ws.elp,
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
            RHSWorkspace=self.ws.vanadium_integral,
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
        filename = self._save_nxspe(rebinned, run, psi)
        self._drop(rebinned)
        if self.options.FreeMemory:
            self._delete_hidden_leftovers(raw)
            self.memory.sample_done()
        return filename

    def _subtract_empty_container(self, raw: str, empty: str, transmission: float) -> None:
        """Subtract ``T * EC``; each different container run is loaded once."""
        if empty != self.loaded_empty:
            print(f"Load the empty container run(s) {empty} ...")
            self.api.DirectILLCollectData(
                Run=empty,
                OutputWorkspace=self.ws.empty,
                Normalisation=NORMALISATION,
                FlatBkgScaling=0,
                ElasticChannelWorkspace=self.ws.elp,
            )
            self.loaded_empty = empty
        print(f"Subtract the empty container {empty}: S = M - {transmission:g} * EC ...")
        self.api.DirectILLApplySelfShielding(
            InputWorkspace=raw,
            OutputWorkspace=raw,
            EmptyContainerWorkspace=self.ws.empty,
            EmptyContainerScaling=transmission,
        )

    def _mask_sample(self, workspace: str) -> None:
        options = self.options
        if self.has_mask:
            self.api.MaskDetectors(Workspace=workspace, MaskedWorkspace=self.ws.mask)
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

    def _save_nxspe(self, workspace: str, run: str, psi: float) -> str:
        filename = self._output_path(f"{self.options.OutputPrefix}{run}.nxspe")
        print(f"Save in {filename}")
        _remove_existing_file(filename)
        self.api.SaveNXSPE(InputWorkspace=workspace, Filename=filename, Psi=psi)
        self.saved_files.append(filename)
        return filename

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
    automaticReduction=False,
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
        Optional with ``automaticReduction``.
    emptyRuns : str or list, optional
        Empty container (or equivalent background) run(s): one for all
        samples, or one per sample (``None`` entries: no subtraction for that
        sample). Each different container is loaded once. The runs reduced
        automatically use the container of the last sample.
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
        Period (s) of the raw-data directory scan of the automatic reduction
        (default 30 s). Without ``automaticReduction``: former watch mode,
        which waits for ``len(sampleRuns)`` new runs of ``WatchDirectory``
        and reduces each once it is complete (``sampleRuns`` then only sets
        how many).
    FreeMemory : bool
        Delete each intermediate workspace as soon as it is used, and the
        shared references at the end (default ``True``).
    LogLevel : int
        Mantid log level (3: errors).
    WatchDirectory : str, optional
        Raw-data directory of the new runs; default ``../rawdata/``
        relative to the working directory.
    automaticReduction : bool
        After the ``sampleRuns`` (if any), keep reducing the new runs of
        ``WatchDirectory``: each time a new run appears, the previous one is
        reduced, if it was measured in the same conditions (wavelength,
        acquisition mode, temperature, magnetic field and pressure
        setpoints); a change stops the automatic reduction with a message.
        When the last sample run is in ``WatchDirectory``, the runs measured
        since then are reduced first. In Mantid Workbench (or an interactive
        session), it runs in the background and ``reduceSX`` returns at
        once: stop it with ``stopAutomaticReduction()``. In a terminal
        script, it runs until Ctrl+C. Default ``False``.

    All the masks requested are combined. The inputs are checked before the
    first file is loaded; a wrong input raises ``ValueError``.

    Returns the list of the saved NXSPE file paths or, with
    ``automaticReduction``, the :class:`AutomaticReduction` (its
    ``saved_files``, ``status``, ``stop()``).

    Example::

        samples = [str(run) for run in range(318612, 318650)]
        reduceSX(Vanadium="307530-307532", ELPReferenceRun="318435-318437",
                 sampleRuns=samples, Offset=368.3, eBins=[-1.0, 0.0125, 2.46],
                 automaticReduction=True)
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
        automaticReduction=automaticReduction,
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


def notify(message: str) -> None:
    """Show an important message to the user.

    In Mantid Workbench, as an error of the Messages window (shown whatever
    script tab is active); otherwise on the terminal (standard error).
    """
    if _in_mantid_workbench():
        try:
            importlib.import_module("mantid.kernel").Logger("reduceSX").error(message)
            return
        except ImportError:
            pass
    print(message, file=sys.stderr, flush=True)


def _in_mantid_workbench() -> bool:
    return "workbench.app.mainwindow" in sys.modules


def _runs_in_background() -> bool:
    """True when the caller stays usable after ``reduceSX`` returns."""
    interactive = hasattr(sys, "ps1") or bool(sys.flags.interactive) or "IPython" in sys.modules
    return _in_mantid_workbench() or interactive


def _import_h5py() -> Any:
    try:
        return importlib.import_module("h5py")
    except ImportError:
        raise ImportError("Reading the measurement conditions needs h5py.") from None


def _nexus_number(entry: Any, path: str) -> Optional[float]:
    """Return the first value of a NeXus dataset as a number, None if missing."""
    if path not in entry:
        return None
    data = np.asarray(entry[path][()]).ravel()
    if data.size == 0:
        return None
    value = float(data[0])
    return value if math.isfinite(value) else None


def _format_value(value: Optional[float], unit: str) -> str:
    if value is None:
        return "not recorded"
    return f"{value:g} {unit}".strip()


def _last_run_number(run: Optional[str]) -> Optional[int]:
    """Return the largest run number of a run specification (e.g. ``"12+13"``)."""
    if run is None:
        return None
    name = os.path.splitext(os.path.basename(str(run)))[0]
    numbers_found = [int(number) for number in re.findall(r"\d+", name)]
    return max(numbers_found) if numbers_found else None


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
