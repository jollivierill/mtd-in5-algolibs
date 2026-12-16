"""Reduction workflow for IN5 direct-geometry spectrometer data.

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

The :func:`reduce` function preserves the historical entry point used by
existing reduction scripts.  The implementation lives in :class:`IN5Reducer`,
which separates run configuration, sample processing, and output handling.
Mantid is imported only when a reduction is started, so the module's input
normalization and documentation remain usable outside a Mantid session.
"""

from dataclasses import dataclass
import contextlib
import ctypes
import importlib
import os
import shutil
import sys
import threading
import time
from typing import Any, List, Optional

import numpy as np
from scipy.signal import savgol_filter


__version__ = "2026.12.16"


@dataclass
class ReductionOptions:
    """Options for one IN5 reduction batch.

    Field names intentionally match the legacy :func:`reduce` argument names,
    preserving existing reduction scripts while collecting configuration in
    one object. Run inputs, output labels, and transmission values accept
    scalars or iterables; optional save, mask, and background settings retain
    the defaults of the original workflow.

    Self-shielding (self-absorption) correction is enabled by
    ``SelfShielding``. ``SampleGeometry`` and ``SampleMaterial`` (and
    optionally ``ContainerGeometry`` and ``ContainerMaterial``) are the
    dictionaries accepted by Mantid's ``SetSample``; each may be one
    dictionary shared by all samples or a list with one entry per sample.

    ``SelfShieldingMethod`` selects the Mantid correction:

    * ``"DirectILL"``: the calculation of ``DirectILLSelfShielding`` (one
      Monte Carlo factor A_s,sc) run step by step with linear interpolation,
      because the spline interpolation forced by the algorithm takes hours on
      IN5 data in Mantid 6.13; the empty container is subtracted with
      ``sampleTransmission``.
    * ``"PaalmanPingsMonteCarlo"``: the calculation of
      ``PaalmanPingsMonteCarloAbsorption`` (``MonteCarloAbsorption``).
    * ``"PaalmanPingsNumerical"``: ``PaalmanPingsAbsorptionCorrection``
      (numerical integration, elastic approximation lambda_i = lambda_f).

    The Paalman-Pings methods compute A_s,s, A_s,sc, A_c,sc and A_c,c and
    apply them as ``ApplyPaalmanPingsCorrection`` does, so the empty container
    is scaled by A_c,sc / A_c,c instead of ``sampleTransmission``. The
    Monte Carlo factors and their application are computed step by step
    because, in Mantid 6.13, ``PaalmanPingsMonteCarloAbsorption`` and
    ``ApplyPaalmanPingsCorrection`` leak memory at every call.
    ``FreeMemory`` deletes each sample's workspaces once it is saved, and the
    batch references at the end, then returns the freed memory to the system
    (see :func:`release_unused_memory`).
    ``SimulationInstrument``, ``SparseInstrumentRows``,
    ``SparseInstrumentColumns`` and ``EventsPerPoint`` tune the Monte Carlo
    methods; ``BeamHeight`` and ``BeamWidth`` (cm, default twice the
    outermost sample/container size) set the Paalman-Pings Monte Carlo beam;
    ``ElementSize`` (mm) and ``NumberOfWavelengthPoints`` tune the numerical
    integration.
    """

    Vanadium: Any = None
    ELPReferenceRun: Any = None
    OutputLabels: Any = None
    sampleRuns: Any = None
    emptyRuns: Any = None
    cadmiumRuns: Any = None
    flatBkgScaling: float = 0.0
    sampleTransmission: Any = None
    EcShiftELP: Any = False
    SaveNexusSQW: bool = False
    SaveNexusSTW: bool = False
    SaveNXSpe: bool = False
    MaskdetectorIDs: Any = None
    MaskFile: Any = None
    NbGroups: Optional[int] = None
    qBin: Any = None
    eBin: Any = None
    NormaliseToTime: bool = False
    min2Theta: float = 5.0
    max2Theta: float = 135.0
    ELPRef: bool = False
    ELPCorrection: bool = False
    FreeMemory: bool = False
    LogLevel: int = 3
    SelfShielding: bool = False
    SampleGeometry: Any = None
    SampleMaterial: Any = None
    ContainerGeometry: Any = None
    ContainerMaterial: Any = None
    SimulationInstrument: str = "Sparse Instrument"
    SparseInstrumentRows: int = 5
    SparseInstrumentColumns: int = 20
    EventsPerPoint: int = 300
    SelfShieldingMethod: str = "DirectILL"
    BeamHeight: Optional[float] = None
    BeamWidth: Optional[float] = None
    ElementSize: float = 1.0
    NumberOfWavelengthPoints: Optional[int] = None


DIRECTILL_SELF_SHIELDING = "DirectILL"
PAALMAN_PINGS_MONTE_CARLO = "PaalmanPingsMonteCarlo"
PAALMAN_PINGS_NUMERICAL = "PaalmanPingsNumerical"
SELF_SHIELDING_METHODS = (
    DIRECTILL_SELF_SHIELDING,
    PAALMAN_PINGS_MONTE_CARLO,
    PAALMAN_PINGS_NUMERICAL,
)
# Paalman-Pings Monte Carlo factors, as in PaalmanPingsMonteCarloAbsorption:
# (name, sample shape present, container present, where neutrons scatter).
PAALMAN_PINGS_FACTORS = (
    ("ass", True, False, "SampleOnly"),
    ("assc", True, True, "SampleOnly"),
    ("acsc", True, True, "EnvironmentOnly"),
    ("acc", False, True, "EnvironmentOnly"),
)
# Seed of every Monte Carlo simulation, as in DirectILLSelfShielding (also the
# MonteCarloAbsorption default): repeated reductions give identical factors.
MONTE_CARLO_SEED = 123456789
PAALMAN_PINGS_SYMBOLS = {"ass": "A_s,s", "assc": "A_s,sc", "acsc": "A_c,sc", "acc": "A_c,c"}


class IN5Reducer:
    """Run an IN5 reduction using Mantid's DirectILL workflow algorithms.

    Documentation: https://jollivierill.github.io/ill-in5-libs-docs/
    """

    VANADIUM_WORKSPACE = "Vanadium"
    VANADIUM_INTEGRAL_WORKSPACE = "Vanadium-integral"
    DIAGNOSTICS_WORKSPACE = "diagnostics"
    ELP_WORKSPACE = "ELP_Ref"
    EMPTY_WORKSPACE = "EC"
    CADMIUM_WORKSPACE = "Cadmium"
    # The factors are named "PaalmanPings_ass", "PaalmanPings_assc", ...; the
    # group name is fixed so that it never depends on a user label.
    PAALMAN_PINGS_WORKSPACE = "PaalmanPings"
    # Reference and intermediate workspaces shared by all samples of a batch;
    # deleted at the end of the batch with FreeMemory (reduce() reloads them).
    BATCH_WORKSPACES = (
        VANADIUM_WORKSPACE, VANADIUM_INTEGRAL_WORKSPACE, "Vanadium-epps",
        "Vanadium-Ei", "vana_ELP_Ref", DIAGNOSTICS_WORKSPACE,
        "diagnostics_report", ELP_WORKSPACE, "ELPRefRun", "ELPRefRun-epps",
        "ELPRefRun-Ei", "Ei", EMPTY_WORKSPACE, "scaledEC", CADMIUM_WORKSPACE,
        CADMIUM_WORKSPACE + "_scaled", "transposed", "ws_bg",
    )

    def __init__(self, options: ReductionOptions, mantid_api: Any = None):
        self.options = options
        self.api = mantid_api
        self.config_service = (
            getattr(mantid_api, "ConfigService", None)
            if mantid_api is not None
            else None
        )
        self.samples: List[Any] = []
        self.labels: List[str] = []
        self.empty_runs: Optional[List[Any]] = None
        self.transmissions: List[float] = []
        self.vanadium = None
        self.elp_reference = None
        self.cadmium = None
        self.cadmium_loaded = False
        self.elp_reference_enabled = False
        self.normalisation = "Normalisation Monitor"
        # One SetSample argument dictionary per sample, or None when the
        # self-shielding correction is disabled.
        self.sample_definitions: List[Optional[dict]] = []
        self.memory = _MemoryMonitor()

    def run(self) -> None:
        """Validate configuration, prepare references, and reduce each sample."""
        self._load_mantid()
        self.config_service.setLogLevel(self.options.LogLevel)
        print(f"\nIN5 reduction version {__version__}\n")

        self._prepare_inputs()
        self.normalisation = (
            "Normalisation Time"
            if self.options.NormaliseToTime
            else "Normalisation Monitor"
        )
        if self.options.NormaliseToTime:
            print("WARNING: Normalisation to Time instead of Monitor.")
        else:
            print("Standard Normalisation to Monitor.")

        self._load_reference_workspaces()
        print("\nEntries validated, start processing ...")

        if self.empty_runs is None:
            for sample, label, definition in zip(
                self.samples, self.labels, self.sample_definitions
            ):
                self._reduce_sample_without_container(sample, label, definition)
        else:
            for sample, label, empty, transmission, definition in zip(
                self.samples,
                self.labels,
                self.empty_runs,
                self.transmissions,
                self.sample_definitions,
            ):
                self._reduce_sample_with_container(
                    sample, label, empty, transmission, definition
                )
        self._free_batch_memory()

    def _free_batch_memory(self) -> None:
        """With FreeMemory, delete the batch references once all samples are done."""
        if not self.options.FreeMemory:
            return
        for workspace in self.BATCH_WORKSPACES:
            if self.api.mtd.doesExist(workspace):
                self._delete(workspace)
        self.cadmium_loaded = False
        self.memory.batch_done()

    def _load_mantid(self) -> None:
        if self.api is not None:
            if self.config_service is None:
                raise AttributeError(
                    "An injected Mantid API must provide ConfigService."
                )
            return
        simpleapi = importlib.import_module("mantid.simpleapi")
        kernel = importlib.import_module("mantid.kernel")
        self.api = simpleapi
        self.config_service = kernel.ConfigService

    def _prepare_inputs(self) -> None:
        options = self.options
        self.vanadium      = _first_item(options.Vanadium, "Vanadium")
        self.elp_reference = _first_item(options.ELPReferenceRun, "ELP reference")
        self.cadmium       = _first_item(options.cadmiumRuns, "Cadmium")
        self.samples       = _as_list(options.sampleRuns)
        self.labels        = _as_list(options.OutputLabels)
        self.elp_reference_enabled = bool(options.ELPRef or self.elp_reference)

        if len(self.samples) != len(self.labels):
            raise ValueError("The number of sample labels and runs does not match.")

        if options.emptyRuns is None:
            self.empty_runs = None
            self.transmissions = []
        else:
            self.empty_runs = _as_list(options.emptyRuns)
            if len(self.empty_runs) != len(self.samples):
                raise ValueError(
                    "The number of sample runs and empty runs does not match."
                )
            if self._uses_paalman_pings():
                # The Paalman-Pings factors replace the transmission.
                self.transmissions = [None] * len(self.samples)
                self.sample_definitions = self._prepare_sample_definitions()
                return
            self.transmissions = _as_list(options.sampleTransmission)
            if any(value is None for value in self.transmissions):
                raise ValueError(
                    "emptyRuns requires sampleTransmission: give the sample "
                    "transmission T (0 to 1), one value or one per sample. "
                    "The empty container is subtracted as T * EC."
                )
            if len(self.transmissions) == 1:
                self.transmissions *= len(self.samples)
            elif len(self.transmissions) != len(self.samples):
                raise ValueError(
                    "The number of sample runs and transmission values does not match."
                )

        self.sample_definitions = self._prepare_sample_definitions()

    def _uses_paalman_pings(self) -> bool:
        return (
            self.options.SelfShielding
            and self.options.SelfShieldingMethod != DIRECTILL_SELF_SHIELDING
        )

    def _prepare_sample_definitions(self) -> List[Optional[dict]]:
        """Return the ``SetSample`` arguments of each sample run.

        The geometry and material settings may be one dictionary shared by
        every sample or a list with one dictionary per sample. The container
        geometry and material are optional, but must be given together.
        """
        options = self.options
        count = len(self.samples)
        shape_settings = {
            "Geometry": options.SampleGeometry,
            "Material": options.SampleMaterial,
            "ContainerGeometry": options.ContainerGeometry,
            "ContainerMaterial": options.ContainerMaterial,
        }

        if not options.SelfShielding:
            if any(value is not None for value in shape_settings.values()):
                print(
                    "WARNING: Sample/container geometry or material given but "
                    "SelfShielding is False; no self-shielding correction applied."
                )
            return [None] * count

        if options.SampleGeometry is None or options.SampleMaterial is None:
            raise ValueError(
                "SelfShielding requires both SampleGeometry and SampleMaterial."
            )
        if (options.ContainerGeometry is None) != (options.ContainerMaterial is None):
            raise ValueError(
                "ContainerGeometry and ContainerMaterial must be given together."
            )
        if options.SelfShieldingMethod not in SELF_SHIELDING_METHODS:
            raise ValueError(
                f"Unknown SelfShieldingMethod {options.SelfShieldingMethod!r}; "
                f"choose one of {', '.join(SELF_SHIELDING_METHODS)}."
            )
        if self._uses_paalman_pings():
            # The container terms A_c,sc / A_c,c scale the measured empty
            # container: both must be present, or both absent.
            has_container = options.ContainerGeometry is not None
            if has_container != (self.empty_runs is not None):
                raise ValueError(
                    "Paalman-Pings corrections need ContainerGeometry and "
                    "ContainerMaterial exactly when emptyRuns are given."
                )

        per_sample = {
            key: _per_sample_dicts(value, count, key)
            for key, value in shape_settings.items()
            if value is not None
        }
        return [
            {key: values[index] for key, values in per_sample.items()}
            for index in range(count)
        ]

    def _load_reference_workspaces(self) -> None:
        if self.vanadium is not None:
            print(f"Normalisation vanadium is: {self.vanadium}")
            self.api.DirectILLCollectData(
                Run=self.vanadium,
                OutputWorkspace=self.VANADIUM_WORKSPACE,
                FlatBkgScaling=self.options.flatBkgScaling,
                EPPCreationMethod="EPP Method AUTO",
                ElasticChannel="Fit Elastic Channel",
                Normalisation=self.normalisation,
                OutputEPPWorkspace="Vanadium-epps",
                OutputIncidentEnergyWorkspace="Vanadium-Ei",
                OutputElasticChannelWorkspace="vana_ELP_Ref",
            )
            self.api.DirectILLDiagnostics(
                InputWorkspace=self.VANADIUM_WORKSPACE,
                ElasticPeakDiagnostics="Peak Diagnostics ON",
                OutputWorkspace=self.DIAGNOSTICS_WORKSPACE,
                EPPWorkspace="Vanadium-epps",
                OutputReportWorkspace="diagnostics_report",
            )
            self.api.DirectILLIntegrateVanadium(
                InputWorkspace=self.VANADIUM_WORKSPACE,
                OutputWorkspace=self.VANADIUM_INTEGRAL_WORKSPACE,
                EPPWorkspace="Vanadium-epps",
            )

        if self.elp_reference is not None:
            print(f"Reference ELP run(s): {self.elp_reference}")
            self.elp_reference_enabled = True
            self.api.DirectILLCollectData(
                Run=self.elp_reference,
                OutputWorkspace="ELPRefRun",
                FlatBkgScaling=self.options.flatBkgScaling,
                EPPCreationMethod="EPP Method AUTO",
                ElasticChannel="Fit Elastic Channel",
                Normalisation=self.normalisation,
                OutputEPPWorkspace="ELPRefRun-epps",
                OutputIncidentEnergyWorkspace="ELPRefRun-Ei",
                OutputElasticChannelWorkspace=self.ELP_WORKSPACE,
            )
            self.api.DirectILLDiagnostics(
                InputWorkspace="ELPRefRun",
                ElasticPeakDiagnostics="Peak Diagnostics ON",
                OutputWorkspace=self.DIAGNOSTICS_WORKSPACE,
                EPPWorkspace="ELPRefRun-epps",
                OutputReportWorkspace="diagnostics_report",
            )

    def _reduce_sample_with_container(
        self,
        sample: Any,
        label: str,
        empty: Any,
        transmission: float,
        sample_definition: Optional[dict] = None,
    ) -> None:

        options = self.options
        raw_workspace = label + "-raw"
        print(f'\nprocessing "{label}" from file(s) {sample} ...')

        if self.elp_reference_enabled:
            print(f"Load sample {sample} with the ELP reference ...")
            self.api.DirectILLCollectData(
                Run=sample,
                OutputWorkspace=raw_workspace,
                FlatBkgScaling=0,
                Normalisation=self.normalisation,
                ElasticChannelWorkspace=self.ELP_WORKSPACE,
            )
            self._collect_container(empty, use_incident_energy=False)
            if options.EcShiftELP:
                _roll_workspace(self._workspace(self.EMPTY_WORKSPACE), options.EcShiftELP)
            if self.cadmium is not None:
                self._collect_cadmium(use_incident_energy=False)
        else:
            print("No ELP reference; use the sample as the ELP reference.")
            self.api.DirectILLCollectData(
                Run=sample,
                OutputWorkspace=raw_workspace,
                OutputIncidentEnergyWorkspace="Ei",
                Normalisation=self.normalisation,
                OutputElasticChannelWorkspace=self.ELP_WORKSPACE,
            )
            self._collect_container(empty, use_incident_energy=True)
            if options.EcShiftELP:
                _roll_workspace(self._workspace(self.EMPTY_WORKSPACE), options.EcShiftELP)
            if self.cadmium is not None:
                self._collect_cadmium(use_incident_energy=True)

        if self._uses_paalman_pings():
            processed_workspace = self._correct_with_paalman_pings(
                raw_workspace, label, sample_definition
            )
        else:
            processed_workspace = self._correct_with_transmission(
                raw_workspace, label, empty, transmission, sample_definition
            )
        self._run_reduction(processed_workspace, label, has_container=True)
        self._save_outputs(label, has_container=True)
        self._free_memory(label)

    def _correct_with_transmission(
        self,
        raw_workspace: str,
        label: str,
        empty: Any,
        transmission: float,
        sample_definition: Optional[dict],
    ) -> Any:
        """Subtract backgrounds as ``S = M - T * EC - (1 - T) * Cd``.

        With ``SelfShieldingMethod="DirectILL"`` the result is then divided by
        the Monte Carlo self-shielding factor (see
        :meth:`_apply_directill_self_shielding`).
        """
        result_workspace = label + "-EC"
        print(
            f"Remove empty cell: {empty} with transmission {transmission}: "
            f"S = M - {transmission} * EC ..."
        )
        try:
            self.api.DirectILLApplySelfShielding(
                InputWorkspace=raw_workspace,
                OutputWorkspace=result_workspace,
                EmptyContainerWorkspace=self.EMPTY_WORKSPACE,
                EmptyContainerScaling=transmission,
            )
        except RuntimeError:
            self._subtract_container_fallback(
                raw_workspace, result_workspace, transmission
            )

        if self.cadmium is not None:
            print(
                f"Correct for Cd background: S = M - T * EC - (1 - T) * Cd \n"
                f" =  M - {transmission:2g} * EC - ({1.0 - transmission:.2g} * Cd) ..."
            )
            self._subtract_cadmium(self.CADMIUM_WORKSPACE, result_workspace, transmission)

        processed_workspace = self._prepare_sample_workspace(result_workspace)
        return self._apply_self_shielding(
            processed_workspace, label, sample_definition
        )

    def _correct_with_paalman_pings(
        self, raw_workspace: str, label: str, sample_definition: dict
    ) -> Any:
        """Correct sample and container in the Paalman-Pings formalism.

        Cadmium (dark) counts are in both the sample and the empty-container
        measurements, so they are removed from both before
        ``S = (M' - A_c,sc / A_c,c * EC') / A_s,sc`` with ``X' = X - Cd``.
        """
        sample_workspace = raw_workspace
        container_workspace = self.EMPTY_WORKSPACE
        if self.cadmium is not None:
            print("Correct for Cd background: M' = M - Cd, EC' = EC - Cd ...")
            sample_workspace = label + "-Cd"
            container_workspace = label + "-EC-Cd"
            self.api.Minus(
                LHSWorkspace=raw_workspace,
                RHSWorkspace=self.CADMIUM_WORKSPACE,
                OutputWorkspace=sample_workspace,
            )
            self.api.Minus(
                LHSWorkspace=self.EMPTY_WORKSPACE,
                RHSWorkspace=self.CADMIUM_WORKSPACE,
                OutputWorkspace=container_workspace,
            )

        processed_workspace = self._prepare_sample_workspace(sample_workspace)
        return self._apply_self_shielding(
            processed_workspace, label, sample_definition, container_workspace
        )

    def _collect_container(self, empty: Any, use_incident_energy: bool) -> None:
        arguments = {
            "Run": empty,
            "OutputWorkspace": self.EMPTY_WORKSPACE,
            "Normalisation": self.normalisation,
            "FlatBkgScaling": 0,
            "ElasticChannelWorkspace": self.ELP_WORKSPACE,
        }
        if use_incident_energy:
            arguments["IncidentEnergyWorkspace"] = "Ei"
        self.api.DirectILLCollectData(**arguments)

    def _collect_cadmium(self, use_incident_energy: bool) -> None:
        """Load the cadmium on the TOF axis of the current sample.

        With a common ``ELPReferenceRun`` every sample shares one elastic
        channel, so the cadmium is loaded once per batch. Otherwise each
        sample is its own elastic reference (and gives its own ``Ei``), so the
        cadmium is reloaded for every sample, like the empty container;
        re-using the first sample's cadmium would give mismatched TOF axes.
        """
        if self.cadmium_loaded and not use_incident_energy:
            return

        arguments = {
            "Run": self.cadmium,
            "OutputWorkspace": self.CADMIUM_WORKSPACE,
            "Normalisation": self.normalisation,
            "FlatBkgScaling": 0,
            "ElasticChannelWorkspace": self.ELP_WORKSPACE,
        }
        if use_incident_energy:
            arguments["IncidentEnergyWorkspace"] = "Ei"
        self.api.DirectILLCollectData(**arguments)
        self.cadmium_loaded = True

    def _subtract_container_fallback(
        self, raw_workspace: str, result_workspace: str, transmission: float
    ) -> None:
        print(
            "\nWARNING: Mantid self-shielding subtraction failed. "
            "Applying direct container subtraction instead.\n"
        )
        raw = self._workspace(raw_workspace)
        empty = self._workspace(self.EMPTY_WORKSPACE)
        print(
            f"Sample dimensions: x={raw.getDimension(0).getNBins()}, "
            f"y={raw.getDimension(1).getNBins()}"
        )
        print(
            f"Container dimensions: x={empty.getDimension(0).getNBins()}, "
            f"y={empty.getDimension(1).getNBins()}"
        )
        self.api.Scale(
            InputWorkspace=self.EMPTY_WORKSPACE,
            Factor=transmission,
            OutputWorkspace="scaledEC",
        )
        self.api.Minus(
            LHSWorkspace=raw_workspace,
            RHSWorkspace="scaledEC",
            OutputWorkspace=result_workspace,
            AllowDifferentNumberSpectra=True,
        )
        self._delete("scaledEC")

    def _reduce_sample_without_container(
        self, sample: Any, label: str, sample_definition: Optional[dict] = None
    ) -> None:
        raw_workspace = label + "-raw"
        print(f'\nprocessing "{label}" from file(s) {sample} ...')
        arguments = {
            "Run": sample,
            "OutputWorkspace": raw_workspace,
            "Normalisation": self.normalisation,
            "OutputEPPWorkspace": "Epp",
        }
        if self.elp_reference is not None:
            arguments["ElasticChannelWorkspace"] = self.ELP_WORKSPACE
        self.api.DirectILLCollectData(**arguments)

        processed_workspace = self._prepare_sample_workspace(raw_workspace)
        processed_workspace = self._apply_self_shielding(
            processed_workspace, label, sample_definition
        )
        self._run_reduction(processed_workspace, label, has_container=False)
        self._save_outputs(label, has_container=False)
        self._free_memory(label)

    def _prepare_sample_workspace(self, workspace_name: str) -> Any:
        first_mask = self.api.MaskAngle(
            Workspace=workspace_name, MinAngle=0, MaxAngle=self.options.min2Theta
        )
        second_mask = self.api.MaskAngle(
            Workspace=workspace_name,
            MinAngle=self.options.max2Theta,
            MaxAngle=146.0 if self.empty_runs is not None else 136.0,
        )
        print(
            f"The algorithm has masked {first_mask.size + second_mask.size} detectors"
        )

        detector_ids = self.options.MaskdetectorIDs
        if detector_ids is not None:
            detector_ids = _as_list(detector_ids)
            count = len(detector_ids)
            print(
                f"\nMask detectors: Mask {count} detectors "
                f"({count / (384 * 256) * 100.0:.2f}% total) ...\n"
            )
            self.api.MaskDetectors(workspace_name, DetectorList=detector_ids)

        if self.options.MaskFile is not None:
            print(f"Mask from file: {self.options.MaskFile} applied to the data ...")
            mask_workspace = self.api.LoadMask("IN5", self.options.MaskFile)
            self.api.MaskDetectors(
                workspace_name, MaskedWorkspace=mask_workspace
            )

        workspace = self._workspace(workspace_name)
        if self.options.flatBkgScaling != 0.0:
            print(
                f"Process flat background removal with scaling "
                f"{self.options.flatBkgScaling} ..."
            )
            workspace = _subtract_flat_background(
                workspace,
                self.options.flatBkgScaling,
                mantid_api=self.api,
            )
        return workspace

    def _apply_self_shielding(
        self,
        workspace: Any,
        label: str,
        sample_definition: Optional[dict],
        container_workspace: Optional[str] = None,
    ) -> Any:
        """Correct the background-subtracted sample for self-shielding.

        Mantid's ``SetSample`` attaches the sample (and container) shape and
        material to the workspace, then the ``SelfShieldingMethod`` computes
        and applies the attenuation factors. It runs after the cadmium,
        masking and flat-background steps, just before ``DirectILLReduction``.
        ``container_workspace`` is the measured empty container, used only by
        the Paalman-Pings methods.

        The correction can take from minutes to hours per sample: a warning is
        printed first, then a progress bar follows each step (see
        :class:`_ProgressBar`).
        """
        if sample_definition is None:
            return workspace

        method = self.options.SelfShieldingMethod
        print(f"Self-shielding correction with the {method} method ...")
        self.api.SetSample(InputWorkspace=workspace, **sample_definition)
        progress = self._self_shielding_progress(workspace, sample_definition)

        with progress:
            if method == DIRECTILL_SELF_SHIELDING:
                return self._apply_directill_self_shielding(workspace, label, progress)

            if method == PAALMAN_PINGS_MONTE_CARLO:
                self._paalman_pings_monte_carlo_factors(
                    workspace, sample_definition, progress
                )
            else:
                self._paalman_pings_numerical_factors(workspace, progress)

            corrected_workspace = label + "-ppc"
            with progress.step():
                self._apply_paalman_pings_factors(
                    workspace, corrected_workspace, container_workspace
                )
        return self._workspace(corrected_workspace)

    def _self_shielding_progress(
        self, workspace: Any, sample_definition: dict
    ) -> "_ProgressBar":
        """Warn that the correction is slow and return its progress bar.

        The steps match those run by the ``SelfShieldingMethod``. Their
        durations are kept for the Mantid session, so from the second sample
        with the same data size and settings, the warning gives the expected
        duration and the bar the time left.
        """
        options = self.options
        method = options.SelfShieldingMethod
        try:
            size = (workspace.getNumberHistograms(), workspace.blocksize())
        except AttributeError:
            size = None
        simulation = (
            f"{options.EventsPerPoint} events per point, {options.SimulationInstrument}"
            + (
                f" {options.SparseInstrumentRows} x {options.SparseInstrumentColumns}"
                if options.SimulationInstrument == "Sparse Instrument"
                else ""
            )
        )
        if method == DIRECTILL_SELF_SHIELDING:
            steps = [
                ("wavelength", "Convert the data to wavelength", False),
                ("simulation", "Monte Carlo simulation of the sample factor", True),
                ("apply", "Divide by the self-shielding factor", False),
            ]
            work = f"a Monte Carlo simulation ({simulation})"
            context = (method, size, simulation)
        elif method == PAALMAN_PINGS_MONTE_CARLO:
            has_container = "ContainerGeometry" in sample_definition
            factors = [
                name
                for name, _, with_container, _ in PAALMAN_PINGS_FACTORS
                if has_container or not with_container
            ]
            steps = (
                [("wavelength", "Convert the data to wavelength", False)]
                + [
                    ("monte-carlo", f"Monte Carlo simulation of {PAALMAN_PINGS_SYMBOLS[name]}", True)
                    for name in factors
                ]
                + [("apply", "Apply the Paalman-Pings factors", False)]
            )
            work = f"{len(factors)} Monte Carlo simulations ({simulation})"
            context = (method, size, simulation, self._beam_size(sample_definition))
        else:
            steps = [
                ("wavelength", "Convert the data to wavelength", False),
                ("integration", "Numerical integration (PaalmanPingsAbsorptionCorrection)", True),
                ("tof", "Convert the factors to TOF", False),
                ("apply", "Apply the Paalman-Pings factors", False),
            ]
            work = f"a numerical integration (element size {options.ElementSize:g} mm)"
            context = (
                method, size, options.ElementSize, options.NumberOfWavelengthPoints,
                str(sample_definition),
            )

        progress = _ProgressBar("Self-shielding", steps, context)
        data = f" on {size[0]} spectra x {size[1]} channels" if size else ""
        expected = progress.expected_total()
        print(
            f"\nWARNING: the {method} self-shielding correction runs {work}{data}. "
            "It can take a long time (from seconds to hours per sample, depending "
            "on the settings); do not stop or close Mantid meanwhile."
        )
        if expected is None:
            print(
                "Expected duration: not known yet (it is measured on this sample "
                "and used to estimate the next ones)."
            )
        else:
            print(
                f"Expected duration: about {_format_duration(expected)}, as "
                "measured with the same settings in this session."
            )
        print(
            "Progress is shown in a window."
            if _in_workbench()
            else "Progress is shown below."
        )
        return progress

    def _apply_paalman_pings_factors(
        self,
        workspace: Any,
        corrected_workspace: str,
        container_workspace: Optional[str],
    ) -> None:
        """Apply the Paalman-Pings factors to TOF data.

        Same operations, in the same order, as Mantid's
        ``ApplyPaalmanPingsCorrection`` for TOF data, with its
        ``corrections_type`` sample log: ``S = (M - EC * A_c,sc / A_c,c) /
        A_s,sc`` with the empty container rebinned to the factors, or
        ``S = M / A_s,s`` without container.

        ``ApplyPaalmanPingsCorrection`` itself is not called because, in
        Mantid 6.13, each call leaks memory (about 3 GB for IN5 data) and leaves
        hidden intermediate workspaces of the size of the data.
        """
        group = self.PAALMAN_PINGS_WORKSPACE
        if container_workspace is None:
            print("S = M / A_ss ...")
            self.api.Divide(
                LHSWorkspace=workspace,
                RHSWorkspace=f"{group}_ass",
                OutputWorkspace=corrected_workspace,
            )
            correction_type = "sample_corrections_only"
        else:
            print("S = (M - A_csc / A_cc * EC) / A_ssc ...")
            container = group + "-container"
            ratio = group + "-acsc-over-acc"
            self.api.RebinToWorkspace(
                WorkspaceToRebin=container_workspace,
                WorkspaceToMatch=f"{group}_acc",
                OutputWorkspace=container,
            )
            self.api.Divide(
                LHSWorkspace=f"{group}_acsc",
                RHSWorkspace=f"{group}_acc",
                OutputWorkspace=ratio,
            )
            self.api.Multiply(
                LHSWorkspace=container, RHSWorkspace=ratio, OutputWorkspace=container
            )
            self.api.Minus(
                LHSWorkspace=workspace,
                RHSWorkspace=container,
                OutputWorkspace=corrected_workspace,
            )
            self.api.Divide(
                LHSWorkspace=corrected_workspace,
                RHSWorkspace=f"{group}_assc",
                OutputWorkspace=corrected_workspace,
            )
            self._delete(ratio)
            self._delete(container)
            correction_type = "sample_and_can_corrections"
        self.api.AddSampleLog(
            Workspace=corrected_workspace,
            LogName="corrections_type",
            LogType="String",
            LogText=correction_type,
        )

    def _apply_directill_self_shielding(
        self, workspace: Any, label: str, progress: "_ProgressBar"
    ) -> Any:
        """Divide by the Monte Carlo self-shielding factor of the sample.

        The container has already been subtracted with the transmission:
        ``S = (M - T * EC - (1 - T) * Cd) / A_s``.

        The factor is computed as by Mantid's ``DirectILLSelfShielding``:
        conversion to wavelength, ``MonteCarloAbsorption`` with the same seed
        and simulation instrument, and conversion back to TOF. The only
        difference is the interpolation from the simulated points to every
        detector. ``DirectILLSelfShielding`` forces ``"CSpline"``, whose cost in
        Mantid 6.13 grows with the square of the number of TOF channels: hours
        per sample for IN5's 1024 channels. ``"Linear"`` (Mantid's default)
        takes seconds and gives the same factor (relative difference below
        1e-5, far under the Monte Carlo noise).
        """
        options = self.options
        correction_workspace = label + "-self-shielding"
        wavelength_workspace = correction_workspace + "-wavelength"
        corrected_workspace = label + "-ssc"
        sparse = options.SimulationInstrument == "Sparse Instrument"
        print(
            f"{options.SimulationInstrument}, "
            f"{options.EventsPerPoint} events per point ..."
        )
        simulation = {
            "InputWorkspace": wavelength_workspace,
            "OutputWorkspace": wavelength_workspace,
            "EventsPerPoint": options.EventsPerPoint,
            "Interpolation": "Linear",
            "SeedValue": MONTE_CARLO_SEED,
            "SparseInstrument": sparse,
        }
        if sparse:
            simulation["NumberOfDetectorRows"] = options.SparseInstrumentRows
            simulation["NumberOfDetectorColumns"] = options.SparseInstrumentColumns

        with progress.step():
            self.api.ConvertUnits(
                InputWorkspace=workspace,
                OutputWorkspace=wavelength_workspace,
                Target="Wavelength",
                EMode="Direct",
            )
        with progress.step():
            self.api.MonteCarloAbsorption(**simulation)
            self.api.ConvertUnits(
                InputWorkspace=wavelength_workspace,
                OutputWorkspace=correction_workspace,
                Target="TOF",
                EMode="Direct",
            )
            self._delete(wavelength_workspace)

        with progress.step():
            self.api.DirectILLApplySelfShielding(
                InputWorkspace=workspace,
                OutputWorkspace=corrected_workspace,
                SelfShieldingCorrectionWorkspace=correction_workspace,
            )
        return self._workspace(corrected_workspace)

    def _paalman_pings_monte_carlo_factors(
        self, workspace: Any, sample_definition: dict, progress: "_ProgressBar"
    ) -> None:
        """Simulate the Paalman-Pings factors in TOF with Monte Carlo.

        This runs the steps of Mantid's ``PaalmanPingsMonteCarloAbsorption``
        (``Shape="Preset"``, direct geometry) as separate algorithms, with the
        same options and therefore the same result: the data are converted to
        wavelength (the incident energy comes from the ``Ei`` sample log), the
        beam is set, and ``MonteCarloAbsorption`` is run once per factor with
        the sample and/or container rebuilt by ``SetSample`` from
        ``sample_definition``, before converting back to TOF.

        ``PaalmanPingsMonteCarloAbsorption`` itself is not called because, in
        Mantid 6.13, the memory of the workspaces made by its internal child
        algorithms is never released: each call leaks about four full-size
        workspaces (10 GB for IN5), which no workspace deletion can recover.
        """
        options = self.options
        beam_height, beam_width = self._beam_size(sample_definition)
        sparse = options.SimulationInstrument == "Sparse Instrument"
        print(
            f"{options.SimulationInstrument}, {options.EventsPerPoint} events "
            f"per point, beam {beam_width:g} x {beam_height:g} cm ..."
        )
        monte_carlo = {
            "EventsPerPoint": options.EventsPerPoint,
            "Interpolation": "Linear",
            "MaxScatterPtAttempts": 5000,
            "SeedValue": MONTE_CARLO_SEED,
            "SparseInstrument": sparse,
        }
        if sparse:
            monte_carlo["NumberOfDetectorRows"] = options.SparseInstrumentRows
            monte_carlo["NumberOfDetectorColumns"] = options.SparseInstrumentColumns

        wavelength = self.PAALMAN_PINGS_WORKSPACE + "-wavelength"
        with progress.step():
            self.api.ConvertUnits(
                InputWorkspace=workspace,
                OutputWorkspace=wavelength,
                Target="Wavelength",
                EMode="Direct",
            )
            self.api.SetBeam(
                InputWorkspace=wavelength,
                Geometry={"Shape": "Slit", "Width": beam_width, "Height": beam_height},
            )
        empty_sample = getattr(self.api, "Sample", None) or importlib.import_module(
            "mantid.api"
        ).Sample
        sample_part = {
            key: sample_definition[key] for key in ("Geometry", "Material")
        }
        container_part = {
            key: sample_definition[key]
            for key in ("ContainerGeometry", "ContainerMaterial")
            if key in sample_definition
        }

        factors = []
        for factor, with_sample, with_container, scattering in PAALMAN_PINGS_FACTORS:
            if with_container and not container_part:
                continue
            factor_in_wavelength = f"{self.PAALMAN_PINGS_WORKSPACE}-{factor}-wavelength"
            factor_workspace = f"{self.PAALMAN_PINGS_WORKSPACE}_{factor}"
            with progress.step():
                # Rebuild the sample with SetSample: shapes taken from the
                # workspace into Python and set back would be owned by Python,
                # and deleting a workspace holding them aborts Mantid.
                self._workspace(wavelength).setSample(empty_sample())
                self.api.SetSample(
                    InputWorkspace=wavelength,
                    **(sample_part if with_sample else {}),
                    **(container_part if with_container else {}),
                )
                self.api.MonteCarloAbsorption(
                    InputWorkspace=wavelength,
                    OutputWorkspace=factor_in_wavelength,
                    SimulateScatteringPointIn=scattering,
                    **monte_carlo,
                )
                self.api.ConvertUnits(
                    InputWorkspace=factor_in_wavelength,
                    OutputWorkspace=factor_workspace,
                    Target="TOF",
                    EMode="Direct",
                )
                self._delete(factor_in_wavelength)
            factors.append(factor_workspace)
        self._delete(wavelength)
        self.api.GroupWorkspaces(
            InputWorkspaces=factors, OutputWorkspace=self.PAALMAN_PINGS_WORKSPACE
        )

    def _paalman_pings_numerical_factors(
        self, workspace: Any, progress: "_ProgressBar"
    ) -> None:
        """Integrate the Paalman-Pings factors numerically, returned in TOF.

        ``PaalmanPingsAbsorptionCorrection`` needs wavelength input and
        ignores the incident energy: it takes lambda_i = lambda_f. The data are
        converted with the direct-geometry final wavelength, which is exact at
        the elastic line and approximate for large energy transfers.
        """
        options = self.options
        print(
            f"Element size {options.ElementSize:g} mm. WARNING: elastic "
            "approximation (lambda_i = lambda_f) ..."
        )
        wavelength_workspace = self.PAALMAN_PINGS_WORKSPACE + "-wavelength"
        factors_in_wavelength = self.PAALMAN_PINGS_WORKSPACE + "-factors-wavelength"
        with progress.step():
            self.api.ConvertUnits(
                InputWorkspace=workspace,
                OutputWorkspace=wavelength_workspace,
                Target="Wavelength",
                EMode="Direct",
            )
        arguments = {
            "InputWorkspace": wavelength_workspace,
            "OutputWorkspace": factors_in_wavelength,
            "ElementSize": options.ElementSize,
        }
        if options.NumberOfWavelengthPoints is not None:
            arguments["NumberOfWavelengthPoints"] = options.NumberOfWavelengthPoints
        with progress.step():
            self.api.PaalmanPingsAbsorptionCorrection(**arguments)

        factors = []
        with progress.step():
            for name in self._workspace(factors_in_wavelength).getNames():
                factor = f"{self.PAALMAN_PINGS_WORKSPACE}_{name.rsplit('_', 1)[-1]}"
                self.api.ConvertUnits(
                    InputWorkspace=name,
                    OutputWorkspace=factor,
                    Target="TOF",
                    EMode="Direct",
                )
                self.api.RebinToWorkspace(
                    WorkspaceToRebin=factor,
                    WorkspaceToMatch=workspace,
                    OutputWorkspace=factor,
                )
                factors.append(factor)
        self._delete(wavelength_workspace)
        self._delete(factors_in_wavelength)
        self.api.GroupWorkspaces(
            InputWorkspaces=factors, OutputWorkspace=self.PAALMAN_PINGS_WORKSPACE
        )

    def _beam_size(self, sample_definition: dict) -> tuple:
        """Return the (height, width) of the simulated beam in cm.

        Unless ``BeamHeight``/``BeamWidth`` are given, the beam is twice the
        size of the outermost shape (container if any), so that it fully
        illuminates the sample and container, as ``DirectILLAutoProcess`` does.
        """
        options = self.options
        if options.BeamHeight is not None and options.BeamWidth is not None:
            return options.BeamHeight, options.BeamWidth
        geometry = sample_definition.get(
            "ContainerGeometry", sample_definition["Geometry"]
        )
        size_key = next(
            (key for key in ("Width", "OuterRadius", "Radius") if key in geometry),
            None,
        )
        if "Height" not in geometry or size_key is None:
            raise ValueError(
                "Cannot derive the beam size from the geometry; "
                "set BeamHeight and BeamWidth (cm)."
            )
        height = options.BeamHeight or 2.0 * float(geometry["Height"])
        width = options.BeamWidth or 2.0 * float(geometry[size_key])
        return height, width

    def _run_reduction(
        self, input_workspace: Any, label: str, has_container: bool
    ) -> None:
        arguments = {
            "InputWorkspace": input_workspace,
            "OutputWorkspace": label + "-sqw",
            "QBinningParams": self.options.qBin,
            "EnergyRebinning": self.options.eBin,
            "OutputSofThetaEnergyWorkspace": label + "-stw",
        }
        if self.vanadium is not None:
            arguments["IntegratedVanadiumWorkspace"] = (
                self.VANADIUM_INTEGRAL_WORKSPACE
            )
        if self.vanadium is not None or (
            has_container and self.elp_reference_enabled
        ):
            arguments["DiagnosticsWorkspace"] = self.DIAGNOSTICS_WORKSPACE
        self.api.DirectILLReduction(**arguments)

    def _save_outputs(self, label: str, has_container: bool) -> None:
        if self.options.SaveNexusSQW:
            filename = self._sqw_filename(label, has_container)
            _remove_existing_file(filename)
            self.api.SaveNexus(
                InputWorkspace=label + "-sqw", Filename=filename
            )

        if self.options.SaveNexusSTW:
            self._save_stw(label, has_container)

        if self.options.SaveNXSpe:
            self._save_nxspe(label, has_container)

    def _sqw_filename(self, label: str, has_container: bool) -> str:
        scale = self.options.flatBkgScaling
        if scale == 0.0:
            return label + "-sqw.nxs"
        prefix = "-fBG" if has_container else "-fBS="
        scale_label = f"{scale:.2f}".replace(".", "p")
        return f"{label}{prefix}{scale_label}-sqw.nxs"

    def _save_stw(self, label: str, has_container: bool) -> None:
        groups = self.options.NbGroups
        scale = self.options.flatBkgScaling
        if groups is not None:
            workspace = self._workspace(label + "-stw")
            theta = workspace.getAxis(1).extractValues()
            delta_theta = (theta[-1] - theta[0]) / groups
            self.api.Transpose(workspace, OutputWorkspace="transposed")
            self.api.Rebin(
                "transposed", delta_theta, OutputWorkspace="transposed"
            )
            grouped_name = label + "-groups-stw"
            self.api.Transpose(
                "transposed", OutputWorkspace=grouped_name
            )
            filename = self._grouped_stw_filename(
                label, groups, has_container
            )
            _remove_existing_file(filename)
            self.api.SaveNexus(
                InputWorkspace=grouped_name, Filename=filename
            )
            return

        if has_container:
            print("WARNING: NbGroups is not defined; saving ungrouped STW.")
        filename = label + "-stw.nxs"
        if scale != 0.0 and (not has_container or groups is None):
            scale_label = f"{scale:.2f}".replace(".", "p")
            filename = f"{label}-fBS={scale_label}-stw.nxs"
        _remove_existing_file(filename)
        self.api.SaveNexus(InputWorkspace=label + "-stw", Filename=filename)

    def _grouped_stw_filename(
        self, label: str, groups: int, has_container: bool
    ) -> str:
        filename = f"{label}-{groups}-groups-stw.nxs"
        if self.options.flatBkgScaling != 0.0 and not has_container:
            scale = f"{self.options.flatBkgScaling:.2f}".replace(".", "p")
            filename = f"{label}-fBS={scale}-{groups}-groups-stw.nxs"
        return filename

    def _save_nxspe(self, label: str, has_container: bool) -> None:
        workspace = self._workspace(label + "-stw")
        if self.options.ELPCorrection:
            workspace = _correct_elp_position(workspace, self.api)
        filename = label + "-stw.nxspe"
        if self.options.flatBkgScaling != 0.0 and not has_container:
            scale = f"{self.options.flatBkgScaling:.2f}".replace(".", "p")
            filename = f"{label}-fBS={scale}-stw.nxspe"
        _remove_existing_file(filename)
        try:
            self.api.SaveNXSPE(InputWorkspace=workspace, Filename=filename)
        except ValueError:
            print(f"ERROR: Cannot write the file {filename}.")

    def _free_memory(self, label: str) -> None:
        if not self.options.FreeMemory:
            return
        names = _all_workspace_names(self.api.mtd, self.config_service.Instance())
        workspaces = [name for name in names if label in name]
        workspaces.extend(name for name in names if "__TMP0x" in name)
        # The Paalman-Pings factors are recomputed for every sample.
        workspaces.extend(
            name for name in names if name.startswith(self.PAALMAN_PINGS_WORKSPACE)
        )
        for workspace in dict.fromkeys(workspaces):
            # Deleting a group also deletes its members.
            if self.api.mtd.doesExist(workspace):
                self._delete(workspace)
        self.memory.sample_done()

    def _delete(self, workspace: str) -> None:
        self.api.DeleteWorkspace(workspace)
        # Otherwise its memory may still be in use during the next step.
        _forget_deleted_workspaces()

    def _workspace(self, name: str) -> Any:
        return self.api.mtd[name]

    def _subtract_cadmium(
        self, cadmium_workspace: str, sample_workspace: str, transmission: float
    ) -> None:
        scaled_workspace = cadmium_workspace + "_scaled"
        self.api.Scale(
            InputWorkspace=cadmium_workspace,
            OutputWorkspace=scaled_workspace,
            Factor=1.0 - transmission,
        )
        self.api.Minus(
            LHSWorkspace=sample_workspace,
            RHSWorkspace=scaled_workspace,
            OutputWorkspace=sample_workspace,
        )


def reduce(
    Vanadium=None,
    ELPReferenceRun=None,
    OutputLabels=None,
    sampleRuns=None,
    emptyRuns=None,
    cadmiumRuns=None,
    flatBkgScaling=0.0,
    sampleTransmission=None,
    EcShiftELP=False,
    SaveNexusSQW=False,
    SaveNexusSTW=False,
    SaveNXSpe=False,
    MaskdetectorIDs=None,
    MaskFile=None,
    NbGroups=None,
    qBin=None,
    eBin=None,
    NormaliseToTime=False,
    min2Theta=5.0,
    max2Theta=135.0,
    ELPRef=False,
    ELPCorrection=False,
    FreeMemory=False,
    LogLevel=3,
    SelfShielding=False,
    SampleGeometry=None,
    SampleMaterial=None,
    ContainerGeometry=None,
    ContainerMaterial=None,
    SimulationInstrument="Sparse Instrument",
    SparseInstrumentRows=5,
    SparseInstrumentColumns=20,
    EventsPerPoint=300,
    SelfShieldingMethod="DirectILL",
    BeamHeight=None,
    BeamWidth=None,
    ElementSize=1.0,
    NumberOfWavelengthPoints=None,
):
    """Reduce IN5 runs while preserving the original script-level API.

    Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

    ``sampleRuns`` and ``OutputLabels`` may be scalar values or flat iterables;
    each sample run is reduced separately using its matching output label.
    When empty-cell subtraction is enabled, ``emptyRuns`` must have one entry
    per sample run, and ``sampleTransmission`` must then be given explicitly
    (a ``ValueError`` is raised otherwise, except with a Paalman-Pings
    ``SelfShieldingMethod``, which computes it). A single transmission value
    is applied to every sample; when multiple values are supplied, there must
    be one per sample.
    Cadmium and vanadium are single reference runs collected once per batch.
    Cadmium correction follows ``S = M - T * EC - (1 - T) * Cd``.

    Set ``SelfShielding=True`` to correct the sample for self-shielding
    (self-absorption), after the cadmium, masking and flat-background steps.
    ``SampleGeometry`` and ``SampleMaterial`` are required ``SetSample``
    dictionaries, for example::

        SampleGeometry={"Shape": "HollowCylinder", "Height": 4.0,
                        "InnerRadius": 0.5, "OuterRadius": 0.6,
                        "Center": [0.0, 0.0, 0.0]},
        SampleMaterial={"ChemicalFormula": "V",
                        "SampleNumberDensity": 0.0722},

    ``ContainerGeometry`` and ``ContainerMaterial`` add the container. Each
    dictionary may instead be a list with one entry per sample.
    ``SelfShieldingMethod`` chooses the Mantid correction:

    * ``"DirectILL"`` (default): the calculation of
      ``DirectILLSelfShielding`` with linear instead of spline interpolation
      (same factor, hours faster for IN5),
      ``S = (M - T * EC - (1 - T) * Cd) / A_s,sc`` with ``T`` the
      ``sampleTransmission``.
    * ``"PaalmanPingsMonteCarlo"``: the calculation of
      ``PaalmanPingsMonteCarloAbsorption``, run step by step (the algorithm
      itself leaks memory in Mantid 6.13).
    * ``"PaalmanPingsNumerical"``: ``PaalmanPingsAbsorptionCorrection``
      (numerical integration; elastic approximation lambda_i = lambda_f).

    Both Paalman-Pings methods apply the factors as
    ``ApplyPaalmanPingsCorrection`` does:
    ``S = ((M - Cd) - A_c,sc / A_c,c * (EC - Cd)) / A_s,sc``, or
    ``S = M / A_s,s`` without container (cadmium is only used together with
    ``emptyRuns``); ``sampleTransmission`` is not used.
    They need ``ContainerGeometry``/``ContainerMaterial`` exactly when
    ``emptyRuns`` are given.

    ``SimulationInstrument`` ("Sparse Instrument" or "Full Instrument"),
    ``SparseInstrumentRows``, ``SparseInstrumentColumns`` and
    ``EventsPerPoint`` tune the Monte Carlo methods; ``BeamHeight`` and
    ``BeamWidth`` (cm, default twice the outermost shape) set the
    Paalman-Pings Monte Carlo beam; ``ElementSize`` (mm) and
    ``NumberOfWavelengthPoints`` tune the numerical integration. The vanadium
    is not corrected, and multiple scattering is not corrected.

    ``FreeMemory=True`` deletes each sample's workspaces after saving, and the
    shared references (vanadium, empty container, cadmium, ELP) at the end,
    then returns the freed memory to the system.
    """
    options = ReductionOptions(
        Vanadium=Vanadium,
        ELPReferenceRun=ELPReferenceRun,
        OutputLabels=OutputLabels,
        sampleRuns=sampleRuns,
        emptyRuns=emptyRuns,
        cadmiumRuns=cadmiumRuns,
        flatBkgScaling=flatBkgScaling,
        sampleTransmission=sampleTransmission,
        EcShiftELP=EcShiftELP,
        SaveNexusSQW=SaveNexusSQW,
        SaveNexusSTW=SaveNexusSTW,
        SaveNXSpe=SaveNXSpe,
        MaskdetectorIDs=MaskdetectorIDs,
        MaskFile=MaskFile,
        NbGroups=NbGroups,
        qBin=qBin,
        eBin=eBin,
        NormaliseToTime=NormaliseToTime,
        min2Theta=min2Theta,
        max2Theta=max2Theta,
        ELPRef=ELPRef,
        ELPCorrection=ELPCorrection,
        FreeMemory=FreeMemory,
        LogLevel=LogLevel,
        SelfShielding=SelfShielding,
        SampleGeometry=SampleGeometry,
        SampleMaterial=SampleMaterial,
        ContainerGeometry=ContainerGeometry,
        ContainerMaterial=ContainerMaterial,
        SimulationInstrument=SimulationInstrument,
        SparseInstrumentRows=SparseInstrumentRows,
        SparseInstrumentColumns=SparseInstrumentColumns,
        EventsPerPoint=EventsPerPoint,
        SelfShieldingMethod=SelfShieldingMethod,
        BeamHeight=BeamHeight,
        BeamWidth=BeamWidth,
        ElementSize=ElementSize,
        NumberOfWavelengthPoints=NumberOfWavelengthPoints,
    )
    IN5Reducer(options).run()


def _as_list(value: Any) -> list:
    """Return a scalar as a one-item list without splitting strings."""
    if isinstance(value, (str, bytes)) or not hasattr(value, "__iter__"):
        return [value]
    return list(value)


def _per_sample_dicts(value: Any, count: int, description: str) -> List[dict]:
    """Expand one settings dictionary, or a per-sample list, to ``count`` items."""
    if isinstance(value, dict):
        return [value] * count
    values = list(value)
    if len(values) == 1:
        values *= count
    if len(values) != count:
        raise ValueError(
            f"The number of {description} entries ({len(values)}) and "
            f"sample runs ({count}) does not match."
        )
    if not all(isinstance(item, dict) for item in values):
        raise TypeError(f"Each {description} entry must be a dictionary.")
    return values


def _first_item(value: Any, description: str) -> Any:
    """Preserve legacy behavior: use and report the first item of a run list."""
    if isinstance(value, (list, tuple)):
        if not value:
            return None
        print(f"WARNING: {description} should not be a list; using its first item.")
        return value[0]
    return value


def _remove_existing_file(filename: str) -> None:
    """Remove a prior output file so Mantid can write the new result."""
    print(f"Save in file: {filename}")
    try:
        os.remove(filename)
    except FileNotFoundError:
        pass


def _correct_elp_position(workspace: Any, mantid_api: Any = None) -> Any:
    """Align each spectrum's elastic peak to the zero-energy channel."""
    api = mantid_api or _load_mantid_api()
    print("WARNING: Correcting the ELP position in energy.")
    elastic_peaks = api.FindEPP(workspace)
    energy = workspace.readX(0)
    zero_index = int(np.abs(energy).argmin())

    for spectrum_index, peak_energy in enumerate(elastic_peaks.column(1)):
        peak_index = int(np.abs(energy - peak_energy).argmin())
        shift = zero_index - peak_index
        workspace.setY(
            spectrum_index, np.roll(workspace.readY(spectrum_index), shift)
        )
        workspace.setE(
            spectrum_index, np.roll(workspace.readE(spectrum_index), shift)
        )
    return workspace


def _subtract_flat_background(
    workspace: Any, scaling: float = 1.0, mantid_api: Any = None
) -> Any:
    """Estimate a flat background from a detector region and subtract it.

    The ROI and smoothing procedure follow the established IN5 reduction
    convention: use the 30-110 degree azimuth range and the central detector
    height, then subtract the scaled minimum of a smoothed spectrum from every
    detector bin.
    """
    api = mantid_api or _load_mantid_api()
    helpfuncs = importlib.import_module("helpfuncs")
    region, number_of_spectra = helpfuncs.getRegionOfInterest(
        workspace, ROIPhi=[30, 110], ROIHeight=[-130, 130]
    )
    background = _smooth_window(region) / number_of_spectra
    background = np.abs(background * scaling)
    print(f"\nFlat background to remove value = {background}\n")

    values_per_spectrum = [
        background for _ in range(workspace.getAxis(0).length() - 1)
    ]
    background_workspace = api.CloneWorkspace(
        InputWorkspace=workspace, OutputWorkspace="ws_bg"
    )
    for index in range(workspace.getAxis(1).length()):
        background_workspace.setY(index, values_per_spectrum)
    return api.Minus(workspace, background_workspace)


def _smooth_window(workspace: Any, window_size: int = 51) -> float:
    """Return the minimum of a Savitzky-Golay-smoothed first spectrum."""
    values = workspace.dataY(0)
    try:
        smoothed = savgol_filter(values, window_size, 1)
    except ValueError:
        print(
            f"ERROR: Spectrum has {len(values)} bins; "
            f"cannot smooth with window size {window_size}."
        )
        return 0.0
    return float(np.min(smoothed))


def _roll_workspace(workspace: Any, channels: int) -> None:
    """Shift every spectrum's counts and errors by the requested channels."""
    print(f"Shift the ELP of {workspace.name()} by {channels} ...")
    counts = np.roll(workspace.extractY(), channels, axis=1)
    errors = np.roll(workspace.extractE(), channels, axis=1)
    for index in range(workspace.getNumberHistograms()):
        workspace.setY(index, counts[index])
        workspace.setE(index, errors[index])


# Measured duration (s) of each progress step, kept for the whole Mantid
# session and keyed by the settings that change it, so that the next samples
# (and the next reduction sets) get a time estimate.
_STEP_DURATIONS: dict = {}


class _ProgressBar:
    """Show the progress of a long computation made of several steps.

    Inside Mantid Workbench the progress is shown in a window; elsewhere as a
    text bar, redrawn in place in a terminal and printed every minute in a log
    or in the Workbench messages. Use it as a context manager and run each
    step, in the order of ``steps``, inside ``with progress.step():``.

    Mantid's Monte Carlo algorithms report no progress during most of their
    run, so progress is measured per step. Within a step, the bar follows the
    elapsed time if the step was timed before with the same settings
    (``context``, e.g. on the previous sample); otherwise only the elapsed
    time is shown.
    """

    BAR_WIDTH = 30
    REFRESH_SECONDS = 1.0
    LOG_SECONDS = 60.0
    # Weight of a long step (a simulation) against a short one, used until
    # every step has been timed.
    LONG_STEP_WEIGHT = 20.0

    def __init__(self, title: str, steps: list, context: tuple = (), durations=None):
        """``steps``: one ``(key, description, is_long)`` tuple per step.

        Steps sharing a key (e.g. the Monte Carlo simulation of each
        Paalman-Pings factor) share one measured duration.
        """
        self.title = title
        self.steps = list(steps)
        self.context = tuple(context)
        self.durations = _STEP_DURATIONS if durations is None else durations
        self.index = -1
        self.started = 0.0
        self.step_started = 0.0
        self._lock = threading.Lock()
        self._stop = threading.Event()
        self._thread = None
        self._window = None
        self._last_log = 0.0
        self._terminal = _is_terminal()

    def expected(self, index: int) -> Optional[float]:
        """Return the expected duration (s) of a step, if it was timed before."""
        return self.durations.get(self.context + (self.steps[index][0],))

    def expected_total(self) -> Optional[float]:
        """Return the expected duration (s) of all steps, if all were timed."""
        expected = [self.expected(index) for index in range(len(self.steps))]
        return None if None in expected else sum(expected)

    def __enter__(self) -> "_ProgressBar":
        self.started = time.monotonic()
        if _in_workbench():
            try:
                self._window = _ProgressWindow(self.title)
            except Exception:  # no usable Qt: the text bar is enough
                self._window = None
        self._thread = threading.Thread(target=self._refresh, daemon=True)
        self._thread.start()
        return self

    def __exit__(self, exc_type, exc_value, traceback) -> None:
        self._stop.set()
        self._thread.join()
        elapsed = _format_duration(time.monotonic() - self.started)
        if exc_type is None:
            self._show(1.0, f"{self._bar(1.0)} 100% | done in {elapsed}", log=True)
        else:
            self._show(None, f"{self.title} interrupted after {elapsed}", log=True)
        if self._terminal:
            print(flush=True)
        if self._window is not None:
            self._window.close()

    @contextlib.contextmanager
    def step(self):
        """Run the next step; its duration is kept to estimate the next ones."""
        with self._lock:
            self.index += 1
            self.step_started = time.monotonic()
        self._update(log=True)
        yield
        key = self.context + (self.steps[self.index][0],)
        self.durations[key] = time.monotonic() - self.step_started

    def _refresh(self) -> None:
        while not self._stop.wait(self.REFRESH_SECONDS):
            self._update()

    def _update(self, log: bool = False) -> None:
        with self._lock:
            if self.index < 0:
                return
            fraction, text = self._state(time.monotonic())
        self._show(fraction, text, log)

    def _state(self, now: float) -> tuple:
        """Return the completed fraction (None if unknown) and the status line."""
        count = len(self.steps)
        expected = [self.expected(index) for index in range(count)]
        all_timed = None not in expected
        weights = [
            expected[index] if all_timed
            else self.LONG_STEP_WEIGHT if self.steps[index][2] else 1.0
            for index in range(count)
        ]
        in_step = now - self.step_started
        current = expected[self.index]
        step_fraction = 0.0 if current is None else min(in_step / max(current, 1e-9), 0.99)
        fraction = (sum(weights[: self.index]) + weights[self.index] * step_fraction) / sum(weights)

        timing = _format_duration(now - self.started)
        if all_timed:
            left = sum(expected[self.index + 1:]) + max(current - in_step, 0.0)
            timing += f", about {_format_duration(left)} left"
        elif current is None and self.steps[self.index][2]:
            timing += ", duration not known yet"
        text = (
            f"{self._bar(fraction)} {fraction * 100:3.0f}% | step {self.index + 1}/{count}: "
            f"{self.steps[self.index][1]} | {timing}"
        )
        # An untimed long step shows a busy indicator in the window.
        return (fraction if current is not None or not self.steps[self.index][2] else None), text

    def _bar(self, fraction: float) -> str:
        filled = int(fraction * self.BAR_WIDTH)
        return f"{self.title} [{'#' * filled}{'.' * (self.BAR_WIDTH - filled)}]"

    def _show(self, fraction: Optional[float], text: str, log: bool = False) -> None:
        if self._window is not None:
            self._window.update(fraction, text)
        now = time.monotonic()
        if self._terminal:
            width = shutil.get_terminal_size().columns - 1
            sys.stdout.write("\r" + text[:width].ljust(width))
            sys.stdout.flush()
        elif log or (self._window is None and now - self._last_log >= self.LOG_SECONDS):
            print(text, flush=True)
            self._last_log = now


class _ProgressWindow:
    """A progress window in Mantid Workbench, updated from the script thread.

    Workbench runs scripts outside the GUI thread, so every change is sent to
    the GUI thread with Mantid's ``QAppThreadCall``, without waiting for it.
    """

    RESOLUTION = 1000

    def __init__(self, title: str):
        thread_call = importlib.import_module("mantidqt.utils.qt.qappthreadcall")
        self._dialog = None
        self._call = thread_call.QAppThreadCall(self._on_gui_thread, blocking=False)
        self._call("open", title)

    def update(self, fraction: Optional[float], text: str) -> None:
        self._call("update", fraction, text)

    def close(self) -> None:
        self._call("close")

    def _on_gui_thread(self, action: str, *args: Any) -> None:
        widgets = importlib.import_module("qtpy.QtWidgets")
        if action == "open":
            core = importlib.import_module("qtpy.QtCore")
            # Keep the window above the Workbench main window.
            main_window = next(
                (
                    widget
                    for widget in widgets.QApplication.topLevelWidgets()
                    if isinstance(widget, widgets.QMainWindow) and widget.isVisible()
                ),
                None,
            )
            dialog = widgets.QProgressDialog(
                args[0], "", 0, self.RESOLUTION, main_window
            )
            dialog.setWindowTitle(f"IN5 reduction: {args[0]}")
            dialog.setWindowModality(core.Qt.NonModal)
            # Closing it must never quit the application.
            dialog.setAttribute(core.Qt.WA_QuitOnClose, False)
            dialog.setCancelButton(None)
            dialog.setAutoClose(False)
            dialog.setAutoReset(False)
            dialog.setMinimumDuration(0)
            dialog.setMinimumWidth(600)
            dialog.setValue(0)
            dialog.show()
            self._dialog = dialog
        elif self._dialog is None:
            return
        elif action == "update":
            fraction, text = args
            if fraction is None:  # busy indicator
                self._dialog.setRange(0, 0)
            else:
                self._dialog.setRange(0, self.RESOLUTION)
                self._dialog.setValue(int(fraction * self.RESOLUTION))
            # One field per line, without the text bar.
            self._dialog.setLabelText(text.split("] ", 1)[-1].replace(" | ", "\n"))
        elif action == "close":
            self._dialog.close()
            self._dialog.deleteLater()
            self._dialog = None


def _in_workbench() -> bool:
    """Return True inside Mantid Workbench (or another running Qt application)."""
    if "mantidqt" not in sys.modules:
        return False
    try:
        widgets = importlib.import_module("qtpy.QtWidgets")
    except ImportError:
        return False
    return widgets.QApplication.instance() is not None


def _is_terminal() -> bool:
    try:
        return sys.stdout.isatty()
    except (AttributeError, ValueError):
        return False


def _format_duration(seconds: float) -> str:
    seconds = int(round(seconds))
    if seconds < 60:
        return f"{seconds} s"
    if seconds < 3600:
        return f"{seconds // 60} min {seconds % 60:02d} s"
    return f"{seconds // 3600} h {seconds % 3600 // 60:02d} min"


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

    Call it after deleting workspaces, for example between two reduction sets::

        from mantid.simpleapi import mtd
        from reductionlib import release_unused_memory
        mtd.clear()
        release_unused_memory()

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


def _load_mantid_api() -> Any:
    """Load Mantid's simple API and kernel services on demand."""
    return importlib.import_module("mantid.simpleapi")
