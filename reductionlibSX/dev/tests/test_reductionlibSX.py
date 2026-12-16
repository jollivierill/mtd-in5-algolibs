"""Unit tests of reductionlibSX (dev), with a fake Mantid API (no data needed).

Documentation: https://jollivierill.github.io/ill-in5-libs-docs/

Run with:  python -m pytest tests/
"""

import os
import sys
import threading
import time

import h5py
import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import reductionlibSX as rd  # noqa: E402


# ----------------------------------------------------------------------
# Fake Mantid
# ----------------------------------------------------------------------
class FakeRun:
    def __init__(self, logs):
        self.logs = logs

    def getPropertyAsSingleValue(self, name):
        return self.logs[name]


class FakeSpectrumInfo:
    def __init__(self, count):
        self.count = count

    def __len__(self):
        return self.count

    def isMasked(self, index):
        return False


class FakeWorkspace:
    def __init__(self, logs):
        self.logs = dict(logs)

    def run(self):
        return FakeRun(self.logs)

    def readX(self, index):
        return np.linspace(-3.0, 3.0, 61)

    def getNumberHistograms(self):
        return rd.IN5_PIXELS

    def spectrumInfo(self):
        return FakeSpectrumInfo(rd.IN5_PIXELS)


class FakeADS:
    def __init__(self, config):
        self.workspaces = {}
        self.config = config

    def doesExist(self, name):
        return name in self.workspaces

    def getObjectNames(self):
        # As Mantid: hidden workspaces are listed only with this user setting.
        show_hidden = self.config["MantidOptions.InvisibleWorkspaces"] == "1"
        return [name for name in self.workspaces if show_hidden or not name.startswith("__")]

    def __getitem__(self, name):
        return self.workspaces[name]


class FakeConfig(dict):
    pass


class FakeConfigService:
    def __init__(self, save_directory):
        self.config = FakeConfig({
            "defaultsave.directory": save_directory,
            "MantidOptions.InvisibleWorkspaces": "0",  # Mantid's default
        })
        self.level = None

    def setLogLevel(self, level):
        self.level = level

    def Instance(self):
        return self.config


class FakeMantid:
    """Record every algorithm call and create its output workspaces."""

    def __init__(self, save_directory="", srot=250.0, ei=3.55, wavelength=4.8, fail_on=None):
        self.calls = []
        self.wavelength = wavelength
        self.fail_on = fail_on
        self.ConfigService = FakeConfigService(save_directory)
        self.mtd = FakeADS(self.ConfigService.config)
        self.srot = srot
        self.ei = ei

    def DeleteWorkspace(self, name):
        self.calls.append(("DeleteWorkspace", {"Workspace": name}))
        del self.mtd.workspaces[name]

    def SaveNXSPE(self, **kwargs):
        self.calls.append(("SaveNXSPE", kwargs))
        with open(kwargs["Filename"], "w") as handle:
            handle.write("new")

    def __getattr__(self, algorithm):
        if not algorithm[0].isupper():
            raise AttributeError(algorithm)

        def call(**kwargs):
            self.calls.append((algorithm, kwargs))
            if self.fail_on is not None and kwargs.get("Run") == self.fail_on:
                raise RuntimeError(f"cannot load {self.fail_on}")
            for key, value in kwargs.items():
                if key.startswith("Output") and key.endswith("Workspace") and value:
                    logs = {"Ei": self.ei, "wavelength": self.wavelength}
                    if algorithm == "DirectILLCollectData":
                        logs["SRot.value"] = self.srot
                    self.mtd.workspaces[value] = FakeWorkspace(logs)
            return None

        return call

    def names(self, algorithm):
        return [kwargs for name, kwargs in self.calls if name == algorithm]


BASE = dict(Vanadium="307530-307532", ELPReferenceRun="318435-318437", eBins=[-1.0, 0.0125, 2.46])


def reduce_with(api, **options):
    return rd.IN5SXReducer(rd.SXReductionOptions(**{**BASE, **options}), mantid_api=api).run()


# ----------------------------------------------------------------------
# Energy binning
# ----------------------------------------------------------------------
@pytest.mark.parametrize(
    "value, params, natural",
    [
        (0.1, (0.1,), False),
        ("-5, 0.1, 5", (-5.0, 0.1, 5.0), False),
        ([-1, 0.0125, 2.46], (-1.0, 0.0125, 2.46), False),
        ((-2, 0.1, 0, 0.05, 2), (-2.0, 0.1, 0.0, 0.05, 2.0), False),
        (0, (0.0,), True),
        ([0.0], (0.0,), True),
        ([-1, 0, 2], (-1.0, 0.0, 2.0), True),
    ],
)
def test_energy_binning_forms(value, params, natural):
    binning = rd.EnergyBinning(value)
    assert binning.params == params
    assert binning.is_natural is natural


@pytest.mark.parametrize(
    "value",
    [None, [], [1, 2], [2, 0.1, 1], [-1, 0, 1, 0, 2], [-1, 0.1, 0, 0, 2], ["a"], [float("nan")]],
)
def test_energy_binning_rejects_invalid(value):
    with pytest.raises(ValueError):
        rd.EnergyBinning(value)


def test_natural_binning_reproduces_edges_in_range():
    edges = np.array([-2.0, -1.5, -0.9, -0.2, 0.4, 1.1, 2.0])
    params = rd.EnergyBinning([-1.0, 0, 1.5]).natural_params(edges)
    np.testing.assert_allclose(params[0::2], [-0.9, -0.2, 0.4, 1.1])
    np.testing.assert_allclose(params[1::2], np.diff([-0.9, -0.2, 0.4, 1.1]))
    with pytest.raises(ValueError):
        rd.EnergyBinning([5.0, 0, 6.0]).natural_params(edges)


# ----------------------------------------------------------------------
# Detector helpers
# ----------------------------------------------------------------------
def test_tube_detector_ids_have_no_off_by_one():
    ids = rd.tube_detector_ids([149])
    assert ids[0] == 38145 and ids[-1] == 38400 and len(ids) == 256
    assert rd.tube_detector_ids([0, 383])[::256] == [1, 383 * 256 + 1]


def test_pixel_grouping_pattern():
    groups = rd.pixel_grouping_pattern(2).split(",")
    assert len(groups) == rd.IN5_PIXELS // 4
    assert groups[0] == "0+1+256+257"
    assert groups[1] == "2+3+258+259"
    eight = rd.pixel_grouping_pattern(8).split(",")
    assert len(eight) == rd.IN5_PIXELS // 64
    members = sorted(int(index) for group in eight for index in group.split("+"))
    assert members == list(range(rd.IN5_PIXELS))


# ----------------------------------------------------------------------
# Input validation: fails before any data are loaded
# ----------------------------------------------------------------------
@pytest.mark.parametrize(
    "options",
    [
        dict(Vanadium=None, sampleRuns=["1"]),
        dict(ELPReferenceRun=None, sampleRuns=["1"]),
        dict(eBins=None, sampleRuns=["1"]),
        dict(sampleRuns=None),
        dict(sampleRuns=[]),
        dict(sampleRuns=["1"], emptyRuns="9"),
        dict(sampleRuns=["1", "2", "3"], emptyRuns=["9", "8"], sampleTransmission=0.8),
        dict(sampleRuns=["1", "2"], emptyRuns="9", sampleTransmission=[0.8, 0.9, 0.7]),
        dict(sampleRuns=["1"], emptyRuns="9", sampleTransmission=1.5),
        dict(sampleRuns=["1"], GroupBy=6),
        dict(sampleRuns=["1"], GroupBy=3),
        dict(sampleRuns=["1"], MaskedTubes=[384]),
        dict(sampleRuns=["1"], min2Theta=200),
        dict(sampleRuns=["1"], min2Theta=60, max2Theta=50),
        dict(sampleRuns=["1"], CheckEvery=0),
        dict(sampleRuns=["1"], Offset="368"),
    ],
)
def test_invalid_inputs_raise_before_loading(options):
    api = FakeMantid()
    with pytest.raises(ValueError):
        reduce_with(api, **options)
    assert api.calls == []


def test_user_lists_are_not_modified(tmp_path):
    samples, empties, transmissions = ["1", "2", "3"], ["9"], [0.8]
    reduce_with(FakeMantid(str(tmp_path)), sampleRuns=samples, emptyRuns=empties,
                sampleTransmission=transmissions)
    assert samples == ["1", "2", "3"] and empties == ["9"] and transmissions == [0.8]


# ----------------------------------------------------------------------
# Reduction
# ----------------------------------------------------------------------
def test_one_file_per_sample_with_psi(tmp_path):
    api = FakeMantid(str(tmp_path), srot=250.0)
    saved = reduce_with(api, sampleRuns=[318612, "318613"], Offset=368.3)
    assert saved == [str(tmp_path / "sqw_318612.nxspe"), str(tmp_path / "sqw_318613.nxspe")]
    for call in api.names("SaveNXSPE"):
        assert call["Psi"] == pytest.approx(368.3 - 180.0 - 250.0)
    rebins = api.names("Rebin")
    assert [call["Params"] for call in rebins] == [[-1.0, 0.0125, 2.46]] * 2


def test_psi_without_offset(tmp_path):
    api = FakeMantid(str(tmp_path), srot=250.0)
    reduce_with(api, sampleRuns="1")
    assert api.names("SaveNXSPE")[0]["Psi"] == pytest.approx(-180.0 - 250.0)


def test_missing_offset_is_offset_zero(tmp_path):
    missing, zero = FakeMantid(str(tmp_path)), FakeMantid(str(tmp_path))
    reduce_with(missing, sampleRuns="1")
    reduce_with(zero, sampleRuns="1", Offset=0.0)
    assert missing.names("SaveNXSPE")[0]["Psi"] == zero.names("SaveNXSPE")[0]["Psi"]


def test_existing_output_file_is_replaced(tmp_path):
    old = tmp_path / "out_1.nxspe"
    old.write_text("old")
    reduce_with(FakeMantid(str(tmp_path)), sampleRuns="1", OutputPrefix="out_")
    assert old.read_text() == "new"


def test_each_different_container_is_loaded_once(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns=["1", "2", "3", "4"], emptyRuns=["A", "A", "B", "B"],
                sampleTransmission=[0.1, 0.2, 0.3, 0.4])
    loads = [call["Run"] for call in api.names("DirectILLCollectData")]
    assert loads == ["307530-307532", "318435-318437", "1", "A", "2", "3", "B", "4"]
    scalings = [call["EmptyContainerScaling"] for call in api.names("DirectILLApplySelfShielding")]
    assert scalings == [0.1, 0.2, 0.3, 0.4]


def test_single_container_and_transmission_for_all(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns=["1", "2", "3"], emptyRuns="A", sampleTransmission=0.75)
    loads = [call["Run"] for call in api.names("DirectILLCollectData")]
    assert loads.count("A") == 1
    assert [c["EmptyContainerScaling"] for c in api.names("DirectILLApplySelfShielding")] == [0.75] * 3


def test_container_entries_may_be_none(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns=["1", "2"], emptyRuns=[None, "A"], sampleTransmission=0.5)
    assert [c["InputWorkspace"] for c in api.names("DirectILLApplySelfShielding")] == ["2-raw"]


def test_all_masks_are_combined(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns=["1", "2"], MaskThreshold=10.0, MaskedTubes=[149, 150],
                MaskFile="mask.xml", MaskWithVana=True, min2Theta=5.0, max2Theta=130.0)
    assert api.names("MaskDetectorsIf")[0]["Value"] == 10.0
    on_mask = [c for c in api.names("MaskDetectors") if c["Workspace"] == "MaskToApply"]
    assert on_mask[0]["DetectorList"] == rd.tube_detector_ids([149, 150])
    assert on_mask[1]["MaskedWorkspace"] == "MaskFromFile"
    assert on_mask[2]["MaskedWorkspace"] == "mask"
    for run in ("1", "2"):
        on_sample = [c for c in api.names("MaskDetectors") if c["Workspace"] == f"{run}-raw"]
        assert on_sample == [{"Workspace": f"{run}-raw", "MaskedWorkspace": "MaskToApply"}]
    angles = [(c["MinAngle"], c["MaxAngle"]) for c in api.names("MaskAngle")]
    assert angles == [(0.0, 5.0), (130.0, 180.0)] * 2


def test_no_mask_when_none_requested(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns="1", MaskWithVana=False)
    assert api.names("MaskDetectors") == [] and api.names("Integration") == []


def test_grouping_uses_requested_block(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns="1", GroupBy=4)
    pattern = api.names("GroupDetectors")[0]["GroupingPattern"]
    assert pattern == rd.pixel_grouping_pattern(4)


def test_natural_binning_from_elp_reference(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns="1", eBins=[-1.0, 0, 1.0])
    params = api.names("Rebin")[0]["Params"]
    np.testing.assert_allclose(params[0::2], np.linspace(-1.0, 1.0, 21), atol=1e-12)
    assert not api.mtd.doesExist("ELP_Ref_raw-En")


def test_free_memory_leaves_no_workspace(tmp_path):
    api = FakeMantid(str(tmp_path))
    api.mtd.workspaces["__1-raw_rebinned_EC_"] = FakeWorkspace({})
    reduce_with(api, sampleRuns=["1", "2"], emptyRuns="A", sampleTransmission=0.5,
                MaskThreshold=1.0, FreeMemory=True)
    assert api.mtd.workspaces == {}  # including the hidden ones
    assert api.ConfigService.config["MantidOptions.InvisibleWorkspaces"] == "0"


def test_without_free_memory_intermediates_are_kept(tmp_path):
    api = FakeMantid(str(tmp_path))
    reduce_with(api, sampleRuns="1", FreeMemory=False)
    for suffix in ("raw", "vnormed", "En", "rebin"):
        assert api.mtd.doesExist(f"1-{suffix}")
    assert api.mtd.doesExist("Vanadium-integral")


# ----------------------------------------------------------------------
# Watch mode
# ----------------------------------------------------------------------
def touch(directory, run):
    (directory / f"{run}.nxs").write_text("")


def test_watcher_returns_each_completed_run_once_in_order(tmp_path):
    for run in (100, 101, 102):
        touch(tmp_path, run)
    (tmp_path / "notes.txt").write_text("")
    arrivals = iter([[103], [104, 105], [106]])

    def sleep(_):
        for run in next(arrivals):
            touch(tmp_path, run)

    watcher = rd.RawDataWatcher(str(tmp_path), period=1.0, sleep=sleep)
    assert [watcher.next_run() for _ in range(4)] == [102, 103, 104, 105]


def test_watch_mode_reduces_new_runs(tmp_path):
    raw = tmp_path / "rawdata"
    raw.mkdir()
    for run in (318611, 318612):
        touch(raw, run)
    arrivals = iter([318613, 318614])
    api = FakeMantid(str(tmp_path))

    reducer = rd.IN5SXReducer(
        rd.SXReductionOptions(**BASE, sampleRuns=["x", "y"], CheckEvery=5,
                              WatchDirectory=str(raw)),
        mantid_api=api,
    )
    original = rd.RawDataWatcher.__init__

    def patched(self, directory, period, sleep=None, **kwargs):
        original(self, directory, period, sleep=lambda _: touch(raw, next(arrivals)), **kwargs)

    rd.RawDataWatcher.__init__ = patched
    try:
        saved = reducer.run()
    finally:
        rd.RawDataWatcher.__init__ = original
    assert [os.path.basename(path) for path in saved] == ["sqw_318612.nxspe", "sqw_318613.nxspe"]
    loaded = [call["Run"] for call in api.names("DirectILLCollectData")][2:]
    assert loaded == [str(raw / "318612.nxs"), str(raw / "318613.nxs")]


# ----------------------------------------------------------------------
# Measurement conditions
# ----------------------------------------------------------------------
def write_raw(directory, run, wavelength=4.8, mode=1, temperature=1.1, field=None, pressure=0.0):
    """Write a minimal ILL NeXus raw file holding the measurement conditions."""
    with h5py.File(directory / f"{run}.nxs", "w") as nexus:
        entry = nexus.create_group("entry0")
        entry["wavelength"] = np.array([wavelength], dtype=np.float32)
        entry["acquisition_mode"] = np.array([mode], dtype=np.int32)
        entry["sample/setpoint_temperature"] = np.array([temperature], dtype=np.float32)
        environment = "sample/additional_environment/"
        if field is not None:
            entry[environment + "MagneticField/setpoint_field"] = np.array([field], dtype=np.float32)
        entry[environment + "SampleSettings/setpoint_pressure"] = np.array([pressure], dtype=np.float32)


def test_conditions_read_from_nexus(tmp_path):
    write_raw(tmp_path, 1, wavelength=3.6, mode=1, temperature=1.1, field=2.5, pressure=0.0)
    conditions = rd.MeasurementConditions.from_nexus(str(tmp_path / "1.nxs"))
    assert conditions.wavelength == pytest.approx(3.6)
    assert conditions.acquisition_mode == 1
    assert conditions.temperature == pytest.approx(1.1)
    assert conditions.magnetic_field == pytest.approx(2.5)
    assert conditions.pressure == 0.0
    write_raw(tmp_path, 2)
    assert rd.MeasurementConditions.from_nexus(str(tmp_path / "2.nxs")).magnetic_field is None


def test_condition_changes():
    reference = rd.MeasurementConditions(4.8, 1, 1.1, None, 0.0)
    assert reference.changes(rd.MeasurementConditions(4.8, 1, 1.1 + 1e-9, None, 0.0)) == []
    changes = reference.changes(rd.MeasurementConditions(3.2, 0, 10.0, 2.0, 0.0))
    assert changes == [
        "wavelength 3.2 A instead of 4.8 A",
        "acquisition mode 0 instead of 1",
        "temperature setpoint 10 K instead of 1.1 K",
        "magnetic field setpoint 2 T instead of not recorded",
    ]


@pytest.mark.parametrize(
    "run, number",
    [("318612", 318612), ("318612+318613", 318613), ("318612-318615", 318615),
     ("/data/rawdata/318612.nxs", 318612), (None, None), ("abc", None)],
)
def test_last_run_number(run, number):
    assert rd._last_run_number(run) == number


# ----------------------------------------------------------------------
# Automatic reduction
# ----------------------------------------------------------------------
@pytest.fixture
def automatic(monkeypatch, tmp_path):
    """Run the automatic reduction in the test thread with scripted waits.

    ``script`` is a list of actions, one per wait of the reduction loop:
    a run number (or several) whose file appears, or ``"stop"``.
    """
    raw = tmp_path / "rawdata"
    raw.mkdir()
    monkeypatch.setattr(rd, "_runs_in_background", lambda: False)
    state = {"script": [], "conditions": {}, "reduction": None}

    def add(run):
        write_raw(raw, run, **state["conditions"].get(run, {}))

    class Scripted(rd.AutomaticReduction):
        def __init__(self, *args, **kwargs):
            def wait(_):
                action = state["script"].pop(0) if state["script"] else "stop"
                if action == "stop":
                    self.stop(wait=False)
                else:
                    for run in action if isinstance(action, (list, tuple)) else [action]:
                        add(run)

            super().__init__(*args, wait=wait, **kwargs)
            state["reduction"] = self

    monkeypatch.setattr(rd, "AutomaticReduction", Scripted)
    state["raw"], state["add"] = raw, add
    return state


def run_automatic(api, state, **options):
    options = {**BASE, "automaticReduction": True, "WatchDirectory": str(state["raw"]), **options}
    return rd.IN5SXReducer(rd.SXReductionOptions(**options), mantid_api=api).run()


def test_automatic_reduces_each_previous_run(tmp_path, automatic):
    for run in (100, 101):
        automatic["add"](run)  # 100 complete, 101 being measured
    automatic["script"] = [102, [103, 104], "stop"]
    api = FakeMantid(str(tmp_path))
    reduction = run_automatic(api, automatic, emptyRuns="EC1", sampleTransmission=0.9)
    assert reduction.reduced_runs == [101, 102, 103]
    assert [os.path.basename(f) for f in reduction.saved_files] == [
        "sqw_101.nxspe", "sqw_102.nxspe", "sqw_103.nxspe"]
    loads = [call["Run"] for call in api.names("DirectILLCollectData")]
    raw = automatic["raw"]
    assert loads == ["307530-307532", "318435-318437", str(raw / "101.nxs"), "EC1",
                     str(raw / "102.nxs"), str(raw / "103.nxs")]
    assert [c["EmptyContainerScaling"] for c in api.names("DirectILLApplySelfShielding")] == [0.9] * 3
    assert reduction.status == "stopped by the user" and not reduction.running
    assert api.mtd.getObjectNames() == []  # FreeMemory at the end


def test_automatic_workspaces_are_prefixed(tmp_path, automatic):
    for run in (100, 101):
        automatic["add"](run)
    automatic["script"] = [102, "stop"]
    api = FakeMantid(str(tmp_path))
    run_automatic(api, automatic, FreeMemory=False, MaskThreshold=1.0)
    names = api.mtd.getObjectNames()
    assert names and all(name.startswith("auto_") for name in names)
    assert api.names("Divide")[0]["RHSWorkspace"] == "auto_Vanadium-integral"


def test_automatic_stops_when_conditions_change(tmp_path, automatic, capsys):
    automatic["conditions"] = {102: {"temperature": 5.0}}
    for run in (100, 101):
        automatic["add"](run)
    automatic["script"] = [102, 103, 104]
    api = FakeMantid(str(tmp_path))
    reduction = run_automatic(api, automatic)
    assert reduction.reduced_runs == [101]
    assert reduction.status == "stopped: conditions changed at run 102"
    assert automatic["script"] == [104]  # stopped at once, no further wait
    error = capsys.readouterr().err
    assert "run 102 was not measured in the conditions of run 101" in error
    assert "temperature setpoint 5 K instead of 1.1 K" in error


def test_automatic_checks_wavelength_of_elp_reference(tmp_path, automatic, capsys):
    automatic["conditions"] = {102: {"wavelength": 3.2}}
    for run in (100, 101, 102):
        automatic["add"](run)  # 100, 101 complete at start: not reduced
    automatic["script"] = [103, 104]
    api = FakeMantid(str(tmp_path), wavelength=4.8)
    reduction = run_automatic(api, automatic, sampleRuns=None)
    assert reduction.reduced_runs == [] and automatic["script"] == [104]
    assert "wavelength 3.2 A instead of 4.8 A (ELP reference)" in capsys.readouterr().err


def test_automatic_starts_after_last_sample_run(tmp_path, automatic):
    for run in (100, 101, 102, 103):
        automatic["add"](run)  # 103 being measured
    automatic["script"] = ["stop"]
    api = FakeMantid(str(tmp_path))
    reduction = run_automatic(api, automatic, sampleRuns=["100"])
    loads = [call["Run"] for call in api.names("DirectILLCollectData")][2:]
    raw = automatic["raw"]
    assert loads == ["100", str(raw / "101.nxs"), str(raw / "102.nxs")]
    assert reduction.reference_run == 100 and reduction.reduced_runs == [101, 102]


def test_automatic_reference_is_last_sample_run(tmp_path, automatic, capsys):
    automatic["conditions"] = {100: {"temperature": 1.1}, 101: {"temperature": 50.0}}
    for run in (100, 101, 102):
        automatic["add"](run)
    api = FakeMantid(str(tmp_path))
    reduction = run_automatic(api, automatic, sampleRuns="100")
    assert reduction.reduced_runs == []
    assert "conditions of run 100" in capsys.readouterr().err


def test_automatic_sample_outside_directory_starts_from_measured_run(tmp_path, automatic):
    for run in (200, 201):
        automatic["add"](run)
    automatic["script"] = [202, "stop"]
    api = FakeMantid(str(tmp_path))
    reduction = run_automatic(api, automatic, sampleRuns="100")
    assert reduction.reduced_runs == [201]


def test_automatic_container_of_last_sample(tmp_path, automatic):
    for run in (100, 101):
        automatic["add"](run)
    automatic["script"] = [102, "stop"]
    api = FakeMantid(str(tmp_path))
    run_automatic(api, automatic, sampleRuns=["100", "101"], emptyRuns=["A", "B"],
                  sampleTransmission=[0.5, 0.6])
    shielding = api.names("DirectILLApplySelfShielding")
    assert [c["EmptyContainerScaling"] for c in shielding] == [0.5, 0.6]
    loads = [call["Run"] for call in api.names("DirectILLCollectData")]
    assert loads[-1] == "B"  # no new run reduced: 101 is the last sample


def test_automatic_error_is_raised_in_blocking_mode(tmp_path, automatic, capsys):
    for run in (100, 101):
        automatic["add"](run)
    automatic["script"] = [102]
    api = FakeMantid(str(tmp_path), fail_on=str(automatic["raw"] / "101.nxs"))
    with pytest.raises(RuntimeError, match="cannot load"):
        run_automatic(api, automatic)
    assert "stopped by an error" in capsys.readouterr().err
    assert rd._ACTIVE_REDUCTIONS == []


def test_automatic_needs_an_existing_directory(tmp_path):
    api = FakeMantid(str(tmp_path))
    with pytest.raises(ValueError, match="not found"):
        reduce_with(api, automaticReduction=True, WatchDirectory=str(tmp_path / "missing"))
    assert api.calls == []


def wait_until(condition, timeout=10.0):
    end = time.monotonic() + timeout
    while not condition():
        assert time.monotonic() < end, "timeout"
        time.sleep(0.01)


def test_automatic_runs_in_background(tmp_path, monkeypatch):
    raw = tmp_path / "rawdata"
    raw.mkdir()
    for run in (100, 101):
        write_raw(raw, run)
    monkeypatch.setattr(rd, "_runs_in_background", lambda: True)
    api = FakeMantid(str(tmp_path))
    reduction = reduce_with(api, automaticReduction=True, WatchDirectory=str(raw), CheckEvery=0.01)
    assert isinstance(reduction, rd.AutomaticReduction) and reduction.running
    assert reduction._thread is not threading.current_thread()

    # Only one automatic reduction at a time, refused before any loading.
    other = FakeMantid(str(tmp_path))
    with pytest.raises(RuntimeError, match="already running"):
        reduce_with(other, automaticReduction=True, WatchDirectory=str(raw))
    assert other.calls == []

    write_raw(raw, 102)
    wait_until(lambda: reduction.reduced_runs == [101])
    assert rd.stopAutomaticReduction() == 1
    assert not reduction.running and reduction.status == "stopped by the user"
    assert rd.stopAutomaticReduction() == 0
    assert api.mtd.getObjectNames() == []


def test_background_error_is_reported(tmp_path, monkeypatch, capsys):
    raw = tmp_path / "rawdata"
    raw.mkdir()
    for run in (100, 101, 102):
        write_raw(raw, run)
    monkeypatch.setattr(rd, "_runs_in_background", lambda: True)
    api = FakeMantid(str(tmp_path), fail_on=str(raw / "101.nxs"))
    reduction = reduce_with(api, automaticReduction=True, WatchDirectory=str(raw),
                            CheckEvery=0.01, sampleRuns="100")
    assert reduction.wait(10.0)
    assert reduction.status.startswith("stopped by an error")
    assert isinstance(reduction.error, RuntimeError)
    assert "cannot load" in capsys.readouterr().err


# ----------------------------------------------------------------------
# Memory
# ----------------------------------------------------------------------
def set_memory(monkeypatch, *values):
    """Fake the successive memory measurements (GB), without releasing any."""
    measurements = iter(values)
    monkeypatch.setattr(rd, "_process_memory_gb", lambda: next(measurements))
    monkeypatch.setattr(rd, "release_unused_memory", lambda: True)
    monkeypatch.setitem(rd._memory_warning, "shown", False)


def test_memory_warning_is_shown_once_when_memory_grows(monkeypatch, capsys):
    # start, first sample (used), then (used, left) for each sample
    set_memory(monkeypatch, 0.5, 10.0, 16.0, 13.0, 20.0, 17.0)
    monitor = rd._MemoryMonitor()
    for _ in range(3):
        monitor.sample_done()
    output = capsys.readouterr().out
    assert output.count("WARNING") == 1
    assert "3.0 GB more than the first sample used" in output


def test_no_memory_warning_when_memory_is_recovered(monkeypatch, capsys):
    set_memory(monkeypatch, 0.5, 10.0, 10.5, 9.0, 1.0)
    monitor = rd._MemoryMonitor()
    monitor.sample_done()
    monitor.sample_done()
    monitor.batch_done()
    assert capsys.readouterr().out == ""


def test_no_memory_check_without_measurement(monkeypatch, capsys):
    set_memory(monkeypatch, *[None] * 6)  # e.g. Windows
    monitor = rd._MemoryMonitor()
    monitor.sample_done()
    monitor.sample_done()
    monitor.batch_done()
    assert capsys.readouterr().out == ""


def test_release_warns_once_when_the_window_does_not_answer(monkeypatch, capsys):
    waits = []
    monkeypatch.setattr(rd, "_wait_for_workbench", lambda timeout: waits.append(timeout))
    monkeypatch.setattr(rd, "_release_allocator_memory", lambda: True)
    monkeypatch.setitem(rd._memory_warning, "shown", False)
    monkeypatch.setitem(rd._workbench_link, "timeout", rd.WORKBENCH_TIMEOUT)
    assert not rd.release_unused_memory()
    assert not rd.release_unused_memory()
    assert capsys.readouterr().out.count("WARNING") == 1
    assert waits == [rd.WORKBENCH_TIMEOUT, rd.WORKBENCH_STEP_TIMEOUT]


def test_workspace_listing_restores_the_user_setting():
    for choice in ("0", "1"):
        config = {"MantidOptions.InvisibleWorkspaces": choice}
        mtd = FakeADS(config)
        mtd.workspaces = {"a": None, "__hidden": None}
        assert sorted(rd._all_workspace_names(mtd, config)) == ["__hidden", "a"]
        assert config["MantidOptions.InvisibleWorkspaces"] == choice
