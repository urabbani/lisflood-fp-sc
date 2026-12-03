"""
Tests for LISFLOOD82Adapter: .par generation, keyword rewriting, path
resolution, and model-output parsing (headerless grids, discharge files).
"""

import os
import tempfile

import numpy as np
import pytest

from models.lisflood82.adapter import LISFLOOD82Adapter

TEMPLATE = """# template
DEMfile ../terrain/dem.asc
# SGCn 0.035
fpfric 0.035
cfl 0.7
resroot ./results/sim1
saveint 3600
"""


@pytest.fixture
def adapter(tmp_path):
    template = tmp_path / "template.par"
    template.write_text(TEMPLATE)
    exe = str(tmp_path / "fake_lisflood")
    cfg = {
        "executable": exe,
        "param_template": str(template),
        "output_dir": str(tmp_path / "out"),
        "use_cuda": False,
    }
    return LISFLOOD82Adapter(cfg)


class TestSetParameters:
    def test_replaces_active_keyword(self, adapter):
        par = adapter.set_parameters({"fpfric": 0.042})
        content = open(par).read()
        assert "fpfric 0.042000" in content
        assert "fpfric 0.035" not in content

    def test_uncomments_commented_keyword(self, adapter):
        par = adapter.set_parameters({"SGCn": 0.05})
        lines = open(par).read().splitlines()
        assert any(l.strip() == "SGCn 0.050000" for l in lines)
        assert not any(l.strip().startswith("# SGCn") for l in lines)

    def test_appends_missing_keyword(self, adapter):
        par = adapter.set_parameters({"gravity": 9.81})
        assert "gravity 9.810000" in open(par).read()

    def test_resroot_forced_and_solver_written(self, adapter):
        par = adapter.set_parameters({})
        content = open(par).read()
        assert "resroot ./simulation" in content
        assert "./results/sim1" not in content
        assert "acceleration" in content

    def test_solver_selection_replaces_flags(self, adapter):
        adapter.solver = "FV2"
        par = adapter.set_parameters({})
        content = open(par).read()
        assert "fv2" in content
        assert "acceleration" not in content

    def test_cuda_line_added_and_removed(self, adapter):
        par = adapter.set_parameters({})
        assert "cuda" not in open(par).read()
        adapter.use_cuda = True
        par = adapter.set_parameters({})
        assert any(l.strip() == "cuda" for l in open(par).read().splitlines())

    def test_input_paths_resolved_absolutely(self, adapter):
        par = adapter.set_parameters({})
        content = open(par).read()
        for line in content.splitlines():
            if line.startswith("DEMfile"):
                assert os.path.isabs(line.split()[1])
                assert line.split()[1].endswith("dem.asc")

    def test_no_duplicate_keyword_lines(self, adapter):
        par = adapter.set_parameters({"fpfric": 0.05})
        lines = [l for l in open(par).read().splitlines()
                 if l.split() and l.split()[0] == "fpfric" and not l.startswith("#")]
        assert len(lines) == 1


class TestOutputParsing:
    def test_read_headerless_grid(self, tmp_path):
        grid_file = tmp_path / "simulation.max"
        grid_file.write_text("0.0 0.5\n1.2 -9999.0\n")
        res = LISFLOOD82Adapter._read_headerless_grid(str(grid_file))
        assert res["grid"].shape == (2, 2)
        assert res["grid"][1, 1] == 0.0  # nodata sanitized

    def test_extract_discharge_skips_headers(self, adapter, tmp_path):
        d = tmp_path / "out"
        d.mkdir(parents=True, exist_ok=True)
        (d / "simulation.discharge").write_text(
            "Discharge output, discharge (m3s-1).\nTime; discharge 1 to 1\n\n"
            "0.0 100.0\n3600.0 250.5\n")
        adapter.output_dir = str(d)
        out = adapter._extract_discharge()
        assert list(out["timestamps"]) == [0.0, 3600.0]
        assert list(out["values"]) == [100.0, 250.5]

    def test_extract_discharge_missing(self, adapter, tmp_path):
        adapter.output_dir = str(tmp_path)
        out = adapter._extract_discharge()
        assert out["timestamps"].size == 0

    def test_extract_inundation_missing_returns_dict(self, adapter, tmp_path):
        adapter.output_dir = str(tmp_path)
        res = adapter._extract_inundation()
        assert isinstance(res, dict) and "grid" in res


class TestValidation:
    def test_unknown_param_rejected(self, adapter):
        assert adapter.validate_parameters({"not_a_param": 1.0}) is False

    def test_all_params_within_bounds(self, adapter):
        params = {k: v["value"] for k, v in adapter.get_parameters().items()}
        assert adapter.validate_parameters(params) is True
