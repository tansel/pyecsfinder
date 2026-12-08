"""The tool runner and tool commands."""

import sys

import pytest

from pyecsfinder import tools


def test_sissiz_command_keeps_java_flags_and_adds_the_seed():
    """Contract: pyecsfinder.tools.sissiz_command."""
    assert tools.sissiz_command("SISSIz", "w.aln", 77) == \
        ["SISSIz", "-j", "-t", "--sci", "--read_seeds=77", "w.aln"]


def test_rscape_command_states_its_seed():
    """Contract: pyecsfinder.tools.rscape_command."""
    assert tools.rscape_command("R-scape", "x.stk") == \
        ["R-scape", "--lancaster", "--nofigures", "-s", "--seed", "42", "x.stk"]


def test_rnalalifold_command():
    """Contract: pyecsfinder.tools.rnalalifold_command."""
    cmd = tools.rnalalifold_command("RNALalifold", "b.fasta", "alifold_3", 300)
    assert cmd == ["RNALalifold", "--id-prefix=alifold_3", "--noLP", "--maxBPspan=300",
                   "--ribosum_scoring", "--aln-stk", "b.fasta"]
    assert "--id-start=2" in tools.rnalalifold_command("R", "f", "p", 300, id_start=2)


def py(code):
    return [sys.executable, "-c", code]


def test_run_tool_ok_and_error():
    """Contract: pyecsfinder.tools.run_tool: ok means exit 0; others are errors."""
    ok = tools.run_tool(py("print('hi')"), 10)
    assert (ok.status, ok.stdout, ok.returncode) == ("ok", "hi\n", 0)
    bad = tools.run_tool(py("import sys; sys.exit(3)"), 10)
    assert (bad.status, bad.returncode) == ("error", 3)
    missing = tools.run_tool(["/no/such/tool"], 10)
    assert missing.status == "error" and missing.stderr


def test_run_tool_timeout_and_no_timeout():
    """Contract: pyecsfinder.tools.run_tool: a timeout is reported; 0 never kills."""
    t = tools.run_tool(py("import time; time.sleep(5)"), 1)
    assert t.status == "timeout" and t.elapsed_s >= 1
    assert tools.run_tool(py("import time; time.sleep(1.2); print('done')"), 0).status == "ok"


def test_large_output_never_blocks():
    """The Java Rscript hang: output past the pipe buffer must be read, not deadlock."""
    r = tools.run_tool(py("import sys; sys.stdout.write('x' * 3_000_000); "
                          "sys.stderr.write('y' * 1_000_000)"), 30)
    assert r.status == "ok" and len(r.stdout) == 3_000_000 and len(r.stderr) == 1_000_000


def test_version_capture_and_check(fake_bin):
    """Contract: pyecsfinder.tools.tool_versions / check_versions."""
    paths = tools.tool_paths()
    v = tools.tool_versions(paths)
    assert v == {"RNALalifold": "RNALalifold 2.7.2", "RNAalifold": "RNAalifold 2.7.2",
                 "SISSIz": "SISSIz 3.0", "R-scape": "R-scape 2.0.4.a"}
    chk = tools.check_versions(v)
    assert not chk.validated and len(chk.warnings) == 4      # nothing validated yet


def test_check_versions_passes_validated_versions(monkeypatch):
    monkeypatch.setattr(tools, "VALIDATED_VERSIONS", {"SISSIz": ("SISSIz 3.0",)})
    assert tools.check_versions({"SISSIz": "SISSIz 3.0"}).validated
    assert not tools.check_versions({"SISSIz": "SISSIz 2.0"}).validated


def test_tool_paths_override_and_missing(fake_bin, monkeypatch, tmp_path):
    monkeypatch.setenv("PYECSFINDER_SISSIZ", "/custom/SISSIz")
    assert tools.tool_paths()["SISSIz"] == "/custom/SISSIz"
    monkeypatch.setenv("PATH", str(tmp_path))
    monkeypatch.delenv("PYECSFINDER_SISSIZ")
    from pyecsfinder.errors import ToolError
    with pytest.raises(ToolError, match="RNALalifold"):
        tools.tool_paths()
