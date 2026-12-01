"""The Galaxy wrapper in galaxy/amplitrim stays in step with the tool: it uses only options that amplitrim has, its test reads exist and are FASTQ, and it is never ahead of the package.
(It may be behind: the wrapper moves to a new version only after Bioconda has it. The release workflow warns about that; it is not an error.)"""
import contextlib
import gzip
import io
import os
import re
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest

import amplitrim
from amplitrim.cli import main

G = Path(__file__).resolve().parent.parent / "galaxy" / "amplitrim"
TOOLS = ["amplitrim.xml", "amplitrim_trim.xml"]
pytestmark = pytest.mark.skipif(not G.is_dir(), reason="the Galaxy wrapper is in the repository only, not in the source distribution")


@contextlib.contextmanager
def wide_terminal():
    """argparse wraps its help text to the width of the terminal (the COLUMNS variable), which splits phrases such as 'default 50,000' across lines on some machines.
    A very wide terminal means the text is never wrapped, so the test gives the same answer everywhere."""
    old = os.environ.get("COLUMNS")
    os.environ["COLUMNS"] = "10000"
    try:
        yield
    finally:
        if old is None:
            os.environ.pop("COLUMNS", None)
        else:
            os.environ["COLUMNS"] = old


def help_text(*argv):
    out = io.StringIO()
    with wide_terminal(), contextlib.redirect_stdout(out), pytest.raises(SystemExit) as e:
        main(list(argv) + ["--help"])
    assert e.value.code == 0
    return out.getvalue()


def command_of(name):
    return ET.parse(G / name).getroot().find("command").text


def version_tuple(v):
    return tuple(int(x) for x in v.split("."))


def test_the_wrapper_files_are_well_formed_xml():
    for name in TOOLS + ["macros.xml"]:
        ET.parse(G / name)
    assert (G / ".shed.yml").is_file()


def test_the_recommendation_tool_uses_only_options_the_command_line_has():
    cli = set(re.findall(r"--[a-z][a-z-]*", help_text()))
    used = set(re.findall(r"--[a-z][a-z-]*", command_of("amplitrim.xml")))
    assert used and used <= cli, sorted(used - cli)
    root = ET.parse(G / "amplitrim.xml").getroot()
    declared = {a for a in (p.get("argument") for p in root.iter("param")) if a}
    assert declared <= cli, sorted(declared - cli)                                  # every option the form offers exists


def test_the_trim_tool_uses_only_options_the_trim_command_has():
    cli = set(re.findall(r"--[a-z][a-z-]*", help_text("trim")))
    used = set(re.findall(r"--[a-z][a-z-]*", command_of("amplitrim_trim.xml")))
    assert {"--window", "--quality"} <= used <= cli, sorted(used - cli)
    assert "amplitrim trim" in command_of("amplitrim_trim.xml")


def test_the_form_defaults_are_the_tested_defaults_of_the_tool():
    text = help_text()
    root = ET.parse(G / "amplitrim.xml").getroot()
    defaults = {p.get("argument"): p.get("value") for p in root.iter("param") if p.get("argument") and p.get("value") is not None}
    assert defaults["--min-overlap"] == "12" and "default 12" in text
    assert defaults["--min-len"] == "50" and "default 50" in text
    assert defaults["--trunc-q"] == "2" and "default 2" in text
    assert defaults["--max-mismatch"] == "0" and "default 0" in text
    assert defaults["--max-pairs"] == "50000" and "default 50,000" in text
    assert defaults["--trim-window"] == "4" and "default 4" in text
    assert defaults["--trim-quality"] == "15" and "default 15" in text
    assert defaults["--trim-advice-below"] == "1" and "default 1" in text


def test_the_test_reads_exist_and_are_gzipped_fastq():
    names = set()
    for name in TOOLS:
        names |= set(re.findall(r'value="([^"]+\.fastq\.gz)"', (G / name).read_text(encoding="utf-8")))
    assert len(names) == 4
    for n in sorted(names):
        with gzip.open(G / "test-data" / n, "rt") as fh:
            lines = [next(fh) for _ in range(8)]
        assert lines[0].startswith("@") and lines[2].startswith("+") and len(lines[1]) == len(lines[3]), n


def test_the_wrapper_is_never_ahead_of_the_package():
    token = re.search(r'@TOOL_VERSION@">([^<]+)<', (G / "macros.xml").read_text(encoding="utf-8")).group(1)
    assert version_tuple(token) <= version_tuple(amplitrim.__version__), (token, amplitrim.__version__)
    for name in TOOLS:
        assert 'version="@TOOL_VERSION@+galaxy@VERSION_SUFFIX@"' in (G / name).read_text(encoding="utf-8")
